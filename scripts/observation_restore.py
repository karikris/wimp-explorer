"""Local processes used to qualify an 8022 restore. Every SQL connection uses a new private socket."""

import gzip
import os
import shutil
import socket
import subprocess
import tempfile
import time
from contextlib import contextmanager
from pathlib import Path
from urllib.error import URLError
if __package__:
    from .http_reader import urlopen
else:
    from http_reader import urlopen


class RestoreDatabase:
    def __init__(self, client, env):
        self.client = client
        self.env = env

    def execute(self, sql, schema=None):
        return subprocess.check_output(  # noqa: S603 -- fixture binaries selected by the release operator, no shell
            [*self.client, *([schema] if schema else []), "-e", sql], env=self.env, text=True,
        ).strip()

    def rows(self, schema, sql):
        with subprocess.Popen([*self.client, "--quick", schema, "-e", sql], env=self.env,  # noqa: S603 -- fixture binaries selected by the release operator, no shell
                              stdout=subprocess.PIPE, text=True) as proc:
            for line in proc.stdout:
                yield line.rstrip("\n").split("\t")
            if proc.wait():
                raise RuntimeError("MariaDB verification query failed")

    def import_dump(self, path, schema=None):
        with gzip.open(path, "rb") as source, subprocess.Popen(  # noqa: S603 -- fixture binaries selected by the release operator, no shell
            [*self.client, *([schema] if schema else [])], stdin=subprocess.PIPE, env=self.env,
        ) as client:
            with client.stdin:
                shutil.copyfileobj(source, client.stdin)
            if client.wait():
                raise RuntimeError(f"MariaDB restore failed for {path.name}")


@contextmanager
def private_mariadb(directory, basedir):
    """Initialize an empty data directory and start MariaDB with TCP disabled."""
    data = directory / "db"
    data.mkdir()
    env = os.environ.copy()
    lib = basedir / "lib/x86_64-linux-gnu"
    if lib.is_dir():
        env["LD_LIBRARY_PATH"] = os.pathsep.join(filter(None, [str(lib), env.get("LD_LIBRARY_PATH")]))
    base = ["--no-defaults", f"--basedir={basedir}", f"--datadir={data}"]
    with tempfile.TemporaryDirectory(prefix="wimp-sql-") as sockets, (directory / "mariadb.log").open("wb") as log:
        sock = Path(sockets) / "mysql.sock"
        subprocess.run([basedir / "bin/mariadb-install-db", *base, "--auth-root-authentication-method=normal",  # noqa: S603 -- fixture binaries selected by the release operator, no shell
                        "--skip-test-db"], stdout=log, stderr=log, env=env, check=True)
        server = subprocess.Popen([basedir / "sbin/mariadbd", *base, f"--socket={sock}",  # noqa: S603 -- fixture binaries selected by the release operator, no shell
                                   f"--pid-file={directory / 'mysql.pid'}", "--skip-networking",
                                   "--max-allowed-packet=128M", f"--user={os.getuid()}"],
                                  env=env, stdout=log, stderr=log)
        db = RestoreDatabase([basedir / "bin/mariadb", "--no-defaults", "--protocol=socket", f"--socket={sock}",
                              "--batch", "--raw", "--skip-column-names", "--max-allowed-packet=128M", "-uroot"], env)
        try:
            for _ in range(200):
                if server.poll() is not None:
                    raise RuntimeError("Private MariaDB stopped during startup")
                if sock.exists() and subprocess.run([*db.client, "-e", "SELECT 1"], env=env,  # noqa: S603 -- fixture binaries selected by the release operator, no shell
                                                    capture_output=True, check=False).returncode == 0:
                    break
                time.sleep(0.1)
            actual = db.execute("SELECT @@datadir, @@socket, @@skip_networking").split("\t")
            if Path(actual[0]).resolve() != data.resolve() or actual[1:] != [str(sock), "1"]:
                raise RuntimeError("Expected a new isolated MariaDB server")
            yield db, sock
        finally:
            server.terminate()
            server.wait(timeout=60)


@contextmanager
def serve_candidate(php, site, runtime, sock, schema, release_id, *, verify_reachability=False):
    """Run the packaged PHP entry under its deployed directory layout."""
    # Values are passed through the child environment so PHP quoting is independent of filesystem names.
    config = runtime / "config.php"
    with os.fdopen(os.open(config, os.O_CREAT | os.O_EXCL | os.O_WRONLY, 0o600), "w") as f:
        f.write("<?php return ['dsn'=>getenv('WIMP_GATE_DSN'),'user'=>'root','password'=>'',"
                f"'verify_reachability'=>{'true' if verify_reachability else 'false'},'release_id'=>getenv('WIMP_GATE_RELEASE')];")
    env = dict(os.environ, WIMP_GATE_DSN=f"mysql:unix_socket={sock};dbname={schema};charset=utf8mb4",
               WIMP_GATE_RELEASE=release_id)
    with socket.socket() as listener:
        listener.bind(("127.0.0.1", 0))
        port = listener.getsockname()[1]
    origin = f"http://127.0.0.1:{port}"
    router = Path(__file__).resolve().parents[1] / "hosting/shared/router.php"
    with (runtime.parent / "php.log").open("wb") as log:
        server = subprocess.Popen([php, "-S", f"127.0.0.1:{port}", "-t", site, router], env=env, stdout=log, stderr=log)  # noqa: S603 -- fixture binaries selected by the release operator, no shell
        try:
            for _ in range(100):
                if server.poll() is not None:
                    raise RuntimeError("Candidate PHP process stopped during startup")
                try:
                    with urlopen(origin + "/healthz", timeout=1) as response:
                        if response.status == 200:
                            break
                except URLError:
                    time.sleep(0.05)
            else:
                raise RuntimeError("Candidate PHP entry did not become available")
            yield origin
        finally:
            server.terminate()
            server.wait(timeout=10)
