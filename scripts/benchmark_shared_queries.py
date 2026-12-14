"""Replay release-bound PHP requests on a socket-only restored_candidate stage."""

import argparse
import hashlib
import json
import os
import shutil
if __package__:
    from .toolchain import executable
else:
    from toolchain import executable
import subprocess
import tempfile
import time
from pathlib import Path
if __package__:
    from .http_reader import request as Request, urlopen
else:
    from http_reader import request as Request, urlopen

from observation_restore import serve_candidate

ROOT = Path(__file__).resolve().parents[1]


def profile_backend(path):
    """Instrument only the temporary runtime. Each bucket includes elapsed time in its callees."""
    code = path.read_text()
    replacements = [
        ("function payload(string $s):array {", """function benchRecord($name,$start,$extra=[]) {
            $GLOBALS['bench'][]=[$name,hrtime(true)-$start,$extra];
        }
        register_shutdown_function(function(){
            file_put_contents(__DIR__.'/bench.jsonl',json_encode($GLOBALS['bench']??[])."\\n",FILE_APPEND);
        });
        function payload(string $s):array { $start=hrtime(true);"""),
        ("return decoded($json);", "$items=decoded($json);benchRecord('decode',$start,[strlen($s)]);return $items;"),
        ("$s=$this->db->prepare($sql);", "$start=hrtime(true);$s=$this->db->prepare($sql);"),
        ("return $s->fetchAll();", """$rows=$s->fetchAll();benchRecord('sql',$start,[$sql,count($rows)]);
            if(is_file(__DIR__.'/plans') && str_starts_with(ltrim($sql),'SELECT')){
                $plan=$this->db->prepare('EXPLAIN '.$sql);$plan->execute(array_values($args));
                $GLOBALS['bench'][]=['plan',0,[$sql,$args,$plan->fetchAll()]];
            }
            return $rows;"""),
        ("if (($items[$slot]['observation_id'] ?? null) !== $expectedId)", "$checked=hrtime(true);if (($items[$slot]['observation_id'] ?? null) !== $expectedId)"),
        ("yield $items[$slot];", "benchRecord('verify_slot',$checked);yield $items[$slot];"),
        ("$remaining = $wanted;", "$start=hrtime(true);$remaining = $wanted;"),
        ("if ($remaining) throw", "benchRecord('verify_reachable',$start,[count($wanted)]);if ($remaining) throw"),
        ("echo json_encode($answer,JSON_THROW_ON_ERROR|JSON_UNESCAPED_UNICODE|JSON_UNESCAPED_SLASHES);",
         "$start=hrtime(true);$raw=json_encode($answer,JSON_THROW_ON_ERROR|JSON_UNESCAPED_UNICODE|JSON_UNESCAPED_SLASHES);"
         "benchRecord('serialize',$start,[strlen($raw)]);echo $raw;"),
    ]
    for original, replacement in replacements:
        if code.count(original) != 1:
            raise ValueError(f"Unrecognized backend profiler site {original}")
        code = code.replace(original, replacement)
    path.write_text(code)


def replay(args):
    fixture = json.loads(args.fixture.read_text())
    stage = Path(fixture["stage"])
    release = json.loads((Path(fixture["release"]) / "manifest.json").read_text())["release_id"]
    schema = args.schema
    original = stage / "wimp-private/annotation-a07/runtime"
    if not (stage / "db" / schema).is_dir() or not (stage / "mysql.pid").is_file():
        raise ValueError("Expected a disposable native restore stage")
    socket = Path(fixture["socket"]).resolve()
    identity_sql = "SELECT @@datadir,@@socket,@@skip_networking,VERSION(),@@sql_mode,@@innodb_buffer_pool_size"
    server = json.loads(subprocess.check_output([  # noqa: S603 -- operator-selected PHP and audit tools receive separate arguments
        args.php, "-r", "$db=new PDO(getenv('P6_DSN'),'root','');echo json_encode($db->query($argv[1])->fetch(PDO::FETCH_NUM));",
        identity_sql], env=dict(os.environ, P6_DSN=f"mysql:unix_socket={socket};dbname={schema}"), text=True))
    if Path(server[0]).resolve() != (stage / "db").resolve() or Path(server[1]) != socket or int(server[2]) != 1:
        raise ValueError("Benchmark socket must belong to the restored private data directory")
    cases = {
        "single": {"identifiers": ["Zm00001d031850"], "related": False},
        "family": {"identifiers": ["SEVIR.1G335650"], "related": True},
        "selected": {"identifiers": ["Zm00001d031850", "Zm00001d049883"], "datasets": ["friso"],
                     "loci": ["Zm00001d049883"]},
        "excluded": {"identifiers": ["Zm00001d031850", "Zm00001d049883"], "datasets": ["friso"],
                     "excluded_loci": ["Zm00001d031850"]},
    }
    cases["availability"] = dict(cases["single"], include_plant_options=True)
    php_settings = subprocess.check_output([args.php, "-r",  # noqa: S603 -- operator-selected PHP and audit tools receive separate arguments
        "echo json_encode([PHP_VERSION,ini_get('memory_limit'),ini_get('opcache.enable_cli')]);"], text=True)
    with tempfile.TemporaryDirectory() as home:
        root = Path(home)
        runtime = root / "wimp-private/annotation-a07/runtime"
        site = root / "wimp-public/release-annotation-a07"
        (site / "api").mkdir(parents=True)
        shutil.copy(stage / "wimp-public/release-annotation-a07/api/index.php", site / "api")
        shutil.copytree(original, runtime, ignore=shutil.ignore_patterns("config.php"))
        if args.candidate:
            for source in (ROOT / "hosting/shared").glob("*.php"):
                if (runtime / source.name).exists():
                    shutil.copy(source, runtime)
        identity = {p.name: hashlib.sha256(p.read_bytes()).hexdigest() for p in sorted(runtime.glob("*.php"))}
        profile_backend(runtime / "backend.php")
        samples = []
        for case, selection in cases.items():
            body = dict(release_id=release, **selection)
            with serve_candidate(args.php, site, runtime, Path(fixture["socket"]), schema, release) as origin:
                for i in range(5):
                    plans = i == 4
                    if plans:
                        (runtime / "plans").touch()
                    start = time.perf_counter_ns()
                    route = "/api/v2/availability" if case == "availability" else "/api/v2/query"
                    req = Request(origin + route, json.dumps(body).encode(), {"Content-Type": "application/json"})
                    with urlopen(req, timeout=60) as response:
                        data = response.read()
                    elapsed = time.perf_counter_ns() - start
                    doc = json.loads(data)
                    if doc["evidence"]["release_id"] != release:
                        raise ValueError("Release changed")
                    events = json.loads((runtime / "bench.jsonl").read_text().splitlines()[-1])
                    samples.append(dict(case=case, route=route, body=body, sample=i, php_process_first=i == 0,
                                        explain=plans, elapsed_ns=elapsed, bytes=len(data),
                                        sha256=hashlib.sha256(data).hexdigest(), events=events,
                                        observations=sum(len(r["points"]) for r in doc["evidence"]["results"]),
                                        measurements=len(doc["measurements"])))
                (runtime / "plans").unlink()
            (runtime / "config.php").unlink()
        args.output.write_text(json.dumps(dict(runtime=identity, release=release, php_settings=json.loads(php_settings),
                                          engine=server[3], sql_mode=server[4], buffer_pool_bytes=int(server[5]),
                                          commit=subprocess.check_output([executable("git"),"rev-parse","HEAD"], cwd=ROOT, text=True).strip(),  # noqa: S603 -- operator-selected PHP and audit tools receive separate arguments
                                          samples=samples)) + "\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--fixture", required=True, type=Path)
    parser.add_argument("--schema", required=True)
    parser.add_argument("--php", required=True)
    parser.add_argument("--output", required=True, type=Path)
    parser.add_argument("--candidate", action="store_true")
    replay(parser.parse_args())
