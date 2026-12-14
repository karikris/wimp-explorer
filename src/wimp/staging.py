"""Identifier and configuration serialization for local MySQL staging."""
import os
import re


def mysql_identifier(value, *, prefix=""):
    if not (isinstance(value, str) and len(value) <= 64 and value.startswith(prefix)
            and re.fullmatch(r"[a-z0-9_]+", value[len(prefix):])):
        raise ValueError("Unsupported staging SQL identifier")
    return value


def php_string(value):
    return "'" + str(value).replace("\\", "\\\\").replace("'", "\\'") + "'"


def socket_dsn(socket, database=None):
    if any(c in str(socket) for c in (";", "\0")):
        raise ValueError("Unsupported delimiter in socket path")
    schema = f";dbname={mysql_identifier(database)}" if database is not None else ""
    return f"mysql:unix_socket={socket}{schema};charset=utf8mb4"


def write_local_config(path, socket, database, release):
    values = dict(dsn=socket_dsn(socket, database), user="root", password="", release_id=release)
    fields = ", ".join(f"{php_string(k)} => {php_string(v)}" for k, v in values.items())
    with open(path, "w", opener=lambda name, flags: os.open(name, flags, 0o600)) as stream:
        os.fchmod(stream.fileno(), 0o600)
        stream.write(f"<?php return [{fields}];\n")
