"""Runtime provenance and supported standard CPython for release builds."""

import json
import platform
import sys
import sysconfig
import unicodedata


def check_release_runtime():
    version = platform.python_version()
    implementation = platform.python_implementation()
    if implementation != "CPython" or sys.version_info < (3, 14, 5) or sysconfig.get_config_var("Py_GIL_DISABLED"):
        raise RuntimeError(f"Release builds require standard CPython >=3.14.5, found {implementation} {version}")
    return {"implementation": implementation, "python": version, "unicode": unicodedata.unidata_version}


if __name__ == "__main__":
    print(json.dumps(check_release_runtime()))
