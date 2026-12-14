import argparse
import json
from pathlib import Path


def main():
    p = argparse.ArgumentParser(description="Build, validate and serve WIMP releases")
    sub = p.add_subparsers(dest="command", required=True)
    b = sub.add_parser("build")
    b.add_argument("--source", type=Path, required=True)
    b.add_argument("--output", type=Path, required=True)
    b.add_argument("--staging", action="store_true")
    b.add_argument("--policy", default=None, help="Explicit scientific policy ID from config/science-policies.json")
    b.add_argument("--bez-workbook-sha256", default=None, help="Override expected Bezrutczyk workbook SHA-256 for test fixtures")
    v = sub.add_parser("validate")
    v.add_argument("release", type=Path)
    s = sub.add_parser("serve")
    s.add_argument("--release", type=Path, required=True)
    s.add_argument("--prepared", action="store_true", help="Enable prepared Explorer queries using verified local annotations, plot labels and family packs")
    s.add_argument("--port", type=int, default=8000)
    s.add_argument("--host", default="127.0.0.1")
    a = p.parse_args()
    if a.command == "build":
        from .build import build
        from .runtime import check_release_runtime

        check_release_runtime()

        kwargs = {}
        if a.policy is not None:
            kwargs["policy"] = a.policy
        if a.bez_workbook_sha256 is not None:
            kwargs["expected_bez_sha256"] = a.bez_workbook_sha256
        print(json.dumps(build(a.source, a.output, None, a.staging, **kwargs), indent=2))
    elif a.command == "validate":
        from .build import validate

        validate(a.release)
        print("Release checks passed")
    else:
        import os
        import uvicorn

        os.environ["WIMP_RELEASE"] = str(a.release.resolve())
        if a.prepared:
            os.environ["WIMP_PREPARED_PREVIEW"] = "1"
        uvicorn.run("wimp.api:app", host=a.host, port=a.port)


if __name__ == "__main__":
    main()
