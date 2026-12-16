"""Assembles the web tool (web/app/, the WebAssembly build and the bundle) into one static directory.

    python tools/build_site.py [--out build/site]
"""

import argparse
import shutil
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent


def build(out: Path) -> None:
    if out.exists():
        shutil.rmtree(out)
    shutil.copytree(ROOT / "web" / "app", out)
    for name in ("samba.js", "samba.wasm", "samba-api.js"):
        shutil.copy2(ROOT / "web" / name, out / name)
    shutil.copytree(ROOT / "data" / "bundle", out / "bundle")
    shutil.copy2(ROOT / "LICENSE", out / "LICENSE.txt")
    shutil.copy2(ROOT / "NOTICE", out / "bundle" / "NOTICE.txt")


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", type=Path, default=ROOT / "build" / "site")
    args = ap.parse_args()
    build(args.out.resolve())
    print(f"wrote {args.out}")


if __name__ == "__main__":
    main()
