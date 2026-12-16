"""The SHA-256 of the WebAssembly build's inputs, as recorded in web/BUILD_INFO."""

import hashlib
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent


def inputs_hash() -> str:
    files = sorted([*ROOT.glob("src/*.[ch]"), ROOT / "include" / "samba.h", ROOT / "web" / "samba_wasm.c",
                    ROOT / "web" / "build-wasm.sh"])
    h = hashlib.sha256()
    for f in files:
        h.update(f.relative_to(ROOT).as_posix().encode() + b"\0" + f.read_bytes().replace(b"\r\n", b"\n") + b"\0")
    return h.hexdigest()


if __name__ == "__main__":
    print(inputs_hash())
