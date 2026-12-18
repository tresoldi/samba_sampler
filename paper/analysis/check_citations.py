#!/usr/bin/env python3
"""Verify that every citation key in the manuscript exists in refs.bib."""

from __future__ import annotations

import re
import sys
from pathlib import Path

PAPER = Path(__file__).resolve().parent.parent


def main() -> int:
    bib = (PAPER / "refs.bib").read_text(encoding="utf-8")
    bib_keys = set(re.findall(r"@\w+\{([^,\s]+),", bib))

    source = Path(sys.argv[1]) if len(sys.argv) > 1 else PAPER / "text/manuscript.md"
    text = source.read_text(encoding="utf-8")
    # Strip fenced code blocks and YAML front matter
    text = re.sub(r"^---.*?---", "", text, count=1, flags=re.S)
    text = re.sub(r"```.*?```", "", text, flags=re.S)
    cited = set(re.findall(r"(?<![\w.])@([A-Za-z][A-Za-z0-9_:-]*)", text))
    missing = sorted(cited - bib_keys)
    if missing:
        for k in missing:
            print(f"missing bib key: @{k}", file=sys.stderr)
        return 1
    print(f"citations OK: {len(cited)} unique keys verified against refs.bib")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
