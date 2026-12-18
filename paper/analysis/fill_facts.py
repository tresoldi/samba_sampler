#!/usr/bin/env python3
"""Fill the fact placeholders of the manuscript from FACTS_generated.md.

The text writes a number either as itself, checked by check_numbers.py, or as
a placeholder ⟦key⟧ naming a fact, which this script replaces with the fact's
value. An unknown key is an error, so a placeholder cannot survive into the
built article.

Facts keep the precision of the data; the text prints fewer decimals. Every
number in a fact value with four or more decimals is printed with three, and
⟦key:N⟧ prints the numbers of a fact with N decimals.

    python3 fill_facts.py <manuscript.md> <output.md>
"""

import re
import sys
from pathlib import Path

PAPER = Path(__file__).resolve().parent.parent


def facts() -> dict[str, str]:
    out = {}
    for line in (PAPER / "FACTS_generated.md").read_text(encoding="utf-8").splitlines():
        m = re.match(r"^\| `([^`]+)` \| (.*?) \| .* \|$", line)
        if m:
            out[m.group(1)] = m.group(2)
    return out


def main() -> int:
    source, target = Path(sys.argv[1]), Path(sys.argv[2])
    table = facts()
    text = source.read_text(encoding="utf-8")
    missing = sorted(set(k.split(":")[0] for k in re.findall(r"⟦([^⟧]+)⟧", text)) - set(table))
    if missing:
        for key in missing:
            print(f"unknown fact: {key}", file=sys.stderr)
        return 1

    def rounded(v: str, digits: int | None) -> str:
        def one(n: re.Match) -> str:
            sign, whole, frac = n.group(1), n.group(2), n.group(3)
            if digits is None and len(frac) < 4:
                return n.group(0)
            d = 3 if digits is None else digits
            x = round(float(f"{whole}.{frac}"), d)
            return f"{sign}{x:.{d}f}"
        return re.sub(r"(?<![\w.])([+-]?)(\d+)\.(\d+)(?![\w.])", one, v)

    def value(m: re.Match) -> str:
        key, _, digits = m.group(1).partition(":")
        v = rounded(table[key], int(digits) if digits else None)
        if re.fullmatch(r"\d{4,}", v):  # a count, written with thousands separators
            v = f"{int(v):,}"
        return re.sub(r"(?<![\w.])-(?=\d)", "−", v)

    target.write_text(re.sub(r"⟦([^⟧]+)⟧", value, text), encoding="utf-8")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
