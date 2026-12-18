#!/usr/bin/env python3
"""List every number in the manuscript that is not a value in FACTS_generated.md.

    python3 check_numbers.py [manuscript.md]

Numbers are compared as written, and also with thousands separators removed
and a leading sign dropped. Section numbers, years in citations and the like
are allowed by the short list below; anything else that is reported needs a
fact or a rewrite.
"""

import re
import sys
from pathlib import Path

PAPER = Path(__file__).resolve().parent.parent
ALLOWED = {
    "0", "1", "1.5", "2", "3", "3.0", "4", "4.0", "5", "6", "10", "13", "20", "26", "40", "50", "64", "70", "95", "99", "100", "200", "400", "500", "1000",
    "0.05", "0.10", "0.15", "0.35", "0.45", "0.50", "1.0", "1.00", "1.0.3", "1.5.0", "5.3", "256", "754", "2019", "2023", "2026",
    "0.015625", "0.03125", "0.688",  # exact analytical binomial sign-test probabilities (1/64, 1/32, 44/64)
    "1500",  # simulation spatial decay scale (km)
    "4000", "5300", "7000", "8000",  # literature figures: Dryer 1989, Nichols 1992, Rijkhoff & Bakker 1998
}


def numbers(text: str) -> list[str]:
    return re.findall(r"(?<![\w.])[−+-]?\d[\d,]*(?:\.\d+)*%?", text)


def norm(token: str) -> str:
    return token.lstrip("−+-").rstrip("%").replace(",", "")


def main() -> int:
    facts_text = (PAPER / "FACTS_generated.md").read_text(encoding="utf-8")
    values = set()
    for line in facts_text.splitlines():
        cells = [c.strip() for c in line.split("|")]
        if len(cells) > 3:
            for n in numbers(cells[2]):
                values.add(norm(n))
                if re.fullmatch(r"\d+\.\d+", norm(n)):
                    values.update(f"{float(norm(n)):.{d}f}" for d in range(5))
    values.update(norm(a) for a in ALLOWED)

    source = Path(sys.argv[1]) if len(sys.argv) > 1 else PAPER / "text/manuscript.md"
    text = source.read_text(encoding="utf-8")
    text = re.sub(r"<!--.*?-->", "", text, flags=re.S)
    text = re.sub(r"@\w+ \[[^\]]*\]", "", text)
    text = re.sub(r"\[@[^\]]*\]|@\w+", "", text)
    text = re.sub(r"figs/\S+|https?://\S+", "", text)
    text = re.sub(
        r"Sections?\s+\d+(?:\.\d+)*(?:(?:,\s*(?:and\s+)?|\s+and\s+|–)\d+(?:\.\d+)*)*",
        "",
        text,
    )
    missing = sorted({n for n in numbers(text) if norm(n) not in values}, key=norm)
    for n in missing:
        print(n)
    return 1 if missing else 0


if __name__ == "__main__":
    raise SystemExit(main())
