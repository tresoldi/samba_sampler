"""
Writes tests/golden/samples.json: samples drawn with fixed seeds on the
bundled data. Python, R and WebAssembly must all reproduce them; regenerate
only when a change is meant to alter samples, and say so in the changelog.

    python tools/regenerate_golden.py
"""

import json
from pathlib import Path

import samba_sampler as samba

ROOT = Path(__file__).resolve().parent.parent
CASES = [
    {"strategy": "random", "k": 20, "seed": 1},
    {"strategy": "random", "k": 20, "seed": 1, "max_per_family": 1, "require": "wals"},
    {"strategy": "genus", "k": 20, "seed": 2},
    {"strategy": "family", "k": 20, "seed": 3, "where": "macroarea=Papunesia"},
    {"strategy": "greedy-pd", "k": 20, "seed": 4, "tree": "bouckaert2025"},
    {"strategy": "maxmin", "k": 20, "seed": 5, "distance": "tree,geo"},
    {"strategy": "samba", "k": 20, "seed": 6, "candidates": 50, "distance": "tree*2,geo", "scaling": "quantile"},
    {"strategy": "samba-progressive", "k": 20, "seed": 7, "distance": "geo,tree:upgma-asjp", "scaling": "zscore"},
]


def main():
    world = samba.load()
    cases = []
    for params in CASES:
        r = world.sample(**params)
        cases.append({"params": params, "ids": r.ids, "recipe": r.recipe})
    out = {"bundle": world.label, "samba": samba.__version__, "cases": cases}
    (ROOT / "tests" / "golden" / "samples.json").write_text(json.dumps(out, indent=1) + "\n")
    print(f"{len(cases)} cases")


if __name__ == "__main__":
    main()
