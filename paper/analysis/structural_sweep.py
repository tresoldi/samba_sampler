#!/usr/bin/env python3
"""Section 5.1 supplementary structural sweeps:
  1. Above-family-ceiling sweep: k = 500 on world (421 families) and
     bouckaert2025, and k = 400 on grambank (317 families), where every
     strategy must take multiple languages per family and within-family
     selection rules separate sharply.
  2. Inter-family geometry sweep (`between` in root, 1.0, 0.5, 0.2, 0.1, 0.0)
     at k = 100 on world (`glottolog-asjp`) and `bouckaert2025` for tree
     strategies (`greedy-pd`, `maxmin-tree`, `weighted-gsc`).

Outputs (written to paper/data/):
  - structural_above_ceiling.tsv
  - structural_between_sweep.tsv
  - structural_sweep_summary.md
"""

from __future__ import annotations

import csv
import math
import statistics
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parent.parent.parent
DATA = REPO / "paper" / "data"

sys.path.insert(0, str(REPO / "python"))
import samba_sampler as samba  # noqa: E402

REPS = 20
BASELINE = 200

# Strategies that can draw k > number of families (excludes family and perkins, which cap at 1/family)
ABOVE_STRATEGIES = [
    ("random", "random", {}),
    ("genus", "genus", {}),
    ("quota", "quota", {}),
    ("gm", "gm", {}),
    ("dv", "dv", {}),
    ("weighted-family", "weighted", {"weighting": "family"}),
    ("weighted-gsc", "weighted", {"weighting": "gsc"}),
    ("greedy-pd", "greedy-pd", {}),
    ("maxmin-tree", "maxmin", {"distance": "tree"}),
    ("maxmin-geo", "maxmin", {"distance": "geo"}),
    ("samba-progressive", "samba-progressive", {"distance": "tree,geo"}),
]

BETWEEN_VALUES = ["root", "1.0", "0.5", "0.2", "0.1", "0.0"]
BETWEEN_STRATEGIES = [
    ("greedy-pd", "greedy-pd", {}),
    ("maxmin-tree", "maxmin", {"distance": "tree"}),
    ("weighted-gsc", "weighted", {"weighting": "gsc"}),
]


def fmt_ms(vals: list[float], digits: int = 2) -> str:
    clean = [v for v in vals if not math.isnan(v)]
    if not clean:
        return "–"
    mu = statistics.fmean(clean)
    sd = statistics.stdev(clean) if len(clean) > 1 else 0.0
    return f"{mu:.{digits}f} ± {sd:.{digits}f}"


def pct_rank(val: float, ref: list[float]) -> float:
    if math.isnan(val) or not ref:
        return math.nan
    below = sum(1 for x in ref if x < val)
    ties = sum(1 for x in ref if x == val)
    return (below + 0.5 * ties) / len(ref)


def main() -> int:
    world = samba.load()

    # ---- 1. Above-family-ceiling sweep ----
    above_configs = [
        ("world", 500, {}),
        ("bouckaert2025", 500, {"tree": "bouckaert2025", "genus": "genus.bouckaert2025"}),
        ("grambank", 400, {"require": "grambank"}),
    ]
    above_rows = []
    for setting, k, common in above_configs:
        # Draw one shared 200-sample random baseline per (setting, k)
        base_pd, base_mpdw, base_mntd = [], [], []
        for bseed in range(1, BASELINE + 1):
            br = world.sample("random", k=k, seed=10000 + bseed, **common)
            be = world.evaluate(br.ids, distance="tree,geo", **common)
            if not math.isnan(be["pd"]):
                base_pd.append(be["pd"])
            if not math.isnan(be["mpd_within"]):
                base_mpdw.append(be["mpd_within"])
            if not math.isnan(be["geo_mntd_km"]):
                base_mntd.append(be["geo_mntd_km"])
        for label, strat, extra in ABOVE_STRATEGIES:
            for seed in range(1, REPS + 1):
                r = world.sample(strat, k=k, seed=seed, **common, **extra)
                e = world.evaluate(r.ids, distance="tree,geo", **common)
                above_rows.append({
                    "setting": setting,
                    "k": k,
                    "strategy": label,
                    "seed": seed,
                    "genera": e["genera"],
                    "families": e["families"],
                    "genus_coverage": e["genus_coverage"],
                    "family_coverage": e["family_coverage"],
                    "pd": e["pd"],
                    "mpd_within": e["mpd_within"],
                    "geo_mean_km": e["geo_mean_km"],
                    "geo_mntd_km": e["geo_mntd_km"],
                    "pd_pct": pct_rank(e["pd"], base_pd),
                    "mpd_within_pct": pct_rank(e["mpd_within"], base_mpdw),
                    "geo_mntd_pct": pct_rank(e["geo_mntd_km"], base_mntd),
                })
        print(f"finished above-ceiling {setting} (k={k})", flush=True)

    with open(DATA / "structural_above_ceiling.tsv", "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(above_rows[0].keys()), delimiter="\t")
        w.writeheader()
        for r in above_rows:
            w.writerow({k: f"{v:.6g}" if isinstance(v, float) else v for k, v in r.items()})

    # ---- 2. Inter-family `between` sweep ----
    between_configs = [
        ("world", {}),
        ("bouckaert2025", {"tree": "bouckaert2025", "genus": "genus.bouckaert2025"}),
    ]
    between_rows = []
    for setting, common in between_configs:
        for bt in BETWEEN_VALUES:
            for label, strat, extra in BETWEEN_STRATEGIES:
                for seed in range(1, REPS + 1):
                    r = world.sample(strat, k=100, seed=seed, between=bt, **common, **extra)
                    e = world.evaluate(r.ids, distance="tree,geo", between=bt, **common)
                    between_rows.append({
                        "setting": setting,
                        "between": bt,
                        "strategy": label,
                        "seed": seed,
                        "genera": e["genera"],
                        "families": e["families"],
                        "pd": e["pd"],
                        "mpd": e["mpd"],
                        "mpd_within": e["mpd_within"],
                        "geo_mntd_km": e["geo_mntd_km"],
                    })

    with open(DATA / "structural_between_sweep.tsv", "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(between_rows[0].keys()), delimiter="\t")
        w.writeheader()
        for r in between_rows:
            w.writerow({k: f"{v:.6g}" if isinstance(v, float) else v for k, v in r.items()})

    # ---- Summary markdown ----
    lines = ["# Structural Sweeps (Section 5.1)", ""]
    for setting, k, _ in above_configs:
        lines += [
            f"## Above-family ceiling: {setting} (k = {k})",
            "",
            "| strategy | genera | families | PD | MPD within | geo MNTD (km) |",
            "| --- | ---: | ---: | ---: | ---: | ---: |",
        ]
        for label, _, _ in ABOVE_STRATEGIES:
            sub = [r for r in above_rows if r["setting"] == setting and r["strategy"] == label]
            lines.append(
                f"| {label} | {fmt_ms([r['genera'] for r in sub], 1)} | "
                f"{fmt_ms([r['families'] for r in sub], 1)} | {fmt_ms([r['pd'] for r in sub], 1)} | "
                f"{fmt_ms([r['mpd_within'] for r in sub], 2)} | {fmt_ms([r['geo_mntd_km'] for r in sub], 0)} |"
            )
        lines.append("")

    for setting, _ in between_configs:
        lines += [
            f"## Inter-family `between` sweep: {setting} (k = 100)",
            "",
            "| strategy | between | genera | families | PD | MPD within |",
            "| --- | --- | ---: | ---: | ---: | ---: |",
        ]
        for label, _, _ in BETWEEN_STRATEGIES:
            for bt in BETWEEN_VALUES:
                sub = [r for r in between_rows if r["setting"] == setting and r["strategy"] == label and r["between"] == bt]
                lines.append(
                    f"| {label} | {bt} | {fmt_ms([r['genera'] for r in sub], 1)} | "
                    f"{fmt_ms([r['families'] for r in sub], 1)} | {fmt_ms([r['pd'] for r in sub], 1)} | "
                    f"{fmt_ms([r['mpd_within'] for r in sub], 2)} |"
                )
        lines.append("")

    (DATA / "structural_sweep_summary.md").write_text("\n".join(lines), encoding="utf-8")
    print(f"Wrote structural sweeps to {DATA.relative_to(REPO)}/")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
