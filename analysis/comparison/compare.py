"""
Compares every strategy on the bundled world: for each k, 20 samples per
strategy (seeds 1-20), each evaluated on a tree and great-circle distance,
with percentiles against 200 random samples of the same size.

Settings: `world` (the release tree, every language), `bouckaert2025` (the
dated tree and its genera, every language) and `grambank` (the release
tree, only languages in Grambank). Writes results-<setting>.tsv (one row per
sample) and summary-<setting>.md (means and standard deviations).
Deterministic: rerunning gives the same files.

    python analysis/comparison/compare.py [--setting world] [--reps 20] [--baseline 200]
"""

import argparse
import csv
import math
import statistics
import time
from pathlib import Path

import samba_sampler as samba

HERE = Path(__file__).resolve().parent
KS = (50, 100, 200)
# perkins: cells small enough for k languages (one per family and cell); Grambank needs 7° for k = 100 and 2° for 200
PERKINS_CELL = {50: 15, 100: 8, 200: 2.5}
PERKINS_CELL_GRAMBANK = {50: 15, 100: 7, 200: 2}
# grid: the default 10° cells, except Grambank at k = 200 (183 occupied cells)
GRID_CELL_GRAMBANK = {200: 9}
STRATEGIES = [
    ("random", "random", {}),
    ("genus", "genus", {}),
    ("family", "family", {}),
    ("quota", "quota", {}),
    ("gm", "gm", {}),
    ("dv", "dv", {}),
    ("perkins", "perkins", {}),
    ("grid", "grid", {}),
    ("weighted-family", "weighted", {"weighting": "family"}),
    ("weighted-gsc", "weighted", {"weighting": "gsc"}),
    ("greedy-pd", "greedy-pd", {}),
    ("maxmin-tree", "maxmin", {"distance": "tree"}),
    ("maxmin-geo", "maxmin", {"distance": "geo"}),
    ("samba", "samba", {"distance": "tree,geo"}),
    ("samba-progressive", "samba-progressive", {"distance": "tree,geo"}),
]
MEASURES = ["genus_coverage", "family_coverage", "pd", "mpd", "mpd_within", "mntd", "geo_mean_km", "geo_mntd_km",
            "score", "score_within"]
TABLE = [("size", "n", 1, 0), ("genus_coverage", "genera", 100, 1), ("family_coverage", "families", 100, 1), ("pd", "PD", 1, 0),
         ("mpd", "MPD", 1, 2), ("mpd_within", "MPD within", 1, 2), ("geo_mean_km", "geo mean (km)", 1, 0),
         ("geo_mntd_km", "geo MNTD (km)", 1, 0), ("score", "score", 1, 3), ("score_within", "score within", 1, 3)]
# (description, request parameters for sampling and evaluation, genus column)
SETTINGS = {
    "world": ("the release tree (`glottolog-asjp`, families at a common root), all 7,674 languages", {}),
    "bouckaert2025": ("the dated tree `bouckaert2025` and its genera (families at a common root), all 7,674 languages",
                      {"tree": "bouckaert2025", "genus": "genus.bouckaert2025"}),
    "grambank": ("the release tree (`glottolog-asjp`, families at a common root), only the languages in Grambank",
                 {"require": "grambank"}),
}


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--reps", type=int, default=20)
    ap.add_argument("--baseline", type=int, default=200)
    ap.add_argument("--setting", choices=sorted(SETTINGS), default="world")
    ap.add_argument("--summary-only", action="store_true", help="rewrite the summary from the results")
    args = ap.parse_args()
    world = samba.load()
    common = SETTINGS[args.setting][1]
    results = HERE / f"results-{args.setting}.tsv"
    if args.summary_only:
        with results.open(encoding="utf-8") as f:
            rows = [{k: (v if k == "strategy" else float(v)) for k, v in r.items()}
                    for r in csv.DictReader(f, delimiter="\t")]
        args.reps = int(max(r["seed"] for r in rows))
        write_summary(rows, args, world.label)
        return
    rows = []
    for k in KS:
        for label, strategy, extra in STRATEGIES:
            t0 = time.perf_counter()
            for seed in range(1, args.reps + 1):
                params = {"k": k, "seed": seed, **common, **extra}
                if strategy == "perkins":
                    params["cell"] = perkins_cells(args.setting)[k]
                if strategy == "grid" and args.setting == "grambank" and k in GRID_CELL_GRAMBANK:
                    params["cell"] = GRID_CELL_GRAMBANK[k]
                r = world.sample(strategy, **params)
                e = world.evaluate(r.ids, distance="tree,geo", baseline=args.baseline, seed=seed, **common)
                row = {"k": k, "strategy": label, "seed": seed, "size": len(r.ids)}
                row["size_percentile"] = math.nan
                for m in MEASURES:
                    row[m] = e[m]
                    row[m + "_percentile"] = e[m + "_percentile"]
                rows.append(row)
            print(f"k={k} {label}: {(time.perf_counter() - t0) / args.reps:.2f} s per sample", flush=True)
    with results.open("w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]), delimiter="\t", lineterminator="\n")
        w.writeheader()
        for row in rows:
            w.writerow({k: (f"{v:.6g}" if isinstance(v, float) else v) for k, v in row.items()})
    write_summary(rows, args, world.label)


def perkins_cells(setting):
    return PERKINS_CELL_GRAMBANK if setting == "grambank" else PERKINS_CELL


def cell(values, scale, digits):
    vals = [v * scale for v in values if not math.isnan(v)]
    if not vals:
        return "–"
    mean = statistics.fmean(vals)
    sd = statistics.stdev(vals) if len(vals) > 1 else 0.0
    return f"{mean:.{digits}f} ± {sd:.{digits}f}"


def write_summary(rows, args, bundle) -> None:
    out = [
        f"# Strategies compared: {args.setting}",
        "",
        f"Generated by `analysis/comparison/compare.py --setting {args.setting}` on the bundle {bundle}:",
        f"{args.reps} samples per strategy and k (seeds 1 to {args.reps}), no other filters or caps, on",
        SETTINGS[args.setting][0] + ", with great-circle distance; mean ± standard",
        f"deviation over the samples. Percentiles are against {args.baseline} random samples of the same size",
        "from the same languages (0.5 is random; see docs/method/measures.md). A measure that does not apply",
        "(a geographic one for a language without coordinates, a within-family one for a sample with no two",
        "languages of one family) is left out of its mean; – means it applied to no sample. Genus and family",
        "coverage are in percent of the genera and families of the languages sampled from. `score` is the",
        "combined tree and geographic distance (`distance=tree,geo`). `perkins` uses cells of",
        ", ".join(f"{c}° for k = {k}" for k, c in perkins_cells(args.setting).items()) + "; `grid`, 10°"
        ", ".join(f"{c}° for k = {k}" for k, c in perkins_cells(args.setting).items()) + "; `grid`, 10°"
        + (", and 9° for k = 200 (10° gives only 183 occupied cells)." if args.setting == "grambank" else "."),
        "",
    ]
    for k in KS:
        sub = [r for r in rows if r["k"] == k]
        out += [f"## k = {k}", "", "| strategy | " + " | ".join(t[1] for t in TABLE) + " |",
                "| --- |" + " ---: |" * len(TABLE)]
        for label, _, _ in STRATEGIES:
            rs = [r for r in sub if r["strategy"] == label]
            out.append(f"| {label} | " + " | ".join(cell([r[m] for r in rs], s, d) for m, _, s, d in TABLE) + " |")
        out += ["", "Percentiles against random samples:", "",
                "| strategy | " + " | ".join(t[1] for t in TABLE) + " |", "| --- |" + " ---: |" * len(TABLE)]
        for label, _, _ in STRATEGIES:
            rs = [r for r in sub if r["strategy"] == label]
            out.append(f"| {label} | " + " | ".join(percentile(rs, m) for m, _, _, _ in TABLE) + " |")
        out.append("")
    (HERE / f"summary-{args.setting}.md").write_text("\n".join(out), encoding="utf-8")


def percentile(rs, m) -> str:
    vals = [v for r in rs if not math.isnan(v := r[m + "_percentile"])]
    return f"{statistics.fmean(vals):.2f}" if vals else "–"


if __name__ == "__main__":
    main()
