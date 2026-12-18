#!/usr/bin/env python3
"""Section 5.2 empirical audit: evaluating 16 published typological samples
against universe-matched random baselines (500 replicates) on Glottolog 5.3
(`glottolog-asjp` and `bouckaert2025`).

Outputs (written to paper/data/):
  - published_audit.tsv
  - published_audit_summary.md
"""

from __future__ import annotations

import csv
import math
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parent.parent.parent
DATA = REPO / "paper" / "data"
SAMP_DIR = DATA / "samples"

sys.path.insert(0, str(REPO / "python"))
import samba_sampler as samba  # noqa: E402

BASELINE = 500


def load_bundle_ids() -> set[str]:
    ids = set()
    with open(REPO / "data" / "bundle" / "languages.tsv", encoding="utf-8") as f:
        for row in csv.DictReader(f, delimiter="\t"):
            ids.add(row["id"])
    return ids


def extract_glottocodes(path: Path, filter_fn=None) -> tuple[int, list[str]]:
    raw = 0
    seen = set()
    ordered = []
    with open(path, encoding="utf-8") as f:
        for row in csv.DictReader(f):
            if filter_fn and not filter_fn(row):
                continue
            raw += 1
            gc = (row.get("Glottocode") or row.get("glottocode") or "").strip()
            if gc and gc not in seen:
                seen.add(gc)
                ordered.append(gc)
    return raw, ordered


def main() -> int:
    bundle_ids = load_bundle_ids()
    world = samba.load()

    # (key, citation, kind, filename, optional filter_fn)
    specs = [
        ("wals_100", "WALS 100 (Dryer & Haspelmath 2013)", "canonical", "wals-2020.4-languages.csv", lambda r: r.get("Samples_100") == "true"),
        ("wals_200", "WALS 200 (Dryer & Haspelmath 2013)", "canonical", "wals-2020.4-languages.csv", lambda r: r.get("Samples_200") == "true"),
        ("nichols_1992", "Nichols (1992)", "canonical", "nicholsdiversity-languages.csv", None),
        ("haspelmath_1997", "Haspelmath (1997)", "canonical", "haspelmathindefpro-languages.csv", None),
        ("sinnemaki_2010", "Sinnemäki (2010)", "canonical", "sinnemakizeromarking-languages.csv", None),
        ("dryer_2018", "Dryer (2018)", "canonical", "dryerorder-languages.csv", None),
        ("lapsyd", "LAPSyD (Maddieson et al. 2013)", "canonical", "lapsyd-languages.csv", None),
        ("easterday_2019", "Easterday (2019)", "recent", "easterdaysyllablestructure-languages.csv", None),
        ("tang_her_2019", "Tang & Her (2019)", "recent", "tangclassifiers-languages.csv", None),
        ("levshina_2021", "Levshina (2021)", "recent", "levshinadifferentialmarking-languages.csv", None),
        ("serzant_janic_2021", "Seržant & Janic (2021)", "recent", "serzantjanicantipassives-languages.csv", None),
        ("veselinova_2022", "Veselinova (2022)", "recent", "veselinovanegex-languages.csv", None),
        ("teddi_2022", "TeDDi Sample (Moran et al. 2022)", "recent", "TeDDi_sample-languages.csv", None),
        ("doreco_2022", "DoReCo (Seifart et al. 2022)", "recent", "doreco-languages.csv", None),
        ("inglese_2023", "Inglese (2023)", "recent", "inglesemiddlevoice-languages.csv", None),
        ("jacques_2023", "Jacques (2023)", "recent", "jacquesestimative-languages.csv", None),
    ]

    rows = []
    for key, label, kind, fname, fn in specs:
        path = SAMP_DIR / fname
        raw_n, gcs = extract_glottocodes(path, fn)
        mapped = [g for g in gcs if g in bundle_ids]
        ev_w = world.evaluate(mapped, distance="tree,geo", baseline=BASELINE, seed=1)
        ev_b = world.evaluate(
            mapped,
            distance="tree,geo",
            tree="bouckaert2025",
            genus="genus.bouckaert2025",
            baseline=BASELINE,
            seed=1,
        )
        # Same-size reference draws from gm and dv (single deterministic seed=1 for quick contrast)
        k = len(mapped)
        ev_gm = world.evaluate(world.sample("gm", k=k, seed=1).ids, distance="tree,geo")
        ev_dv = world.evaluate(world.sample("dv", k=k, seed=1).ids, distance="tree,geo")

        rows.append({
            "key": key,
            "label": label,
            "kind": kind,
            "raw_n": raw_n,
            "mapped_n": k,
            "genera": ev_w["genera"],
            "families": ev_w["families"],
            "macroareas": ev_w["macroareas"],
            "genus_pct": ev_w["genera_percentile"],
            "family_pct": ev_w["families_percentile"],
            "pd": ev_w["pd"],
            "pd_pct": ev_w["pd_percentile"],
            "pd_bouckaert": ev_b["pd"],
            "pd_bouckaert_pct": ev_b["pd_percentile"],
            "geo_mean_km": ev_w["geo_mean_km"],
            "geo_mean_pct": ev_w["geo_mean_km_percentile"],
            "geo_mntd_km": ev_w["geo_mntd_km"],
            "geo_mntd_pct": ev_w["geo_mntd_km_percentile"],
            "gm_families": ev_gm["families"],
            "dv_families": ev_dv["families"],
        })
        print(
            f"{label:36s} n={k:4d}/{raw_n:<4d}  "
            f"fam={ev_w['families']:3.0f} (p={ev_w['families_percentile']:.2f})  "
            f"gen={ev_w['genera']:3.0f} (p={ev_w['genera_percentile']:.2f})  "
            f"PD_b={ev_b['pd_percentile']:.2f}  geoMNTD={ev_w['geo_mntd_km']:5.0f}km (p={ev_w['geo_mntd_km_percentile']:.2f})",
            flush=True,
        )

    with open(DATA / "published_audit.tsv", "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys()), delimiter="\t")
        w.writeheader()
        for r in rows:
            w.writerow({k: f"{v:.6g}" if isinstance(v, float) else v for k, v in r.items()})

    lines = [
        "# Audit of Published Typological Samples (Section 5.2)",
        "",
        f"Evaluated against {BASELINE} unconstrained random samples of the same size from Glottolog 5.3 (`glottolog-asjp` and `bouckaert2025`).",
        "",
        "| study | kind | n (mapped/raw) | genera (pct) | families (pct) | PD_b pct | geo MNTD km (pct) | GM fams | DV fams |",
        "| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |",
    ]
    for r in rows:
        lines.append(
            f"| {r['label']} | {r['kind']} | {r['mapped_n']}/{r['raw_n']} | "
            f"{r['genera']:.0f} ({r['genus_pct']:.2f}) | {r['families']:.0f} ({r['family_pct']:.2f}) | "
            f"{r['pd_bouckaert_pct']:.2f} | {r['geo_mntd_km']:.0f} ({r['geo_mntd_pct']:.2f}) | "
            f"{r['gm_families']:.0f} | {r['dv_families']:.0f} |"
        )
    (DATA / "published_audit_summary.md").write_text("\n".join(lines) + "\n", encoding="utf-8")
    print(f"\nWrote audit results to {DATA.relative_to(REPO)}/")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
