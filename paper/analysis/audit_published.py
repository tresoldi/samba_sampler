#!/usr/bin/env python3
"""Section 5.2 empirical audit (revised): evaluating 16 publicly archived CLDF
typological datasets against BOTH:
  (a) the full Glottolog 5.3 world inventory (7,674 languages), and
  (b) a documentation-restricted universe (languages present in at least one
      of WALS, Grambank, PHOIBLE, or Lexibank),
with 20-seed feasible GM and DV distributions drawn from the documented
universe, explicit goal classification for every study, and a full mapping
and exclusion ledger.

Outputs (written to paper/data/):
  - published_audit.tsv
  - published_audit_ledger.tsv
  - published_audit_summary.md
"""

from __future__ import annotations

import csv
import statistics
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parent.parent.parent
DATA = REPO / "paper" / "data"
SAMP_DIR = DATA / "samples"

sys.path.insert(0, str(REPO / "python"))
import samba_sampler as samba  # noqa: E402

BASELINE = 500
FEASIBLE_SEEDS = range(1, 21)


def load_bundle_info() -> tuple[set[str], set[str]]:
    all_ids = set()
    doc_ids = set()
    with open(REPO / "data" / "bundle" / "languages.tsv", encoding="utf-8") as f:
        for row in csv.DictReader(f, delimiter="\t"):
            gid = row["id"]
            all_ids.add(gid)
            if any(row.get(col) == "1" for col in ("wals", "grambank", "phoible", "lexibank")):
                doc_ids.add(gid)
    return all_ids, doc_ids


def extract_glottocodes(path: Path, filter_fn=None) -> tuple[int, int, int, list[str]]:
    """Return (raw_rows, missing_gc, duplicate_gc, unique_ordered_gcs)."""
    raw = missing_gc = dup_gc = 0
    seen = set()
    ordered = []
    with open(path, encoding="utf-8") as f:
        for row in csv.DictReader(f):
            if filter_fn and not filter_fn(row):
                continue
            raw += 1
            gc = (row.get("Glottocode") or row.get("glottocode") or "").strip()
            if not gc:
                missing_gc += 1
                continue
            if gc in seen:
                dup_gc += 1
                continue
            seen.add(gc)
            ordered.append(gc)
    return raw, missing_gc, dup_gc, ordered


def main() -> int:
    bundle_ids, doc_ids = load_bundle_info()
    doc_ids_arg = ",".join(sorted(doc_ids))
    world = samba.load()
    print(f"World inventory: {len(bundle_ids)} languages; documented union (WALS|Grambank|PHOIBLE|Lexibank): {len(doc_ids)}")

    # (key, label, goal_type, filename, filter_fn)
    # goal_type: "global_sample" | "targeted_diachronic" | "corpus_database"
    specs = [
        ("wals_100", "WALS 100 (Dryer & Haspelmath 2013)", "global_sample", "wals-2020.4-languages.csv", lambda r: r.get("Samples_100") == "true"),
        ("wals_200", "WALS 200 (Dryer & Haspelmath 2013)", "global_sample", "wals-2020.4-languages.csv", lambda r: r.get("Samples_200") == "true"),
        ("nichols_1992", "Nichols (1992)", "global_sample", "nicholsdiversity-languages.csv", None),
        ("sinnemaki_2010", "Sinnemäki (2010)", "global_sample", "sinnemakizeromarking-languages.csv", None),
        ("dryer_2018", "Dryer (2018)", "global_sample", "dryerorder-languages.csv", None),
        ("easterday_2019", "Easterday (2019)", "global_sample", "easterdaysyllablestructure-languages.csv", None),
        ("tang_her_2019", "Tang & Her (2019)", "global_sample", "tangclassifiers-languages.csv", None),
        ("inglese_2023", "Inglese (2023)", "global_sample", "inglesemiddlevoice-languages.csv", None),
        ("haspelmath_1997", "Haspelmath (1997, 40-lang in-depth)", "targeted_diachronic", "haspelmathindefpro-languages.csv", None),
        ("levshina_2021", "Levshina (2021)", "targeted_diachronic", "levshinadifferentialmarking-languages.csv", None),
        ("serzant_janic_2021", "Seržant & Janic (2021)", "targeted_diachronic", "serzantjanicantipassives-languages.csv", None),
        ("veselinova_2022", "Veselinova (2022, within-family)", "targeted_diachronic", "veselinovanegex-languages.csv", None),
        ("jacques_2023", "Jacques (2023)", "targeted_diachronic", "jacquesestimative-languages.csv", None),
        ("lapsyd", "LAPSyD (Maddieson et al. 2013)", "corpus_database", "lapsyd-languages.csv", None),
        ("teddi_2022", "TeDDi Sample (Moran et al. 2022)", "corpus_database", "TeDDi_sample-languages.csv", None),
        ("doreco_2022", "DoReCo (Seifart et al. 2022)", "corpus_database", "doreco-languages.csv", None),
    ]

    rows = []
    ledger = []
    for key, label, goal, fname, fn in specs:
        path = SAMP_DIR / fname
        raw_n, miss_gc, dup_gc, gcs = extract_glottocodes(path, fn)
        mapped = [g for g in gcs if g in bundle_ids]
        unmapped = [g for g in gcs if g not in bundle_ids]
        in_doc = [g for g in mapped if g in doc_ids]
        k = len(mapped)

        # World-inventory baselines (7,674)
        ev_w = world.evaluate(mapped, distance="tree,geo", baseline=BASELINE, seed=1)
        ev_b = world.evaluate(
            mapped, distance="tree,geo", tree="bouckaert2025", genus="genus.bouckaert2025", baseline=BASELINE, seed=1
        )
        # Documentation-restricted baselines (evaluated against WALS|Grambank|PHOIBLE|Lexibank union)
        excl_doc_arg = ",".join(sorted(bundle_ids - (doc_ids | set(mapped))))
        ev_dw = world.evaluate(mapped, exclude=excl_doc_arg, distance="tree,geo", baseline=BASELINE, seed=1)
        ev_db = world.evaluate(
            mapped, exclude=excl_doc_arg, distance="tree,geo", tree="bouckaert2025", genus="genus.bouckaert2025", baseline=BASELINE, seed=1
        )

        # 20-seed feasible GM and DV distributions from the documented universe
        gm_fams, dv_fams = [], []
        for s in FEASIBLE_SEEDS:
            gm_fams.append(world.evaluate(world.sample("gm", k=k, seed=s, ids=doc_ids_arg).ids)["families"])
            dv_fams.append(world.evaluate(world.sample("dv", k=k, seed=s, ids=doc_ids_arg).ids)["families"])

        rows.append({
            "key": key,
            "label": label,
            "goal": goal,
            "raw_n": raw_n,
            "mapped_n": k,
            "in_doc_n": len(in_doc),
            "genera": ev_w["genera"],
            "families": ev_w["families"],
            "world_genus_pct": ev_w["genera_percentile"],
            "world_family_pct": ev_w["families_percentile"],
            "world_pdb_pct": ev_b["pd_percentile"],
            "world_mntd_km": ev_w["geo_mntd_km"],
            "world_mntd_pct": ev_w["geo_mntd_km_percentile"],
            "doc_genus_pct": ev_dw["genera_percentile"],
            "doc_family_pct": ev_dw["families_percentile"],
            "doc_pdb_pct": ev_db["pd_percentile"],
            "doc_mntd_pct": ev_dw["geo_mntd_km_percentile"],
            "gm_doc_fams_mean": statistics.fmean(gm_fams),
            "gm_doc_fams_sd": statistics.stdev(gm_fams),
            "dv_doc_fams_mean": statistics.fmean(dv_fams),
            "dv_doc_fams_sd": statistics.stdev(dv_fams),
        })
        ledger.append({
            "key": key,
            "label": label,
            "raw_rows": raw_n,
            "missing_glottocode": miss_gc,
            "duplicate_glottocode": dup_gc,
            "unmapped_to_glottolog53": len(unmapped),
            "mapped_n": k,
            "in_documented_union": len(in_doc),
        })
        print(
            f"{label:38s} [{goal:19s}] n={k:4d}/{raw_n:<4d}  "
            f"fam={ev_w['families']:3.0f} (w={ev_w['families_percentile']:.2f}, d={ev_dw['families_percentile']:.2f})  "
            f"PD_b(w={ev_b['pd_percentile']:.2f}, d={ev_db['pd_percentile']:.2f})  "
            f"geoMNTD(w={ev_w['geo_mntd_km_percentile']:.2f}, d={ev_dw['geo_mntd_km_percentile']:.2f})",
            flush=True,
        )

    with open(DATA / "published_audit.tsv", "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys()), delimiter="\t")
        w.writeheader()
        for r in rows:
            w.writerow({k: f"{v:.6g}" if isinstance(v, float) else v for k, v in r.items()})

    with open(DATA / "published_audit_ledger.tsv", "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(ledger[0].keys()), delimiter="\t")
        w.writeheader()
        for r in ledger:
            w.writerow(r)

    lines = [
        "# Audit of 16 Published CLDF Typological Datasets (Section 5.2, Revised)",
        "",
        f"Evaluated against {BASELINE} random baselines on (a) the full Glottolog 5.3 inventory ({len(bundle_ids)} languages) and (b) the documented union of WALS, Grambank, PHOIBLE, and Lexibank ({len(doc_ids)} languages). GM and DV reference family counts are means ± SD over 20 seeds drawn from the documented union.",
        "",
        "| study | goal | n (mapped/raw) | genera (w/doc pct) | families (w/doc pct) | PD_b (w/doc pct) | geo MNTD km (w/doc pct) | GM doc fams | DV doc fams |",
        "| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |",
    ]
    for r in rows:
        lines.append(
            f"| {r['label']} | {r['goal']} | {r['mapped_n']}/{r['raw_n']} | "
            f"{r['genera']:.0f} ({r['world_genus_pct']:.2f}/{r['doc_genus_pct']:.2f}) | "
            f"{r['families']:.0f} ({r['world_family_pct']:.2f}/{r['doc_family_pct']:.2f}) | "
            f"{r['world_pdb_pct']:.2f}/{r['doc_pdb_pct']:.2f} | "
            f"{r['world_mntd_km']:.0f} ({r['world_mntd_pct']:.2f}/{r['doc_mntd_pct']:.2f}) | "
            f"{r['gm_doc_fams_mean']:.1f} ± {r['gm_doc_fams_sd']:.1f} | "
            f"{r['dv_doc_fams_mean']:.1f} ± {r['dv_doc_fams_sd']:.1f} |"
        )
    (DATA / "published_audit_summary.md").write_text("\n".join(lines) + "\n", encoding="utf-8")
    print(f"\nWrote revised audit and ledger to {DATA.relative_to(REPO)}/")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
