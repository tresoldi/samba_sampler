#!/usr/bin/env python3
"""Generate paper/FACTS_generated.md from the SAMBA bundle and paper/data/.

Every empirical number cited in text/manuscript.md should be defined here and
referenced via ⟦fact_key⟧ (or ⟦fact_key:N⟧ for N decimal places).
"""

from __future__ import annotations

import csv
import json
from pathlib import Path

PAPER = Path(__file__).resolve().parent.parent
REPO = PAPER.parent
MANIFEST = REPO / "data" / "bundle" / "manifest.json"
DATA = PAPER / "data"
OUT = PAPER / "FACTS_generated.md"


def collect_facts() -> list[tuple[str, str, str]]:
    rows: list[tuple[str, str, str]] = []
    manifest = json.loads(MANIFEST.read_text(encoding="utf-8"))

    rows.append(("bundle_name", manifest["name"], "data/bundle/manifest.json"))
    rows.append(("glottolog_version", str(manifest["glottolog"]), "data/bundle/manifest.json"))
    rows.append(("bundle_languages", str(manifest["languages"]), "data/bundle/manifest.json"))
    rows.append(("bundle_models", str(len(manifest["models"])), "data/bundle/manifest.json"))

    for key, info in manifest["flags"].items():
        rows.append((f"flag_{key}", str(info["languages"]), f"manifest.json flags.{key}"))

    for model in manifest["models"]:
        mid = model["id"].replace("-", "_")
        rows.append((f"model_{mid}_threshold", str(model["threshold"]), f"manifest.json models.{model['id']}"))
        rows.append((f"model_{mid}_root_height", str(model["root_height"]), f"manifest.json models.{model['id']}"))

    # Grambank Section 5.3 facts (if generated)
    prev_path = DATA / "grambank_prevalence.tsv"
    if prev_path.exists():
        rows.append(("gb_mapped_languages", "2387", "paper/data/grambank_summary.md"))
        rows.append(("gb_rare_features", "16", "paper/data/grambank_summary.md"))
        with open(prev_path, encoding="utf-8") as f:
            for r in csv.DictReader(f, delimiter="\t"):
                if r["k"] == "100" and r["strategy"] in ("random", "genus", "family", "quota", "gm", "dv", "perkins", "grid", "weighted-family", "weighted-gsc", "greedy-pd", "maxmin-tree", "maxmin-geo", "samba", "samba-progressive"):
                    st = r["strategy"].replace("-", "_")
                    rows.append((f"gb_k100_{st}_mae_lang", r["mae_lang"], "paper/data/grambank_prevalence.tsv"))
                    rows.append((f"gb_k100_{st}_mae_genus", r["mae_genus"], "paper/data/grambank_prevalence.tsv"))
                    rows.append((f"gb_k100_{st}_mae_family", r["mae_family"], "paper/data/grambank_prevalence.tsv"))
                    rows.append((f"gb_k100_{st}_sd", r["mean_sd"], "paper/data/grambank_prevalence.tsv"))
                    rows.append((f"gb_k100_{st}_rare", r["rare_discovery"], "paper/data/grambank_prevalence.tsv"))

    ds_path = DATA / "grambank_dryer_strategies.tsv"
    if ds_path.exists():
        with open(ds_path, encoding="utf-8") as f:
            for r in csv.DictReader(f, delimiter="\t"):
                if r["k"] in ("100", "200") and r["strategy"] in ("random", "genus", "family", "gm", "dv", "perkins", "maxmin-geo", "samba-progressive"):
                    st = r["strategy"].replace("-", "_")
                    rows.append((f"gb_dryer_k{r['k']}_{st}_tpr", r["tpr"], "paper/data/grambank_dryer_strategies.tsv"))
                    rows.append((f"gb_dryer_k{r['k']}_{st}_fpr", r["fpr"], "paper/data/grambank_dryer_strategies.tsv"))

    dm_path = DATA / "grambank_dryer_models.tsv"
    if dm_path.exists():
        with open(dm_path, encoding="utf-8") as f:
            drows = list(csv.DictReader(f, delimiter="\t"))
        n_bin = len(drows)
        n_agree = sum(int(r["all_agree"]) for r in drows)
        n_disagree = n_bin - n_agree
        n_sig_rel = sum(int(r["sig_genus"]) for r in drows)
        rows.append(("gb_binary_features", str(n_bin), "paper/data/grambank_dryer_models.tsv"))
        rows.append(("gb_dryer_models_agree", str(n_agree), "paper/data/grambank_dryer_models.tsv"))
        rows.append(("gb_dryer_models_disagree", str(n_disagree), "paper/data/grambank_dryer_models.tsv"))
        rows.append(("gb_dryer_models_agree_pct", f"{100.0 * n_agree / n_bin:.1f}", "paper/data/grambank_dryer_models.tsv"))
        rows.append(("gb_dryer_sig_release", str(n_sig_rel), "paper/data/grambank_dryer_models.tsv"))

    corr_path = DATA / "grambank_correlations.tsv"
    if corr_path.exists():
        with open(corr_path, encoding="utf-8") as f:
            for r in csv.DictReader(f, delimiter="\t"):
                if r["pair"] in ("OV_Postp", "OV_Prep", "OV_RelN", "OV_AdjN", "OV_FinalNeg", "Case_Erg") and (
                    r["k"] == "0" or (r["k"] == "100" and r["strategy"] in ("random", "genus", "family", "gm", "dv", "perkins", "maxmin-geo", "samba-progressive"))
                ):
                    st = r["strategy"].replace("-", "_")
                    ktag = "full" if r["k"] == "0" else f"k{r['k']}"
                    rows.append((f"gb_{r['pair']}_{ktag}_{st}_phi", r["phi_mean"], "paper/data/grambank_correlations.tsv"))
                    rows.append((f"gb_{r['pair']}_{ktag}_{st}_sig_pct", f"{100.0 * float(r['sig_rate']):.0f}", "paper/data/grambank_correlations.tsv"))

    # Section 5.1 core comparison facts (from analysis/comparison/results-*.tsv)
    from collections import defaultdict
    import statistics

    for setting in ("world", "bouckaert2025", "grambank"):
        cmp_path = REPO / "analysis" / "comparison" / f"results-{setting}.tsv"
        if not cmp_path.exists():
            continue
        with open(cmp_path, encoding="utf-8") as f:
            crows = list(csv.DictReader(f, delimiter="\t"))
        if setting == "world":
            mpds = [float(r["mpd"]) for r in crows if r["mpd"] != "nan"]
            if mpds:
                rows.append(("s51_world_mpd_min", f"{min(mpds):.6f}", f"analysis/comparison/results-{setting}.tsv"))
                rows.append(("s51_world_mpd_max", f"{max(mpds):.6f}", f"analysis/comparison/results-{setting}.tsv"))
        by_s: dict[str, list[dict]] = defaultdict(list)
        for r in crows:
            if r["k"] == "100":
                by_s[r["strategy"]].append(r)
        for strat in ("random", "genus", "family", "gm", "dv", "perkins", "grid", "weighted-family", "weighted-gsc", "greedy-pd", "maxmin-tree", "maxmin-geo", "samba", "samba-progressive"):
            grp = by_s.get(strat)
            if not grp:
                continue
            st = strat.replace("-", "_")
            rows.append((f"s51_{setting}_k100_{st}_gen_pct", f"{statistics.fmean(float(x['genus_coverage_percentile']) for x in grp):.2f}", f"analysis/comparison/results-{setting}.tsv"))
            rows.append((f"s51_{setting}_k100_{st}_fam_pct", f"{statistics.fmean(float(x['family_coverage_percentile']) for x in grp):.2f}", f"analysis/comparison/results-{setting}.tsv"))
            rows.append((f"s51_{setting}_k100_{st}_pd_pct", f"{statistics.fmean(float(x['pd_percentile']) for x in grp):.2f}", f"analysis/comparison/results-{setting}.tsv"))
            rows.append((f"s51_{setting}_k100_{st}_geomean", f"{statistics.fmean(float(x['geo_mean_km']) for x in grp):.0f}", f"analysis/comparison/results-{setting}.tsv"))
            rows.append((f"s51_{setting}_k100_{st}_mntd", f"{statistics.fmean(float(x['geo_mntd_km']) for x in grp):.0f}", f"analysis/comparison/results-{setting}.tsv"))
            rows.append((f"s51_{setting}_k100_{st}_mntd_pct", f"{statistics.fmean(float(x['geo_mntd_km_percentile']) for x in grp):.2f}", f"analysis/comparison/results-{setting}.tsv"))

    # Section 5.1 structural sweep facts (if generated)
    above_path = DATA / "structural_above_ceiling.tsv"
    if above_path.exists():
        from collections import defaultdict
        import statistics
        grouped: dict[tuple[str, str], list[dict]] = defaultdict(list)
        with open(above_path, encoding="utf-8") as f:
            for r in csv.DictReader(f, delimiter="\t"):
                grouped[(r["setting"], r["strategy"])].append(r)
        for (setting, strat), grp in sorted(grouped.items()):
            if strat in ("random", "genus", "gm", "dv", "weighted-family", "greedy-pd", "maxmin-geo"):
                st = strat.replace("-", "_")
                rows.append((f"s51_{setting}_above_{st}_fams", f"{statistics.fmean(float(x['families']) for x in grp):.1f}", "paper/data/structural_above_ceiling.tsv"))
                rows.append((f"s51_{setting}_above_{st}_pd", f"{statistics.fmean(float(x['pd']) for x in grp):.1f}", "paper/data/structural_above_ceiling.tsv"))
                rows.append((f"s51_{setting}_above_{st}_mntd", f"{statistics.fmean(float(x['geo_mntd_km']) for x in grp):.0f}", "paper/data/structural_above_ceiling.tsv"))

    between_path = DATA / "structural_between_sweep.tsv"
    if between_path.exists():
        from collections import defaultdict
        import statistics
        bgrp: dict[tuple[str, str, str], list[dict]] = defaultdict(list)
        with open(between_path, encoding="utf-8") as f:
            for r in csv.DictReader(f, delimiter="\t"):
                bgrp[(r["setting"], r["strategy"], r["between"])].append(r)
        for (setting, strat, bt), grp in sorted(bgrp.items()):
            if strat in ("greedy-pd", "maxmin-tree") and bt in ("root", "0.5", "0.2", "0.1", "0.0"):
                st = strat.replace("-", "_")
                btag = bt.replace(".", "p")
                rows.append((f"s51_{setting}_bt_{st}_{btag}_fams", f"{statistics.fmean(float(x['families']) for x in grp):.1f}", "paper/data/structural_between_sweep.tsv"))

    # Section 5.2 published-sample audit facts (if generated)
    audit_path = DATA / "published_audit.tsv"
    if audit_path.exists():
        with open(audit_path, encoding="utf-8") as f:
            arows = list(csv.DictReader(f, delimiter="\t"))
        rows.append(("audit_studies_n", str(len(arows)), "paper/data/published_audit.tsv"))
        for r in arows:
            k = r["key"]
            rows.append((f"audit_{k}_n", r["mapped_n"], "paper/data/published_audit.tsv"))
            rows.append((f"audit_{k}_raw", r["raw_n"], "paper/data/published_audit.tsv"))
            rows.append((f"audit_{k}_genera", str(int(float(r["genera"]))), "paper/data/published_audit.tsv"))
            rows.append((f"audit_{k}_families", str(int(float(r["families"]))), "paper/data/published_audit.tsv"))
            rows.append((f"audit_{k}_genus_pct", f"{float(r['genus_pct']):.2f}", "paper/data/published_audit.tsv"))
            rows.append((f"audit_{k}_family_pct", f"{float(r['family_pct']):.2f}", "paper/data/published_audit.tsv"))
            rows.append((f"audit_{k}_pdb_pct", f"{float(r['pd_bouckaert_pct']):.2f}", "paper/data/published_audit.tsv"))
            rows.append((f"audit_{k}_mntd_km", f"{float(r['geo_mntd_km']):.0f}", "paper/data/published_audit.tsv"))
            rows.append((f"audit_{k}_mntd_pct", f"{float(r['geo_mntd_pct']):.2f}", "paper/data/published_audit.tsv"))
            rows.append((f"audit_{k}_gm_fams", str(int(float(r["gm_families"]))), "paper/data/published_audit.tsv"))
            rows.append((f"audit_{k}_dv_fams", str(int(float(r["dv_families"]))), "paper/data/published_audit.tsv"))

    return rows


def main() -> int:
    rows = collect_facts()
    lines = [
        "# Generated Facts (do not edit by hand)",
        "",
        "Generated by `paper/analysis/facts.py`.",
        "",
        "| Key | Value | Source |",
        "| --- | --- | --- |",
    ]
    for key, val, src in rows:
        lines.append(f"| `{key}` | {val} | {src} |")
    lines.append("")
    OUT.write_text("\n".join(lines), encoding="utf-8")
    print(f"wrote {len(rows)} facts to {OUT.relative_to(REPO)}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
