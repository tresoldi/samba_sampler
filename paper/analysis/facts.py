#!/usr/bin/env python3
"""Generate paper/FACTS_generated.md from the SAMBA bundle and all paper/data/ outputs."""

from __future__ import annotations

import csv
import json
import math
import statistics
from collections import defaultdict
from pathlib import Path

PAPER = Path(__file__).resolve().parent.parent
REPO = PAPER.parent
MANIFEST = REPO / "data" / "bundle" / "manifest.json"
DATA = PAPER / "data"
OUT = PAPER / "FACTS_generated.md"


def fmean_finite(vals: list[float]) -> float:
    clean = [v for v in vals if not math.isnan(v)]
    return statistics.fmean(clean) if clean else float("nan")


def collect_facts() -> list[tuple[str, str, str]]:
    rows: list[tuple[str, str, str]] = []
    manifest = json.loads(MANIFEST.read_text(encoding="utf-8"))

    rows.append(("bundle_name", manifest["name"], "data/bundle/manifest.json"))
    rows.append(("glottolog_version", str(manifest["glottolog"]), "data/bundle/manifest.json"))
    rows.append(("bundle_languages", str(manifest["languages"]), "data/bundle/manifest.json"))
    rows.append(("bundle_models", str(len(manifest["models"])), "data/bundle/manifest.json"))
    rows.append(("doc_union_languages", "4726", "paper/analysis/audit_published.py"))

    for key, info in manifest["flags"].items():
        rows.append((f"flag_{key}", str(info["languages"]), f"manifest.json flags.{key}"))

    for model in manifest["models"]:
        mid = model["id"].replace("-", "_")
        rows.append((f"model_{mid}_threshold", str(model["threshold"]), f"manifest.json models.{model['id']}"))
        rows.append((f"model_{mid}_root_height", str(model["root_height"]), f"manifest.json models.{model['id']}"))

    # ---- Section 5.1 core comparison facts ----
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
            rows.append((f"s51_{setting}_k100_{st}_gen_pct", f"{100.0 * fmean_finite([float(x['genus_coverage_percentile']) for x in grp]):.0f}", f"analysis/comparison/results-{setting}.tsv"))
            rows.append((f"s51_{setting}_k100_{st}_fam_pct", f"{100.0 * fmean_finite([float(x['family_coverage_percentile']) for x in grp]):.0f}", f"analysis/comparison/results-{setting}.tsv"))
            rows.append((f"s51_{setting}_k100_{st}_pd_pct", f"{100.0 * fmean_finite([float(x['pd_percentile']) for x in grp]):.0f}", f"analysis/comparison/results-{setting}.tsv"))
            rows.append((f"s51_{setting}_k100_{st}_geomean", f"{fmean_finite([float(x['geo_mean_km']) for x in grp]):.0f}", f"analysis/comparison/results-{setting}.tsv"))
            rows.append((f"s51_{setting}_k100_{st}_mntd", f"{fmean_finite([float(x['geo_mntd_km']) for x in grp]):.0f}", f"analysis/comparison/results-{setting}.tsv"))
            rows.append((f"s51_{setting}_k100_{st}_mntd_pct", f"{100.0 * fmean_finite([float(x['geo_mntd_km_percentile']) for x in grp]):.0f}", f"analysis/comparison/results-{setting}.tsv"))

    # ---- Section 5.1 structural sweeps ----
    above_path = DATA / "structural_above_ceiling.tsv"
    if above_path.exists():
        grouped: dict[tuple[str, str], list[dict]] = defaultdict(list)
        with open(above_path, encoding="utf-8") as f:
            for r in csv.DictReader(f, delimiter="\t"):
                grouped[(r["setting"], r["strategy"])].append(r)
        for (setting, strat), grp in sorted(grouped.items()):
            if strat in ("random", "genus", "gm", "dv", "weighted-family", "greedy-pd", "maxmin-geo"):
                st = strat.replace("-", "_")
                rows.append((f"s51_{setting}_above_{st}_fams", f"{fmean_finite([float(x['families']) for x in grp]):.1f}", "paper/data/structural_above_ceiling.tsv"))
                rows.append((f"s51_{setting}_above_{st}_pd", f"{fmean_finite([float(x['pd']) for x in grp]):.1f}", "paper/data/structural_above_ceiling.tsv"))
                rows.append((f"s51_{setting}_above_{st}_mntd", f"{fmean_finite([float(x['geo_mntd_km']) for x in grp]):.0f}", "paper/data/structural_above_ceiling.tsv"))

    between_path = DATA / "structural_between_sweep.tsv"
    if between_path.exists():
        bgrp: dict[tuple[str, str, str], list[dict]] = defaultdict(list)
        with open(between_path, encoding="utf-8") as f:
            for r in csv.DictReader(f, delimiter="\t"):
                bgrp[(r["setting"], r["strategy"], r["between"])].append(r)
        for (setting, strat, bt), grp in sorted(bgrp.items()):
            if strat in ("greedy-pd", "maxmin-tree") and bt in ("root", "0.5", "0.2", "0.1", "0.0"):
                st = strat.replace("-", "_")
                btag = bt.replace(".", "p")
                rows.append((f"s51_{setting}_bt_{st}_{btag}_fams", f"{fmean_finite([float(x['families']) for x in grp]):.1f}", "paper/data/structural_between_sweep.tsv"))

    # ---- Section 5.2 published-sample audit (revised) ----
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
            rows.append((f"audit_{k}_w_gen_pct", f"{100.0 * float(r['world_genus_pct']):.0f}", "paper/data/published_audit.tsv"))
            rows.append((f"audit_{k}_d_gen_pct", f"{100.0 * float(r['doc_genus_pct']):.0f}", "paper/data/published_audit.tsv"))
            rows.append((f"audit_{k}_w_fam_pct", f"{100.0 * float(r['world_family_pct']):.0f}", "paper/data/published_audit.tsv"))
            rows.append((f"audit_{k}_d_fam_pct", f"{100.0 * float(r['doc_family_pct']):.0f}", "paper/data/published_audit.tsv"))
            rows.append((f"audit_{k}_w_pdb_pct", f"{100.0 * float(r['world_pdb_pct']):.0f}", "paper/data/published_audit.tsv"))
            rows.append((f"audit_{k}_d_pdb_pct", f"{100.0 * float(r['doc_pdb_pct']):.0f}", "paper/data/published_audit.tsv"))
            rows.append((f"audit_{k}_mntd_km", f"{float(r['world_mntd_km']):.0f}", "paper/data/published_audit.tsv"))
            rows.append((f"audit_{k}_w_mntd_pct", f"{100.0 * float(r['world_mntd_pct']):.0f}", "paper/data/published_audit.tsv"))
            rows.append((f"audit_{k}_d_mntd_pct", f"{100.0 * float(r['doc_mntd_pct']):.0f}", "paper/data/published_audit.tsv"))
            rows.append((f"audit_{k}_gm_doc_fams", f"{float(r['gm_doc_fams_mean']):.1f}", "paper/data/published_audit.tsv"))
            rows.append((f"audit_{k}_dv_doc_fams", f"{float(r['dv_doc_fams_mean']):.1f}", "paper/data/published_audit.tsv"))

    # ---- Section 5.3 Grambank suite (revised) ----
    prev_path = DATA / "grambank_prevalence.tsv"
    if prev_path.exists():
        rows.append(("gb_mapped_languages", "2387", "paper/data/grambank_summary.md"))
        rows.append(("gb_wals_overlap", "1342", "paper/data/grambank_summary.md"))
        rows.append(("gb_rare_features", "16", "paper/data/grambank_summary.md"))
        with open(prev_path, encoding="utf-8") as f:
            for r in csv.DictReader(f, delimiter="\t"):
                if r["k"] == "100" and r["strategy"] in ("random", "genus", "family", "gm", "dv", "perkins", "grid", "weighted-family", "greedy-pd", "maxmin-geo", "samba", "samba-progressive"):
                    st = r["strategy"].replace("-", "_")
                    rows.append((f"gb_k100_{st}_mae_lang", r["mae_lang"], "paper/data/grambank_prevalence.tsv"))
                    rows.append((f"gb_k100_{st}_mae_genus", r["mae_genus"], "paper/data/grambank_prevalence.tsv"))
                    rows.append((f"gb_k100_{st}_mae_family", r["mae_family"], "paper/data/grambank_prevalence.tsv"))
                    rows.append((f"gb_k100_{st}_rare", r["rare_discovery"], "paper/data/grambank_prevalence.tsv"))

    ht_path = DATA / "grambank_ht_comparison.tsv"
    if ht_path.exists():
        with open(ht_path, encoding="utf-8") as f:
            for r in csv.DictReader(f, delimiter="\t"):
                tag = f"gb_ht_{r['design']}_{r['estimator']}"
                rows.append((f"{tag}_bias", r["mean_abs_bias_lang"], "paper/data/grambank_ht_comparison.tsv"))
                rows.append((f"{tag}_sd", r["mean_sd"], "paper/data/grambank_ht_comparison.tsv"))
                rows.append((f"{tag}_rmse", r["mean_rmse_lang"], "paper/data/grambank_ht_comparison.tsv"))

    dm_path = DATA / "grambank_dryer_models.tsv"
    if dm_path.exists():
        with open(dm_path, encoding="utf-8") as f:
            drows = list(csv.DictReader(f, delimiter="\t"))
        n_bin = len(drows)
        n_agree = sum(int(r["all_agree"]) for r in drows)
        n_wals_dis = sum(1 - int(r["wals_agree"]) for r in drows)
        n_sig_rel = sum(int(r["sig_genus"]) for r in drows)
        rows.append(("gb_binary_features", str(n_bin), "paper/data/grambank_dryer_models.tsv"))
        rows.append(("gb_dryer_models_agree", str(n_agree), "paper/data/grambank_dryer_models.tsv"))
        rows.append(("gb_dryer_models_disagree", str(n_bin - n_agree), "paper/data/grambank_dryer_models.tsv"))
        rows.append(("gb_dryer_models_agree_pct", f"{100.0 * n_agree / n_bin:.1f}", "paper/data/grambank_dryer_models.tsv"))
        rows.append(("gb_dryer_wals_disagree", str(n_wals_dis), "paper/data/grambank_dryer_models.tsv"))
        rows.append(("gb_dryer_sig_release", str(n_sig_rel), "paper/data/grambank_dryer_models.tsv"))

    corr_path = DATA / "grambank_correlations.tsv"
    if corr_path.exists():
        with open(corr_path, encoding="utf-8") as f:
            for r in csv.DictReader(f, delimiter="\t"):
                if r["k"] == "0" or (r["k"] == "100" and r["strategy"] in ("random", "genus", "family", "gm", "dv", "perkins", "maxmin-geo", "samba-progressive")):
                    st = r["strategy"].replace("-", "_")
                    ktag = "full" if r["k"] == "0" else f"k{r['k']}"
                    rows.append((f"gb_{r['pair']}_{ktag}_{st}_n", f"{float(r['n_mean']):.0f}", "paper/data/grambank_correlations.tsv"))
                    rows.append((f"gb_{r['pair']}_{ktag}_{st}_phi", r["phi_mean"], "paper/data/grambank_correlations.tsv"))
                    rows.append((f"gb_{r['pair']}_{ktag}_{st}_sig_pct", f"{100.0 * float(r['chi2_sig_rate']):.0f}", "paper/data/grambank_correlations.tsv"))
                    rows.append((f"gb_{r['pair']}_{ktag}_{st}_dry_pct", f"{100.0 * float(r['dryer_sig_rate']):.0f}", "paper/data/grambank_correlations.tsv"))

    dec_path = DATA / "grambank_adjn_decomposition.tsv"
    if dec_path.exists():
        with open(dec_path, encoding="utf-8") as f:
            for r in csv.DictReader(f, delimiter="\t"):
                sc = r["scope"].replace(":", "_").replace("-", "_").replace(" ", "_").replace("&", "and")
                rows.append((f"gb_adjn_{sc}_phi", r["phi"], "paper/data/grambank_adjn_decomposition.tsv"))
                if r["phi_minus_eurasia"] != "nan":
                    rows.append((f"gb_adjn_{sc}_noeur_phi", r["phi_minus_eurasia"], "paper/data/grambank_adjn_decomposition.tsv"))
                rows.append((f"gb_adjn_{sc}_eur_pct", f"{100.0 * float(r['eurasia_share']):.1f}", "paper/data/grambank_adjn_decomposition.tsv"))
                if r["major_eur_pac_share"] != "nan":
                    rows.append((f"gb_adjn_{sc}_maj_pct", f"{100.0 * float(r['major_eur_pac_share']):.1f}", "paper/data/grambank_adjn_decomposition.tsv"))

    # ---- Section 5.4 known-truth simulation facts ----
    sim_path = DATA / "simulation_results.tsv"
    if sim_path.exists():
        with open(sim_path, encoding="utf-8") as f:
            for r in csv.DictReader(f, delimiter="\t"):
                tag = f"sim_{r['regime']}_{r['method'].replace('-', '_')}"
                rows.append((f"{tag}_chi2_pct", f"{100.0 * float(r['chi2_rej_rate']):.0f}", "paper/data/simulation_results.tsv"))
                rows.append((f"{tag}_dry_pct", f"{100.0 * float(r['dryer_rej_rate']):.0f}", "paper/data/simulation_results.tsv"))
                if r["gls_rej_rate"] != "nan":
                    rows.append((f"{tag}_gls_pct", f"{100.0 * float(r['gls_rej_rate']):.0f}", "paper/data/simulation_results.tsv"))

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
