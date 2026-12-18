#!/usr/bin/env python3
"""Section 5.3 empirical suite: sensitivity of typological inference on Grambank v1.0.3.

Three experiments across 15 SAMBA strategy configurations, k in {50, 100, 200},
50 deterministic seeds each, on the 2,387 Grambank v1.0.3 languages matched
directly to Glottolog 5.3 in the glottogenera-1.5.0 bundle:

  1. Univariate prevalence (all 189 binary features): bias/MAE against raw
     language, genus-mean, and family-mean estimands; sampling SD; and
     rare-feature discovery rate (variety sampling).
  2. Dryer's (1989, 1992) area test: sensitivity across genus models
     (glottolog-asjp, bouckaert2025, upgma-asjp, nj-asjp) on the full Grambank
     universe, and reproduction rate across sampling strategies.
  3. Ten classic bivariate typological correlations (Greenbergian word-order
     harmonies, case/ergativity, and Dryer's AdjN–OV non-universal): phi
     correlation, sign stability, and p < 0.05 rate across strategies.

Outputs (written to paper/data/):
  - grambank_prevalence.tsv
  - grambank_dryer_models.tsv
  - grambank_dryer_strategies.tsv
  - grambank_correlations.tsv
  - grambank_summary.md
"""

from __future__ import annotations

import csv
import math
import sys
from collections import Counter, defaultdict
from pathlib import Path

REPO = Path(__file__).resolve().parent.parent.parent
PAPER = REPO / "paper"
DATA = PAPER / "data"
GB_DIR = DATA / "grambank"

sys.path.insert(0, str(REPO / "python"))
import samba_sampler as samba  # noqa: E402

SEEDS = range(1, 51)
KS = (50, 100, 200)

# Same 15 strategy configurations as analysis/comparison/compare.py
def strategies_for_k(k: int) -> list[tuple[str, str, dict]]:
    perkins_cell = {50: 15, 100: 7, 200: 2}[k]
    grid_cell = 9 if k == 200 else 10
    return [
        ("random", "random", {}),
        ("genus", "genus", {}),
        ("family", "family", {}),
        ("quota", "quota", {}),
        ("gm", "gm", {}),
        ("dv", "dv", {}),
        ("perkins", "perkins", {"cell": perkins_cell}),
        ("grid", "grid", {"cell": grid_cell}),
        ("weighted-family", "weighted", {"weighting": "family"}),
        ("weighted-gsc", "weighted", {"weighting": "gsc"}),
        ("greedy-pd", "greedy-pd", {}),
        ("maxmin-tree", "maxmin", {"distance": "tree"}),
        ("maxmin-geo", "maxmin", {"distance": "geo"}),
        ("samba", "samba", {"distance": "tree,geo", "candidates": 200}),
        ("samba-progressive", "samba-progressive", {"distance": "tree,geo"}),
    ]


# 10 classic bivariate pairs: (label, feat_a, pos_a, feat_b, pos_b)
CLASSIC_PAIRS = [
    ("OV_Postp", "GB133", "1", "GB075", "1"),
    ("OV_Prep", "GB133", "1", "GB074", "1"),
    ("OV_GenN", "GB133", "1", "GB065", "1"),
    ("OV_RelN", "GB133", "1", "GB328", "1"),
    ("OV_Case", "GB133", "1", "GB070", "1"),
    ("OV_FinalNeg", "GB133", "1", "GB137", "1"),
    ("OV_AdjN", "GB133", "1", "GB193", "1"),
    ("VInit_Prep", "GB131", "1", "GB074", "1"),
    ("Case_Erg", "GB070", "1", "GB409", "1"),
    ("DemN_NumN", "GB025", "1", "GB024", "1"),
]


def load_bundle_meta() -> dict[str, dict[str, str]]:
    meta = {}
    with open(REPO / "data" / "bundle" / "languages.tsv", encoding="utf-8") as f:
        for row in csv.DictReader(f, delimiter="\t"):
            meta[row["id"]] = row
    return meta


def load_grambank(bundle_meta: dict[str, dict[str, str]]):
    params = {}
    with open(GB_DIR / "parameters.csv", encoding="utf-8") as f:
        for row in csv.DictReader(f):
            params[row["ID"]] = row["Name"]

    # values[param][lang_id] = state string
    values: dict[str, dict[str, str]] = defaultdict(dict)
    states: dict[str, set[str]] = defaultdict(set)
    langs = set()
    with open(GB_DIR / "values.csv", encoding="utf-8") as f:
        for row in csv.DictReader(f):
            v = row["Value"]
            lid = row["Language_ID"]
            if v == "?" or not v or lid not in bundle_meta:
                continue
            if bundle_meta[lid]["grambank"] != "1":
                continue
            pid = row["Parameter_ID"]
            values[pid][lid] = v
            states[pid].add(v)
            langs.add(lid)

    binary_params = sorted(p for p, s in states.items() if s <= {"0", "1"})
    return sorted(langs), params, values, binary_params


def group_mean(val_map: dict[str, str], meta: dict[str, dict[str, str]], col: str) -> float:
    by_g: dict[str, list[int]] = defaultdict(list)
    for lid, v in val_map.items():
        g = meta[lid][col] or lid
        by_g[g].append(1 if v == "1" else 0)
    return sum(sum(xs) / len(xs) for xs in by_g.values()) / len(by_g)


def eta_squared(val_map: dict[str, str], meta: dict[str, dict[str, str]], col: str) -> float:
    ys = [1.0 if v == "1" else 0.0 for v in val_map.values()]
    n = len(ys)
    if n < 2:
        return float("nan")
    mu = sum(ys) / n
    sst = sum((y - mu) ** 2 for y in ys)
    if sst == 0.0:
        return 0.0
    by_g: dict[str, list[float]] = defaultdict(list)
    for lid, v in val_map.items():
        g = (meta[lid][col] or lid).split(";")[0]
        by_g[g].append(1.0 if v == "1" else 0.0)
    ssb = sum(len(xs) * (sum(xs) / len(xs) - mu) ** 2 for xs in by_g.values())
    return ssb / sst


def dryer_area_test(
    lang_ids: list[str],
    val_map: dict[str, str],
    meta: dict[str, dict[str, str]],
    genus_col: str = "genus",
    area_col: str = "dryer_area",
) -> tuple[int, int, int, float, float]:
    """Exact Dryer (1989, 1992) sign test on a binary feature, matching SAMBA's evaluate()."""
    yes_g: dict[str, set[str]] = defaultdict(set)
    no_g: dict[str, set[str]] = defaultdict(set)
    for lid in lang_ids:
        v = val_map.get(lid)
        if v not in ("0", "1"):
            continue
        area = (meta[lid][area_col] or "").split(";")[0]
        if not area:
            continue
        g = meta[lid][genus_col] or lid
        if v == "1":
            yes_g[area].add(g)
        else:
            no_g[area].add(g)
    areas = sorted(set(yes_g) | set(no_g))
    conf = against = 0
    props = []
    for a in areas:
        ny, nn = len(yes_g[a]), len(no_g[a])
        if ny > nn:
            conf += 1
        elif nn > ny:
            against += 1
        if ny + nn > 0:
            props.append(ny / (ny + nn))
    untied = conf + against
    # Two-sided sign test p-value for majority direction (testing either preference)
    if untied == 0:
        p_one = 1.0
    else:
        maj = max(conf, against)
        p_one = sum(math.comb(untied, j) for j in range(maj, untied + 1)) / (2 ** untied)
    mean_prop = sum(props) / len(props) if props else float("nan")
    return len(areas), conf, against, p_one, mean_prop


def phi_and_p(
    lang_ids: list[str],
    map_a: dict[str, str],
    pos_a: str,
    map_b: dict[str, str],
    pos_b: str,
) -> tuple[int, float, float]:
    """2x2 phi correlation and chi-squared (df=1) p-value."""
    n11 = n10 = n01 = n00 = 0
    for lid in lang_ids:
        va = map_a.get(lid)
        vb = map_b.get(lid)
        if va is None or vb is None:
            continue
        a = va == pos_a
        b = vb == pos_b
        if a and b:
            n11 += 1
        elif a and not b:
            n10 += 1
        elif not a and b:
            n01 += 1
        else:
            n00 += 1
    n = n11 + n10 + n01 + n00
    r1, r0 = n11 + n10, n01 + n00
    c1, c0 = n11 + n01, n10 + n00
    denom = math.sqrt(r1 * r0 * c1 * c0)
    if n == 0 or denom == 0.0:
        return n, float("nan"), 1.0
    phi = (n11 * n00 - n10 * n01) / denom
    chi2 = n * phi * phi
    # For df=1, P(X^2 >= chi2) = erfc(sqrt(chi2 / 2))
    p = math.erfc(math.sqrt(chi2 / 2.0))
    return n, phi, p


def draw_all_samples(world, gb_ids: list[str]):
    """Draw 50 samples per (k, strategy) once and reuse across all three experiments."""
    ids_arg = ",".join(gb_ids)
    cache: dict[tuple[int, str], list[list[str]]] = {}
    for k in KS:
        for label, strat, extra in strategies_for_k(k):
            samples = []
            for seed in SEEDS:
                res = world.sample(strat, k=k, seed=seed, ids=ids_arg, **extra)
                samples.append(list(res.ids))
            cache[(k, label)] = samples
    return cache


def main() -> int:
    meta = load_bundle_meta()
    gb_ids, params, values, binary_params = load_grambank(meta)
    print(f"Loaded {len(gb_ids)} Grambank languages, {len(binary_params)} binary parameters.")

    world = samba.load()
    print("Drawing samples (15 strategies x 3 sizes x 50 seeds = 2,250 samples)...")
    samples = draw_all_samples(world, gb_ids)

    # ---- Experiment 1: Univariate prevalence ----
    ref_lang = {}
    ref_genus = {}
    ref_family = {}
    eta_fam = {}
    eta_area = {}
    for pid in binary_params:
        vm = values[pid]
        ref_lang[pid] = sum(1 for v in vm.values() if v == "1") / len(vm)
        ref_genus[pid] = group_mean(vm, meta, "genus")
        ref_family[pid] = group_mean(vm, meta, "family")
        eta_fam[pid] = eta_squared(vm, meta, "family")
        eta_area[pid] = eta_squared(vm, meta, "macroarea")

    rare_params = [p for p in binary_params if ref_lang[p] < 0.05]
    print(f"Rare binary features (p_lang < 0.05): {len(rare_params)}")

    prev_rows = []
    for k in KS:
        for label, _, _ in strategies_for_k(k):
            samps = samples[(k, label)]
            mae_l, mae_g, mae_f, sd_list, rare_hits = [], [], [], [], []
            for pid in binary_params:
                vm = values[pid]
                ests = []
                hits = 0
                for s in samps:
                    c1 = c0 = 0
                    for lid in s:
                        v = vm.get(lid)
                        if v == "1":
                            c1 += 1
                        elif v == "0":
                            c0 += 1
                    if c1 + c0 > 0:
                        ests.append(c1 / (c1 + c0))
                    if c1 > 0:
                        hits += 1
                if not ests:
                    continue
                mu = sum(ests) / len(ests)
                sd = math.sqrt(sum((e - mu) ** 2 for e in ests) / len(ests))
                mae_l.append(sum(abs(e - ref_lang[pid]) for e in ests) / len(ests))
                mae_g.append(sum(abs(e - ref_genus[pid]) for e in ests) / len(ests))
                mae_f.append(sum(abs(e - ref_family[pid]) for e in ests) / len(ests))
                sd_list.append(sd)
                if pid in rare_params:
                    rare_hits.append(hits / len(samps))
            prev_rows.append({
                "k": k,
                "strategy": label,
                "mae_lang": sum(mae_l) / len(mae_l),
                "mae_genus": sum(mae_g) / len(mae_g),
                "mae_family": sum(mae_f) / len(mae_f),
                "mean_sd": sum(sd_list) / len(sd_list),
                "rare_discovery": sum(rare_hits) / len(rare_hits) if rare_hits else float("nan"),
            })

    with open(DATA / "grambank_prevalence.tsv", "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(prev_rows[0].keys()), delimiter="\t")
        w.writeheader()
        for r in prev_rows:
            w.writerow({k: f"{v:.6f}" if isinstance(v, float) else v for k, v in r.items()})

    # ---- Experiment 2: Dryer's area test across genus models & strategies ----
    genus_models = ["genus", "genus.bouckaert2025", "genus.upgma-asjp", "genus.nj-asjp"]
    dryer_model_rows = []
    full_sig_release = {}
    for pid in binary_params:
        row = {"param": pid, "p_lang": ref_lang[pid]}
        verdicts = []
        for gm in genus_models:
            _, conf, ag, p_one, prop = dryer_area_test(gb_ids, values[pid], meta, genus_col=gm)
            sig = 1 if p_one < 0.05 else 0
            direction = 1 if conf > ag else (-1 if ag > conf else 0)
            row[f"sig_{gm}"] = sig
            row[f"dir_{gm}"] = direction
            row[f"p_{gm}"] = p_one
            verdicts.append(sig)
            if gm == "genus":
                full_sig_release[pid] = (sig, direction)
        row["all_agree"] = 1 if len(set(verdicts)) == 1 else 0
        dryer_model_rows.append(row)

    with open(DATA / "grambank_dryer_models.tsv", "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(dryer_model_rows[0].keys()), delimiter="\t")
        w.writeheader()
        for r in dryer_model_rows:
            w.writerow({k: f"{v:.6f}" if isinstance(v, float) else v for k, v in r.items()})

    # Reproduction of full-universe Dryer verdict (p < 0.05) across strategies
    pos_feats = [p for p, (sig, _) in full_sig_release.items() if sig == 1]
    neg_feats = [p for p, (sig, _) in full_sig_release.items() if sig == 0]
    dryer_strat_rows = []
    for k in KS:
        for label, _, _ in strategies_for_k(k):
            samps = samples[(k, label)]
            tp = fp = 0
            n_pos = len(pos_feats) * len(samps)
            n_neg = len(neg_feats) * len(samps)
            for pid in binary_params:
                vm = values[pid]
                ref_sig, ref_dir = full_sig_release[pid]
                for s in samps:
                    _, conf, ag, p_one, _ = dryer_area_test(s, vm, meta, genus_col="genus")
                    sig = p_one < 0.05
                    d = 1 if conf > ag else (-1 if ag > conf else 0)
                    if ref_sig == 1 and sig and d == ref_dir:
                        tp += 1
                    elif ref_sig == 0 and sig:
                        fp += 1
            dryer_strat_rows.append({
                "k": k,
                "strategy": label,
                "tpr": tp / n_pos if n_pos else float("nan"),
                "fpr": fp / n_neg if n_neg else float("nan"),
            })

    with open(DATA / "grambank_dryer_strategies.tsv", "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(dryer_strat_rows[0].keys()), delimiter="\t")
        w.writeheader()
        for r in dryer_strat_rows:
            w.writerow({k: f"{v:.6f}" if isinstance(v, float) else v for k, v in r.items()})

    # ---- Experiment 3: Classic bivariate correlations ----
    corr_rows = []
    full_corr = {}
    for pname, fa, pa, fb, pb in CLASSIC_PAIRS:
        n_full, phi_full, p_full = phi_and_p(gb_ids, values[fa], pa, values[fb], pb)
        full_corr[pname] = (n_full, phi_full, p_full)
        corr_rows.append({
            "pair": pname,
            "k": 0,
            "strategy": "full_grambank",
            "n_mean": float(n_full),
            "phi_mean": phi_full,
            "phi_sd": 0.0,
            "sig_rate": 1.0 if p_full < 0.05 else 0.0,
            "sign_match": 1.0,
        })
        for k in KS:
            for label, _, _ in strategies_for_k(k):
                samps = samples[(k, label)]
                phis, ns = [], []
                sigs = signs = 0
                for s in samps:
                    n_s, ph, pv = phi_and_p(s, values[fa], pa, values[fb], pb)
                    if not math.isnan(ph):
                        phis.append(ph)
                        ns.append(n_s)
                        if pv < 0.05:
                            sigs += 1
                        if (ph >= 0) == (phi_full >= 0):
                            signs += 1
                mu_phi = sum(phis) / len(phis)
                sd_phi = math.sqrt(sum((x - mu_phi) ** 2 for x in phis) / len(phis))
                corr_rows.append({
                    "pair": pname,
                    "k": k,
                    "strategy": label,
                    "n_mean": sum(ns) / len(ns),
                    "phi_mean": mu_phi,
                    "phi_sd": sd_phi,
                    "sig_rate": sigs / len(phis),
                    "sign_match": signs / len(phis),
                })

    with open(DATA / "grambank_correlations.tsv", "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(corr_rows[0].keys()), delimiter="\t")
        w.writeheader()
        for r in corr_rows:
            w.writerow({k: f"{v:.6f}" if isinstance(v, float) else v for k, v in r.items()})

    # ---- Write readable summary ----
    agree_n = sum(r["all_agree"] for r in dryer_model_rows)
    lines = [
        "# Grambank v1.0.3 Sampling Sensitivity Summary",
        "",
        f"- Universe: {len(gb_ids)} Grambank v1.0.3 languages matched to Glottolog 5.3",
        f"- Binary features: {len(binary_params)} ({len(rare_params)} rare with p < 0.05)",
        f"- Seeds per (k, strategy): {len(SEEDS)}",
        "",
        "## 1. Univariate prevalence (k = 100)",
        "",
        "| strategy | MAE(lang) | MAE(genus) | MAE(family) | mean SD | rare discovery (p<0.05) |",
        "| --- | ---: | ---: | ---: | ---: | ---: |",
    ]
    for r in prev_rows:
        if r["k"] == 100:
            lines.append(
                f"| {r['strategy']} | {r['mae_lang']:.4f} | {r['mae_genus']:.4f} | "
                f"{r['mae_family']:.4f} | {r['mean_sd']:.4f} | {r['rare_discovery']:.3f} |"
            )

    lines += [
        "",
        "## 2. Dryer's area test across genus models (full Grambank)",
        "",
        f"- Features where all 4 genus models agree on p < 0.05: {agree_n} / {len(binary_params)} ({100*agree_n/len(binary_params):.1f}%)",
        f"- Features significant (p < 0.05) on release `genus`: {len(pos_feats)} / {len(binary_params)}",
        "",
        "### Reproduction of full-Grambank Dryer verdict (k = 100 and k = 200)",
        "",
        "| strategy | TPR (k=100) | FPR (k=100) | TPR (k=200) | FPR (k=200) |",
        "| --- | ---: | ---: | ---: | ---: |",
    ]
    ds_map = {(r["k"], r["strategy"]): r for r in dryer_strat_rows}
    for label, _, _ in strategies_for_k(100):
        r100, r200 = ds_map[(100, label)], ds_map[(200, label)]
        lines.append(
            f"| {label} | {r100['tpr']:.3f} | {r100['fpr']:.3f} | {r200['tpr']:.3f} | {r200['fpr']:.3f} |"
        )

    lines += [
        "",
        "## 3. Classic bivariate correlations (k = 100: phi_mean [sig_rate])",
        "",
        "| pair | full phi (p) | random | genus | family | gm | dv | perkins | maxmin-geo | samba-prog |",
        "| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |",
    ]
    c_map = {(r["pair"], r["k"], r["strategy"]): r for r in corr_rows}
    show = ["random", "genus", "family", "gm", "dv", "perkins", "maxmin-geo", "samba-progressive"]
    for pname, _, _, _, _ in CLASSIC_PAIRS:
        nf, phf, pf = full_corr[pname]
        cells = [f"{phf:+.3f} ({pf:.1e})"]
        for st in show:
            rc = c_map[(pname, 100, st)]
            cells.append(f"{rc['phi_mean']:+.3f} ({rc['sig_rate']:.0%})")
        lines.append(f"| {pname} | " + " | ".join(cells) + " |")

    (DATA / "grambank_summary.md").write_text("\n".join(lines) + "\n", encoding="utf-8")
    print(f"Wrote results and summary to {DATA.relative_to(REPO)}/")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
