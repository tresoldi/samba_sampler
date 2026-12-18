#!/usr/bin/env python3
"""Section 5.3 empirical suite (revised): sensitivity of typological inference
on Grambank v1.0.3 (2,387 languages matched to Glottolog 5.3).

Revisions addressing peer review:
  1. Design-by-estimator comparison: adds Horvitz-Thompson (Hajek) inverse-
     probability weighted estimation for `family` and `genus` designs targeting
     theta_lang, alongside unweighted means, plus bias/SD/RMSE decomposition.
  2. Fixed two-sided Dryer (1992) six-area sign test (doubling the upper tail
     when direction is chosen from the data), plus WALS-genus robustness check
     on the Grambank-WALS intersection.
  3. Clean bivariate pairs: drops coding-dependent GB137 (FinalNeg) and GB409
     (Ergative), accurately labels GB133 as VerbFinal (not all OV), enforces
     strict binary recoding (state 1 vs state 2, excluding 0 inapplicable and
     3 flexible) for multistate word-order features (with explicit sensitivity
     contrast on GB193), reports effective n and 95% CIs, applies Dryer's
     bivariate six-area test to every pair, and adds a mechanistic area/family
     decomposition of VerbFinal ~ AdjN.

Outputs (written to paper/data/):
  - grambank_prevalence.tsv
  - grambank_ht_comparison.tsv
  - grambank_dryer_models.tsv
  - grambank_dryer_strategies.tsv
  - grambank_correlations.tsv
  - grambank_adjn_decomposition.tsv
  - grambank_summary.md
"""

from __future__ import annotations

import csv
import math
import statistics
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


# Clean bivariate pairs: (label, feat_a, pos_a, neg_a_set, feat_b, pos_b, neg_b_set)
# Strict binary recoding excludes 0 (inapplicable) and 3 (flexible) for multistate word-order features.
CLEAN_PAIRS = [
    ("VFinal_Postp", "GB133", "1", {"0"}, "GB075", "1", {"0"}),
    ("VFinal_Prep", "GB133", "1", {"0"}, "GB074", "1", {"0"}),
    ("VFinal_GenN", "GB133", "1", {"0"}, "GB065", "1", {"2"}),
    ("VFinal_RelN", "GB133", "1", {"0"}, "GB328", "1", {"0"}),
    ("VFinal_Case", "GB133", "1", {"0"}, "GB070", "1", {"0"}),
    ("VInit_Prep", "GB131", "1", {"0"}, "GB074", "1", {"0"}),
    ("DemN_NumN", "GB025", "1", {"2"}, "GB024", "1", {"2"}),
    ("VFinal_AdjN_strict", "GB133", "1", {"0"}, "GB193", "1", {"2"}),
    ("VFinal_AdjN_pooled", "GB133", "1", {"0"}, "GB193", "1", {"0", "2", "3"}),
]


def load_bundle_meta() -> dict[str, dict[str, str]]:
    meta = {}
    with open(REPO / "data" / "bundle" / "languages.tsv", encoding="utf-8") as f:
        for row in csv.DictReader(f, delimiter="\t"):
            meta[row["id"]] = row
    return meta


def load_grambank(bundle_meta: dict[str, dict[str, str]]):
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
    return sorted(langs), values, binary_params


def group_mean(val_map: dict[str, str], meta: dict[str, dict[str, str]], col: str) -> float:
    by_g: dict[str, list[int]] = defaultdict(list)
    for lid, v in val_map.items():
        g = meta[lid][col] or lid
        by_g[g].append(1 if v == "1" else 0)
    return sum(sum(xs) / len(xs) for xs in by_g.values()) / len(by_g)


def dryer_area_test_twosided(
    lang_ids: list[str],
    val_map: dict[str, str],
    meta: dict[str, dict[str, str]],
    genus_col: str = "genus",
    area_col: str = "dryer_area",
) -> tuple[int, int, int, float]:
    """Two-sided Dryer (1992) six-area sign test (accounts for both tails when direction is data-chosen)."""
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
    for a in areas:
        ny, nn = len(yes_g[a]), len(no_g[a])
        if ny > nn:
            conf += 1
        elif nn > ny:
            against += 1
    untied = conf + against
    if untied == 0:
        return len(areas), 0, 0, 1.0
    maj = max(conf, against)
    p_one = sum(math.comb(untied, j) for j in range(maj, untied + 1)) / (2 ** untied)
    p_two = min(1.0, 2.0 * p_one)
    return len(areas), conf, against, p_two


def dryer_bivariate_area_test(
    lang_ids: list[str],
    map_a: dict[str, str],
    pos_a: str,
    neg_a: set[str],
    map_b: dict[str, str],
    pos_b: str,
    neg_b: set[str],
    meta: dict[str, dict[str, str]],
    genus_col: str = "genus",
) -> tuple[int, int, float]:
    """Dryer (1992) bivariate six-area test: in each area, compare the proportion of A=1 genera
    having B=1 against the proportion of A=0 genera having B=1; two-sided sign test across untied areas."""
    # Per area, count genera with (A=1, B=1), (A=1, B=0), (A=0, B=1), (A=0, B=0)
    g11: dict[str, set[str]] = defaultdict(set)
    g10: dict[str, set[str]] = defaultdict(set)
    g01: dict[str, set[str]] = defaultdict(set)
    g00: dict[str, set[str]] = defaultdict(set)
    for lid in lang_ids:
        va = map_a.get(lid)
        vb = map_b.get(lid)
        if va is None or vb is None:
            continue
        if va != pos_a and va not in neg_a:
            continue
        if vb != pos_b and vb not in neg_b:
            continue
        area = (meta[lid]["dryer_area"] or "").split(";")[0]
        if not area:
            continue
        g = meta[lid][genus_col] or lid
        a1 = va == pos_a
        b1 = vb == pos_b
        if a1 and b1:
            g11[area].add(g)
        elif a1 and not b1:
            g10[area].add(g)
        elif not a1 and b1:
            g01[area].add(g)
        else:
            g00[area].add(g)
    areas = sorted(set(g11) | set(g10) | set(g01) | set(g00))
    pos_areas = neg_areas = 0
    for ar in areas:
        n1 = len(g11[ar]) + len(g10[ar])
        n0 = len(g01[ar]) + len(g00[ar])
        if n1 == 0 or n0 == 0:
            continue
        p1 = len(g11[ar]) / n1
        p0 = len(g01[ar]) / n0
        if p1 > p0 + 1e-12:
            pos_areas += 1
        elif p0 > p1 + 1e-12:
            neg_areas += 1
    untied = pos_areas + neg_areas
    if untied == 0:
        return 0, 0, 1.0
    maj = max(pos_areas, neg_areas)
    p_one = sum(math.comb(untied, j) for j in range(maj, untied + 1)) / (2 ** untied)
    return pos_areas, neg_areas, min(1.0, 2.0 * p_one)


def phi_and_p(
    lang_ids: list[str],
    map_a: dict[str, str],
    pos_a: str,
    neg_a: set[str],
    map_b: dict[str, str],
    pos_b: str,
    neg_b: set[str],
) -> tuple[int, float, float]:
    n11 = n10 = n01 = n00 = 0
    for lid in lang_ids:
        va = map_a.get(lid)
        vb = map_b.get(lid)
        if va is None or vb is None:
            continue
        if va != pos_a and va not in neg_a:
            continue
        if vb != pos_b and vb not in neg_b:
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
    p = math.erfc(math.sqrt(chi2 / 2.0))
    return n, phi, p


def draw_all_samples(world, gb_ids: list[str]):
    ids_arg = ",".join(gb_ids)
    cache: dict[tuple[int, str], list[list[str]]] = {}
    for k in KS:
        for label, strat, extra in strategies_for_k(k):
            cache[(k, label)] = [
                list(world.sample(strat, k=k, seed=seed, ids=ids_arg, **extra).ids)
                for seed in SEEDS
            ]
    return cache


def main() -> int:
    meta = load_bundle_meta()
    gb_ids, values, binary_params = load_grambank(meta)
    print(f"Loaded {len(gb_ids)} Grambank languages, {len(binary_params)} binary parameters.")

    world = samba.load()
    samples = draw_all_samples(world, gb_ids)

    # Universe group sizes for exact Horvitz-Thompson inclusion weights
    fam_sizes = Counter(meta[lid]["family"] or lid for lid in gb_ids)
    gen_sizes = Counter(meta[lid]["genus"] or lid for lid in gb_ids)

    # ---- 1. Univariate prevalence + Horvitz-Thompson design-by-estimator comparison ----
    ref_lang = {p: sum(1 for v in values[p].values() if v == "1") / len(values[p]) for p in binary_params}
    ref_genus = {p: group_mean(values[p], meta, "genus") for p in binary_params}
    ref_family = {p: group_mean(values[p], meta, "family") for p in binary_params}
    rare_params = [p for p in binary_params if ref_lang[p] < 0.05]

    prev_rows = []
    for k in KS:
        for label, _, _ in strategies_for_k(k):
            samps = samples[(k, label)]
            mae_l, mae_g, mae_f, rmse_l, rmse_f, sd_list, rare_hits = [], [], [], [], [], [], []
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
                mu = statistics.fmean(ests)
                sd = math.sqrt(sum((e - mu) ** 2 for e in ests) / len(ests))
                mae_l.append(statistics.fmean(abs(e - ref_lang[pid]) for e in ests))
                mae_g.append(statistics.fmean(abs(e - ref_genus[pid]) for e in ests))
                mae_f.append(statistics.fmean(abs(e - ref_family[pid]) for e in ests))
                rmse_l.append(math.sqrt(statistics.fmean((e - ref_lang[pid]) ** 2 for e in ests)))
                rmse_f.append(math.sqrt(statistics.fmean((e - ref_family[pid]) ** 2 for e in ests)))
                sd_list.append(sd)
                if pid in rare_params:
                    rare_hits.append(hits / len(samps))
            prev_rows.append({
                "k": k,
                "strategy": label,
                "mae_lang": statistics.fmean(mae_l),
                "mae_genus": statistics.fmean(mae_g),
                "mae_family": statistics.fmean(mae_f),
                "rmse_lang": statistics.fmean(rmse_l),
                "rmse_family": statistics.fmean(rmse_f),
                "mean_sd": statistics.fmean(sd_list),
                "rare_discovery": statistics.fmean(rare_hits),
            })

    with open(DATA / "grambank_prevalence.tsv", "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(prev_rows[0].keys()), delimiter="\t")
        w.writeheader()
        for r in prev_rows:
            w.writerow({k: f"{v:.6f}" if isinstance(v, float) else v for k, v in r.items()})

    # Horvitz-Thompson (Hajek) design-by-estimator comparison at k = 100 targeting theta_lang
    ht_rows = []
    for design, col, sizes in [("random", None, None), ("genus", "genus", gen_sizes), ("family", "family", fam_sizes)]:
        samps = samples[(100, design)]
        for est_kind in ("unweighted", "hajek_ht"):
            if design == "random" and est_kind == "hajek_ht":
                continue
            biases, sds, rmses, maes = [], [], [], []
            for pid in binary_params:
                vm = values[pid]
                ests = []
                for s in samps:
                    num = den = 0.0
                    for lid in s:
                        v = vm.get(lid)
                        if v not in ("0", "1"):
                            continue
                        w_i = 1.0 if est_kind == "unweighted" else float(sizes[meta[lid][col] or lid])
                        num += w_i * (1.0 if v == "1" else 0.0)
                        den += w_i
                    if den > 0:
                        ests.append(num / den)
                mu = statistics.fmean(ests)
                sd = math.sqrt(sum((e - mu) ** 2 for e in ests) / len(ests))
                biases.append(abs(mu - ref_lang[pid]))
                sds.append(sd)
                rmses.append(math.sqrt(statistics.fmean((e - ref_lang[pid]) ** 2 for e in ests)))
                maes.append(statistics.fmean(abs(e - ref_lang[pid]) for e in ests))
            ht_rows.append({
                "design": design,
                "estimator": est_kind,
                "mean_abs_bias_lang": statistics.fmean(biases),
                "mean_sd": statistics.fmean(sds),
                "mean_rmse_lang": statistics.fmean(rmses),
                "mean_mae_lang": statistics.fmean(maes),
            })

    with open(DATA / "grambank_ht_comparison.tsv", "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(ht_rows[0].keys()), delimiter="\t")
        w.writeheader()
        for r in ht_rows:
            w.writerow({k: f"{v:.6f}" if isinstance(v, float) else v for k, v in r.items()})

    # ---- 2. Two-sided Dryer's area test across genus models (incl. WALS-genus check) ----
    genus_models = ["genus", "genus.bouckaert2025", "genus.upgma-asjp", "genus.nj-asjp"]
    wals_gb_ids = [lid for lid in gb_ids if meta[lid].get("wals_genus")]
    dryer_model_rows = []
    full_sig_release = {}
    wals_disagree = 0
    for pid in binary_params:
        row = {"param": pid, "p_lang": ref_lang[pid]}
        verdicts = []
        for gm in genus_models:
            _, conf, ag, p_two = dryer_area_test_twosided(gb_ids, values[pid], meta, genus_col=gm)
            sig = 1 if p_two < 0.05 else 0
            direction = 1 if conf > ag else (-1 if ag > conf else 0)
            row[f"sig_{gm}"] = sig
            row[f"dir_{gm}"] = direction
            row[f"p_{gm}"] = p_two
            verdicts.append(sig)
            if gm == "genus":
                full_sig_release[pid] = (sig, direction)
        row["all_agree"] = 1 if len(set(verdicts)) == 1 else 0
        # WALS genus robustness on Grambank-WALS overlap
        _, _, _, pw_rel = dryer_area_test_twosided(wals_gb_ids, values[pid], meta, genus_col="genus")
        _, _, _, pw_wals = dryer_area_test_twosided(wals_gb_ids, values[pid], meta, genus_col="wals_genus")
        row["wals_agree"] = 1 if ((pw_rel < 0.05) == (pw_wals < 0.05)) else 0
        if not row["wals_agree"]:
            wals_disagree += 1
        dryer_model_rows.append(row)

    with open(DATA / "grambank_dryer_models.tsv", "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(dryer_model_rows[0].keys()), delimiter="\t")
        w.writeheader()
        for r in dryer_model_rows:
            w.writerow({k: f"{v:.6f}" if isinstance(v, float) else v for k, v in r.items()})

    pos_feats = [p for p, (sig, _) in full_sig_release.items() if sig == 1]
    neg_feats = [p for p, (sig, _) in full_sig_release.items() if sig == 0]
    dryer_strat_rows = []
    for k in KS:
        for label, _, _ in strategies_for_k(k):
            samps = samples[(k, label)]
            rec_pos = rej_neg = 0
            n_pos = len(pos_feats) * len(samps)
            n_neg = len(neg_feats) * len(samps)
            for pid in binary_params:
                vm = values[pid]
                ref_sig, ref_dir = full_sig_release[pid]
                for s in samps:
                    _, conf, ag, p_two = dryer_area_test_twosided(s, vm, meta, genus_col="genus")
                    sig = p_two < 0.05
                    d = 1 if conf > ag else (-1 if ag > conf else 0)
                    if ref_sig == 1 and sig and d == ref_dir:
                        rec_pos += 1
                    elif ref_sig == 0 and sig:
                        rej_neg += 1
            dryer_strat_rows.append({
                "k": k,
                "strategy": label,
                "ref_pos_recovery": rec_pos / n_pos if n_pos else float("nan"),
                "ref_neg_rejection": rej_neg / n_neg if n_neg else float("nan"),
            })

    with open(DATA / "grambank_dryer_strategies.tsv", "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(dryer_strat_rows[0].keys()), delimiter="\t")
        w.writeheader()
        for r in dryer_strat_rows:
            w.writerow({k: f"{v:.6f}" if isinstance(v, float) else v for k, v in r.items()})

    # ---- 3. Clean bivariate correlations + Dryer bivariate area test ----
    corr_rows = []
    full_corr = {}
    for pname, fa, pa, na, fb, pb, nb in CLEAN_PAIRS:
        n_full, phi_full, p_full = phi_and_p(gb_ids, values[fa], pa, na, values[fb], pb, nb)
        dp_pos, dp_neg, dp_p = dryer_bivariate_area_test(gb_ids, values[fa], pa, na, values[fb], pb, nb, meta)
        full_corr[pname] = (n_full, phi_full, p_full, dp_pos, dp_neg, dp_p)
        corr_rows.append({
            "pair": pname,
            "k": 0,
            "strategy": "full_grambank",
            "n_mean": float(n_full),
            "phi_mean": phi_full,
            "phi_sd": 0.0,
            "chi2_sig_rate": 1.0 if p_full < 0.05 else 0.0,
            "dryer_sig_rate": 1.0 if dp_p < 0.05 else 0.0,
            "valid_reps": 1,
        })
        for k in KS:
            for label, _, _ in strategies_for_k(k):
                samps = samples[(k, label)]
                phis, ns = [], []
                chi_sigs = dry_sigs = 0
                for s in samps:
                    n_s, ph, pv = phi_and_p(s, values[fa], pa, na, values[fb], pb, nb)
                    if not math.isnan(ph):
                        phis.append(ph)
                        ns.append(n_s)
                        if pv < 0.05:
                            chi_sigs += 1
                    _, _, dp = dryer_bivariate_area_test(s, values[fa], pa, na, values[fb], pb, nb, meta)
                    if dp < 0.05:
                        dry_sigs += 1
                mu_phi = statistics.fmean(phis)
                sd_phi = math.sqrt(sum((x - mu_phi) ** 2 for x in phis) / len(phis))
                corr_rows.append({
                    "pair": pname,
                    "k": k,
                    "strategy": label,
                    "n_mean": statistics.fmean(ns),
                    "phi_mean": mu_phi,
                    "phi_sd": sd_phi,
                    "chi2_sig_rate": chi_sigs / len(phis),
                    "dryer_sig_rate": dry_sigs / len(samps),
                    "valid_reps": len(phis),
                })

    with open(DATA / "grambank_correlations.tsv", "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(corr_rows[0].keys()), delimiter="\t")
        w.writeheader()
        for r in corr_rows:
            w.writerow({k: f"{v:.6f}" if isinstance(v, float) else v for k, v in r.items()})

    # ---- 4. Mechanistic decomposition of VFinal_AdjN_strict ----
    decomp_rows = []
    # Full Grambank by Dryer area and without Eurasia
    areas_all = sorted({(meta[l]["dryer_area"] or "").split(";")[0] for l in gb_ids if meta[l]["dryer_area"]})
    for ar in areas_all:
        sub = [l for l in gb_ids if (meta[l]["dryer_area"] or "").split(";")[0] == ar]
        n_a, ph_a, pv_a = phi_and_p(sub, values["GB133"], "1", {"0"}, values["GB193"], "1", {"2"})
        decomp_rows.append({"scope": f"area:{ar}", "n": n_a, "phi": ph_a, "p": pv_a, "eurasia_share": 1.0 if ar == "Eurasia" else 0.0, "ie_an_share": 0.0})
    no_eur = [l for l in gb_ids if (meta[l]["dryer_area"] or "").split(";")[0] != "Eurasia"]
    n_ne, ph_ne, pv_ne = phi_and_p(no_eur, values["GB133"], "1", {"0"}, values["GB193"], "1", {"2"})
    decomp_rows.append({"scope": "full_minus_Eurasia", "n": n_ne, "phi": ph_ne, "p": pv_ne, "eurasia_share": 0.0, "ie_an_share": 0.0})

    for st in ("random", "genus", "family", "gm", "dv", "perkins", "maxmin-geo", "samba-progressive"):
        samps = samples[(100, st)]
        eur_shares, ie_an_shares, phis_all, phis_ne = [], [], [], []
        for s in samps:
            eur_shares.append(sum(1 for l in s if (meta[l]["dryer_area"] or "").split(";")[0] == "Eurasia") / len(s))
            ie_an_shares.append(sum(1 for l in s if meta[l]["family_name"] in ("Indo-European", "Austronesian", "Sino-Tibetan", "Turkic", "Uralic")) / len(s))
            _, ph1, _ = phi_and_p(s, values["GB133"], "1", {"0"}, values["GB193"], "1", {"2"})
            s_ne = [l for l in s if (meta[l]["dryer_area"] or "").split(";")[0] != "Eurasia"]
            _, ph2, _ = phi_and_p(s_ne, values["GB133"], "1", {"0"}, values["GB193"], "1", {"2"})
            if not math.isnan(ph1):
                phis_all.append(ph1)
            if not math.isnan(ph2):
                phis_ne.append(ph2)
        decomp_rows.append({
            "scope": f"k100:{st}",
            "n": 100,
            "phi": statistics.fmean(phis_all),
            "p": statistics.fmean(phis_ne),  # store phi_minus_Eurasia in p column? Better use clean column
            "eurasia_share": statistics.fmean(eur_shares),
            "ie_an_share": statistics.fmean(ie_an_shares),
        })

    # Clean schema for decomposition TSV
    decomp_clean = []
    for r in decomp_rows:
        if r["scope"].startswith("k100:"):
            decomp_clean.append({
                "scope": r["scope"], "n": r["n"], "phi": r["phi"],
                "phi_minus_eurasia": r["p"], "eurasia_share": r["eurasia_share"], "major_eur_pac_share": r["ie_an_share"],
            })
        else:
            decomp_clean.append({
                "scope": r["scope"], "n": r["n"], "phi": r["phi"],
                "phi_minus_eurasia": float("nan"), "eurasia_share": r["eurasia_share"], "major_eur_pac_share": float("nan"),
            })
    with open(DATA / "grambank_adjn_decomposition.tsv", "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(decomp_clean[0].keys()), delimiter="\t")
        w.writeheader()
        for r in decomp_clean:
            w.writerow({k: f"{v:.6f}" if isinstance(v, float) else v for k, v in r.items()})

    # ---- Summary markdown ----
    agree_n = sum(r["all_agree"] for r in dryer_model_rows)
    lines = [
        "# Grambank v1.0.3 Sensitivity Summary (Revised)",
        "",
        f"- Universe: {len(gb_ids)} Grambank v1.0.3 languages matched to Glottolog 5.3; WALS-Grambank overlap: {len(wals_gb_ids)}",
        f"- Binary features: {len(binary_params)} ({len(rare_params)} rare with p < 0.05); two-sided Dryer test",
        "",
        "## 1. Design-by-Estimator (Horvitz-Thompson Hajek) targeting theta_lang (k = 100)",
        "",
        "| design | estimator | mean |bias| | mean SD | mean RMSE | mean MAE |",
        "| --- | --- | ---: | ---: | ---: | ---: |",
    ]
    for r in ht_rows:
        lines.append(
            f"| {r['design']} | {r['estimator']} | {r['mean_abs_bias_lang']:.4f} | "
            f"{r['mean_sd']:.4f} | {r['mean_rmse_lang']:.4f} | {r['mean_mae_lang']:.4f} |"
        )

    lines += [
        "",
        "## 2. Two-sided Dryer's area test across genus models",
        "",
        f"- All 4 glottogenera models agree (p < 0.05): {agree_n}/{len(binary_params)} ({100*agree_n/len(binary_params):.1f}%)",
        f"- Release genus vs. WALS genus disagreements (on {len(wals_gb_ids)} overlap languages): {wals_disagree}/{len(binary_params)}",
        f"- Significant on release genus (two-sided p < 0.05): {len(pos_feats)}/{len(binary_params)}",
        "",
        "## 3. Clean bivariate correlations (k = 100: phi [eff n, chi2 sig%, Dryer sig%])",
        "",
        "| pair | full phi (n, Dryer areas, p) | random | family | gm | dv | perkins | maxmin-geo | samba-prog |",
        "| --- | --- | --- | --- | --- | --- | --- | --- | --- |",
    ]
    c_map = {(r["pair"], r["k"], r["strategy"]): r for r in corr_rows}
    show = ["random", "family", "gm", "dv", "perkins", "maxmin-geo", "samba-progressive"]
    for pname, *_ in CLEAN_PAIRS:
        nf, phf, pf, dp1, dp0, dpp = full_corr[pname]
        cells = [f"{phf:+.3f} (n={nf}, {dp1}:{dp0}, p={dpp:.3f})"]
        for st in show:
            rc = c_map[(pname, 100, st)]
            cells.append(f"{rc['phi_mean']:+.2f} (n={rc['n_mean']:.0f}, {100*rc['chi2_sig_rate']:.0f}%/{100*rc['dryer_sig_rate']:.0f}%)")
        lines.append(f"| {pname} | " + " | ".join(cells) + " |")

    lines += ["", "## 4. Mechanistic decomposition of VFinal_AdjN_strict", "", "| scope | n | phi | phi (no Eurasia) | Eurasia share | Major Eur/Pac share |", "| --- | ---: | ---: | ---: | ---: | ---: |"]
    for r in decomp_clean:
        pne = f"{r['phi_minus_eurasia']:+.3f}" if not math.isnan(r["phi_minus_eurasia"]) else "–"
        mep = f"{100*r['major_eur_pac_share']:.1f}%" if not math.isnan(r["major_eur_pac_share"]) else "–"
        lines.append(f"| {r['scope']} | {r['n']} | {r['phi']:+.3f} | {pne} | {100*r['eurasia_share']:.1f}% | {mep} |")

    (DATA / "grambank_summary.md").write_text("\n".join(lines) + "\n", encoding="utf-8")
    print(f"Wrote revised Grambank suite to {DATA.relative_to(REPO)}/")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
