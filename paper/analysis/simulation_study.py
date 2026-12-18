#!/usr/bin/env python3
"""Known-truth phylogenetic + spatial simulation study and model-based baseline
(Section 5.4 / addressing Reviewer 1 & Reviewer 2).

Simulates binary trait pairs (X, Y) on the 2,387 Grambank languages using:
  - exact phylogenetic covariance C_tree from `bouckaert2025` (root-to-MRCA
    shared branch length normalized to unit diagonal),
  - exponential spatial diffusion kernel K_geo = exp(-d_km / 1500),
  - white noise I,
with total latent covariance Sigma = 0.50 * C_tree + 0.35 * K_geo + 0.15 * I.

Two known-truth regimes (100 simulated worlds each):
  - NULL (rho_true = 0.0): X and Y evolve independently under identical
    phylogenetic + spatial autocorrelation -> measures true Type I error!
  - CORRELATED (rho_true = 0.45): latent innovations have correlation 0.45
    under identical autocorrelation -> measures true statistical power!

Evaluates at k = 100:
  - 10 SAMBA strategies with (i) unadjusted chi-squared test and (ii) Dryer's
    bivariate two-sided six-area sign test;
  - Model-based phylogenetic-spatial GLS baseline (exact Cholesky whitening
    L^{-1} y ~ L^{-1} x) on both the full 2,387-language universe and on
    100-language `random` and `gm` samples.

Outputs (written to paper/data/):
  - simulation_results.tsv
  - simulation_summary.md
"""

from __future__ import annotations

import csv
import math
import re
import statistics
import sys
from collections import defaultdict
from pathlib import Path

import numpy as np

REPO = Path(__file__).resolve().parent.parent.parent
DATA = REPO / "paper" / "data"

sys.path.insert(0, str(REPO / "python"))
import samba_sampler as samba  # noqa: E402

N_WORLDS = 100
K = 100
STRATEGIES = [
    ("random", "random", {}),
    ("genus", "genus", {}),
    ("family", "family", {}),
    ("gm", "gm", {}),
    ("dv", "dv", {}),
    ("perkins", "perkins", {"cell": 7}),
    ("grid", "grid", {"cell": 10}),
    ("greedy-pd", "greedy-pd", {}),
    ("maxmin-geo", "maxmin", {"distance": "geo"}),
    ("samba-progressive", "samba-progressive", {"distance": "tree,geo"}),
]


def load_meta() -> tuple[list[str], dict[str, dict[str, str]]]:
    meta = {}
    with open(REPO / "data" / "bundle" / "languages.tsv", encoding="utf-8") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            meta[r["id"]] = r
    # Use the exact 2,387 Grambank languages with coordinates
    gb_ids = set()
    with open(DATA / "grambank" / "values.csv", encoding="utf-8") as f:
        for r in csv.DictReader(f):
            lid = r["Language_ID"]
            if lid in meta and meta[lid]["grambank"] == "1" and meta[lid]["latitude"] and meta[lid]["longitude"]:
                gb_ids.add(lid)
    return sorted(gb_ids), meta


def parse_newick_covariance(nwk_path: Path, keep_ids: list[str]) -> np.ndarray:
    """Compute exact root-to-MRCA shared branch length covariance matrix C_tree
    for `keep_ids` on the Newick tree, normalized to unit diagonal."""
    text = nwk_path.read_text(encoding="utf-8").strip()
    tokens = re.findall(r"\(|\)|,|;|[^(),;:\s]+|:[0-9eE.+-]+", text)
    # Build tree as parent[] and blen[]
    parent = [-1]
    blen = [0.0]
    name_to_node = {}
    stack = [0]
    cur = 0
    i = 0
    while i < len(tokens):
        tok = tokens[i]
        if tok == "(":
            node = len(parent)
            parent.append(stack[-1])
            blen.append(0.0)
            stack.append(node)
            cur = node
        elif tok == ",":
            stack.pop()
            node = len(parent)
            parent.append(stack[-1])
            blen.append(0.0)
            stack.append(node)
            cur = node
        elif tok == ")":
            stack.pop()
            cur = stack[-1]
        elif tok == ";":
            break
        elif tok.startswith(":"):
            blen[cur] = float(tok[1:])
        else:
            name_to_node[tok] = cur
        i += 1

    # Depth from root for every node
    n_nodes = len(parent)
    depth = [0.0] * n_nodes
    for v in range(1, n_nodes):
        depth[v] = depth[parent[v]] + blen[v]

    # Map keep_ids to their path of ancestors (node -> list of ancestors from root)
    m = len(keep_ids)
    # Use Euler tour / ancestor sets via family subtrees: since independent families meet at root (depth 0),
    # two tips in different families have shared branch length 0! Only same-child-of-root pairs share > 0.
    root_child = [-1] * n_nodes
    for v in range(1, n_nodes):
        root_child[v] = v if parent[v] == 0 else root_child[parent[v]]

    by_rc: dict[int, list[int]] = defaultdict(list)
    tip_nodes = []
    for idx, gid in enumerate(keep_ids):
        v = name_to_node[gid]
        tip_nodes.append(v)
        by_rc[root_child[v]].append(idx)

    C = np.zeros((m, m), dtype=np.float64)
    # Diagonal = depth[v]
    diag = np.array([max(depth[v], 1e-9) for v in tip_nodes], dtype=np.float64)
    for rc, idxs in by_rc.items():
        if len(idxs) == 1:
            C[idxs[0], idxs[0]] = 1.0
            continue
        # Ancestor path for each tip in this subtree
        paths = []
        for idx in idxs:
            v = tip_nodes[idx]
            p = []
            while v != 0 and v != -1:
                p.append(v)
                v = parent[v]
            p.reverse()
            paths.append(p)
        for a in range(len(idxs)):
            ia = idxs[a]
            pa = paths[a]
            C[ia, ia] = 1.0
            for b in range(a + 1, len(idxs)):
                ib = idxs[b]
                pb = paths[b]
                # Deepest common ancestor
                lca = 0
                for u, w in zip(pa, pb):
                    if u == w:
                        lca = u
                    else:
                        break
                cov = depth[lca] / math.sqrt(diag[ia] * diag[ib])
                C[ia, ib] = cov
                C[ib, ia] = cov
    return C


def spatial_kernel(keep_ids: list[str], meta: dict[str, dict[str, str]], scale_km: float = 1500.0) -> np.ndarray:
    lats = np.radians([float(meta[g]["latitude"]) for g in keep_ids])
    lons = np.radians([float(meta[g]["longitude"]) for g in keep_ids])
    x = np.cos(lats) * np.cos(lons)
    y = np.cos(lats) * np.sin(lons)
    z = np.sin(lats)
    xyz = np.column_stack([x, y, z])
    cos_ang = np.clip(xyz @ xyz.T, -1.0, 1.0)
    dist_km = 6371.0088 * np.arccos(cos_ang)
    return np.exp(-dist_km / scale_km)


def chi2_test_vec(x: np.ndarray, y: np.ndarray) -> tuple[float, float]:
    n = len(x)
    n11 = int(np.sum((x == 1) & (y == 1)))
    n10 = int(np.sum((x == 1) & (y == 0)))
    n01 = int(np.sum((x == 0) & (y == 1)))
    n00 = int(np.sum((x == 0) & (y == 0)))
    denom = math.sqrt((n11 + n10) * (n01 + n00) * (n11 + n01) * (n10 + n00))
    if denom == 0.0:
        return float("nan"), 1.0
    phi = (n11 * n00 - n10 * n01) / denom
    p = math.erfc(math.sqrt(n * phi * phi / 2.0))
    return phi, p


def dryer_bivariate_vec(idxs: list[int], x: np.ndarray, y: np.ndarray, areas: list[str], genera: list[str]) -> float:
    g11, g10, g01, g00 = defaultdict(set), defaultdict(set), defaultdict(set), defaultdict(set)
    for pos, gid_idx in enumerate(idxs):
        ar = areas[gid_idx]
        if not ar:
            continue
        g = genera[gid_idx]
        a1 = x[pos] == 1
        b1 = y[pos] == 1
        if a1 and b1:
            g11[ar].add(g)
        elif a1 and not b1:
            g10[ar].add(g)
        elif not a1 and b1:
            g01[ar].add(g)
        else:
            g00[ar].add(g)
    pos_a = neg_a = 0
    for ar in set(g11) | set(g10) | set(g01) | set(g00):
        n1 = len(g11[ar]) + len(g10[ar])
        n0 = len(g01[ar]) + len(g00[ar])
        if n1 == 0 or n0 == 0:
            continue
        p1, p0 = len(g11[ar]) / n1, len(g01[ar]) / n0
        if p1 > p0 + 1e-12:
            pos_a += 1
        elif p0 > p1 + 1e-12:
            neg_a += 1
    untied = pos_a + neg_a
    if untied == 0:
        return 1.0
    maj = max(pos_a, neg_a)
    p_one = sum(math.comb(untied, j) for j in range(maj, untied + 1)) / (2 ** untied)
    return min(1.0, 2.0 * p_one)


def gls_p_value(L_inv: np.ndarray, x: np.ndarray, y: np.ndarray) -> float:
    """Exact phylogenetic-spatial GLS test of Y ~ 1 + X via precomputed Cholesky inverse L^{-1}."""
    n = len(x)
    X_mat = np.column_stack([np.ones(n), x.astype(np.float64)])
    Xw = L_inv @ X_mat
    yw = L_inv @ y.astype(np.float64)
    beta, *_ = np.linalg.lstsq(Xw, yw, rcond=None)
    resid = yw - Xw @ beta
    s2 = float(resid @ resid) / max(n - 2, 1)
    cov_b = s2 * np.linalg.inv(Xw.T @ Xw)
    se = math.sqrt(max(cov_b[1, 1], 1e-18))
    z = abs(beta[1]) / se
    return math.erfc(z / math.sqrt(2.0))


def main() -> int:
    keep_ids, meta = load_meta()
    id_to_idx = {g: i for i, g in enumerate(keep_ids)}
    areas = [(meta[g]["dryer_area"] or "").split(";")[0] for g in keep_ids]
    genera = [meta[g]["genus"] or g for g in keep_ids]
    n = len(keep_ids)
    print(f"Building phylogenetic + spatial covariance matrix for {n} languages...")

    C_tree = parse_newick_covariance(REPO / "data" / "bundle" / "trees" / "bouckaert2025.nwk", keep_ids)
    K_geo = spatial_kernel(keep_ids, meta, scale_km=1500.0)
    Sigma = 0.50 * C_tree + 0.35 * K_geo + 0.15 * np.eye(n)
    L = np.linalg.cholesky(Sigma)
    L_inv_full = np.linalg.inv(L)

    # Pre-draw 100 samples per strategy (one per simulated world, seeds 1..100)
    world = samba.load()
    ids_arg = ",".join(keep_ids)
    samp_idxs: dict[str, list[list[int]]] = {}
    for label, strat, extra in STRATEGIES:
        samp_idxs[label] = [
            [id_to_idx[g] for g in world.sample(strat, k=K, seed=seed, ids=ids_arg, **extra).ids]
            for seed in range(1, N_WORLDS + 1)
        ]

    rng = np.random.default_rng(20261218)
    rows = []

    for regime, rho in [("null_rho0", 0.0), ("corr_rho045", 0.45)]:
        # Simulate N_WORLDS pairs of binary traits (X, Y) with exact covariance Sigma
        eps1 = rng.standard_normal((n, N_WORLDS))
        eps2 = rng.standard_normal((n, N_WORLDS))
        zx = L @ eps1
        zy = L @ (rho * eps1 + math.sqrt(1.0 - rho * rho) * eps2)
        X_all = (zx > 0.0).astype(np.int8)
        Y_all = (zy > 0.0).astype(np.int8)

        # Full-universe unadjusted chi2 vs full-universe phylogenetic-spatial GLS
        full_chi_rej = full_dry_rej = full_gls_rej = 0
        all_idx = list(range(n))
        for w in range(N_WORLDS):
            _, pv = chi2_test_vec(X_all[:, w], Y_all[:, w])
            if pv < 0.05:
                full_chi_rej += 1
            if dryer_bivariate_vec(all_idx, X_all[:, w], Y_all[:, w], areas, genera) < 0.05:
                full_dry_rej += 1
            if gls_p_value(L_inv_full, X_all[:, w], Y_all[:, w]) < 0.05:
                full_gls_rej += 1

        rows.append({
            "regime": regime, "method": "full_unadjusted_chi2", "k": n,
            "chi2_rej_rate": full_chi_rej / N_WORLDS, "dryer_rej_rate": full_dry_rej / N_WORLDS,
            "gls_rej_rate": full_gls_rej / N_WORLDS, "mean_abs_phi": float("nan"),
        })

        # Evaluate each sampling strategy at k = 100 (+ GLS on random & gm samples)
        for label, _, _ in STRATEGIES:
            chi_rej = dry_rej = gls_rej = 0
            abs_phis = []
            do_gls = label in ("random", "gm")
            for w in range(N_WORLDS):
                idxs = samp_idxs[label][w]
                xs = X_all[idxs, w]
                ys = Y_all[idxs, w]
                ph, pv = chi2_test_vec(xs, ys)
                if not math.isnan(ph):
                    abs_phis.append(abs(ph))
                if pv < 0.05:
                    chi_rej += 1
                if dryer_bivariate_vec(idxs, xs, ys, areas, genera) < 0.05:
                    dry_rej += 1
                if do_gls:
                    sub_S = Sigma[np.ix_(idxs, idxs)]
                    L_sub_inv = np.linalg.inv(np.linalg.cholesky(sub_S))
                    if gls_p_value(L_sub_inv, xs, ys) < 0.05:
                        gls_rej += 1
            rows.append({
                "regime": regime,
                "method": label,
                "k": K,
                "chi2_rej_rate": chi_rej / N_WORLDS,
                "dryer_rej_rate": dry_rej / N_WORLDS,
                "gls_rej_rate": (gls_rej / N_WORLDS) if do_gls else float("nan"),
                "mean_abs_phi": statistics.fmean(abs_phis),
            })

    with open(DATA / "simulation_results.tsv", "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys()), delimiter="\t")
        w.writeheader()
        for r in rows:
            w.writerow({k: f"{v:.4f}" if isinstance(v, float) else v for k, v in r.items()})

    lines = [
        "# Known-Truth Phylogenetic + Spatial Simulation (Section 5.4)",
        "",
        f"100 simulated worlds on {n} Grambank languages (`bouckaert2025` tree covariance 0.50 + exponential spatial kernel 1500 km 0.35 + white noise 0.15).",
        "",
        "| method | k | Null (rho=0): chi2 Type I | Null: Dryer Type I | Null: GLS Type I | Corr (rho=0.45): chi2 Power | Corr: Dryer Power | Corr: GLS Power |",
        "| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |",
    ]
    rmap = {(r["regime"], r["method"]): r for r in rows}
    methods = ["full_unadjusted_chi2"] + [s[0] for s in STRATEGIES]
    for m in methods:
        rn, rc = rmap[("null_rho0", m)], rmap[("corr_rho045", m)]
        gn = f"{100*rn['gls_rej_rate']:.0f}%" if not math.isnan(rn["gls_rej_rate"]) else "–"
        gc = f"{100*rc['gls_rej_rate']:.0f}%" if not math.isnan(rc["gls_rej_rate"]) else "–"
        lines.append(
            f"| {m} | {rn['k']} | {100*rn['chi2_rej_rate']:.0f}% | {100*rn['dryer_rej_rate']:.0f}% | {gn} | "
            f"{100*rc['chi2_rej_rate']:.0f}% | {100*rc['dryer_rej_rate']:.0f}% | {gc} |"
        )
    (DATA / "simulation_summary.md").write_text("\n".join(lines) + "\n", encoding="utf-8")
    print(f"Wrote simulation results to {DATA.relative_to(REPO)}/")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
