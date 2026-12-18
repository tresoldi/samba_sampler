#!/usr/bin/env python3
"""Generate publication figures 1-5 for the language sampling paper.

Outputs (PDF + 300 dpi PNG) written to paper/figs/:
  - fig1_tradeoff.{pdf,png}
  - fig2_trees_between.{pdf,png}
  - fig3_published_audit.{pdf,png}
  - fig4_grambank_prevalence.{pdf,png}
  - fig5_grambank_universals.{pdf,png}
"""

from __future__ import annotations

import csv
import math
import statistics
from collections import defaultdict
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

REPO = Path(__file__).resolve().parent.parent.parent
PAPER = REPO / "paper"
DATA = PAPER / "data"
FIGS = PAPER / "figs"
FIGS.mkdir(parents=True, exist_ok=True)

# Clean academic styling (Okabe-Ito colorblind-safe palette)
plt.rcParams.update({
    "font.family": "serif",
    "font.size": 9.5,
    "axes.titlesize": 10.5,
    "axes.labelsize": 9.5,
    "xtick.labelsize": 8.5,
    "ytick.labelsize": 8.5,
    "legend.fontsize": 8.0,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "axes.grid": True,
    "grid.alpha": 0.25,
    "grid.linestyle": ":",
    "figure.dpi": 150,
})

FAM_COLOR = {
    "random": "#666666",
    "genealogical": "#0072B2",
    "spatial": "#D55E00",
    "weighted": "#CC79A7",
    "optimization": "#009E73",
}
FAM_MARKER = {
    "random": "X",
    "genealogical": "o",
    "spatial": "s",
    "weighted": "^",
    "optimization": "D",
}
STRAT_FAM = {
    "random": "random",
    "genus": "genealogical",
    "family": "genealogical",
    "quota": "genealogical",
    "gm": "genealogical",
    "dv": "genealogical",
    "grid": "spatial",
    "perkins": "spatial",
    "weighted-family": "weighted",
    "weighted-gsc": "weighted",
    "greedy-pd": "optimization",
    "maxmin-tree": "optimization",
    "maxmin-geo": "optimization",
    "samba": "optimization",
    "samba-progressive": "optimization",
}


def save(fig: plt.Figure, stem: str) -> None:
    fig.savefig(FIGS / f"{stem}.pdf", bbox_inches="tight")
    fig.savefig(FIGS / f"{stem}.png", dpi=300, bbox_inches="tight")
    plt.close(fig)
    print(f"wrote {stem}.pdf/.png")


def fig1_tradeoff() -> None:
    fig, axes = plt.subplots(1, 2, figsize=(10.5, 4.4), sharey=True)
    panels = [
        ("world", "A. Full Glottolog 5.3 universe (n = 7,674, k = 100)"),
        ("grambank", "B. Grambank v1.0.3 universe (n = 2,420, k = 100)"),
    ]
    # Per-panel label offsets (dx, dy) and optional arrow to guarantee zero overlap
    offsets_world = {
        "random": (7, -10),
        "family": (-6, -16),
        "genus": (-12, -16),
        "gm": (-8, 8),
        "greedy-pd": (-18, 9),
        "dv": (6, -15),
        "perkins": (-36, 9),
        "samba-progressive": (-88, -16),
        "samba": (7, -4),
        "grid": (-38, 12),
        "maxmin-geo": (-66, -3),
        "weighted-gsc": (7, -4),
    }
    offsets_gb = {
        "random": (7, -10),
        "family": (-10, -16),
        "gm": (-14, 9),
        "genus": (-18, -16),
        "dv": (8, -15),
        "greedy-pd": (-16, 9),
        "weighted-gsc": (7, -3),
        "perkins": (-36, 9),
        "samba-progressive": (-88, -16),
        "samba": (7, -4),
        "grid": (-30, 10),
        "maxmin-geo": (-64, -3),
    }

    for ax, (setting, title) in zip(axes, panels):
        offsets = offsets_world if setting == "world" else offsets_gb
        path = REPO / "analysis" / "comparison" / f"results-{setting}.tsv"
        by_s: dict[str, list[dict]] = defaultdict(list)
        with open(path, encoding="utf-8") as f:
            for r in csv.DictReader(f, delimiter="\t"):
                if r["k"] == "100":
                    by_s[r["strategy"]].append(r)

        ax.axhline(0.5, color="#888888", lw=0.9, ls="--", zorder=1)
        ax.axvline(0.5, color="#888888", lw=0.9, ls="--", zorder=1)

        shown_labels = {"random", "family", "genus", "gm", "dv", "perkins", "grid", "weighted-gsc", "greedy-pd", "maxmin-geo", "samba", "samba-progressive"}
        for strat, grp in by_s.items():
            x = statistics.fmean(float(r["geo_mntd_km_percentile"]) for r in grp)
            y = statistics.fmean(float(r["pd_percentile"]) for r in grp)
            fam = STRAT_FAM.get(strat, "random")
            ax.scatter(x, y, c=FAM_COLOR[fam], marker=FAM_MARKER[fam], s=52, edgecolors="white", linewidths=0.6, zorder=3)
            if strat in shown_labels:
                dx, dy = offsets.get(strat, (5, 4))
                ax.annotate(
                    strat,
                    (x, y),
                    xytext=(dx, dy),
                    textcoords="offset points",
                    fontsize=7.5,
                    color="#222222",
                )

        ax.set_title(title)
        ax.set_xlabel("Geographic MNTD percentile (vs. random)")
        ax.set_xlim(-0.04, 1.06)
        ax.set_ylim(-0.06, 1.07)

    axes[0].set_ylabel("Phylogenetic diversity (PD) percentile (vs. random)")
    handles = [
        plt.Line2D([0], [0], marker=FAM_MARKER[f], color="w", markerfacecolor=FAM_COLOR[f], markersize=7, label=lbl)
        for f, lbl in [
            ("random", "Random baseline"),
            ("genealogical", "Genealogical / quota"),
            ("spatial", "Spatial / dual-constraint"),
            ("weighted", "Probability-weighted"),
            ("optimization", "PD / metric dispersion"),
        ]
    ]
    fig.legend(handles=handles, loc="lower center", ncol=5, frameon=False, bbox_to_anchor=(0.5, -0.05))
    fig.tight_layout()
    save(fig, "fig1_tradeoff")


def fig2_trees_between() -> None:
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10.5, 4.3))

    # Left panel: Above-family ceiling on bouckaert2025 (k = 500)
    by_s: dict[str, list[float]] = defaultdict(list)
    with open(DATA / "structural_above_ceiling.tsv", encoding="utf-8") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            if r["setting"] == "bouckaert2025":
                by_s[r["strategy"]].append(float(r["pd"]))
    order = sorted(by_s, key=lambda s: statistics.fmean(by_s[s]))
    means = [statistics.fmean(by_s[s]) for s in order]
    sds = [statistics.stdev(by_s[s]) for s in order]
    colors = [FAM_COLOR[STRAT_FAM[s]] for s in order]
    y_pos = np.arange(len(order))
    ax1.barh(y_pos, means, xerr=sds, color=colors, alpha=0.88, capsize=2.5, height=0.68)
    ax1.set_yticks(y_pos)
    ax1.set_yticklabels(order)
    ax1.set_xlabel("Rooted phylogenetic diversity (ky, bouckaert2025)")
    ax1.set_title("A. Above-family ceiling (k = 500, bouckaert2025)")
    ax1.axvline(statistics.fmean(by_s["random"]), color="#666666", ls="--", lw=0.9)

    # Right panel: Inter-family `between` sweep (k = 100)
    bt_order = ["root", "1.0", "0.5", "0.2", "0.1", "0.0"]
    bt_x = np.arange(len(bt_order))
    bgrp: dict[tuple[str, str, str], list[float]] = defaultdict(list)
    with open(DATA / "structural_between_sweep.tsv", encoding="utf-8") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            bgrp[(r["setting"], r["strategy"], r["between"])].append(float(r["families"]))

    series = [
        ("world", "greedy-pd", "greedy-pd (glottolog-asjp)", "#0072B2", "-"),
        ("bouckaert2025", "greedy-pd", "greedy-pd (bouckaert2025)", "#009E73", "-"),
        ("world", "maxmin-tree", "maxmin-tree (glottolog-asjp)", "#D55E00", "--"),
        ("bouckaert2025", "maxmin-tree", "maxmin-tree (bouckaert2025)", "#CC79A7", "--"),
    ]
    for setting, strat, lbl, col, ls in series:
        mus = [statistics.fmean(bgrp[(setting, strat, b)]) for b in bt_order]
        sd = [statistics.stdev(bgrp[(setting, strat, b)]) for b in bt_order]
        ax2.plot(bt_x, mus, label=lbl, color=col, ls=ls, marker="o", ms=4.5, lw=1.6)
        ax2.fill_between(bt_x, [m - s for m, s in zip(mus, sd)], [m + s for m, s in zip(mus, sd)], color=col, alpha=0.14)

    ax2.set_xticks(bt_x)
    ax2.set_xticklabels(bt_order)
    ax2.set_xlabel("Inter-family tree distance parameter (between)")
    ax2.set_ylabel("Distinct families covered (k = 100)")
    ax2.set_title("B. Inter-family geometry transition (k = 100)")
    ax2.set_ylim(-5, 108)
    ax2.legend(frameon=False, loc="lower left")

    fig.tight_layout()
    save(fig, "fig2_trees_between")


def fig3_published_audit() -> None:
    fig, ax = plt.subplots(figsize=(7.6, 5.2))
    rows = []
    with open(DATA / "published_audit.tsv", encoding="utf-8") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            rows.append(r)

    ax.axhline(0.5, color="#888888", lw=0.9, ls="--", zorder=1)
    ax.axvline(0.5, color="#888888", lw=0.9, ls="--", zorder=1)

    short = {
        "wals_100": "WALS 100",
        "wals_200": "WALS 200",
        "nichols_1992": "Nichols 1992",
        "haspelmath_1997": "Haspelmath 1997",
        "sinnemaki_2010": "Sinnemäki 2010",
        "dryer_2018": "Dryer 2018",
        "lapsyd": "LAPSyD",
        "easterday_2019": "Easterday 2019",
        "tang_her_2019": "Tang & Her 2019",
        "levshina_2021": "Levshina 2021",
        "serzant_janic_2021": "Seržant & Janic 2021",
        "veselinova_2022": "Veselinova 2022",
        "teddi_2022": "TeDDi 2022",
        "doreco_2022": "DoReCo 2022",
        "inglese_2023": "Inglese 2023",
        "jacques_2023": "Jacques 2023",
    }
    offs = {
        "nichols_1992": (8, -3),
        "haspelmath_1997": (8, -3),
        "levshina_2021": (-68, -11),
        "serzant_janic_2021": (8, 8),
        "veselinova_2022": (-82, 5),
        "doreco_2022": (8, -3),
        "jacques_2023": (8, -3),
    }

    for r in rows:
        x = float(r["doc_mntd_pct"])
        y = float(r["doc_pdb_pct"])
        n = int(r["mapped_n"])
        goal = r["goal"]
        col = {"global_sample": "#0072B2", "targeted_diachronic": "#D55E00", "corpus_database": "#009E73"}[goal]
        mk = {"global_sample": "o", "targeted_diachronic": "D", "corpus_database": "s"}[goal]
        sz = 25 + 18 * math.log10(max(n, 10))
        ax.scatter(x, y, s=sz, c=col, marker=mk, alpha=0.88, edgecolors="white", linewidths=0.7, zorder=3)
        if r["key"] in offs:
            dx, dy = offs[r["key"]]
            ax.annotate(short[r["key"]], (x, y), xytext=(dx, dy), textcoords="offset points", fontsize=8.0, color="#222222")

    ax.annotate(
        "Top-right cluster (x ≥ 0.90, y = 1.00):\n"
        "WALS 100 & 200, Dryer 2018, Sinnemäki 2010,\n"
        "LAPSyD, Easterday 2019, Tang & Her 2019,\n"
        "TeDDi 2022, Inglese 2023",
        (0.97, 1.00),
        xytext=(0.54, 0.68),
        textcoords="data",
        fontsize=7.6,
        color="#222222",
        bbox=dict(boxstyle="round,pad=0.35", facecolor="#f8f8f8", edgecolor="#cccccc", lw=0.7),
        arrowprops=dict(arrowstyle="->", color="#666666", lw=0.8, connectionstyle="arc3,rad=-0.12"),
    )

    ax.set_xlabel("Geographic MNTD percentile (documented union, 4,726 languages)")
    ax.set_ylabel("Dated PD percentile (bouckaert2025, documented union)")
    ax.set_title("Balance profile of 16 archived CLDF datasets by stated goal")
    ax.set_xlim(-0.04, 1.06)
    ax.set_ylim(-0.06, 1.08)

    handles = [
        plt.Line2D([0], [0], marker="o", color="w", markerfacecolor="#0072B2", markersize=7, label="Global stratified sample (8)"),
        plt.Line2D([0], [0], marker="D", color="w", markerfacecolor="#D55E00", markersize=7, label="Targeted / within-family (5)"),
        plt.Line2D([0], [0], marker="s", color="w", markerfacecolor="#009E73", markersize=7, label="Corpus / database (3)"),
    ]
    ax.legend(handles=handles, loc="center left", frameon=True, facecolor="white", framealpha=0.9)
    fig.tight_layout()
    save(fig, "fig3_published_audit")


def fig4_grambank_prevalence() -> None:
    show = ["random", "genus", "gm", "family", "dv", "perkins", "grid", "maxmin-geo", "samba-progressive"]
    by_s = {}
    with open(DATA / "grambank_prevalence.tsv", encoding="utf-8") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            if r["k"] == "100":
                by_s[r["strategy"]] = r

    ht = []
    with open(DATA / "grambank_ht_comparison.tsv", encoding="utf-8") as f:
        ht = list(csv.DictReader(f, delimiter="\t"))

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.2, 4.4), gridspec_kw={"width_ratios": [1.35, 1.0]})
    y = np.arange(len(show))
    h = 0.25
    ax1.barh(y + h, [float(by_s[s]["mae_lang"]) for s in show], height=h, label="Language estimand", color="#0072B2")
    ax1.barh(y, [float(by_s[s]["mae_genus"]) for s in show], height=h, label="Genus-mean estimand", color="#009E73")
    ax1.barh(y - h, [float(by_s[s]["mae_family"]) for s in show], height=h, label="Family-mean estimand", color="#D55E00")
    ax1.set_yticks(y)
    ax1.set_yticklabels(show)
    ax1.invert_yaxis()
    ax1.set_xlabel("Mean Absolute Error (189 binary features, k = 100)")
    ax1.set_title("A. Unweighted means across three estimands")
    ax1.legend(frameon=False, loc="lower right")

    # Right panel: Horvitz-Thompson bias vs SD/RMSE targeting theta_lang
    ht_labels = [f"{r['design']}\n({r['estimator'].replace('hajek_ht', 'HT')})" for r in ht]
    x2 = np.arange(len(ht))
    w2 = 0.27
    ax2.bar(x2 - w2, [float(r["mean_abs_bias_lang"]) for r in ht], width=w2, label="Mean |bias|", color="#0072B2")
    ax2.bar(x2, [float(r["mean_sd"]) for r in ht], width=w2, label="Mean SD", color="#CC79A7")
    ax2.bar(x2 + w2, [float(r["mean_rmse_lang"]) for r in ht], width=w2, label="Mean RMSE", color="#D55E00")
    ax2.set_xticks(x2)
    ax2.set_xticklabels(ht_labels, fontsize=8.0)
    ax2.set_ylabel("Error targeting language estimand (k = 100)")
    ax2.set_title("B. Design vs. Horvitz–Thompson weighting")
    ax2.legend(frameon=False, loc="upper left")

    fig.tight_layout()
    save(fig, "fig4_grambank_prevalence")


def fig5_grambank_universals() -> None:
    pairs = [
        ("VFinal_Postp", "VFinal ~ Postp"),
        ("VFinal_Prep", "VFinal ~ Prep"),
        ("DemN_NumN", "DemN ~ NumN"),
        ("VFinal_Case", "VFinal ~ Case"),
        ("VFinal_GenN", "VFinal ~ GenN"),
        ("VFinal_RelN", "VFinal ~ RelN"),
        ("VInit_Prep", "VInit ~ Prep"),
        ("VFinal_AdjN_strict", "VFinal ~ AdjN (strict)"),
        ("VFinal_AdjN_pooled", "VFinal ~ AdjN (pooled)"),
    ]
    strats = ["random", "genus", "family", "gm", "dv", "perkins", "maxmin-geo", "samba-progressive"]
    s_labels = ["random", "genus", "family", "gm", "dv", "perkins", "maxmin-\ngeo", "samba-\nprog"]

    lookup = {}
    with open(DATA / "grambank_correlations.tsv", encoding="utf-8") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            if r["k"] == "100":
                lookup[(r["pair"], r["strategy"])] = (float(r["phi_mean"]), float(r["chi2_sig_rate"]))

    mat = np.zeros((len(pairs), len(strats)))
    ann = [["" for _ in strats] for _ in pairs]
    for i, (pk, _) in enumerate(pairs):
        for j, st in enumerate(strats):
            phi, sig = lookup[(pk, st)]
            mat[i, j] = 100.0 * sig
            ann[i][j] = f"{100*sig:.0f}%\n({phi:+.2f})"

    fig, ax = plt.subplots(figsize=(8.6, 5.1))
    im = ax.imshow(mat, cmap="YlGnBu", vmin=0, vmax=100, aspect="auto")
    ax.set_xticks(np.arange(len(strats)))
    ax.set_xticklabels(s_labels)
    ax.set_yticks(np.arange(len(pairs)))
    ax.set_yticklabels([lbl for _, lbl in pairs])
    ax.grid(False)

    for i in range(len(pairs)):
        for j in range(len(strats)):
            val = mat[i, j]
            txt_col = "white" if val >= 62 else "#1a1a1a"
            ax.text(j, i, ann[i][j], ha="center", va="center", fontsize=7.3, color=txt_col)

    cbar = fig.colorbar(im, ax=ax, fraction=0.032, pad=0.02)
    cbar.set_label("Unadjusted χ² rejection rate at p < 0.05 (%)")
    ax.set_title("Unadjusted rejection rate and mean φ across strategies (Grambank, k = 100, 50 seeds)")
    fig.tight_layout()
    save(fig, "fig5_grambank_universals")


def fig6_simulation() -> None:
    rmap = {}
    with open(DATA / "simulation_results.tsv", encoding="utf-8") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            rmap[(r["regime"], r["method"])] = r

    order = [
        ("full_unadjusted_chi2", "Full (n=2,387)"),
        ("random", "random (k=100)"),
        ("genus", "genus"),
        ("family", "family"),
        ("gm", "gm"),
        ("dv", "dv"),
        ("perkins", "perkins"),
        ("grid", "grid"),
        ("greedy-pd", "greedy-pd"),
        ("maxmin-geo", "maxmin-geo"),
        ("samba-progressive", "samba-prog"),
    ]
    y = np.arange(len(order))
    h = 0.26

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.0, 4.7), sharey=True)
    for ax, regime, title, ref_x in [
        (ax1, "null_rho0", "A. True Type I error under independent null (ρ = 0)", 5.0),
        (ax2, "corr_rho045", "B. Statistical power under correlated evolution (ρ = 0.45)", None),
    ]:
        chi = [100.0 * float(rmap[(regime, m)]["chi2_rej_rate"]) for m, _ in order]
        dry = [100.0 * float(rmap[(regime, m)]["dryer_rej_rate"]) for m, _ in order]
        gls = [100.0 * float(rmap[(regime, m)]["gls_rej_rate"]) if rmap[(regime, m)]["gls_rej_rate"] != "nan" else np.nan for m, _ in order]
        ax.barh(y - h, chi, height=h, label="Unadjusted χ²", color="#D55E00", alpha=0.88)
        ax.barh(y, dry, height=h, label="Dryer 6-area test (two-sided)", color="#009E73", alpha=0.88)
        gls_y = [yi + h for yi, v in zip(y, gls) if not np.isnan(v)]
        gls_v = [v for v in gls if not np.isnan(v)]
        ax.barh(gls_y, gls_v, height=h, label="Phylogenetic-spatial GLS", color="#0072B2", alpha=0.92)
        if ref_x is not None:
            ax.axvline(ref_x, color="#333333", ls="--", lw=1.0, label="Nominal α = 5%")
        ax.set_title(title)
        ax.set_xlabel("Rejection rate at p < 0.05 (%, 100 simulated worlds)")

    ax1.set_yticks(y)
    ax1.set_yticklabels([lbl for _, lbl in order])
    ax1.invert_yaxis()
    ax1.set_xlim(0, 62)
    ax2.set_xlim(0, 108)
    handles, labels = ax1.get_legend_handles_labels()
    fig.legend(handles, labels, frameon=False, loc="lower center", ncol=4, bbox_to_anchor=(0.5, 0.0))
    fig.tight_layout(rect=(0.0, 0.08, 1.0, 1.0))
    save(fig, "fig6_simulation")


def main() -> int:
    fig1_tradeoff()
    fig2_trees_between()
    fig3_published_audit()
    fig4_grambank_prevalence()
    fig5_grambank_universals()
    fig6_simulation()
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
