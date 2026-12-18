# Paper Outline

**Working Title:** *Language Sampling as a Measurement Problem: Theory, Diagnostics, and Empirical Sensitivity in Typology*

**Target Venue:** *Linguistic Typology* (De Gruyter) or *Language Dynamics and Change*
**Target Length:** ~10,000–12,000 words (main text) + Supplementary Material

## Core Thesis

Language sampling in typology is an epistemological and statistical modelling
decision, not a mechanical preliminary. Every sampling method optimizes a
different formal objective (structural variety, distributional estimation,
phylogenetic diversity, or spatial dispersion) under implicit layers of
assumption (the sampling universe, relational structure, selection objective,
and stochastic realization). Because these objectives trade off directly against
one another, no single "balanced" sample exists. By unifying classical
typological sampling methods and modern phylogenetic/metric-dispersion
algorithms in one framework, evaluating samples against universe-matched null
baselines, and measuring how substantive typological inferences on Grambank
depend on sampling choices, we make sampling transparent, auditable, and
reproducible.

---

## 1. Introduction (~1,000 words)

- Historical centrality of language sampling in linguistic typology (Greenberg 1963 to modern global databases).
- The persistent illusion of a single "balanced sample": why balance is multi-dimensional and context-dependent.
- Three contributions of this work:
  1. A theoretical, philosophical, and historical-methodological synthesis treating language sampling as a four-layer measurement problem.
  2. A unified taxonomy of sampling strategies and universe-matched null-baseline diagnostics, accompanied by an open, deterministic reference implementation (SAMBA).
  3. Three empirical studies: (a) structural trade-offs across universes and trees, (b) an audit of canonical and recent published typological samples, and (c) sensitivity of typological inference on Grambank.
- Roadmap of Sections 2–6.

## 2. Epistemological and Statistical Foundations (~2,500 words)

### 2.1 The target population and bibliographic bias
- Attested living and documented languages vs. the unobservable space of *possible human languages* (Maslova 2000; Croft 2003; Bickel 2007, 2015).
- Historical contingency, differential extinction, and *bibliographic/convenience bias*: the gap between Glottolog 5.3 (⟦bundle_languages⟧ languages) and major typological databases (WALS: ⟦flag_wals⟧; Grambank: ⟦flag_grambank⟧; PHOIBLE: ⟦flag_phoible⟧; Lexibank: ⟦flag_lexibank⟧).

### 2.2 Dependence and Galton's problem
- Genealogical inheritance (vertical) and areal diffusion (horizontal) as continuous, multi-scale dependencies.
- Why "one language per family" is neither necessary nor sufficient for statistical independence (inter-family contact; deep vs. shallow families; isolates vs. macro-families).

### 2.3 Sampling goals: variety, probability, and replication
- Recasting Rijkhoff & Bakker (1998) and Miestamo et al. (2016) statistically:
  - *Variety sampling*: maximizing structural/genealogical coverage and tail discovery.
  - *Probability sampling*: unbiased estimation of distributional tendencies under an explicit target estimand.
  - *Disjoint multi-sampling* (a third, under-discussed goal): non-overlapping samples (`max_uses=1`) for out-of-sample replication, cross-validation, and robustness checks.

### 2.4 Design-based sampling vs. model-based control
- Directly addressing the "big data" objection: if we have Grambank/WALS and phylogenetic/spatial mixed models (e.g., Guzmán Naranjo & Becker 2022), do we still need language sampling?
- Why design-based sampling and model-based control are complementary: sampling remains indispensable for resource-bounded grammar mining and fieldwork, variety discovery, model-free sanity checks, replication splits, and auditing model assumptions.

### 2.5 Four layers of a sampling procedure
1. *Universe and eligibility* (filters, database availability, hard caps).
2. *Relational structure* (taxonomy/genera, trees, common root vs. forest `between`, spatial/areal frames).
3. *Selection objective* (uniform, stratified/quota, weighted, phylogenetic diversity, max-min vs. max-sum dispersion).
4. *Stochastic realization* (sampling variance across seeds, tie-breaking, cross-platform determinism).

## 3. Sampling Methods and Balance Diagnostics (~3,200 words)

### 3.1 Simple and constrained random sampling
- `random` with eligibility filters and `max_per_genus` / `max_per_family` caps: the natural baseline and null model.

### 3.2 Genealogical and stratified-quota methods
- One-per-genus (`genus`, Dryer 1989) and one-per-family (`family`).
- Stratified quotas (`quota`), including Bell's (1978) genus-proportional family allocation and family rotation (Miestamo et al. 2016).
- Genus–Macroarea (`gm`, Miestamo 2005; Miestamo et al. 2016) over Dryer's (1992) six areas; rounding (Hamilton's largest remainders) and Glottolog vs. WALS genera.
- Diversity Value (`dv`, Rijkhoff et al. 1993; Rijkhoff & Bakker 1998) — verified against the primary text before final runs; topological vs. branch-length sensitivity.

### 3.3 Spatial and dual-constraint methods
- Equal-area spatial cells (`grid`) and Perkins's (1980, 1992) dual constraint (`perkins`: one per family, one per spatial cell).
- Why spatial uniformity distorts genealogical representation.

### 3.4 Probability-weighted sampling
- `weighted` without replacement by `genus`, `family`, or Gerstein–Sonnhammer–Chothia (1994) phylogenetic weights (`gsc`).
- Soft vs. hard genealogical control; sensitivity of GSC to tree polytomies vs. resolved branch lengths.

### 3.5 Phylogenetic and metric-dispersion optimization
- Rooted phylogenetic diversity (`greedy-pd`, Faith 1992; Steel 2005; Pardi & Goldman 2005).
- Metric dispersion: farthest-point insertion (`maxmin`, Gonzalez 1985) vs. max-sum / mean-pairwise optimization (`samba`, `samba-progressive`).
- The periphery effect (max-sum vs. max-min), combined distances (`tree,geo`), distance scaling (`max`, `quantile`, `zscore`), and inter-family tree geometry (`between=root` vs. forest `between=f`).
- **Table 1:** Unified taxonomy of sampling strategies (family, implicit objective, required inputs, primary trade-offs).

### 3.6 Diagnostics of sample balance and their pitfalls
- Raw counts and coverage ratios (`genera`, `families`, `macroareas`, duplicates).
- Phylogenetic metrics (`PD`, `MPD`, `MNTD`) and the *common-root saturation effect* (why `mpd_within` and `score_within` are necessary).
- Geographic spread (`geo_mean_km`, `geo_min_km`, `geo_mntd_km`) and why mean distance masks clustering.

### 3.7 Universe-matched null baselines and areal consistency
- Evaluating any sample—algorithmic or hand-curated—by its empirical percentile among *N* random samples drawn from the *same* universe and constraints (`baseline`).
- Dryer's (1989, 1992) area sign test (`dryer_p`, `dryer_proportion`) as a diagnostic of areal consistency.

## 4. An Open Reference Implementation: SAMBA (~1,000 words)

- Concise presentation of SAMBA 1.0 as the deterministic instrument implementing Sections 2–3:
  - Portable C99 core with bit-identical cross-platform determinism (`xoshiro256**`, Lemire bounded ints, `fdlibm` trigonometry, locale-independent parsing, fixed traversal order).
  - Bindings for Python (`samba_sampler`), R (`sambasampler`), WebAssembly/JavaScript, and an install-free browser application with map visualization and methods-paragraph export.
  - Self-contained `recipe` format for exact reproduction and reporting.
  - Bundled `glottogenera-1.5.0` / Glottolog 5.3 data (4 tree/genus models, 6 database flags, Dryer areas) plus support for user datasets, trees, and distance matrices.
- **Box 1 / Listing 1:** Compact reproducible recipe example (draw, evaluate with null baseline, and disjoint multi-sample split).

## 5. Empirical Studies (~3,200 words)

### 5.1 Structural trade-offs across universes, trees, and sample sizes
- Systematic benchmark across all strategies at *k* = 50, 100, 200 (and 500 where feasible), 20+ seeds, across `world` (`glottolog-asjp`), `bouckaert2025` (dated resolved tree), and `grambank` (realistic empirical universe), plus `between` sensitivity.
- **Figure 1:** Trade-off frontier (genealogical/phylogenetic coverage vs. geographic MNTD percentile) across strategies and universes.
- **Figure 2:** Tree-resolution and `between` sensitivity (`glottolog-asjp` vs. `bouckaert2025`, highlighting `weighted-gsc` and within-family structure).
- **Table 2:** Summary metrics and null-baseline percentiles across core strategies.

### 5.2 Auditing published typological samples
- **Part A (Canonical benchmarks):** WALS 100, WALS 200, Dryer (1992), Miestamo (2005), Rijkhoff & Bakker (1998), Perkins (1992) — mapped to Glottolog 5.3 and evaluated against universe-matched random baselines.
- **Part B (Recent practice mini-survey):** Structured survey of ~15–20 recent empirical papers from *Linguistic Typology* (open language lists), classifying their stated sampling method and scoring their realized samples against SAMBA baselines and alternatives.
- **Figure 3 / Table 3:** Where published samples sit in the genealogical–geographic balance space relative to random baselines and algorithmic strategies.

### 5.3 Sensitivity of typological inference on Grambank
- **5.3.1 Univariate prevalence:** Feature-wide bias and variance of estimated global frequencies across Grambank features, stratified by phylogenetic vs. areal concentration.
- **5.3.2 Dryer's area test:** Stability of areal sign-test significance (`dryer_p < 0.05`) across sampling strategies and genus definitions (`glottolog-asjp`, `bouckaert2025`, `wals_genus`).
- **5.3.3 Classic implicational universals:** 6–10 well-known Greenbergian / grammatical correlations (e.g., VO/OV with adpositions, genitives, relative clauses, morphological marking) evaluated across strategies, measuring effect-size drift and agreement/disagreement on significance.
- **Figure 4:** Feature-wide prevalence variance and bias across strategies on Grambank.
- **Figure 5:** Effect-size and significance stability of classic typological correlations across strategies.

## 6. Discussion and Practical Recommendations (~1,200 words)

- **Matching strategy to research question:** Concrete decision guide (variety discovery, probability estimation, areal control, replication/train-test splits, sensitivity sweeps).
- **Minimal reporting standard:** Reporting universe, relational model, strategy + `recipe`, null-baseline percentiles, and sensitivity across ≥2 distinct strategies.
- **Limitations and open problems:** Classification/tree uncertainty, missing data in typological databases, diachronic vs. synchronic estimands, and integrating design-based sampling with model-based phylogenetic/spatial inference.
- **Conclusions.**
