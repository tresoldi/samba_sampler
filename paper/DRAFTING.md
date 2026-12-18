# Drafting Notes & Decision Log

## Locked-in Strategic Decisions (2026-12-17)

1. **Genre & Thesis:** Theoretical, philosophical, and statistical paper on language
   sampling in typology, combining (a) sampling as an explicit four-layer
   measurement problem, (b) historical-methodological synthesis from
   Bell/Perkins/Dryer/Rijkhoff/Miestamo to phylogenetic/metric methods, and
   (c) empirical sensitivity on real typological data. SAMBA is presented as a
   welcome open reference implementation (Section 4, ~1–2 pages), not the core.
2. **Target Venue:** *Linguistic Typology* (De Gruyter) or *Language Dynamics and Change*.
3. **Structure:** 6 sections (Strategies and Diagnostics merged into Section 3).
4. **Model-based control debate:** Dedicated subsection (Section 2.4) contrasting
   design-based sampling with phylogenetic/spatial mixed models (e.g., Guzmán
   Naranjo & Becker 2022), framing them as complementary.
5. **Empirical studies:**
   - Structural benchmark (`world`, `bouckaert2025`, `grambank`, plus `between` sweep).
   - Published-sample audit: both canonical benchmarks (WALS 100/200, Dryer,
     Miestamo, Rijkhoff & Bakker, Perkins) AND a structured mini-survey of recent
     *Linguistic Typology* empirical articles with open language lists.
   - Grambank inference suite: (a) feature-wide univariate prevalence bias/variance,
     (b) Dryer's area test stability across strategies and genus models, and
     (c) 6–10 classic Greenbergian / implicational correlations.
6. **Prose style:** Follow the author's voice and constraints recorded in
   `STYLE_PROMPT.md` ("this work", measured limits, serial comma, British
   spelling where journal allows, no generic AI tells, no unverified numbers).

## Pre-Experiment Blockers / Work Items

- [x] **Verify `dv` (Diversity Value) against Rijkhoff & Bakker (1998: 269–282):**
  Completed 2026-12-17 against the primary text. Updated `src/strategy.c`
  (Level 0 top-node exclusion, flat-group DV = 1.5 vs. isolate DV = 1.0,
  adapted $N_{\max}$ at each recursive level, three-phase allocation matching
  Table 6, Strategy c for $q < \text{children}$), added C unit tests
  (ASAN/UBSAN clean), regenerated `tests/golden/samples.json`, synced R
  sources, and updated `docs/method/strategies.md`. Note: rebuild
  `web/samba.wasm` (`make wasm`) and rerun `analysis/comparison/compare.py`
  when ready so WASM and comparison tables reflect the finalized `dv`.
- [x] **Pin Grambank v1.0.3 feature tables (`values.csv`, `parameters.csv`):**
  Completed 2026-12-17 in `paper/data/grambank/` (`parameters.csv` SHA-256
  `ff5a675e...`, `values.csv` SHA-256 `b5ad6480...`) and ran the full 3-part
  sensitivity suite (`paper/analysis/grambank_experiments.py`, 2,250 samples
  over 2,387 languages and 189 binary features).
- [x] **Assemble canonical & recent published sample lists:**
  Completed 2026-12-17 in `paper/data/samples/` (16 official CLDF published
  samples: 7 canonical — WALS 100, WALS 200, Nichols 1992, Haspelmath 1997,
  Sinnemäki 2010, Dryer 2018, LAPSyD — and 9 recent 2019–2023 studies —
  Easterday 2019, Tang & Her 2019, Levshina 2021, Seržant & Janic 2021,
  Veselinova 2022, TeDDi 2022, DoReCo 2022, Inglese 2023, Jacques 2023)
  evaluated in `paper/analysis/audit_published.py` against 500-replicate null
  baselines on `glottolog-asjp` and `bouckaert2025`.
- [ ] **Check R package status:** `README.md` notes `r/` is written but not yet
  checked; ensure any claim in Section 4 about the R package matches verified
  status at submission time.
