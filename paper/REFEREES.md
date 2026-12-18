# Anticipated Referee Objections & Responses

Tracking likely objections from *Linguistic Typology* and *Language Dynamics and
Change* reviewers so the manuscript addresses them proactively.

1. **"Why sample at all in 2026 when we have Grambank/WALS and phylogenetic/spatial GLMMs (Guzmán Naranjo & Becker 2022)?"**
   - *Where addressed:* Section 2.4 (dedicated subsection) and Section 6.
   - *Core answer:* Model-based control requires complete, pre-coded global
     databases and parametric assumptions about phylogenetic/spatial covariance.
     Design-based sampling remains indispensable whenever coding is
     resource-bounded (reading reference grammars, fieldwork, corpus annotation),
     when the goal is variety/tail discovery rather than regression, when
     disjoint replication or train/test splits are needed, and as a model-free
     sensitivity check. The two approaches are complementary.

2. **"Is your implementation of Diversity Value (`dv`) faithful to Rijkhoff & Bakker (1998)?"**
   - *Where addressed:* Section 3.2 and `docs/method/strategies.md`.
   - *Status:* Verified directly against Rijkhoff & Bakker (1998: 269–281, Fig. 1,
     Tables 4, 6, 8, 9, 10). Implements Level 0 top-node exclusion, preterminal
     lineage extension, isolate DV = 1.0, flat-group DV = 1.5, adapted $N_{\max}$
     at each recursive level, three-phase allocation for $q > \text{children}$,
     and Strategy (c) proportional draw without replacement for $q < \text{children}$.

3. **"Does your `gm` implementation match Miestamo, Bakker & Arppe (2016)?"**
   - *Where addressed:* Section 3.2 (explicitly noting largest-remainders rounding
     so shares always sum to *k*, the difference between WALS genera and
     `glottogenera`, and the handling of second languages per genus beyond the
     primary sample; tested against Table 2 of Miestamo et al. 2016 in
     `python/tests/test_samba.py`).

4. **"Dryer's six areas are a specific historical convention; why use them alongside Glottolog's six macroareas?"**
   - *Where addressed:* Section 3.2, Section 3.7, and `docs/guide/bundle.md`.
   - *Core answer:* Both are exposed explicitly as columns (`macroarea` and
     `dryer_area`), allowing direct comparison and faithful reproduction of
     Dryer's (1989, 1992) and Miestamo et al.'s (2016) methods, while also
     documenting the two boundary choices needed for Glottolog (Hmong-Mien and
     Central America).

5. **"Grambank itself is a convenience/bibliographically biased universe; aren't your Section 5.3 experiments confounded by Grambank's own bias?"**
   - *Where addressed:* Section 2.1, Section 5.1, and Section 5.3.
   - *Core answer:* That is precisely part of the point. Section 5.1 contrasts
     the full Glottolog world against the Grambank universe to quantify
     bibliographic shrinkage, and Section 5.3 measures *sensitivity across
     sampling strategies within a realistic empirical universe* (the exact
     situation working typologists face), while using full-Grambank /
     genus-weighted estimands transparently rather than claiming Grambank equals
     all human languages.

6. **"Isn't this secretly a software paper for SAMBA?"**
   - *Where addressed:* Overall architecture.
   - *Core answer:* Sections 1–3 are completely tool-independent; SAMBA occupies
     only ~1–2 pages in Section 4 as a reference implementation, and Section 5
     tests substantive typological and methodological hypotheses (structural
     trade-offs, published-sample audits, and Grambank inference sensitivity)
     rather than software benchmarks.
