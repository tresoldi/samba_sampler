# Grambank v1.0.3 Sensitivity Summary (Revised)

- Universe: 2387 Grambank v1.0.3 languages matched to Glottolog 5.3; WALS-Grambank overlap: 1342
- Binary features: 189 (16 rare with p < 0.05); two-sided Dryer test

## 1. Design-by-Estimator (Horvitz-Thompson Hajek) targeting theta_lang (k = 100)

| design | estimator | mean |bias| | mean SD | mean RMSE | mean MAE |
| --- | --- | ---: | ---: | ---: | ---: |
| random | unweighted | 0.0049 | 0.0435 | 0.0440 | 0.0352 |
| genus | unweighted | 0.0277 | 0.0444 | 0.0550 | 0.0450 |
| genus | hajek_ht | 0.0126 | 0.0864 | 0.0878 | 0.0700 |
| family | unweighted | 0.0575 | 0.0400 | 0.0746 | 0.0662 |
| family | hajek_ht | 0.0258 | 0.1714 | 0.1743 | 0.1396 |

## 2. Two-sided Dryer's area test across genus models

- All 4 glottogenera models agree (p < 0.05): 172/189 (91.0%)
- Release genus vs. WALS genus disagreements (on 1342 overlap languages): 10/189
- Significant on release genus (two-sided p < 0.05): 109/189

## 3. Clean bivariate correlations (k = 100: phi [eff n, chi2 sig%, Dryer sig%])

| pair | full phi (n, Dryer areas, p) | random | family | gm | dv | perkins | maxmin-geo | samba-prog |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| VFinal_Postp | +0.608 (n=2004, 6:0, p=0.031) | +0.60 (n=83, 100%/32%) | +0.48 (n=87, 100%/2%) | +0.57 (n=88, 100%/28%) | +0.53 (n=87, 100%/14%) | +0.52 (n=88, 100%/30%) | +0.56 (n=87, 100%/6%) | +0.54 (n=84, 100%/18%) |
| VFinal_Prep | -0.699 (n=2101, 0:6, p=0.031) | -0.69 (n=87, 100%/36%) | -0.51 (n=89, 100%/4%) | -0.62 (n=89, 100%/60%) | -0.56 (n=89, 100%/32%) | -0.58 (n=90, 100%/64%) | -0.68 (n=90, 100%/22%) | -0.64 (n=88, 100%/6%) |
| VFinal_GenN | +0.593 (n=1794, 6:0, p=0.031) | +0.60 (n=74, 100%/8%) | +0.34 (n=71, 80%/0%) | +0.45 (n=73, 96%/4%) | +0.41 (n=74, 96%/6%) | +0.44 (n=77, 98%/0%) | +0.50 (n=73, 100%/18%) | +0.50 (n=77, 100%/2%) |
| VFinal_RelN | +0.482 (n=1503, 6:0, p=0.031) | +0.48 (n=63, 96%/8%) | +0.22 (n=54, 38%/0%) | +0.27 (n=57, 52%/10%) | +0.26 (n=56, 54%/6%) | +0.20 (n=64, 34%/2%) | +0.39 (n=71, 94%/0%) | +0.24 (n=60, 36%/2%) |
| VFinal_Case | +0.459 (n=2113, 6:0, p=0.031) | +0.44 (n=88, 100%/6%) | +0.29 (n=90, 86%/0%) | +0.38 (n=91, 100%/20%) | +0.33 (n=91, 90%/6%) | +0.39 (n=90, 100%/8%) | +0.48 (n=89, 100%/12%) | +0.38 (n=88, 100%/0%) |
| VInit_Prep | +0.194 (n=2108, 6:0, p=0.031) | +0.17 (n=87, 40%/0%) | +0.28 (n=88, 78%/0%) | +0.18 (n=89, 38%/0%) | +0.25 (n=89, 74%/2%) | +0.28 (n=90, 80%/0%) | +0.30 (n=90, 86%/0%) | +0.16 (n=89, 28%/0%) |
| DemN_NumN | +0.511 (n=1656, 6:0, p=0.031) | +0.52 (n=69, 100%/0%) | +0.55 (n=64, 100%/0%) | +0.47 (n=69, 100%/2%) | +0.52 (n=66, 100%/0%) | +0.49 (n=71, 100%/24%) | +0.52 (n=68, 100%/0%) | +0.50 (n=72, 100%/0%) |
| VFinal_AdjN_strict | +0.179 (n=1636, 2:4, p=0.688) | +0.16 (n=68, 20%/2%) | -0.03 (n=65, 0%/0%) | +0.07 (n=64, 8%/0%) | +0.02 (n=66, 2%/0%) | +0.01 (n=70, 0%/0%) | +0.28 (n=71, 72%/0%) | +0.22 (n=64, 50%/0%) |
| VFinal_AdjN_pooled | +0.149 (n=1980, 1:5, p=0.219) | +0.13 (n=82, 16%/0%) | -0.02 (n=82, 2%/0%) | +0.06 (n=80, 10%/0%) | +0.03 (n=83, 2%/0%) | +0.06 (n=85, 2%/0%) | +0.29 (n=88, 86%/0%) | +0.25 (n=82, 66%/0%) |

## 4. Mechanistic decomposition of VFinal_AdjN_strict

| scope | n | phi | phi (no Eurasia) | Eurasia share | Major Eur/Pac share |
| --- | ---: | ---: | ---: | ---: | ---: |
| area:Africa | 441 | +0.169 | – | 0.0% | – |
| area:Australia-New Guinea | 163 | -0.117 | – | 0.0% | – |
| area:Eurasia | 173 | +0.120 | – | 100.0% | – |
| area:North America | 149 | -0.214 | – | 0.0% | – |
| area:South America | 157 | -0.150 | – | 0.0% | – |
| area:Southeast Asia & Oceania | 553 | +0.155 | – | 0.0% | – |
| full_minus_Eurasia | 1463 | +0.069 | – | 0.0% | – |
| k100:random | 100 | +0.156 | +0.033 | 9.2% | 34.2% |
| k100:genus | 100 | +0.087 | +0.023 | 6.3% | 19.8% |
| k100:family | 100 | -0.033 | -0.108 | 8.2% | 1.8% |
| k100:gm | 100 | +0.071 | +0.009 | 7.0% | 13.1% |
| k100:dv | 100 | +0.022 | -0.055 | 9.8% | 4.8% |
| k100:perkins | 100 | +0.012 | -0.146 | 19.4% | 5.0% |
| k100:maxmin-geo | 100 | +0.282 | +0.125 | 20.0% | 40.2% |
| k100:samba-progressive | 100 | +0.218 | +0.100 | 11.6% | 11.2% |
