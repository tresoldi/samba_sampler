# Known-Truth Phylogenetic + Spatial Simulation (Section 5.4)

100 simulated worlds on 2387 Grambank languages (`bouckaert2025` tree covariance 0.50 + exponential spatial kernel 1500 km 0.35 + white noise 0.15).

| method | k | Null (rho=0): chi2 Type I | Null: Dryer Type I | Null: GLS Type I | Corr (rho=0.45): chi2 Power | Corr: Dryer Power | Corr: GLS Power |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| full_unadjusted_chi2 | 2387 | 56% | 3% | 7% | 100% | 96% | 100% |
| random | 100 | 12% | 2% | 7% | 79% | 30% | 68% |
| genus | 100 | 3% | 3% | – | 82% | 34% | – |
| family | 100 | 10% | 1% | – | 87% | 2% | – |
| gm | 100 | 10% | 1% | 6% | 85% | 35% | 81% |
| dv | 100 | 12% | 4% | – | 88% | 24% | – |
| perkins | 100 | 6% | 2% | – | 88% | 30% | – |
| grid | 100 | 8% | 1% | – | 78% | 25% | – |
| greedy-pd | 100 | 3% | 2% | – | 87% | 29% | – |
| maxmin-geo | 100 | 6% | 1% | – | 84% | 25% | – |
| samba-progressive | 100 | 3% | 1% | – | 83% | 27% | – |
