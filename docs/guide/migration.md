# From 0.3 to 1.0

SAMBA 1.0 shares its name and purpose with 0.3, not its code or API.

| 0.3 | 1.0 |
| --- | --- |
| `LanguageSampler().sample(k)` | `samba.load().sample("samba", k=k)` |
| `Sampler(matrices, tables, mweights, tweights)` | a `Dataset` with trees and matrices; weights in `distance="tree*2,matrix:walking"` |
| `algorithm="standard"`, `subpop` | `strategy="samba"`, `candidates` |
| `algorithm="progressive"`, `candidates_ratio` | `strategy="samba-progressive"`, `pool` |
| `summary="mean"` (sum over pairs divided by k) | always the mean over pairs |
| `freq_weight` (overlap across samples) | not yet; planned as overlap control for `samples > 1` |
| GLED, haversine and walking matrices in `etc/` | model trees from glottogenera, great-circle distance computed on demand; walking distance to come as a matrix |

The 0.3 selection drew one candidate with probability proportional to its
score; 1.0 keeps the best. Samples from 0.3 cannot be reproduced with 1.0;
install `samba_sampler<1` for that.
