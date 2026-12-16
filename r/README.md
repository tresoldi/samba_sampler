# sambasampler (R)

R bindings to SAMBA, *Sampling And Measuring Balance Across languages*. The
C library is compiled into the package; samples are identical to those of the
Python package and the web tool.

```r
# install.packages("remotes")
remotes::install_github("tresoldi/samba_sampler", subdir = "r")

library(sambasampler)
world <- samba_load()
r <- samba_sample(world, "genus", k = 100, seed = 1, require = "grambank", max_per_family = 3)
r$samples[[1]]
samba_evaluate(world, r$samples[[1]], baseline = 1000)
```

The C sources in `src/samba/`, the bundle in `inst/bundle/` and the golden
samples are copies made by `tools/sync_r_sources.py` in the repository; do not
edit them here.
