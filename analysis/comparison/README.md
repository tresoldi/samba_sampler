# Strategies compared

The core comparison for the SAMBA paper: every strategy at k = 50, 100 and
200 on the bundled world, 20 samples each, measured on the release tree and
great-circle distance, with percentiles against 200 random samples.

    python analysis/comparison/compare.py

writes `results.tsv` (one row per sample: k, strategy, seed, size, every
measure and its percentile) and `summary.md` (means ± standard deviations).
The run is deterministic; rerun after any change to the strategies or the
bundle and commit both files. It takes about ten minutes on four cores.
