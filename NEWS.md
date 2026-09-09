# brmDE NEWS

## brmDE 0.1.2

* Intercept prior is now `log(mean(counts / exp(offset)))`. All-zero genes error.
* `estimate_dispersion_prior()` uses `edgeR::scaleOffset()`.
* Breaking: `offset` is now `offset_column`, and is required. Pass the TMM
  column (`log(1 / multiplier)`) to both `estimate_dispersion_prior()` and
  `estimate()`.
* `estimate_dispersion_prior()` wants a fixed-effect formula (`~ dex + cell`,
  not `~ dex + (1 | cell)`).
* HPC pipeline needs `tidytargets (>= 0.0.14)`.
* HPC `hypothesis()` / `adjust()` look up targets in `$targets` (tidytargets
  0.0.14) rather than `names()` of the pipeline object.
* `test_assumptions_dispersion` vignette uses one core on Windows, where
  `mclapply(mc.cores > 1)` is not supported.
* `estimate(bundle = 1)` is one gene per branch.
