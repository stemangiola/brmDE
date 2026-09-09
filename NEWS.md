# brmDE NEWS

## brmDE 0.1.2

* Intercept prior is now `log(mean(counts / exp(offset)))`. All-zero genes error.
* `estimate_dispersion_prior()` uses `edgeR::scaleOffset()`.
* Breaking: `offset` is now `offset_column`, and is required. Pass the TMM
  column (`log(1 / multiplier)`) to both `estimate_dispersion_prior()` and
  `estimate()`.
* `estimate_dispersion_prior()` wants a fixed-effect formula (`~ dex + cell`,
  not `~ dex + (1 | cell)`).
* HPC pipeline needs `tidytargets (>= 0.0.13)`, which keeps the graph in
  `$targets` and generates `{store}.R` when the pipeline runs rather than as
  each step is added. `hypothesis()`, `adjust()`, and `plot_volcano()` look
  for their upstream target there, so they no longer report a missing
  `brms_fit` on a pipeline that has one.
* `estimate(bundle = 1)` is one gene per branch.
