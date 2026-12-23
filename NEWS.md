# mic.sim 0.3.0

This is the first version prepared for CRAN.

## New features

* New `mixture_ci()` gives confidence intervals for the component means and mixing weight that allow for unknown component membership.
  It has cluster-robust and bootstrap options.
* `plot_fm()` uses these standard errors for its confidence bands.
  The bands are wider than before when the components overlap.

## Changes that can alter results

* Cross-validation in `fit_EM()` now assigns the folds once per attempt, so every observation is held out exactly once.
  Before, new folds were drawn for each held-out set, which made it repeated random subsampling.
  The degrees of freedom selected for a given seed can change.
* `fit_EM()` now gives a warning if cross-validation fails for every degree set.
  It still fits the first one, as before, so that `cv_results` can be inspected.
* `fit_EM()` now uses `non_linear_term` and `covariates` when it computes the initial weights for a full model.
  Before, a time term not named `"t"` caused an error, and covariates were left out of the starting values.
* Convergence now requires the changes in the log-likelihood and in the component-weight coefficients to be small in both directions.
  Before, a fit could be reported as converged while either was decreasing.
* Data on the MIC scale now give the same fit as data on the log2 scale.
* `maxiter_survreg` is now passed to `survival::survreg()`.
* In `log_reg()`, a split such as `"<8"` no longer counts an MIC of 8 as below the split, and rounded concentrations such as 0.12 and 0.016 are matched to the right dilution.
* Reduced models with `ecoff` or `extra_row` now estimate how the fixed component is spread over the intervals it can produce.
  Before, each of those intervals had probability 1, so the component's probabilities added up to more than 1, which overstated its weight and narrowed the other component.
  Reduced models without either argument are unchanged.
* Cross-validation of a reduced model now rounds `ecoff` on the log2 scale in the same way as the model fit.

## Other bug fixes

* `EM_algorithm()` and `EM_algorithm_reduced()` return a result with `converge = "NO"` when a model fit fails in the first or last iteration.
* `import_mics_with_metadata()` accepts `concentration_by_covariate` again.
  The concentrations are given on the MIC scale and converted with the data.
* `log_reg(data_type = "import")` works, and accepts a separate column of signs.
* `preview_data()` accepts a covariate with more than two levels.
* Invalid arguments now raise errors instead of being ignored.

## Other changes

* `model = "mgcv"` gives a warning that it is experimental, because its component standard deviations are not estimated correctly.
* `simulate_mics()` has a `mean_function` argument, which replaces `E[X|T,C]`.
  The old name still works, with a warning.
