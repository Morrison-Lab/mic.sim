# mic.sim

An R package for modeling minimum inhibitory concentration (MIC) data.
MICs are interval-censored on the log2 scale.
`mic.sim` fits a mixture of Gaussian components to them with an EM algorithm,
so that the component means and the component weights can change smoothly over time.

## How to install

```r
# install.packages("remotes")
remotes::install_github("ucdavis/mic.sim")
```

## Example

Data can be simulated with `simulate_mics()` or imported with `import_mics_with_metadata()`.
Models are fitted with `fit_EM()`, and `plot_fm()` and `plot_likelihood()` plot the results.

```r
library(mic.sim)

simulate_mics() |>
  fit_EM(visible_data = _, pre_set_degrees = c(4, 2), verbose = 0) |>
  plot_fm()
```

If `pre_set_degrees` is left out, `fit_EM()` chooses the degrees of freedom by cross-validation.
