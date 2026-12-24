# Plot Observed versus Fitted Observation-Level Outcome Distribution

Compares the empirical observation-level outcome distribution against
the exact marginal density implied by a fitted `"IGcov"` model, averaged
across the observed covariate rows. Unlike subject-average plots, this
observation-level density is always exact—even when covariates vary over
time.

## Usage

``` r
IGcov_plot_obs(
  fit,
  data,
  log_scale = FALSE,
  max_obs = 2000,
  n = 250,
  xlab = NULL,
  ylab = NULL,
  main = NULL
)
```

## Arguments

- fit:

  A fitted model of class `"IGcov"` from
  [`IGcov_MLE`](https://kaloklee.github.io/InvGaussCov/reference/IGcov_MLE.md).

- data:

  Data frame used to fit the model (subject, outcome, and covariate
  columns).

- log_scale:

  Logical. If `TRUE`, plots on the \\\log(z)\\ scale (helpful for
  inspecting heavy right tails). Default `FALSE`.

- max_obs:

  Maximum number of observation rows used to average the fitted density
  across covariates. Default `2000`.

- n:

  Number of grid points. Default `250`.

- xlab, ylab, main:

  Optional axis labels and title.

## Value

Invisibly returns a list with `grid`, `observed`, and `fitted`
densities.

## Examples

``` r
fit <- IGcov_MLE(Value ~ x_tvc + group + segment, data = ig_data_sample,
                 subject = "Id")
IGcov_plot_obs(fit, ig_data_sample)

IGcov_plot_obs(fit, ig_data_sample, log_scale = TRUE)
```
