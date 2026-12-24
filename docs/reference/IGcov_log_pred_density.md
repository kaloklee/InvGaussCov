# Exact Posterior Predictive Log-Density

Evaluates \\\log f(z\_{\text{new}} \mid H_x, w\_{\text{new}})\\ for each
row of `newdata`, given each subject's observed `history`. Useful for
out-of-sample holdout scoring and model comparison.

## Usage

``` r
IGcov_log_pred_density(fit, newdata, history = NULL)
```

## Arguments

- fit:

  A fitted model of class `"IGcov"` from
  [`IGcov_MLE`](https://kaloklee.github.io/InvGaussCov/reference/IGcov_MLE.md).

- newdata:

  Data frame of future observations containing the subject identifier,
  outcome column, and covariates.

- history:

  Optional data frame of past observations. If `NULL`, evaluates the
  marginal log-density for a subject with no prior history.

## Value

Numeric vector of predictive log-densities, one per row of `newdata`.

## Examples

``` r
fit <- IGcov_MLE(Value ~ x_tvc + group + segment, data = ig_data_sample,
                 subject = "Id")
IGcov_log_pred_density(fit, newdata = ig_data_sample[1:5, ])
#> [1] -3.573514 -5.609067 -3.979513 -3.396050 -3.491628
```
