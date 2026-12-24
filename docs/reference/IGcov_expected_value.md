# Posterior Conditional Expected Value for a Future Observation

Computes \\E\[Z\_{x+1} \mid H_x, w\_{x+1}\] = e^{w\_{x+1}^\top \beta}\\
E\[M \mid H_x\]\\, the posterior conditional expectation of a future
outcome given each subject's observed history and the covariate values
of the future observation.

## Usage

``` r
IGcov_expected_value(fit, newdata, history = NULL)
```

## Arguments

- fit:

  A fitted model of class `"IGcov"` from
  [`IGcov_MLE`](https://kaloklee.github.io/InvGaussCov/reference/IGcov_MLE.md).

- newdata:

  Data frame of future observations, containing the subject identifier
  column and any covariates used in the fit.

- history:

  Optional data frame of past observations (subject, outcome, and
  covariates). If `NULL`, all subjects are treated as having no prior
  history (returning the prior baseline expectation).

## Value

A data frame with one row per row of `newdata`: the subject identifier,
`n_obs` (number of past observations used), and `expected_value`. For
`mixing = "gamma"`, entries are `NA` when \\q \le 1\\.

## Examples

``` r
fit <- IGcov_MLE(Value ~ x_tvc + group + segment, data = ig_data_sample,
                 subject = "Id")
last_rows <- ig_data_sample[!duplicated(ig_data_sample$Id, fromLast = TRUE), ]
future <- last_rows[1:5, c("Id", "x_tvc", "group", "segment")]
future$x_tvc <- 0.1
IGcov_expected_value(fit, newdata = future, history = ig_data_sample)
#>   Id n_obs expected_value
#> 1  2     6       33.31864
#> 2  3     3       17.70671
#> 3  4     3       15.82735
#> 4  6     6       47.16500
#> 5 16     6       39.03600
```
