# Changelog

## InvGaussCov 0.1.0

- Initial release implementing `IG-Gamma` (`mixing = "gamma"`) and
  conjugate size-biased truncated normal (`mixing = "sbtn2"`, `"sbtn3"`,
  `"sbtn1"`) Inverse-Gaussian models with time-varying and
  time-invariant covariates.
- Exported functions:
  [`IGcov_MLE()`](https://kaloklee.github.io/InvGaussCov/reference/IGcov_MLE.md),
  [`IGcov_expected_value()`](https://kaloklee.github.io/InvGaussCov/reference/IGcov_expected_value.md),
  [`IGcov_log_pred_density()`](https://kaloklee.github.io/InvGaussCov/reference/IGcov_log_pred_density.md),
  [`IGcov_plot_mixing()`](https://kaloklee.github.io/InvGaussCov/reference/IGcov_plot_mixing.md),
  [`IGcov_plot_obs()`](https://kaloklee.github.io/InvGaussCov/reference/IGcov_plot_obs.md),
  [`IGcov_plot_avg()`](https://kaloklee.github.io/InvGaussCov/reference/IGcov_plot_avg.md),
  and
  [`print.IGcov()`](https://kaloklee.github.io/InvGaussCov/reference/print.IGcov.md).
- Includes simulated datasets `ig_data` (1,000 subjects) and
  `ig_data_sample` (300 subjects) and a full mathematical derivation
  vignette.
