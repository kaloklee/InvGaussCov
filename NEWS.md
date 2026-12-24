# InvGaussCov 0.1.0

* Initial release implementing `IG-Gamma` (`mixing = "gamma"`) and conjugate
  size-biased truncated normal (`mixing = "sbtn2"`, `"sbtn3"`, `"sbtn1"`)
  Inverse-Gaussian models with time-varying and time-invariant covariates.
* Exported functions: `IGcov_MLE()`, `IGcov_expected_value()`,
  `IGcov_log_pred_density()`, `IGcov_plot_mixing()`, `IGcov_plot_obs()`,
  `IGcov_plot_avg()`, and `print.IGcov()`.
* Includes simulated datasets `ig_data` (1,000 subjects) and `ig_data_sample`
  (300 subjects) and a full mathematical derivation vignette.
