# Plot Observed versus Fitted Subject-Average Outcome

Compares the observed distribution of each subject's average outcome per
observation, \\\bar{z}\\, against the distribution implied by a fitted
`"IGcov"` model.

## Usage

``` r
IGcov_plot_avg(
  fit,
  data,
  max_subjects = 5000,
  n = 250,
  xlab = "Average outcome per observation",
  ylab = "Density",
  main = "Observed versus fitted subject-average outcome"
)
```

## Arguments

- fit:

  A fitted model of class `"IGcov"` from
  [`IGcov_MLE`](https://kaloklee.github.io/InvGaussCov/reference/IGcov_MLE.md).

- data:

  Data frame used to fit the model (subject, outcome, and covariate
  columns).

- max_subjects:

  Maximum number of subjects used to average the fitted curve. Default
  `5000`.

- n:

  Number of grid points. Default `250`.

- xlab, ylab, main:

  Axis labels and main title.

## Value

Invisibly returns a list with `grid`, `observed`, `fitted`,
`n_subjects`, and `n_time_varying`.

## Details

- When covariates are absent or time-invariant within each subject,
  \\\bar{Z} \mid \psi \sim \mathrm{IG}(e^\eta/\psi,\\ x\lambda e^\eta)\\
  and the plotted density is **exact**.

- When covariates vary across a subject's observations, the average is
  approximated by matching its exact conditional mean and variance given
  \\\psi\\ to an Inverse Gaussian with effective shape
  \\\tilde{\lambda}\_{\text{eff}} = \lambda a_1^2 / a_2\\ and scale
  \\e^{\tilde{\eta}} = a_1 / x\\, where \\a_1 = \sum_j e^{\eta_j}\\ and
  \\a_2 = \sum_j e^{2\eta_j}\\.

## Examples

``` r
fit <- IGcov_MLE(Value ~ x_tvc + group + segment, data = ig_data_sample,
                 subject = "Id")
IGcov_plot_avg(fit, ig_data_sample)
```
