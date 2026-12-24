# Plot the Mixing Distribution of a Fitted Inverse-Gaussian Mixture Model

Plots the fitted heterogeneity distribution either on the latent
baseline mean scale \\M = 1 / \psi\\ (`scale = "mean"`, default) or on
the inverse baseline mean scale \\\psi = 1 / M\\ (`scale = "psi"`).

## Usage

``` r
IGcov_plot_mixing(
  fit,
  scale = c("mean", "psi"),
  coverage = 0.99,
  n = 400,
  xlab = NULL,
  ylab = "Density",
  main = NULL,
  ...
)
```

## Arguments

- fit:

  A fitted model of class `"IGcov"` from
  [`IGcov_MLE`](https://kaloklee.github.io/InvGaussCov/reference/IGcov_MLE.md).

- scale:

  Either `"mean"` (latent baseline mean \\M = 1/\psi\\, default) or
  `"psi"` (inverse baseline mean \\\psi = 1/M\\).

- coverage:

  Central probability mass used to choose the x-axis range. Default
  `0.99`.

- n:

  Number of grid points. Default `400`.

- xlab, ylab, main:

  Optional axis labels and title.

- ...:

  Further arguments passed to
  [`plot`](https://rdrr.io/r/graphics/plot.default.html).

## Value

Invisibly returns a list with the plotted `grid`, `density`, `mean` (or
`NA` if undefined), and `mode`.

## Details

With covariates in the model, the plotted distribution describes a
baseline subject whose covariates are all 0 on the original scale.

## Examples

``` r
fit <- IGcov_MLE(Value ~ x_tvc + group + segment, data = ig_data_sample,
                 subject = "Id")
IGcov_plot_mixing(fit, scale = "mean")

IGcov_plot_mixing(fit, scale = "psi")
```
