# Print a Fitted Inverse-Gaussian Mixture Model

Print a Fitted Inverse-Gaussian Mixture Model

## Usage

``` r
# S3 method for class 'IGcov'
print(x, digits = 4, ...)
```

## Arguments

- x:

  A fitted model of class `"IGcov"` from
  [`IGcov_MLE`](https://kaloklee.github.io/InvGaussCov/reference/IGcov_MLE.md).

- digits:

  Number of significant digits to print. Default `4`.

- ...:

  Unused.

## Value

`x`, invisibly.

## Examples

``` r
fit <- IGcov_MLE(Value ~ 1, data = ig_data_sample, subject = "Id")
print(fit, digits = 3)
#> Inverse-Gaussian mixture model (IG-Gamma)
#> 
#>                      Estimate Std. Error Lower 95% Upper 95%
#> lambda (shape)          51.60      2.800     46.40     57.40
#> q (mixture shape)        4.23      0.591      3.22      5.57
#> gamma (mixture rate)    94.30     14.100     70.30    126.00
#> 
#> Negative log-likelihood: 3998.991
#> Convergence code: 0
```
