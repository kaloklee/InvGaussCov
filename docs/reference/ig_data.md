# Simulated Repeated-Outcome Inverse-Gaussian Data

Simulated repeated-observation data with time-varying and time-invariant
covariates, generated from the `IG-Gamma` model fitted by
[`IGcov_MLE`](https://kaloklee.github.io/InvGaussCov/reference/IGcov_MLE.md).
`ig_data` holds 1,000 subjects; `ig_data_sample` is a random subset of
300 subjects for quick examples and tests.

## Usage

``` r
ig_data

ig_data_sample
```

## Format

A data frame with one row per observation and 5 variables:

- Id:

  Subject identifier.

- Value:

  Strictly positive outcome value.

- x_tvc:

  Time-varying numeric covariate between 0 and 1.

- group:

  Time-invariant 2-level factor (`"A"`, `"B"`), repeated across each
  subject's rows.

- segment:

  Time-invariant 3-level factor (`"I"`, `"II"`, `"III"`), repeated
  across each subject's rows.

An object of class `data.frame` with 971 rows and 5 columns.

## Source

Simulated; see `data-raw/ig_data.R`.

## Details

Each row is one observation. The true parameters used to generate the
data are \\\lambda = 80\\ (Inverse-Gaussian shape), \\q = 5\\ (Gamma
mixture shape), \\\gamma = 160\\ (Gamma mixture rate), and regression
coefficients `-0.8` (`x_tvc`, per unit), `-0.3` (`group` B versus A),
`0.3` (`segment` II versus I), and `-0.4` (`segment` III versus I).

## Examples

``` r
head(ig_data_sample)
#>   Id Value x_tvc group segment
#> 1  2 12.66  0.09     A       I
#> 2  2 56.55  0.29     A       I
#> 3  2 25.15  0.46     A       I
#> 4  2 16.40  0.20     A       I
#> 5  2 14.93  0.09     A       I
#> 6  2 22.06  0.40     A       I
```
