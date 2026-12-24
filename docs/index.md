# InvGaussCov

**InvGaussCov** fits Inverse-Gaussian mixture models for repeated
strictly positive outcomes (such as transaction spend, insurance claim
severity, healthcare costs, or durations) with both time-varying and
time-invariant covariates and unobserved cross-sectional heterogeneity.

It supports two mixing families on each subject’s inverse baseline mean
$\psi_{i} = 1/M_{i}$:

- **`mixing = "gamma"` (`IG-Gamma`, default):**
  $\psi_{i} \sim \text{Gamma}(q,\gamma)$, so latent subject mean
  $M_{i} \sim \text{InvGamma}(q,\gamma)$ with data-driven tail shape
  $q$.
- **`mixing = "sbtn2"` (`IG-SBTN2`, recommended conjugate choice):**
  strictly conjugate size-biased truncated normal prior ($r = 2$) using
  only `pnorm`/`dnorm`, guaranteeing finite $E\lbrack M\rbrack$ and
  $\text{Var}(M)$ (`"sbtn3"` is also available when finite marginal
  $\text{Var}(Z)$ is desired, as well as `"sbtn1"`).

## Quick Start

``` r
library(InvGaussCov)

# Fit IG-Gamma (default) and strictly conjugate IG-SBTN2
fit_gam  <- IGcov_MLE(Value ~ x_tvc + group + segment, data = ig_data_sample,
                      subject = "Id", mixing = "gamma")
fit_sbtn <- IGcov_MLE(Value ~ x_tvc + group + segment, data = ig_data_sample,
                      subject = "Id", mixing = "sbtn2")
print(fit_gam)
print(fit_sbtn)

# Posterior expected value for a future observation given each subject's history
last_rows <- ig_data_sample[!duplicated(ig_data_sample$Id, fromLast = TRUE), ]
future <- last_rows[1:5, c("Id", "x_tvc", "group", "segment")]
future$x_tvc <- 0.1
IGcov_expected_value(fit_gam, newdata = future, history = ig_data_sample)

# Diagnostic plots
IGcov_plot_mixing(fit_gam)
IGcov_plot_obs(fit_gam, ig_data_sample)
IGcov_plot_avg(fit_gam, ig_data_sample)
```

## Documentation & Vignette

Browse the [package website](https://kaloklee.github.io/InvGaussCov/)
and the [full derivation & introductory
vignette](https://kaloklee.github.io/InvGaussCov/articles/introduction_to_invgausscov.html)
online, or install directly from GitHub:

``` r
# install.packages("remotes")
remotes::install_github("kaloklee/InvGaussCov", build_vignettes = TRUE)
vignette("introduction_to_invgausscov", package = "InvGaussCov")
```

## License

Apache License (\>= 2).
