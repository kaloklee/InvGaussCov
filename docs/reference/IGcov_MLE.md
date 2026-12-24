# Fit an Inverse-Gaussian Repeated-Outcome Model with Covariates

Fits an Inverse-Gaussian mixture model for repeated strictly positive
outcomes with time-varying and/or time-invariant covariates and
unobserved cross-sectional heterogeneity. Conditional on subject \\i\\'s
inverse baseline mean \\\psi_i = 1 / M_i \> 0\\ and covariates
\\w\_{ij}\\ (\\\eta\_{ij} = w\_{ij}^\top \beta\\), each observation
follows \\Z\_{ij} \mid \psi_i \sim \mathrm{IG}(e^{\eta\_{ij}}/\psi_i,\\
\lambda e^{\eta\_{ij}})\\.

## Usage

``` r
IGcov_MLE(
  fo,
  data,
  subject,
  mixing = c("gamma", "sbtn2", "sbtn3", "sbtn1"),
  level = 0.95
)
```

## Arguments

- fo:

  Formula `z ~ w1 + w2 + ...`: the strictly positive outcome on the
  left, plain covariate names on the right (no intercept,
  transformations, or interactions; create transformed variables in
  `data` first). Use `z ~ 1` to fit the null model with no covariates.

- data:

  Data frame in long format, one row per subject per observation. Static
  covariates are repeated across a subject's rows.

- subject:

  Character string naming the subject identifier column in `data`.

- mixing:

  Mixing distribution on \\\psi_i = 1 / M_i\\: one of `"gamma"`
  (default), `"sbtn2"`, `"sbtn3"`, or `"sbtn1"`.

- level:

  Confidence level for Wald intervals, strictly between 0 and 1. Default
  `0.95`.

## Value

An object of class `"IGcov"` containing the `optim` output augmented
with reporting-scale estimates (`par`), delta-method standard errors
(`par_stderr`), Wald intervals (`par_lower`, `par_upper`), `mixing`,
`hess_cond`, and model metadata for prediction and plotting.

## Details

Two mixing families on \\\psi_i \> 0\\ are supported via `mixing`:

- `"gamma"`:

  (Default, `IG-Gamma`) \\\psi_i \sim \mathrm{Gamma}(q, \gamma)\\, so
  latent subject mean \\M_i \sim \mathrm{InvGamma}(q, \gamma)\\ with
  data-driven tail shape \\q\\.

- `"sbtn2"`:

  (Recommended conjugate choice, `IG-SBTN2`) Size-biased truncated
  normal prior (\\r = 2\\) with finite \\E\[M\]\\ and
  \\\mathrm{Var}(M)\\, closed-form in `pnorm`/`dnorm`.

- `"sbtn3"`:

  (`IG-SBTN3`) Conjugate prior (\\r = 3\\) additionally guaranteeing
  finite marginal outcome variance \\\mathrm{Var}(Z)\\.

- `"sbtn1"`:

  (`IG-SBTN1`) Conjugate prior (\\r = 1\\) with finite \\E\[M\]\\ but
  infinite \\\mathrm{Var}(M)\\; included mainly for benchmarking.

Covariates are centered and scaled internally for numerical stability,
and all reported estimates, standard errors, and confidence intervals
are converted back to the original covariate scale.

## Examples

``` r
fit <- IGcov_MLE(
  Value ~ x_tvc + group + segment,
  data    = ig_data_sample,
  subject = "Id",
  mixing  = "gamma"
)
print(fit)
#> Inverse-Gaussian mixture model (IG-Gamma)
#> 
#>                      Estimate Std. Error Lower 95% Upper 95%
#> lambda (shape)        91.2300    6.75300   78.9100  105.5000
#> q (mixture shape)      5.6330    0.81050    4.2480    7.4680
#> gamma (mixture rate) 191.1000   29.89000  140.6000  259.6000
#> x_tvc                 -1.0810    0.14070   -1.3570   -0.8056
#> groupB                -0.3476    0.05272   -0.4510   -0.2443
#> segmentII              0.3448    0.06232    0.2227    0.4670
#> segmentIII            -0.3706    0.07625   -0.5200   -0.2211
#> 
#> Negative log-likelihood: 3912.5955
#> Convergence code: 0

fit_sbtn <- IGcov_MLE(
  Value ~ x_tvc + group + segment,
  data    = ig_data_sample,
  subject = "Id",
  mixing  = "sbtn2"
)
print(fit_sbtn)
#> Inverse-Gaussian mixture model (IG-SBTN2)
#> 
#>                      Estimate Std. Error Lower 95% Upper 95%
#> lambda (shape)      90.660000   6.743000  78.36000 104.90000
#> mu_0 (prior loc)     0.003063   0.010510  -0.01754   0.02367
#> tau_0 (prior scale)  0.017610   0.003276   0.01223   0.02536
#> x_tvc               -1.077000   0.140700  -1.35300  -0.80120
#> groupB              -0.349700   0.051960  -0.45150  -0.24780
#> segmentII            0.348000   0.061320   0.22790   0.46820
#> segmentIII          -0.361000   0.075920  -0.50980  -0.21220
#> 
#> Derived a_0 = mu_0 / tau_0: 0.1739 (SE = 0.6275)
#> 
#> Negative log-likelihood: 3914.3395
#> Convergence code: 0
```
