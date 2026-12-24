#' Plot Observed versus Fitted Observation-Level Outcome Distribution
#'
#' Compares the empirical observation-level outcome distribution against the
#' exact marginal density implied by a fitted \code{"IGcov"} model, averaged
#' across the observed covariate rows. Unlike subject-average plots, this
#' observation-level density is always exact---even when covariates vary over
#' time.
#'
#' @param fit A fitted model of class \code{"IGcov"} from \code{\link{IGcov_MLE}}.
#' @param data Data frame used to fit the model (subject, outcome, and
#'   covariate columns).
#' @param log_scale Logical. If \code{TRUE}, plots on the \eqn{\log(z)} scale
#'   (helpful for inspecting heavy right tails). Default \code{FALSE}.
#' @param max_obs Maximum number of observation rows used to average the
#'   fitted density across covariates. Default \code{2000}.
#' @param n Number of grid points. Default \code{250}.
#' @param xlab,ylab,main Optional axis labels and title.
#' @return Invisibly returns a list with \code{grid}, \code{observed}, and
#'   \code{fitted} densities.
#' @examples
#' fit <- IGcov_MLE(Value ~ x_tvc + group + segment, data = ig_data_sample,
#'                  subject = "Id")
#' IGcov_plot_obs(fit, ig_data_sample)
#' IGcov_plot_obs(fit, ig_data_sample, log_scale = TRUE)
#' @export
#' @importFrom stats density quantile approx
#' @importFrom graphics plot lines legend title
IGcov_plot_obs <- function(fit, data, log_scale = FALSE,
                           max_obs = 2000, n = 250,
                           xlab = NULL, ylab = NULL, main = NULL) {
  if (!inherits(fit, "IGcov"))
    stop("'fit' must be a model of class \"IGcov\" from IGcov_MLE().",
         call. = FALSE)
  if (!is.data.frame(data))
    stop("'data' must be a data frame.", call. = FALSE)

  outcome <- fit$outcome_name
  if (!outcome %in% names(data))
    stop("Outcome column '", outcome, "' not found in 'data'.", call. = FALSE)
  z <- data[[outcome]]
  if (!is.numeric(z) || anyNA(z) || any(z <= 0))
    stop("Outcome column '", outcome,
         "' must be numeric, strictly positive and have no NA.", call. = FALSE)

  eta <- .igcov_linpred(fit, data)
  use <- if (length(eta) > max_obs) {
    round(seq(1, length(eta), length.out = max_obs))
  } else {
    seq_along(eta)
  }
  e_eta <- exp(eta[use])

  # Compress duplicate covariate values (huge speedup for null / static models)
  key <- signif(e_eta, 10)
  tab <- table(key)
  idx <- match(names(tab), as.character(key))
  ee  <- e_eta[idx]
  w   <- as.numeric(tab) / length(e_eta)

  lam <- unname(fit$par[1])
  eval_f_z <- function(zgrid) {
    if (fit$mixing == "gamma") {
      q   <- unname(fit$par[2])
      gam <- unname(fit$par[3])
      c0  <- 0.5 * (log(lam) - log(2 * pi)) + 0.5 * log(ee) + q * log(gam) - lgamma(q)
      vapply(zgrid, function(zz) {
        b <- zz / ee; a_inv <- ee / zz
        lamB <- lam * b
        ai   <- (lam - gam) / sqrt(lamB)
        qt   <- ifelse(ai >= 0, -gam * (2 * lam - gam) / (2 * lamB), -0.5 * lam * a_inv)
        sum(w * exp(c0 - 1.5 * log(zz) - 0.5 * q * log(lamB) + qt + .log_J_shifted(q, ai)))
      }, numeric(1))
    } else {
      mu0 <- unname(fit$par[2])
      tau <- unname(fit$par[3])
      r   <- fit$r
      a0  <- mu0 / tau
      lh0 <- .log_hr_star(r, a0)
      c0  <- 0.5 * (log(lam) - log(2 * pi)) + 0.5 * log(ee)
      vapply(zgrid, function(zz) {
        b <- zz / ee; a_inv <- ee / zz
        lt2b <- lam * tau * tau * b; denom <- 1 + lt2b
        ai   <- (a0 + lam * tau) / sqrt(denom)
        if (a0 >= 0) {
          E <- -0.5 * lam * (1 - mu0 * b)^2 / (b * denom) + .log_hr_star(r, ai) - lh0
        } else {
          E <- numeric(length(ai))
          neg <- ai < 0
          if (any(neg)) E[neg] <- -0.5 * lam * a_inv[neg] + .log_hr_star(r, ai[neg]) - lh0
          pos <- !neg
          if (any(pos)) E[pos] <- -0.5 * lam / (b[pos] * denom[pos]) +
            0.5 * a0 * (2 * lam * tau + a0) / denom[pos] + .log_hr_star(r, ai[pos]) - lh0
        }
        sum(w * exp(c0 - 1.5 * log(zz) - 0.5 * (r + 1) * log1p(lt2b) + E))
      }, numeric(1))
    }
  }

  if (!log_scale) {
    xmax <- unname(quantile(z, 0.99))
    grid <- seq(xmax * 1e-3, xmax, length.out = n)
    obs  <- density(z, from = 0, to = xmax)
    fit_d <- eval_f_z(grid)
    if (is.null(xlab)) xlab <- outcome
    if (is.null(ylab)) ylab <- "Density"
    if (is.null(main)) main <- "Observed versus fitted outcome (observation level)"
  } else {
    lz   <- log(z)
    u_lo <- unname(quantile(lz, 0.002))
    u_hi <- max(lz)
    grid <- seq(u_lo, u_hi, length.out = n)
    obs  <- density(lz, from = u_lo, to = u_hi)
    z_g  <- exp(grid)
    fit_d <- eval_f_z(z_g) * z_g
    if (is.null(xlab)) xlab <- paste0("log(", outcome, ")")
    if (is.null(ylab)) ylab <- "Density of log-outcome"
    if (is.null(main)) main <- "Observed versus fitted log-outcome (observation level)"
  }

  plot(obs$x, obs$y, type = "l", lwd = 2, col = "grey30",
       xlab = xlab, ylab = ylab, main = "",
       ylim = c(0, max(obs$y, fit_d) * 1.08))
  lines(grid, fit_d, lwd = 2, col = "darkblue")
  title(main = main, line = 1.6)
  legend("topright", legend = c("Observed (kernel density)", "Fitted model"),
         col = c("grey30", "darkblue"), lwd = 2, bty = "n")

  invisible(list(grid = grid,
                 observed = approx(obs$x, obs$y, grid)$y,
                 fitted = fit_d))
}
