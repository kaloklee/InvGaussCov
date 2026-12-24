#' Plot Observed versus Fitted Subject-Average Outcome
#'
#' Compares the observed distribution of each subject's average outcome per
#' observation, \eqn{\bar{z}}, against the distribution implied by a fitted
#' \code{"IGcov"} model.
#'
#' \itemize{
#'   \item When covariates are absent or time-invariant within each subject,
#'     \eqn{\bar{Z} \mid \psi \sim \mathrm{IG}(e^\eta/\psi,\; x\lambda e^\eta)}
#'     and the plotted density is \strong{exact}.
#'   \item When covariates vary across a subject's observations, the average is
#'     approximated by matching its exact conditional mean and variance given
#'     \eqn{\psi} to an Inverse Gaussian with effective shape
#'     \eqn{\tilde{\lambda}_{\text{eff}} = \lambda a_1^2 / a_2} and scale
#'     \eqn{e^{\tilde{\eta}} = a_1 / x}, where
#'     \eqn{a_1 = \sum_j e^{\eta_j}} and \eqn{a_2 = \sum_j e^{2\eta_j}}.
#' }
#'
#' @param fit A fitted model of class \code{"IGcov"} from \code{\link{IGcov_MLE}}.
#' @param data Data frame used to fit the model (subject, outcome, and
#'   covariate columns).
#' @param max_subjects Maximum number of subjects used to average the fitted
#'   curve. Default \code{5000}.
#' @param n Number of grid points. Default \code{250}.
#' @param xlab,ylab,main Axis labels and main title.
#' @return Invisibly returns a list with \code{grid}, \code{observed},
#'   \code{fitted}, \code{n_subjects}, and \code{n_time_varying}.
#' @examples
#' fit <- IGcov_MLE(Value ~ x_tvc + group + segment, data = ig_data_sample,
#'                  subject = "Id")
#' IGcov_plot_avg(fit, ig_data_sample)
#' @export
#' @importFrom stats density quantile approx
#' @importFrom graphics plot lines legend mtext title
IGcov_plot_avg <- function(fit, data, max_subjects = 5000, n = 250,
                           xlab = "Average outcome per observation",
                           ylab = "Density",
                           main = "Observed versus fitted subject-average outcome") {
  if (!inherits(fit, "IGcov"))
    stop("'fit' must be a model of class \"IGcov\" from IGcov_MLE().",
         call. = FALSE)
  if (!is.data.frame(data))
    stop("'data' must be a data frame.", call. = FALSE)

  subject <- fit$subject_name
  outcome <- fit$outcome_name
  miss <- setdiff(c(subject, outcome), names(data))
  if (length(miss) > 0L)
    stop("Column(s) not found in 'data': ", paste(miss, collapse = ", "), ".",
         call. = FALSE)
  z <- data[[outcome]]
  if (!is.numeric(z) || anyNA(z) || any(z <= 0))
    stop("Outcome column '", outcome,
         "' must be numeric, strictly positive and have no NA.", call. = FALSE)

  eta  <- .igcov_linpred(fit, data)
  sums <- rowsum(cbind(1, z, exp(eta), exp(2 * eta)), data[[subject]])
  x    <- sums[, 1]
  zbar <- sums[, 2] / x
  a1   <- sums[, 3]
  a2   <- sums[, 4]

  lam     <- unname(fit$par[1])
  lam_eff <- lam * a1 * a1 / a2
  e_eta   <- a1 / x
  n_var   <- sum(a1 * a1 / (x * a2) < 1 - 1e-8)

  xmax <- unname(quantile(zbar, 0.99))
  grid <- seq(xmax * 1e-3, xmax, length.out = n)
  obs  <- density(zbar, from = 0, to = xmax)

  use <- if (length(zbar) > max_subjects) {
    sample.int(length(zbar), max_subjects)
  } else {
    seq_along(zbar)
  }
  le_u <- lam_eff[use]; ee_u <- e_eta[use]

  # Compress duplicate (lam_eff, e_eta) pairs for fast evaluation
  key <- paste0(signif(le_u, 10), "|", signif(ee_u, 10))
  tab <- table(key)
  idx <- match(names(tab), key)
  le  <- le_u[idx]; ee <- ee_u[idx]
  w   <- as.numeric(tab) / length(le_u)

  if (fit$mixing == "gamma") {
    q   <- unname(fit$par[2])
    gam <- unname(fit$par[3])
    c0  <- 0.5 * (log(le) - log(2 * pi)) + 0.5 * log(ee) + q * log(gam) - lgamma(q)
    fitted <- vapply(grid, function(zz) {
      b <- zz / ee; a_inv <- ee / zz
      lamB <- le * b
      ai   <- (le - gam) / sqrt(lamB)
      qt   <- ifelse(ai >= 0, -gam * (2 * le - gam) / (2 * lamB), -0.5 * le * a_inv)
      sum(w * exp(c0 - 1.5 * log(zz) - 0.5 * q * log(lamB) + qt + .log_J_shifted(q, ai)))
    }, numeric(1))
  } else {
    mu0 <- unname(fit$par[2])
    tau <- unname(fit$par[3])
    r   <- fit$r
    a0  <- mu0 / tau
    lh0 <- .log_hr_star(r, a0)
    c0  <- 0.5 * (log(le) - log(2 * pi)) + 0.5 * log(ee)
    fitted <- vapply(grid, function(zz) {
      b <- zz / ee; a_inv <- ee / zz
      lt2b <- le * tau * tau * b; denom <- 1 + lt2b
      ai   <- (a0 + le * tau) / sqrt(denom)
      if (a0 >= 0) {
        E <- -0.5 * le * (1 - mu0 * b)^2 / (b * denom) + .log_hr_star(r, ai) - lh0
      } else {
        E <- numeric(length(ai))
        neg <- ai < 0
        if (any(neg)) E[neg] <- -0.5 * le[neg] * a_inv[neg] + .log_hr_star(r, ai[neg]) - lh0
        pos <- !neg
        if (any(pos)) E[pos] <- -0.5 * le[pos] / (b[pos] * denom[pos]) +
          0.5 * a0 * (2 * le[pos] * tau + a0) / denom[pos] + .log_hr_star(r, ai[pos]) - lh0
      }
      sum(w * exp(c0 - 1.5 * log(zz) - 0.5 * (r + 1) * log1p(lt2b) + E))
    }, numeric(1))
  }

  plot(obs$x, obs$y, type = "l", lwd = 2, col = "grey30",
       xlab = xlab, ylab = ylab, main = "",
       ylim = c(0, max(obs$y, fitted) * 1.08))
  lines(grid, fitted, lwd = 2, col = "darkblue")
  title(main = main, line = 2.2)
  legend("topright", legend = c("Observed (kernel density)", "Fitted model"),
         col = c("grey30", "darkblue"), lwd = 2, bty = "n")

  if (n_var > 0L)
    mtext(sprintf(paste0("Fitted density uses IG moment-matching for %d of ",
                         "%d subjects with time-varying covariates"),
                  n_var, length(zbar)),
          side = 3, line = 0.6, cex = 0.85, col = "grey30")

  invisible(list(grid = grid,
                 observed = approx(obs$x, obs$y, grid)$y,
                 fitted = fitted,
                 n_subjects = length(zbar),
                 n_time_varying = n_var))
}
