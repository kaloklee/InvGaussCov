#' Plot the Mixing Distribution of a Fitted Inverse-Gaussian Mixture Model
#'
#' Plots the fitted heterogeneity distribution either on the latent baseline
#' mean scale \eqn{M = 1 / \psi} (\code{scale = "mean"}, default) or on the
#' inverse baseline mean scale \eqn{\psi = 1 / M} (\code{scale = "psi"}).
#'
#' With covariates in the model, the plotted distribution describes a baseline
#' subject whose covariates are all 0 on the original scale.
#'
#' @param fit A fitted model of class \code{"IGcov"} from \code{\link{IGcov_MLE}}.
#' @param scale Either \code{"mean"} (latent baseline mean \eqn{M = 1/\psi},
#'   default) or \code{"psi"} (inverse baseline mean \eqn{\psi = 1/M}).
#' @param coverage Central probability mass used to choose the x-axis range.
#'   Default \code{0.99}.
#' @param n Number of grid points. Default \code{400}.
#' @param xlab,ylab,main Optional axis labels and title.
#' @param ... Further arguments passed to \code{\link[graphics]{plot}}.
#' @return Invisibly returns a list with the plotted \code{grid}, \code{density},
#'   \code{mean} (or \code{NA} if undefined), and \code{mode}.
#' @examples
#' fit <- IGcov_MLE(Value ~ x_tvc + group + segment, data = ig_data_sample,
#'                  subject = "Id")
#' IGcov_plot_mixing(fit, scale = "mean")
#' IGcov_plot_mixing(fit, scale = "psi")
#' @export
#' @importFrom stats dgamma qgamma
#' @importFrom graphics plot abline mtext
IGcov_plot_mixing <- function(fit, scale = c("mean", "psi"),
                              coverage = 0.99, n = 400,
                              xlab = NULL, ylab = "Density",
                              main = NULL, ...) {
  if (!inherits(fit, "IGcov"))
    stop("'fit' must be a model of class \"IGcov\" from IGcov_MLE().",
         call. = FALSE)
  scale <- match.arg(scale)
  if (!is.numeric(coverage) || length(coverage) != 1L || is.na(coverage) ||
      coverage <= 0 || coverage >= 1)
    stop("'coverage' must be a single number strictly between 0 and 1.",
         call. = FALSE)

  tail_p <- (1 - coverage) / 2

  if (fit$mixing == "gamma") {
    q   <- unname(fit$par[2])
    gam <- unname(fit$par[3])
    psi_lo <- qgamma(tail_p,     shape = q, rate = gam)
    psi_hi <- qgamma(1 - tail_p, shape = q, rate = gam)
    if (scale == "psi") {
      grid <- seq(psi_lo, psi_hi, length.out = n)
      dens <- dgamma(grid, shape = q, rate = gam)
      m_val <- q / gam
      mode_val <- if (q > 1) (q - 1) / gam else 0
    } else {
      m_lo <- 1 / psi_hi
      m_hi <- 1 / psi_lo
      grid <- seq(m_lo, m_hi, length.out = n)
      dens <- dgamma(1 / grid, shape = q, rate = gam) / (grid * grid)
      m_val <- if (q > 1) gam / (q - 1) else NA_real_
      mode_val <- gam / (q + 1)
    }
  } else {
    mu0 <- unname(fit$par[2])
    tau <- unname(fit$par[3])
    r   <- fit$r
    a0  <- mu0 / tau
    psi_mode <- if (mu0 >= 0) {
      0.5 * (mu0 + sqrt(mu0 * mu0 + 4 * r * tau * tau))
    } else {
      2 * r * tau * tau / (-mu0 + sqrt(mu0 * mu0 + 4 * r * tau * tau))
    }
    # Approximate support via mode +/- 5 * effective spread
    spread <- if (mu0 >= 0) tau else tau / (abs(a0) + 1)
    psi_lo <- max(1e-8 * psi_mode, psi_mode - 4.5 * spread)
    psi_hi <- psi_mode + 5.5 * spread
    # Refine range via numerical CDF on fine grid
    fine_psi <- seq(1e-6 * psi_mode, psi_mode + 8 * max(tau, spread), length.out = 2000L)
    fine_d   <- .dsbtn_r_psi(fine_psi, mu0, tau, r)
    cdf      <- cumsum(fine_d) / sum(fine_d)
    psi_lo   <- fine_psi[max(1L, which(cdf >= tail_p)[1L])]
    psi_hi   <- fine_psi[min(length(fine_psi), which(cdf >= 1 - tail_p)[1L])]

    if (scale == "psi") {
      grid <- seq(psi_lo, psi_hi, length.out = n)
      dens <- .dsbtn_r_psi(grid, mu0, tau, r)
      m_val <- tau * exp(.log_hr_star(r + 1L, a0) - .log_hr_star(r, a0))
      # Fallback if r = 3 (h_4 = a*h_3 + 3*h_2): compute via numerical mean
      if (!is.finite(m_val)) m_val <- sum(fine_psi * fine_d) / sum(fine_d)
      mode_val <- psi_mode
    } else {
      m_lo <- 1 / psi_hi
      m_hi <- 1 / psi_lo
      grid <- seq(m_lo, m_hi, length.out = n)
      dens <- .dsbtn_r_psi(1 / grid, mu0, tau, r) / (grid * grid)
      m_val <- .sbtn_inv_mean_std(r, a0) / tau
      mode_val <- (-mu0 + sqrt(mu0 * mu0 + 4 * (r + 2) * tau * tau)) /
        (2 * (r + 2) * tau * tau)
    }
  }

  if (is.null(xlab)) {
    xlab <- if (scale == "mean") expression(M == 1 / psi) else expression(psi == 1 / M)
  }
  if (is.null(main)) {
    main <- if (scale == "mean") {
      "Mixing distribution (latent baseline mean M)"
    } else {
      "Mixing distribution (inverse baseline mean psi)"
    }
  }

  plot(grid, dens, type = "l", lwd = 2, col = "darkblue",
       xlab = xlab, ylab = ylab, main = main, ...)
  if (is.finite(m_val)) abline(v = m_val, col = "red3", lwd = 2, lty = 2)
  if (is.finite(mode_val)) abline(v = mode_val, col = "darkorange", lwd = 2, lty = 3)

  sub_str <- if (is.finite(m_val)) {
    sprintf("Mean (dashed) = %.4g   |   Mode (dotted) = %.4g", m_val, mode_val)
  } else {
    sprintf("Mean = Inf   |   Mode (dotted) = %.4g", mode_val)
  }
  mtext(sub_str, side = 3, line = 0.4, cex = 0.9)

  invisible(list(grid = grid, density = dens, mean = m_val, mode = mode_val))
}
