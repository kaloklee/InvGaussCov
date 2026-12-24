# Internal linear predictor helper for IGcov objects
#' @importFrom stats model.frame model.matrix na.fail
.igcov_linpred <- function(fit, df) {
  beta <- fit$par[-(1:3)]
  if (length(beta) == 0L) return(numeric(nrow(df)))
  mf <- model.frame(fit$terms, df, xlev = fit$xlevels, na.action = na.fail)
  X  <- model.matrix(fit$terms, mf)[, -1, drop = FALSE]
  if (!identical(colnames(X), names(beta)))
    stop("Covariate columns of the data do not match the fitted model.",
         call. = FALSE)
  c(X %*% beta)
}

#' Posterior Conditional Expected Value for a Future Observation
#'
#' Computes \eqn{E[Z_{x+1} \mid H_x, w_{x+1}] = e^{w_{x+1}^\top \beta}\, E[M \mid H_x]},
#' the posterior conditional expectation of a future outcome given each subject's
#' observed history and the covariate values of the future observation.
#'
#' @param fit A fitted model of class \code{"IGcov"} from \code{\link{IGcov_MLE}}.
#' @param newdata Data frame of future observations, containing the subject
#'   identifier column and any covariates used in the fit.
#' @param history Optional data frame of past observations (subject, outcome,
#'   and covariates). If \code{NULL}, all subjects are treated as having no
#'   prior history (returning the prior baseline expectation).
#' @return A data frame with one row per row of \code{newdata}: the subject
#'   identifier, \code{n_obs} (number of past observations used), and
#'   \code{expected_value}. For \code{mixing = "gamma"}, entries are \code{NA}
#'   when \eqn{q \le 1}.
#' @examples
#' fit <- IGcov_MLE(Value ~ x_tvc + group + segment, data = ig_data_sample,
#'                  subject = "Id")
#' last_rows <- ig_data_sample[!duplicated(ig_data_sample$Id, fromLast = TRUE), ]
#' future <- last_rows[1:5, c("Id", "x_tvc", "group", "segment")]
#' future$x_tvc <- 0.1
#' IGcov_expected_value(fit, newdata = future, history = ig_data_sample)
#' @export
IGcov_expected_value <- function(fit, newdata, history = NULL) {
  if (!inherits(fit, "IGcov"))
    stop("'fit' must be a model of class \"IGcov\" from IGcov_MLE().",
         call. = FALSE)
  if (!is.data.frame(newdata))
    stop("'newdata' must be a data frame.", call. = FALSE)

  subject <- fit$subject_name
  if (!subject %in% names(newdata))
    stop("Subject column '", subject, "' not found in 'newdata'.",
         call. = FALSE)

  eta_new <- .igcov_linpred(fit, newdata)
  id_new  <- as.character(newdata[[subject]])

  x_new <- numeric(length(id_new))
  B_new <- numeric(length(id_new))
  if (!is.null(history)) {
    if (!is.data.frame(history))
      stop("'history' must be a data frame.", call. = FALSE)
    outcome <- fit$outcome_name
    miss <- setdiff(c(subject, outcome), names(history))
    if (length(miss) > 0L)
      stop("Column(s) not found in 'history': ",
           paste(miss, collapse = ", "), ".", call. = FALSE)
    z <- history[[outcome]]
    if (!is.numeric(z) || anyNA(z) || any(z <= 0))
      stop("Outcome column '", outcome,
           "' in 'history' must be numeric, strictly positive and have no NA.",
           call. = FALSE)

    eta_h <- .igcov_linpred(fit, history)
    id_h  <- history[[subject]]
    x_h   <- rowsum(rep(1, length(z)), id_h, reorder = FALSE)
    B_h   <- rowsum(z * exp(-eta_h),   id_h, reorder = FALSE)
    pos   <- match(id_new, rownames(x_h))
    found <- !is.na(pos)
    x_new[found] <- x_h[pos[found], 1]
    B_new[found] <- B_h[pos[found], 1]
  }

  lam <- unname(fit$par[1])
  out <- rep(NA_real_, length(id_new))

  if (fit$mixing == "gamma") {
    q   <- unname(fit$par[2])
    gam <- unname(fit$par[3])
    if (q <= 1) {
      warning("Expected value is NA because q <= 1.", call. = FALSE)
    } else {
      no_hist <- x_new == 0
      if (any(no_hist)) {
        out[no_hist] <- (gam / (q - 1)) * exp(eta_new[no_hist])
      }
      has_hist <- !no_hist
      if (any(has_hist)) {
        lamB <- lam * B_new[has_hist]
        a_i  <- (lam * x_new[has_hist] - gam) / sqrt(lamB)
        log_ratio <- .log_J_shifted(q - 1, a_i) - .log_J_shifted(q, a_i)
        out[has_hist] <- exp(eta_new[has_hist] + 0.5 * log(lamB) + log_ratio)
      }
    }
  } else {
    mu0 <- unname(fit$par[2])
    tau <- unname(fit$par[3])
    a0  <- mu0 / tau
    denom    <- 1 + lam * tau * tau * B_new
    tau_post <- tau / sqrt(denom)
    a_post   <- (a0 + lam * tau * x_new) / sqrt(denom)
    out <- exp(eta_new) * .sbtn_inv_mean_std(fit$r, a_post) / tau_post
  }

  res <- data.frame(newdata[[subject]], x_new, out)
  names(res) <- c(subject, "n_obs", "expected_value")
  res
}

#' Exact Posterior Predictive Log-Density
#'
#' Evaluates \eqn{\log f(z_{\text{new}} \mid H_x, w_{\text{new}})} for each row
#' of \code{newdata}, given each subject's observed \code{history}. Useful for
#' out-of-sample holdout scoring and model comparison.
#'
#' @param fit A fitted model of class \code{"IGcov"} from \code{\link{IGcov_MLE}}.
#' @param newdata Data frame of future observations containing the subject
#'   identifier, outcome column, and covariates.
#' @param history Optional data frame of past observations. If \code{NULL},
#'   evaluates the marginal log-density for a subject with no prior history.
#' @return Numeric vector of predictive log-densities, one per row of
#'   \code{newdata}.
#' @examples
#' fit <- IGcov_MLE(Value ~ x_tvc + group + segment, data = ig_data_sample,
#'                  subject = "Id")
#' IGcov_log_pred_density(fit, newdata = ig_data_sample[1:5, ])
#' @export
IGcov_log_pred_density <- function(fit, newdata, history = NULL) {
  if (!inherits(fit, "IGcov"))
    stop("'fit' must be a model of class \"IGcov\" from IGcov_MLE().",
         call. = FALSE)
  if (!is.data.frame(newdata))
    stop("'newdata' must be a data frame.", call. = FALSE)

  subject <- fit$subject_name
  outcome <- fit$outcome_name
  miss <- setdiff(c(subject, outcome), names(newdata))
  if (length(miss) > 0L)
    stop("Column(s) not found in 'newdata': ",
         paste(miss, collapse = ", "), ".", call. = FALSE)

  z_new <- newdata[[outcome]]
  if (!is.numeric(z_new) || anyNA(z_new) || any(z_new <= 0))
    stop("Outcome column '", outcome,
         "' in 'newdata' must be numeric, strictly positive and have no NA.",
         call. = FALSE)

  eta_new <- .igcov_linpred(fit, newdata)
  id_new  <- as.character(newdata[[subject]])
  n_new   <- length(z_new)

  x_h_v <- numeric(n_new)
  B_h_v <- numeric(n_new)
  A_h_v <- numeric(n_new)
  Slogz_h <- numeric(n_new)
  Seta_h  <- numeric(n_new)

  if (!is.null(history)) {
    if (!is.data.frame(history))
      stop("'history' must be a data frame.", call. = FALSE)
    z_h   <- history[[outcome]]
    eta_h <- .igcov_linpred(fit, history)
    id_h  <- history[[subject]]
    x_h     <- rowsum(rep(1, length(z_h)), id_h, reorder = FALSE)
    B_h     <- rowsum(z_h * exp(-eta_h),   id_h, reorder = FALSE)
    A_h     <- rowsum(exp(eta_h) / z_h,    id_h, reorder = FALSE)
    Slogz_m <- rowsum(log(z_h),            id_h, reorder = FALSE)
    Seta_m  <- rowsum(eta_h,               id_h, reorder = FALSE)
    pos     <- match(id_new, rownames(x_h))
    found   <- !is.na(pos)
    x_h_v[found]   <- x_h[pos[found], 1]
    B_h_v[found]   <- B_h[pos[found], 1]
    A_h_v[found]   <- A_h[pos[found], 1]
    Slogz_h[found] <- Slogz_m[pos[found], 1]
    Seta_h[found]  <- Seta_m[pos[found], 1]
  }

  lam <- unname(fit$par[1])

  if (fit$mixing == "gamma") {
    q   <- unname(fit$par[2])
    gam <- unname(fit$par[3])
    ll_stats <- function(x, Slogz, Seta, B, A) {
      out <- numeric(length(x))
      nz <- x > 0
      if (any(nz)) {
        lamB <- lam * B[nz]
        a_i  <- (lam * x[nz] - gam) / sqrt(lamB)
        wdev <- pmax(A[nz] - x[nz]^2 / B[nz], 0)
        qt   <- ifelse(a_i >= 0,
                       -0.5 * lam * wdev - gam * (2 * lam * x[nz] - gam) / (2 * lamB),
                       -0.5 * lam * A[nz])
        out[nz] <- 0.5 * x[nz] * (log(lam) - log(2 * pi)) -
          1.5 * Slogz[nz] + 0.5 * Seta[nz] +
          q * log(gam) - lgamma(q) - 0.5 * q * log(lamB) +
          qt + .log_J_shifted(q, a_i)
      }
      out
    }
    ll_hist <- ll_stats(x_h_v, Slogz_h, Seta_h, B_h_v, A_h_v)
    ll_full <- ll_stats(x_h_v + 1,
                        Slogz_h + log(z_new),
                        Seta_h + eta_new,
                        B_h_v + z_new * exp(-eta_new),
                        A_h_v + exp(eta_new) / z_new)
    return(ll_full - ll_hist)
  }

  # SBTN{r}: posterior of psi given history is SBTN_r(mu_post, tau_post),
  # so predictive density is a 1-observation marginal LL using posterior as prior.
  mu0_orig <- unname(fit$par[2])
  tau_orig <- unname(fit$par[3])
  a0_orig  <- mu0_orig / tau_orig
  denom_h  <- 1 + lam * tau_orig^2 * B_h_v
  tau_p    <- tau_orig / sqrt(denom_h)
  mu_p     <- (mu0_orig + lam * tau_orig^2 * x_h_v) / denom_h
  a_p      <- (a0_orig + lam * tau_orig * x_h_v) / sqrt(denom_h)

  b <- z_new * exp(-eta_new)
  a <- exp(eta_new) / z_new
  lt2b  <- lam * tau_p^2 * b
  denom <- 1 + lt2b
  ai    <- (a_p + lam * tau_p) / sqrt(denom)

  r_ord <- fit$r
  E <- numeric(n_new)
  p0 <- a_p >= 0
  if (any(p0)) {
    E[p0] <- -0.5 * lam * (1 - mu_p[p0] * b[p0])^2 / (b[p0] * denom[p0]) +
      .log_hr_star(r_ord, ai[p0]) - .log_hr_star(r_ord, a_p[p0])
  }
  n0 <- !p0
  if (any(n0)) {
    lh0 <- .log_hr_star(r_ord, a_p[n0])
    ai_n <- ai[n0]
    neg_i <- ai_n < 0
    if (any(neg_i)) {
      idx <- which(n0)[neg_i]
      E[idx] <- -0.5 * lam * a[idx] + .log_hr_star(r_ord, ai[idx]) - lh0[neg_i]
    }
    pos_i <- !neg_i
    if (any(pos_i)) {
      idx <- which(n0)[pos_i]
      E[idx] <- -0.5 * lam / (b[idx] * denom[idx]) +
        0.5 * a_p[idx] * (2 * lam * tau_p[idx] + a_p[idx]) / denom[idx] +
        .log_hr_star(r_ord, ai[idx]) - lh0[pos_i]
    }
  }

  0.5 * (log(lam) - log(2 * pi)) - 1.5 * log(z_new) + 0.5 * eta_new -
    0.5 * (r_ord + 1) * log1p(lt2b) + E
}
