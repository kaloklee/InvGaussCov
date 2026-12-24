#' Fit an Inverse-Gaussian Repeated-Outcome Model with Covariates
#'
#' Fits an Inverse-Gaussian mixture model for repeated strictly positive
#' outcomes with time-varying and/or time-invariant covariates and unobserved
#' cross-sectional heterogeneity. Conditional on subject \eqn{i}'s inverse
#' baseline mean \eqn{\psi_i = 1 / M_i > 0} and covariates \eqn{w_{ij}}
#' (\eqn{\eta_{ij} = w_{ij}^\top \beta}), each observation follows
#' \eqn{Z_{ij} \mid \psi_i \sim \mathrm{IG}(e^{\eta_{ij}}/\psi_i,\; \lambda e^{\eta_{ij}})}.
#'
#' Two mixing families on \eqn{\psi_i > 0} are supported via \code{mixing}:
#' \describe{
#'   \item{\code{"gamma"}}{(Default, \code{IG-Gamma}) \eqn{\psi_i \sim \mathrm{Gamma}(q, \gamma)},
#'     so latent subject mean \eqn{M_i \sim \mathrm{InvGamma}(q, \gamma)} with
#'     data-driven tail shape \eqn{q}.}
#'   \item{\code{"sbtn2"}}{(Recommended conjugate choice, \code{IG-SBTN2})
#'     Size-biased truncated normal prior (\eqn{r = 2}) with finite \eqn{E[M]}
#'     and \eqn{\mathrm{Var}(M)}, closed-form in \code{pnorm}/\code{dnorm}.}
#'   \item{\code{"sbtn3"}}{(\code{IG-SBTN3}) Conjugate prior (\eqn{r = 3})
#'     additionally guaranteeing finite marginal outcome variance
#'     \eqn{\mathrm{Var}(Z)}.}
#'   \item{\code{"sbtn1"}}{(\code{IG-SBTN1}) Conjugate prior (\eqn{r = 1}) with
#'     finite \eqn{E[M]} but infinite \eqn{\mathrm{Var}(M)}; included mainly for
#'     benchmarking.}
#' }
#'
#' Covariates are centered and scaled internally for numerical stability, and
#' all reported estimates, standard errors, and confidence intervals are
#' converted back to the original covariate scale.
#'
#' @param fo Formula \code{z ~ w1 + w2 + ...}: the strictly positive outcome on
#'   the left, plain covariate names on the right (no intercept, transformations,
#'   or interactions; create transformed variables in \code{data} first). Use
#'   \code{z ~ 1} to fit the null model with no covariates.
#' @param data Data frame in long format, one row per subject per observation.
#'   Static covariates are repeated across a subject's rows.
#' @param subject Character string naming the subject identifier column in
#'   \code{data}.
#' @param mixing Mixing distribution on \eqn{\psi_i = 1 / M_i}: one of
#'   \code{"gamma"} (default), \code{"sbtn2"}, \code{"sbtn3"}, or
#'   \code{"sbtn1"}.
#' @param level Confidence level for Wald intervals, strictly between 0 and 1.
#'   Default \code{0.95}.
#'
#' @return An object of class \code{"IGcov"} containing the \code{optim} output
#'   augmented with reporting-scale estimates (\code{par}), delta-method
#'   standard errors (\code{par_stderr}), Wald intervals (\code{par_lower},
#'   \code{par_upper}), \code{mixing}, \code{hess_cond}, and model metadata for
#'   prediction and plotting.
#'
#' @examples
#' fit <- IGcov_MLE(
#'   Value ~ x_tvc + group + segment,
#'   data    = ig_data_sample,
#'   subject = "Id",
#'   mixing  = "gamma"
#' )
#' print(fit)
#'
#' fit_sbtn <- IGcov_MLE(
#'   Value ~ x_tvc + group + segment,
#'   data    = ig_data_sample,
#'   subject = "Id",
#'   mixing  = "sbtn2"
#' )
#' print(fit_sbtn)
#' @export
#' @importFrom stats optim as.formula model.matrix model.frame terms
#'   delete.response na.fail qnorm setNames .getXlevels
IGcov_MLE <- function(fo, data, subject,
                      mixing = c("gamma", "sbtn2", "sbtn3", "sbtn1"),
                      level = 0.95) {

  mixing <- match.arg(mixing)
  r_ord  <- .mixing_to_r(mixing)

  # --- Input validation -------------------------------------------------------
  if (!is.numeric(level) || length(level) != 1L || is.na(level) ||
      level <= 0 || level >= 1)
    stop("'level' must be a single number strictly between 0 and 1.",
         call. = FALSE)
  if (!is.data.frame(data))
    stop("'data' must be a data frame.", call. = FALSE)
  if (!is.character(subject) || length(subject) != 1L)
    stop("'subject' must be a single character string.", call. = FALSE)
  if (!subject %in% names(data))
    stop("Subject column '", subject, "' not found in 'data'.", call. = FALSE)

  fo <- as.formula(fo)
  if (length(fo) != 3L || !is.name(fo[[2L]]))
    stop("The left-hand side of the formula must be a single variable name.",
         call. = FALSE)

  vars       <- all.vars(fo)
  z_name     <- vars[1]
  cov_names  <- vars[-1]
  null_model <- length(cov_names) == 0L

  missing_cols <- setdiff(c(z_name, cov_names), names(data))
  if (length(missing_cols) > 0L)
    stop("Column(s) not found in 'data': ",
         paste(missing_cols, collapse = ", "), ".", call. = FALSE)

  term_labels <- gsub("`", "", attr(terms(fo), "term.labels"), fixed = TRUE)
  if (!all(term_labels %in% cov_names))
    stop("Only plain variable names are allowed on the right-hand side of 'fo'.",
         call. = FALSE)

  z <- data[[z_name]]
  if (!is.numeric(z) || anyNA(z) || any(z <= 0))
    stop("Outcome column '", z_name,
         "' must be numeric, strictly positive and have no NA.", call. = FALSE)

  if (anyNA(data[[subject]]))
    stop("Subject column '", subject, "' must not contain NA.", call. = FALSE)

  # --- Covariate design matrix & standardization ------------------------------
  if (null_model) {
    Xs      <- matrix(numeric(0), nrow = nrow(data), ncol = 0L)
    ctr     <- numeric(0)
    scl     <- numeric(0)
    tt      <- NULL
    xlevels <- NULL
  } else {
    tt      <- delete.response(terms(fo))
    mf_cov  <- model.frame(tt, data, na.action = na.fail)
    X       <- model.matrix(tt, mf_cov)
    xlevels <- .getXlevels(tt, mf_cov)
    Xs      <- scale(X[, -1, drop = FALSE])
    ctr     <- attr(Xs, "scaled:center")
    scl     <- attr(Xs, "scaled:scale")
    no_var  <- is.na(scl) | scl <= sqrt(.Machine$double.eps) * pmax(1, abs(ctr))
    if (any(no_var))
      stop("Covariate(s) with no variation: ",
           paste(names(scl)[no_var], collapse = ", "),
           ". Remove them before fitting.", call. = FALSE)
  }

  model_data <- data.frame(id = data[[subject]], z = z)
  if (!null_model) model_data <- cbind(model_data, as.data.frame(Xs))
  ncov <- ncol(Xs)
  m_z  <- mean(z)

  # --- Optimization (multi-start BFGS) ----------------------------------------
  if (mixing == "gamma") {
    starts <- list(
      c(log(m_z),       log(3),  log(2 * m_z), rep(0, ncov)),
      c(log(2 * m_z),   log(10), log(9 * m_z), rep(0, ncov)),
      c(log(0.5 * m_z), log(2),  log(m_z),     rep(0, ncov))
    )
    fn_obj <- function(p) .IGcov_LL_gamma(p, model_data)
  } else {
    make_sbtn_start <- function(a0_init, lam_mult = 1) {
      ratio <- 1 / .sbtn_inv_mean_std(r_ord, a0_init)
      tau_i <- max(1e-6, (1 / m_z) / ratio)
      c(log(m_z * lam_mult), a0_init, log(tau_i), rep(0, ncov))
    }
    starts <- list(
      make_sbtn_start(2.0,  1.0),
      make_sbtn_start(0.0,  1.0),
      make_sbtn_start(-1.0, 1.0),
      make_sbtn_start(4.0,  2.0)
    )
    fn_obj <- function(p) .IGcov_LL_sbtn(p, model_data, r = r_ord)
  }

  run_one <- function(st) {
    withCallingHandlers(
      optim(par     = st,
            fn      = fn_obj,
            method  = "BFGS",
            control = list(maxit = 1500, reltol = 1e-12),
            hessian = TRUE),
      warning = function(w) {
        if (grepl("NaNs produced", conditionMessage(w)))
          invokeRestart("muffleWarning")
      }
    )
  }

  best <- NULL
  for (st in starts) {
    sol <- tryCatch(run_one(st), error = function(e) NULL)
    if (is.null(sol) || !is.finite(sol$value)) next
    if (is.null(best) || sol$value < best$value) best <- sol
  }
  if (is.null(best)) stop("Optimization failed from all starting values.",
                          call. = FALSE)
  solution <- best

  if (solution$convergence != 0)
    warning("optim() did not converge (convergence code ", solution$convergence,
            "); estimates and standard errors may be unreliable.",
            call. = FALSE)

  # --- Hessian & covariance matrix --------------------------------------------
  hess_names <- if (mixing == "gamma") {
    c("log(lambda)", "log(q)", "log(gamma)", colnames(Xs))
  } else {
    c("log(lambda)", "a0 (mu0/tau0)", "log(tau0)", colnames(Xs))
  }
  dimnames(solution$hessian) <- list(hess_names, hess_names)

  eigs <- if (all(is.finite(solution$hessian))) {
    eigen(solution$hessian, symmetric = TRUE, only.values = TRUE)$values
  } else {
    NA_real_
  }
  hess_ok  <- all(is.finite(eigs)) && min(eigs) > 0
  hess_inv <- if (hess_ok) {
    tryCatch(solve(solution$hessian), error = function(e) NULL)
  } else {
    NULL
  }
  cond_num <- if (hess_ok) max(eigs) / min(eigs) else Inf
  if (is.null(hess_inv))
    warning("The Hessian at the solution is not positive definite (or could ",
            "not be inverted), so standard errors and confidence intervals ",
            "are NA.", call. = FALSE)

  # --- Reporting-scale back-transform & delta-method SEs ----------------------
  z_crit <- qnorm(1 - (1 - level) / 2)
  se_int <- if (is.null(hess_inv)) {
    rep(NA_real_, length(solution$par))
  } else {
    sqrt(diag(hess_inv))
  }

  se_of <- function(grad) {
    if (is.null(hess_inv)) return(NA_real_)
    v <- drop(t(grad) %*% hess_inv %*% grad)
    if (!is.finite(v) || v < 0) NA_real_ else sqrt(v)
  }

  b_idx <- seq_along(solution$par)[-(1:3)]
  b_est <- solution$par[b_idx] / scl
  b_se  <- se_int[b_idx] / scl
  b_lwr <- b_est - z_crit * b_se
  b_upr <- b_est + z_crit * b_se

  c_vec <- if (null_model) numeric(0) else unname(ctr / scl)

  # 1. lambda: log(lambda) = log(lambda') - sum((ctr / scl) * beta_s)
  v_lam      <- c(1, 0, 0, -c_vec)
  log_lam    <- sum(v_lam * solution$par)
  se_log_lam <- se_of(v_lam)
  lam_est    <- exp(log_lam)
  lam_se     <- lam_est * se_log_lam
  lam_lwr    <- exp(log_lam - z_crit * se_log_lam)
  lam_upr    <- exp(log_lam + z_crit * se_log_lam)

  if (mixing == "gamma") {
    # 2. q (invariant to centering)
    log_q <- solution$par[2]; se_log_q <- se_int[2]
    p2_est <- exp(log_q)
    p2_se  <- p2_est * se_log_q
    p2_lwr <- exp(log_q - z_crit * se_log_q)
    p2_upr <- exp(log_q + z_crit * se_log_q)

    # 3. gamma: log(gamma) = log(gamma') - sum((ctr / scl) * beta_s)
    v_gam      <- c(0, 0, 1, -c_vec)
    log_gam    <- sum(v_gam * solution$par)
    se_log_gam <- se_of(v_gam)
    p3_est     <- exp(log_gam)
    p3_se      <- p3_est * se_log_gam
    p3_lwr     <- exp(log_gam - z_crit * se_log_gam)
    p3_upr     <- exp(log_gam + z_crit * se_log_gam)

    par_names <- c("lambda (shape)", "q (mixture shape)",
                   "gamma (mixture rate)", colnames(Xs))
    solution$a0 <- NULL
  } else {
    # 3. tau_0: log(tau_0) = log(tau_0') + sum((ctr / scl) * beta_s)
    v_tau      <- c(0, 0, 1, +c_vec)
    log_tau    <- sum(v_tau * solution$par)
    se_log_tau <- se_of(v_tau)
    p3_est     <- exp(log_tau)
    p3_se      <- p3_est * se_log_tau
    p3_lwr     <- exp(log_tau - z_crit * se_log_tau)
    p3_upr     <- exp(log_tau + z_crit * se_log_tau)

    # 2. mu_0 = a0 * tau_0 (unconstrained on R; delta method from internal par)
    a0_est <- unname(solution$par[2])
    a0_se  <- unname(se_int[2])
    p2_est <- a0_est * p3_est
    g_mu0  <- c(0, p3_est, p2_est, p2_est * c_vec)
    p2_se  <- se_of(g_mu0)
    p2_lwr <- p2_est - z_crit * p2_se
    p2_upr <- p2_est + z_crit * p2_se

    par_names <- c("lambda (shape)", "mu_0 (prior loc)",
                   "tau_0 (prior scale)", colnames(Xs))
    solution$a0 <- c(estimate = a0_est, se = a0_se)
  }

  solution$internal_par <- solution$par
  solution$par          <- setNames(c(lam_est, p2_est, p3_est, b_est), par_names)
  solution$par_stderr   <- setNames(c(lam_se,  p2_se,  p3_se,  b_se),  par_names)
  solution$par_lower    <- setNames(c(lam_lwr, p2_lwr, p3_lwr, b_lwr), par_names)
  solution$par_upper    <- setNames(c(lam_upr, p2_upr, p3_upr, b_upr), par_names)

  solution$mixing       <- mixing
  solution$r            <- r_ord
  solution$hess_cond    <- cond_num
  solution$center       <- ctr
  solution$scale        <- scl
  solution$level        <- level
  solution$terms        <- tt
  solution$xlevels      <- xlevels
  solution$outcome_name <- z_name
  solution$subject_name <- subject
  solution$n_obs        <- nrow(data)
  solution$n_subjects   <- length(unique(data[[subject]]))
  class(solution)       <- c("IGcov", "list")
  solution
}
