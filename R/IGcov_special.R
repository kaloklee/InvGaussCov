# Internal numerically stable special functions and marginal log-likelihoods
# for InvGaussCov (IG-Gamma and IG-SBTN{r}, r = 1, 2, 3).

# log(a + b) from log(a) and log(b) without overflow/underflow
.log_add_exp <- function(la, lb) {
  hi <- pmax(la, lb)
  lo <- pmin(la, lb)
  out <- hi + log1p(exp(lo - hi))
  out[!is.finite(hi)] <- hi[!is.finite(hi)]
  out
}

# Precomputed asymmetric double-exponential quadrature grid for log J(q, a):
#   J(q, a) = integral_0^Inf t^{q-1} exp(-0.5 * t^2 + a * t) dt
#           = Gamma(q) * exp(a^2 / 4) * D_{-q}(-a)
# Map z(v) = v - exp(-v) keeps the super-exponential right tail linear while
# turning the left exponential tail exp(q * u) into double-exponential decay.
.DE_RULE <- local({
  v_lo <- -6.0
  v_hi <-  9.0
  M    <- 97L
  v    <- seq(v_lo, v_hi, length.out = M)
  h    <- (v_hi - v_lo) / (M - 1L)
  list(gv = v - exp(-v), log_gp = log1p(exp(-v)), log_h = log(h))
})

# Evaluates log J_sh(q, a) = log J(q, a) - 0.5 * a^2 * I(a >= 0)
# accurately (~1e-15 for q >= 1) and without subtractive cancellation.
.log_J_shifted <- function(q, a, rule = .DE_RULE) {
  n <- length(a)
  if (n == 0L) return(numeric(0))
  q_vec <- rep_len(q, n)

  s <- sqrt(a * a + 4 * q_vec)
  t_star <- ifelse(a >= 0, 0.5 * (a + s), 2 * q_vec / (-a + s))
  t2 <- t_star * t_star
  sigma <- 1 / sqrt(t2 + q_vec)

  phi_peak_shifted <- ifelse(
    a >= 0,
    q_vec * log(t_star) - 2 * q_vec * q_vec / ((s + a)^2),
    q_vec * log(t_star) + 0.5 * a * t_star - 0.5 * q_vec
  )

  delta <- outer(sigma, rule$gv)
  em1   <- expm1(delta)
  small_d <- abs(delta) < 1e-4
  em1_minus_d <- em1 - delta
  if (any(small_d)) {
    ds <- delta[small_d]
    em1_minus_d[small_d] <- ds * ds * (0.5 + ds * (1 / 6 + ds * (1 / 24 + ds / 120)))
  }

  log_terms <- sweep(
    -0.5 * (t2 * em1 * em1) - (q_vec * em1_minus_d),
    2L, rule$log_gp, `+`
  )
  log_terms[!is.finite(log_terms)] <- -Inf

  row_max <- apply(log_terms, 1L, max)
  lse <- row_max + log(rowSums(exp(log_terms - row_max)))

  phi_peak_shifted + rule$log_h + log(sigma) + lse
}

# Evaluates log h_r^*(a) = log h_r(a) + 0.5 * a^2 * I(a < 0) for r in {0, 1, 2, 3}.
# Uses overflow-free log-space pnorm/dnorm recurrence for a >= 0 and exact
# log_J_shifted(r + 1, a) - 0.5 * log(2*pi) for a < 0.
#' @importFrom stats pnorm dnorm
.log_hr_star <- function(r, a) {
  n <- length(a)
  if (n == 0L) return(numeric(0))
  out <- numeric(n)

  pos <- is.finite(a) & (a >= 0)
  if (any(pos)) {
    ap <- a[pos]
    lp <- pnorm(ap, log.p = TRUE)
    ld <- dnorm(ap, log = TRUE)
    log_a <- ifelse(ap > 0, log(ap), -Inf)
    lh0 <- lp
    if (r == 0L) {
      out[pos] <- lh0
    } else {
      lh1 <- .log_add_exp(log_a + lh0, ld)
      if (r == 1L) {
        out[pos] <- lh1
      } else {
        lh2 <- .log_add_exp(log_a + lh1, lh0)
        if (r == 2L) {
          out[pos] <- lh2
        } else if (r == 3L) {
          out[pos] <- .log_add_exp(log_a + lh2, log(2) + lh1)
        } else if (r == 4L) {
          lh3 <- .log_add_exp(log_a + lh2, log(2) + lh1)
          out[pos] <- .log_add_exp(log_a + lh3, log(3) + lh2)
        } else {
          stop("Unsupported SBTN order r = ", r, ".", call. = FALSE)
        }
      }
    }
  }

  neg <- is.finite(a) & (a < 0)
  if (any(neg)) {
    out[neg] <- .log_J_shifted(r + 1, a[neg]) - 0.5 * log(2 * pi)
  }

  bad <- !is.finite(a)
  if (any(bad)) out[bad] <- ifelse(a[bad] == Inf, Inf, -Inf)
  out
}

# Standardized inverse mean h_{r-1}(a) / h_r(a) for r in {1, 2, 3}, all real a.
.sbtn_inv_mean_std <- function(r, a) {
  exp(.log_hr_star(r - 1L, a) - .log_hr_star(r, a))
}

# Exact density of SBTN_r(mu0, tau0) on psi > 0 (for plotting mixing distribution)
.dsbtn_r_psi <- function(psi, mu0, tau0, r) {
  a0 <- mu0 / tau0
  lh <- .log_hr_star(r, a0)
  u  <- psi / tau0
  if (a0 >= 0) {
    z <- u - a0
    ld <- r * log(u) - 0.5 * z * z - 0.5 * log(2 * pi) - log(tau0) - lh
  } else {
    x <- -a0
    ld <- r * log(u) - 0.5 * u * (u + 2 * x) - 0.5 * log(2 * pi) - log(tau0) - lh
  }
  ifelse(psi > 0, exp(ld), 0)
}

# Map mixing string to integer order r (NA for "gamma")
.mixing_to_r <- function(mixing) {
  switch(mixing,
    gamma = NA_integer_,
    sbtn1 = 1L,
    sbtn2 = 2L,
    sbtn3 = 3L,
    stop("Unknown 'mixing' option: ", mixing, ".", call. = FALSE)
  )
}

# Negative marginal log-likelihood for IG-Gamma: par = c(log_lam, log_q, log_gam, beta)
.IGcov_LL_gamma <- function(par, data_df) {
  if (!all(is.finite(par))) return(Inf)
  if (any(abs(par[1:3]) > 20)) return(Inf)

  log_lam <- par[1]
  log_q   <- par[2]
  log_gam <- par[3]
  lam  <- exp(log_lam)
  q    <- exp(log_q)
  gam  <- exp(log_gam)
  beta <- par[-(1:3)]

  id <- data_df[[1]]
  z  <- data_df[[2]]
  W  <- as.matrix(data_df[, -(1:2), drop = FALSE])

  eta <- if (ncol(W) == 0L) numeric(length(z)) else c(W %*% beta)
  if (any(!is.finite(eta)) || any(abs(eta) > 500)) return(Inf)

  x     <- c(rowsum(rep(1, length(z)), id, reorder = FALSE))
  Slogz <- c(rowsum(log(z),            id, reorder = FALSE))
  Seta  <- c(rowsum(eta,               id, reorder = FALSE))
  B     <- c(rowsum(z * exp(-eta),     id, reorder = FALSE))
  A     <- c(rowsum(exp(eta) / z,      id, reorder = FALSE))
  if (any(!is.finite(B)) || any(!is.finite(A))) return(Inf)

  lamB <- lam * B
  a_i  <- (lam * x - gam) / sqrt(lamB)

  within_dev <- pmax(A - x * x / B, 0)
  quad_term <- ifelse(
    a_i >= 0,
    -0.5 * lam * within_dev - gam * (2 * lam * x - gam) / (2 * lamB),
    -0.5 * lam * A
  )

  logJ_sh <- .log_J_shifted(q, a_i)

  ll <- 0.5 * x * (log_lam - log(2 * pi)) -
    1.5 * Slogz + 0.5 * Seta +
    q * log_gam - lgamma(q) - 0.5 * q * log(lamB) +
    quad_term + logJ_sh

  val <- -sum(ll)
  if (!is.finite(val)) Inf else val
}

# Negative marginal log-likelihood for IG-SBTN{r}: par = c(log_lam, a0, log_tau0, beta)
.IGcov_LL_sbtn <- function(par, data_df, r = 2L) {
  if (!all(is.finite(par))) return(Inf)
  log_lam <- par[1]
  a0      <- par[2]
  log_tau <- par[3]
  if (abs(log_lam) > 25 || abs(log_tau) > 25 || abs(a0) > 1e8) return(Inf)

  lam  <- exp(log_lam)
  tau  <- exp(log_tau)
  mu0  <- a0 * tau
  beta <- par[-(1:3)]

  id <- data_df[[1]]
  z  <- data_df[[2]]
  W  <- as.matrix(data_df[, -(1:2), drop = FALSE])

  eta <- if (ncol(W) == 0L) numeric(length(z)) else c(W %*% beta)
  if (any(!is.finite(eta)) || any(abs(eta) > 500)) return(Inf)

  x     <- c(rowsum(rep(1, length(z)), id, reorder = FALSE))
  Slogz <- c(rowsum(log(z),            id, reorder = FALSE))
  Seta  <- c(rowsum(eta,               id, reorder = FALSE))
  B     <- c(rowsum(z * exp(-eta),     id, reorder = FALSE))
  A     <- c(rowsum(exp(eta) / z,      id, reorder = FALSE))
  if (any(!is.finite(B)) || any(!is.finite(A))) return(Inf)

  lt2B  <- lam * (tau * tau) * B
  denom <- 1 + lt2B
  if (any(!is.finite(denom))) return(Inf)

  ai <- (a0 + lam * tau * x) / sqrt(denom)
  within_dev <- pmax(A - x * x / B, 0)
  lh0 <- .log_hr_star(r, a0)

  E <- numeric(length(x))
  if (a0 >= 0) {
    E <- -0.5 * lam * within_dev -
      0.5 * lam * (x - mu0 * B)^2 / (B * denom) +
      .log_hr_star(r, ai) - lh0
  } else {
    neg_i <- ai < 0
    if (any(neg_i)) {
      E[neg_i] <- -0.5 * lam * A[neg_i] + .log_hr_star(r, ai[neg_i]) - lh0
    }
    pos_i <- !neg_i
    if (any(pos_i)) {
      xp <- x[pos_i]; Bp <- B[pos_i]; dp <- denom[pos_i]
      E[pos_i] <- -0.5 * lam * within_dev[pos_i] -
        0.5 * lam * xp * xp / (Bp * dp) +
        0.5 * a0 * (2 * lam * tau * xp + a0) / dp +
        .log_hr_star(r, ai[pos_i]) - lh0
    }
  }

  ll <- 0.5 * x * (log_lam - log(2 * pi)) -
    1.5 * Slogz + 0.5 * Seta -
    0.5 * (r + 1) * log1p(lt2B) + E

  val <- -sum(ll)
  if (!is.finite(val)) Inf else val
}
