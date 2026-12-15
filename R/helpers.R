# helpers.R -- settings and functions shared by all scripts
suppressPackageStartupMessages({
  library(tidyverse)
  library(here)
})

# ---- Settings ---------------------------------------------------------------
SET <- list(
  start     = as.Date("1985-01-01"),   # sample: Great Moderation, pre-crisis
  end       = as.Date("2007-12-01"),
  series    = c(IP = "INDPRO", UNRATE = "UNRATE", CPI = "CPIAUCSL", FFR = "FEDFUNDS"),
  p         = 12L,                      # VAR lags (monthly data)
  lambda1   = 0.2,                      # Minnesota: overall tightness
  lambda2   = 0.5,                      # Minnesota: cross-variable shrinkage
  lambda3   = 1,                        # Minnesota: lag decay
  lambda_c  = 100,                      # Minnesota: (very loose) prior on constants
  n_chains  = 4L,
  n_iter    = 4000L,                    # Gibbs iterations per chain
  burn      = 1000L,                    # burn-in
  thin      = 3L,                       # keep every 3rd draw
  sigma_scales = c(0.5, 1, 2, 4),       # dispersed starting values for Sigma
  H         = 48L,                      # impulse-response horizon (months)
  sign_h    = 5L,                       # sign restrictions hold for h = 0..5
  sign_tries = 1000L,
  shock_var = 4L,                       # the policy shock is the 4th (FFR) shock
  seed      = 2026L
)
VAR_NAMES  <- c("IP", "UNRATE", "CPI", "FFR")
VAR_LABELS <- c(IP = "Industrial production (%)", UNRATE = "Unemployment rate (pp)",
                CPI = "Consumer prices (%)", FFR = "Federal funds rate (pp)")
PROBS <- c(0.05, 0.16, 0.50, 0.84, 0.95)

dir_fig <- here("results", "figures")
dir_tab <- here("results", "tables")

# ---- Data matrices ------------------------------------------------------------
# Y_t = c + A_1 Y_{t-1} + ... + A_p Y_{t-p} + u_t  ->  Y = X B + U
# B is k x n (k = n*p + 1): rows 1..n are lag 1, next n rows lag 2, ..., last row = constant
build_xy <- function(Y, p) {
  Tn <- nrow(Y)
  X  <- do.call(cbind, lapply(1:p, function(l) Y[(p + 1 - l):(Tn - l), , drop = FALSE]))
  X  <- cbind(X, 1)
  list(Y = Y[(p + 1):Tn, , drop = FALSE], X = X)
}

# ---- Minnesota-style prior ----------------------------------------------------
# beta = vec(B) ~ N(vec(B0), diag(vec(V0))),  Sigma ~ IW(S0, nu0)
minnesota_prior <- function(Y, p, l1, l2, l3, lc) {
  n <- ncol(Y); k <- n * p + 1
  sig <- sapply(seq_len(n), function(i) {      # residual sd from univariate AR(p)
    yi <- Y[, i]; Tn <- length(yi)
    Xi <- cbind(sapply(1:p, function(l) yi[(p + 1 - l):(Tn - l)]), 1)
    fit <- lm.fit(Xi, yi[(p + 1):Tn])
    sqrt(sum(fit$residuals^2) / ((Tn - p) - (p + 1)))
  })
  B0 <- matrix(0, k, n)
  for (i in 1:n) B0[i, i] <- 1                 # each variable ~ random walk a priori
  V0 <- matrix(0, k, n)
  for (l in 1:p) for (j in 1:n) for (i in 1:n) {
    r <- (l - 1) * n + j
    V0[r, i] <- if (i == j) (l1 / l^l3)^2 else (l1 * l2 / l^l3)^2 * sig[i]^2 / sig[j]^2
  }
  V0[k, ] <- (lc * sig)^2
  list(B0 = B0, V0 = V0, S0 = diag(sig^2), nu0 = n + 2, sigma_ar = sig)
}

# ---- Gibbs sampler ------------------------------------------------------------
# Alternates   beta | Sigma, Y ~ Normal   and   Sigma | beta, Y ~ Inverse-Wishart
gibbs_var <- function(Y, X, prior, Sigma_init, n_iter, burn, thin, seed) {
  set.seed(seed)
  n <- ncol(Y); k <- ncol(X); Tn <- nrow(Y)
  XtX <- crossprod(X); XtY <- crossprod(X, Y)
  v0inv <- 1 / as.vector(prior$V0)
  Vb0   <- v0inv * as.vector(prior$B0)
  keep  <- seq(burn + thin, n_iter, by = thin)
  Bd <- matrix(NA_real_, length(keep), k * n)
  Sd <- matrix(NA_real_, length(keep), n * n)
  Sigma <- Sigma_init; j <- 0L
  for (it in seq_len(n_iter)) {
    # 1. draw coefficients given Sigma
    Sinv <- solve(Sigma)
    Vinv <- diag(v0inv) + kronecker(Sinv, XtX)
    rhs  <- Vb0 + as.vector(XtY %*% Sinv)
    R    <- chol(Vinv)                                    # Vinv = R'R
    mu   <- backsolve(R, forwardsolve(t(R), rhs))         # posterior mean
    beta <- mu + backsolve(R, rnorm(n * k))               # + N(0, Vinv^{-1})
    B    <- matrix(beta, k, n)
    # 2. draw Sigma given coefficients
    U     <- Y - X %*% B
    Sigma <- solve(rWishart(1, prior$nu0 + Tn, solve(prior$S0 + crossprod(U)))[, , 1])
    if (it %in% keep) { j <- j + 1L; Bd[j, ] <- beta; Sd[j, ] <- as.vector(Sigma) }
  }
  list(B = Bd, Sigma = Sd)
}

# ---- Impulse responses --------------------------------------------------------
companion_maxeig <- function(B, n, p) {
  A <- t(B[1:(n * p), , drop = FALSE])
  comp <- if (p > 1) rbind(A, cbind(diag(n * (p - 1)), matrix(0, n * (p - 1), n))) else A
  max(Mod(eigen(comp, only.values = TRUE)$values))
}

# Phi_h: response of Y_{t+h} to a unit reduced-form innovation (array n x n x (H+1))
irf_phi <- function(B, n, p, H) {
  A <- lapply(1:p, function(l) t(B[((l - 1) * n + 1):(l * n), , drop = FALSE]))
  Phi <- array(0, c(n, n, H + 1)); Phi[, , 1] <- diag(n)
  for (h in 1:H) {
    acc <- matrix(0, n, n)
    for (l in 1:min(h, p)) acc <- acc + A[[l]] %*% Phi[, , h - l + 1]
    Phi[, , h + 1] <- acc
  }
  Phi
}

# Cholesky (recursive) identification: Sigma = P P', P lower triangular
# returns (H+1) x n matrix: response of each variable to a 1-s.d. structural shock s
irf_chol_one <- function(B, Sigma, n, p, H, s) {
  P <- t(chol(Sigma))
  Phi <- irf_phi(B, n, p, H)
  t(sapply(0:H, function(h) Phi[, , h + 1] %*% P[, s]))
}

# Sign-restriction identification (rotation method):
# shock vector a = P q with q a random unit vector; keep q only if FFR >= 0 and CPI <= 0
# for horizons 0..h_restrict. (One shock only, so q uniform on the sphere is enough.)
irf_sign_one <- function(Phi, Sigma, n, H, h_restrict, i_ffr, i_cpi, max_tries) {
  P <- t(chol(Sigma))
  M <- lapply(0:h_restrict, function(h) Phi[, , h + 1] %*% P)
  for (tr in seq_len(max_tries)) {
    q <- rnorm(n); q <- q / sqrt(sum(q^2))
    for (s in c(1, -1)) {                  # q and -q are both candidates
      qs <- s * q
      ok <- all(vapply(M, function(m) (sum(m[i_ffr, ] * qs) >= 0) && (sum(m[i_cpi, ] * qs) <= 0),
                       logical(1)))
      if (ok) {
        resp <- t(sapply(0:H, function(h) Phi[, , h + 1] %*% (P %*% qs)))
        return(list(irf = resp, tries = tr))
      }
    }
  }
  NULL
}

# ---- Summaries ----------------------------------------------------------------
summarise_irf <- function(arr, scheme) {   # arr: draws x (H+1) x n
  H1 <- dim(arr)[2]; n <- dim(arr)[3]
  q <- apply(arr, c(2, 3), quantile, probs = PROBS)
  out <- lapply(seq_len(n), function(v) {
    m <- t(q[, , v]); colnames(m) <- c("q05", "q16", "q50", "q84", "q95")
    data.frame(scheme = scheme, variable = VAR_NAMES[v], h = 0:(H1 - 1), m)
  })
  do.call(rbind, out)
}
