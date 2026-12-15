# 02_gibbs.R -- estimate the Bayesian VAR by Gibbs sampling; MCMC diagnostics
source(here::here("R", "helpers.R"))
suppressPackageStartupMessages(library(coda))

dat <- readr::read_csv(here("data", "processed", "var_data.csv"), show_col_types = FALSE)
Y0  <- as.matrix(dat[, VAR_NAMES])
n <- ncol(Y0); p <- SET$p; k <- n * p + 1
xy <- build_xy(Y0, p); Y <- xy$Y; X <- xy$X; Tn <- nrow(Y)

prior <- minnesota_prior(Y0, p, SET$lambda1, SET$lambda2, SET$lambda3, SET$lambda_c)
B_ols <- solve(crossprod(X), crossprod(X, Y))
Sigma_ols <- crossprod(Y - X %*% B_ols) / (Tn - k)

# ---- Run four chains from dispersed starting values -------------------------------
chains <- vector("list", SET$n_chains)
for (c in seq_len(SET$n_chains)) {
  cat(sprintf("Chain %d/%d (Sigma start = %.1f x OLS)\n", c, SET$n_chains, SET$sigma_scales[c]))
  chains[[c]] <- gibbs_var(Y, X, prior, SET$sigma_scales[c] * Sigma_ols,
                           SET$n_iter, SET$burn, SET$thin, SET$seed + c)
}
saveRDS(list(chains = chains, n = n, p = p, k = k), here("results", "draws.rds"))

# ---- Diagnostics -----------------------------------------------------------------
sel <- function(ch) {
  irf <- t(sapply(seq_len(nrow(ch$B)), function(d) {
    r <- irf_chol_one(matrix(ch$B[d, ], k, n), matrix(ch$Sigma[d, ], n, n), n, p, 24, SET$shock_var)
    c(r[25, 1], r[25, 3])                         # IP and CPI response at h = 24
  }))
  out <- cbind(sapply(1:n, function(i) ch$B[, (i - 1) * k + i]),         # own first-lag coefficients
               sapply(1:n, function(i) ch$Sigma[, (i - 1) * n + i]),     # error variances
               irf)
  colnames(out) <- c(paste0("own_lag1_", VAR_NAMES), paste0("Sigma_", VAR_NAMES),
                     "IRF_IP_h24", "IRF_CPI_h24")
  out
}
sel_list <- lapply(chains, sel)
ml <- mcmc.list(lapply(sel_list, mcmc))
psrf <- gelman.diag(ml, autoburnin = FALSE, multivariate = FALSE)$psrf
ess  <- effectiveSize(ml)
pooled <- do.call(rbind, sel_list)
diag_tbl <- tibble(parameter = colnames(pooled),
                   post_mean = colMeans(pooled), post_sd = apply(pooled, 2, sd),
                   rhat = psrf[, 1], rhat_upper = psrf[, 2], ess = as.numeric(ess),
                   draws = nrow(pooled))
write_csv(diag_tbl, file.path(dir_tab, "mcmc_diagnostics.csv"))
print(diag_tbl, n = Inf)

# Stability: share of posterior draws whose VAR has all roots inside the unit circle
eig <- unlist(lapply(chains, function(ch)
  sapply(seq_len(nrow(ch$B)), function(d) companion_maxeig(matrix(ch$B[d, ], k, n), n, p))))
stab <- tibble(share_stable = mean(eig < 1), max_root_median = median(eig),
               max_root_q95 = quantile(eig, 0.95))
write_csv(stab, file.path(dir_tab, "stability.csv"))
print(stab)

# ---- Figures ---------------------------------------------------------------------
show <- c("own_lag1_FFR", "Sigma_FFR", "IRF_IP_h24", "IRF_CPI_h24")
trace_df <- bind_rows(lapply(seq_along(sel_list), function(c)
  as_tibble(sel_list[[c]][, show]) |> mutate(iter = row_number(), chain = factor(c)))) |>
  pivot_longer(all_of(show), names_to = "parameter", values_to = "value")
g1 <- ggplot(trace_df, aes(iter, value, colour = chain)) + geom_line(linewidth = 0.25, alpha = 0.8) +
  facet_wrap(~parameter, scales = "free_y", ncol = 2) +
  labs(x = "Retained draw", y = NULL, title = "Trace plots: four chains from dispersed starting values") +
  theme_minimal(base_size = 11)
ggsave(file.path(dir_fig, "02_trace.png"), g1, width = 8, height = 5.5, dpi = 150)

# Prior vs posterior for the FFR's own first-lag coefficient
pm <- prior$B0[4, 4]; ps <- sqrt(prior$V0[4, 4])
g2 <- ggplot(tibble(x = pooled[, "own_lag1_FFR"]), aes(x)) +
  geom_density(aes(colour = "Posterior"), linewidth = 1) +
  stat_function(aes(colour = "Prior"), fun = dnorm, args = list(mean = pm, sd = ps), linewidth = 1) +
  scale_colour_manual(values = c(Prior = "grey50", Posterior = "#c0392b"), name = NULL) +
  labs(x = "Coefficient on FFR(t-1) in the FFR equation", y = "Density",
       title = "Prior vs. posterior: the data move the estimate away from the random-walk prior") +
  theme_minimal(base_size = 11)
ggsave(file.path(dir_fig, "02_prior_posterior.png"), g2, width = 7, height = 4, dpi = 150)
