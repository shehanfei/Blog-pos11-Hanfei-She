# 03_irf.R -- posterior impulse responses to a monetary policy shock
source(here::here("R", "helpers.R"))

obj <- readRDS(here("results", "draws.rds"))
n <- obj$n; p <- obj$p; k <- obj$k; H <- SET$H
B_all <- do.call(rbind, lapply(obj$chains, `[[`, "B"))
S_all <- do.call(rbind, lapply(obj$chains, `[[`, "Sigma"))
nd <- nrow(B_all)
cat("Posterior draws used:", nd, "\n")

# ---- (A) Cholesky / recursive identification --------------------------------------
arr_chol <- array(NA_real_, c(nd, H + 1, n))
for (d in seq_len(nd))
  arr_chol[d, , ] <- irf_chol_one(matrix(B_all[d, ], k, n), matrix(S_all[d, ], n, n), n, p, H, SET$shock_var)

# ---- (B) Sign restrictions: FFR >= 0 and CPI <= 0 for h = 0..sign_h ----------------
set.seed(SET$seed)
use <- seq(1, nd, by = 2)                       # every 2nd draw (speed)
arr_sign <- array(NA_real_, c(length(use), H + 1, n)); tries <- rep(NA_real_, length(use))
for (j in seq_along(use)) {
  B <- matrix(B_all[use[j], ], k, n); S <- matrix(S_all[use[j], ], n, n)
  res <- irf_sign_one(irf_phi(B, n, p, H), S, n, H, SET$sign_h, 4, 3, SET$sign_tries)
  if (!is.null(res)) { arr_sign[j, , ] <- res$irf; tries[j] <- res$tries }
}
ok <- !is.na(tries)
arr_sign <- arr_sign[ok, , , drop = FALSE]
accept <- tibble(draws_tried = length(use), draws_with_admissible_q = sum(ok),
                 share = mean(ok), mean_rotations_needed = mean(tries, na.rm = TRUE))
write_csv(accept, file.path(dir_tab, "sign_acceptance.csv")); print(accept)

# ---- Summaries and tables ---------------------------------------------------------
sum_chol <- summarise_irf(arr_chol, "Cholesky")
sum_sign <- summarise_irf(arr_sign, "Sign restrictions")
write_csv(sum_chol, file.path(dir_tab, "irf_cholesky.csv"))
write_csv(sum_sign, file.path(dir_tab, "irf_sign.csv"))

shock_size <- tibble(scheme = c("Cholesky", "Sign restrictions"),
                     median_ffr_impact_pp = c(median(arr_chol[, 1, 4]), median(arr_sign[, 1, 4])))
write_csv(shock_size, file.path(dir_tab, "shock_size.csv"))

pr <- function(arr, v, h, dir) mean(if (dir == "<0") arr[, h + 1, v] < 0 else arr[, h + 1, v] > 0)
stm <- tribble(~var, ~h, ~dir, ~label,
  1, 12, "<0", "P(IP response < 0), h=12", 1, 24, "<0", "P(IP response < 0), h=24",
  1, 36, "<0", "P(IP response < 0), h=36",
  2, 12, ">0", "P(unemployment response > 0), h=12", 2, 24, ">0", "P(unemployment response > 0), h=24",
  3,  6, ">0", "P(CPI response > 0), h=6  [price puzzle]", 3, 24, "<0", "P(CPI response < 0), h=24",
  3, 36, "<0", "P(CPI response < 0), h=36")
probs <- stm |> rowwise() |>
  mutate(Cholesky = pr(arr_chol, var, h, dir), `Sign restrictions` = pr(arr_sign, var, h, dir)) |>
  ungroup() |> select(statement = label, Cholesky, `Sign restrictions`)
write_csv(probs, file.path(dir_tab, "posterior_probabilities.csv")); print(probs, n = Inf)

# ---- Figures ----------------------------------------------------------------------
irf_plot <- function(s, title, col) {
  s <- s |> mutate(variable = factor(variable, levels = VAR_NAMES, labels = VAR_LABELS[VAR_NAMES]))
  ggplot(s, aes(h)) +
    geom_ribbon(aes(ymin = q05, ymax = q95), fill = col, alpha = 0.18) +
    geom_ribbon(aes(ymin = q16, ymax = q84), fill = col, alpha = 0.35) +
    geom_line(aes(y = q50), colour = col, linewidth = 0.9) +
    geom_hline(yintercept = 0, linetype = "dashed") +
    facet_wrap(~variable, scales = "free_y") +
    labs(x = "Months after the shock", y = NULL, title = title,
         caption = "Line: posterior median. Dark band: 68% credible interval. Light band: 90%. Shock = 1 s.d.") +
    theme_minimal(base_size = 12)
}
ggsave(file.path(dir_fig, "03_irf_cholesky.png"),
       irf_plot(sum_chol, "Responses to a monetary policy shock: Cholesky identification", "#1f4e79"),
       width = 8.5, height = 6, dpi = 150)
ggsave(file.path(dir_fig, "03_irf_sign.png"),
       irf_plot(sum_sign, "Responses to a monetary policy shock: sign restrictions", "#c0392b"),
       width = 8.5, height = 6, dpi = 150)

both <- bind_rows(sum_chol, sum_sign) |>
  mutate(variable = factor(variable, levels = VAR_NAMES, labels = VAR_LABELS[VAR_NAMES]))
g <- ggplot(both, aes(h, fill = scheme, colour = scheme)) +
  geom_ribbon(aes(ymin = q16, ymax = q84), alpha = 0.25, colour = NA) +
  geom_line(aes(y = q50), linewidth = 0.9) +
  geom_hline(yintercept = 0, linetype = "dashed") +
  scale_colour_manual(values = c(Cholesky = "#1f4e79", `Sign restrictions` = "#c0392b"), name = NULL) +
  scale_fill_manual(values = c(Cholesky = "#1f4e79", `Sign restrictions` = "#c0392b"), name = NULL) +
  facet_wrap(~variable, scales = "free_y") +
  labs(x = "Months after the shock", y = NULL,
       title = "Does identification matter? Median and 68% bands under both schemes") +
  theme_minimal(base_size = 12) + theme(legend.position = "bottom")
ggsave(file.path(dir_fig, "03_irf_compare.png"), g, width = 8.5, height = 6, dpi = 150)
