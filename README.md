# Bayesian SVAR with MCMC: effects of a U.S. monetary policy shock

Blog Post 11 for *Computational Methods for Economists*. A 4-variable Bayesian VAR (industrial production, unemployment, CPI, federal funds rate; monthly, 1985-2007) is estimated with a hand-written **Gibbs sampler**. Monetary policy shocks are identified two ways (Cholesky ordering and sign restrictions), and posterior impulse responses with credible intervals are reported.

Blog post: `index.Rmd` (knit to `index.html`, published with GitHub Pages).

## Repository structure

```
bsvar-monetary/
├── index.Rmd              # the blog post (knit to index.html)
├── R/
│   ├── 00_install_packages.R
│   ├── helpers.R          # settings, Minnesota prior, Gibbs sampler, IRFs, sign restrictions
│   ├── 01_data.R          # download FRED data, transform, plot
│   ├── 02_gibbs.R         # 4 chains, convergence diagnostics (R-hat, ESS), trace plots
│   ├── 03_irf.R           # impulse responses, credible intervals, probabilities
│   └── run_all.R          # runs 01-03
├── data/raw/              # FRED CSV downloads (public data)
├── data/processed/        # var_data.csv: the transformed series used in the VAR
└── results/
    ├── figures/           # PNG figures used in the post
    └── tables/            # CSV tables used in the post
```

## Replication

1. Open `bsvar-monetary.Rproj` in RStudio (R >= 4.1).
2. Install packages (once): `source("R/00_install_packages.R")`
3. Run the analysis (about 10-20 minutes; needs internet the first time to download FRED data):
   `source("R/run_all.R")`
4. Knit the post: `rmarkdown::render("index.Rmd")`. This writes `index.html`, which GitHub Pages serves.

All settings (sample, lags, prior tightness, number of chains and iterations, horizon, sign restrictions, seed) are in `SET` at the top of `R/helpers.R`. The random seed is fixed, so results are reproducible. The file `results/draws.rds` (posterior draws) is not tracked by git; it is recreated by step 3.

## Data

Monthly U.S. series from FRED (Federal Reserve Bank of St. Louis), downloaded by `R/01_data.R`:

| Variable | FRED id |
|---|---|
| Industrial production index | `INDPRO` |
| Civilian unemployment rate | `UNRATE` |
| CPI, all urban consumers | `CPIAUCSL` |
| Effective federal funds rate | `FEDFUNDS` |

IP and CPI enter as 100 x log; unemployment and the funds rate in percent. Sample: 1985-01 to 2007-12.

## Method in brief

- **Model:** VAR(12) in levels with a constant.
- **Prior:** Minnesota-style normal prior on coefficients (own first lag centred at 1, tightness 0.2, cross-variable factor 0.5, lag decay 1), inverse-Wishart prior on the error covariance.
- **Posterior:** sampled with a two-block Gibbs sampler (coefficients | Sigma, then Sigma | coefficients); 4 chains from dispersed starting values; burn-in 1000, thinning 3.
- **Diagnostics:** Gelman-Rubin R-hat, effective sample size, trace plots, stability of draws.
- **Identification:** (A) recursive ordering IP, UNRATE, CPI, FFR; (B) sign restrictions (FFR >= 0, CPI <= 0 for 6 months, output and unemployment unrestricted).
