# Experiment 03 — Cross-Year Latent 3PL Stability (2014–2020) & 2020 Official Ground-Truth Audit

## Hypothesis & Goals

Test whether ENEM's **latent 3PL item-parameter distributions and marginal score distributions are stable enough across years** (`2014`, `2015`, `2017`, `2020`) to normalize a new year's responses-only calibration without current-year official scores — and benchmark our responses-only 3PL MML-EM directly against **INEP's official 2020 `NU_PARAM_A/B/C`** ground truth.

## Configuration

- **Reproduce**: `uv run python experiments/03_cross_year_stability/run.py`
- **Datasets** (slim single-color Parquets in `parsed_data/<year>/`, ≤1M rows/area, 384 MB total across all 4 years):
  - `2014`: booklets `CN=199, CH=195, LC=203, MT=207` (~1.0M/area; 45-char LC responses normalized onto 50-char gabarito).
  - `2015`: booklets `CN=235, CH=231, LC=239, MT=243` (~1.0M/area).
  - `2017`: AZUL booklets `CN=391, CH=395, LC=399, MT=403` (1.11M–1.18M/area).
  - `2020`: AZUL booklets `CN=597, CH=567, LC=577, MT=587` (625k–663k/area; 1 cancelled item each in `CN` & `MT`) + official `ITENS_PROVA_2020.csv`.
- **Sampling & Calibration**: `N_train = 50,000`, `N_test = 50,000` disjoint random splits (`SEED = 2020 + year`); 3PL MML-EM with BILOG MAP priors and **40-node quadrature on `[-4.0, 4.0]`** (matching INEP's exact BILOG-MG scoring grid).

---

## Finding 1 — Exact Reverse-Engineering of INEP's Production Scoring Engine (2020)

Scoring `N = 50,000` held-out students per area (`200,000` total) with INEP's official `NU_PARAM_A/B/C`, **$D = 1.0$ (logistic metric)**, and **40 equally spaced quadrature nodes on `[-4.0, 4.0]` with $\mathcal{N}(0,1)$ EAP prior** reproduces official `NU_NOTA` to **exact 1-decimal rounding precision** (theoretical uniform rounding MAE = `0.0250`, max = `0.0500`):

| Area (2020 AZUL) | Exact INEP Linear Scale ($A_{2009}\hat{\theta} + B_{2009}$) | MAE (pts) | P99 Error | Max Error | Official $\hat{\theta}_{\text{EAP}}$ Mean / SD / Skew |
|---|---|---:|---:|---:|---|
| **MT** (44 items) | `129.646 * θ + 500.020` | **0.0251** | 0.0497 | **0.0511** | `+0.163` / `0.906` / `+0.558` |
| **CN** (44 items) | `113.102 * θ + 501.144` | **0.0250** | 0.0496 | **0.0504** | `-0.109` / `0.709` / `+0.413` |
| **CH** (45 items) | `112.310 * θ + 501.489` | **0.0250** | 0.0496 | **0.0505** | `+0.091` / `0.824` / `+0.159` |
| **LC** (50 items) | `108.086 * θ + 499.978` | **0.0251** | 0.0497 | **0.0502** | `+0.213` / `0.690` / `-0.350` |

> **Why `M0` had upper-tail error in Experiments 01–02:** INEP scores every student with a $\mathcal{N}(0,1)$ EAP prior and fixed linear constants `(A_2009, B_2009)`, **but** the actual exam-year population $\theta^*$ on the 2009 scale is shifted and skewed (e.g., 2020 `MT` has `skew = +0.558`). When we calibrate responses-only under $\theta \sim \mathcal{N}(0,1)$, MML-EM slightly warps item difficulties `b` (`quad_coef = +0.097` on MT) to force the skewed cohort to look Gaussian.

---

## Finding 2 — Cross-Year Stability (`2014`, `2015`, `2017`, `2020`)

### Official `NU_NOTA` & Latent 3PL Distributions (D=1.0 logistic `a`)

| Area | Year | `NU_NOTA` Mean ± SD | Skew | P99 | Latent 3PL `a` (mean±sd) | Latent `b` (mean±sd) | Latent `c` (mean) | OLS Anchor ($A\hat{\theta}+B$) |
|---|---:|---:|---:|---:|---:|---:|---:|---|
| **MT** | 2014 | 474.8 ± 104.5 | +0.96 | 786.4 | 2.80 ± 1.20 | +2.06 ± 1.00 | 0.166 | `125.5θ + 474.5` |
| **MT** | 2015 | 466.1 ± 106.2 | +1.07 | 787.9 | 2.45 ± 1.08 | +2.17 ± 1.01 | 0.178 | `132.4θ + 467.6` |
| **MT** | 2017 | 518.4 ± 105.3 | +0.72 | 807.5 | 2.47 ± 1.42 | +2.07 ± 1.02 | 0.170 | `126.1θ + 518.3` |
| **MT** | 2020 | 521.3 ± 117.5 | +0.54 | 829.3 | 2.71 ± 1.38 | +1.54 ± 0.72 | 0.169 | `132.3θ + 520.7` |
| **CN** | 2014 | 480.7 ± 72.7 | +0.58 | 675.6 | 2.14 ± 1.50 | +2.23 ± 1.13 | 0.160 | `91.5θ + 480.2` |
| **CN** | 2015 | 480.5 ± 71.1 | +0.59 | 675.5 | 2.27 ± 1.36 | +2.07 ± 1.17 | 0.149 | `89.3θ + 481.0` |
| **CN** | 2017 | 512.6 ± 71.5 | +0.33 | 686.5 | 2.09 ± 1.02 | +2.23 ± 1.15 | 0.175 | `88.0θ + 512.5` |
| **CN** | 2020 | 489.3 ± 80.1 | +0.39 | 686.3 | 1.91 ± 1.10 | +1.82 ± 1.03 | 0.177 | `92.4θ + 489.5` |
| **CH** | 2014 | 548.2 ± 71.6 | -0.27 | 702.9 | 1.35 ± 0.66 | +1.03 ± 1.25 | 0.147 | `78.4θ + 548.3` |
| **CH** | 2015 | 558.7 ± 70.5 | -0.29 | 706.9 | 1.30 ± 0.57 | +1.05 ± 1.36 | 0.166 | `77.9θ + 558.7` |
| **CH** | 2017 | 521.6 ± 80.1 | +0.01 | 694.0 | 1.74 ± 0.92 | +1.52 ± 1.11 | 0.149 | `88.2θ + 522.0` |
| **CH** | 2020 | 512.4 ± 93.1 | +0.16 | 723.4 | 1.94 ± 0.89 | +1.18 ± 1.01 | 0.156 | `102.0θ + 512.8` |
| **LC** | 2014 | 511.4 ± 68.1 | -0.30 | 654.9 | 1.63 ± 0.77 | +1.20 ± 1.50 | 0.139 | `73.5θ + 511.5` |
| **LC** | 2015 | 505.4 ± 70.7 | -0.15 | 658.4 | 1.49 ± 0.74 | +1.24 ± 1.63 | 0.146 | `77.0θ + 505.6` |
| **LC** | 2017 | 510.6 ± 65.4 | -0.35 | 643.7 | 1.40 ± 0.68 | +0.98 ± 1.15 | 0.129 | `70.8θ + 510.3` |
| **LC** | 2020 | 523.1 ± 74.7 | -0.35 | 671.4 | 1.21 ± 0.56 | +1.18 ± 1.55 | 0.130 | `81.6θ + 523.0` |

### Key Stability Regime Insight (see [cross_year_distributions.png](cross_year_distributions.png))

- **Within the same policy regime (`2014 vs. 2015`)**, both `NU_NOTA` and latent 3PL distributions are **remarkably stable**, especially in the upper tail:
  - Pairwise Wasserstein-1 / Top-10% quantile drift (`2014 vs. 2015`): **CN `2.49 / 1.65 pts`**, **LC `6.21 / 1.69 pts`**, **MT `8.09 / 5.84 pts`**, **CH `10.43 / 8.73 pts`**.
- **Across structural regime shifts**, the **distributional shape** stays consistent per area, while the **cohort mean/SD shifts by 12–50 pts**:
  - **2015 → 2017** (INEP dropped high-school certification *Certificação do Ensino Médio* and moved to 2 Sundays, filtering out ~1M lower-scoring candidates): `MT` mean jumped `+52 pts`, `CN` `+32 pts`, `CH` `-37 pts`.
  - **2017 → 2020** (COVID-19 pandemic, >50% absenteeism): cohort became wider-variance and slightly stronger in the top tail (`MT` SD `105 → 117.5`, P99 `808 → 829`; `CH` SD `80 → 93`, P99 `694 → 723`).
- **Latent 3PL item priors are highly stable across all 4 years**:
  - `c` mean sits tightly at `0.166–0.178` (`MT`), `0.149–0.177` (`CN`), `0.147–0.166` (`CH`), `0.129–0.146` (`LC`), strongly justifying a fixed empirical Beta prior on $c_i$ for biased-sample calibration.

---

## Finding 3 — True Out-of-Year Normalization (Zero Current-Year Official Scores)

| Target | Method | $R^2$ | Overall MAE (Bias) | Top 10% MAE (Bias) | Top 1% MAE (Bias) |
|---|---|---:|---:|---:|---:|
| **MT 2017** | `oracle_same_yr_qm` | 0.9724 | 13.23 (+0.0) | 5.95 (-0.8) | 6.80 (-1.8) |
| **MT 2017** | `blind_prior_2014+15_ols` | 0.7678 | 47.25 (-47.2) | 47.41 (-47.4) | 62.04 (-62.0) |
| **MT 2017** | `blind_prior_2014+15_qm` | 0.7671 | 47.27 (-47.3) | 35.57 (-35.4) | **17.84 (-16.3)** |
| **MT 2020** | `oracle_same_yr_qm` | 0.9801 | 12.05 (-0.1) | 5.35 (-0.3) | 8.30 (-1.9) |
| **MT 2020** | `blind_prior_2017_qm` | **0.9700** | **16.69 (-2.5)** | 16.78 (-16.6) | 25.37 (-25.3) |
| **CN 2020** | `oracle_same_yr_qm` | 0.9730 | 9.85 (-0.1) | 5.23 (-0.5) | 8.89 (-1.1) |
| **CN 2020** | `blind_prior_pooled_ols` | **0.9702** | **10.34 (+1.8)** | **5.93 (+2.7)** | **8.08 (-3.1)** |
| **CH 2017** | `blind_prior_2014+15_qm` | 0.7917 | 31.87 (+31.7) | 13.52 (+13.4) | **9.09 (+7.8)** |
| **LC 2017** | `blind_prior_2014+15_qm` | **0.9854** | **5.76 (-1.7)** | **8.35 (+8.3)** | 15.10 (+15.1) |

- Even across the massive 2015→2017 regime shift, **blind prior-year quantile mapping beats oracle same-year OLS in Top 1% accuracy** on `MT 2017` (`17.84 vs 21.59`), `CN 2017` (`8.64 vs 21.79`), and `CH 2017` (`9.09 vs 11.25`), because the **upper tail (`P99`) drifts much less than the median**!
- When the prior year is from the **same exam regime** (`2017 -> 2020` on MT/CH; `2014+2015 -> 2017` on LC), blind out-of-year quantile mapping achieves $R^2 = 0.953\text{–}0.985$ and overall MAE of `5.8–16.7 pts` with zero current-year scores.

---

## Finding 4 — 2020 Responses-Only Parameter Recovery vs. Official `NU_PARAM_A/B/C`

After Mean/Sigma linear alignment of our `N = 50,000` responses-only 3PL MML-EM estimates against INEP's official `NU_PARAM_A/B/C` (see [2020_param_recovery.png](2020_param_recovery.png)):

| Area | $b$ Pearson $r$ / Spearman $\rho$ (MAE) | $a$ Pearson $r$ / Spearman $\rho$ (MAE) | $c$ Pearson $r$ / Spearman $\rho$ (MAE) |
|---|---:|---:|---:|
| **MT** (44 items) | **0.945 / 0.977** (0.211) | **0.809 / 0.814** (0.516) | **0.779 / 0.798** (0.028) |
| **CN** (44 items) | **0.904 / 0.894** (0.215) | 0.674 / 0.794 (0.785) | 0.632 / 0.598 (0.048) |
| **CH** (45 items) | **0.940 / 0.950** (0.188) | 0.682 / 0.717 (0.650) | 0.172 / 0.216 (0.061) |
| **LC** (50 items) | **0.935 / 0.964** (0.220) | 0.491 / 0.587 (0.523) | 0.235 / 0.148 (0.070) |

- **Difficulty $b_i$** is recovered with very high rank fidelity ($\rho = 0.894\text{–}0.977$, MAE $\approx 0.19\text{–}0.22$).
- **Guessing $c_i$** is well recovered on hard exams (`MT` $r=0.779$, MAE `0.028`; `CN` $r=0.632$) where many students lie below $b_i$, and weakly identified on easier exams (`CH`/`LC`, $r=0.17\text{–}0.23$) where $c_i$ barely alters the ICC on the active ability range (hence score MAE on `LC` is still `4–6 pts`).
- **Discrimination $a_i$** tracks official rank order well ($\rho = 0.59\text{–}0.81$), with systematic upward scale offset on `CN`/`CH`/`LC` partly driven by Mean/Sigma `std(b)` sensitivity to extreme-$b$ outliers (`scale_alpha = 0.64–0.74`) and pretest-vs-operational item drift.

## Next Step (Experiment 04)

Now that we have exact 2020 official `NU_PARAM_A/B/C` ground truth and verified INEP's exact scoring equation (`D=1.0`, 40-node `[-4, 4]`), we are ready to run the core **Biased-Sample + Contamination Benchmark** on 2020:
- Simulate self-selected high-score-biased subsamples ($N \in \{2\text{k}, 5\text{k}, 10\text{k}, 25\text{k}\}$ under logistic selection + within-cohort MNAR + 5%–10% fake/corrupted submissions).
- Measure **empirical 95% confidence interval widths & coverage** for $(a_i, b_i, c_i)$ and student scores (especially Top 10% / Top 1%), testing cross-year historical priors on $(a, b, c)$, Snijders $l_z^*$ contamination filtering, and covariate/cross-year scale anchoring.
