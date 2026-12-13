# Experiment 02 — Upper-Tail Error Diagnosis & Correction (ENEM 2017 AZUL)

## Hypothesis & Motivation

In [Experiment 01](../01_2017_single_color_baseline/results.md), standard $\mathcal{N}(0,1)$ 3PL MML-EM + EAP + OLS linear scaling achieved strong global accuracy ($R^2 = 0.949\text{–}0.981$), **but showed large systematic bias in the upper tail** — the exact target demographic of a live ENEM score estimator (e.g., high-scoring students checking whether they passed Medicina/Engenharia cutoffs):

- **MT**: strong downward bend above 800 pts (`Top 1% MAE = 21.46`, `bias = -21.38`).
- **CN / CH / LC**: systematic upward bias in the top decile (`Top 1% bias = +21.73 / +11.56 / +8.81`).

We tested four families of tail corrections to isolate whether the error comes from **(a) item parameter miscalibration**, **(b) EAP prior shrinkage at scoring time**, or **(c) non-Gaussian marginal latent scale mismatch** between our $\mathcal{N}(0,1)$ calibration scale and INEP's historical 2009 scale.

## Configuration

- **Reproduce**: `uv run python experiments/02_tail_correction/run.py`
- **Dataset**: ENEM 2017 1st-application AZUL (`CN=391`, `CH=395`, `LC=399`, `MT=403`), `N_train = 50,000`, `N_test = 50,000` (disjoint random splits, `SEED = 2017`).
- **Quadrature**: 81 nodes on `[-5.0, 5.5]`, `D = 1.7`, BILOG MAP item priors.
- **Methods compared**:
  - `M0_normal_eap`: Baseline $\mathcal{N}(0,1)$ MML calibration + $\mathcal{N}(0,1)$ EAP + OLS scaling.
  - `M1a_normal_cal_wide_eap`: Same `M0` items, scored with wider EAP prior $\mathcal{N}(0, 1.35^2)$ + OLS.
  - `M1b_normal_cal_flat_eap`: Same `M0` items, scored with flat/near-MLE EAP prior $\mathcal{N}(0, 3.0^2)$ + OLS.
  - `M2_joint_skewnorm_mml`: Smooth Skew-Normal MML-EM jointly estimating latent shape $\alpha \in [-8, 8]$ from responses alone + Skew-Normal EAP + OLS (`M2b`: same items scored with $\mathcal{N}(0,1)$ EAP).
  - `M3_fixed_shape_skewnorm_mml`: Fixed Skew-Normal prior MML with $\alpha$ set to the area's empirical score shape (`M3b`: scored with $\mathcal{N}(0,1)$ EAP).
  - `M4_normal_eap_quantile_map`: Baseline `M0` Normal EAP scores mapped monotonically via empirical quantile alignment (2,001 quantiles) onto the target `NU_NOTA` marginal distribution (`M4b`: same applied to `M2` EAP).

## Results Summary (`N_test = 50,000`)

### Official 2017 `NU_NOTA` Distributional Shapes

| Area | Mean | SD | Skewness | Excess Kurtosis | Fitted SkewNorm $\alpha$ | P99 | Max |
|---|---:|---:|---:|---:|---:|---:|---:|
| **MT** | 518.7 | 105.4 | **+0.733** | +0.173 | +13.36 | 808.3 | 974.2 |
| **CN** | 512.7 | 71.4 | +0.323 | **-0.430** | +2.52 | 685.6 | 812.9 |
| **CH** | 521.7 | 80.3 | +0.015 | **-0.647** | +0.14 | 694.8 | 816.2 |
| **LC** | 510.6 | 65.4 | **-0.366** | +0.003 | -1.86 | 643.5 | 750.4 |

### Upper-Tail Accuracy Across Methods (`MAE` and signed `Bias` in ENEM points)

| Area | Method | $R^2$ | Overall MAE | Top 10% MAE (Bias) | Top 5% MAE (Bias) | Top 1% MAE (Bias) | >800 MAE (Bias) |
|---|---|---:|---:|---:|---:|---:|---:|
| **MT** | `M0_normal_eap` (baseline) | 0.9712 | 13.76 | 8.21 (-4.07) | 9.34 (-6.70) | 21.46 (-21.38) | 20.23 (-20.11) |
| **MT** | `M1a_wide_eap (sd=1.35)` | 0.9561 | 17.46 | 19.56 (-19.06) | 28.69 (-28.67) | 52.24 (-52.24) | 50.34 (-50.34) |
| **MT** | `M2_joint_skewnorm` ($\hat{\alpha}=-2.29$) | 0.9516 | 18.28 | 21.71 (-21.34) | 32.25 (-32.25) | 60.21 (-60.21) | 57.84 (-57.84) |
| **MT** | `M3b_fixed_skew_normal_eap` | 0.9729 | 13.73 | 10.27 (+3.02) | 11.14 (+10.49) | 13.20 (+12.68) | 13.15 (+12.71) |
| **MT** | **`M4_normal_eap_quantile_map`** | **0.9735** | **12.95** | **6.03 (-0.43)** | **5.66 (-0.55)** | **6.50 (-0.65)** | **6.42 (-0.85)** |
| **CN** | `M0_normal_eap` (baseline) | 0.9492 | 12.96 | 14.57 (+14.09) | 20.21 (+20.21) | 21.73 (+21.73) | — |
| **CN** | `M1a_wide_eap (sd=1.35)` | 0.9681 | 9.93 | 7.85 (+7.16) | 9.38 (+8.71) | 6.73 (+3.36) | — |
| **CN** | **`M4_normal_eap_quantile_map`** | 0.9666 | 9.59 | **3.24 (-0.32)** | **3.28 (-0.05)** | **4.43 (-0.32)** | — |
| **CH** | `M0_normal_eap` (baseline) | 0.9655 | 11.32 | 11.10 (+11.00) | 12.92 (+12.77) | 12.31 (+11.56) | — |
| **CH** | `M1a_wide_eap (sd=1.35)` | 0.9731 | 9.30 | 5.65 (+4.80) | 6.29 (+4.92) | 6.53 (+1.13) | — |
| **CH** | **`M4_normal_eap_quantile_map`** | **0.9734** | **8.78** | **3.34 (-0.13)** | **4.14 (-0.37)** | **6.39 (-0.91)** | — |
| **LC** | `M0_normal_eap` (baseline) | 0.9806 | 6.42 | 7.98 (+7.95) | 9.08 (+9.05) | 9.00 (+8.81) | — |
| **LC** | `M3_fixed_skewnorm` ($\alpha=-1.86$) | 0.9903 | 4.39 | 2.99 (+0.72) | 3.27 (-0.84) | 6.32 (-5.91) | — |
| **LC** | **`M4_normal_eap_quantile_map`** | 0.9905 | **4.12** | **2.25 (-0.14)** | **2.64 (-0.20)** | **3.87 (-0.58)** | — |

Full metrics are saved in [metrics.json](metrics.json) and visual diagnostics in [mt_tail_comparison.png](mt_tail_comparison.png).

## Key Takeaways

1. **The upper-tail error is almost purely a marginal scale distortion — NOT bad item calibration**:
   - Standard $\mathcal{N}(0,1)$ 3PL MML + EAP (`M0`) already produces a **razor-thin rank ordering** in the upper tail (visible in [mt_tail_comparison.png](mt_tail_comparison.png)).
   - Simply passing `M0`'s $\hat{\theta}_{\text{EAP}}$ through a monotonic quantile map (`M4`) collapses **Top 1% MAE by 2×–5× across every single area**:
     - **MT**: `21.46 -> 6.50 pts` (bias `-21.38 -> -0.65`, >800 MAE `20.23 -> 6.42`).
     - **CN**: `21.73 -> 4.43 pts` (bias `+21.73 -> -0.32`).
     - **CH**: `12.31 -> 6.39 pts` (bias `+11.56 -> -0.91`).
     - **LC**: `9.00 -> 3.87 pts` (bias `+8.81 -> -0.58`).
2. **Jointly estimating latent skewness in 3PL MML (`M2`) is non-identifiable and fails**:
   - In all 4 areas — even strongly right-skewed `MT` (`skew = +0.733`) — free-$\alpha$ Skew-Normal MML converged to **negative** $\hat{\alpha} \in [-4.20, -1.60]$, worsening `MT` Top 1% bias to `-60.2 pts`.
   - This matches the 3PL non-identifiability literature (San Martín et al. 2015; Woods & Lin 2009): without anchored items, the lower-tail pseudo-guessing floor ($c_i$) trades off with latent density skewness.
3. **Why wider EAP priors (`M1a`) helped CN/CH/LC but hurt MT**:
   - `CN`/`CH` are platykurtic (`kurt = -0.43 / -0.65`) and `LC` is left-skewed (`skew = -0.37`), so $\mathcal{N}(0,1)$ EAP over-compressed their upper tail relative to the middle; widening the EAP prior to $\sigma=1.35$ roughly halved Top 1% error there.
   - Conversely, `MT` is strongly right-skewed (`skew = +0.73`), so a symmetric wider EAP prior stretched the lower tail more than the upper tail, increasing upper-tail bias after linear OLS rescaling.
4. **Strategic implication for cross-year normalization (Experiment 03)**:
   - Because `M0` + monotonic quantile mapping (`M4`) achieves **3.9–6.5 pt Top 1% MAE** using only the target `NU_NOTA` marginal CDF, the critical next test is **out-of-year quantile mapping**: if each area's marginal `NU_NOTA` distribution (and latent 3PL parameter distribution) is sufficiently stable across `2014`, `2015`, `2017`, and `2020`, we can apply **prior years' empirical CDF** to a new year's `M0` calibration with **zero current-year official scores**.
