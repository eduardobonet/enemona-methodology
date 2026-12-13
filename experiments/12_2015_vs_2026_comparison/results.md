# Experiment 12: 11 Years of ENEM TRI Estimation — Bonet (2015) vs. Enemona (2026 `M2`)

**Runtime:** `427.3s` | **Target:** Out-of-time ENEM 2021 (zero 2021 leakage) | **Replications:** `M = 10` independent `N = 10,000` draws per cell (`20,000` disjoint held-out test students per area).

## Methodological Fidelity & Baseline Transparency

- **Bonet (2015) fidelity caveats:** The original 2015 thesis (*Quero Minha Nota*, UFSC PFC) ran R's `mirt` on `N = 100,000` (`D = 1.0`, 61-node `[-6, 6]`, no BILOG priors) and published explicit tuned linear constants for `MT (120, 505)` and `LC (80, 495)`. Because numeric tuned constants for `CN` and `CH` were not printed in the thesis, `(100, 500)` is used as a fallback here, and all methods share the same `N = 10,000` sample size and 40-node engine.
- **Why Bonet (2015) suffers `~100–191 pt` MAE on Exam Night:** Naive MML fixes $\theta \sim \mathcal{N}(0, 1)$ on the *calibration sample*, so mapping $\hat{\theta}$ through fixed 2012 constants centers the `+183 pt` high-score bubble at `505` — creating a `-190 pt` systematic shift (e.g. `MT` bias `≈ -190 pts`).
- **Separating prior-year anchoring from `M2`'s robust algorithm:** To avoid an apples-to-oranges comparison, we include **intermediate anchored baselines**:
  - On **Exam Night**: `M0 + 2020 Linear Anchor` (naive MML + linear alignment to 2020 official `NU_PARAM_B`) isolates the effect of adding a prior-year anchor *without* `M2`'s dedup, informative guessing prior, contamination-mixture EM, split-half $l_z$, or piecewise unwarping.
  - On **Unbiased SRS**: `Bonet 2015 + 2020 Pop Mean/SD` isolates 2012→2020 national mean drift from `M2`'s item-bank unwarping.
- **Zero cross-panel cherry-picking:** Both `Enemona 2026 (2020 Prior)` and `Enemona 2026 (3-Ed Bank {2015, 2017, 2020})` are evaluated consistently across **both** SRS and Exam-Night.

---

## 1. Realistic Exam Night (Severe Bias + 15% Mixed Poison, `M = 10` Mean ± SD)

| 2021 Area | Genuine Bias | `Bonet 2015` ALL / Top-1% | `M0 + 2020 Lin.` ALL / Top-1% | `Enemona 2026 (2020 Prior)` ALL / Top-1% | `Enemona 2026 (3-Ed Bank)` ALL / Top-1% | Consistent Ratio (`2020 Prior` / `3-Ed`) |
| :---: | ---: | :---: | :---: | :---: | :---: | :---: |
| **MT** | `+182.5` | `190.5±0.9` / `202.8` | `44.4±3.9` / `23.9` | `36.7±4.3` / `17.1` | `42.7±5.2` / `54.7` | **`5.19×`** / **`4.47×`** |
| **CN** | `+135.2` | `112.3±0.6` / `115.7` | `26.4±0.6` / `64.4` | `17.2±0.3` / `48.5` | `17.8±1.1` / `25.9` | **`6.51×`** / **`6.30×`** |
| **CH** | `+133.9` | `143.2±0.6` / `141.8` | `53.5±2.1` / `16.5` | `18.4±1.7` / `10.0` | `14.3±2.3` / `7.3` | **`7.76×`** / **`10.01×`** |
| **LC** | `+106.8` | `99.4±0.5` / `121.3` | `37.6±1.8` / `22.0` | `17.1±1.0` / `18.4` | `9.1±0.6` / `10.7` | **`5.80×`** / **`10.96×`** |

**Consistent Exam-Night MAE Reduction Ratios (no cross-model mixing):**
- **`Enemona 2026 (2020 Prior)` vs. `Bonet 2015`:** **`5.2×–7.8×`** across all 4 areas.
- **`Enemona 2026 (3-Ed Bank)` vs. `Bonet 2015`:** **`4.5×–11.0×`** across all 4 areas.
- *Accidental cancellation note on `2021 MT`:* `2020 Prior`'s stronger `MT` Top-1% MAE vs. `3-Ed Bank` benefits from `2020 MT`'s unusually wide spread partially canceling `M2`'s upper-tail underprediction (see Technical Report Section 5.1).

---

## 2. Clean Unbiased SRS (`M = 10` Mean ± SD — Including Honest Trade-Offs)

| 2021 Area | `Bonet 2015` ALL / Top-1% | `Bonet + 2020 Pop` ALL / Top-1% | `Enemona 2026 (2020 Prior)` ALL / Top-1% | `Enemona 2026 (3-Ed Bank)` ALL / Top-1% |
| :---: | :---: | :---: | :---: | :---: |
| **MT** | `31.9±0.4` / `47.0` | `18.9±0.5` / `37.1` | `21.6±1.1` / `15.9` | `25.1±1.3` / `58.2` |
| **CN** | `11.5±0.7` / `21.8` | `14.5±0.5` / `39.1` | `12.9±1.1` / `37.5` | `10.5±1.6` / `14.6` |
| **CH** | `23.3±0.9` / `16.1` | `14.5±0.6` / `20.2` | `20.8±2.4` / `26.4` | `12.1±0.6` / `17.0` |
| **LC** | `13.6±0.7` / `16.9` | `17.6±0.7` / `6.2` | `17.0±1.3` / `17.5` | `6.6±0.5` / `10.9` |

**Honest SRS Caveats:**
- On clean unbiased SRS, **`Bonet 2015 + 2020 Pop`** already removes most of Bonet 2015's 2012→2021 national mean drift.
- Single-year **`Enemona 2026 (2020 Prior)`** can *lose* to `Bonet 2015` on SRS ALL MAE when `2020` was an assembly outlier (e.g., `2020 LC` was `-30.9 pts` harder than `2021 LC`; `2020 CN` was `+37.8 pts` easier), whereas the **`3-Ed Bank`** smooths those single-year shifts on `CN`/`CH`/`LC`.
- On **SRS Top-1% MAE**, `Enemona 2026 (3-Ed Bank)` regresses relative to `Bonet 2015` on `MT` (due to importing 2015/2017's harder `MT` difficulty regime) and `CH` (due to `M2`'s aggressive $l_z$/contamination trimming on clean data).

![Bonet 2015 vs Enemona 2026 Comparison](fig_2015_vs_2026_comparison.png)
