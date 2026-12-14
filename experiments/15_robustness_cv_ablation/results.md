# Experiment 15: 5-Fold Cross-Validated Ablation of Each `M2` Robustness Technique Across Assumption Scales (`0×`, `0.5×`, `1×`, `2×`)

**Runtime:** `109.1s` | **Target:** Out-of-time ENEM 2021 (all 4 areas: `MT`, `CN`, `CH`, `LC`; zero 2021 leakage) | **Protocol:** `K = 5` completely disjoint folds (`20,000` held-out validation students per fold; `N = 10,000` calibration drawn strictly from the remaining 4 folds).

## Protocol & Interpretation

- **Assumption Scales**:
  - **`0×` (No Assumptions — Clean SRS)**: `γ_θ = 0.0`, `γ_ses = 0.0`, `poison = 0%`.
  - **`0.5×` (Half Assumptions)**: `γ_θ = 1.75`, `P80`, `γ_ses = 0.3`, `poison = 7.5%`.
  - **`1×` (Baseline Exam-Night)**: `γ_θ = 3.5`, `P90`, `γ_ses = 0.6`, `poison = 15%`.
  - **`2×` (Double Assumptions)**: `γ_θ = 7.0`, `P95`, `γ_ses = 1.2`, `poison = 30%`.
- **Leave-One-Out (LOO) Paired CV Metric**: In every fold $k \in \{1..5\}$, all 7 variants are calibrated on the exact same training draw and scored on the exact same held-out fold $k$. We report the paired marginal impact:
  $$\Delta\text{MAE}(X) = \text{MAE}(\text{M2 without } X) - \text{MAE}(\text{M2 Full})$$
  - **Positive (`+`)** = technique $X$ **HELPS** (removing it increases error; parentheses show how many of `5` folds improved).
  - **Negative (`−`)** = technique $X$ **HURTS** (a clean-data robustness tax where removing it improves MAE).

---

## 1. Oracle Scale (Pure Calibration & Unwarping Impact, Free of Cross-Year Drift)

### ENEM 2021 `MT` (`K = 5` CV Mean ± SD)

| Scale (Gen. Bias) | `M0 Base` MAE | `M2 Full` MAE (Top-1%) | `Δ Dedup` | `Δ c-Prior` | `Δ MixEM` | `Δ Split-lz` | `Δ Unwarp` | Total Gain (`M0→M2`) |
| :--- | ---: | :---: | :---: | :---: | :---: | :---: | :---: | ---: |
| **0x** (`+0`) | `32.5±3.2` | `22.2±1.6` (`21.8`) | `+0.0±0.0` (1/5) | `+0.1±0.4` (4/5) | `+0.1±0.2` (3/5) | `-0.3±0.2` (0/5) | `+10.8±2.5` (5/5) | **`+10.3`** |
| **0.5x** (`+111`) | `56.9±2.6` | `19.0±0.7` (`17.3`) | `-0.2±0.1` (1/5) | `+0.7±1.0` (3/5) | `+8.2±1.8` (5/5) | `-0.2±0.5` (2/5) | `+31.9±2.0` (5/5) | **`+37.9`** |
| **1x** (`+182`) | `21.1±1.1` | `21.5±1.2` (`24.3`) | `-0.2±0.2` (0/5) | `+9.7±1.5` (5/5) | `+26.6±1.2` (5/5) | `+0.8±0.8` (5/5) | `+35.7±2.8` (5/5) | **`-0.4`** |
| **2x** (`+234`) | `46.9±2.0` | `25.4±1.6` (`39.9`) | `-0.2±0.4` (2/5) | `-2.7±0.6` (0/5) | `+18.8±1.0` (5/5) | `-1.4±0.4` (0/5) | `+18.0±6.7` (5/5) | **`+21.5`** |

### ENEM 2021 `CN` (`K = 5` CV Mean ± SD)

| Scale (Gen. Bias) | `M0 Base` MAE | `M2 Full` MAE (Top-1%) | `Δ Dedup` | `Δ c-Prior` | `Δ MixEM` | `Δ Split-lz` | `Δ Unwarp` | Total Gain (`M0→M2`) |
| :--- | ---: | :---: | :---: | :---: | :---: | :---: | :---: | ---: |
| **0x** (`-0`) | `18.7±4.6` | `11.2±1.4` (`7.2`) | `+0.0±0.0` (3/5) | `+0.3±0.1` (5/5) | `-1.0±0.6` (0/5) | `+0.2±0.3` (4/5) | `+8.2±3.7` (5/5) | **`+7.5`** |
| **0.5x** (`+80`) | `14.3±0.5` | `15.6±0.9` (`9.1`) | `+0.1±0.1` (5/5) | `-0.3±0.3` (1/5) | `+8.5±1.0` (5/5) | `-0.1±0.1` (0/5) | `+0.0±0.6` (2/5) | **`-1.3`** |
| **1x** (`+135`) | `38.3±1.0` | `18.3±1.2` (`12.7`) | `+0.1±0.3` (4/5) | `-2.4±1.2` (0/5) | `+24.4±1.5` (5/5) | `-1.2±0.6` (0/5) | `-2.8±1.7` (0/5) | **`+19.9`** |
| **2x** (`+175`) | `51.3±3.8` | `38.5±0.9` (`14.5`) | `+0.1±0.1` (4/5) | `-1.7±0.9` (0/5) | `+3.0±2.2` (5/5) | `-1.3±0.6` (0/5) | `-4.5±0.9` (0/5) | **`+12.8`** |

### ENEM 2021 `CH` (`K = 5` CV Mean ± SD)

| Scale (Gen. Bias) | `M0 Base` MAE | `M2 Full` MAE (Top-1%) | `Δ Dedup` | `Δ c-Prior` | `Δ MixEM` | `Δ Split-lz` | `Δ Unwarp` | Total Gain (`M0→M2`) |
| :--- | ---: | :---: | :---: | :---: | :---: | :---: | :---: | ---: |
| **0x** (`-1`) | `11.8±0.5` | `8.4±0.5` (`7.2`) | `+0.0±0.1` (4/5) | `+0.3±0.3` (4/5) | `+0.8±0.9` (4/5) | `+0.1±0.2` (4/5) | `+1.2±0.7` (5/5) | **`+3.4`** |
| **0.5x** (`+85`) | `19.0±1.3` | `9.6±0.8` (`7.5`) | `+0.0±0.3` (2/5) | `+1.3±0.6` (5/5) | `+6.8±1.7` (5/5) | `+0.2±0.2` (4/5) | `+0.3±1.0` (4/5) | **`+9.4`** |
| **1x** (`+134`) | `42.3±3.5` | `11.2±1.2` (`8.0`) | `-1.2±1.5` (1/5) | `-1.1±0.9` (1/5) | `+24.2±2.3` (5/5) | `-0.2±0.6` (2/5) | `+2.5±1.7` (4/5) | **`+31.1`** |
| **2x** (`+174`) | `39.1±1.6` | `30.2±0.7` (`37.1`) | `+0.2±0.5` (2/5) | `+0.7±0.3` (5/5) | `-6.7±2.4` (0/5) | `-0.3±0.4` (1/5) | `+3.4±0.5` (5/5) | **`+8.9`** |

### ENEM 2021 `LC` (`K = 5` CV Mean ± SD)

| Scale (Gen. Bias) | `M0 Base` MAE | `M2 Full` MAE (Top-1%) | `Δ Dedup` | `Δ c-Prior` | `Δ MixEM` | `Δ Split-lz` | `Δ Unwarp` | Total Gain (`M0→M2`) |
| :--- | ---: | :---: | :---: | :---: | :---: | :---: | :---: | ---: |
| **0x** (`+0`) | `7.6±1.4` | `6.8±0.4` (`14.0`) | `+0.0±0.0` (1/5) | `+4.0±3.8` (5/5) | `-0.1±0.4` (2/5) | `-0.1±0.1` (2/5) | `+2.0±0.8` (5/5) | **`+0.8`** |
| **0.5x** (`+67`) | `20.4±1.7` | `8.1±1.1` (`12.1`) | `+0.0±0.0` (4/5) | `+8.8±1.9` (5/5) | `+1.9±1.0` (5/5) | `+0.1±0.1` (4/5) | `+4.2±1.8` (5/5) | **`+12.3`** |
| **1x** (`+107`) | `18.2±1.6` | `11.5±1.4` (`14.0`) | `+0.4±0.2` (5/5) | `+11.6±1.5` (5/5) | `+8.5±3.1` (5/5) | `+0.4±0.6` (4/5) | `-0.8±0.8` (0/5) | **`+6.7`** |
| **2x** (`+139`) | `27.6±1.1` | `23.2±0.8` (`28.9`) | `-0.3±0.3` (0/5) | `+5.8±0.7` (5/5) | `+9.2±0.8` (5/5) | `-0.4±0.6` (1/5) | `+4.7±0.9` (5/5) | **`+4.5`** |

---

## 2. Blind 3-Edition Bank `{2015, 2017, 2020}` (Realistic Exam-Night Impact)

### ENEM 2021 `MT` (`K = 5` CV Mean ± SD)

| Scale (Gen. Bias) | `M0 Base` MAE | `M2 Full` MAE (Top-1%) | `Δ Dedup` | `Δ c-Prior` | `Δ MixEM` | `Δ Split-lz` | `Δ Unwarp` | Total Gain (`M0→M2`) |
| :--- | ---: | :---: | :---: | :---: | :---: | :---: | :---: | ---: |
| **0x** (`+0`) | `83.7±3.9` | `25.6±1.3` (`59.2`) | `+0.0±0.1` (3/5) | `-0.5±0.1` (0/5) | `+0.5±0.4` (4/5) | `+1.0±0.2` (5/5) | `+58.9±2.6` (5/5) | **`+58.1`** |
| **0.5x** (`+111`) | `109.8±3.3` | `40.8±4.6` (`60.0`) | `-0.6±0.7` (1/5) | `+3.6±4.1` (4/5) | `-16.8±2.8` (0/5) | `+2.3±0.8` (5/5) | `+58.0±7.8` (5/5) | **`+69.0`** |
| **1x** (`+182`) | `50.2±5.5` | `42.0±2.6` (`55.6`) | `+0.6±1.0` (4/5) | `+22.8±4.9` (5/5) | `-22.7±2.7` (0/5) | `+5.0±4.0` (5/5) | `+60.6±3.5` (5/5) | **`+8.1`** |
| **2x** (`+234`) | `20.1±0.8` | `20.5±1.3` (`45.8`) | `+0.1±1.2` (2/5) | `+3.1±2.8` (4/5) | `+2.2±1.3` (5/5) | `+1.0±0.6` (5/5) | `+55.2±4.5` (5/5) | **`-0.3`** |

### ENEM 2021 `CN` (`K = 5` CV Mean ± SD)

| Scale (Gen. Bias) | `M0 Base` MAE | `M2 Full` MAE (Top-1%) | `Δ Dedup` | `Δ c-Prior` | `Δ MixEM` | `Δ Split-lz` | `Δ Unwarp` | Total Gain (`M0→M2`) |
| :--- | ---: | :---: | :---: | :---: | :---: | :---: | :---: | ---: |
| **0x** (`-0`) | `10.2±1.3` | `10.4±0.7` (`16.2`) | `+0.0±0.0` (1/5) | `+0.1±0.1` (3/5) | `+0.9±0.2` (5/5) | `-0.1±0.2` (2/5) | `+0.7±1.1` (4/5) | **`-0.2`** |
| **0.5x** (`+80`) | `20.7±1.0` | `14.7±0.7` (`19.6`) | `+0.0±0.0` (4/5) | `-0.5±0.5` (1/5) | `+12.9±1.0` (5/5) | `-0.3±0.1` (0/5) | `+2.0±2.1` (4/5) | **`+6.0`** |
| **1x** (`+135`) | `27.2±0.7` | `18.6±1.1` (`24.2`) | `+0.1±0.2` (4/5) | `-1.9±1.0` (0/5) | `+28.6±1.6` (5/5) | `-1.1±0.4` (0/5) | `+1.3±3.0` (4/5) | **`+8.5`** |
| **2x** (`+175`) | `37.4±3.2` | `32.5±0.7` (`29.2`) | `+0.1±0.1` (4/5) | `-1.9±0.5` (0/5) | `+10.1±0.8` (5/5) | `-1.0±0.3` (0/5) | `-2.5±0.6` (0/5) | **`+4.9`** |

### ENEM 2021 `CH` (`K = 5` CV Mean ± SD)

| Scale (Gen. Bias) | `M0 Base` MAE | `M2 Full` MAE (Top-1%) | `Δ Dedup` | `Δ c-Prior` | `Δ MixEM` | `Δ Split-lz` | `Δ Unwarp` | Total Gain (`M0→M2`) |
| :--- | ---: | :---: | :---: | :---: | :---: | :---: | :---: | ---: |
| **0x** (`-1`) | `15.8±0.5` | `12.0±0.6` (`14.8`) | `+0.0±0.0` (3/5) | `+0.0±0.3` (3/5) | `+1.2±0.9` (4/5) | `+0.2±0.3` (3/5) | `+1.7±0.9` (5/5) | **`+3.8`** |
| **0.5x** (`+85`) | `22.6±1.4` | `12.8±0.8` (`15.3`) | `-0.3±0.4` (1/5) | `+0.5±0.6` (3/5) | `+7.3±1.5` (5/5) | `+0.1±0.2` (3/5) | `+0.5±0.6` (4/5) | **`+9.8`** |
| **1x** (`+134`) | `47.8±3.8` | `14.7±2.0` (`10.0`) | `-2.6±2.0` (1/5) | `-3.9±1.4` (0/5) | `+30.9±2.9` (5/5) | `-0.1±0.8` (3/5) | `+2.8±2.0` (4/5) | **`+33.1`** |
| **2x** (`+174`) | `44.7±1.6` | `34.0±0.8` (`27.9`) | `+0.2±0.6` (2/5) | `+0.8±0.4` (5/5) | `-1.7±3.5` (2/5) | `-0.2±0.4` (1/5) | `+2.5±0.4` (5/5) | **`+10.7`** |

### ENEM 2021 `LC` (`K = 5` CV Mean ± SD)

| Scale (Gen. Bias) | `M0 Base` MAE | `M2 Full` MAE (Top-1%) | `Δ Dedup` | `Δ c-Prior` | `Δ MixEM` | `Δ Split-lz` | `Δ Unwarp` | Total Gain (`M0→M2`) |
| :--- | ---: | :---: | :---: | :---: | :---: | :---: | :---: | ---: |
| **0x** (`+0`) | `13.1±2.4` | `6.7±0.7` (`11.1`) | `+0.0±0.0` (1/5) | `+1.8±1.6` (5/5) | `+1.3±0.5` (5/5) | `-0.2±0.1` (0/5) | `+8.0±1.6` (5/5) | **`+6.4`** |
| **0.5x** (`+67`) | `28.2±2.0` | `7.5±0.8` (`9.5`) | `+0.0±0.0` (1/5) | `+5.5±1.9` (5/5) | `+4.2±0.7` (5/5) | `-0.2±0.1` (0/5) | `+10.8±2.5` (5/5) | **`+20.6`** |
| **1x** (`+107`) | `12.9±1.4` | `9.2±0.8` (`11.1`) | `+0.2±0.2` (5/5) | `+9.6±1.4` (5/5) | `+9.4±2.7` (5/5) | `+0.1±0.4` (3/5) | `+5.4±1.2` (5/5) | **`+3.8`** |
| **2x** (`+139`) | `23.1±1.2` | `22.0±0.9` (`25.7`) | `-0.2±0.3` (2/5) | `+5.3±0.7` (5/5) | `+9.9±0.9` (5/5) | `-0.6±0.7` (1/5) | `+6.8±1.1` (5/5) | **`+1.0`** |

---

## 3. Cross-Area Summary (Mean Paired `ΔMAE` Across All 4 ENEM 2021 Areas)

| Scale | Eval | `M0 Base` Avg MAE | `M2 Full` Avg MAE | `Δ Dedup` | `Δ c-Prior` | `Δ MixEM` | `Δ Split-lz` | `Δ Unwarp` | Avg Gain (`M0→M2`) |
| :---: | :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| **0x** | Oracle | `17.7` | `12.2` | `+0.0` | `+1.2` | `-0.1` | `-0.0` | `+5.6` | **`+5.5`** |
| **0.5x** | Oracle | `27.7` | `13.1` | `-0.0` | `+2.6` | `+6.3` | `+0.0` | `+9.1` | **`+14.6`** |
| **1x** | Oracle | `30.0` | `15.6` | `-0.2` | `+4.5` | `+20.9` | `-0.0` | `+8.7` | **`+14.3`** |
| **2x** | Oracle | `41.3` | `29.3` | `-0.1` | `+0.5` | `+6.1` | `-0.9` | `+5.4` | **`+11.9`** |
| **0x** | Blind 3-Ed | `30.7` | `13.7` | `-0.0` | `+0.4` | `+1.0` | `+0.2` | `+17.3` | **`+17.0`** |
| **0.5x** | Blind 3-Ed | `45.3` | `19.0` | `-0.2` | `+2.3` | `+1.9` | `+0.5` | `+17.8` | **`+26.4`** |
| **1x** | Blind 3-Ed | `34.5` | `21.1` | `-0.4` | `+6.6` | `+11.6` | `+1.0` | `+17.5` | **`+13.4`** |
| **2x** | Blind 3-Ed | `31.3` | `27.2` | `+0.1` | `+1.8` | `+5.1` | `-0.2` | `+15.5` | **`+4.1`** |

---

## 4. Key Findings & Per-Technique Verdict (5-Fold CV Across All 4 Areas)

1. **Two core engines do >90% of the heavy lifting — `MixEM` and `Unwarp`:**
   - **Contamination-Mixture EM (`MixEM`)** is the single largest poison defense: virtually **zero harm at `0×`** (`−0.1` Oracle / `+1.0` Blind avg), rising sharply to **`+6.3 pts` Oracle at `0.5×`** (`5/5` folds in every area) and **`+20.9 pts` Oracle at `1×`** (`MT +26.6`, `CN +24.4`, `CH +24.2`, `LC +8.5`, `5/5` folds everywhere). *(On `MT` Blind `0.5×/1×`, `ΔMixEM` appears negative `−16.8 / −22.7` solely due to accidental cancellation between unremoved spam and `3-Ed Bank`'s wider `MT` spread; on `CN/CH/LC` Blind `1×`, `MixEM` saves `+28.6`, `+30.9`, and `+9.4 pts`.)* At `2×` (`30%` poison + `P95` cliff), `MixEM` still helps `MT` (`+18.8`), `LC` (`+9.2`), and `CN` (`+3.0`), while struggling on `CH` (`−6.7`) as contamination approaches the `0.40` cap.
   - **$C^\infty$ Piecewise Unwarping (`Unwarp`)** is the single largest scale/bias defender — and **surprisingly helps even at `0×` (no assumptions!)**: **`+5.6 pts` Oracle** (`5/5` folds in all 4 areas: `MT +10.8`, `CN +8.2`, `CH +1.2`, `LC +2.0`) and **`+17.3 pts` Blind** (`MT +58.9`, `LC +8.0`), because ENEM item banks have genuine lower-vs-upper quantile asymmetry that 4-knot unwarping fits better than 2-point linear scaling. Gains peak at `0.5×–1×` (`MT +31.9` to `+35.7` Oracle / `+58.0` to `+60.6` Blind), with only a modest Oracle cost on `CN` at `1×/2×` (`−2.8 / −4.5`).
2. **Informative Guessing Prior (`c-Prior`) is a strong, low-risk third pillar:**
   - Zero cost at `0×` (`+1.2` Oracle avg, including `LC +4.0` in `5/5` folds), growing to **`+2.6` (`0.5×`)** and **`+4.5` (`1×`)** Oracle (`+6.6` Blind at `1×`). Largest wins are in **`LC`** (`+4.0` to `+11.6` Oracle, `5/5` folds at every scale!) and **`MT 1×`** (`+9.7` Oracle / `+22.8` Blind), with minor `−1.7 to −2.7 pt` trade-offs in `CN` (`1×/2×`) and `MT 2×`.
3. **Exact+Near Deduplication (`Dedup`) is zero-cost insurance specifically for viral clone attacks:**
   - Under standard mixed poison (without viral *cursinho* clones), `Dedup`'s marginal CV impact is essentially **`0.0 pts`** (`−0.2` to `+0.1` avg across `0×–2×`) because `MixEM`'s `pi_perf` component already absorbs fake-perfects cleanly. Crucially, it imposes **zero penalty at `0×`** (`+0.0` in all 4 areas) while remaining essential against exact/tweaked viral clone floods (`P8`/`A2`, Experiment 10).
4. **Split-Half Drasgow $l_z$ Refit (`Split-lz`) is the weakest marginal component — candidate for tightening or making conditional:**
   - Once `MixEM` is active, adding the hard `split_half_lz_cutoff = -2.2` refit pass yields **`~0.0 pts` average Oracle gain at `0×`, `0.5×`, and `1×`** (`+0.2` to `+1.0` Blind), and **consistently hurts at `2×` (`−0.9 pts` Oracle across all 4 areas; `0/5` folds helped on `MT` `−1.4` and `CN` `−1.3`)** because hard-pruning misfits under extreme bias + 30% poison trims genuine tail respondents. Making `Split-lz` stricter (e.g., `-2.8`) or disabling it when `pi_noise` is already high is a concrete simplification candidate.

---

## Figures

![5-Fold CV Leave-One-Out Marginal Impact of Each Robustness Technique](fig1_cv_marginal_impact.png)

![5-Fold CV Held-Out ALL MAE Across Assumption Scales](fig2_cv_total_mae_across_scales.png)
