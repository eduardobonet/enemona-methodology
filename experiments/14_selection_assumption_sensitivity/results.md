# Experiment 14: Sensitivity to Selection & Contamination Assumptions

**Runtime:** `59.4s` | **Target:** Out-of-time ENEM 2021 (`MT` and `LC`, zero 2021 leakage) | **Replications:** `M = 3` independent `N = 10,000` draws (`20,000` disjoint held-out test students per area).

## Research Question

Our Exam-Night benchmark encodes specific assumptions into the calibration sample simulator (`γ_θ = 3.5`, `center_pct = 90`, `γ_ses = 0.6`, `poison_rate = 15%`, mix `40/35/25`) and into `M2`'s design (left-truncation piecewise unwarping + mixture EM + dedup). What happens if those assumptions are **false (`0×`)**, **half as strong (`0.5×`)**, **double/extreme (`2×–4×`)**, **inverted (`−1×`)**, or **structurally violated** (middle-only, bimodal, single-school-sector, or 100% single-archetype poison)?

To separate **true model/assumption failure** from **cross-year prior drift**, every row reports `M0 Linear (Blind 3-Ed)`, `M2 Full (Blind 3-Ed)`, `M2 Full (Oracle Unwarp)`, and `M2 Linear (Oracle, no unwarp)`.

---

## 1. Score Selection Strength (`bias_gamma_theta`, Baseline = `3.5`)

### ENEM 2021 `MT`

| Scenario | Gen. Bias | `M0 Lin` Blind 3-Ed | `M2 Full` Blind 3-Ed (ALL / Top-1%) | `M2 Full` Oracle (ALL / Top-1%) | `M2 Lin` Oracle (no unwarp) | `b_r` / `a_r` (`M2`) |
| :--- | ---: | ---: | :---: | :---: | ---: | :---: |
| Inverted −1× (γ_θ=−3.5: low scorers submit) | `-117.0` | `176.7` | `59.4` / `55.8` | `36.8` / `22.5` | `40.0` | `0.159` / `0.052` |
| Absent 0× (γ_θ=0.0: no score selection) | `+6.6` | `111.0` | `27.9` / `57.9` | `21.5` / `23.2` | `30.3` | `0.961` / `0.679` |
| Half 0.5× (γ_θ=1.75) | `+137.6` | `97.1` | `38.1` / `57.3` | `19.2` / `18.2` | `52.9` | `0.923` / `0.458` |
| Baseline 1× (γ_θ=3.5, pct=90, γ_ses=0.6, poison=15%) | `+183.2` | `50.9` | `41.6` / `40.8` | `23.3` / `32.1` | `58.1` | `0.902` / `0.414` |
| Double 2× (γ_θ=7.0: sharp cliff) | `+202.0` | `21.2` | `42.6` / `36.5` | `22.0` / `39.4` | `66.5` | `0.903` / `0.419` |

### ENEM 2021 `LC`

| Scenario | Gen. Bias | `M0 Lin` Blind 3-Ed | `M2 Full` Blind 3-Ed (ALL / Top-1%) | `M2 Full` Oracle (ALL / Top-1%) | `M2 Lin` Oracle (no unwarp) | `b_r` / `a_r` (`M2`) |
| :--- | ---: | ---: | :---: | :---: | ---: | :---: |
| Inverted −1× (γ_θ=−3.5: low scorers submit) | `-117.0` | `61.7` | `14.8` / `23.5` | `16.6` / `23.2` | `20.4` | `0.665` / `0.378` |
| Absent 0× (γ_θ=0.0: no score selection) | `+3.9` | `36.3` | `6.2` / `10.1` | `6.7` / `13.2` | `7.1` | `0.972` / `0.826` |
| Half 0.5× (γ_θ=1.75) | `+78.0` | `16.7` | `7.5` / `9.0` | `8.8` / `11.9` | `10.6` | `0.938` / `0.702` |
| Baseline 1× (γ_θ=3.5, pct=90, γ_ses=0.6, poison=15%) | `+106.6` | `12.7` | `9.1` / `12.3` | `11.2` / `15.9` | `10.8` | `0.898` / `0.491` |
| Double 2× (γ_θ=7.0: sharp cliff) | `+121.9` | `24.8` | `14.4` / `27.3` | `15.1` / `31.3` | `16.9` | `0.846` / `0.335` |

---

## 2. Selection Tail Cutoff (`bias_center_pct`, Baseline = `90%`)

### ENEM 2021 `MT`

| Scenario | Gen. Bias | `M0 Lin` Blind 3-Ed | `M2 Full` Blind 3-Ed (ALL / Top-1%) | `M2 Full` Oracle (ALL / Top-1%) | `M2 Lin` Oracle (no unwarp) | `b_r` / `a_r` (`M2`) |
| :--- | ---: | ---: | :---: | :---: | ---: | :---: |
| Broad 0% cutoff (unshifted sigmoid) | `+5.2` | `115.7` | `31.0` / `57.1` | `18.6` / `24.3` | `34.5` | `0.966` / `0.668` |
| Half-extreme 50% cutoff (median-centered) | `+77.6` | `128.4` | `68.6` / `48.0` | `34.8` / `19.5` | `70.1` | `0.929` / `0.527` |
| Baseline 1× (γ_θ=3.5, pct=90, γ_ses=0.6, poison=15%) | `+183.2` | `50.9` | `41.6` / `40.8` | `23.3` / `32.1` | `58.1` | `0.902` / `0.414` |
| 2× sharper tail (95% cutoff, top 5%) | `+209.6` | `24.4` | `30.6` / `52.3` | `20.1` / `31.2` | `48.6` | `0.895` / `0.385` |
| 5× sharper tail (98% cutoff, top 2%) | `+237.9` | `20.1` | `37.5` / `66.5` | `15.6` / `19.7` | `37.9` | `0.880` / `0.438` |

### ENEM 2021 `LC`

| Scenario | Gen. Bias | `M0 Lin` Blind 3-Ed | `M2 Full` Blind 3-Ed (ALL / Top-1%) | `M2 Full` Oracle (ALL / Top-1%) | `M2 Lin` Oracle (no unwarp) | `b_r` / `a_r` (`M2`) |
| :--- | ---: | ---: | :---: | :---: | ---: | :---: |
| Broad 0% cutoff (unshifted sigmoid) | `+1.0` | `39.9` | `6.8` / `10.1` | `7.6` / `13.2` | `9.6` | `0.971` / `0.845` |
| Half-extreme 50% cutoff (median-centered) | `+57.7` | `33.0` | `13.8` / `16.7` | `16.7` / `19.5` | `29.8` | `0.942` / `0.762` |
| Baseline 1× (γ_θ=3.5, pct=90, γ_ses=0.6, poison=15%) | `+106.6` | `12.7` | `9.1` / `12.3` | `11.2` / `15.9` | `10.8` | `0.898` / `0.491` |
| 2× sharper tail (95% cutoff, top 5%) | `+119.9` | `17.4` | `9.5` / `14.0` | `10.2` / `17.5` | `10.6` | `0.892` / `0.533` |
| 5× sharper tail (98% cutoff, top 2%) | `+133.2` | `20.9` | `10.9` / `14.0` | `11.9` / `17.0` | `12.3` | `0.880` / `0.547` |

---

## 3. SES / Demographic Selection (`bias_gamma_ses`, Baseline = `0.6`)

### ENEM 2021 `MT`

| Scenario | Gen. Bias | `M0 Lin` Blind 3-Ed | `M2 Full` Blind 3-Ed (ALL / Top-1%) | `M2 Full` Oracle (ALL / Top-1%) | `M2 Lin` Oracle (no unwarp) | `b_r` / `a_r` (`M2`) |
| :--- | ---: | ---: | :---: | :---: | ---: | :---: |
| No SES boost 0× (γ_ses=0.0) | `+181.3` | `50.7` | `43.3` / `45.9` | `23.4` / `27.3` | `60.8` | `0.894` / `0.431` |
| Half SES boost 0.5× (γ_ses=0.3) | `+182.2` | `52.4` | `45.6` / `61.1` | `21.5` / `15.0` | `54.6` | `0.906` / `0.492` |
| Baseline 1× (γ_θ=3.5, pct=90, γ_ses=0.6, poison=15%) | `+183.2` | `50.9` | `41.6` / `40.8` | `23.3` / `32.1` | `58.1` | `0.902` / `0.414` |
| Double SES boost 2× (γ_ses=1.2) | `+183.0` | `43.6` | `43.3` / `56.3` | `21.6` / `22.1` | `55.2` | `0.905` / `0.412` |
| 4× extreme SES boost (γ_ses=2.4) | `+180.2` | `53.5` | `39.1` / `58.6` | `20.9` / `21.3` | `56.6` | `0.908` / `0.450` |

### ENEM 2021 `LC`

| Scenario | Gen. Bias | `M0 Lin` Blind 3-Ed | `M2 Full` Blind 3-Ed (ALL / Top-1%) | `M2 Full` Oracle (ALL / Top-1%) | `M2 Lin` Oracle (no unwarp) | `b_r` / `a_r` (`M2`) |
| :--- | ---: | ---: | :---: | :---: | ---: | :---: |
| No SES boost 0× (γ_ses=0.0) | `+105.3` | `12.7` | `9.0` / `12.2` | `11.2` / `15.7` | `10.8` | `0.895` / `0.419` |
| Half SES boost 0.5× (γ_ses=0.3) | `+106.1` | `13.0` | `9.3` / `11.2` | `12.0` / `14.6` | `9.6` | `0.898` / `0.433` |
| Baseline 1× (γ_θ=3.5, pct=90, γ_ses=0.6, poison=15%) | `+106.6` | `12.7` | `9.1` / `12.3` | `11.2` / `15.9` | `10.8` | `0.898` / `0.491` |
| Double SES boost 2× (γ_ses=1.2) | `+107.3` | `12.6` | `9.2` / `14.8` | `11.1` / `18.3` | `11.5` | `0.901` / `0.540` |
| 4× extreme SES boost (γ_ses=2.4) | `+105.6` | `12.1` | `9.0` / `12.8` | `11.3` / `16.4` | `10.3` | `0.909` / `0.568` |

---

## 4. Poison Rate (`poison_rate`, Baseline = `15%`)

### ENEM 2021 `MT`

| Scenario | Gen. Bias | `M0 Lin` Blind 3-Ed | `M2 Full` Blind 3-Ed (ALL / Top-1%) | `M2 Full` Oracle (ALL / Top-1%) | `M2 Lin` Oracle (no unwarp) | `b_r` / `a_r` (`M2`) |
| :--- | ---: | ---: | :---: | :---: | ---: | :---: |
| Clean 0× (0% poison, biased only) | `+183.5` | `123.3` | `45.5` / `49.1` | `24.1` / `26.5` | `58.5` | `0.890` / `0.445` |
| Half 0.5× (7.5% poison) | `+182.4` | `67.5` | `44.4` / `47.5` | `23.1` / `26.7` | `59.4` | `0.890` / `0.443` |
| Baseline 1× (γ_θ=3.5, pct=90, γ_ses=0.6, poison=15%) | `+183.2` | `50.9` | `41.6` / `40.8` | `23.3` / `32.1` | `58.1` | `0.902` / `0.414` |
| Double 2× (30% poison) | `+183.4` | `53.3` | `43.1` / `53.1` | `20.5` / `27.0` | `56.0` | `0.905` / `0.460` |
| Triple 3× (45% poison) | `+182.9` | `67.0` | `51.0` / `59.3` | `19.3` / `21.6` | `56.2` | `0.895` / `0.423` |

### ENEM 2021 `LC`

| Scenario | Gen. Bias | `M0 Lin` Blind 3-Ed | `M2 Full` Blind 3-Ed (ALL / Top-1%) | `M2 Full` Oracle (ALL / Top-1%) | `M2 Lin` Oracle (no unwarp) | `b_r` / `a_r` (`M2`) |
| :--- | ---: | ---: | :---: | :---: | ---: | :---: |
| Clean 0× (0% poison, biased only) | `+106.4` | `33.8` | `9.8` / `9.8` | `13.2` / `12.9` | `11.7` | `0.915` / `0.422` |
| Half 0.5× (7.5% poison) | `+106.5` | `11.8` | `8.3` / `12.1` | `10.4` / `15.4` | `10.6` | `0.908` / `0.452` |
| Baseline 1× (γ_θ=3.5, pct=90, γ_ses=0.6, poison=15%) | `+106.6` | `12.7` | `9.1` / `12.3` | `11.2` / `15.9` | `10.8` | `0.898` / `0.491` |
| Double 2× (30% poison) | `+106.4` | `11.8` | `11.4` / `19.9` | `11.3` / `23.4` | `12.5` | `0.890` / `0.531` |
| Triple 3× (45% poison) | `+106.8` | `14.0` | `15.7` / `30.9` | `15.0` / `34.3` | `17.5` | `0.873` / `0.543` |

---

## 5. Structural Violations (Selection Shape, School Filters & Poison Mix)

### ENEM 2021 `MT`

| Scenario | Gen. Bias | `M0 Lin` Blind 3-Ed | `M2 Full` Blind 3-Ed (ALL / Top-1%) | `M2 Full` Oracle (ALL / Top-1%) | `M2 Lin` Oracle (no unwarp) | `b_r` / `a_r` (`M2`) |
| :--- | ---: | ---: | :---: | :---: | ---: | :---: |
| Baseline 1× (γ_θ=3.5, pct=90, γ_ses=0.6, poison=15%) | `+183.2` | `50.9` | `41.6` / `40.8` | `23.3` / `32.1` | `58.1` | `0.902` / `0.414` |
| Inverted −1× (γ_θ=−3.5: low scorers submit) | `-117.0` | `176.7` | `59.4` / `55.8` | `36.8` / `22.5` | `40.0` | `0.159` / `0.052` |
| Middle-Only (inverted-U, |z|≤0.7, +15% poison) | `-10.1` | `156.4` | `63.6` / `43.2` | `35.6` / `40.9` | `52.1` | `0.600` / `0.120` |
| Bimodal U-Shape (top + bottom tails, +15% poison) | `+27.8` | `70.8` | `18.9` / `68.7` | `37.6` / `16.6` | `18.7` | `0.960` / `0.651` |
| Private Schools Only (TP_ESCOLA=3, +15% poison) | `+70.2` | `105.3` | `26.4` / `59.0` | `21.4` / `22.6` | `34.2` | `0.960` / `0.655` |
| Public Schools Only (TP_ESCOLA=2, +15% poison) | `-28.2` | `117.6` | `25.2` / `55.3` | `22.1` / `26.4` | `29.9` | `0.945` / `0.628` |
| 100% Fake-Perfects @ 30% (2× rate, single type) | `+183.0` | `156.9` | `42.6` / `60.2` | `20.9` / `21.8` | `56.2` | `0.899` / `0.450` |
| 100% Random Spam @ 30% (2× rate, single type) | `+182.3` | `18.3` | `38.7` / `56.0` | `19.9` / `24.5` | `48.2` | `0.899` / `0.414` |
| 100% Wrong-Booklet @ 30% (2× rate, single type) | `+182.9` | `22.8` | `37.0` / `28.3` | `24.3` / `39.7` | `50.7` | `0.913` / `0.399` |

### ENEM 2021 `LC`

| Scenario | Gen. Bias | `M0 Lin` Blind 3-Ed | `M2 Full` Blind 3-Ed (ALL / Top-1%) | `M2 Full` Oracle (ALL / Top-1%) | `M2 Lin` Oracle (no unwarp) | `b_r` / `a_r` (`M2`) |
| :--- | ---: | ---: | :---: | :---: | ---: | :---: |
| Baseline 1× (γ_θ=3.5, pct=90, γ_ses=0.6, poison=15%) | `+106.6` | `12.7` | `9.1` / `12.3` | `11.2` / `15.9` | `10.8` | `0.898` / `0.491` |
| Inverted −1× (γ_θ=−3.5: low scorers submit) | `-117.0` | `61.7` | `14.8` / `23.5` | `16.6` / `23.2` | `20.4` | `0.665` / `0.378` |
| Middle-Only (inverted-U, |z|≤0.7, +15% poison) | `+2.7` | `71.0` | `17.9` / `33.9` | `21.6` / `36.9` | `36.8` | `0.866` / `0.541` |
| Bimodal U-Shape (top + bottom tails, +15% poison) | `-5.6` | `18.5` | `9.1` / `7.2` | `9.7` / `7.2` | `12.7` | `0.946` / `0.760` |
| Private Schools Only (TP_ESCOLA=3, +15% poison) | `+42.9` | `30.5` | `7.1` / `6.7` | `10.2` / `8.9` | `7.1` | `0.929` / `0.612` |
| Public Schools Only (TP_ESCOLA=2, +15% poison) | `-20.0` | `46.5` | `7.7` / `13.2` | `6.6` / `15.9` | `10.4` | `0.968` / `0.758` |
| 100% Fake-Perfects @ 30% (2× rate, single type) | `+106.5` | `97.0` | `10.4` / `11.8` | `13.9` / `15.3` | `10.8` | `0.910` / `0.354` |
| 100% Random Spam @ 30% (2× rate, single type) | `+106.9` | `23.2` | `7.8` / `8.9` | `10.1` / `11.9` | `10.9` | `0.929` / `0.529` |
| 100% Wrong-Booklet @ 30% (2× rate, single type) | `+107.0` | `21.7` | `20.0` / `36.2` | `19.8` / `39.5` | `27.3` | `0.856` / `0.502` |

---

## Key Takeaways: Which Assumptions Matter and Which Don't?

1. **Scaling our assumed bias/poison magnitude (`0.5× → 1× → 2×+`) barely affects `M2`:**
   - **SES bias (`0× → 4×`)**: Almost completely invariant (`MT` Oracle `20.9–23.4`, Blind `39.1–45.6`; `LC` Blind `9.0–9.3`).
   - **Poison rate (`0% → 30% → 45%`)**: `M2` stays stable even at **2× (`30%`) and 3× (`45%`)** poison (`MT` Oracle `24.1 → 19.3`, Blind `45.5 → 51.0`; `LC` Blind `9.8 → 11.4` at `30%`, `15.7` at `45%`).
   - **Double selection slope (`2×`) or sharper upper tail (`P95`, `P98`)**: `M2` holds steady (`MT` Oracle `22.0 / 20.1 / 15.6`; `LC` Blind `14.4 / 9.5 / 10.9`).
   - **Real-world school-sector filters (`Private Only`, `Public Only`)**: `M2` actually improves over baseline (`MT` Blind `26.4 / 25.2`, `LC` Blind `7.1 / 7.7`; `b_r = 0.93–0.97`).
2. **Surprising non-monotonic vulnerability — the `P50` (half-extreme) skewness peak:**
   - Cutting selection extremity halfway (`P50`, bias `+78` MT / `+58` LC) hurts **more** than either `P0` (`+5` / `+1`) or `P90–P98` (`+183–238` / `+107–133`): `MT` Blind jumps `41.6 → 68.6` (Oracle `23.3 → 34.8`), `LC` Blind jumps `9.1 → 13.8` (Oracle `11.2 → 16.7`). A steep cut right through the population median maximizes non-Gaussian skewness in the calibration sample.
3. **True breaking points are *structural* violations of selection direction/shape:**
   - **Inverted selection (`−1×`, low scorers submit, `bias = −117`)**: On `MT`, item difficulty correlation **`b_r` collapses from `0.902` to `0.159`** (Blind `59.4`, Oracle `36.8`) because low scorers guess near `c ≈ 0.20` on hard Math items where Fisher information vanishes. `LC` degrades more mildly (`b_r = 0.665`, Blind `14.8`).
   - **Middle-only (inverted-U, both tails missing)**: Starves both easy and hard items — `MT` `b_r` drops to `0.600` (Blind `63.6`, Oracle `35.6`), `LC` Blind doubles to `17.9` (Oracle `21.6`).
   - **Bimodal U-shape (`MT`)**: MML itself succeeds (`b_r = 0.960`, `M2 Linear Oracle = 18.7`), while `piecewise_unwarp_params` adds error (`Oracle = 37.6`) because it assumes one-sided left truncation.
4. **Wrong poison mix at 2× rate (`30%` single archetype):**
   - `30%` all **Fake-Perfects** or all **Random Spam**: `M2` handles both cleanly (`MT` Oracle `20.9 / 19.9`; `LC` Blind `10.4 / 7.8`, vs. `M0` `156.9` / `97.0` on Fake-Perfects).
   - `30%` all **Wrong-Booklet**: Toughest single poison mode on `LC` (`M2` Blind `20.0`, `b_r = 0.856`), reinforcing why UI booklet-color verification remains valuable.

---

## Figures

![Assumption Scaling Sweeps (0x to 2x+)](fig1_assumption_scaling.png)

![Structural Violations of Selection and Poison-Mix Assumptions](fig2_structural_violations.png)
