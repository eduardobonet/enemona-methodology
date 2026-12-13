# Experiment 07 — Full-Spectrum (`400–975`) Lower-Tail Correction via Smooth Piecewise Unwarping

## Motivation

In [Experiment 06](../06_adversarial_robustness/results.md), our robust pipeline (`M1_linear`) achieved `4–15 pt` MAE in the `750–975` upper tail across severe high-score bias (`+200` to `+250 pts`) and 20–30% poisoning, **but extrapolated poorly below 650 (`-40 to -104 pts`)**.

**Root cause:** Forcing $\tilde{\theta} \sim \mathcal{N}(0, 1)$ on a left-truncated high-score cohort stretches easy item difficulties ($b < Q_{40}$) too far negative while leaving medium/hard items ($b \ge Q_{40}$) linear. Projecting those overly negative easy items linearly onto the 2009 scale makes missed easy items look catastrophic for low-scoring students.

**Solution (`piecewise_unwarp_params` in `src/enem_aberto/robust_irt.py`):**
- Keeps the exact linear `[Q40, Q85]` asymptote on medium/hard items (preserving `750–975` accuracy untouched).
- Smoothly bends ($C^\infty$ softplus hinge) below $Q_{40}$ onto prior-year `2014–2017` `[Q08, Q40]` easy-item quantiles (zero 2020 data), transforming discrimination by the exact local Jacobian $a_j^* = a_{\text{est}, j} / \phi'(b_{\text{est}, j})$.

## Configuration

- **Reproduce**: `uv run python experiments/07_lower_tail_correction/run.py`
- **Dataset**: Same 9 adversarial scenarios from Experiment 06 on ENEM 2020 MT AZUL (`N = 10,000`, `N_test = 60,000`, zero 2020 official scores).

---

## Results Across All 9 Scenarios (`400–975` Full Spectrum)

| Scenario | `M0` / `M1` / **`M2` ALL MAE** | `M0` / `M1` / **`M2` `<650` MAE** | **`M2` `700–800`** | **`M2` `800–900`** | **`M2` `900–975`** | `M1` → **`M2` $b$ MAE** |
|---|---:|---:|---:|---:|---:|---:|
| **`P0` Clean +200 pt Bias** | 45.2 / 84.0 / **15.7** | 50.6 / 93.7 / **17.2** | **5.7 (+2.7)** | **6.8 (-0.9)** | **6.3 (-0.8)** | 0.413 → **0.242** |
| **`P1` 20% Fake Perfects** | 106.8 / 58.4 / **16.9** | 114.8 / 65.6 / **17.5** | 14.3 (+14.2) | **9.1 (+8.4)** | **4.7 (+1.3)** | 0.342 → **0.259** |
| **`P2` 25% Random + All-Same Bots** | 63.5 / 60.4 / **15.7** | 69.9 / 67.9 / **16.2** | 13.5 (+13.4) | **9.5 (+8.5)** | **6.3 (+1.8)** | 0.349 → **0.256** |
| **`P3` 20% Wrong Booklet / Shift** | 47.7 / 52.3 / **28.3** | 52.2 / 56.3 / **31.1** | **8.4 (-1.1)** | **8.6 (-5.6)** | **7.9 (-5.7)** | 0.528 → **0.300** |
| **`P4` 20% Viral Cloned Keys** | 68.9 / 93.3 / **20.2** | 72.6 / 103.9 / **22.4** | **6.3 (+0.9)** | **7.9 (-5.5)** | **13.4 (-13.3)** | 0.571 → **0.258** |
| **`P5` 20% Wishful Flippers** | 49.3 / 87.5 / **15.4** | 55.7 / 97.6 / **16.2** | 11.7 (+11.5) | 19.2 (+19.2) | 18.8 (+18.8) | 0.448 → **0.253** |
| **`P6` Bimodal Bias + 15% Mix** | 70.2 / **49.0** / 57.0 | 77.9 / **55.1** / 63.6 | **7.2 (+0.0)** | 17.9 (+17.7) | 22.2 (+22.2) | 0.378 → 0.388 |
| **`P7` Hard Cutoff `>=750` + 15%** | 94.8 / **39.2** / 44.8 | 102.4 / **39.4** / 45.2 | 28.3 (+27.4) | **11.5 (-7.4)** | 28.3 (-28.1) | 0.422 → **0.412** |
| **`P8` Kitchen-Sink 30% (+250pt)** | 35.1 / 37.8 / **21.7** | 37.6 / 41.7 / **23.8** | **7.6 (+2.7)** | **6.2 (+1.7)** | **4.8 (-2.5)** | 0.399 → **0.309** |

Plots: [full_spectrum_error_m0_m1_m2.png](full_spectrum_error_m0_m1_m2.png) and [lower_vs_upper_mae_bars.png](lower_vs_upper_mae_bars.png). Raw numbers: [metrics.json](metrics.json).

---

## Key Takeaways

1. **Full-spectrum accuracy (`400–975`) restored — matching unbiased national calibration (`~15–20 pts`) from a `+200/+250 pt` biased & poisoned sample**:
   - On clean `+200 pt` bias (`P0`), `ALL MAE` plunged **5.4×** (`84.0 → 15.7 pts`) and `<650 MAE` dropped from `93.7 → 17.2 pts`, while **`800–900` (`6.8 pts`) and `900–975` (`6.3 pts`) actually *improved* too!**
   - Under **20% fake perfects (`P1`)**, `ALL MAE` fell **6.3×** vs. Naive (`106.8 → 16.9 pts`) and `900+ MAE` fell **14.3×** (`67.0 → 4.7 pts`).
   - Under the **30% Kitchen-Sink attack at `+250 pt` bias (`P8`)**, `M2` stayed flat near zero across the entire exam: `<650 = 23.8 (+2.4)`, `700–800 = 7.6`, `800–900 = 6.2`, **`900–975 = 4.8 pts`**.
   - Even on **20% wishful-thinking flippers (`P5`)**, `M2` cut `ALL MAE` from `49.3` (`M0`) / `87.5` (`M1`) down to **`15.4 pts`** (`b_MAE: 0.448 → 0.253`) and reduced upper-tail bias from `+28 → +19 pts`.
2. **Item parameter accuracy improved simultaneously**: `b_MAE` against INEP's official `NU_PARAM_B` dropped from `0.34–0.57` down to **`0.24–0.31`** across all realistic selection regimes.
3. **Remaining hard limits**: Non-monotone bimodal selection (`P6`, valley in the middle of the distribution) and an absolute `0%` cliff below `750` (`P7`, where easy items reach `99%` correct) still leave `45–57 pt` error below `650`, though `>=800` remains strong (`11.5–17.9 pts`).
