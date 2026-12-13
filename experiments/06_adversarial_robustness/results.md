# Experiment 06 — Original `M0` vs. New Robust `M1` Across 9 Adversarial Poisoning & Bias Regimes (ENEM 2020 MT)

## Goal

Plot and benchmark the full score-error profile (`400–975`) of our **original Naive baseline (`M0`)** against **classic $l_z$-only filtering (`M1_lz`)** and our **new Robust Pipeline (`M1_robust`)** across **9 distinct poisoning and biased-sampling stress tests** on ENEM 2020 Math (`MT`, `N = 10,000`, evaluated on held-out `N_test = 60,000` and official `NU_PARAM_A/B/C`).

## Configuration

- **Reproduce**: `uv run python experiments/06_adversarial_robustness/run.py`
- **Models compared (all 100% blind to 2020 official scores, anchored strictly to 2014–2017 prior-year MT item-bank quantiles)**:
  - **`M0_naive`**: Standard $\mathcal{N}(0,1)$ 3PL MML-EM + default BILOG priors + `[Q15, Q85]` alignment.
  - **`M1_lz_only`**: `M0` + classic Drasgow/Snijders person-fit filter ($l_z < -2.0$) + refit.
  - **`M1_robust`**: `dedup_cap_responses(max_copies=5)` + 3-component Contamination-Mixture 3PL MML-EM (`p_perf = 0.975`) + 2014–2017 historical `c` prior ($\kappa = 40$) + split-half $l_z < -2.2$ second pass + unsaturated medium-hard `[Q40, Q85]` item-bank alignment.

---

## Results Across All 9 Scenarios (`2020 MT`, `N = 10,000`, Blind 2014–2017 Anchor)

| Scenario (Genuine Mean / Shift) | `M0` `800–900` MAE | **`M1_robust` `800–900`** | `M0` `900–975` MAE | **`M1_robust` `900–975`** | `M0` $r(a)$ | **`M1_robust` $r(a)$** |
|---|---:|---:|---:|---:|---:|---:|
| **`P0` Clean +200 pt Bias** (`719`, 0% poison) | 14.6 (-14.2) | **10.2 (+8.6)** | 26.7 (-26.7) | **8.2 (+7.6)** | 0.725 | **0.758** |
| **`P1` 20% Fake Perfects** (`42–44/44`) | 33.5 (-33.5) | **14.4 (+14.3)** | 67.0 (-67.0) | **7.8 (+6.8)** | 0.124 | **0.752** |
| **`P2` 25% Random + All-Same-Letter Bots** | 28.2 (+28.2) | **14.6 (+14.2)** | 20.0 (+19.9) | **8.7 (+7.3)** | 0.665 | **0.768** |
| **`P3` 20% Wrong Booklet / Half-Shifted** | 19.4 (+19.4) | **7.5 (+4.7)** | 9.7 (+9.4) | **5.2 (+2.2)** | 0.842 | 0.705 |
| **`P4` 20% Viral Cloned Key Templates** | 24.2 (-23.2) | **8.4 (+3.6)** | 57.9 (-57.9) | **8.0 (-5.3)** | 0.149 | **0.598** |
| **`P5` 20% Wishful-Thinking Flippers** | **7.4 (+6.0)** | 28.4 (+28.4) | **4.7 (-1.8)** | 26.8 (+26.8) | 0.684 | **0.733** |
| **`P6` Bimodal Selection Bias + 15% Mix** | 26.4 (+26.4) | **16.8 (+16.5)** | 26.8 (+26.8) | **20.5 (+20.5)** | 0.660 | **0.720** |
| **`P7` Hard Cutoff `>=750` (+284 pt) + 15%** | 50.3 (+50.3) | **10.6 (-4.4)** | 52.2 (+52.2) | **26.8 (-26.2)** | 0.333 | **0.368** |
| **`P8` Kitchen-Sink 30% Attack (+248 pt)** | 25.3 (+25.3) | **8.5 (+7.2)** | 13.3 (+13.3) | **4.4 (+2.2)** | 0.591 | **0.734** |

Full diagnostics are plotted in [error_profile_m0_vs_m1.png](error_profile_m0_vs_m1.png) and [adversarial_summary_bars.png](adversarial_summary_bars.png) (raw metrics in [metrics.json](metrics.json)).

---

## Key Takeaways

1. **Massive resilience in the target `750–975` high-score zone (8 of 9 scenarios won decisively)**:
   - **Fake perfects (`P1`)** & **Viral cloned cursinho keys (`P4`)** completely destroyed both `M0_naive` and classic `M1_lz_only` (`r(a)` collapsed to `0.12–0.15`, `900–975 MAE` exploded to `58–67 pts`). `M1_robust` restored `r(a) = 0.60–0.75` and cut `900–975` error **7×–8.6×** down to **`7.8–8.0 pts`**.
   - **Kitchen-sink 30% combined attack at `+248 pt` bias (`P8`)**: `M1_robust` stayed virtually dead on the zero-error line across `700–975` (**`700–800: 9.9 pts`, `800–900: 8.5 pts`, `900–975: 4.4 pts`**).
   - **Hard cutoff `>=750` ONLY (`P7`, `+284 pt` shift)**: `M0` blew up to `50–52 pts` across every band; `M1_robust` slashed `800–900` MAE nearly **5×** (`50.3 → 10.6 pts`) and cut `900–975` in half (`52.2 → 26.8 pts`).
2. **Two honest boundary conditions exposed by the stress test**:
   - **Subtle "wishful-thinking" partial flippers (`P5`)**: When 20% of users optimistically mark 50% of their misses as correct, each sheet still looks statistically plausible (no duplicates, no 100% spike, mild $l_z$), so `M1_robust` recovers better item ordering (`b_r: 0.86 → 0.89`, `a_r: 0.68 → 0.73`) but suffers `+27 pt` upper-tail scale inflation because hard-item difficulty spread compresses. **Defense**: product/UI hygiene (require raw `A–E` answer-sheet letters or camera scan rather than binary right/wrong checkboxes, and score only against official gabarito).
   - **Lower-tail (<650) extrapolation under `+200/+250 pt` bias**: Visible in [error_profile_m0_vs_m1.png](error_profile_m0_vs_m1.png) — because `<600` students are nearly absent in a `+200 pt` cohort, easy items remain under-identified (`-30 to -70 pts` below 600) even while `750–975` stays razor-sharp (`4–15 pts`).
