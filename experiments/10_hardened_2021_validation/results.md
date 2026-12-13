# Experiment 10 — Hardened Out-of-Time ENEM 2021 Validation Suite

**Script**: [`run.py`](run.py) | **Raw metrics**: [`metrics.json`](metrics.json) | **Runtime**: `398.6s` (local CPU, `$0.00`)
**Zero-leakage & determinism**: Fixed `M2` pipeline (zero hyperparameters tuned on 2021; 100% deterministic integer seeds). Blind runs use **only** exact official 2020 `NU_PARAM_B` & `NU_PARAM_C` quantiles. Oracle runs use true 2021 `NU_PARAM_B` quantiles to separate parameter-recovery quality from irreducible cross-year exam-assembly drift.

---

## Part 1: Exact INEP 2009 Scoring (All 4 Areas, 2021), Prior-Bank Audit & LC Audit

Once `IN_ITEM_ABAN == 1` items are excluded (`filter_dataset_to_active_official_items` validates `TX_GABARITO` alignment and strips 2021 `CN`/`LC` abandoned items with non-`'X'` keys and null params), INEP's fixed 2009 constants reproduce **all 4 areas of ENEM 2021 to `0.0250 pt` MAE (`0.0503` max)**:

| Area | `CO_PROVA` | Active / Total Items | 2021 Exact MAE | Max Err | 2020→2021 $\Delta Q_{50}$ (pts) | 2020→2021 $\Delta(Q_{85}-Q_{15})$ | 2020 Calibrated vs. Official Spread |
| --- | ---: | :---: | ---: | ---: | ---: | ---: | :---: |
| **MT** | 899 | 44 / 45 (`1` aban) | **0.0250** | 0.0503 | `-11.35` | **`-34.72%`** | `1.614` vs `1.794` (`-10.0%`) |
| **CN** | 909 | 44 / 45 (`1` aban) | **0.0250** | 0.0501 | **`+37.79`** | `+7.56%` | `1.557` vs `1.266` (`+23.1%`) |
| **CH** | 879 | 45 / 45 (`0` aban) | **0.0250** | 0.0501 | `-15.93` | `-7.54%` | `1.609` vs `1.274` (`+26.3%`) |
| **LC** | 889 | 48 / 50 (`2` aban) | **0.0250** | 0.0502 | **`-30.89`** | `-11.28%` | `2.284` vs `1.650` (`+38.4%`) |

- **LC Foreign-Language Demographics (Logged)**:
  - **2020**: EN `50.93%` (`543.4 ± 72.2`), ES `49.07%` (`502.0 ± 71.4`), EN−ES = `+41.45 pts`, ES share at $\ge P_{98}$ (`657.4`) = `14.39%`.
  - **2021**: EN `57.15%` (`524.6 ± 75.9`), ES `42.85%` (`479.5 ± 72.7`), EN−ES = `+45.05 pts`, ES share at $\ge P_{98}$ (`654.7`) = `12.77%`. Exact scoring: EN `0.0250`, ES `0.0249`.

---

## Part 2: Fair 4-Way Component Ablation on 2021 MT ($N = 10,000$)

Comparing `M0_linear`, fair `M0_unwarped`, `M0_dedup_prior_unwarped` (same dedup + `c_mean` prior + unwarp as `M2`, isolating **Mixture EM + split-half $l_z$**), and `M2_full`:

| Scenario | Bias | Oracle ALL (`M0_uw` / `M0_d+p` / `M2`) | Oracle `850+` (`M0_uw` / `M2`) | Oracle `b_r` (`M0_uw` / `M2`) | Oracle `a_r` (`M0_uw` / `M2`) | Blind ALL (`M0_lin` / `M0_uw` / `M2`) | Blind `850+` (`M2`) |
| --- | ---: | :---: | :---: | :---: | :---: | :---: | ---: |
| `S0_SRS` | `-0.2` | **`18.9`** / `19.5` / `21.2` | `22.2` / `22.9` | `0.966` / `0.965` | `0.712` / `0.696` | `85.1` / `25.9` / `23.3` | `19.6` |
| `P0_Clean_Bias` | `+182.5` | `38.0` / `25.7` / **`23.9`** | `31.7` / `31.0` | `0.879` / `0.913` | `0.440` / `0.441` | `118.9` / `72.1` / `41.5` | `11.8`* |
| `P1_Mixed_15` | `+183.1` | `48.6` / `48.3` / **`25.5`** | `45.9` / `37.6` | `0.867` / `0.898` | `-0.216` / `0.357` | `49.1` / `18.7`* / `39.8` | `15.2`* |
| `P2_FakePerf_15` | `+183.3` | `75.1` / `31.0` / **`22.1`** | `33.1` / **`18.8`** | `0.787` / `0.909` | `0.235` / `0.408` | `175.8` / `127.7` / `40.6` | `24.5` |
| `P3_Spam_20` | `+182.6` | `51.8` / `50.1` / **`20.1`** | **`7.1`** / `17.1` | `0.941` / `0.902` | `0.667` / `0.427` | `16.9`* / `16.5`* / `36.0` | `26.4` |
| `P4_WrongBook_15` | `+183.9` | `48.5` / `46.5` / **`20.6`** | **`12.4`** / `26.7` | `0.920` / `0.917` | `0.614` / `0.572` | `23.2`* / `17.2`* / `45.4` | `16.1`* |
| `P5_Wishful_15` | `+182.1` | `37.3` / `27.6` / **`24.4`** | `34.7` / **`18.2`** | `0.877` / `0.916` | `0.391` / `0.430` | `130.8` / `64.5` / `46.2` | `23.5` |
| `P6_Bimodal` | `+25.8` | `33.5` / **`32.6`** / `39.4` | `22.2` / `25.7` | `0.971` / `0.970` | `0.710` / `0.674` | `38.7` / `14.0` / `13.2` | `18.6` |
| `P7_HardCliff` | `+234.6` | `62.0` / `26.0` / **`22.3`** | `74.1` / `75.1` | `0.840` / `0.801` | `0.172` / `0.146` | `116.9` / `72.0` / `29.6` | `40.6`* |
| `P8_ViralClone_10` | `+182.1` | `40.5` / `23.6` / **`23.4`** | `110.3` / `26.6` | `0.672` / `0.917` | `-0.144` / `0.442` | `42.3` / `41.7` / `38.5` | `15.6`* |

*\*Accidental error cancellation* with 2020→2021 `MT`'s `-34.7%` spread contraction affects BOTH `M0_uw` Blind ALL (`P1/P3/P4`) AND `M2` Blind `850+` (`P0/P1/P4/P7/P8`).
- **Actual `M2_full` Top-Tail Retention (Post-Dedup + Mixture + $l_z$)**:
  - `P0_Clean_Bias`: `40–44/44` effective weight **`97.1%`** (`98.9%` dedup survival), `42–44/44` **`88.8%`**, `44/44` (`n=7`) **`47.2%`** (`71.4%` survival).
  - `P1_Mixed_15`: fake-perfects rejected **`94.1%`**; genuine `40–44/44` **`78.7%`**, `42–44/44` **`53.1%`**, `44/44` (`n=4`) **`0.0%`** (swamped in exact-dedup `44/44` bucket).
  - `P2_FakePerf_15`: fake-perfects rejected **`97.4%`**; genuine `40–44/44` **`69.7%`**, `42–44/44` **`33.7%`**, `44/44` (`n=3`) **`0.0%`**.

---

## Part 3: Realistic Adaptive Adversaries on 2021 MT ($N = 10,000$, Harmonized `+182 pt` Bias)

- **Clean `near_dedup` FP audit (`floor <= 0.15` & `ceiling >= 0.90` exempt)**:
  - `S0_SRS`: **`1 / 10,000` (`0.01%`)**; `P0_SevBias`: **`103 / 10,000` (`1.03%`)**; `P7_HardCliff`: **`244 / 10,000` (`2.44%`)**.
- **`A2_Tweaked_Clones_2_4bit`**: Exact dedup drops `0` (`M2` `a_r = 0.022`, Oracle ALL `24.4`, `850+ = 44.5`). Adding `near_dedup_cap_responses(max_hamming=4, max_cluster_copies=6)` drops **`846`** clones and restores **`b_r = 0.871`, `a_r = 0.399`, Oracle ALL `20.2` (`850+ = 32.4`), Blind ALL `36.0`**.
- **`A1_Varied_Trolls_35_41`**: `b_r = 0.785`, Oracle ALL `25.3` (`850+ = 44.7`).
- **`A3_Partial_Abandon_Last15`**: Failure mode — Oracle ALL `80.2` (`M0_uw = 68.5`).
- **`A4_Real_Amarela_In_Azul_15`** (`hit = 0.1255`): Real booklet overlap averages `12.6%` (`3/45` matching keys) with structured item-correlated hits; `M2` achieves `b_r = 0.965`, Oracle `850+ = 6.4`, but collapses on `<600` (Oracle ALL `74.0` vs `M0_uw = 73.3`) even with `p_noise` clip lowered to `0.04` — confirming UI booklet validation is mandatory.
- **`A5_Wrong_Provisional_Key_2`**: `b_r = 0.664`, Oracle ALL `25.9`, Blind ALL `38.4`.

---

## Part 4: Honest 95% CI Coverage Audit (With-Replacement, $M = 20, t_{19} = 2.093$, Deterministic Seeds)

| Scenario | $N$ | Blind ALL (Oracle) | Blind `b` Samp HW | Blind `b` True Cov (Samp / `+Drift`) | Blind Score Samp HW | Blind Score Cov (Samp / `+Drift`) | Oracle Score Cov (Samp) | SD / Fisher SE (Local Jac.) |
| --- | ---: | :---: | :---: | :---: | :---: | :---: | :---: | ---: |
| `S1_Mod_10pct` | 1k | `33.7` (`17.6`) | `±0.297` | `62.4%` / `87.4%` | `±23.2 pt` | `30.3%` / `85.0%` | `67.5%` | `1.10x` |
| `S1_Mod_10pct` | 2k | `33.3` (`18.2`) | `±0.214` | `52.6%` / `89.1%` | `±17.8 pt` | `23.4%` / `83.2%` | `53.3%` | `1.13x` |
| `S1_Mod_10pct` | 5k | `32.8` (`18.6`) | `±0.129` | `34.9%` / `87.3%` | `±13.0 pt` | `16.4%` / `82.6%` | `39.1%` | `1.09x` |
| `S1_Mod_10pct` | 10k | `33.5` (`19.0`) | `±0.109` | `25.0%` / `85.8%` | `±10.7 pt` | `13.8%` / `80.8%` | `32.9%` | `1.27x` |
| `S2_Sev_15pct` | 1k | `31.0` (`16.8`) | `±0.211` | `49.9%` / `84.7%` | `±23.0 pt` | `36.2%` / `87.3%` | `61.6%` | `0.93x` |
| `S2_Sev_15pct` | 2k | `28.2` (`18.0`) | `±0.160` | `40.7%` / `84.9%` | `±19.7 pt` | `35.8%` / `89.2%` | `51.7%` | `0.95x` |
| `S2_Sev_15pct` | 5k | `31.3` (`19.6`) | `±0.157` | `37.7%` / `82.4%` | `±16.4 pt` | `25.5%` / `84.5%` | `46.5%` | `1.28x` |
| `S2_Sev_15pct` | 10k | `37.4` (`21.5`) | `±0.139` | `30.6%` / `78.5%` | `±14.9 pt` | `18.2%` / `75.2%` | `42.5%` | `1.46x` |
| `S3_Sev_Clean` | 1k | `26.7` (`18.4`) | `±0.208` | `50.7%` / `84.7%` | `±20.2 pt` | `40.9%` / `91.3%` | `54.6%` | `0.97x` |
| `S3_Sev_Clean` | 2k | `28.8` (`18.2`) | `±0.170` | `43.2%` / `84.2%` | `±16.7 pt` | `28.9%` / `87.7%` | `47.5%` | `1.05x` |
| `S3_Sev_Clean` | 5k | `34.1` (`19.6`) | `±0.132` | `32.0%` / `82.8%` | `±17.2 pt` | `22.7%` / `80.3%` | `47.5%` | `1.09x` |
| `S3_Sev_Clean` | 10k | `42.0` (`24.5`) | `±0.186` | `35.2%` / `75.9%` | `±16.7 pt` | `16.8%` / `68.9%` | `40.1%` | `2.06x` |

---

## Part 5: All 4 Areas on 2021 (Exact 2020 Prior vs. Oracle) & LC 90/10 Stress Test

| Area | Scenario | Bias | Blind ALL (`M0_uw` / `M2`) | Blind Top-1% (`M2`) | Oracle ALL (`M0_uw` / `M2`) | Oracle Top-1% (`M2`) |
| --- | --- | ---: | :---: | ---: | :---: | ---: |
| **MT** | `S2_Sev_15pct` | `+183.0` | `18.6`* / `41.7` | `16.4`* | `47.8` / **`22.0`** | `23.1` |
| **CN** | `S2_Sev_15pct` | `+135.2` | `40.5` / **`17.9`** | `49.3` (year `+37.8`pt) | `40.9` / **`18.9`** | **`15.3`** |
| **CH** | `S2_Sev_15pct` | `+134.4` | `47.1` / **`16.7`** | `7.0`* | `30.3` / **`9.8`** | **`14.3`** |
| **LC** | `S2_Sev_15pct` | `+107.7` | `40.7` / **`16.5`** | `18.6` | `15.2` / **`14.1`** | **`14.2`** |

- **`LC` 90/10 EN/ES Severe Imbalance at $N = 2,000$ (`170` genuine ES)**: EN score MAE `13.4` (Blind) / `15.7` (Oracle); ES score MAE `13.1` (Blind) / `13.6` (Oracle).

![Fair 4-Way Component Ablation on 2021 MT](fig1_2021_mt_fair_ablation.png)
![Honest Small-N & 95% Coverage on 2021 MT](fig2_2021_mt_small_n_coverage.png)
![All 4 Areas on 2021](fig3_2021_all_4_areas.png)
