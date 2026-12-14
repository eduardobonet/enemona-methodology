# Recovering ENEM 3PL Item Parameters from Biased, Poisoned Self-Input Answer Sheets

> **Idioma:** English (EN) | [Leia em Português (PT-BR — inclui Guia Descomplicado para o Ensino Médio)](technical_report_pt_br.md)

**Project:** Enemona — Proprietary ENEM IRT Reverse-Engineering Methodology
**Scope:** Empirical study across **five ENEM editions (`2014`, `2015`, `2017`, `2020`, `2021`)**, with **ENEM 2021** held out as a strict out-of-time validation benchmark (zero hyperparameter tuning on 2021).
**Target Audience:** Undergraduate-level statistics, psychometrics, and machine learning readers.

---

## Executive Summary

Every November, millions of Brazilian students take the **ENEM** (*Exame Nacional do Ensino Médio*), graded with the **3-Parameter Logistic (3PL) Item Response Theory (IRT / TRI)** model. Because INEP (*Instituto Nacional de Estudos e Pesquisas Educacionais*) publishes official microdata and item parameters (`NU_PARAM_A/B/C`) 6–18 months after the exam, online score calculators on exam night face a hard statistical problem:

1. **Zero current-year official scores** exist yet.
2. **Severe self-selection bias**: Students who type their answers into an online estimator score **+100 to +250 ENEM points above the national average** (especially in Mathematics, `MT`), leaving the lower tail nearly empty.
3. **Active data poisoning**: Anonymous self-input forms attract fake perfect submissions (`44/44`), random clickers, wrong-booklet mismatches, viral copy-pasted *cursinho* answer keys (exact and lightly tweaked), and wishful-thinking answer edits.

> **Important Note — How to Read "Blind Scale" vs. "Oracle Scale" (and the 2-Year Publication Lag):**
> - **Oracle Scale is NOT a realistic or deployable scenario.** It cheats by feeding the aligner the target year's true official item-difficulty quantiles (`Q08, Q40, Q50, Q85`), which are completely unknown on exam night and only published 1–2 years later. We include Oracle Scale **strictly as a laboratory diagnostic** to isolate how well `M2` recovers item parameters and rejects poison, separate from INEP changing the exam's difficulty from year to year.
> - **Blind Scale is the ONLY realistic exam-night benchmark** — and even here, note an important **2-year publication lag caveat**: because INEP frequently releases official microdata 12–24 months late, on exam night for year $t$ you may **not** yet have year $t-1$'s official parameters and must instead anchor to **$t-2$ and earlier** (a lagged multi-year official bank). Experiment 10 anchors `2021` to `2020` (1-year lag) only because `2020` was the first ENEM edition for which INEP published official `NU_PARAM_A/B/C`. In live deployment on `2022+` exams, averaging multiple lagged official editions ($t-2, t-3, \dots$) avoids relying on $t-1$ and helps smooth single-year spread outliers like `2020 MT`.

### Main Findings (Verified Out-of-Time on ENEM 2021)

- **Exact INEP Scoring Engine Confirmed Across Years**: Using INEP's official 3PL parameters, a **40-node equally spaced endpoint-inclusive quadrature grid on $[-4, 4]$** ($D = 1.0$, $\mathcal{N}(0, 1)$ EAP prior), and **fixed 2009 linear constants** reproduces official ENEM scores to **`0.0250 pt` MAE (`0.0503` max) on 2021** and **`0.0250–0.0251 pt` MAE (`0.0511` max) on 2020** (pure 1-decimal rounding noise) across **all four areas (`MT`, `CN`, `CH`, `LC`)**, once officially abandoned items (`IN_ITEM_ABAN == 1`, including 2021 `CN`/`LC` items whose `TX_GABARITO` still holds an `A–E` letter) are excluded.
- **What `M2` Solves (Relative Item Recovery & Poison Defense)**: Our hardened **M2 pipeline** — combining exact & Hamming-ball near-duplicate capping, an informative prior-year guessing prior $\text{Beta}(40\bar{c}, 40(1-\bar{c}))$, a **3-component Contamination-Mixture 3PL MML-EM**, observed-midpoint **split-half Drasgow $l_z$ filtering**, and **$C^\infty$ piecewise item-bank unwarping** — substantially outperforms naive 3PL MML (`M0`) under severe bias and poisoning. On out-of-time **ENEM 2021 MT** ($N = 10,000$, $+183$ pt bias, Oracle scale):
  - **Fair 4-Way Component Ablation** (`M0 + Unwarp` → `M0 + Dedup + Prior + Unwarp` → `M2 Full`):
    - Mixed 15% poison (`P1`): Oracle ALL MAE drops **`48.6` → `48.3` → `25.5`** (`-22.8 pts` from Mixture EM + $l_z$), with $r(a)$ recovering from **`-0.216` to `+0.357`**.
    - 15% fake perfects (`P2`): **`75.1` → `31.0` (dedup + prior) → `22.1` (`M2 Full`)**.
    - 20% random spam (`P3`): **`51.8` → `50.1` → `20.1` (`M2 Full`)** (`-30.0 pts` from Mixture EM + $l_z$).
    - 15% synthetic wrong-booklet (`P4`): **`48.5` → `46.5` → `20.6` (`M2 Full`)**.
    - 10% exact viral clones (`P8`): **`40.5` → `23.6` (dedup + prior) → `23.4` (`M2 Full`)**.
    - 10% **2–4 bit tweaked cursinho clones (`A2`)**: exact dedup drops `0` rows (`a_r = 0.022`), whereas our pigeonhole **Hamming-ball near-dedup (`max_hamming = 4`, `floor <= 0.15` & `ceiling >= 0.90` exempt)** drops `846` clones (`0.01%` clean SRS FP, `1.03%` clean severe-bias FP) and restores **`b_r: 0.809 → 0.871`, `a_r: 0.022 → 0.399`, Oracle ALL `24.4 → 20.2` (`850+: 44.5 → 32.4`)**.
  - **All Four Areas on 2021 (`S2` Severe Bias + 15% Poison, $N = 10,000$)**: Using exact official 2020 `NU_PARAM_B/C` as the blind prior, `M2` achieves Oracle ALL MAE of **`22.0` (`MT`)**, **`18.9` (`CN`)**, **`9.8` (`CH`)**, and **`14.1` (`LC`)** — and Blind ALL MAE of **`17.9` (`CN`)**, **`16.7` (`CH`)**, and **`16.5` (`LC`)** (vs. `M0 + Unwarp`'s `40.5–47.1`), while `MT` Blind ALL sits at **`41.7`** due to `2020→2021` `MT`'s `-34.7%` spread contraction.
- **What Remains Fundamentally Unsolvable Without External Anchors (Honest Limits)**:
  1. **Irreducible Cross-Year Exam-Assembly Drift**: Between 2020 and 2021, INEP's official item-difficulty median shifted by **`+37.8 pts` in `CN`**, **`-30.9 pts` in `LC`**, **`-15.9 pts` in `CH`**, and **`-11.4 pts` in `MT`** — and `MT`'s spread ($Q_{85} - Q_{15}$) shrank by **`-34.7%`**. Without current-year anchor items, this shift passes directly into blind scores (`36–46 pt` Blind ALL MAE on 2021 `MT`; `49.3 pt` Blind Top-1% MAE on 2021 `CN`).
  2. **Sampling Variance Is NOT Total Uncertainty**: With-replacement resampling ($M = 20, t_{19} = 2.093$, deterministic seeds) shows sampling-only 95% CIs cover true official `NU_NOTA` only **`13.8%–40.9%`** of the time (Blind) and **`32.9%–67.5%`** (Oracle) — and item-difficulty `NU_PARAM_B` only **`25.0%–62.4%`** (Blind) — because systematic bias and cross-year drift dominate once $N \ge 2\text{k}$. Adding a cross-year drift budget ($\sigma_{\text{drift}} = 25$ pts / $0.20$ logits) raises Blind **score** coverage to **`68.9%–91.3%`** and Blind **`b`** coverage to **`75.9%–89.1%`** (still below nominal 95% in an outlier spread-contraction year).
  3. **Genuine Limitations, Unsolved Attacks & Assumption Sensitivity**: Statistical filtering alone cannot defend **partial-form abandoners (`A3`, Oracle ALL `80.2`)**, **real *Amarela*→*Azul* cross-booklet permutations (`A4`, Oracle ALL `74.0`)**, **varied `35–41/44` trolls (`A1`, `b_r = 0.785`)**, **inverted low-scorer selection (`−1×`, `MT b_r = 0.159`)**, **middle-only / bimodal U-shaped sampling (`P6`, Exp 14)**, or **2 wrong provisional keys (`A5`, `b_r = 0.664`)**; incurs an explicit **"no-assumptions insurance premium"** when neither selection bias nor poisoning is present (`+0.6 to +3.0 pts` Oracle ALL vs. `M0_uw`, up to `+8–10 pts` Blind ALL on clean `CH`, and `+15 pts` on clean `MT` `850+` from piecewise unwarping); underpredicts `MT 850+` by `-26 to -37 pts` even under Oracle alignment; and sacrifices genuine `44/44` sheets (`0%` dedup survival under 15% fake-perfect floods). Production deployment **must pair `M2` with lightweight UI/product controls**.

---

## 1. Problem Statement & Operating Conditions

### 1.1 How ENEM Scores Students (3PL IRT in Plain Terms)

In the **3-Parameter Logistic (3PL)** model, each question $j$ has three hidden parameters:

- **Difficulty ($b_j$)**: the proficiency level $\theta$ at which a student has a $(1 + c_j)/2$ chance of answering correctly. Higher $b_j$ means a harder item.
- **Discrimination ($a_j > 0$)**: how sharply the probability rises around $b_j$. Higher $a_j$ separates strong from weak students more cleanly.
- **Pseudo-guessing ($c_j \in [0, 0.5]$)**: the probability that a very low-ability student guesses the right option among 5 choices (typically $0.14\text{–}0.22$).

The probability that student $i$ with latent ability $\theta_i$ answers item $j$ correctly is:

$$P(u_{ij} = 1 \mid \theta_i, a_j, b_j, c_j) = c_j + (1 - c_j) \frac{1}{1 + \exp\big(-D a_j (\theta_i - b_j)\big)}$$

where $D = 1.0$ in INEP's published logistic metric (or $D = 1.7$ in the normal-ogive convention, with $a_{\text{log}} = 1.7 a_{\text{norm}}$).

Unlike raw-count grading, 3PL scoring evaluates **response coherence**: answering easy items right and hard items wrong indicates genuine mastery, whereas missing easy items while hitting hard items looks like lucky guessing and receives a lower **Expected A Posteriori (EAP)** ability estimate $\hat{\theta}_i$, mapped linearly onto INEP's 2009 reference scale:

$$\text{Score}_i = \alpha_{\text{area}} \cdot \hat{\theta}_i + \beta_{\text{area}}$$

### 1.2 Why Exam-Night Calibration Is Hard

On exam night, we have **only** self-submitted binary answer vectors $U \in \{0, 1\}^{N \times J}$ — zero official `NU_NOTA` scores and zero anchor-item parameters. Three pathologies collide simultaneously:

1. **The Scale Indeterminacy Trap**: Multiplying all abilities by $\sigma$ and shifting by $\mu$ while setting $b_j' = \sigma b_j + \mu$ and $a_j' = a_j / \sigma$ yields the **exact same likelihood** for every response pattern. Standard IRT software resolves this by imposing $\theta \sim \mathcal{N}(0, 1)$ on the *calibration sample*. If the calibration sample is actually $\theta \sim \mathcal{N}(+1.5, 0.7^2)$ (`+180–250 pts` above the national mean), standard MML falsely centers the exam on those elite students — making medium items look "easy" and hard items look "average."
2. **Nonlinear Tail Distortion**: Self-selected high-scoring students are **left-truncated** (skewed, not Gaussian). Forcing a symmetric $\mathcal{N}(0, 1)$ latent prior onto a left-truncated sample stretches easy items ($b_j < Q_{40}$) far too negative while compressing medium/hard items — causing linear alignment to mispredict scores below 650 by `-40` to `-100` points.
3. **Adversarial & Accidental Poisoning**: Anonymous score-estimator forms receive (a) **fake perfects** ("what does 45/45 score?"), (b) **random clickers / bots**, (c) **wrong-booklet / skipped-line shifts**, (d) **viral copy-pasted *cursinho* templates** (exact or 2–4 bit tweaked), (e) **wishful-thinking answer flips**, (f) **partial-form abandoners**, and (g) **errors in Sunday-night provisional keys**.

### 1.3 Foreign Languages in *Linguagens e Códigos* (`LC`)

`LC` has **50 positions** in `TX_RESPOSTAS_LC` and `TX_GABARITO_LC`:
- Positions `1–5`: **English** (`TP_LINGUA == 0`)
- Positions `6–10`: **Spanish** (`TP_LINGUA == 1`)
- Positions `11–50`: **40 common Portuguese/Arts/Literature items**

Each student answers 45 items; the unselected 5 foreign-language slots are marked `99999` and treated as **missing by design** (`observed_mask = False`). English and Spanish test-takers are **not** identically distributed — and Spanish shrinks sharply in the top tail (logged in [Experiment 10](../experiments/10_hardened_2021_validation/metrics.json)):

| ENEM Year | English Share | English Mean ± SD | Spanish Share | Spanish Mean ± SD | EN − ES Gap | ES Share at $\ge P_{98}$ |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **2020** (`CO_PROVA=577`) | `50.93%` (`337,715`) | `543.4 ± 72.2` | `49.07%` (`325,388`) | `502.0 ± 71.4` | `+41.45 pts` | **`14.39%`** ($\ge 657.4$) |
| **2021** (`CO_PROVA=889`) | `57.15%` (`321,763`) | `524.6 ± 75.9` | `42.85%` (`241,288`) | `479.5 ± 72.7` | `+45.05 pts` | **`12.77%`** ($\ge 654.7$) |

Because all students share the 40 common items, fitting a **single joint 50-item missing-by-design 3PL model** anchors English and Spanish items onto the **same** $\theta$ scale automatically — even when Spanish drops to `10%` of a biased sample (verified in Section 5.4).

---

## 2. Prior Art & Evolution Across Experiments (Exp 01 → Exp 15)

Prior Brazilian ENEM IRT literature — including Bonet (2015, *PFC UFSC*), Castro (2017, *FGV EMAp*), Travitzki (2017), Gonçalves et al. (2020), and Soares et al. (2024) — established that standard 3PL MML (`mirt` / `ltm` / BILOG-MG) recovers official ENEM scores to **~5–15 pts MAE on unbiased national samples**, with persistent upper-tail error on top-1% students. None of those works solved **responses-only calibration under severe (+150–250 pt) selection bias combined with 15–30% adversarial poisoning**, nor audited true 95% CI coverage on an out-of-time ENEM year.

### Head-to-Head Visual Comparison (11 Years Later): Bonet (2015) vs. Enemona (2026 `M2`, 100% Blind on ENEM 2021)

To benchmark 11 years of methodological evolution honestly on out-of-time **ENEM 2021** (`M = 10` independent `N = 10,000` draws, zero 2021 leakage; [Experiment 12](../experiments/12_2015_vs_2026_comparison/results.md)), we compare **Bonet (2015)** (naive $\mathcal{N}(0, 1)$ 3PL MML + fixed 2012 linear scaling: explicit thesis constants `505+120θ` MT and `495+80θ` LC, with standard `500+100θ` fallback for CN/CH since numeric CN/CH constants were not published in the thesis, all evaluated on matched `N = 10k` draws) against an **intermediate anchored baseline** (`M0 + 2020 Linear Anchor` on Exam Night; `Bonet + 2020 Pop Mean/SD` on SRS) and **both consistent Enemona 2026 `M2` Blind priors** (`2020 Prior` and `3-Ed Bank {2015, 2017, 2020}`):

- **Exam Night (Severe Bias `+107 to +183 pts` + 15% Mixed Poison, `M = 10` Mean ± SD)**: Because naive MML centers the high-score bubble at $\theta = 0$ (`~500 pts`), Bonet (2015) suffers `99.4–190.5 pt` MAE (`MT: 190.5±0.9`, `CN: 112.3±0.6`, `CH: 143.2±0.6`, `LC: 99.4±0.5`). Adding a 2020 linear item-bank anchor alone (`M0 + 2020 Lin`) cuts MAE to `26.4–53.5`, and **`M2`'s robust calibration + unwarping** cuts error another `1.2×–2.9×` further:
  - **`Enemona 2026 (2020 Prior)`** cuts Exam-Night MAE by **`5.2×–7.8×`** consistently across all 4 areas (`MT: 36.7±4.3`, `CN: 17.2±0.3`, `CH: 18.4±1.7`, `LC: 17.1±1.0`). *(Note: `M = 10` mean `36.7±4.3` on `2021 MT S2` reconciles the `M = 20` Exp 10 Part 4 mean `37.4`, `M = 5` Exp 11 mean `36.0±3.7`, and single-seed Exp 10 Part 5 draw `41.7`, which sits `+1.16 SD` from the mean.)*
  - **`Enemona 2026 (3-Ed Bank)`** cuts Exam-Night MAE by **`4.5×–11.0×`** consistently across all 4 areas (`MT: 42.7±5.2`, `CN: 17.8±1.1`, `CH: 14.3±2.3`, `LC: 9.1±0.6`).
- **Clean Unbiased SRS (`M = 10` Mean ± SD — Honest Trade-Offs)**: Simply updating Bonet 2015 with 2020 national mean/SD already removes most 2012→2021 mean drift (`MT: 31.9 → 18.9`, `CH: 23.3 → 14.5`). Single-year `M2 (2020 Prior)` can *lose* to Bonet 2015 on SRS ALL MAE when 2020 was an assembly outlier (`CN: 12.9 vs 11.5`, `LC: 17.0 vs 13.6`), whereas `M2 (3-Ed Bank)` improves SRS ALL MAE across all 4 areas (`MT: 25.1`, `CN: 10.5`, `CH: 12.1`, `LC: 6.6`) while incurring honest SRS Top-1% regressions on `MT` (`58.2` vs `47.0`, due to importing harder 2015/2017 `MT` regimes) and a slight Top-1% cost on `CH` (`17.0` vs `16.1`, or `26.4` under `2020 Prior`).

![Bonet 2015 vs. Enemona 2026 M2 Blind on ENEM 2021](../experiments/12_2015_vs_2026_comparison/fig_2015_vs_2026_comparison.png)

*(Full 4-area SRS vs. Exam-Night signed-error curves, including upper-tail convergence on `2021 LC` SRS vs. near-zero Exam-Night stability, are detailed in [Experiment 12 Section 3](../experiments/12_2015_vs_2026_comparison/results.md) and [`fig_signed_error_srs_vs_biased.png`](../experiments/12_2015_vs_2026_comparison/fig_signed_error_srs_vs_biased.png).)*

### Experimental Progression (How Each Experiment Built the Final Pipeline)

| Exp | Dataset | Core Question / Innovation | Key Quantitative Result & Takeaway |
| :---: | :---: | :--- | :--- |
| **01** | 2017 (all 4) | Pure-Python BLAS Bock–Aitkin 3PL MML (`10k–100k` SRS) | `100k` fits in `4.6–7s`; 2017 `MT` ALL MAE `13.4–14.1 pts` (`14.07` at `100k`; `LC` Median AE `5.00 pts`). |
| **02** | 2017 `MT` | Tail correction: free Skew-Normal MML vs. Quantile Mapping | Free Skew-Normal MML **failed** (non-identifiable, $\hat{\alpha} = -2.29$); baseline Top-1% MAE was **`21.5 pts`**, cut to `6.5 pts` by post-hoc quantile mapping (which requires the official score distribution). |
| **03** | 2014–2020 | Reverse-engineer INEP's exact scoring engine & cross-year stability | **Exact match on 2020**: $D = 1.0$, 40-node $[-4, 4]$, $\mathcal{N}(0, 1)$ EAP + fixed 2009 constants → **`0.0250–0.0251 pt` MAE (`0.0511` max on `MT`)**. |
| **04** | 2020 (all 4) | First Contamination-Mixture 3PL EM under moderate bias + 10–25% poison | Mixture EM cleanly rejected fake perfects & spam; showed naive MML breaks under poisoning (superseded by Exp 10's strict Blind/Oracle separation). |
| **05** | 2020 `MT` | Extreme `+250 / +295 pt` bias + 15% poison | Exposed raw pre-unwarp hard-item Fisher information gain under `+250 pt` bias and demonstrated the limits of linear alignment. |
| **06** | 2020 `MT` | 9 adversarial attacks (`P0–P8`) on `M0` vs. `M1` (linear upper-quantile alignment) | `M1` defended `750–975`, **but exposed a `-40 to -104 pt` extrapolation collapse below `650`** due to left-truncation stretching of easy items. |
| **07** | 2020 `MT` | Introduced **$C^\infty$ piecewise item-bank unwarping (`M2`)** | Rescued `<650` on 2020 `MT` (note: Exp 07's scenario numbering differs from Exp 10): e.g., Clean `+200` (`M1` `84.0` → `M2` `15.7`), 20% Fake-Perfects (`M0` `106.8` → `M2` `16.9`, `900+` `4.7`), 30% Kitchen-Sink (`M0` `35.1` → `M2` `21.7`). |
| **08** | 2020 `MT` | Small-$N$ scaling ($N \in \{1\text{k}, 2\text{k}, 5\text{k}, 10\text{k}\}$) | Showed rapid variance drop from `1k → 2k`; later audit flagged finite-pool overlap & sampling-vs-coverage conflation (fixed in Exp 10). |
| **09** | **2021 (all 4)** | First out-of-time replication (zero tuning on 2021) | Confirmed 2009 constants are **year-invariant (`0.0250` MAE)**; exposed 2021 `IN_ITEM_ABAN == 1` non-`X` gabarito bug in `CN`/`LC` AND spread inflation in single-year calibrated prior banks. |
| **10** | **2021 (all 4)** | **Hardened validation**: fixed code bugs, exact 2020 prior, fair 4-way ablations, 5 adaptive attacks, deterministic with-replacement 95% coverage audit | Complete, leak-free out-of-time verification reported in Sections 4–6 below. |
| **11** | **2020 & 2021 (all 4)** | **Gapped 3-edition historical banks** (`M = 5` seeds; pre-2020 abandoned-item detection + warm-started score-inversion with empirical-density NLL) | `detect_abandoned_items_from_scores` matches `8/8` official 2020–2021 `IN_ITEM_ABAN` and removes `8` pre-2020 non-`'X'` abandoned items. Hardened recovery hits `0.032–0.037 pt` held-out RMSE on 2020 (`a_r ≥ 0.99998`, `b_r = 0.934–0.997`, `c_r = 0.861–0.938`). Gapped 3-edition bank sweeps **4/4 areas on 2020** (`28.3 → 20.4` avg MAE) and cuts `2021 CN/CH/LC` outlier error (`LC S2`: `17.1 → 9.6`; `CN` Top-1%: `47.7 → 24.9 / 18.1`), while exposing `MT`'s multi-year downward difficulty drift. |
| **12** | **2021 (all 4)** | **11-year comparison** (`M = 10` seeds): Bonet (2015) vs. Intermediate Anchored Baselines vs. Enemona 2026 (`2020 Prior` & `3-Ed Bank`) | On Exam Night, `M2` achieves consistent `5.2×–7.8×` (`2020 Prior`) and `4.5×–11.0×` (`3-Ed Bank`) MAE reductions over Bonet (2015), and `1.2×–2.9×` over `M0 + 2020 Linear Anchor`, while transparently disclosing SRS Top-1% trade-offs on `MT`/`CH`. |
| **13** | **2020 & 2021** | **Dominance monotonicity audit** across `4.77M` real ENEM rows | Exhaustive $k = 1$ pair audit verifying strict score monotonicity of INEP's 3PL EAP engine and our `M2` scoring layer. |
| **14** | **2021 (`MT`, `LC`)** | **Selection & contamination assumption sensitivity** (`M = 3` seeds, `24` regimes: `0×`, `0.5×`, `1×`, `2×–4×`, `−1×`, and structural breaks) | `M2` is nearly invariant to `0.5× → 2×+` scaling of SES, poison rate (up to `45%`), and upper-tail sharpness, and thrives on private/public school filters — but degrades under **inverted low-scorer selection (`MT b_r = 0.159`)**, **middle-only truncation (`MT b_r = 0.600`)**, and the **non-monotonic `P50` skewness peak** (`MT` Blind `68.6`), while incurring a small, quantified clean-SRS "insurance premium" when all assumptions are absent. |
| **15** | **2021 (all 4)** | **5-fold disjoint CV leave-one-out ablation** of all 5 robustness techniques across `0×`, `0.5×`, `1×`, `2×` (`80` fold runs) | `MixEM` (`+6.3/+20.9` Oracle at `0.5×/1×`) and `Unwarp` (`+5.6` even at `0×`, `+9.1/+8.7` at `0.5×/1×`) do >90% of the work; `c-Prior` adds `+1.2–4.5` (massive on `LC`); `Dedup` is zero-cost viral-clone insurance (`~0.0` without clones); **`Split-lz` adds `~0.0` at `0×–1×` and hurts at `2×` (`−0.9` Oracle)** once `MixEM` is active. |

---

## 3. Methodology: The Hardened `M2` Pipeline

Our `M2` pipeline transforms raw self-input binary response sheets into INEP-scale item parameters $(\hat{a}_j, \hat{b}_j, \hat{c}_j)$ and student scores **without using any current-year official scores or student demographics**.

### Stage-by-Stage Pipeline Summary

| Stage | Module / Function | Mathematical Role | What Failure Mode It Targets |
| :---: | :--- | :--- | :--- |
| **1. Active Item Filtering** | `filter_dataset_to_active_official_items` | Exclude cancelled (`'X'`) and officially abandoned (`IN_ITEM_ABAN == 1`) items; verify `TX_GABARITO` match; preserve `LC` 50-item `observed_mask`. | Prevents `NaN` corruption on 2021 `CN`/`LC` abandoned items, catches wrong-booklet parameter pairing, and keeps `LC` EN/ES aligned. |
| **2. Exact & Near-Duplicate Capping** | `dedup_cap_responses` + `near_dedup_cap_responses` | Cap exact `(responses, observed_mask)` copies at $\le 5$; hardened preset caps Hamming-$\le 4$ balls at $\le 6$ (library defaults: `max_hamming = 3`, `max_cluster_copies = 5`; exempting `prop <= 0.15` floor and `prop >= 0.90` ceiling). | Neutralizes viral copy-pasted *cursinho* keys (`P8`), exact `44/44` floods (`P2`), and 2–4 bit tweaked clones (`A2`) with `0.01%` SRS / `1.03%` severe-bias clean FP. |
| **3. Informative Prior-Year Guessing Prior** | `PriorConfig(c_alpha=40*c_m, ...)` | On the $D = 1.7$ internal scale: $\log a_j \sim \mathcal{N}(0, 0.45^2)$, $b_j \sim \mathcal{N}(0, 2.5^2)$, $c_j \sim \text{Beta}(40\bar{c}_{\text{prior}}, 40(1-\bar{c}_{\text{prior}}))$. | Stabilizes lower asymptote $c_j$ when almost no low-ability students exist in the calibration sample. |
| **4. 3-Component Contamination-Mixture 3PL EM** | `fit_3pl_mml_robust` | $P(\mathbf{u}_i) = \pi_0 P_{\text{3PL}}(\mathbf{u}_i) + \pi_{\text{noise}} \text{Bern}(p_{\text{noise}})^{J_i} + \pi_{\text{perf}} \text{Bern}(p_{\text{perf}})^{J_i}$ (hardened `M2` preset: `p_perf = 0.975`, `split_half_lz_cutoff = -2.2`; library defaults: `p_perf = 0.995`, `split_half_lz_cutoff = None`; learned $p_{\text{noise}} \in [0.04, 0.42]$). | Softly downweights random clickers, unstructured misaligned sheets, and 0–2 miss fake-perfect trolls during EM sufficient statistics. |
| **5. Observed-Midpoint Split-Half $l_z$ Pass** | `compute_split_half_lz` (`cutoff = -2.2`) | Computes Drasgow (1985) standardized log-likelihood on full, first observed half, and second observed half; refits without severe misfits. | Catches half-shifted answer sheets (skipped line midway through the exam) with balanced 22/23 splits on `LC` EN/ES. |
| **6. $C^\infty$ Piecewise Item-Bank Unwarping** | `piecewise_unwarp_params` | Smooth two-slope map $\phi(b)$ anchored to prior-year official `NU_PARAM_B` quantiles $(Q_{08}, Q_{40}, Q_{50}, Q_{85})$, recentered so $\phi(Q_{50}) = Q_{50,\text{ref}}$ identically, with exact Jacobian $a^* = a_{\log} / \phi'(b)$. | Undoes left-truncation stretching of easy items ($b < Q_{40}$) while preserving upper-tail linearity and monotonicity ($\phi'(b) \ge 0.10$). |
| **7. INEP Production EAP Scoring** | `score_on_inep_scale` | Exact log-space `log_icc_3pl`, 40-node $[-4, 4]$, $D = 1.0$, $\mathcal{N}(0, 1)$ prior, fixed 2009 constants. | Reproduces INEP's scoring engine to `0.0250 pt` MAE without tail-clipping distortion. |

### Why Exact Official Prior Banks Beat Single-Year Calibrated Prior Banks

Earlier experiments (Exp 04–09) pooled 2014–2017 single-year calibrated item difficulties with 2020 official `NU_PARAM_B`. A reproducible audit in [Experiment 10 Part 1](../experiments/10_hardened_2021_validation/metrics.json) (`prior_bank_2020_cal_vs_official`, $N = 15,000$ SRS on 2020) shows why: single-year calibrated $Q_{85}-Q_{15}$ difficulty spreads deviate substantially from INEP's multi-year pre-equated official `NU_PARAM_B` — inflating spread by **`+23.1%` on `CN`** (`1.557` vs `1.266`), **`+26.3%` on `CH`** (`1.609` vs `1.274`), and **`+38.4%` on `LC`** (`2.284` vs `1.650`), while slightly contracting `MT` (`1.614` vs `1.794`, `-10.0%`). Anchoring directly to **exact official `NU_PARAM_B/C`** (published by INEP from 2020 onward) removes this calibration-noise distortion.

---

## 4. Exact Scoring Verification & Cross-Year Drift (ENEM 2021)

Using `filter_dataset_to_active_official_items` (removing items with `IN_ITEM_ABAN == 1` or null/non-finite `NU_PARAM_*`, even when `TX_GABARITO` still shows an `A–E` letter), we verified INEP's exact 2009 scoring formula on `50,000` students per area of **ENEM 2021** ([Experiment 10 Part 1](../experiments/10_hardened_2021_validation/metrics.json)):

| 2021 Area (`CO_PROVA`) | Active / Total Items | 2021 Exact MAE | Max Error | 2020 Official $Q_{50}$ | 2021 Official $Q_{50}$ | 2020→2021 $\Delta Q_{50}$ | 2020→2021 $\Delta(Q_{85}-Q_{15})$ |
| :--- | :---: | ---: | ---: | ---: | ---: | ---: | ---: |
| **MT** (`899`) | `44 / 45` (`1` aban) | **0.0250** | 0.0503 | `+1.868` | `+1.781` | `-11.35 pts` | **`-34.72%`** (`1.794 → 1.171`) |
| **CN** (`909`) | `44 / 45` (`1` aban) | **0.0250** | 0.0501 | `+1.239` | `+1.573` | **`+37.79 pts`** | `+7.56%` (`1.266 → 1.361`) |
| **CH** (`879`) | `45 / 45` (`0` aban) | **0.0250** | 0.0501 | `+1.219` | `+1.078` | `-15.93 pts` | `-7.54%` (`1.274 → 1.178`) |
| **LC** (`889`) | `48 / 50` (`2` aban) | **0.0250** | 0.0502 | `+1.057` | `+0.771` | **`-30.89 pts`** | `-11.28%` (`1.650 → 1.464`) |

> **Critical Insight on Blind Accuracy & Publication Lag**: On `LC`, exact scoring matches `0.0250` on English and `0.0249` on Spanish. The right-most two columns quantify the **irreducible cross-year exam-assembly drift** between two consecutive ENEM editions: `2021 CN` was assembled **`+37.8 pts` harder** than `2020 CN`, `2021 LC` was **`-30.9 pts` easier**, and `2021 MT`'s difficulty spread contracted by **`-34.7%`**. Any responses-only estimator anchored to prior official years must absorb these shifts as blind bias — and in real exam-night operation, INEP's 12–24 month release delay means you often only have **$t-2$ and earlier** (not $t-1$). That is why we always report **Blind Scale** (the only realistic exam-night regime) separately from **Oracle Scale** (an **unrealistic, non-deployable diagnostic ceiling** that peeks at the target year's 4 official quantiles purely to isolate estimator & poison-defense quality).

---

## 5. Out-of-Time ENEM 2021 Results (Fair Ablations, Adaptive Attacks & All 4 Areas)

### 5.1 Fair 4-Way Component Ablation on 2021 `MT` ($N = 10,000$, 20k Held-Out Test)

To isolate what each component genuinely contributes, we evaluate four estimators on identical 2021 `MT` draws:
1. **`M0_linear`**: Standard `fit_3pl_mml` (`Beta(5, 20)` prior, `bounds_b = (-6, 6)`) + linear `robust_align_params`.
2. **`M0_unwarped` (Fair Baseline)**: Standard `fit_3pl_mml` + `piecewise_unwarp_params`.
3. **`M0 + Dedup + Prior + Unwarp` (`M0_d+p`)**: Exact dedup ($\le 5$) + `M2`'s informative `c_mean` prior + standard `fit_3pl_mml` + `piecewise_unwarp_params`. (Differs from `M2_full` by omitting the Contamination-Mixture EM, split-half $l_z$, and `M2`'s wider `bounds_b = (-7.5, 6)`.)
4. **`M2_full`**: Exact dedup + `c_mean` prior + 3-component Contamination-Mixture EM + split-half $l_z$ (`-2.2`) + `piecewise_unwarp_params`.

| Scenario (2021 `MT`, $N = 10\text{k}$) | Genuine Bias | Oracle ALL (`M0_lin` / `M0_uw` / `M0_d+p` / `M2`) | Oracle `850+` (`M0_uw` / `M2`) | Oracle $r(b)$ (`M0_uw` / `M2`) | Oracle $r(a)$ (`M0_uw` / `M2`) | Blind ALL (`M0_lin` / `M0_uw` / `M2`) | Blind `850+` (`M2`) |
| :--- | ---: | :---: | :---: | :---: | :---: | :---: | ---: |
| `S0_SRS` (No-harm) | `-0.2` | `34.3` / **`18.9`** / `19.5` / `21.2` | `22.2` / `22.9` | `0.966` / `0.965` | `0.712` / `0.696` | `85.1` / `25.9` / `23.3` | `19.6` |
| `P0_Clean_Bias` (0% poison) | `+182.5` | `72.7` / `38.0` / `25.7` / **`23.9`** | `31.7` / `31.0` | `0.879` / **`0.913`** | `0.440` / `0.441` | `118.9` / `72.1` / `41.5` | `11.8`* |
| `P1_Mixed_15` (40/35/25) | `+183.1` | **`20.2`**\* / `48.6` / `48.3` / `25.5` | `45.9` / `37.6` | `0.867` / **`0.898`** | `-0.216` / **`0.357`** | `49.1` / `18.7`* / `39.8` | `15.2`* |
| `P2_FakePerf_15` (42–44/44) | `+183.3` | `134.7` / `75.1` / `31.0` / **`22.1`** | `33.1` / **`18.8`** | `0.787` / **`0.909`** | `0.235` / **`0.408`** | `175.8` / `127.7` / `40.6` | `24.5` |
| `P3_Spam_20` (random bots) | `+182.6` | `46.4` / `51.8` / `50.1` / **`20.1`** | **`7.1`** / `17.1` | **`0.941`** / `0.902` | **`0.667`** / `0.427` | `16.9`* / `16.5`* / `36.0` | `26.4` |
| `P4_WrongBook_15` (synth) | `+183.9` | `34.6` / `48.5` / `46.5` / **`20.6`** | **`12.4`** / `26.7` | `0.920` / `0.917` | `0.614` / `0.572` | `23.2`* / `17.2`* / `45.4` | `16.1`* |
| `P5_Wishful_15` (+3–6 flips) | `+182.1` | `82.0` / `37.3` / `27.6` / **`24.4`** | `34.7` / **`18.2`** | `0.877` / **`0.916`** | `0.391` / **`0.430`** | `130.8` / `64.5` / `46.2` | `23.5` |
| `P6_Bimodal` (50/50 U-shape) | `+25.8` | **`15.6`** / `33.5` / `32.6` / `39.4` | `22.2` / `25.7` | `0.971` / `0.970` | `0.710` / `0.674` | `38.7` / `14.0` / `13.2` | `18.6` |
| `P7_HardCliff` (all $\ge 720$) | `+234.6` | `70.2` / `62.0` / `26.0` / **`22.3`** | `74.1` / `75.1` | **`0.840`** / `0.801` | `0.172` / `0.146` | `116.9` / `72.0` / `29.6` | `40.6`* |
| `P8_ViralClone_10` (exact) | `+182.1` | `41.6` / `40.5` / `23.6` / **`23.4`** | `110.3` / `26.6` | `0.672` / **`0.917`** | `-0.144` / **`0.442`** | `42.3` / `41.7` / `38.5` | `15.6`* |

![Fair 4-Way Component Ablation on 2021 MT](../experiments/10_hardened_2021_validation/fig1_2021_mt_fair_ablation.png)

**Honest Reading of the Ablation Table**:
1. **What each component actually contributes**:
   - **Piecewise unwarping (`M0_lin` → `M0_uw`)** eliminates catastrophic lower-tail linear distortion on clean/bias-dominated regimes (`S0_SRS` Oracle `34.3 → 18.9` / Blind `85.1 → 25.9`; `P0` Oracle `72.7 → 38.0` / Blind `118.9 → 72.1`; `P2` Oracle `134.7 → 75.1`; `P5` Oracle `82.0 → 37.3`). Note transparently that `M0_linear` beats `M2` on Oracle ALL in two specific cells: **`P6_Bimodal` (`15.6` vs `39.4`)** (where a symmetric U-shaped sample does not suffer one-sided left-truncation) and **`P1_Mixed_15` (`20.2`* vs `25.5`)** (accidental cancellation: random spam compresses easy-item estimates in the opposite direction of left-truncation stretch, despite `M0_linear`'s collapsed discrimination $r(a) = -0.216$!). On `S0_SRS` Oracle `850+`, unwarping also adds `+15 pt` error relative to `M0_linear` (`22.2` vs `7.2`).
   - **Informative `c_mean` prior + exact dedup (`M0_uw` → `M0_d+p`)**: On `P0_Clean_Bias` (`dedup_dropped = 2`) and `P7_HardCliff` (`dedup_dropped = 5`), **almost zero rows were deduped**, so the large Oracle ALL gains (`38.0 → 25.7` and `62.0 → 26.0`) come **purely from the informative `c_mean` prior**! On `P8_ViralClone_10` (`996` dropped) and `P2_FakePerf_15` (`1,106` dropped), **exact dedup** provides the lion's share (`40.5 → 23.6`, `75.1 → 31.0`).
   - **Contamination-Mixture EM + split-half $l_z$ (`M0_d+p` → `M2`)** delivers an additional **23–30 pt pure Oracle gain** on unstructured poison where dedup and priors cannot help: **`P1` (`48.3 → 25.5`, $r(a): -0.216 \to +0.357$)**, **`P3` (`50.1 → 20.1`)**, **`P4` (`46.5 → 20.6`)**, and **`P2` (`31.0 → 22.1`)** by catching 1–2 miss trolls.
2. ***Symmetric Accounting of Accidental Error Cancellation**: Because `2020 MT` had a `+53%` wider difficulty spread than `2021 MT`, Blind alignment pushes high-score predictions upward by ~`+35 pts` and lower-score predictions downward by ~`-30 pts`. This produces accidental cancellation for **BOTH** models:
   - `M0_uw` looks artificially strong on Blind ALL (`16.5–18.7` on `P1/P3/P4`, despite Oracle ALL `48.5–51.8`) because spam compression cancels spread contraction.
   - Equally, **`M2` looks artificially strong on Blind `850+`** (`11.8–16.1` on `P0/P1/P4/P8`) even though **`M2`'s Oracle `850+` MAE is `26.6–37.6 pts`** (bias `-26.5 to -37.2 pts`, and `-75.1 pts` on `P7`), because 2020's wider spread happens to cancel `M2`'s persistent upper-tail underprediction bias (caused by left-truncated Gaussian MML compressing top-item slopes).
3. **Actual `M2_full` Top-Tail Retention Audit (Post-Dedup + Mixture + $l_z$)**:
   - On clean `P0`: genuine `40–44/44` retain **`97.1%`** effective weight (`98.9%` dedup survival), `42–44/44` retain **`88.8%`**, and exact `44/44` (`n = 7`) retain **`47.2%`** (`71.4%` survival under `max_copies = 5`).
   - Under 15% fake-perfect attacks (`P1` / `P2`): `M2_full` rejects **`94.1%` / `97.4%`** of fake perfects, while genuine `40–44/44` retain **`78.7%` / `69.7%`** weight, genuine `42–44/44` drop to **`53.1%` / `33.7%`**, and genuine exact **`44/44` (`n = 4` / `3`) suffer `0.0%` survival** because `dedup_cap_responses(max_copies = 5)` samples uniformly from the flooded `44/44` bucket.

### 5.2 Realistic Adaptive Adversary Suite on 2021 `MT` ($N = 10,000$, Harmonized `+182 pt` Bias)

All five adaptive attacks run at the **same severe bias** (`gamma = 3.5, center = 90`, genuine bias `+181.3 to +183.0 pts`) as Part 2 ([Experiment 10 Part 3](../experiments/10_hardened_2021_validation/metrics.json)):

- **Clean `near_dedup` False-Positive Audit** (`max_hamming = 4, max_cluster_copies = 6`, with both **`floor <= 0.15`** and **`ceiling >= 0.90`** exempt):
  - `S0_SRS`: **`1 / 10,000` (`0.01%`)** (floor exemption prevents pruning genuine sparse `k <= 6` sheets!).
  - `P0_SevBias (+183 pt)`: **`103 / 10,000` (`1.03%`)**.
  - `P7_HardCliff (>= 720)`: **`244 / 10,000` (`2.44%`)**.

| Adaptive Attack (2021 `MT`, $N = 10\text{k}$, `+182 pt` bias) | Method | Oracle $r(b)$ | Oracle $r(a)$ | Oracle ALL (`850+`) | Blind ALL (`850+`) | Honest Assessment & Required Defense |
| :--- | :--- | :---: | :---: | :---: | :---: | :--- |
| **`A1`: 15% Varied Trolls (`35–41/44`)** | `M0_uw` / `M2` | `0.757` / `0.785` | `0.329` / `0.293` | `33.5` (`42.9`) / **`25.3`** (`44.7`) | `58.9` / `49.5` (`15.0`) | **Partial bypass**: evades dedup & `pi_perf`; degrades `b_r` to `0.785`. Mitigate via "What-If" sandbox + rate limits. |
| **`A2`: 10% Tweaked Clones (`2–4` bit flips)** | `M0_uw` | `0.660` | `0.008` | `34.4` (`51.8`) | `65.3` (`15.6`) | Exact dedup drops **`0`** rows — completely bypassed! |
| **`A2` (same data)** | `M2` (exact only) | `0.809` | `0.022` | `24.4` (`44.5`) | `43.5` (`14.4`) | `a_r` collapses to `0.022` without near-dedup. |
| **`A2` (same data + Near-Dedup)** | **`M2 + Near-Dedup`** | **`0.871`** | **`0.399`** | **`20.2`** (**`32.4`**) | **`36.0`** (`14.1`) | **Defended**: `near_dedup` drops **`846`** clones and restores `a_r` & Oracle ALL/850+! |
| **`A3`: 15% Partial Abandoners (last 15 blank)** | `M0_uw` / `M2` | `0.813` / `0.897` | `0.475` / `0.388` | `68.5` (`31.4`) / `80.2` (`49.2`) | `49.0` / `63.5` (`15.4`) | **Failure mode**: trailing zeros mimic valid misses (`M2` worse than `M0_uw`). Require UI completion check. |
| **`A4`: 15% Real *Amarela*→*Azul* Booklet** | `M0_uw` / `M2` | `0.963` / `0.965` | `0.562` / `0.528` | `73.3` (`5.9`) / `74.0` (`6.4`) | `33.1` / `33.9` (`40.1`) | **Failure mode (invalidates toy `P4`)**: real overlap averages `12.6%` (`3/45` shared keys), structured non-uniformly across items — defeats i.i.d. `Bern(p_noise)` even when clipped to `0.04`! Require booklet cover-phrase check at UI intake. |
| **`A5`: 2 Wrong Provisional Keys** | `M0_uw` / `M2` | `0.668` / `0.664` | `0.438` / `0.412` | `31.9` (`37.9`) / **`25.9`** (`45.1`) | `58.2` / `38.4` (`13.4`) | **Item-level corruption**: 2 inverted keys tank `b_r` (`0.664`), caught trivially via negative point-biserial (`r_pb < 0`) alarm. |

**Known Residual Adaptive Bypasses**: Even with `near_dedup_cap_responses`, a determined adversary can bypass statistical dedup by (1) flipping **5–6 bits** per clone (exceeding `max_hamming = 4`), (2) cloning a ceiling-exempt **`40/44` (`90.9%`)** sheet with 1–2 zero/one swaps (exempt from `near_dedup` and mostly below `p_perf = 0.975`), (3) toggling random blank positions if blanks are encoded as `observed_mask = False` (splitting `observed_mask` hash buckets), or (4) flooding $>40\%$ coordinated spam (exceeding `max_contam_rate = 0.40`). Statistical robustness raises the cost of casual/viral corruption, **not** a substitute for intake authentication and rate limiting.

### 5.3 All Four Areas on Out-of-Time ENEM 2021 ($N = 10,000$, Exact 2020 Prior)

| 2021 Area | Scenario | Genuine Bias | Blind ALL (`M0_uw` / `M2`) | Blind Top-1% (`M2`) | Oracle ALL (`M0_uw` / `M2`) | Oracle Top-1% (`M2`) |
| :---: | :--- | ---: | :---: | ---: | :---: | ---: |
| **MT** | `S0_SRS` (No-harm) | `0.0` | `21.4` / **`19.9`** | `10.5` | `21.8` / `24.4` | `28.6` |
| **MT** | `S1_Mod_10pct` | `+75.2` | `34.6` / `37.3` | `20.1` | `21.5` / **`18.6`** | `18.6` |
| **MT** | `S2_Sev_15pct` | `+183.0` | `18.6`* / `41.7` | `16.4`* | `47.8` / **`22.0`** | `23.1` |
| **CN** | `S0_SRS` (No-harm) | `-0.5` | `12.2` / `13.0` | `39.7` | `9.1` / `10.1` | `6.3` |
| **CN** | `S1_Mod_10pct` | `+54.9` | `15.2` / `15.1` | `37.9` | `11.6` / `13.6` | **`5.9`** |
| **CN** | `S2_Sev_15pct` | `+135.2` | `40.5` / **`17.9`** | `49.3` (year `+37.8`pt) | `40.9` / **`18.9`** | **`15.3`** |
| **CH** | `S0_SRS` (No-harm) | `+1.1` | **`15.3`** / `23.3` | `33.3` | **`7.5`** / `10.5` | `15.1` |
| **CH** | `S1_Mod_10pct` | `+64.9` | **`15.9`** / `26.2` | `29.3` | `11.6` / `12.0` | **`9.9`** |
| **CH** | `S2_Sev_15pct` | `+134.4` | `47.1` / **`16.7`** | `7.0`* | `30.3` / **`9.8`** | **`14.3`** |
| **LC** | `S0_SRS` (No-harm) | `-0.7` | `15.8` / `15.5` | `21.2` | `7.3` / `7.9` | `10.4` |
| **LC** | `S1_Mod_10pct` | `+50.0` | **`9.4`** / `15.5` | `16.7` | `18.1` / **`9.9`** | `14.8` |
| **LC** | `S2_Sev_15pct` | `+107.7` | `40.7` / **`16.5`** | `18.6` | `15.2` / **`14.1`** | **`14.2`** |

![All 4 Areas on 2021](../experiments/10_hardened_2021_validation/fig3_2021_all_4_areas.png)

**Honest Trade-Off on Clean / Moderate Data**: Under severe bias + 15% poison (`S2`), `M2` crushes `M0_uw` across every area (Oracle ALL: `MT 22.0 vs 47.8`, `CN 18.9 vs 40.9`, `CH 9.8 vs 30.3`; Blind ALL on `CN/CH/LC`: `16.5–17.9` vs `40.5–47.1`). **However**, on clean `S0_SRS`, `M2` is slightly worse than `M0_uw` on Oracle ALL across all 4 areas (`+0.6 to +3.0 pts`) — and on **`CH S0/S1`**, `M2` adds **`+8.0 to +10.3 pts` Blind ALL error** (`23.3/26.2` vs `15.3/15.9`) because hard-dropping ~2–3% of genuine respondents via Drasgow $l_z < -2.2$ / split-half $< -2.5$ plus `pi_noise` absorption slightly trims genuine tail variance when poisoning is absent or mild.

### 5.4 `LC` Severe `90/10` English/Spanish Imbalance Stress Test ($N = 2,000$)

Under severe self-selection where **90% of genuine respondents took English (`1,530`) and only 10% took Spanish (`170`)** plus `300` poisoned submissions (`N = 2,000` total), the joint 50-item missing-by-design `M2` model bridges both language tracks cleanly through the 40 common items:
- **English 5 items `b_MAE`**: `0.118` (Blind) / `0.300` (Oracle) → **English Student Score MAE: `13.4 pts` (Blind) / `15.7 pts` (Oracle)**.
- **Spanish 5 items `b_MAE`**: `0.163` (Blind) / `0.117` (Oracle) → **Spanish Student Score MAE: `13.1 pts` (Blind) / `13.6 pts` (Oracle)**.

### 5.5 Gapped 3-Edition Historical Prior Banks (Lag-1 & Lag-4+, `M = 5` Seeds)

Because INEP publishes official microdata 12–24 months late (so year $t-1$ is often unavailable on exam night) and single years can be assembly outliers (`2020 CN` was unusually easy; `2020 LC` unusually hard), [Experiment 11](../experiments/11_sliding_window_prior/results.md) tests equal-weighted **3-edition historical banks** across **`M = 5` independent draws** (full hardened `M2` including `near_dedup_cap_responses`, with strictly leak-free per-prior `c_mean` fitting). **Terminology note:** Because our local archive caches `{2014, 2015, 2017, 2020, 2021}` (missing `2016, 2018, 2019`), these are **gapped 3-edition averages** rather than consecutive 3-year sliding windows (`{15, 17, 20}` has lags `t-1, t-4, t-6`, mean age `3.7` yrs; `{14, 15, 17}` has lags `t-4, t-6, t-7`, mean age `5.7` yrs, zero 2020 data).

For pre-2020 editions lacking official `NU_PARAM_A/B/C` (`2014`, `2015`, `2017`), we first exclude **8 exact zero-effect non-`'X'` abandoned items** via `detect_abandoned_items_from_scores` (validated to `8/8` exact match against official 2020–2021 `IN_ITEM_ABAN == 1`), then recover INEP-scale weights via **warm-started hybrid EAP score-inversion + $J$-normalized empirical-density NLL** (`recover_params_from_official_scores`, Appendix A.11). Validated on a disjoint 30k-train / 20k-held-out split of `2020`, recovery achieves **`0.0317–0.0373 pt` held-out score RMSE** across all 4 areas, `a_r = 0.99998–0.999999`, `b_r = 0.934–0.997`, `c_r = 0.861–0.938`, `c_mae = 0.0171–0.0199`, `q50_err` within `-0.86` to `+3.27 pts` on `MT/CN/CH` (**`-10.47 pts` on `LC`**), and spread error `-0.89%` to `+5.61%` (pre-2020 held-out RMSE is `0.033–0.068 pt` on 8/12 area-years, with residual `0.139–0.200 pt` on `2014 MT`/`2015–2017 CN` and `0.593 pt` on `2015 MT`).

#### Target Year 1: ENEM 2021 (`S2` Severe Bias + 15% Poison, `N = 10,000`, `M = 5` Mean ± SD)

| 2021 Area | `Single 2020` (`t-1`) ALL / Top-1% | `3-Ed Bank {15,17,20}` (`t-1,4,6`) ALL / Top-1% | `Single 2017` (`t-4`) ALL / Top-1% | `3-Ed Bank {14,15,17}` (Lag 4+, zero 2020) ALL / Top-1% | `Oracle` *(Diagnostic Only)* ALL / Top-1% |
| :---: | :---: | :---: | :---: | :---: | :---: |
| **MT** | **`36.0±3.7`** / **`19.0`** | `42.5±4.0` / `59.4` | **`28.2±3.5`** / `62.3` | `47.6±3.8` / `65.7` | `20.7±1.7` / `22.0` |
| **CN** | **`17.5±0.9`** / `47.7` | `18.3±1.2` / **`24.9`** | `29.5±2.0` / **`9.5`** | **`20.6±1.5`** / `18.1` | `17.1±1.2` / `13.7` |
| **CH** | `17.2±0.8` / `8.9` | **`14.9±0.7`** / **`7.2`** | `22.7±1.6` / **`10.5`** | **`19.4±1.2`** / `13.5` | `9.6±0.9` / `11.5` |
| **LC** | `17.1±1.6` / `16.8` | **`9.6±1.2`** / **`12.7`** | `16.2±2.1` / `53.4` | **`13.6±1.6`** / **`27.2`** | `13.2±2.5` / `16.2` |

#### Target Year 2: ENEM 2020 (`S2` Severe Bias + 15% Poison, `N = 10,000`, `M = 5` — 4/4 Clean Sweep)

| 2020 Area | `Single 2017` (`t-3`) ALL / Top-1% | **`3-Ed Bank {14,15,17}` (`t-3,5,6`)** ALL / Top-1% | `Oracle` *(Diagnostic Only)* ALL / Top-1% |
| :---: | :---: | :---: | :---: |
| **MT** | `21.6±1.7` / `40.9` | **`20.2±1.7`** / **`40.8`** | `15.7±0.7` / `11.5` |
| **CN** | `38.9±0.9` / `26.4` | **`26.5±0.8`** / **`15.1`** | `15.9±0.3` / `17.6` |
| **CH** | `28.4±1.7` / `20.9` | **`16.9±2.1`** / **`10.0`** | `14.0±2.0` / `9.9` |
| **LC** | `24.3±1.1` / `57.7` | **`18.1±1.4`** / **`35.7`** | `30.8±2.0`\* / `11.0` |

![Single-Edition vs Gapped 3-Edition Historical Banks on ENEM 2021 and 2020](../experiments/11_sliding_window_prior/fig1_sliding_window_2021_and_2020.png)

**Honest Takeaways & Trade-Offs**:
- **Strong gain on stationary areas (`CN`, `CH`, `LC`) and clean 4/4 sweep on `2020`**: On `2020 S2`, `3-Ed Bank {14,15,17}` beats `Single 2017` on **all 4 areas** (avg ALL MAE `28.3 → 20.4 pts`; Top-1% `36.5 → 25.4 pts`). On `2021`, `3-Ed Bank {15,17,20}` neutralizes single-year `2020` outliers — slashing `CN` Top-1% **`47.7 → 24.9`** (`18.1` with zero 2020 data), `LC` `S2` ALL **`17.1 → 9.6`**, and `CH` `S0/S1` Blind ALL **`21.1/24.4 → 12.2/12.7`** (full `S0/S1` tables in [Exp 11 results](../experiments/11_sliding_window_prior/results.md)). *(Note: on `2020 LC S2`, `Oracle` ALL is `30.8` vs. Blind `18.1` — exposing intrinsic piecewise-unwarping shape bias when target quantiles have a wide lower-to-upper asymmetry.)*
- **Secular drift regression in `2021 MT` (ALL & Top-1% / `850+`)**: The 5-edition trajectory shows INEP steadily made `MT` easier and narrower (`Q50`: `2015 +2.31 → 2017 +2.20 → 2020 +1.87 → 2021 +1.78`; spread `2.56 → 1.17`). Pulling 4–7-year-old `2014–2017` `MT` editions into `2021` therefore **hurts `MT`** — raising `S2` ALL `36.0 → 42.5 / 47.6`, `S2` Top-1% **`19.0 → 59.4 / 65.7`**, `S0_SRS` Top-1% `15.7 → 59.2 / 64.5`, and `850+` MAE across `P0–P4` from **`13.9–25.5` to `48.9–65.3`** (partly because `Single 2020` benefits from accidental spread-cancellation on `2021 MT`, and partly because 2014–2017 represent an obsolete harder `MT` regime). In live production on `2022+` editions with consecutive official banks cached (`t-2, t-3, t-4`), a **recent consecutive or recency-weighted window** is needed to smooth outliers without importing stale multi-year trends.

### 5.6 Sensitivity to Selection & Contamination Assumptions (Wrong Assumptions vs. Zero Assumptions — Experiment 14)

Our Exam-Night benchmark encodes explicit assumptions into the calibration simulator (`γ_θ = 3.5`, `center_pct = 90`, `γ_ses = 0.6`, `poison_rate = 15%`, mix `40/35/25`) and into `M2`'s architecture (left-truncation piecewise unwarping, contamination-mixture EM, dedup, and $l_z$ trimming). [Experiment 14](../experiments/14_selection_assumption_sensitivity/results.md) audits what happens on out-of-time **ENEM 2021 `MT` and `LC`** (`M = 3` seeds, `N = 10,000` calibration, `20,000` held-out test) when those assumptions are **absent (`0×`)**, **half (`0.5×`)**, **double/extreme (`2×–4×`)**, **inverted (`−1×`)**, or **structurally violated**, comparing `M0 Linear (Blind 3-Ed)`, `M2 Full (Blind 3-Ed)`, `M2 Full (Oracle Unwarp)`, and `M2 Linear (Oracle, no unwarp)`.

#### A. When Assumptions Are Not Present at All (`0×` Individually and All-Absent Clean SRS)

| Zero-Assumption Regime (`2021`, `N = 10k`) | What Is Absent | `MT` (`M0` / `M2 Blind 3-Ed` / `M2 Oracle`) | `LC` (`M0` / `M2 Blind 3-Ed` / `M2 Oracle`) | Practical Interpretation |
| :--- | :--- | :---: | :---: | :--- |
| **No Score Selection (`γ_θ = 0`)** *(Exp 14)* | Selection bias (`0×`), 15% poison stays | `111.0` / **`27.9`** / `21.5` (`b_r=0.961`) | `36.3` / **`6.2`** / `6.7` (`b_r=0.972`) | `M2` **improves sharply** over `1×` baseline (`41.6` / `9.1`) while still blocking 15% poison (`M0` collapses). |
| **No SES Boost (`γ_ses = 0`)** *(Exp 14)* | Demographic skew (`0×`) | `50.7` / `43.3` / `23.4` (`b_r=0.894`) | `12.7` / `9.0` / `11.2` (`b_r=0.895`) | Virtually identical to `1×` (`41.6` / `9.1`); SES assumption has negligible effect. |
| **No Poison (`poison = 0%`)** *(Exp 14)* | All fake/spam rows (`0×`), bias stays | `123.3` / **`45.5`** / `24.1` (`b_r=0.890`) | `33.8` / **`9.8`** / `13.2` (`b_r=0.915`) | Small `+0.7 to +3.9 pt` shift vs. `15%` poison (and slightly higher clean-biased `10k` jitter, Section 6); `M0` collapses without spam cancellation. |
| **ALL Assumptions Absent (`S0_SRS`)** *(Exp 10 & 12)* | **Zero bias, zero SES, zero poison** (`0×` everywhere) | Exp 12 `M=10`: `25.1` Blind 3-Ed (Top-1% `58.2`) vs. `Bonet+Pop20` `18.9` (`37.1`) | Exp 12 `M=10`: `6.6` Blind 3-Ed (Top-1% `10.9`) vs. `Bonet+Pop20` `17.6` (`6.2`) | **Modest "robustness insurance premium":** vs. `M0_uw` (Exp 10), `M2` pays `+0.6–3.0 pts` Oracle ALL across all 4 areas (`+8.0 pts` Blind ALL on clean `CH` from $l_z$/`pi_noise` trimming) and `+15 pts` on clean `MT 850+` from piecewise unwarping — in exchange for preventing `100–191 pt` exam-night failures. |

#### B. When Assumptions Are Wrong (`0.5×`, `2×+`, `−1×` Inverted, or Structurally Violated)

| Regime (2021, `M = 3`, `N = 10k`) | `MT` Gen. Bias | `MT`: `M0` / `M2 3-Ed` / `M2 Ora` / `M2 LinOra` (`b_r`) | `LC`: `M0` / `M2 3-Ed` / `M2 Ora` / `M2 LinOra` (`b_r`) | Verdict |
| :--- | ---: | :---: | :---: | :--- |
| **Baseline `1×`** (`γ_θ=3.5, P90, γ_ses=0.6, 15%`) | `+183.2` | `50.9` / `41.6` / `23.3` / `58.1` (`0.902`) | `12.7` / `9.1` / `11.2` / `10.8` (`0.898`) | Reference |
| **Half Slope `0.5×`** (`γ_θ=1.75`) | `+137.6` | `97.1` / `38.1` / **`19.2`** / `52.9` (`0.923`) | `16.7` / **`7.5`** / `8.8` / `10.6` (`0.938`) | **Safe (better)** |
| **Double Slope `2×`** (`γ_θ=7.0`) | `+202.0` | `21.2` / `42.6` / `22.0` / `66.5` (`0.903`) | `24.8` / `14.4` / `15.1` / `16.9` (`0.846`) | **Safe** (mild LC rise) |
| **Half-Extreme Cutoff `P50`** | `+77.6` | `128.4` / **`68.6`** / **`34.8`** / `70.1` (`0.929`) | `33.0` / `13.8` / `16.7` / `29.8` (`0.942`) | **Surprising skewness peak** |
| **2× / 5× Sharper Tail (`P95` / `P98`)** | `+210 / +238` | `24.4/20.1` / `30.6/37.5` / **`20.1/15.6`** (`0.895/0.880`) | `17.4/20.9` / `9.5/10.9` / `10.2/11.9` (`0.892/0.880`) | **Safe (robust)** |
| **SES `0.5× / 2× / 4×`** (`0.3 / 1.2 / 2.4`) | `+180–183` | Blind `45.6 / 43.3 / 39.1`; Ora `21.5 / 21.6 / 20.9` | Blind `9.3 / 9.2 / 9.0`; Ora `12.0 / 11.1 / 11.3` | **Invariant** |
| **Poison `0.5× / 2× / 3×`** (`7.5% / 30% / 45%`) | `+183` | Blind `44.4 / 43.1 / 51.0`; Ora `23.1 / 20.5 / 19.3` | Blind `8.3 / 11.4 / 15.7`; Ora `10.4 / 11.3 / 15.0` | **Robust up to `3×`** |
| **Inverted `−1×`** (`γ_θ=−3.5`, low scorers) | `-117.0` | `176.7` / **`59.4`** / **`36.8`** / `40.0` (**`0.159`**) | `61.7` / `14.8` / `16.6` / `20.4` (`0.665`) | **Breaks `MT` item order** |
| **Middle-Only** (inverted-U, `|z|≤0.7`) | `-10.1` | `156.4` / **`63.6`** / **`35.6`** / `52.1` (**`0.600`**) | `71.0` / `17.9`\* / `21.6` / `36.8` (`0.866`) | **Degrades both tails** |
| **Bimodal U-Shape** (top + bottom) | `+27.8` | `70.8` / `18.9` / `37.6` / **`18.7`** (`0.960`) | `18.5` / `9.1` / `9.7` / `12.7` (`0.946`) | **Unwarp mismatch (`MT`)** |
| **Private / Public Schools Only** | `+70 / -28` | `105/118` / **`26.4/25.2`** / `21.4/22.1` (`0.960/0.945`) | `30.5/46.5` / **`7.1/7.7`** / `10.2/6.6` (`0.929/0.968`) | **Safe (beats `1×`)** |
| **30% Single Poison (`Perf / Spam / Book`)** | `+183` | `157/18/23` / `42.6/38.7/37.0` / `20.9/19.9/24.3` | `97/23/22` / `10.4/7.8/`**`20.0`** / `13.9/10.1/19.8` | **Safe (`LC` book hardest)** |

*\*Sign-cancellation note on `2021 LC` (`Blind 3-Ed < Oracle`):* Across `2021 LC` distorted regimes (e.g., `middle_only` Blind `17.9` vs. Oracle `21.6`, `baseline_1x` `9.1` vs. `11.2`), `M2 Oracle` has an intrinsic negative score bias (`-8.1` to `-20.9 pts`), while the `3-Ed Bank`'s `LC` reference quantiles sit slightly harder than 2021 (`+0.018` to `+0.110` logits across `q08–q85`), adding a uniform `+4.5 pt` upward nudge that partially cancels `M2`'s negative bias (confirmed by `public_only`, where Oracle bias is small at `-2.9 pts`, the `+4.6 pt` shift overshoots zero to `+1.7`, and Oracle beats Blind `6.6` vs. `7.7`).

![Assumption Scaling Sweeps (0x to 2x+)](../experiments/14_selection_assumption_sensitivity/fig1_assumption_scaling.png)

![Structural Violations of Selection and Poison-Mix Assumptions](../experiments/14_selection_assumption_sensitivity/fig2_structural_violations.png)

**Core Operational Takeaways**:
1. **Magnitude errors (`0.5× → 2×+`) are harmless; *shape/direction* violations are what matter**: `M2` barely moves when SES, poison rate (up to `45%`), or upper-tail sharpness are half or double our assumed values, and handles pure school-sector viral adoption (`Private Only` / `Public Only`) even better than the baseline.
2. **Watch the `P50` non-monotonic skewness peak**: A steep selection cut centered near the national median (`P50`, `+78 pt` MT / `+58 pt` LC) produces *worse* error (`MT` Blind `68.6`, Oracle `34.8`) than either an unbiased sample (`P0`) or a sharper upper tail (`P95/P98`) because half-normal truncation maximizes non-Gaussian skewness in the calibration sample.
3. **True structural breaking points**: **Inverted low-scorer selection (`−1×`)** destroys `MT` item-difficulty ordering (`b_r = 0.159`, because low scorers guess near `c ≈ 0.20` on hard Math items where Fisher information vanishes); **Middle-only truncation** starves both tails (`MT b_r = 0.600`); and **Bimodal U-shaped sampling** exposes piecewise unwarping's one-sided left-truncation assumption (`M2 Linear Oracle = 18.7` vs. `M2 Unwarped Oracle = 37.6`). In production, monitoring the calibration sample's raw-score histogram (skewness & bimodality) can immediately flag whether left-truncation unwarping should be dialed back or replaced with linear alignment.

### 5.7 5-Fold Cross-Validated Leave-One-Out Impact of Each Robustness Technique (`0×`, `0.5×`, `1×`, `2×` — Experiment 15)

To quantify what **each individual `M2` robustness component** contributes — and whether any component is redundant or harmful when assumptions are absent (`0×`), half (`0.5×`), baseline (`1×`), or double (`2×`) — [Experiment 15](../experiments/15_robustness_cv_ablation/results.md) partitions all **ENEM 2021** students across all 4 areas (`MT`, `CN`, `CH`, `LC`) into **`K = 5` completely disjoint folds** (`20,000` held-out validation students per fold; `N = 10,000` calibration drawn strictly from the remaining 4 folds; `80` paired fold runs). In each fold, we compute the exact paired Leave-One-Out marginal impact $\Delta\text{MAE}(X) = \text{MAE}(\text{M2 without } X) - \text{MAE}(\text{M2 Full})$ (positive `+` = technique **helps**; negative `−` = **robustness tax**):

| Scale | Eval | `M0 Base` Avg MAE | `M2 Full` Avg MAE | `Δ Dedup` | `Δ c-Prior` | `Δ MixEM` | `Δ Split-lz` | `Δ Unwarp` | Avg Gain (`M0→M2`) |
| :---: | :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| **0×** *(None)* | Oracle | `17.7` | `12.2` | `+0.0` | `+1.2` | `-0.1` | `-0.0` | **`+5.6`** | **`+5.5`** |
| **0.5×** *(Half)* | Oracle | `27.7` | `13.1` | `-0.0` | `+2.6` | **`+6.3`** | `+0.0` | **`+9.1`** | **`+14.6`** |
| **1×** *(Base)* | Oracle | `30.0` | `15.6` | `-0.2` | **`+4.5`** | **`+20.9`** | `-0.0` | **`+8.7`** | **`+14.3`** |
| **2×** *(Double)* | Oracle | `41.3` | `29.3` | `-0.1` | `+0.5` | **`+6.1`** | `-0.9` | **`+5.4`** | **`+11.9`** |
| **0×** *(None)* | Blind 3-Ed | `30.7` | `13.7` | `-0.0` | `+0.4` | `+1.0` | `+0.2` | **`+17.3`** | **`+17.0`** |
| **0.5×** *(Half)* | Blind 3-Ed | `45.3` | `19.0` | `-0.2` | `+2.3` | `+1.9` | `+0.5` | **`+17.8`** | **`+26.4`** |
| **1×** *(Base)* | Blind 3-Ed | `34.5` | `21.1` | `-0.4` | **`+6.6`** | **`+11.6`** | `+1.0` | **`+17.5`** | **`+13.4`** |
| **2×** *(Double)* | Blind 3-Ed | `31.3` | `27.2` | `+0.1` | `+1.8` | **`+5.1`** | `-0.2` | **`+15.5`** | **`+4.1`** |

![5-Fold CV Leave-One-Out Marginal Impact of Each Robustness Technique](../experiments/15_robustness_cv_ablation/fig1_cv_marginal_impact.png)

![5-Fold CV Held-Out ALL MAE Across Assumption Scales](../experiments/15_robustness_cv_ablation/fig2_cv_total_mae_across_scales.png)

**Per-Technique Verdict (5-Fold CV)**:
- **`MixEM` (Contamination-Mixture EM)** and **`Unwarp` ($C^\infty$ Piecewise Unwarping)** do over **90%** of the heavy lifting: `MixEM` costs virtually nothing at `0×` (`-0.1` Oracle) and saves **`+6.3 pts` at `0.5×`** and **`+20.9 pts` at `1×`** (`5/5` folds in every area; `CN/CH/LC` Blind `1×` gains `+28.6 / +30.9 / +9.4`, while `MT` Blind `−22.7` reflects accidental spam-vs-spread cancellation). `Unwarp` helps **even at `0×`** (`+5.6` Oracle / `+17.3` Blind, `5/5` folds in all 4 areas) because 4-knot unwarping captures ENEM's genuine lower-vs-upper quantile asymmetry better than 2-point linear scaling, peaking at `MT +31.9` to `+35.7` Oracle at `0.5×–1×`.
- **`c-Prior` (`Beta(40*c_m)`)** is a strong, zero-harm third pillar: `+1.2` Oracle at `0×`, growing to `+2.6` (`0.5×`) and `+4.5` (`1×`), driven especially by `LC` (`+4.0` to `+11.6`, `5/5` folds at every scale) and `MT 1×` (`+9.7` Oracle / `+22.8` Blind).
- **`Dedup` (Exact + Near-Duplicate Capping)** has **`~0.0 pt`** marginal impact under standard mixed poison (since `MixEM` already absorbs fake-perfects) and **`0.0` penalty at `0×`**, confirming it acts as zero-cost insurance specifically against **viral *cursinho* clone attacks** (`P8`/`A2`, Section 5.2).
- **`Split-lz` (Split-Half Drasgow $l_z < -2.2$ Refit)** is the **weakest marginal component** once `MixEM` is active: `~0.0 pts` Oracle average at `0×–1×`, and **consistently hurts at `2×` (`-0.9 pts` Oracle; `0/5` folds helped on `MT -1.4` and `CN -1.3`)** by pruning genuine tail students under extreme bias. Tightening the cutoff (e.g., `-2.8`) or gating it off when contamination is high is a clear simplification candidate.

---

## 6. Sample-Size Scaling & Honest 95% Confidence Interval Coverage

Reporting **sampling repeatability bands** ($\hat{\theta} \pm t \cdot \text{SD}_{\text{samp}}$) as if they were valid **95% confidence intervals** covering the true official parameters is statistically invalid whenever systematic bias is non-zero. In [Experiment 10 Part 4](../experiments/10_hardened_2021_validation/metrics.json), we ran **$M = 20$ deterministic with-replacement draws** ($t_{19, 0.975} = 2.093$, eliminating finite-pool overlap) across $N \in \{1\text{k}, 2\text{k}, 5\text{k}, 10\text{k}\}$ on 2021 `MT` and audited **true 95% coverage** of official `NU_PARAM_B` and `NU_NOTA` (with Fisher SE scaled by the exact per-item local Jacobian $\phi'(b_j)$):

| Scenario (2021 `MT`, $M=20$) | $N$ | Blind ALL (Oracle) | Blind `b` Samp 95% HW | Blind `b` Cov (Samp / `+Drift`) | Blind Score Samp 95% HW | Blind Score Cov (Samp / `+Drift`) | Oracle Score Cov (Samp) | Emp SD / Fisher SE |
| :--- | ---: | :---: | :---: | :---: | :---: | :---: | :---: | ---: |
| `S1_Mod_10pct` (`+75`pt, 10%) | `1k` | `33.7` (`17.6`) | `±0.297` | `62.4%` / `87.4%` | `±23.2 pt` | `30.3%` / `85.0%` | `67.5%` | `1.10x` |
| `S1_Mod_10pct` | `2k` | `33.3` (`18.2`) | `±0.214` | `52.6%` / `89.1%` | `±17.8 pt` | `23.4%` / `83.2%` | `53.3%` | `1.13x` |
| `S1_Mod_10pct` | `5k` | `32.8` (`18.6`) | `±0.129` | `34.9%` / `87.3%` | `±13.0 pt` | `16.4%` / `82.6%` | `39.1%` | `1.09x` |
| `S1_Mod_10pct` | `10k` | `33.5` (`19.0`) | `±0.109` | `25.0%` / `85.8%` | `±10.7 pt` | `13.8%` / `80.8%` | `32.9%` | `1.27x` |
| `S2_Sev_15pct` (`+183`pt, 15%) | `1k` | `31.0` (`16.8`) | `±0.211` | `49.9%` / `84.7%` | `±23.0 pt` | `36.2%` / `87.3%` | `61.6%` | `0.93x` |
| `S2_Sev_15pct` | `2k` | `28.2` (`18.0`) | `±0.160` | `40.7%` / `84.9%` | `±19.7 pt` | `35.8%` / `89.2%` | `51.7%` | `0.95x` |
| `S2_Sev_15pct` | `5k` | `31.3` (`19.6`) | `±0.157` | `37.7%` / `82.4%` | `±16.4 pt` | `25.5%` / `84.5%` | `46.5%` | `1.28x` |
| `S2_Sev_15pct` | `10k` | `37.4` (`21.5`) | `±0.139` | `30.6%` / `78.5%` | `±14.9 pt` | `18.2%` / `75.2%` | `42.5%` | `1.46x` |
| `S3_Sev_Clean` (`+183`pt, 0%) | `1k` | `26.7` (`18.4`) | `±0.208` | `50.7%` / `84.7%` | `±20.2 pt` | `40.9%` / `91.3%` | `54.6%` | `0.97x` |
| `S3_Sev_Clean` | `2k` | `28.8` (`18.2`) | `±0.170` | `43.2%` / `84.2%` | `±16.7 pt` | `28.9%` / `87.7%` | `47.5%` | `1.05x` |
| `S3_Sev_Clean` | `5k` | `34.1` (`19.6`) | `±0.132` | `32.0%` / `82.8%` | `±17.2 pt` | `22.7%` / `80.3%` | `47.5%` | `1.09x` |
| `S3_Sev_Clean` | `10k` | `42.0` (`24.5`) | `±0.186` | `35.2%` / `75.9%` | `±16.7 pt` | `16.8%` / `68.9%` | `40.1%` | `2.06x` |

![Honest Small-N & 95% Coverage on 2021 MT](../experiments/10_hardened_2021_validation/fig2_2021_mt_small_n_coverage.png)

**Four Practical Takeaways for Operational Deployment**:
1. **Why Error Actually *Worsens* From $N = 2\text{k} \to 10\text{k}$ Under Severe Bias**: Under `S2` and `S3`, Oracle ALL MAE rises monotonically from $N = 2\text{k} \to 10\text{k}$ (**`18.0 → 21.5`** on `S2`, **`18.2 → 24.5`** on `S3`), while Blind ALL rises **`28.2 → 37.4`** (`S2`) and **`28.8 → 42.0`** (`S3`). As $N$ grows, the misspecified $\mathcal{N}(0, 1)$-latent likelihood overwhelms the fixed-strength MAP item priors (`Beta(40c)`, `Normal(0, 2.5)`), pushing estimates further toward the left-truncated optimum and amplifying systematic bias! Operationally, **`N = 2,000–5,000`** is the empirical sweet spot (beyond `5k`, more biased rows do not fix model misspecification).
2. **Post-Unwarp Hard vs. Easy Precision & `S3_Sev_Clean` `10k` Variance Jump**: Although raw Fisher information is higher on hard items under severe bias, `piecewise_unwarp_params` multiplies easy items by $\sigma_{\text{lo}} < \sigma_{\text{hi}}$, shrinking easy-item post-unwarp SD relative to hard items — so in **most cells of Part 4**, post-unwarp hard-item CIs remain wider than easy-item CIs. With the exact per-item local Jacobian $\phi'(b_j)$, empirical resampling SD is **`1.05x–2.06x` wider** than complete-data MAP/Fisher SE for $N \ge 2\text{k}$ (except `0.93x–0.97x` at `1k–2k` where quantile-anchor pinning induces slight negative covariance), matching Louis's missing-information theory. Notably, **`S3_Sev_Clean` at `N = 10k`** exhibits the sharpest ratio (`2.06x`, vs. `1.46x` on 15%-poisoned `S2`): without any low-scoring noise rows stabilizing the lower tail, a clean `+183 pt` sample leaves easy items near-saturated (`>95%` correct), pushing easy $b_j$ toward the `-7.5` boundary and inducing high empirical jitter in the `q08`/`q40` piecewise-unwarping knots that complete-data Fisher SE omits.
3. **Never Display Sampling-Only CIs to Students**: A sampling-only band (`±15–20 pts`) covers true official scores only `13.8%–40.9%` of the time on an out-of-time year. Total-uncertainty intervals must incorporate an explicit cross-year drift + model-bias budget (roughly **`±50–55 pts`** on `MT` when anchored to a single prior year, narrowing modestly as 5+ official post-2020 years are averaged).
4. **Product & UI Controls Are Mandatory Alongside `M2`**:
   - **Offer a "What-If" simulator** so anxious students do not submit duplicate tweaked sheets (`A1`, `P5`).
   - **Verify booklet color via INEP's cover phrase** to eliminate cross-booklet mistakes (`A4`) at intake.
   - **Distinguish blank vs. wrong answers** and reject incomplete forms (`A3`).
   - **Run an `r_pb < 0` provisional-key health check** before calibration to catch Sunday-night *cursinho* key errors (`A5`).

---

## Appendix: Mathematical & Computational Techniques Used

### A.1 Exact Log-Space 3PL ICC (`log_icc_3pl`)

Evaluating $P = c + (1 - c)\sigma(z)$ and then clipping `np.clip(P, 1e-12, 1 - 1e-12)` corrupts $\log(1 - P)$ and analytic gradients whenever $z = D a (\theta - b) > 27.6$. Instead, `src/enemona/irt.py` computes exact log-probabilities using `scipy.special.log_expit`:

$$\log P(\theta) = \operatorname{logaddexp}\!\big(\log c,\; \log(1 - c) + \operatorname{log\_expit}(z)\big), \qquad \log Q(\theta) = \log(1 - c) + \operatorname{log\_expit}(-z)$$

With the $Q = (1-c)\sigma(-z)$ denominator cancelled analytically, the exact log-likelihood derivatives are:

$$\frac{\partial \ell}{\partial z} = r \exp\!\big(\log(1 - c) + \operatorname{log\_expit}(z) + \operatorname{log\_expit}(-z) - \log P\big) - (n - r)\sigma(z)$$

$$\frac{\partial \ell}{\partial c} = r \exp\!\big(\operatorname{log\_expit}(-z) - \log P\big) - \frac{n - r}{1 - c}$$

Verified against finite differences (`scipy.optimize.check_grad`) to relative error $< 10^{-5}$ even at $|z| = 65$.

### A.2 Vectorized Bock–Aitkin MML-EM (`fit_3pl_mml`)

Marginal Maximum Likelihood (Bock & Aitkin, 1981) integrates out latent student ability $\theta_i$ over a fixed discrete quadrature grid $\{\theta_q, w_q\}_{q=1}^{Q}$: in our ENEM configuration, $Q = 40$ **equally spaced endpoint-inclusive nodes** (`np.linspace(-4.0, 4.0, 40)`, step $8/39$) with normalized $\mathcal{N}(0, 1)$ weights (matching INEP's production scoring grid rather than Gauss–Hermite or midpoint nodes). Internal calibration uses $D = 1.7$ (`a_norm`), which is rescaled via $a_{\log} = 1.7 a_{\text{norm}}$ to INEP's $D = 1.0$ metric before alignment and scoring:
- **E-step**: Compute student posterior weights $W_{iq} = P(\theta_q \mid \mathbf{u}_i)$ via two BLAS `dgemm` matrix multiplies (`U_pos @ logP + U_neg @ logQ`), yielding expected item-node counts $r_{jq} = \sum_i u_{ij} m_{ij} W_{iq}$ and $n_{jq} = \sum_i m_{ij} W_{iq}$ (masking unobserved entries via `np.where(obs_mask, ...)` so `NaN`s never propagate).
- **M-step**: Maximize each item's expected complete-data log-posterior independently via bounded `L-BFGS-B` (`bounds_a = (0.05, 5.0)`, `bounds_c = (0.001, 0.50)`, and `bounds_b = (-6.0, 6.0)` in `fit_3pl_mml` vs. `bounds_b = (-7.5, 6.0)` in `fit_3pl_mml_robust` to accommodate left-truncated easy items).

### A.3 EAP Proficiency Scoring & INEP's 2009 Scale

Given calibrated item parameters in INEP's logistic metric ($D = 1.0$), each student's EAP estimate and posterior SD are:

$$\hat{\theta}_i = \sum_{q=1}^{40} \theta_q W_{iq}, \qquad \text{SE}(\hat{\theta}_i) = \sqrt{\sum_{q=1}^{40} \theta_q^2 W_{iq} - \hat{\theta}_i^2}$$

mapped linearly via INEP's fixed 2009 constants (`MT: 129.646*θ + 500.020`, `CN: 113.102*θ + 501.144`, `CH: 112.310*θ + 501.489`, `LC: 108.086*θ + 499.978`).

### A.4 Empirical-Bayes MAP Item Priors (`PriorConfig`)

To prevent boundary collapse under severe bias, `M2` places informative priors on $(a_j, b_j, c_j)$ in the internal $D = 1.7$ metric:
- $\log a_j \sim \mathcal{N}(0, 0.45^2)$ — in raw-$a$ optimization coordinates, the density includes the $-\log a_j$ Jacobian: $\log p(a_j) = -\frac{(\log a_j - m)^2}{2 s^2} - \log a_j + \text{const}$.
- $b_j \sim \mathcal{N}(0, 2.5^2)$.
- $c_j \sim \text{Beta}(40 \bar{c}_{\text{prior}}, 40 (1 - \bar{c}_{\text{prior}}))$, where $\bar{c}_{\text{prior}}$ is the exact mean official guessing parameter from 2020 (`0.1597` MT, `0.1697` CN, `0.1930` CH, `0.1657` LC).

### A.5 Complete-Data MAP/Fisher Standard Errors in $(\log a, b, c)$ Coordinates

In raw-$a$ coordinates, the negative second derivative of the LogNormal log-prior turns negative for $a > \exp(m + 1 - s^2)$ (`a > 2.12` under `PriorConfig.bilog_default()` at $s = 0.50$, and `a > 2.220` under `M2`'s $s = 0.45$), risking an indefinite $3 \times 3$ Hessian. `compute_item_fisher_se` therefore evaluates the Fisher information matrix in **$(\alpha = \log a, b, c)$** coordinates — where the prior curvature $1/s^2 > 0$ is strictly positive everywhere — using exact log-space scaled derivatives $g_\phi = (\partial P / \partial \phi) / \sqrt{PQ}$ and recovers $\text{SE}(a) = a \cdot \text{SE}(\log a)$ via the delta method. (Note: the M-step maximizes the raw-$a$ MAP posterior while the Laplace curvature uses the $\log a$-coordinate Gaussian prior precision; this mild coordinate approximation vanishes at moderate/large $N$.) Because this matrix uses posterior expected counts $n_{jq}$, it is a **complete-data Cramér–Rao lower bound** omitting Louis's missing-information loss and alignment variance.

### A.6 3-Component Contamination-Mixture EM (`fit_3pl_mml_robust`)

Each submission $\mathbf{u}_i$ with $J_i$ observed items and $k_i$ correct answers is modeled as a 3-component mixture:

$$P(\mathbf{u}_i) = \pi_0 P_{\text{3PL}}(\mathbf{u}_i) + \pi_{\text{noise}} p_{\text{noise}}^{k_i}(1 - p_{\text{noise}})^{J_i - k_i} + \pi_{\text{perf}} p_{\text{perf}}^{k_i}(1 - p_{\text{perf}})^{J_i - k_i}$$

with hardened `M2` preset $p_{\text{perf}} = 0.975$ (library default `0.995`) and learned $p_{\text{noise}} \in [0.04, 0.42]$. In the E-step, posterior genuineness $\gamma_{i0} = P(\text{genuine} \mid \mathbf{u}_i)$ weights the 3PL sufficient statistics ($W_{iq}^{\text{rob}} = \gamma_{i0} W_{iq}$). Mixture weights use an asymmetric $\text{Dirichlet}(3.0, 1.5, 1.5)$ smoothing update summing to $1$:

$$\pi_{\text{noise}} = \frac{\sum_i \gamma_{i,\text{noise}} + 0.5}{N + 3.0}, \qquad \pi_{\text{perf}} = \frac{\sum_i \gamma_{i,\text{perf}} + 0.5}{N + 3.0}, \qquad \pi_0 = 1 - \pi_{\text{noise}} - \pi_{\text{perf}} = \frac{\sum_i \gamma_{i0} + 2.0}{N + 3.0}$$

with total contamination capped at $\pi_{\text{noise}} + \pi_{\text{perf}} \le 0.40$.

### A.7 Standardized Log-Likelihood Person-Fit ($l_z$) & Observed-Midpoint Split-Half Check

We use the classical **Drasgow, Levine & Williams (1985)** standardized log-likelihood person-fit index:

$$l_z(\mathbf{u}_i; \hat{\theta}_i) = \frac{\ell_i - \mathbb{E}[\ell_i \mid \hat{\theta}_i]}{\sqrt{\operatorname{Var}(\ell_i \mid \hat{\theta}_i)}}$$

where $\mathbb{E}[\ell_i] = \sum_j [P_j \log P_j + Q_j \log Q_j]$ and $\operatorname{Var}(\ell_i) = \sum_j P_j Q_j [\log(P_j / Q_j)]^2$ summed over observed items (classical Drasgow $l_z$, distinct from Snijders 2001 $l_z^*$, which applies an additional variance correction for estimated $\hat{\theta}_i$). `compute_split_half_lz` splits each student at their **own observed-item midpoint** (ensuring balanced `22/23` halves on `LC` EN/ES); the hardened `M2` preset enables `split_half_lz_cutoff = -2.2` (library default `None`), flagging respondents with $l_{z,\text{full}} < -2.2$ or either half $< -2.5$ before a single refit.

### A.8 Exact & Pigeonhole Hamming-Ball Near-Duplicate Capping

- **Exact capping (`dedup_cap_responses`)**: Hashes both masked response bits and `observed_mask` bits (`np.packbits`), capping identical `(response, mask)` pairs at $\le 5$ copies without colliding distinct `LC` EN/ES tracks.
- **Near-duplicate capping (`near_dedup_cap_responses`)**: Partitions the $J$ items into $B = d + 1$ interleaved blocks (`col % B`, falling back to mask-only grouping when $d \ge J$) and prunes consumed patterns from inverted buckets immediately. By the pigeonhole principle, any two rows within Hamming distance $\le d$ (and identical `observed_mask`) collide in at least one block. Dense Hamming-$\le 4$ balls exceeding `max_cluster_copies = 6` are capped in the hardened `M2` preset (library defaults: `max_hamming = 3`, `max_cluster_copies = 5`), while both near-floor (`prop <= 0.15`) and near-ceiling (`prop >= 0.90`) rows are exempt so genuine low scorers and genuine `41–44/44` students are not over-pruned (`0.01%` clean SRS FP, `1.03%` clean severe-bias FP).

### A.9 Smooth $C^\infty$ Piecewise Item-Bank Unwarping (`piecewise_unwarp_params`)

Given raw biased-sample difficulties $b_{\text{est}}$ with empirical quantiles $(q_{08}, q_{40}, q_{50}, q_{85})$ and prior-year official reference quantiles $(r_{08}, r_{40}, r_{50}, r_{85})$:
1. Upper-tail slope: $\sigma_{\text{hi}} = \max\!\big((r_{85} - r_{40}) / (q_{85} - q_{40}),\; 0.10\big)$, with upper-asymptote pivot $r_{\text{piv}} = r_{50} - \sigma_{\text{hi}}(q_{50} - q_{40})$.
2. Lower-tail slope: $\sigma_{\text{lo}} = \operatorname{clip}\!\big((r_{\text{piv}} - r_{08}) / (q_{40} - q_{08}),\; \max(0.10, 0.15\sigma_{\text{hi}}),\; 1.5\sigma_{\text{hi}}\big)$.
3. Transition width $w = \max(0.20 (q_{85} - q_{40}), 0.15)$, $z(b) = (q_{40} - b) / w$, and exact median recentering $\mu_{\text{hi}} = r_{50} - \sigma_{\text{hi}} q_{50} - (\sigma_{\text{hi}} - \sigma_{\text{lo}}) w \operatorname{softplus}\!\big((q_{40} - q_{50}) / w\big)$ so $\phi(q_{50}) = r_{50}$ identically:

$$\phi(b) = (\sigma_{\text{hi}} b + \mu_{\text{hi}}) + (\sigma_{\text{hi}} - \sigma_{\text{lo}}) w \log(1 + e^{z(b)}), \qquad \phi'(b) = \sigma_{\text{hi}} - (\sigma_{\text{hi}} - \sigma_{\text{lo}})\sigma(z(b)) \ge 0.10$$

Because $\phi'(b) \ge 0.10 > 0$ everywhere, $\phi$ is strictly monotone and $C^\infty$, and item discriminations transform via the exact local Jacobian $a_j^* = a_{j,\log} / \phi'(b_j)$.

### A.10 Empirical Resampling Intervals & Error Decomposition

For $M = 20$ deterministic **with-replacement** draws of size $N$, the sampling repeatability half-width uses the Student-$t$ critical value $t_{19, 0.975} = 2.093$. For any **single target exam year** (such as ENEM 2021), total squared error decomposes as:

$$\text{MSE}_{\text{total}}(N) = \text{Var}_{\text{samp}}(N) + \big(\text{Bias}_{\text{model}}(N) + \text{Drift}_{\text{year}}\big)^2 = \text{Var}_{\text{samp}}(N) + \text{Bias}_{\text{model}}(N)^2 + \text{Drift}_{\text{year}}^2 + 2\,\text{Bias}_{\text{model}}(N)\,\text{Drift}_{\text{year}}$$

Notice three subtle properties verified empirically in Section 6:
1. The cross-term $2\,\text{Bias}_{\text{model}}\,\text{Drift}_{\text{year}}$ only vanishes in expectation across many zero-mean exam years; on a single year (2021 `MT`), a negative cross-term produces the accidental cancellation seen in `M0` Blind ALL and `M2` Blind `850+`.
2. Under severe left-truncation, $\text{Bias}_{\text{model}}(N)$ is **not constant** — it grows with $N$ as the misspecified likelihood overrides the fixed-strength MAP prior — and quantile pinning prevents $\text{Var}_{\text{samp}}(N)$ from strictly following $1/N$.
3. The illustrative `+Drift` interval $1.96\sqrt{\text{SD}_{\text{samp}}^2 + \sigma_{\text{drift}}^2}$ in Section 6 (using an uncalibrated single-year budget $\sigma_{\text{drift}} = 25\text{ pts} / 0.20\text{ logits}$ and normal $1.96$ multiplier) omits $\text{Bias}_{\text{model}}^2$ and is audited on a single out-of-time year (`2021`); multi-year post-2020 official banks (`2020–2025+`) will allow direct empirical calibration of $\sigma_{\text{drift}}$ across years.

### A.11 Pre-2020 Abandoned-Item Detection & Hybrid EAP Score-Inversion (`detect_abandoned_items_from_scores`, `recover_params_from_official_scores`)

For historical ENEM editions prior to 2020 (where official `NU_NOTA` scores exist but INEP did not publish `NU_PARAM_A/B/C` or `IN_ITEM_ABAN`):
1. **Exact zero-effect abandoned-item detection (`detect_abandoned_items_from_scores`)**: Bitpacks `(responses, observed_mask)` into `uint64` keys sorted descending by score (avoiding floor-tie false positives) and scans exact $k = 1$ pairs differing solely on item $j$. Any item with $\max |\Delta \text{NU\_NOTA}| < 0.05$ across $\ge 5$ pairs is excluded before recovery (validated to `8/8` exact match against official 2020–2021 `IN_ITEM_ABAN == 1`; removes `8` non-`'X'` abandoned items across `2014`, `2015`, `2017`).
2. **Hardened hybrid EAP score-inversion (`recover_params_from_official_scores`)**: On INEP's exact $D = 1.0$, 40-node $[-4, 4]$, $\mathcal{N}(0, 1)$ EAP engine (trained on $N = 30{,}000$ students and audited on $20{,}000$ disjoint held-out students), minimizes:

$$\mathcal{L}(\log \mathbf{a}, \mathbf{b}, \operatorname{logit} \mathbf{c}) = \frac{10^4}{2N} \sum_{i=1}^{N} \big(\hat{\theta}_{\text{EAP}}(\mathbf{u}_i) - \theta_i^*\big)^2 - \frac{\lambda_{\text{eff}}}{N} \sum_{i=1}^{N} \log \sum_{q=1}^{40} \hat{w}_q^{\text{emp}}\, P(\mathbf{u}_i \mid \theta_q), \qquad \theta_i^* = \frac{y_i - \beta_{2009}}{\alpha_{2009}}$$

where $\lambda_{\text{eff}} = \lambda / \bar{J}$ ($\lambda = 1.5$, normalized by mean observed item count $\bar{J}$) and $\hat{w}_q^{\text{emp}}$ is a Silverman-bandwidth empirical KDE density estimated from $\theta^*$ on the 40-node grid (preventing $\mathcal{N}(0, 1)$ NLL shrinkage on non-standard populations). Optimization uses bounded `L-BFGS-B` (`a ∈ [0.05, 8.0]`, `b ∈ [-4.0, 6.0]`, `c ∈ [0.0005, 0.49]`, `maxiter = 500`, `ftol = 1e-10`, `gtol = 1e-6`, `maxcor = 30`), warm-started from item point-biserials and lower-tail pass rates, with exact analytic BLAS gradients ($\partial \mathcal{L} / \partial \log L_{iq} = \frac{10^4}{N}(\hat{\theta}_i - \theta_i^*) W_{iq}(\theta_q - \hat{\theta}_i) - \frac{\lambda_{\text{eff}}}{N} W_{iq}^{\text{emp}}$, verified via `scipy.optimize.check_grad` to relative error $< 10^{-5}$). Validated on `2020`, held-out score RMSE reaches `0.0317–0.0373 pt` across all 4 areas (`a_r = 0.99998–0.999999`, `b_r = 0.934–0.997`, `c_r = 0.861–0.938`, `c_mae = 0.017–0.020`, spread error `-0.89%` to `+5.61%`), with honest caveats on `2020 LC` (`q50_err = -10.47 pts` due to EAP shrinkage of $\theta^*$ in the empirical KDE), `2015 MT` (`0.593 pt` held-out RMSE), and `2015–2017 CN` (`0.167–0.200 pt`).
