# Recovering ENEM 3PL Item Parameters from Biased, Poisoned Self-Input Answer Sheets

> **Idioma:** English (EN) | [Leia em Português (PT-BR — inclui Guia Descomplicado para o Ensino Médio)](technical_report_pt_br.md)

**Project:** Enem Aberto — Open-Source ENEM IRT Reverse-Engineering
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
  3. **Genuine Limitations & Unsolved Attacks**: Statistical filtering alone cannot defend **partial-form abandoners (`A3`, Oracle ALL `80.2`)**, **real *Amarela*→*Azul* cross-booklet permutations (`A4`, Oracle ALL `74.0`)**, **varied `35–41/44` trolls (`A1`, `b_r = 0.785`)**, **bimodal U-shaped sampling (`P6`)**, or **2 wrong provisional keys (`A5`, `b_r = 0.664`)**; incurs a `+1 to +10 pt` cost on clean/moderate `CH` and `CN` data; underpredicts `MT 850+` by `-26 to -37 pts` even under Oracle alignment; and sacrifices genuine `44/44` sheets (`0%` dedup survival under 15% fake-perfect floods). Production deployment **must pair `M2` with lightweight UI/product controls**.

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

## 2. Prior Art & Evolution Across Experiments (Exp 01 → Exp 10)

Prior Brazilian ENEM IRT literature — including Bonet (2015, *PFC UFSC*), Castro (2017, *FGV EMAp*), Travitzki (2017), Gonçalves et al. (2020), and Soares et al. (2024) — established that standard 3PL MML (`mirt` / `ltm` / BILOG-MG) recovers official ENEM scores to **~5–15 pts MAE on unbiased national samples**, with persistent upper-tail error on top-1% students. None of those works solved **responses-only calibration under severe (+150–250 pt) selection bias combined with 15–30% adversarial poisoning**, nor audited true 95% CI coverage on an out-of-time ENEM year.

### Head-to-Head Visual Comparison: Bonet (2015) vs. Enemona (2026 `M2`, 100% Blind on ENEM 2021)

Applying the exact 2015 *Quero Minha Nota* method (blind $\mathcal{N}(0, 1)$ 3PL MML + tuned fixed linear scaling `505+120θ` MT, `500+100θ` CN/CH, `495+80θ` LC) directly to out-of-time **ENEM 2021** under realistic exam-night conditions (severe self-selection bias + 15% mixed poison, $N = 10\text{k}$) illustrates why a dedicated robust pipeline is necessary ([Experiment 12](../experiments/12_2015_vs_2026_comparison/run.py)): **Enemona 2026 (`M2` Blind)** cuts exam-night MAE by **5.5×–10.0×** across all four areas (`MT: 190.8 → 34.7/39.1`, `CN: 113.0 → 15.8`, `CH: 144.6 → 15.6`, `LC: 99.6 → 10.0`) and also improves clean unbiased SRS (`LC: 13.5 → 7.2`, `CH: 23.5 → 14.7`, `MT: 31.2 → 23.7`).

![Bonet 2015 vs. Enemona 2026 M2 Blind on ENEM 2021](../experiments/12_2015_vs_2026_comparison/fig_2015_vs_2026_comparison.png)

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
| **11** | **2020 & 2021 (all 4)** | **3-year sliding-window prior bank** (Lag-1 & realistic Lag-2+ using hybrid EAP score-inverted pre-2020 weights) | Score-inversion recovers 2020 official `a/b/c` to `a_r = 0.974–1.000`, `b_r = 0.949–0.997`, spread error `-0.95%` to `+5.9%`. 3-year window sweeps **4/4 areas on 2020** (`25.2 → 19.8` avg ALL MAE) and slashes `2021 CN/CH/LC` outlier error (`CN` Top-1% `49.5 → 15.0` even with zero 2020 data!), while exposing a multi-year secular downward trend in `MT`. |

---

## 3. Methodology: The Hardened `M2` Pipeline

Our `M2` pipeline transforms raw self-input binary response sheets into INEP-scale item parameters $(\hat{a}_j, \hat{b}_j, \hat{c}_j)$ and student scores **without using any current-year official scores or student demographics**.

### Stage-by-Stage Pipeline Summary

| Stage | Module / Function | Mathematical Role | What Failure Mode It Targets |
| :---: | :--- | :--- | :--- |
| **1. Active Item Filtering** | `filter_dataset_to_active_official_items` | Exclude cancelled (`'X'`) and officially abandoned (`IN_ITEM_ABAN == 1`) items; verify `TX_GABARITO` match; preserve `LC` 50-item `observed_mask`. | Prevents `NaN` corruption on 2021 `CN`/`LC` abandoned items, catches wrong-booklet parameter pairing, and keeps `LC` EN/ES aligned. |
| **2. Exact & Near-Duplicate Capping** | `dedup_cap_responses` + `near_dedup_cap_responses` | Cap exact `(responses, observed_mask)` copies at $\le 5$; optionally cap Hamming-$\le 4$ balls at $\le 6$ (exempting `prop <= 0.15` floor and `prop >= 0.90` ceiling). | Neutralizes viral copy-pasted *cursinho* keys (`P8`), exact `44/44` floods (`P2`), and 2–4 bit tweaked clones (`A2`) with `0.01%` SRS / `1.03%` severe-bias clean FP. |
| **3. Informative Prior-Year Guessing Prior** | `PriorConfig(c_alpha=40*c_m, ...)` | On the $D = 1.7$ internal scale: $\log a_j \sim \mathcal{N}(0, 0.45^2)$, $b_j \sim \mathcal{N}(0, 2.5^2)$, $c_j \sim \text{Beta}(40\bar{c}_{\text{prior}}, 40(1-\bar{c}_{\text{prior}}))$. | Stabilizes lower asymptote $c_j$ when almost no low-ability students exist in the calibration sample. |
| **4. 3-Component Contamination-Mixture 3PL EM** | `fit_3pl_mml_robust` | $P(\mathbf{u}_i) = \pi_0 P_{\text{3PL}}(\mathbf{u}_i) + \pi_{\text{noise}} \text{Bern}(p_{\text{noise}})^{J_i} + \pi_{\text{perf}} \text{Bern}(p_{\text{perf}})^{J_i}$ ($p_{\text{perf}} = 0.975$, $p_{\text{noise}} \in [0.04, 0.42]$). | Softly downweights random clickers, unstructured misaligned sheets, and 0–2 miss fake-perfect trolls during EM sufficient statistics. |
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

| Scenario (2021 `MT`, $N = 10\text{k}$) | Genuine Bias | Oracle ALL (`M0_uw` / `M0_d+p` / `M2`) | Oracle `850+` (`M0_uw` / `M2`) | Oracle $r(b)$ (`M0_uw` / `M2`) | Oracle $r(a)$ (`M0_uw` / `M2`) | Blind ALL (`M0_lin` / `M0_uw` / `M2`) | Blind `850+` (`M2`) |
| :--- | ---: | :---: | :---: | :---: | :---: | :---: | ---: |
| `S0_SRS` (No-harm) | `-0.2` | **`18.9`** / `19.5` / `21.2` | `22.2` / `22.9` | `0.966` / `0.965` | `0.712` / `0.696` | `85.1` / `25.9` / `23.3` | `19.6` |
| `P0_Clean_Bias` (0% poison) | `+182.5` | `38.0` / `25.7` / **`23.9`** | `31.7` / `31.0` | `0.879` / **`0.913`** | `0.440` / `0.441` | `118.9` / `72.1` / `41.5` | `11.8`* |
| `P1_Mixed_15` (40/35/25) | `+183.1` | `48.6` / `48.3` / **`25.5`** | `45.9` / `37.6` | `0.867` / **`0.898`** | `-0.216` / **`0.357`** | `49.1` / `18.7`* / `39.8` | `15.2`* |
| `P2_FakePerf_15` (42–44/44) | `+183.3` | `75.1` / `31.0` / **`22.1`** | `33.1` / **`18.8`** | `0.787` / **`0.909`** | `0.235` / **`0.408`** | `175.8` / `127.7` / `40.6` | `24.5` |
| `P3_Spam_20` (random bots) | `+182.6` | `51.8` / `50.1` / **`20.1`** | **`7.1`** / `17.1` | **`0.941`** / `0.902` | **`0.667`** / `0.427` | `16.9`* / `16.5`* / `36.0` | `26.4` |
| `P4_WrongBook_15` (synth) | `+183.9` | `48.5` / `46.5` / **`20.6`** | **`12.4`** / `26.7` | `0.920` / `0.917` | `0.614` / `0.572` | `23.2`* / `17.2`* / `45.4` | `16.1`* |
| `P5_Wishful_15` (+3–6 flips) | `+182.1` | `37.3` / `27.6` / **`24.4`** | `34.7` / **`18.2`** | `0.877` / **`0.916`** | `0.391` / **`0.430`** | `130.8` / `64.5` / `46.2` | `23.5` |
| `P6_Bimodal` (50/50 U-shape) | `+25.8` | `33.5` / **`32.6`** / `39.4` | `22.2` / `25.7` | `0.971` / `0.970` | `0.710` / `0.674` | `38.7` / `14.0` / `13.2` | `18.6` |
| `P7_HardCliff` (all $\ge 720$) | `+234.6` | `62.0` / `26.0` / **`22.3`** | `74.1` / `75.1` | **`0.840`** / `0.801` | `0.172` / `0.146` | `116.9` / `72.0` / `29.6` | `40.6`* |
| `P8_ViralClone_10` (exact) | `+182.1` | `40.5` / `23.6` / **`23.4`** | `110.3` / `26.6` | `0.672` / **`0.917`** | `-0.144` / **`0.442`** | `42.3` / `41.7` / `38.5` | `15.6`* |

![Fair 4-Way Component Ablation on 2021 MT](../experiments/10_hardened_2021_validation/fig1_2021_mt_fair_ablation.png)

**Honest Reading of the Ablation Table**:
1. **What each component actually contributes**:
   - **Piecewise unwarping (`M0_lin` → `M0_uw`)** eliminates catastrophic lower-tail linear distortion (e.g., `S0_SRS` Blind `85.1 → 25.9`; `P0` Blind `118.9 → 72.1`), though on unbiased `S0_SRS` Oracle `850+` it introduces `+15 pt` error relative to `M0_linear` (`22.2` vs `7.2`) and on `P6_Bimodal` `M0_linear` Oracle ALL (`15.6`) beats both unwarped models.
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

### 5.5 3-Year Sliding-Window Prior Bank (Lag-1 & Realistic 2-Year Lag)

Because INEP publishes official microdata 12–24 months late (so year $t-1$ is often unavailable on exam night) and single years can be assembly outliers (`2020 CN` was unusually easy; `2020 LC` unusually hard), [Experiment 11](../experiments/11_sliding_window_prior/results.md) replaces single-year anchoring with an equal-weighted **3-year sliding window**. For pre-2020 editions lacking official `NU_PARAM_A/B/C` (`2014`, `2015`, `2017`), we recover distortion-free INEP-scale weights via **hybrid differentiable EAP score-inversion + marginal NLL** (`recover_params_from_official_scores`, Appendix A.11) — validated on `2020` to `a_r = 0.974–1.000`, `b_r = 0.949–0.997`, `c_mae = 0.017–0.024`, and spread error `-0.95%` to `+5.88%` (eliminating the `+23%–38%` spread inflation of standalone MML).

#### Target Year 1: ENEM 2021 (`S2` Severe Bias + 15% Poison, $N = 10,000$)

| 2021 Area | `Single 2020` (Lag-1) ALL / Top-1% | **`3-Yr Window` (`15,17,20`; Lag-1)** ALL / Top-1% | `Single 2017` (Lag-2+) ALL / Top-1% | **`3-Yr Window` (`14,15,17`; Lag-2+)** ALL / Top-1% | `Oracle` *(Diagnostic Only)* ALL / Top-1% |
| :---: | :---: | :---: | :---: | :---: | :---: |
| **MT** | **`42.7`** / **`19.1`** | `48.8` / `53.4` | **`35.9`** / `58.3` | `55.2` / `63.9` | `21.7` / `20.2` |
| **CN** | `17.8` / `49.5` | `18.6` / **`23.6`** | `26.6` / **`8.2`** | **`20.1`** / **`15.0`** | `18.7` / `15.5` |
| **CH** | `16.1` / `6.5` | **`13.0`** / **`5.6`** | `24.9` / `17.4` | **`18.6`** / **`9.4`** | `10.0` / `15.5` |
| **LC** | `16.6` / `18.8` | **`9.2`** / **`10.6`** | `14.8` / `51.5` | **`13.4`** / **`21.0`** | `14.1` / `14.0` |

#### Target Year 2: ENEM 2020 (`S2` Severe Bias + 15% Poison, $N = 10,000$ — 4/4 Clean Sweep)

| 2020 Area | `Single 2017` ALL / Top-1% | **`3-Yr Window` (`2014, 2015, 2017`)** ALL / Top-1% | `Oracle` *(Diagnostic Only)* ALL / Top-1% |
| :---: | :---: | :---: | :---: |
| **MT** | `21.0` / `34.2` | **`20.3`** / **`34.1`** | `18.5` / `18.2` |
| **CN** | `32.7` / `39.0` | **`24.0`** / **`23.9`** | `15.4` / `15.1` |
| **CH** | `22.3` / `22.1` | **`16.0`** / **`11.0`** | `17.0` / `6.9` |
| **LC** | `24.8` / `60.1` | **`19.0`** / **`37.3`** | `26.6` / `8.3` |

![Single-Year vs 3-Year Sliding Window on ENEM 2021 and 2020](../experiments/11_sliding_window_prior/fig1_sliding_window_2021_and_2020.png)

**Takeaways**:
- **Strong gain on stationary areas & realistic Lag-2+**: On `2020`, the 3-year window beats single-year anchoring on **all 4 areas** (average ALL MAE `25.2 → 19.8 pts`; Top-1% `38.9 → 26.6 pts`). On `2021`, it neutralizes single-year `2020` outliers — slashing `CN` Top-1% **`49.5 → 23.6` (Lag-1) / `15.0` (Lag-2+, zero 2020 data!)**, `LC` ALL **`16.6 → 9.2`**, and `CH` `S0/S1` Blind ALL by **`-9 to -11 pts`** (`23.3 → 14.6`, `25.8 → 14.9`).
- **Secular drift caveat in `MT`**: The 5-edition trajectory shows INEP steadily made `MT` easier and narrower (`Q50`: `2015 +2.29 → 2017 +2.24 → 2020 +1.87 → 2021 +1.78`; spread `2.55 → 1.17`). Pulling 4–7-year-old `2014–2015` `MT` editions into `2021` therefore drags `MT` (`42.7 → 48.8 / 55.2`). In live production with consecutive recent editions cached (`t-2, t-3, t-4`), a **recent consecutive 3-year window** (or recency-weighted window) captures outlier smoothing without importing stale multi-year trends.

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
2. **Post-Unwarp Hard vs. Easy Precision**: Although raw Fisher information is higher on hard items under severe bias, `piecewise_unwarp_params` multiplies easy items by $\sigma_{\text{lo}} < \sigma_{\text{hi}}$, shrinking easy-item post-unwarp SD relative to hard items — so in **most cells of Part 4**, post-unwarp hard-item CIs remain wider than easy-item CIs. With the exact per-item local Jacobian $\phi'(b_j)$, empirical resampling SD is **`1.05x–2.06x` wider** than complete-data MAP/Fisher SE for $N \ge 2\text{k}$ (except `0.93x–0.97x` at `1k–2k` where quantile-anchor pinning induces slight negative covariance), matching Louis's missing-information theory.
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

In raw-$a$ coordinates, the negative second derivative of the LogNormal log-prior turns negative for $a > \exp(m + 1 - s^2)$ ($a > 2.12$ at default settings), risking an indefinite $3 \times 3$ Hessian. `compute_item_fisher_se` therefore evaluates the Fisher information matrix in **$(\alpha = \log a, b, c)$** coordinates — where the prior curvature $1/s^2 > 0$ is strictly positive everywhere — using exact log-space scaled derivatives $g_\phi = (\partial P / \partial \phi) / \sqrt{PQ}$ and recovers $\text{SE}(a) = a \cdot \text{SE}(\log a)$ via the delta method. (Note: the M-step maximizes the raw-$a$ MAP posterior while the Laplace curvature uses the $\log a$-coordinate Gaussian prior precision; this mild coordinate approximation vanishes at moderate/large $N$.) Because this matrix uses posterior expected counts $n_{jq}$, it is a **complete-data Cramér–Rao lower bound** omitting Louis's missing-information loss and alignment variance.

### A.6 3-Component Contamination-Mixture EM (`fit_3pl_mml_robust`)

Each submission $\mathbf{u}_i$ with $J_i$ observed items and $k_i$ correct answers is modeled as a 3-component mixture:

$$P(\mathbf{u}_i) = \pi_0 P_{\text{3PL}}(\mathbf{u}_i) + \pi_{\text{noise}} p_{\text{noise}}^{k_i}(1 - p_{\text{noise}})^{J_i - k_i} + \pi_{\text{perf}} p_{\text{perf}}^{k_i}(1 - p_{\text{perf}})^{J_i - k_i}$$

with fixed $p_{\text{perf}} = 0.975$ and learned $p_{\text{noise}} \in [0.04, 0.42]$. In the E-step, posterior genuineness $\gamma_{i0} = P(\text{genuine} \mid \mathbf{u}_i)$ weights the 3PL sufficient statistics ($W_{iq}^{\text{rob}} = \gamma_{i0} W_{iq}$). Mixture weights use an asymmetric $\text{Dirichlet}(3.0, 1.5, 1.5)$ smoothing update summing to $1$:

$$\pi_{\text{noise}} = \frac{\sum_i \gamma_{i,\text{noise}} + 0.5}{N + 3.0}, \qquad \pi_{\text{perf}} = \frac{\sum_i \gamma_{i,\text{perf}} + 0.5}{N + 3.0}, \qquad \pi_0 = 1 - \pi_{\text{noise}} - \pi_{\text{perf}} = \frac{\sum_i \gamma_{i0} + 2.0}{N + 3.0}$$

with total contamination capped at $\pi_{\text{noise}} + \pi_{\text{perf}} \le 0.40$.

### A.7 Standardized Log-Likelihood Person-Fit ($l_z$) & Observed-Midpoint Split-Half Check

We use the classical **Drasgow, Levine & Williams (1985)** standardized log-likelihood person-fit index:

$$l_z(\mathbf{u}_i; \hat{\theta}_i) = \frac{\ell_i - \mathbb{E}[\ell_i \mid \hat{\theta}_i]}{\sqrt{\operatorname{Var}(\ell_i \mid \hat{\theta}_i)}}$$

where $\mathbb{E}[\ell_i] = \sum_j [P_j \log P_j + Q_j \log Q_j]$ and $\operatorname{Var}(\ell_i) = \sum_j P_j Q_j [\log(P_j / Q_j)]^2$ summed over observed items (classical Drasgow $l_z$, distinct from Snijders 2001 $l_z^*$, which applies an additional variance correction for estimated $\hat{\theta}_i$). `compute_split_half_lz` splits each student at their **own observed-item midpoint** (ensuring balanced `22/23` halves on `LC` EN/ES), flagging respondents with $l_{z,\text{full}} < -2.2$ or either half $< -2.5$ before a single refit.

### A.8 Exact & Pigeonhole Hamming-Ball Near-Duplicate Capping

- **Exact capping (`dedup_cap_responses`)**: Hashes both masked response bits and `observed_mask` bits (`np.packbits`), capping identical `(response, mask)` pairs at $\le 5$ copies without colliding distinct `LC` EN/ES tracks.
- **Near-duplicate capping (`near_dedup_cap_responses`)**: Partitions the $J$ items into $B = d + 1$ interleaved blocks (`col % B`, falling back to mask-only grouping when $d \ge J$) and prunes consumed patterns from inverted buckets immediately. By the pigeonhole principle, any two rows within Hamming distance $\le d$ (and identical `observed_mask`) collide in at least one block. Dense Hamming-$\le 4$ balls exceeding `max_cluster_copies = 6` are capped, while both near-floor (`prop <= 0.15`) and near-ceiling (`prop >= 0.90`) rows are exempt so genuine low scorers and genuine `41–44/44` students are not over-pruned (`0.01%` clean SRS FP, `1.03%` clean severe-bias FP).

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

### A.11 Hybrid EAP Score-Inversion for Pre-2020 Parameter Recovery (`recover_params_from_official_scores`)

For historical ENEM editions prior to 2020 (where official `NU_NOTA` scores exist but INEP did not publish `NU_PARAM_A/B/C`), `recover_params_from_official_scores` inverts INEP's exact 40-node EAP engine by minimizing:

$$\mathcal{L}(\log \mathbf{a}, \mathbf{b}, \operatorname{logit} \mathbf{c}) = \frac{10^4}{2N} \sum_{i=1}^{N} \big(\hat{\theta}_{\text{EAP}}(\mathbf{u}_i) - \theta_i^*\big)^2 - \frac{\lambda}{N} \sum_{i=1}^{N} \log P(\mathbf{u}_i), \qquad \theta_i^* = \frac{y_i - \beta_{2009}}{\alpha_{2009}}$$

with $\lambda = 0.05$ via analytic BLAS backpropagation through the softmax posterior ($\partial \hat{\theta}_i / \partial \log L_{iq} = W_{iq}(\theta_q - \hat{\theta}_i)$). The EAP MSE pins discriminations $a_j$ (`a_r = 0.974–1.000`) and overall scale (`score RMSE = 0.03–0.37 pt`), while the light marginal NLL term resolves the $(b_j, c_j)$ lower-asymptote trade-off (`b_r = 0.949–0.997`, spread error `-0.95%` to `+5.88%` on 2020 across all 4 areas).
