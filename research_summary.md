# Research Summary: Reverse-Engineering ENEM IRT Parameters from Biased Samples

*Executive summary of prior art, current state of the art (as of 2026), and theoretical confidence-interval limits for extracting ENEM 3PL item parameters from self-selected answer sheets.*

For deeper detail and full citations, see:
- [research/INDEX.md](research/INDEX.md) — Local PDF library (7 papers) & external reference catalog
- [docs/literature_review.md](docs/literature_review.md) — 2015 baseline thesis analysis + 2015–2026 Brazilian & international literature review
- [docs/biased_sample_irt_theory.md](docs/biased_sample_irt_theory.md) — Full mathematical derivations, Fisher information analysis, and anchoring strategies
- [docs/research_plan.md](docs/research_plan.md) — Experimental roadmap and evaluation protocol

---

## 1. Operational Problem & Validation Strategy

- **Real-world constraint**: INEP releases ENEM microdata 1–2 years after each exam. Immediately after the exam, the **only** data available to a collaborative estimator (like *Quero Minha Nota*) is a **biased sample of self-input binary answer sheets** $U \in \{0, 1\}^{N \times 45}$ — **no official `NU_NOTA` scores** and no known anchor items.
- **Core research question**: *At what confidence interval can we extract INEP's 3PL question parameters $(a_i, b_i, c_i)$ (and estimate student scores) from ONLY a biased sample of self-input answer sheets?*
- **Validation advantage (2020+ microdata)**: Through ~2019 (including 2017), INEP kept item parameters confidential. Starting with **ENEM 2020**, INEP began publishing official `NU_PARAM_A`, `NU_PARAM_B`, and `NU_PARAM_C` in `ITENS_PROVA_<year>.csv` — allowing us to measure recovered parameters and 95% confidence-interval coverage directly against INEP's exact ground-truth parameters.

---

## 2. Baseline Prior Art: *Quero Minha Nota* (Bonet, 2015)

Source: [research/PFC-20151-EduardoFelipeEwertBonet.pdf](research/PFC-20151-EduardoFelipeEwertBonet.pdf) (UFSC / Tuneduc, July 2015).

- Blind 3PL calibration via R's `mirt` on a random $N = 100{,}000$ sample of ENEM 2012 responses, linearly rescaled to ENEM's scale:
  - `MT`: $R^2 = 0.9825$, MAE $= 13.86$ pts (tuned $\mu=505, \sigma=120$; OLS fit $= 10.86$ pts; max error $98\text{–}104$ pts)
  - `CH`: $R^2 = 0.9770$, MAE $= 12.79$ pts (max $93.6$)
  - `CN`: $R^2 = 0.9562$, MAE $= 14.12$ pts (max $95.6$)
  - `LC`: $R^2 = 0.9656\text{–}0.9699$, MAE $= 10.94$ pts (max $62.6$)
- **Why ~11–14 pt MAE remained even on an unbiased 100k sample**:
  1. `mirt` assumes $\theta \sim \mathcal{N}(0, 1)$, whereas ENEM proficiency distributions are strongly right-skewed (producing U-shaped tail residuals in Fig. 2.7).
  2. INEP's actual parameters come from pre-tested BNI calibration in **BILOG-MG** ($D = 1.7$, 40-point Gauss-Hermite **EAP** quadrature) anchored to 2009 graduating public-school seniors ($\mu = 500, \sigma = 100$).
  3. Live self-selected app users introduce strong high-score selection bias (Chapter 3's schema already collected lightweight metadata — `id_escola`, `publica`, `concluiu`, `id_municipio` — which can be used for debiasing without official scores).

---

## 3. Current State of the Art (2015–2026)

| Tier | Problem | Current State (2025–2026) |
| :--- | :--- | :--- |
| **1. Solved** | **Forward scoring with official `(a, b, c)`** | Open-source Python tools (e.g., Henrique Lindemann's **`analise-enem` / `tri_enem`**, UFRGS) implement 3PL + EAP quadrature + area/year linear scaling ($\text{Nota} = A\theta + B$) and reproduce hundreds of millions of historical INEP scores with **>99.9% within 2 points**. |
| **2. Partially Solved** | **Hidden `(a, b, c)` from full unbiased microdata** *(pre-2020)* | Academic studies — Castro (2017, FGV EMAp), Dias et al. (ABAVE), Espírito Santo Filho (2020, ICMC-USP), Costa et al. (2020), Jaloto (INEP) & Primi (2024, *EAE*) — rely on blind 3PL MML-EM (`mirt` / `BILOG-MG`) on large random samples. *(Note: No indexed citation of Bonet 2015 was found in Castro 2017 via FGV metadata search; direct PDF inspection of `repositorio.fgv.br/handle/10438/18684` is needed for a 100% bibliography check.)* |
| **3. Open Frontier** | **Recovering `(a, b, c)` from a high-score-biased responses-only sample** | **Unsolved in practice.** Pre-release calculators still fall back on historical hit-count lookup tables and wide score bands. Text-only LLM difficulty estimation on ENEM (Brant, Kühn & Pang, 2026, arXiv:2602.06631) reaches only $\rho \le 0.37$ rank correlation and fails on multimodal STEM items. Recent large-scale stress tests (Jiang et al., 2026, arXiv:2607.15190) confirm standard Gaussian-prior IRT estimators degrade severely under skewed/restricted pools. |

---

## 4. Biased-Sample IRT Theory: Exact Confidence-Interval Limits

With only a high-score-biased response matrix $U \in \{0, 1\}^{N \times 45}$ (no official scores), total parameter error decomposes into **three mathematical layers**:

### Layer 1: Affine Scale & Location Indeterminacy $(\alpha, \beta)$ & Within-Cohort MNAR Bias
- Under 3PL, $P(U)$ is strictly invariant under $\theta' = \alpha\theta + \beta$, $b_i' = \alpha b_i + \beta$, $a_i' = a_i / \alpha$, $c_i' = c_i$.
- **$c_i$ and relative item ordering/ratios ARE identifiable from $U$ alone**; absolute ENEM scale $(\alpha, \beta)$ is **not** unless anchored:
  - **Zero-metadata anchor (item-bank distributional matching)**: Anchoring to historical ENEM `NU_PARAM_A/B/C` moments has an irreducible 45-item sampling floor of $\text{SE}(\bar{b}) \ge \sigma_b / \sqrt{45} \approx 0.15$ (**$\approx \pm 30$ ENEM pts at 95% CI**, plus year-to-year exam difficulty drift).
  - **Why naive metadata anchoring (IPW / school means) STILL fails — Within-Cohort MNAR Bias**: Even *within* the same school or demographic cohort, students willing to enter 180 answers online are more anxious/prepared ($E[\theta \mid \mathbf{x}, S=1] = \mu_{\mathbf{x}} + \Delta(\mathbf{x})$ with $\Delta(\mathbf{x}) > 0$ — largest in low-participation public schools!). Naive IPW upweights rare top-2% public-school submitters and stays biased; naive school-mean anchoring pulls abilities downward.
  - **Unconfounding within-cohort MNAR bias**:
    1. **Heckman / Inverse-Mills Participation-Rate Control Function**: Using each school/stratum's observed submission rate $\pi_t(\mathbf{x}) = n_{\text{sub}}(\mathbf{x}) / N_{\text{INEP}}(\mathbf{x})$, model $E[\theta \mid \mathbf{x}, S=1] = \mu_{\mathbf{x}} + \rho\,\sigma_{\mathbf{x}}\,\lambda(\Phi^{-1}(1 - \pi_t(\mathbf{x})))$. Because high-$\pi$ and low-$\pi$ schools answer the same 45 items, variation in $\pi_t(\mathbf{x})$ identifies $\rho$!
    2. **Cross-year platform extrapolation**: Measure empirical within-cohort offset $\hat{\Delta}_{t-1}(\mathbf{x})$ (or $\hat{\rho}_{t-1}$) from prior years' platform cohorts once official results arrive, then project year $t$ after adjusting for observable cohort mix + participation rates.

### Layer 2: Latent-Shape Misspecification Bias
- Forcing $\theta \sim \mathcal{N}(0, 1)$ onto a left-truncated / right-shifted high-score sample causes **nonlinear** distortion across $(a_i, b_i, c_i)$.
- **Fix**: Flexible latent density estimation inside MML-EM — **Davidian-Curve IRT** (Woods & Lin, 2009), **Empirical Histogram MML** (Bock & Aitkin, 1981), **Skew-Normal IRT** (Azevedo et al., 2011; Bazán et al., 2023), or **Selection-Model MML** ($g_{\text{sample}}(\theta) \propto g_{\text{pop}}(\theta)\,\sigma(\gamma_0 + \gamma_1\theta)$).

### Layer 3: Fake / Corrupted / Hypothetical Submissions (Data Contamination)
- Self-input platforms suffer real-world contamination — **wrong booklet color / language dropdown**, **off-by-one typing shifts**, **troll/all-A clicks**, and **"what-if" hypothetical probing** (e.g., typing 42/45 from the unofficial key to test the calculator). Even 10–15% contamination inflates $c_i$ and crushes $a_i$.
- **Layered defense**:
  1. *Pre-calibration hygiene*: First-commit-only rule (exclude what-if edits from calibration), low-entropy/speed filters, and **multi-booklet raw-letter alignment check** (score raw `A–E` answers against all 4 booklet keys + both languages + $\pm 1$ shifts to auto-detect color/shift mistakes!).
  2. *Person-fit & Robust Mixture IRT*: **Snijders-corrected $l_z^*$** person-fit diagnostics (Drasgow et al., 1985; Snijders, 2001) + **Contamination-Mixture 3PL MML** ($P(\mathbf{y}_j) = (1-\epsilon) P_{\text{3PL}}(\mathbf{y}_j) + \epsilon P_{\text{contam}}(\mathbf{y}_j)$) that smoothly assigns low posterior weight $w_j^{\text{clean}} \to 0$ to fake/aberrant sheets inside EM.

### Layer 4: Cramér–Rao 95% Confidence Interval Floors (Easy vs. Hard Item Asymmetry)
- Because $\frac{\partial P_i}{\partial c_i} = (1 + e^{1.7 a_i(\theta - b_i)})^{-1}$ decays exponentially when $\theta > b_i$, a high-score sample starves Fisher information on **easy items** — and via $b$–$c$ collinearity (Thissen & Wainer, 1982), $c_i$ instability **blows up $\text{SE}(b_i)$ as well**.
- Conversely, **hard items ($b_i > 0$) actually get *sharper* under high-score bias**, because high-scoring students sit right on their inflection zone and lower tail.

**Exact numerical Cramér–Rao 95% CI half-widths ($\pm 1.96\,\text{SE}$, known-$\theta$ floor; marginal responses-only SEs are $\approx 1.15\text{–}1.4\times$ wider) at $N = 5{,}000$, $a = 1.2$, $c = 0.20$, $D = 1.7$:**

| Sampling Regime | Item Difficulty $b$ | **Unregularized MLE** ($\pm a / \pm b / \pm c$) | **MAP w/ Beta($c$) Prior** ($\pm a / \pm b / \pm c$) |
| :--- | :---: | :---: | :---: |
| **Unbiased** $\mathcal{N}(0,1)$ ($\mu=0.00, \sigma=1.00$) | $-1.5$ (easy) | $\pm 0.144 \; / \; \pm 0.206 \; / \; \pm 0.142$ | $\pm 0.127 \; / \; \pm 0.160 \; / \; \pm 0.104$ |
| | $-0.5$ | $\pm 0.123 \; / \; \pm 0.105 \; / \; \pm 0.057$ | $\pm 0.119 \; / \; \pm 0.100 \; / \; \pm 0.053$ |
| | $+0.5$ | $\pm 0.136 \; / \; \pm 0.072 \; / \; \pm 0.030$ | $\pm 0.133 \; / \; \pm 0.071 \; / \; \pm 0.029$ |
| | $+1.5$ (hard) | $\pm 0.198 \; / \; \pm 0.088 \; / \; \pm 0.019$ | $\pm 0.194 \; / \; \pm 0.088 \; / \; \pm 0.019$ |
| **Moderate bias** ($\mu=+0.75, \sigma=0.80$, $16.8\% < 0$) | $-1.5$ (easy) | $\pm 0.236 \; / \; \mathbf{\pm 0.721} \; / \; \mathbf{\pm 0.728}$ | $\pm 0.175 \; / \; \pm 0.252 \; / \; \pm 0.149$ |
| | $-0.5$ | $\pm 0.156 \; / \; \pm 0.241 \; / \; \pm 0.182$ | $\pm 0.130 \; / \; \pm 0.166 \; / \; \pm 0.117$ |
| | $+0.5$ | $\pm 0.138 \; / \; \pm 0.110 \; / \; \pm 0.064$ | $\pm 0.131 \; / \; \pm 0.102 \; / \; \pm 0.059$ |
| | $+1.5$ (hard) | $\pm 0.169 \; / \; \pm 0.073 \; / \; \pm 0.031$ | $\pm 0.165 \; / \; \pm 0.072 \; / \; \pm 0.030$ |
| **Strong bias** ($\mu=+1.22, \sigma=0.66$, $3.0\% < 0$) | $-1.5$ (easy) | $\pm 0.396 \; / \; \mathbf{\pm 2.580} \; / \; \mathbf{\pm 3.306}$ | $\pm 0.287 \; / \; \mathbf{\pm 0.496} \; / \; \pm 0.153$ |
| | $-0.5$ | $\pm 0.220 \; / \; \mathbf{\pm 0.583} \; / \; \mathbf{\pm 0.568}$ | $\pm 0.157 \; / \; \pm 0.214 \; / \; \pm 0.147$ |
| | $+0.5$ | $\pm 0.162 \; / \; \pm 0.197 \; / \; \pm 0.142$ | $\pm 0.137 \; / \; \pm 0.148 \; / \; \pm 0.103$ |
| | $+1.5$ (hard) | $\pm 0.169 \; / \; \mathbf{\pm 0.090} \; / \; \pm 0.051$ | $\pm 0.162 \; / \; \mathbf{\pm 0.086} \; / \; \pm 0.048$ |

- **Takeaway**: Unregularized MLE explodes on easy items ($\pm 258$ ENEM pts on $b$ at $N=5\text{k}$). Adding an Empirical-Bayes Beta prior on $c_i$ (fitted to historical ENEM `NU_PARAM_C`) cuts easy-item $\pm b$ by **>5×** ($\pm 2.58 \to \pm 0.50$) while hard items stay tightly pinned ($\pm 9\text{–}15$ ENEM pts before global scale uncertainty).

---

## 5. Planned Benchmark Ladder on ENEM 2020 Ground Truth (`NU_PARAM_A/B/C`)

Once 2020 microdata is downloaded, evaluate **parameter recovery + empirical 95% CI coverage** (stratified by easy/medium/hard items, sample sizes $N \in \{1\text{k}, 5\text{k}, 20\text{k}, 100\text{k}\}$, within-cohort MNAR selection, and injected fake/corrupted sheet contamination at 0%/5%/15%) across six responses-only estimators:

1. **R1 — Standard $\mathcal{N}(0,1)$ MML-EM** *(2015 baseline control)*
2. **R2 — Empirical-Bayes Regularized 3PL MML + Flexible Density** *(Davidian / Empirical Histogram / Skew-Normal + Beta prior on $c_i$)*
3. **R3 — Free-Location/Scale Hierarchical Empirical-Bayes MML** *(Zero-metadata item-bank anchor)*
4. **R4 — Naive IPW / Covariate-Anchored MML** *(MAR control — quantifies residual within-cohort MNAR bias)*
5. **R5 — Heckman / Participation-Rate MNAR-Adjusted Latent Regression MML** *(Unconfounds within-cohort bias via Inverse Mills Ratio + cross-year offset calibration)*
6. **R6 — Robust Contamination-Mixture 3PL MML + Multi-Booklet Alignment Filter** *(Quarantines booklet/shift errors + downweights fake/troll/what-if submissions inside EM)*

---

## 6. Local Paper Library Status

- **Downloaded & indexed in `research/` (`R01`–`R07`)**: Bonet (2015), Jaloto & Primi (2024), Travitzki (2017), Brant et al. (2026), Jiang et al. (2026), Lalor & Rodriguez (2023), Wu et al. (2020).
- **Pending manual browser download (`E01`–`E03`, links in [research/INDEX.md](research/INDEX.md))**: Castro (2017, FGV EMAp), Espírito Santo Filho (2020, ICMC-USP), INEP Notas Técnicas (2011/2012).
