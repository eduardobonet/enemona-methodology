# Research Plan: Reverse-Engineering ENEM IRT (3PL) Parameters

## 1. Problem Statement

ENEM uses a **3-Parameter Logistic (3PL) Item Response Theory (IRT / TRI)** model to score each of its four objective exams (`CN`, `CH`, `LC`, `MT`):

$$P(Y_{ij} = 1 \mid \theta_j; a_i, b_i, c_i) = c_i + \frac{1 - c_i}{1 + \exp\big(-D \, a_i (\theta_j - b_i)\big)}$$

where:
- $Y_{ij} \in \{0, 1\}$ is whether student $j$ answered canonical item $i$ correctly,
- $\theta_j \in \mathbb{R}$ is student $j$'s latent proficiency,
- $a_i > 0$ is item discrimination,
- $b_i \in \mathbb{R}$ is item difficulty,
- $c_i \in [0, 1)$ is the pseudo-guessing parameter (lower asymptote),
- $D$ is the scaling constant (typically $1.0$ or $1.7$; absorbed into $a_i$ up to convention).

INEP publishes each student's response vector $\mathbf{y}_j$ and their official transformed score $S_j = \alpha \hat{\theta}_j + \beta$ (e.g., ENEM's proficiency scale anchored to a reference year), **but does not publish $(a_i, b_i, c_i)$**.

### Core Challenge: Biased Subsamples
In real-world applications (e.g., an online score estimator where students submit their answer sheet and official score), we only observe a **subset** of students whose score distribution $p_{\text{sample}}(\theta)$ is **selection-biased toward higher-scoring students**, rather than the full national distribution $p_{\text{pop}}(\theta)$.

Our goal is to find an estimation procedure that accurately recovers $(a_i, b_i, c_i)$ — and accurately predicts ENEM scores across the **entire** proficiency range — even when trained only on a **high-score-biased subset** of responses.

---

## 2. Key Structural Insights

1. **Observed scores change the game vs. blind IRT calibration**:
   - Standard marginal maximum likelihood (MML-EM) integrates out unknown $\theta_j$ under an assumed population prior $\theta \sim \mathcal{N}(0, 1)$, which **breaks** under selection bias on $\theta$.
   - Here, we **observe** $S_j$ (a linear function of INEP's $\hat{\theta}_j$). Conditioning on $\theta_j$, the Bernoulli response likelihood $P(Y_{ij}=1 \mid \theta_j)$ is **theoretically invariant to selection bias that depends only on $\theta_j$**!
2. **Remaining statistical obstacles under high-score bias**:
   - **Low-$\theta$ sparsity**: Estimating the guessing asymptote $c_i$ (and easy-item difficulty $b_i$) suffers high variance when few low-scoring students are present.
   - **Errors-in-variables / EAP shrinkage**: Observed $S_j$ is INEP's *posterior mean* $\hat{\theta}_j^{\text{EAP}}(\mathbf{y}_j)$, not the true noise-free $\theta_j$. Treating $\hat{\theta}_j$ as exact $\theta_j$ introduces attenuation bias in $a_i$ and subtle distortion at the tails.
   - **Deterministic score-matching signal**: Because INEP computes $S_j$ deterministically from $(\mathbf{y}_j; \mathbf{a}, \mathbf{b}, \mathbf{c}, \text{prior}, \alpha, \beta)$ via EAP quadrature, **every student's exact $( \mathbf{y}_j, S_j )$ pair directly constrains the item parameters**! Combining response-likelihood fitting with **differentiable EAP score-matching** ($\min_{a,b,c,\alpha,\beta} \sum_j (\hat{S}_{\text{EAP}}(\mathbf{y}_j) - S_j)^2$) is a prime candidate for high-precision recovery, even from smaller or biased subsets.

---

## 3. Candidate Approaches to Explore & Benchmark

See [docs/literature_review.md](docs/literature_review.md) for the full prior-art synthesis (including the 2015 *Quero Minha Nota* baseline and 2015–2026 psychometric/ML literature). We explicitly distinguish two complementary regimes:

### Regime A — Supervised Reverse-Engineering (`TX_RESPOSTAS` + `NU_NOTA` observed on biased subset)
1. **Baseline A1 — Direct Conditional 3PL MLE (Stocking's Method A)**
   - Standardize observed $S_j$ to $\tilde{\theta}_j$, fit $(a_i, b_i, c_i)$ independently per item by maximizing $\sum_j \log P(y_{ij} \mid \tilde{\theta}_j; a_i, b_i, c_i)$.
   - Fast, naturally invariant to $\theta$-based selection bias in expectation, but suffers EAP-shrinkage attenuation in $a_i$ and $c_i$ collapse when low-$\theta$ data is sparse.
2. **Baseline A2 — Bayesian-Regularized Conditional 3PL MAP**
   - Add domain-informed priors (e.g., $\text{Beta}(5, 17)$ centered near $0.20$ for 5-choice $c_i$, log-normal on $a_i$, normal on $b_i$) to prevent $c_i$ boundary pathology under small or high-score-biased samples.
3. **Method A3 — Differentiable 40-Point EAP Score-Matching (Hybrid Inverse Problem)**
   - Implement INEP's exact 40-point Gauss-Hermite EAP scoring function $\hat{S}_{\text{EAP}}(\mathbf{y}_j; \mathbf{a}, \mathbf{b}, \mathbf{c}, \alpha, \beta)$ with $D=1.7$ differentiably.
   - Optimize $(a_i, b_i, c_i)$ directly to match official scores $S_j$, initialized from A1/A2 and regularized with the conditional response log-likelihood + priors.
4. **Method A4 — Posterior-Integrated EM (OEM / MEM) & Errors-in-Variables Correction**
   - Account for posterior variance $\text{Var}(\theta_j \mid \mathbf{y}_j)$ instead of point-plugging $\hat{\theta}_j$ (following Ban et al., 2001; Zheng, 2014).

### Regime B — Blind / Pre-Release Calibration (`TX_RESPOSTAS` only, *Quero Minha Nota* setting)
5. **Control B1 — Standard $\mathcal{N}(0,1)$ MML-EM (2015 Thesis Baseline)**
   - Standard 3PL MML-EM ignoring $S_j$, replicating the 2015 `mirt` baseline to quantify degradation under selection bias.
6. **Method B2 — Flexible Latent Density MML (Empirical Histogram / Davidian / Skew-Normal)**
   - Relax the $\mathcal{N}(0,1)$ assumption (Woods & Lin, 2009; Azevedo et al., 2011) with informative $c_i$ priors to handle ENEM's inherent skewness and sample truncation.
7. **Method B3 — Post-Stratified / Survey-Weighted & Covariate-Anchored MML**
   - Reweight observations via IPW / raking (using school type, state, and historical school-level ENEM averages) or latent regression $\theta_j \mid \mathbf{x}_j$ to recover both $(a_i, b_i, c_i)$ and the true national $(\mu, \sigma)$ scale without official scores.

---

## 4. Evaluation Protocol

### Reference ("Oracle") Benchmark (Full 2017 Regular Application)
- Partition the full 2017 regular application dataset into **train** and **held-out test** splits (stratified across the full score range).
- Fit the best full-population model to obtain reference parameters $(a_i^*, b_i^*, c_i^*)$ and verify how closely EAP re-scoring reproduces INEP's official `NU_NOTA_*` (target: sub-point or ~1–2 point MAE on the 0–1000 ENEM scale).

### Biased-Subsample Stress-Test Suite
Simulate realistic biased sampling mechanisms from the 2017 training pool:
- **Sample sizes**: $N \in \{500, 1\,000, 2\,500, 5\,000, 20\,000\}$
- **Selection bias regimes**:
  1. *Uniform random* (unbiased control)
  2. *Moderate high-score bias* (logistic selection probability increasing with $S_j$, e.g., mean shifted +0.5 to +1.0 SD)
  3. *Strong high-score bias* (mean shifted +1.0 to +1.5 SD, very sparse below 500)
  4. *Hard threshold / truncated* (e.g., mostly $S_j > 600$ with small tail below)
  5. *Natural proxy bias* (e.g., private-school students `TP_ESCOLA == 3` or top-income quintile `Q006` — real-world selection bias!)

### Metrics (Evaluated on Unbiased Full-Population Held-Out Test Set)
- **Score reconstruction**: Overall MAE, RMSE, $R^2$, 95th/99th percentile absolute error, AND **per-decile MAE** (crucial: check whether low-scoring students are still scored accurately when parameters were learned from high-scoring students!).
- **Parameter recovery**: Correlation & MAE/RMSE of $(\hat{a}_i, \hat{b}_i, \hat{c}_i)$ against full-population reference $(a_i^*, b_i^*, c_i^*)$ (after aligning scale/shift), plus ICC curve $L_2$ distance over $\theta \in [-3, 3]$.

---

## 5. Milestones

- [ ] **M0 — Environment & Data Pipeline (2017)**:
  - Set up `uv` Python environment, convert `raw_data/2017` CSVs into canonical, item-aligned Parquet tables per area (`CN`, `CH`, `LC`, `MT`) and exam edition.
  - Run data audit: counts per `CO_PROVA`, cancelled items, score distributions, duplicate response patterns (sanity check: do identical response vectors always receive the exact same `NU_NOTA`?).
- [ ] **M1 — Full-Population Reference Calibration (2017)**:
  - Implement 3PL conditional MLE + EAP scorer + differentiable EAP score-matching on 2017 `MT` (cleanest single 45-item exam) first, then extend to `CN`, `CH`, `LC`.
  - Verify score reconstruction error against official INEP `NU_NOTA_*`.
- [ ] **M2 — Biased-Subsample Benchmark & Method Iteration**:
  - Build standardized biased-sampling benchmark harness.
  - Compare Baselines A/B vs. Score-Matching C vs. Hybrid/Deconvolved D across sample sizes and bias strengths.
- [ ] **M3 — Multi-Year Generalization & Official Parameter Ground-Truth Audit**:
  - Download additional years from `gs://enem-microdados-pristinos/` (including post-2020 editions where INEP began publishing official `NU_PARAM_A`, `NU_PARAM_B`, `NU_PARAM_C` in `ITENS_PROVA`) to validate recovered parameters directly against INEP's exact BNI item parameters across years.
