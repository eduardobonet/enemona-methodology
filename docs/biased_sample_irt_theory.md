# Biased-Sample IRT Theory: Extracting 3PL Item Parameters & Confidence Intervals from Self-Selected Answer Sheets

## 1. The Operational Problem (Responses-Only, High-Score Bias)

INEP releases ENEM microdata 1–2 years after each exam. Immediately after the exam, the **only** data available to a collaborative platform (like *Quero Minha Nota*) is a binary response matrix:

$$U \in \{0, 1\}^{N \times J}, \qquad J = 45 \text{ items per area}$$

submitted by a **self-selected subset** of test-takers — with **no official `NU_NOTA` scores** and **no known anchor items**.

Because self-selected users of online score calculators skew heavily toward motivated, private-school, and prep-course (*cursinho*) students, the sample's latent proficiency distribution is **selection-biased**:

$$g_{\text{sample}}(\theta) = \frac{g_{\text{pop}}(\theta)\, s(\theta)}{\int_{-\infty}^{\infty} g_{\text{pop}}(t)\, s(t)\, dt}$$

where $g_{\text{pop}}(\theta)$ is the true national ENEM proficiency distribution and $s(\theta) = P(\text{participates} \mid \theta)$ is an unknown, monotonically increasing selection probability (typically small for $\theta < 0$ and large for $\theta > 0.5$).

**Core Question**: *Given only $U$ from a high-score-biased sample (and optional historical ENEM priors / lightweight demographics), with what confidence interval can we recover INEP's true 3PL parameters $(a_i, b_i, c_i)$?*

---

## 2. Three Layers of Error & Identifiability Limits

Any realistic confidence interval for $(\hat{a}_i, \hat{b}_i, \hat{c}_i)$ in the responses-only biased setting must account for **three distinct mathematical error layers**:

$$\text{Total Error} = \underbrace{\text{Layer 1: Scale/Location Indeterminacy }(\alpha, \beta)}_{\text{Structural / Unidentifiable from } U \text{ alone}} \;+\; \underbrace{\text{Layer 2: Latent-Shape Misspecification}}_{\text{Bias from assuming } \theta \sim \mathcal{N}(0,1)} \;+\; \underbrace{\text{Layer 3: Sampling Variance (Cramér–Rao)}}_{\text{Explodes on low-}b \text{ items under high-}\theta \text{ bias}}$$

### Layer 1: Affine Scale Indeterminacy (Hard Theoretical Limit of Pure $U$)
Under the 3PL model with $D = 1.7$:

$$P(U_{ij} = 1 \mid \theta_j; a_i, b_i, c_i) = c_i + \frac{1 - c_i}{1 + \exp\big(-D\, a_i (\theta_j - b_i)\big)}$$

For **any** affine rescaling $(\alpha > 0, \beta \in \mathbb{R})$, define:

$$\theta_j' = \alpha\,\theta_j + \beta, \qquad b_i' = \alpha\, b_i + \beta, \qquad a_i' = \frac{a_i}{\alpha}, \qquad c_i' = c_i$$

Then $a_i'(\theta_j' - b_i') = a_i(\theta_j - b_i)$ identically! Thus the marginal likelihood $P(U)$ is **strictly invariant** under $(\alpha, \beta)$ if the latent density $g(\theta)$ is transformed accordingly to $g'(\theta') = \frac{1}{\alpha} g((\theta' - \beta)/\alpha)$.

**Key Consequences**:
1. From a single year's response matrix $U$ **alone** (with unknown $g_{\text{sample}}$), $(a_i, b_i)$ are **only identifiable up to an unknown global shift $\beta$ and stretch $\alpha$**.
2. **$c_i$ (guessing) is strictly scale-invariant** — it does not depend on $(\alpha, \beta)$ at all.
3. **Relative item ordering and discrimination ratios** ($a_i / a_k$ and $(b_i - b_k) / \sigma_b$) ARE identifiable from $U$ alone, provided Layer 2 (shape misspecification) is controlled.
4. **Fixed-effects (JML) 3PL is fundamentally unidentified**: San Martín, González & Tuerlinckx (2015, *Psychometrika*) formally proved that estimating person abilities $\theta_j$ as fixed parameters jointly with $(a_i, b_i, c_i)$ makes the 3PL model non-identifiable. Marginalizing over a latent density $g(\theta)$ (MML / Bayesian hierarchical) is mathematically mandatory.

---

### Layer 2: Nonlinear Distortion from Misspecified $g(\theta)$ (Why Naive `mirt` Fails)
Standard MML-EM (Bock & Aitkin, 1981; `mirt` default) fixes $g(\theta) = \mathcal{N}(0, 1)$ on whatever sample is fed in. Under a high-score-biased sample, $g_{\text{sample}}(\theta)$ is not merely shifted and narrowed — it is **asymmetrically left-truncated / skewed** (e.g., sharp drop-off below $\theta = 0$, long right tail).

Forcing $\mathcal{N}(0,1)$ onto a non-normal, left-truncated sample produces **nonlinear** distortion (Woods & Lin, 2009; Azevedo, Bolfarine & Andrade, 2011; Jiang et al., 2026):
- The EM E-step forces the estimated posterior distribution of $\theta$ to look symmetric and Gaussian, compressing the upper tail and artificially stretching the lower tail.
- Consequently, $b_i$ is warped nonlinearly across the difficulty spectrum (producing the exact U-shaped tail residual seen in Bonet, 2015, Fig. 2.7), $a_i$ is biased upward or downward depending on skewness, and $c_i$ absorbs tail mismatch.

**Solution from Psychometrics**: Replace the rigid $\mathcal{N}(0,1)$ prior during MML-EM with a **flexible latent density estimator**:
- **Davidian-Curve IRT (DC-IRT)** (Woods & Lin, 2009): Smooth semi-parametric polynomial-exponential density $g(\theta) = P_k(\theta)^2 \phi(\theta)$ ($k = 2\text{–}6$). Proven to sharply reduce bias and RMSE in 3PL under skewed/bimodal/truncated traits.
- **Ramsay-Curve IRT (RC-IRT)** (Woods, 2006) / **Empirical Histogram MML (EHM)** (Bock & Aitkin, 1981; Mislevy, 1984): Non-parametric quadrature weights updated at each EM step.
- **Skew-Normal / Truncated-Normal Latent Density** (Azevedo et al., 2011; Bazán et al., 2023): Low-dimensional parametric asymmetric prior well matched to ENEM's empirical proficiency shape.

---

### Layer 3: Fisher Information & Exact Cramér–Rao Confidence Intervals (Thissen & Wainer, 1982)

Even if $(\alpha, \beta)$ and $g_{\text{sample}}(\theta)$ were known **exactly**, finite-sample statistical uncertainty imposes a **hard lower bound** on parameter confidence intervals via the $3 \times 3$ item Fisher Information Matrix (Lord, 1980; Thissen & Wainer, 1982):

$$\mathcal{I}_i(a_i, b_i, c_i) = N \int_{-\infty}^{\infty} \frac{g_{\text{sample}}(\theta)}{P_i(\theta)\, Q_i(\theta)} \, \nabla P_i(\theta)\, \nabla P_i(\theta)^\top \, d\theta$$

where $Q_i(\theta) = 1 - P_i(\theta)$, $\sigma_i(\theta) = \big(1 + e^{-D a_i (\theta - b_i)}\big)^{-1}$, and the Jacobian components are:

$$\frac{\partial P_i}{\partial a_i} = (1 - c_i)\, \sigma_i(1 - \sigma_i)\, D(\theta - b_i), \qquad \frac{\partial P_i}{\partial b_i} = -(1 - c_i)\, \sigma_i(1 - \sigma_i)\, D a_i, \qquad \frac{\partial P_i}{\partial c_i} = 1 - \sigma_i(\theta)$$

#### The Core Asymmetry Under High-Score Bias
Notice the derivative with respect to the guessing parameter $c_i$:

$$\frac{\partial P_i}{\partial c_i} = 1 - \sigma_i(\theta) = \frac{1}{1 + \exp\big(+D a_i (\theta - b_i)\big)}$$

- When $\theta \gg b_i$ (**easy item, high-score sample**), $1 - \sigma_i(\theta) \approx e^{-D a_i (\theta - b_i)}$ vanishes **exponentially**!
- Because $\frac{\partial P_i}{\partial b_i}$ and $\frac{\partial P_i}{\partial c_i}$ have opposite signs and strongly overlap, $\mathcal{I}_{bc}$ is strongly negative. When $\mathcal{I}_{cc} \to 0$, inverting $\mathcal{I}_i$ causes **collinear blow-up of BOTH $\text{SE}(c_i)$ AND $\text{SE}(b_i)$** — Thissen & Wainer's (1982) classic finding that *"estimating $c$ wreaks havoc with the accuracy of $b$"*.
- Conversely, when $\theta \lesssim b_i$ (**hard item, high-score sample**), high-scoring students sit right on the inflection point AND lower asymptote of the ICC — so **hard items are actually estimated MORE accurately under high-score bias than under an unbiased sample!**

#### Quantitative 95% Confidence Interval Floors ($N = 5{,}000$, $a = 1.2$, $c = 0.20$, $D = 1.7$)

Computed via numerical integration of $\mathcal{I}_i^{-1}$ (known-$\theta$ Cramér–Rao floor; marginal responses-only SEs are $\approx 1.15\text{–}1.4\times$ larger due to finite-test-length $\theta$ uncertainty with $J = 45$ items). Here:
- **Unbiased**: $\theta \sim \mathcal{N}(0, 1)$ ($\mu = 0.00, \sigma = 1.00, P(\theta < 0) = 50.0\%$)
- **Moderate bias**: $g_{\text{sample}}(\theta) \propto \phi(\theta)\,\sigma(1.8(\theta - 0.5))$ ($\mu = +0.75, \sigma = 0.80, P(\theta < 0) = 16.8\%$)
- **Strong bias**: $g_{\text{sample}}(\theta) \propto \phi(\theta)\,\sigma(3.0(\theta - 1.0))$ ($\mu = +1.22, \sigma = 0.66, P(\theta < 0) = 3.0\%$)
- **MAP (Empirical-Bayes Prior)**: Adds historical ENEM-like prior precision $\mathcal{I}_{\text{prior}}$ with $c \sim \text{Beta}(5, 20)$ (mean $0.20$, SD $0.078$), $\text{SD}(a) \approx 0.5$, $\text{SD}(b) \approx 1.5$.

| Sampling Regime | Item Difficulty $b$ | **Unregularized MLE** ($\pm 1.96\,\text{SE}$) | | | **MAP w/ Beta Prior on $c$** ($\pm 1.96\,\text{SE}$) | | |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| | | $\pm a$ | $\pm b$ | $\pm c$ | $\pm a$ | $\pm b$ | $\pm c$ |
| **Unbiased** $\mathcal{N}(0,1)$ | $-1.5$ (easy) | $\pm 0.144$ | $\pm 0.206$ | $\pm 0.142$ | $\pm 0.127$ | $\pm 0.160$ | $\pm 0.104$ |
| | $-0.5$ | $\pm 0.123$ | $\pm 0.105$ | $\pm 0.057$ | $\pm 0.119$ | $\pm 0.100$ | $\pm 0.053$ |
| | $+0.5$ | $\pm 0.136$ | $\pm 0.072$ | $\pm 0.030$ | $\pm 0.133$ | $\pm 0.071$ | $\pm 0.029$ |
| | $+1.5$ (hard) | $\pm 0.198$ | $\pm 0.088$ | $\pm 0.019$ | $\pm 0.194$ | $\pm 0.088$ | $\pm 0.019$ |
| **Moderate bias** ($\mu=+0.75$) | $-1.5$ (easy) | $\pm 0.236$ | **$\pm 0.721$** | **$\pm 0.728$** | $\pm 0.175$ | $\pm 0.252$ | $\pm 0.149$ |
| | $-0.5$ | $\pm 0.156$ | $\pm 0.241$ | $\pm 0.182$ | $\pm 0.130$ | $\pm 0.166$ | $\pm 0.117$ |
| | $+0.5$ | $\pm 0.138$ | $\pm 0.110$ | $\pm 0.064$ | $\pm 0.131$ | $\pm 0.102$ | $\pm 0.059$ |
| | $+1.5$ (hard) | $\pm 0.169$ | $\pm 0.073$ | $\pm 0.031$ | $\pm 0.165$ | $\pm 0.072$ | $\pm 0.030$ |
| **Strong bias** ($\mu=+1.22$) | $-1.5$ (easy) | $\pm 0.396$ | **$\pm 2.580$** | **$\pm 3.306$** | $\pm 0.287$ | **$\pm 0.496$** | $\pm 0.153$ |
| | $-0.5$ | $\pm 0.220$ | **$\pm 0.583$** | **$\pm 0.568$** | $\pm 0.157$ | $\pm 0.214$ | $\pm 0.147$ |
| | $+0.5$ | $\pm 0.162$ | $\pm 0.197$ | $\pm 0.142$ | $\pm 0.137$ | $\pm 0.148$ | $\pm 0.103$ |
| | $+1.5$ (hard) | $\pm 0.169$ | $\pm 0.090$ | $\pm 0.051$ | $\pm 0.162$ | $\pm 0.086$ | $\pm 0.048$ |

*(Scale with sample size as $\propto \sqrt{5000 / N}$ for MLE; MAP intervals shrink toward data-dominated widths as $N \to \infty$.)*

**Three Immediate Takeaways from the Table**:
1. **Unregularized 3PL MLE is unusable on easy items under high-score bias**: At $b = -1.5$ and $N = 5{,}000$, $\pm b = \pm 2.58$ ($\pm 258$ ENEM points!) and $\pm c = \pm 3.31$. Even at $N = 50{,}000$, MLE still has $\pm b \approx \pm 0.82$ ($\pm 82$ ENEM points) on easy items!
2. **An Empirical-Bayes prior on $c_i$ is mandatory** (Swaminathan & Gifford, 1986; Feuerstahler & Waller, 2016): Anchoring $c_i$ with a $\text{Beta}$ prior fitted to historical ENEM `NU_PARAM_C` breaks the $b$-$c$ collinearity, cutting easy-item $\pm b$ by **>5×** ($\pm 2.58 \to \pm 0.50$) while barely affecting hard items (where data overwhelms the prior).
3. **Heteroskedastic precision across the exam**: In any real biased-sample deployment, **hard items ($b > 0$) have tight CIs ($\pm 0.07\text{–}0.15$ in $b$)** while **easy items ($b < -0.5$) have inherently wide CIs** — which is actually **good news for high-scoring students** (whose scores depend most on medium/hard items), but explains why low-scoring students have wider prediction intervals!

---

## 3. Solving Layer 1: Anchoring the ENEM Scale $(\alpha, \beta)$ Without Official Scores

Because $U$ alone cannot identify $(\alpha, \beta)$, any responses-only estimator must choose an **anchoring strategy**. The choice of anchor directly sets the floor of our global scale confidence interval:

### Strategy 1: Zero User Metadata — Empirical-Bayes Item-Bank Matching
- Using historical INEP official parameters (`ITENS_PROVA` from 2020–2023+), each ENEM subject area (`MT`, `CN`, `CH`, `LC`) has a known empirical distribution of item parameters: mean $\mu_{b,\text{area}}$, variance $\sigma_{b,\text{area}}^2$, and discrimination scale $\mu_{\log a,\text{area}}$.
- After fitting flexible-density MML (Davidian / EHM / skew-normal) on the biased sample (with $\theta_{\text{sample}}$ normalized to arbitrary mean 0, SD 1), we solve for $(\alpha, \beta)$ so the estimated 45-item set matches the historical area item-bank moments (or equivalently, place a hierarchical empirical-Bayes prior $b_i \sim \mathcal{N}(\mu_{b,\text{area}}, \sigma_{b,\text{area}}^2)$ and $\log a_i \sim \mathcal{N}(\mu_{\log a}, \sigma_{\log a}^2)$ while leaving the sample's latent mean $\mu_\theta$ and variance $\sigma_\theta^2$ **free**!).
- **Theoretical Scale CI Floor**: Because a single exam has only $J = 45$ items drawn from the BNI (and exam difficulty varies year-to-year!), the standard error of the 45-item mean difficulty is at least $\text{SE}(\bar{b}) \ge \sigma_b / \sqrt{45} \approx 1.0 / 6.7 \approx 0.15$ ($\approx \pm 30$ ENEM points at 95% CI, plus true year-to-year exam difficulty drift!).
- **Key insight**: This is a **fundamental information-theoretic floor** for pure responses-only estimation with zero user covariates — unless the platform knows something about *who* its users are!

### Strategy 2: Zero User Metadata — Joint Parametric Selection-Model MML
- Suppose we know the national ability distribution $g_{\text{pop}}(\theta)$ from previous years' ENEM microdata, and model the biased sample density explicitly as:
  $$g_{\text{sample}}(\theta; \gamma) = \frac{g_{\text{pop}}(\theta)\, \sigma(\gamma_0 + \gamma_1 \theta)}{Z(\gamma)}$$
- Can $(\gamma_0, \gamma_1)$ be identified jointly with $(a_i, b_i, c_i)$ from $U$ alone?
  - *Strictly speaking*: Only weakly via the **non-Gaussian shape** (skewness/truncation curvature) induced by $\sigma(\gamma_0 + \gamma_1 \theta)$ on $g_{\text{pop}}$, AND via the empirical-Bayes item priors from Strategy 1! Without item priors, shifting $\theta$ and shifting $b_i$ are nearly confounded whenever $g_{\text{sample}}$ is approximately Gaussian.
  - *Combined with Strategy 1 (Bayesian hierarchical item priors + parametric selection model)*: Much better behaved than naive $\mathcal{N}(0,1)$ MML — directly testable against 2020 ground truth!

### Strategy 3: Lightweight User Metadata — Why Naive Covariate Anchoring Still Fails (Within-Cohort MNAR Bias!)

Remember from Bonet (2015, Chapter 3) that *Quero Minha Nota* collected `TP_ESCOLA` (public vs. private), `SG_UF`, `CO_MUNICIPIO`, `CO_ESCOLA`, and `TP_ST_CONCLUSAO`.

At first glance, this suggests **IPW / Post-Stratification** (Asparouhov & Muthén, 2005) or **Naive Covariate-Anchored Latent Regression** ($\theta_j \mid \mathbf{x}_j \sim \mathcal{N}(\mu_{\mathbf{x}_j}, \sigma_{\mathbf{x}_j}^2)$ using prior-year school/stratum means). **However, both rely on an Ignorability / MAR assumption that is violated in practice:**

$$P(S = 1 \mid \theta, \mathbf{x}) \neq P(S = 1 \mid \mathbf{x}) \qquad \text{(Within-Cohort MNAR Selection)}$$

Even **within the exact same school or demographic cohort**, students willing to enter 180 answers into an online estimator right after ENEM are more anxious, competitive, and prepared than peers who do not submit:

$$E[\theta \mid \mathbf{x}, S = 1] = \mu_{\mathbf{x}} + \Delta(\mathbf{x}), \qquad \Delta(\mathbf{x}) > 0$$

Worse, $\Delta(\mathbf{x})$ is **heterogeneous across strata**:
- In an elite private school where 50% of students submit, $\Delta(\mathbf{x})$ is modest ($\approx +0.2\text{–}0.3$ SD).
- In an under-resourced public school where only the top 2% submit, $\Delta(\mathbf{x})$ is huge ($\approx +1.0\text{–}1.5$ SD).
- Naive IPW upweights those rare top-2% public-school submitters as if they represented the entire public school population — **still leaving a large positive bias $\sum_{\mathbf{x}} P_{\text{pop}}(\mathbf{x})\,\Delta(\mathbf{x}) > 0$**! Naive school-mean anchoring pulls estimated abilities down, making items look artificially easy.

#### How to Unconfound Within-Cohort MNAR Bias
Drawing on Heckman-style selection models in IRT (Holman & Glas, 2005; Moustaki & O'Muircheartaigh, 2000; Köhler, Pohl & Carstensen, 2015) and multi-year calibration:

1. **Heckman / Inverse-Mills Participation-Rate Unconfounding (Single-Year Identifiable!)**:
   - Let $\pi_t(\mathbf{x}) = n_{\text{submitted}}(\mathbf{x}) / N_{\text{INEP}}(\mathbf{x})$ be the **observed participation rate** of school/stratum $\mathbf{x}$ on the platform (known from historical school enrollment / ENEM taker counts!).
   - Under a latent-index selection model within stratum $\mathbf{x}$ ($\theta \mid \mathbf{x} \sim \mathcal{N}(\mu_{\mathbf{x}}, \sigma_{\mathbf{x}}^2)$ and submission propensity correlated with $\theta$ at $\rho \in [0, 1]$), the conditional mean of submitters follows the **Inverse Mills Ratio** $\lambda(z) = \phi(z) / (1 - \Phi(z))$:
     $$E[\theta \mid \mathbf{x}, S = 1] = \mu_{\mathbf{x}} + \rho\, \sigma_{\mathbf{x}}\, \lambda\!\Big(\Phi^{-1}\!\big(1 - \pi_t(\mathbf{x})\big)\Big)$$
   - **Key identification property**: Because schools with *high* participation $\pi_t$ (e.g., viral adoption or cursinho partnership) and schools with *low* participation $\pi_t$ take the **exact same 45 items**, the slope of estimated ability against $\sigma_{\mathbf{x}}\,\lambda(\Phi^{-1}(1 - \pi_t(\mathbf{x})))$ (controlling for prior-year $\mu_{\mathbf{x}}$) **directly identifies $\rho$ within the same year!**
2. **Cross-Year Platform-to-Platform Extrapolation**:
   - Once the platform has $\ge 1$ prior year ($t - 1$) whose microdata or verified official scores are released, we directly measure the empirical within-cohort selection curve $s_{t-1}(\theta \mid \mathbf{x})$ and offset $\hat{\Delta}_{t-1}(\mathbf{x})$ (or $\hat{\rho}_{t-1}$).
   - For year $t$, we project $g_{\text{platform}, t}(\theta)$ by combining (a) the observed demographic composition shift between year $t-1$ and year $t$ (Oaxaca-Blinder / post-stratification) and (b) the calibrated Heckman offset $\hat{\rho}_{t-1}\,\sigma_{\mathbf{x}}\,\lambda(\Phi^{-1}(1 - \pi_t(\mathbf{x})))$.
   - *Residual uncertainty*: Year-to-year drift in $\rho_t$ (e.g., changing marketing channels) must be propagated into the global scale confidence interval!

---

## 4. Data Integrity & Adversarial / Fake Submissions (Contamination Layer)

In real self-input platforms, **a submitted scoresheet is not guaranteed to be a genuine exam response**. Even 10–15% contaminated sheets severely bias 3PL item parameters (especially inflating $c_i$ and crushing $a_i$).

### Real-World Contamination Taxonomy
1. **Booklet-color / foreign-language misselection (`CO_PROVA` / `TP_LINGUA` errors)**: Student took *Amarela* but left the dropdown on *Azul* (or picked English instead of Spanish). Canonical item mapping becomes a random permutation ($\approx 20\%$ hit rate uniformly across easy and hard items).
2. **Off-by-one transcription shifts**: Skipping one row when typing 45 letters shifts all subsequent answers by $\pm 1$.
3. **Troll / low-effort / curiosity clicks**: All-`A`, periodic `ABCDE`, random clicking, or ultra-fast submission (< 20s) just to inspect the UI.
4. **"What-if" / hypothetical / synthetic probing**: Users copying the unofficial answer key or toggling answers to test *"what score would 42/45 get?"* — these violate local independence and distort item correlations!

### Layered Defense Architecture (Pre-Calibration Hygiene + Robust Mixture IRT)
1. **Behavioral & Deterministic Pre-Filters** (quarantine from calibration, still show user their estimate!):
   - *First-commit rule*: Only a user's initial complete submission (per account/session/device) enters the calibration pool; edits / "what-if" replays are excluded from parameter estimation.
   - *Raw-letter multi-booklet alignment check*: Because we collect raw letters `A–E` (not just 0/1), score every sheet against **all 4 booklet keys + both foreign languages** (and $\pm 1$ position shifts). If an alternate booklet yields dramatically higher score ($z > 4$), flag/auto-quarantine the color mismatch!
   - *Low-entropy / speed filter*: Exclude longstring (`AAAA...`), periodic (`ABCDE...`), incomplete, or impossible-speed entries.
2. **Person-Fit Diagnostics** (Drasgow, Levine & Williams, 1985; Snijders, 2001):
   - Compute the **Snijders-corrected $l_z^*$ person-fit statistic** (correcting $l_z$ for estimation variance of $\hat{\theta}$). Extreme negative $l_z^*$ flags random/mismatched sheets; extreme anomalous patterns flag synthetic probing.
3. **Contamination-Mixture 3PL MML (Automatic Soft Downweighting)**:
   - Model the observed submission pool explicitly as a two-component mixture (genuine examinees vs. aberrant/contaminant responses):
     $$P(\mathbf{y}_j) = (1 - \epsilon) \int \prod_{i=1}^{J} P_i(\theta)^{y_{ij}} Q_i(\theta)^{1 - y_{ij}} g_{\text{sample}}(\theta)\, d\theta \;+\; \epsilon\, P_{\text{contam}}(\mathbf{y}_j)$$
     where $P_{\text{contam}}(\mathbf{y}_j)$ captures uniform random guessing ($p \approx 0.20$) and/or extreme synthetic patterns.
   - In the EM E-step, each submission receives a smooth posterior genuineness weight $w_j^{\text{clean}} = P(\text{genuine} \mid \mathbf{y}_j) \in [0, 1]$ — automatically downweighting fake/corrupted sheets without brittle hard cutoffs!

---

## 5. Computing Honest Confidence Intervals (Not Overconfident Wald SEs)

Standard psychometric software (`mirt`, `BILOG-MG`) computes asymptotic Wald standard errors from the observed/expected Hessian (e.g., Louis's method or Supplemented EM). Under a high-score-biased responses-only sample, **naive Wald CIs severely undercover true parameter error** for four reasons:
1. **Boundary non-regularity**: When $c_i \to 0$ or $a_i$ hits bounds on easy items, the likelihood is non-quadratic.
2. **Ignored latent-density & contamination uncertainty**: Treating $g_{\text{sample}}(\theta)$ and $\epsilon$ as known ignores uncertainty in selection-curve and contamination estimates.
3. **Ignored scale-anchor & MNAR-offset uncertainty**: Wald SEs condition on fixed $(\mu_\theta, \sigma_\theta)$, hiding both global $(\alpha, \beta)$ drift and uncertainty in $\rho_t$ / $\Delta(\mathbf{x})$!

**Recommended Uncertainty Quantification Protocol (to validate on 2020 ground truth)**:
- **Parametric / Nonparametric Bootstrap** (or **Full Bayesian Posterior Credible Intervals** via Laplace / SVI / HMC) over the **joint** model (item parameters + latent density + contamination weight + MNAR scale-anchor uncertainty).
- **Explicit CI Coverage Calibration Audit on ENEM 2020**: Because ENEM 2020 provides exact official `(NU_PARAM_A, NU_PARAM_B, NU_PARAM_C)`, we will measure **empirical 95% CI coverage** (does the 95% CI actually contain INEP's true $a_i, b_i, c_i$ ~95% of the time across items and repeated biased + contaminated draws?) alongside CI width, bias, and RMSE — stratified by easy ($b < -0.5$), medium ($-0.5 \le b \le 0.5$), and hard ($b > 0.5$) items!

---

## 6. Summary of Candidate Responses-Only Estimators to Benchmark on ENEM 2020

Once 2020 microdata (with official `NU_PARAM_A/B/C`) is ready, benchmark across both **within-cohort MNAR selection bias** AND **injected fake/corrupted sheet contamination (0%, 5%, 15%)**:

1. **R1 — Standard $\mathcal{N}(0,1)$ MML-EM (2015 Baseline)**: Unregularized 3PL MML with fixed $\mathcal{N}(0,1)$ prior.
2. **R2 — Empirical-Bayes Regularized 3PL MML + Flexible Density**: Historical Beta prior on $c_i$ + Davidian / Empirical Histogram / Skew-Normal density.
3. **R3 — Free-Location/Scale Hierarchical Empirical-Bayes MML (Zero-Metadata Anchor)**: Anchors metric to historical ENEM item-bank parameter moments.
4. **R4 — Naive IPW / Covariate-Anchored MML (MAR Control)**: Demonstrates how ignoring within-cohort MNAR $\Delta(\mathbf{x})$ still leaves systematic bias.
5. **R5 — Heckman / Participation-Rate MNAR-Adjusted Latent Regression MML**: Unconfounds within-cohort selection via Inverse Mills Ratio $\rho\,\sigma_{\mathbf{x}}\,\lambda(\Phi^{-1}(1 - \pi_t(\mathbf{x})))$ and/or cross-year calibrated $\hat{\Delta}_{t-1}(\mathbf{x})$.
6. **R6 — Robust Contamination-Mixture 3PL MML + Multi-Booklet Alignment Filter**: Wraps R2–R5 with automated booklet-mismatch quarantine, Snijders $l_z^*$ diagnostics, and a $(1-\epsilon)/\epsilon$ genuine-vs-contaminant mixture EM.
