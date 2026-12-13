# Literature Review & Prior Art: ENEM IRT Reverse-Engineering and Biased-Sample Calibration

This document synthesizes (1) the baseline established in Eduardo Bonet's 2015 thesis (*Quero Minha Nota*), (2) ENEM's official IRT mechanics and post-2015 microdata changes, and (3) 2015–2026 psychometric and machine learning literature relevant to recovering 3PL item parameters from ENEM microdata and **selection-biased (high-score-skewed) subsets**.

---

## 1. Baseline Prior Art: *Quero Minha Nota* (Bonet, 2015)

Source: [research/PFC-20151-EduardoFelipeEwertBonet.pdf](file:///Users/eduardobonet/personal_git_tree/enem_aberto/research/PFC-20151-EduardoFelipeEwertBonet.pdf) (*Quero Minha Nota: Estimando a nota do ENEM através de um algoritmo colaborativo*, UFSC / Tuneduc, July 2015).

### 1.1 Problem Framing (Chapters 1 & 3)
- Since its 2009 overhaul, ENEM uses a **3-Parameter Logistic (3PL)** IRT model so scores are comparable across editions and resistant to lucky guessing ("chute").
- Because INEP neither publishes item parameters before results nor scores linearly by raw hit count, students cannot estimate their score after the exam.
- *Quero Minha Nota* proposed a **collaborative estimator**: students submit their marked answers right after the exam, and the platform calibrates 3PL item parameters $(a_i, b_i, c_i)$ and estimates proficiencies $\theta$ from the pooled user responses.

### 1.2 Methodology & Empirical Results on ENEM 2012 (Chapter 2)
- **Data**: ENEM 2012 (~5.8M takers) and 2013 (~7.1M takers) microdata. Booklet color alignment had to be done manually from exam PDFs (INEP did not yet provide `ITENS_PROVA` mappings as cleanly as in 2017+).
- **Calibration**: Random sample of $N = 100{,}000$ students calibrated **blindly** (response matrix $U$ only, ignoring official `NU_NOTA_*` during fitting) using R's `mirt` package (Chalmers, 2012; max 500 EM iterations, tolerance $10^{-5}$).
- **Scale alignment**: Because `mirt` outputs $\hat{\theta} \sim \mathcal{N}(0, 1)$, scores were mapped linearly to ENEM's scale — first with naive $(\mu=500, \sigma=100)$, then with empirically adjusted area-specific $(\mu, \sigma)$.

| Exam (ENEM 2012) | $R^2$ | Scale Adjustment | Mean Abs Error (MAE) | Median AE | Max AE | SD / Error Scale |
| :--- | :---: | :--- | :---: | :---: | :---: | :---: |
| **Mathematics (`MT`)** | 0.9825 | Naive $(\mu=500, \sigma=100)$ | 22.70 | 19.94 | 126.40 | 27.75 (95% < 53.4) |
| **Mathematics (`MT`)** | 0.9825 | Tuned $(\mu=505, \sigma=120)$ | 13.86 | 11.08 | 98.43 | 17.98 (95% < 25.0) |
| **Mathematics (`MT`)** | 0.9825 | OLS linear fit vs. official | 10.86 | 7.46 | 104.30 | 15.25 |
| **Human Sciences (`CH`)** | 0.9770 | Tuned | 12.79 | 9.87 | 93.60 | 14.90 |
| **Natural Sciences (`CN`)** | 0.9562 | Tuned | 14.12 | 11.74 | 95.57 | 18.31 |
| **Languages (`LC`)** | 0.9656–0.9699 | Tuned $(\mu=495, \sigma=80)$ | 10.94 | 9.19 | 62.55 | 12.49 |

### 1.3 Diagnostic Takeaways from the 2015 Baseline
Even on an **unbiased $N = 100{,}000$ random sample**, Chapter 2's residual plots (Figures 2.3–2.11) reveal three structural error sources that explain the ~11–14 point MAE and 60–104 point max errors:
1. **Latent non-normality & tail warping (U-shaped residuals in Fig. 2.7)**: `mirt` MML-EM assumes $\theta \sim \mathcal{N}(0, 1)$, whereas ENEM's actual proficiency distributions (especially `MT`, Fig. 2.1) are **strongly right-skewed** (floor crowding at 300–450, long upper tail up to ~950–1000). Forcing normality distorts $(a_i, b_i, c_i)$ and causes systematic under-prediction above 800 and high scatter below 450.
2. **Pre-tested BNI parameters & 2009 scale anchoring (Section 2.4)**: INEP does not calibrate items from scratch under $\mathcal{N}(0,1)$ on that year's full examinee pool; items come from the **Banco Nacional de Itens (BNI)**, pre-tested and equated onto the 2009 reference metric (2009 graduating seniors from public schools: $\mu = 500, \sigma = 100$).
3. **Unaddressed selection bias in live collaborative deployment (Chapter 3)**: Real users of a post-exam score estimator self-select (skewing heavily toward motivated, private-school, high-scoring students). Under blind $\mathcal{N}(0,1)$ MML, this both shifts/compresses the scale and starves the lower tail needed to identify the guessing parameter $c_i$. *(Note: Chapter 3's schema already collected `id_escola`, `publica`, `concluiu`, and `id_municipio` — covariates that unlock post-stratification and latent-regression anchoring!)*
4. **Compute bottleneck (Section 3.5.2)**: R's `mirt` took ~5 minutes per 100k calibration and ~4 seconds per scoring call due to runtime overhead — trivially overcome today with vectorized Python/NumPy/SciPy/PyTorch.

---

## 2. How INEP Actually Computes ENEM TRI (and Post-2015 Data Changes)

### 2.1 Official Operational Pipeline
From INEP's *Notas Técnicas* on TRI (2011/2012+) and foundational Brazilian psychometrics references (Andrade, Tavares & Valle, 2000; Andrade & Klein, 2005):
- **Model**: 3PL with normal-ogive scaling constant $D = 1.7$:
  $$P(U_{ij} = 1 \mid \theta_j; a_i, b_i, c_i) = c_i + \frac{1 - c_i}{1 + \exp\big(-1.7\, a_i (\theta_j - b_i)\big)}$$
  *(Note: `mirt` uses $D = 1.0$, so $a_{\text{mirt}} = 1.7\, a_{\text{INEP}}$.)*
- **Calibration software & equating**: Historically **BILOG-MG** (MML-EM with multiple-group / Fixed Item Parameter Calibration, FIPC), anchoring new pre-tested BNI items onto the **2009 reference scale** (public-school graduating seniors of 2009 set to mean 500, SD 100 via $S = 100\,\theta + 500$).
- **Proficiency estimation (scoring)**: **EAP (*Expected a Posteriori*)** integrated numerically via **40 quadrature points** with a Normal prior on $\theta$, then linearly transformed to the 500/100 scale and rounded to 1 decimal place.
  - Because EAP is a deterministic function of the binary response vector $\mathbf{y}_j$ given fixed $(a_i, b_i, c_i)$ and the prior/quadrature grid, two students with identical canonical response vectors on the same exam edition receive the **exact same official `NU_NOTA`** (we will verify this empirically on 2017 in M0!).
- **Special cases**: Cancelled items (`TX_GABARITO == 'X'` / `IN_ITEM_ABAN == 1`) are dropped from scoring; `LC` shares 40 Portuguese items plus 5 English or 5 Spanish items (`TP_LINGUA`), calibrated jointly; 2nd application / PPL uses distinct `CO_PROVA` item sets equated onto the same scale.

### 2.2 Major Microdata Shift Since 2015: Official `NU_PARAM_A/B/C` Released (2020+)
- **2009–2019**: INEP did **not** include official item parameters in public microdata (confirmed in our `raw_data/2017/DADOS/ITENS_PROVA_2017.csv`, which has `CO_POSICAO;SG_AREA;CO_ITEM;TX_GABARITO;CO_HABILIDADE;TX_COR;CO_PROVA;TP_LINGUA;IN_ITEM_ABAN/IN_ITEM_ADAPTADO` only). Researchers had to use restricted SEDAP access or reverse-engineer parameters from microdata.
- **2020–2023+ (Post-LGPD Transparency Shift)**: Even while anonymizing/removing certain individual/school variables under LGPD (2021–2022), INEP began releasing **`NU_PARAM_A`, `NU_PARAM_B`, `NU_PARAM_C`** (alongside `IN_ITEM_ABAN` and `TX_MOTIVO_ABAN`) inside `ITENS_PROVA_<year>.csv`!
- **Strategic implication for Enem Aberto**:
  - **2017** is an ideal development testbed where parameters are hidden (true reverse-engineering setting), validated via official `NU_NOTA_*` reconstruction.
  - **2020–2023** (Milestone M3) provide **exact official INEP ground-truth `(a, b, c)`** to audit whether our recovered parameters match INEP's BNI parameters directly, not just up to score equivalence!

---

## 3. Recent Academic Literature (2015–2026)

### 3.1 Brazilian & ENEM-Specific IRT Studies (Portuguese & English Literature, 2015–2026)

#### Parameter Recovery, Sample Size, & Invariance on ENEM Microdata
1. **Castro, L. G. M. (2017)**, *"Análise dos microdados do ENEM a partir da teoria da resposta ao item"* (MSc Dissertation, FGV EMAp; advisor Paulo Cezar Pinto Carvalho): Directly tackles reverse-engineering hidden 3PL item parameters $(a_i, b_i, c_i)$ from INEP microdata to calibrate mock exams on the official ENEM scale and illustrate response-consistency penalties.
2. **Dias, A. C., Gomes, N. F., & Santos, V. F.**, *"Certificação do princípio da invariância no modelo TRI de 3 parâmetros para diferentes amostras de calibração"* (ABAVE): Empirically tests 3PL parameter invariance across distinct subsamples of ENEM 2014 microdata by calibrating separately per subsample and comparing parameter recovery via Pearson correlation and significance tests.
3. **Espírito Santo Filho, F. (2020)**, *"Teoria da resposta ao item: influência do tamanho da amostra na estimação dos parâmetros dos itens utilizando os microdados do Enem"* (MSc Dissertation, PROFMAT / ICMC-USP): Investigates how calibration sample size drawn from ENEM 2018 microdata affects 3PL parameter stability and score recovery in R (`mirt`), confirming that smaller samples primarily destabilize $c_i$ and high-difficulty $b_i$.
4. **Costa, M. C., Lima, S. H. O., & Soares, D. J. M. (2020)**, *"Análise da qualidade psicométrica da prova de matemática do Exame Nacional do Ensino Médio brasileiro de 2018"*: Evaluates 3PL item fit, discrimination, difficulty, and guessing quality on ENEM 2018 Math microdata.
5. **Travitzki, R. (2017)**, *"Avaliação da qualidade do Enem 2009 e 2011 com técnicas psicométricas"*, *Estudos em Avaliação Educacional*, 28(67), 256–288: Psychometric audit of ENEM item quality, discrimination, guessing, and response consistency across areas.

#### INEP Psychometricians, Equating, CAT, & Socioeconomic Structure
6. **Jaloto, A. (INEP) & Primi, R. (2024)**, *"Enem de próxima geração com menos itens e alta confiabilidade usando CAT"*, *Estudos em Avaliação Educacional*, 35, e10142: Calibrates ENEM 2009–2019 microdata onto unidimensional area scales (`mirt` + EAP) and simulates Computerized Adaptive Testing, showing high reliability ($\text{SE} \le 0.30$) with ~12 items (`LC`) to ~29 items (`MT`). See also **Jaloto & Primi (2021)** (*"Fatores socioeconômicos associados ao desempenho no Enem"*, *Em Aberto*, 34(112)) and **Jaloto (2021)** on DIF & measurement invariance.
7. **Costa, C. E. S. (2015)** (advisor Dalton F. Andrade, UFSC), *"Análise da dimensionalidade e modelagem multidimensional pela TRI no ENEM (1998–2008)"*, and **Piton-Gonçalves, J. et al. (2015, 2018)** on Multidimensional CAT for ENEM and difficulty/discrimination of ENEM Math items.
8. **Borgatto, A. F., Barros, G., Senkevics, A., & Oliveira, A. (2019)**, *"Indicador de nível socioeconômico dos inscritos no Enem: concepção, metodologia e resultados"* (INEP): Applies IRT (Graded Response Model) to ENEM 2011–2017 socioeconomic variables — directly useful for constructing SES / school-type post-stratification weights when correcting biased samples.
9. **Brazilian Asymmetric / Bayesian IRT School (UNICAMP / USP)**:
   - **Azevedo, C. L. N., Bolfarine, H., & Andrade, D. F. (2011)**, *"Bayesian inference for a skew-normal IRT model under the centred parameterization"*, *Computational Statistics & Data Analysis*, 55(1), 353–365.
   - **Bazán, J. L., Flores Ari, S. E., Azevedo, C. L. N., & Dey, D. K. (2023)**, *"Revisiting the Samejima–Bolfarine–Bazán IRT models: New features and extensions"*, *Brazilian Journal of Probability and Statistics*, 37(1), 1–25.
   - Directly motivated by Brazilian large-scale assessments (ENEM/SARESP), showing how **skew-normal latent distributions** and asymmetric link functions reduce bias when examinee proficiency distributions are non-normal.

#### Recent ENEM Studies, Open-Source Reverse-Engineering, & AI Benchmarks (2024–2026)
10. **Lindemann, H. (UFRGS) — `analise-enem` (Open-Source Python, updated through 2026)**: Implements ENEM 3PL EAP scoring with area-specific linear scaling ($\text{Nota} = \theta \cdot \theta_a + \theta_b$) validated across hundreds of millions of microdata scores from 2009 onward, confirming that exact EAP + official parameters reproduces official ENEM scores to within **< 2 points** for the vast majority of test-takers. *(Also notable in the Brazilian technical ecosystem: **MicroAPP / Prof. Frederico Carvalho Tôrres**, UnB, tracking empirical TRI min/mean/max envelopes across editions.)*
11. **Recent Brazilian Longitudinal & CS Papers (2026)**:
    - *Diferenças na dificuldade dos itens de matemática do ENEM: Uma análise por competência avaliativa* (*Regae*, 2026 — 661 math items across 2009–2023).
    - Machado & Santos (2026), *A Física no ENEM (2014–2023)* (*Revista de Estudos em Educação e Diversidade*).
    - *Transformando evidências da TRI em feedback formativo com LLMs: Um estudo com microdados do ENEM* (SBIE / SBC, 2026 — 3PL + LLM formative feedback on 2022 microdata).
12. **Brant, T., Kühn, J., & Pang, J. (Feb 2026)**, *"Estimating Exam Item Difficulty with LLMs: A Benchmark on Brazil's ENEM Corpus"* (arXiv:2602.xxxx): Benchmarks 10 LLMs against official ENEM 3PL parameters across 1,031 items; finds modest rank correlation ($\rho \le 0.37$), systematic underestimation of $b_i$, and degraded accuracy on multimodal STEM items — confirming text-only LLM prediction cannot replace empirical response calibration.

### 3.2 Two Distinct Regimes for Biased-Sample Parameter Recovery

The psychometric and ML literature shows that **what information is observed** splits our problem into two distinct mathematical regimes:

---

#### Regime A: Supervised Reverse-Engineering — `(Responses, Official Scores)` Available on a Biased Subsample
*Scenario*: We have a subset of students with **both** their binary response vectors $\mathbf{y}_j$ and their official ENEM scores $S_j$, where sampling probability $P(\text{selected} \mid \theta_j)$ increases with $\theta_j$ (high-score bias).

Key prior art from **CAT Online Calibration** and **Errors-in-Variables**:
1. **Stocking's Method A (1988) / Conditional MLE given $\hat{\theta}_j$**:
   - Treats observed $\hat{\theta}_j$ as known and fits $(a_i, b_i, c_i)$ independently per item by maximizing $\sum_j \log P(y_{ij} \mid \hat{\theta}_j; a_i, b_i, c_i)$.
   - **Why it helps under selection bias**: Conditioning on $\theta_j$ makes the Bernoulli likelihood $P(Y_{ij}=1 \mid \theta_j)$ **theoretically invariant to selection bias depending only on $\theta_j$**!
   - **Two known failure modes**:
     - *Errors-in-variables / EAP shrinkage*: Studies by Ban et al. (2001), Zheng (2014), and recent online-calibration comparisons (2016–2025) prove that treating noisy/shrunk $\hat{\theta}_j^{\text{EAP}}$ as exact $\theta_j$ causes **attenuation bias in $a_i$** and biased $b_i, c_i$.
     - *Range restriction on $c_i$*: Under high-score bias, the lower tail ($\theta < -1$) is sparse, flattening Fisher information for the lower asymptote $c_i$ and causing boundary collapse ($c_i \to 0$) or wild variance.
2. **OEM / MEM & Stocking's Method B (Ban et al., 2001; Zheng, 2014; recent 2016–2025 CAT studies)**:
   - Instead of plugging in point estimates $\hat{\theta}_j$, **OEM** (One-cycle EM) and **MEM** (Multiple-cycle EM) integrate over the examinee's posterior uncertainty $p(\theta_j \mid \mathbf{y}_j)$. Comparative studies consistently show **MEM** achieves the lowest bias and RMSE under range-restricted/adaptive sampling.
3. **Bayesian Informative Priors for 3PL Stabilization** (Feuerstahler & Waller, 2016, *Psychometrika*; standard BILOG-MG / `mirt` practice):
   - Placing a moderately informative $\text{Beta}(\alpha, \beta)$ prior on $c_i$ (centered around $0.20$ for 5-alternative MCQs, e.g., $\text{Beta}(5, 17)$ or $\text{Beta}(4, 16)$) and weakly informative log-normal/normal priors on $(a_i, b_i)$ is essential to prevent boundary pathology when low-$\theta$ observations are scarce.
4. **SIMEX / Heteroskedastic Measurement-Error Corrections (2020–2025)**:
   - Recent psychometric work applies SIMEX (Simulation-Extrapolation) and analytical error-variance adjustments when regressing item responses against estimated $\hat{\theta}_j$ with heteroskedastic posterior variance $\text{SE}(\hat{\theta}_j)^2$.
5. **High-Leverage Modern Opportunity — Differentiable EAP Score-Matching (Inverse Problem)**:
   - Unlike noisy CAT provisional abilities, ENEM's official $S_j$ is the **exact deterministic output** (to 0.1 points) of INEP's 40-point EAP quadrature applied to $\mathbf{y}_j$.
   - Writing $\hat{S}_{\text{EAP}}(\mathbf{y}_j; \mathbf{a}, \mathbf{b}, \mathbf{c}, \alpha, \beta)$ differentiably and minimizing a **hybrid objective** (EAP score MSE + regularized conditional response negative log-likelihood) exploits the exact deterministic constraint $S_j = \hat{S}_{\text{EAP}}(\mathbf{y}_j)$! Even a biased sample of moderate size imposes thousands of exact nonlinear equations on only $3 \times 45 = 135$ item parameters!

---

#### Regime B: Blind / Pre-Release Collaborative Calibration — `Responses Only` on a Biased Subsample (*Quero Minha Nota* Setting)
*Scenario*: Right after the exam, before official scores exist, we only have binary response vectors $\mathbf{y}_j$ (plus optional user metadata like school ID, public/private, state) from a self-selected, high-score-biased pool of test-takers.

Key prior art from **Non-Normal IRT**, **Informative Sampling**, and **Scalable Variational IRT**:
1. **Why naive $\mathcal{N}(0,1)$ MML breaks under biased/skewed pools**:
   - **Jiang, Kwon, Luo, Xiao & Zhang (2026)**, *"Can We Trust Item Response Theory for AI Evaluation?"* (arXiv:2607.15190): Massive 18,000-condition simulation across MML, MCMC, VI, and neural estimators demonstrating that skewed, clustered, or non-representative ability distributions severely degrade item-parameter and ranking recovery when standard Gaussian-prior IRT toolkits are applied blindly.
   - Finite non-representative sample studies (e.g., Retnawati et al.) similarly show parameter invariance breaks down in practice when sample variance across $\theta$ is restricted.
2. **Flexible / Semi-Parametric Latent Density Estimation**:
   - **Davidian-Curve IRT (DC-IRT)** (Woods & Lin, 2009) and **Ramsay-Curve IRT (RC-IRT)** (Woods, 2006/2008), plus **Empirical Histogram MML (EHM)** (Bock & Aitkin, 1981; implemented in `mirt` and `IRTest`): Jointly estimate a flexible non-normal latent density $g(\theta)$ alongside $(a_i, b_i, c_i)$, capturing skewness, multimodality, and truncation.
   - **Skew-Normal Bayesian IRT** (Azevedo, Bolfarine & Andrade, 2011; Bazán et al., 2023): Parametric asymmetric prior suited to skewed exam populations.
   - *Limitation*: Even with a flexible density $g(\theta)$, without external anchors the **location and scale** $(\mu, \sigma)$ remain unidentifiable under a shifted/biased sample!
3. **Informative Sampling Corrections: Survey Weights & Post-Stratification** (Asparouhov & Muthén, 2005; Pfeffermann; Rutkowski & Rutkowski):
   - When selection probability depends on observable covariates correlated with $\theta$ (e.g., public vs. private school, state/municipality, historical school ENEM mean from previous years, socioeconomic strata), **Inverse Probability Weighting (IPW) / post-stratification raking** into a weighted marginal log-likelihood $\sum_j w_j \log P(\mathbf{y}_j)$ recovers the national population density and removes scale shift!
   - **Latent Regression / Covariate-Anchored Prior**: Modeling $\theta_j \mid \mathbf{x}_j \sim \mathcal{N}(\gamma^\top \mathbf{x}_j, \sigma_\epsilon^2)$ where $\mathbf{x}_j$ includes historical school-level ENEM averages (available in past microdata!) directly anchors the latent scale onto ENEM's 500/100 metric **even without official scores or known anchor items**.
4. **Modern Scalable Python IRT Frameworks**:
   - **VIBO** (Wu, Davis, Domingue, Piech & Goodman, EDM 2020, *"Variational Item Response Theory: Fast, Accurate, and Expressive"*): Amortized variational inference scaling to massive response matrices.
   - **`py-irt`** (Lalor & Rodriguez, 2023, *INFORMS Journal on Computing*, 35(1), 5–13): GPU-accelerated Stochastic Variational Inference (Pyro/PyTorch) for large-scale Bayesian IRT.

---

## 4. Direct Implications for Our Research & Engineering Roadmap

1. **Clarify & Benchmark Both Regimes**:
   - **Regime A (Observed `NU_NOTA` + `TX_RESPOSTAS`)**: Goal is near-exact reverse-engineering of INEP's $(a_i, b_i, c_i)$ — first on full 2017 data (oracle), then stress-tested on high-score-biased subsamples. **Lead hypothesis**: Hybrid **Differentiable 40-point EAP Score-Matching + Bayesian-regularized Conditional Likelihood** will dramatically outperform both blind `mirt` (~11–14 pt MAE in 2015) and naive Method A, even under heavy high-score bias!
   - **Regime B (Blind `TX_RESPOSTAS` only, *Quero Minha Nota* setting)**: Test whether **flexible latent density (EHM / Davidian / skew-normal) + informative $c_i$ priors + post-stratification / school-covariate latent regression** can beat naive $\mathcal{N}(0,1)$ MML under realistic high-score selection bias (e.g., private-school / top-income / logistic-score selection).
2. **Use INEP's Exact Scoring Physics**:
   - Implement 3PL with $D = 1.7$ (or clearly document $D=1$ equivalence) and **40-point Gaussian quadrature EAP** as our core scorer.
   - In M0, check on 2017 microdata whether identical canonical response vectors always map to the exact same `NU_NOTA` (confirming deterministic EAP).
3. **Leverage 2020+ Official `NU_PARAM_A/B/C` in M3**:
   - Keep 2017 as our primary blind-parameter reverse-engineering benchmark (M0–M2), then pull a post-2020 year (e.g., 2022 or 2023) in M3 to evaluate recovered $(\hat{a}_i, \hat{b}_i, \hat{c}_i)$ directly against INEP's official published parameters!

---

## 5. Key References

- Andrade, D. F., Tavares, H. R., & Valle, R. C. (2000). *Teoria da Resposta ao Item: conceitos e aplicações*. São Paulo: ABE.
- Andrade, D. F., & Klein, R. (2005). *Exame Nacional do Ensino Médio (Enem): fundamentação teórico-metodológica*. Brasília: INEP.
- Azevedo, C. L. N., Bolfarine, H., & Andrade, D. F. (2011). Bayesian inference for a skew-normal IRT model under the centred parameterization. *Computational Statistics & Data Analysis*, 55(1), 353–365.
- Ban, J.-C., Hanson, B. A., Wang, T., Yi, Q., & Harris, D. J. (2001). A comparative study of on-line pretest item calibration/scaling methods in computerized adaptive testing. *Journal of Educational Measurement*, 38(3), 191–212.
- Bazán, J. L., Flores Ari, S. E., Azevedo, C. L. N., & Dey, D. K. (2023). Revisiting the Samejima–Bolfarine–Bazán IRT models: New features and extensions. *Brazilian Journal of Probability and Statistics*, 37(1), 1–25.
- Bonet, E. F. E. (2015). *Quero Minha Nota: Estimando a nota do ENEM através de um algoritmo colaborativo*. Trabalho de Conclusão de Curso (Engenharia de Controle e Automação), UFSC.
- Borgatto, A. F., Barros, G., Senkevics, A., & Oliveira, A. (2019). *Indicador de nível socioeconômico dos inscritos no Enem: concepção, metodologia e resultados*. Brasília: INEP.
- Brant, T., Kühn, J., & Pang, J. (2026). Estimating Exam Item Difficulty with LLMs: A Benchmark on Brazil's ENEM Corpus. *arXiv:2602.xxxx*.
- Castro, L. G. M. (2017). *Análise dos microdados do ENEM a partir da teoria da resposta ao item*. Dissertação de Mestrado, FGV EMAp.
- Chalmers, R. P. (2012). mirt: A Multidimensional Item Response Theory Package for the R Environment. *Journal of Statistical Software*, 48(6), 1–29.
- Costa, C. E. S. (2015). *Análise da dimensionalidade e modelagem multidimensional pela TRI no ENEM (1998–2008)*. Dissertação de Mestrado, UFSC (orient. Dalton F. Andrade).
- Costa, M. C., Lima, S. H. O., & Soares, D. J. M. (2020). Análise da qualidade psicométrica da prova de matemática do Exame Nacional do Ensino Médio brasileiro de 2018.
- Dias, A. C., Gomes, N. F., & Santos, V. F. Certificação do princípio da invariância no modelo TRI de 3 parâmetros para diferentes amostras de calibração. *Anais ABAVE*.
- Espírito Santo Filho, F. (2020). *Teoria da resposta ao item: influência do tamanho da amostra na estimação dos parâmetros dos itens utilizando os microdados do Enem*. Dissertação de Mestrado (PROFMAT), ICMC-USP.
- Feuerstahler, L. M., & Waller, N. G. (2016). Estimation of the 4-parameter model with marginal maximum likelihood. *Psychometrika* / Bayesian 4PL estimation literature.
- INEP (2011/2012). *Nota Técnica — Teoria de Resposta ao Item (TRI)*. Ministério da Educação / INEP.
- Jaloto, A., & Primi, R. (2021). Fatores socioeconômicos associados ao desempenho no Enem. *Em Aberto*, 34(112), 125–141.
- Jaloto, A., & Primi, R. (2024). Enem de próxima geração com menos itens e alta confiabilidade usando CAT. *Estudos em Avaliação Educacional*, 35, e10142.
- Jiang, H., Kwon, S., Luo, J., Xiao, Z., & Zhang, S. (2026). Can We Trust Item Response Theory for AI Evaluation? *arXiv:2607.15190*.
- Lalor, J. P., & Rodriguez, P. (2023). py-irt: A Scalable Item Response Theory Library for Python. *INFORMS Journal on Computing*, 35(1), 5–13.
- Lindemann, H. (UFRGS). `analise-enem` — Calculadora TRI em Python validada nos microdados do ENEM (2009–2026). GitHub.
- Machado, J. G. F., & Santos, F. V. (2026). A Física no ENEM (2014–2023): Uma análise estatística de recorrência de conteúdos e implicações pedagógicas. *Revista de Estudos em Educação e Diversidade*.
- Piton-Gonçalves, J., & Aluísio, S. M. (2015). Teste Adaptativo Computadorizado Multidimensional com propósitos educacionais: princípios e métodos. *Estudos em Avaliação Educacional*.
- Stocking, M. L. (1988). Scale drift in on-line calibration. *ETS Research Report Series*, RR-88-28.
- Travitzki, R. (2017). Avaliação da qualidade do Enem 2009 e 2011 com técnicas psicométricas. *Estudos em Avaliação Educacional*, 28(67), 256–288.
- Woods, C. M., & Lin, N. (2009). Item response theory with estimation of the latent density using Davidian curves. *Applied Psychological Measurement*, 33(2), 102–117.
- Wu, M., Davis, R. L., Domingue, B. W., Piech, C., & Goodman, N. D. (2020). Variational Item Response Theory: Fast, Accurate, and Expressive. *Proceedings of EDM 2020*.
