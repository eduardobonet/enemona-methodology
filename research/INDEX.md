# Research Index — Enem Aberto

Central catalog of local PDFs, external references, and synthesized technical notes for reverse-engineering ENEM 3PL IRT item parameters from biased, responses-only subsamples.

**Synthesis Docs**:
- [docs/literature_review.md](../docs/literature_review.md) — 2015 baseline thesis analysis + 2015–2026 ENEM & psychometric literature review
- [docs/biased_sample_irt_theory.md](../docs/biased_sample_irt_theory.md) — Responses-only biased-sample 3PL theory, identifiability limits, Cramér–Rao confidence intervals, and anchoring strategies
- [docs/research_plan.md](../docs/research_plan.md) — Experimental roadmap, benchmark regimes, and evaluation protocol

---

## 1. Local Library (`research/` & `research/papers/`)

| ID | File | Citation | Domain / Focus | Why It Matters Here |
| :--- | :--- | :--- | :--- | :--- |
| **R01** | [PFC-20151-EduardoFelipeEwertBonet.pdf](PFC-20151-EduardoFelipeEwertBonet.pdf) | **Bonet, E. F. E. (2015).** *Quero Minha Nota: Estimando a nota do ENEM através de um algoritmo colaborativo.* TCC, UFSC / Tuneduc. | ENEM 2012/2013, 3PL `mirt` (100k unbiased sample), collaborative app | **Our baseline**: $R^2=0.956\text{–}0.983$, MAE $10.9\text{–}14.1$ pts; Fig. 2.7 exposes U-shaped tail residuals from $\mathcal{N}(0,1)$ assumption; Ch. 3 defines the exact live self-selected user scenario & metadata (`id_escola`, `publica`, `concluiu`, `id_municipio`). |
| **R02** | [jaloto_primi_2024_enem_cat.pdf](papers/jaloto_primi_2024_enem_cat.pdf) | **Jaloto, A. (INEP) & Primi, R. (2024).** *Enem de próxima geração com menos itens e alta confiabilidade usando CAT.* *Estudos em Avaliação Educacional*, 35, e10142. | ENEM 2009–2019, `mirt` + EAP + CAT simulation | Written by an **INEP Daeb psychometrician**; documents practical multi-year ENEM 3PL calibration onto unidimensional scales and shows reliability bounds per area (`LC` ~12 items to `MT` ~29 items at $\text{SE}\le 0.30$). |
| **R03** | [travitzki_2017_enem_qualidade_psicometrica.pdf](papers/travitzki_2017_enem_qualidade_psicometrica.pdf) | **Travitzki, R. (2017).** *Avaliação da qualidade do Enem 2009 e 2011 com técnicas psicométricas.* *Estudos em Avaliação Educacional*, 28(67), 256–288. | ENEM 2009 & 2011 psychometric audit (CTT + 3PL) | Empirical diagnostics of ENEM item quality, discrimination, guessing, and response consistency across areas. |
| **R04** | [brant_2026_enem_llm_difficulty.pdf](papers/brant_2026_enem_llm_difficulty.pdf) | **Brant, T., Kühn, J., & Pang, J. (2026).** *Estimating Exam Item Difficulty with LLMs: A Benchmark on Brazil's ENEM Corpus.* arXiv:2602.06631. | ENEM corpus (1,031 items), 10 LLMs vs. official IRT $b_i$ | Confirms text-only LLM prediction only reaches $\rho \le 0.37$ and underestimates absolute difficulty (especially on multimodal STEM items) — empirical response calibration remains irreplaceable. |
| **R05** | [jiang_2026_can_we_trust_irt.pdf](papers/jiang_2026_can_we_trust_irt.pdf) | **Jiang, H., Kwon, S., Luo, J., Xiao, Z., & Zhang, S. (2026).** *Can We Trust Item Response Theory for AI Evaluation?* arXiv:2607.15190. | 18,000-condition IRT stress test (MML, MCMC, VI, neural) | Directly shows how skewed, clustered, or non-representative ability pools break standard Gaussian-prior IRT estimators and inflate item parameter error. |
| **R06** | [lalor_rodriguez_2023_pyirt.pdf](papers/lalor_rodriguez_2023_pyirt.pdf) | **Lalor, J. P., & Rodriguez, P. (2023).** *py-irt: A Scalable Item Response Theory Library for Python.* *INFORMS Journal on Computing*, 35(1), 5–13 (arXiv:2203.01282). | Scalable Bayesian IRT via Pyro/PyTorch SVI | Modern Python implementation reference for fast Bayesian/variational IRT with priors on $(a, b, c)$, replacing slow R `mirt` runtimes. |
| **R07** | [wu_2020_vibo_variational_irt.pdf](papers/wu_2020_vibo_variational_irt.pdf) | **Wu, M., Davis, R. L., Domingue, B. W., Piech, C., & Goodman, N. D. (2020).** *Variational Item Response Theory: Fast, Accurate, and Expressive.* EDM 2020 (arXiv:2002.00276). | Amortized variational inference (VIBO) for IRT | Reference for amortized variational IRT and flexible neural/differentiable inference over large response matrices. |

---

## 2. Priority External Papers (Manual Download / Paywalled / Timeout)

These high-priority references could not be fetched automatically (repository timeouts from outside Brazil, DSpace SPA protection, or journal paywalls). If you download any of the open-access Brazilian PDFs locally, drop them into `research/papers/` using the suggested filename and update Section 1.

### Open-Access Brazilian Repositories (Browser Downloadable)
| ID | Suggested Filename | Citation | Direct Link | Notes |
| :--- | :--- | :--- | :--- | :--- |
| **E01** | `castro_2017_fgv_enem_tri.pdf` | **Castro, L. G. M. (2017).** *Análise dos microdados do ENEM a partir da teoria da resposta ao item.* MSc Dissertation, FGV EMAp (advisor Paulo Cezar P. Carvalho). | https://repositorio.fgv.br/handle/10438/18684 | Reverse-engineers 3PL parameters from ENEM microdata for mock-exam calibration. DSpace 7 SPA prevented automated fetch; inspect bibliography directly to confirm whether Bonet (2015) is cited. |
| **E02** | `espirito_santo_filho_2020_usp_enem_tri.pdf` | **Espírito Santo Filho, F. (2020).** *Teoria da resposta ao item: influência do tamanho da amostra na estimação dos parâmetros dos itens utilizando os microdados do Enem.* MSc Dissertation (PROFMAT), ICMC-USP. | https://www.teses.usp.br/teses/disponiveis/55/55135/tde-21092020-170142/pt-br.php | Directly benchmarks 3PL parameter recovery across varying sample sizes on ENEM 2018 microdata. `teses.usp.br` timed out from current network. |
| **E03** | `inep_2011_nota_tecnica_calculo_enem.pdf` | **INEP (2011/2012).** *Nota Técnica — Procedimento de cálculo das notas do Enem / Teoria de Resposta ao Item (TRI).* | https://download.inep.gov.br/educacao_basica/enem/nota_tecnica/2012/nota_tecnica_TRI.pdf | Official INEP specification: 3PL with $D=1.7$, BILOG-MG, 40-point EAP quadrature, 2009 public-school senior reference scale ($\mu=500, \sigma=100$). `download.inep.gov.br` timed out from current network. |
| **E04** | `dias_gomes_santos_abave_invariancia_enem.pdf` | **Dias, A. C., Gomes, N. F., & Santos, V. F.** *Certificação do princípio da invariância no modelo TRI de 3 parâmetros para diferentes amostras de calibração.* Anais ABAVE. | Search ABAVE / Even3 | Empirical invariance test of 3PL calibration across distinct subsamples of ENEM 2014 microdata. |
| **E05** | `borgatto_2019_inse_enem.pdf` | **Borgatto, A. F., Barros, G., Senkevics, A., & Oliveira, A. (2019).** *Indicador de nível socioeconômico dos inscritos no Enem: concepção, metodologia e resultados.* INEP. | INEP Portal | Graded-response IRT SES indicator on ENEM 2011–2017 microdata; useful for post-stratification / latent-regression covariate design. |

### Foundational Psychometric Theory Papers (Biased / Non-Normal / Identifiability / SEs)
| ID | Citation | Core Theoretical Contribution |
| :--- | :--- | :--- |
| **T01** | **Thissen, D., & Wainer, H. (1982).** *Some standard errors in item response theory.* *Psychometrika*, 47(4), 397–412. | Exact asymptotic Fisher information & Cramér–Rao SEs for 3PL; proves estimating $c_i$ with sparse low-$\theta$ data blows up $\text{SE}(b_i)$ via $b$–$c$ collinearity. |
| **T02** | **Wingersky, M. S., & Lord, F. M. (1984).** *An investigation of methods for reducing sampling error in certain IRT procedures.* *Applied Psychological Measurement*, 8(3), 347–364. | Shows how the shape/support of the examinee ability distribution governs 3PL sampling variance and equating error. |
| **T03** | **Bock, R. D., & Aitkin, M. (1981).** *Marginal maximum likelihood estimation of item parameters: Application of an EM algorithm.* *Psychometrika*, 46(4), 443–459. | Standard MML-EM algorithm + Empirical Histogram (EHM) non-parametric latent density estimation. |
| **T04** | **San Martín, E., González, J., & Tuerlinckx, F. (2015).** *On the unidentifiability of the fixed-effects 3PL model.* *Psychometrika*, 80(2), 450–467. | Formal proof that fixed-effects (JML) 3PL is unidentified, establishing why marginal/hierarchical modeling over $g(\theta)$ is mandatory. |
| **T05** | **Woods, C. M., & Lin, N. (2009).** *Item response theory with estimation of the latent density using Davidian curves.* *Applied Psychological Measurement*, 33(2), 102–117. | Semi-parametric Davidian-Curve IRT (DC-IRT) eliminating bias/RMSE inflation under skewed, bimodal, or truncated latent ability distributions. |
| **T06** | **Azevedo, C. L. N., Bolfarine, H., & Andrade, D. F. (2011).** *Bayesian inference for a skew-normal IRT model under the centred parameterization.* *CSDA*, 55(1), 353–365. *(See also Bazán et al., 2023, Braz. J. Probab. Stat.)* | Brazilian Bayesian skew-normal / asymmetric IRT tailored to skewed educational exam distributions (ENEM/SARESP). |
| **T07** | **Holman, R., & Glas, C. A. W. (2005).** *Modelling non-ignorable missing-data mechanisms with item response theory models.* *BJMSP*, 58(1), 1–17. *(See also Bradlow & Thomas, 1998, JEBS.)* | Joint selection models inside MML when participation/missingness depends directly on latent ability $\theta$. |
| **T08** | **Asparouhov, T., & Muthén, B. (2005).** *Multivariate statistical modeling with survey data.* *(See also Mislevy, 1987 on latent regression IRT.)* | Survey/IPW weighted MML and covariate-anchored latent regression $\theta_j \mid \mathbf{x}_j$ for non-representative samples. |
| **T09** | **Andrade, D. F., Tavares, H. R., & Valle, R. C. (2000).** *Teoria da Resposta ao Item: conceitos e aplicações.* ABE. *(And Andrade & Klein, 2005, INEP.)* | Foundational Brazilian 3PL / BILOG-MG / ENEM methodological manuals. |

### Open-Source ENEM TRI Benchmarks
| ID | Project | Reference | Relevance |
| :--- | :--- | :--- | :--- |
| **S01** | **`analise-enem` / `tri_enem`** | **Henrique Lindemann** (UFRGS, GitHub, Python, AGPL-3.0) | Validates 3PL EAP + area/year linear scaling against hundreds of millions of INEP microdata rows (2009–2024) to within **< 2 points** for >99.9% of students. |
| **S02** | **MicroAPP** | **Prof. Frederico Carvalho Tôrres** (UnB) | Empirical min/mean/max TRI score envelopes per hit count extracted from INEP microdata. |
