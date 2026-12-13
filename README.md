# Enemona Methodology (`enemona`)

**Proprietary IRT / TRI reverse-engineering and robust scoring methodology for ENEM** — recovering 3-Parameter Logistic (3PL) item parameters $(a_j, b_j, c_j)$ and full-spectrum scores from **responses-only, severely high-score-biased, and adversarially poisoned self-input answer sheets** on exam night.

> **License:** Proprietary Commercial License — All Rights Reserved. See [LICENSE](LICENSE).

![Bonet 2015 vs. Enemona 2026 M2 Blind on ENEM 2021](experiments/12_2015_vs_2026_comparison/fig_2015_vs_2026_comparison.png)

---

## Technical Reports

- **English (Internally Audited Technical Report):** [docs/technical_report.md](docs/technical_report.md)
- **Português (PT-BR — inclui Guia Descomplicado para o Ensino Médio):** [docs/technical_report_pt_br.md](docs/technical_report_pt_br.md)
- **Supporting Research Docs:** [docs/research_plan.md](docs/research_plan.md) | [docs/literature_review.md](docs/literature_review.md) | [docs/biased_sample_irt_theory.md](docs/biased_sample_irt_theory.md) | [docs/gcs_data_index.md](docs/gcs_data_index.md)

---

## Core Package (`src/enemona/`)

- `enemona.data`: Fast DuckDB/Polars loaders, `LC` 50-item English/Spanish missing-by-design encoding, active official item filtering (`IN_ITEM_ABAN == 0` with `TX_GABARITO` verification).
- `enemona.irt`: Vectorized BLAS Bock–Aitkin 3PL MML-EM (`fit_3pl_mml`), exact log-space `log_icc_3pl` (`log_expit` + analytically cancelled gradients), and EAP proficiency scoring (`score_eap`).
- `enemona.robust_irt`:
  - `dedup_cap_responses` & `near_dedup_cap_responses` (exact + pigeonhole Hamming-ball near-duplicate capping with floor & ceiling exemptions).
  - `fit_3pl_mml_robust` (3-component Contamination-Mixture 3PL EM + observed-midpoint split-half Drasgow $l_z$ filtering).
  - `piecewise_unwarp_params` ($C^\infty$ two-slope item-bank unwarping with exact median recentering and local Jacobian).
  - `compute_item_fisher_se` (log-$a$ reparameterized complete-data MAP/Fisher SEs).
  - `detect_abandoned_items_from_scores` & `recover_params_from_official_scores` (exact zero-effect abandoned-item detection + warm-started hybrid differentiable EAP score-inversion with empirical-density NLL for pre-2020 item-bank recovery).
  - `score_on_inep_scale` (exact INEP 2009 production EAP engine verified to `0.0250 pt` MAE across all 4 areas of 2020 & 2021).

---

## Quickstart

```sh
uv sync
uv run pytest -v
uv run ruff check src tests
```

Raw and processed INEP microdata (`raw_data/`, `parsed_data/`) are gitignored; see [docs/gcs_data_index.md](docs/gcs_data_index.md) for the cloud archive and slim local caching layout.
