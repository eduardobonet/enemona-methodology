# AGENTS.md — Enemona Methodology (`enemona`)

## Primary Goal

**Reverse-engineer ENEM's Item Response Theory (IRT / TRI) item parameters** from test-taker responses and official ENEM scores, with a specific focus on **recovering accurate item parameters from a subset of responses that may be biased toward higher-scoring students**.

- **What we have**: Official per-subject TRI scores (`NU_NOTA_{CN,CH,LC,MT}`), per-student item responses (`TX_RESPOSTAS_*`), answer keys (`TX_GABARITO_*`), exam booklet codes (`CO_PROVA_*`), language choice (`TP_LINGUA`), and canonical item mappings (`ITENS_PROVA_<year>.csv`).
- **What we do NOT have**: INEP's official 3-Parameter Logistic (3PL) item parameters $(a_i, b_i, c_i)$ — discrimination, difficulty, and pseudo-guessing ("weights") — nor the exact year-specific scale anchoring constants.
- **Current scope**: Start with **2017** microdata (`raw_data/2017/`), then generalize across multiple years.
- **Core research & engineering challenge**: Methods must work not only on the full population, but also on **non-representative / high-score-biased subsamples** (e.g., self-selected students submitting answers to an online score estimator).

See [docs/research_plan.md](docs/research_plan.md) for the mathematical formulation, candidate approaches, evaluation protocol, and milestones; [docs/literature_review.md](docs/literature_review.md) for the 2015 baseline thesis analysis and 2015–2026 ENEM IRT literature review; [docs/biased_sample_irt_theory.md](docs/biased_sample_irt_theory.md) for responses-only biased-sample 3PL identifiability & Cramér–Rao confidence-interval theory; and [research/INDEX.md](research/INDEX.md) for the local PDF library and external references.

---

## Repository Layout

```text
.
├── AGENTS.md                 # Agent instructions & project conventions (this file)
├── LICENSE                   # Proprietary commercial license (All Rights Reserved)
├── README.md                 # Project overview & quickstart
├── docs/
│   ├── technical_report.md       # Peer-reviewed EN technical report
│   ├── technical_report_pt_br.md # PT-BR report + high-schooler plain-language guide
│   └── research_plan.md          # Living IRT reverse-engineering spec, methods, & milestones
├── pyproject.toml            # Python project & dependencies (managed via uv)
├── src/enemona/              # Reusable Python package (data loading, IRT, robust IRT, scoring)
├── experiments/              # Reproducible experiment scripts & logged results
├── tests/                    # Automated unit & regression tests (pytest)
├── raw_data/<year>/          # Gitignored raw INEP microdata downloaded from GCS
└── parsed_data/<year>/       # Gitignored processed Parquet/Feather datasets
```

---

## Data Acquisition & Storage

- **Source bucket**: `gs://enem-microdados-pristinos/<year>` (see [docs/gcs_data_index.md](docs/gcs_data_index.md) for the complete cloud inventory, sizes, and slim local caching policy)
  - Region: `europe-west4` (Nearline, requester-pays)
  - Account: `e.f.bonet@gmail.com`
  - GCP Project: `enem-aberto`
  - Download command:
    ```sh
    gcloud storage cp --recursive gs://enem-microdados-pristinos/2017 raw_data/ \
      --account=e.f.bonet@gmail.com --project=enem-aberto
    ```
- **Raw 2017 files** (gitignored):
  - `raw_data/2017/DADOS/MICRODADOS_ENEM_2017.csv` (~3.8 GB, `;`-delimited, Latin-1/ISO-8859-1)
  - `raw_data/2017/DADOS/ITENS_PROVA_2017.csv` (maps `(CO_PROVA, CO_POSICAO)` -> canonical `CO_ITEM`)
- **Processed data** (gitignored):
  - Store compact columnar files (`.parquet`) under `parsed_data/<year>/` so experiments run in seconds without re-parsing multi-GB CSVs or running a DB server.

---

## ENEM Domain Gotchas (Always Check These)

1. **Booklet alignment (`CO_PROVA` -> `CO_ITEM`)**: Different booklet colors (Azul, Amarela, Rosa, Branca/Cinza) contain the same items in different orders. Always map responses to canonical `CO_ITEM` via `ITENS_PROVA_<year>.csv` before pooling students across booklets.
2. **Applications / Exam editions**: A single year contains multiple exam sets (1st application regular, 2nd application / PPL / reapplication, Libra/adapted). Their `CO_PROVA` codes belong to distinct item sets — **never pool distinct exam editions as if they shared items**.
3. **Linguagens e Códigos (`LC`) foreign language**: `TX_RESPOSTAS_LC` and `TX_GABARITO_LC` have length **50**, not 45. Positions 1–5 are English (`TP_LINGUA == 0`) and positions 6–10 are Spanish (`TP_LINGUA == 1`), with `99999` marking the unselected 5 questions. Each student effectively answers 45 LC items.
4. **Cancelled / abandoned items**: Marked with `X` in `TX_GABARITO_*` (or `IN_ITEM_ABAN == 1` in `ITENS_PROVA` in later years). Exclude cancelled items from scoring/calibration.
5. **Presence & zero scores**: Filter to `TP_PRESENCA_<area> == 1` (present) and non-null `NU_NOTA_<area>`. Note that blank/double-marked answers appear as `.` and `*` in `TX_RESPOSTAS_*` (scored as incorrect).
6. **CSV encoding**: Raw INEP CSVs are typically `latin-1` / `cp1252` with `;` delimiters (though 2014/2015 used `,`). Verify delimiter and encoding per year.

---

## Development & Experiment Guidelines

- **Toolchain**: Python 3.13 managed with `uv` (`uv run ...`). Prefer `duckdb` / `polars` / `pyarrow` for data prep and `numpy` / `scipy` (and `torch` / `jax` if needed) for optimization.
- **Reproducibility**:
  - Fix random seeds explicitly in every sampling/training script.
  - Keep reusable logic in `src/enemona/` and runnable experiments in `experiments/<nn>_<short_name>/`.
  - Every experiment directory should include a concise `README.md` or `results.md` summarizing hypothesis, config, metrics, and takeaways.
- **Verification**:
  - Run `uv run pytest` after modifying library code.
  - Validate IRT parameter recovery against **both**:
    1. **Score reconstruction accuracy** (re-scoring held-out students vs. official `NU_NOTA_*`: MAE, RMSE, $R^2$, 95th/99th percentile error, and error across score deciles).
    2. **Parameter recovery accuracy** on biased subsamples vs. full-population reference parameters $(a_i, b_i, c_i)$.
- **Git hygiene**: Never commit files inside `raw_data/` or `parsed_data/`. Keep commits focused and well-tested.
