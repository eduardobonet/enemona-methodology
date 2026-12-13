# Experiments

Each experiment lives in a numbered subdirectory `experiments/<nn>_<short_name>/` and should contain:

- Runnable script(s) using fixed random seeds
- `results.md` (or `README.md`) recording:
  - **Hypothesis / goal**
  - **Data split & sampling regime** (year, area, sample size, bias mechanism)
  - **Exact command to reproduce**
  - **Metrics** (score reconstruction MAE/RMSE/$R^2$ overall + by decile; parameter recovery vs. reference)
  - **Key findings & next steps**

Keep raw/intermediate binary artifacts out of git (write large outputs to `parsed_data/`).
