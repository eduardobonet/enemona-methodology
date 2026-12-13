"""Experiment 03: Cross-year stability (2014, 2015, 2017, 2020) & 2020 official parameter audit.

Tests four questions:
  A. How stable are official NU_NOTA distributions across 2014, 2015, 2017, and 2020?
  B. How stable are latent 3PL (a, b, c) distributions & linear scale anchors across years?
  C. Can prior years' NU_NOTA distributions normalize a NEW year's responses-only 3PL calibration
     (zero current-year official scores!) — especially in the upper tail (Top 10%/5%/1%)?
  D. Against 2020's official NU_PARAM_A/B/C:
       1) Exact INEP production scoring reproduction (D=1.0, 40-node [-4,4] N(0,1) EAP).
       2) Parameter recovery accuracy (r, rho, MAE, RMSE) & nonlinear warp diagnosis of
          responses-only 3PL MML-EM vs. official NU_PARAM_A/B/C.
"""

from __future__ import annotations

import json
import time
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from scipy.stats import kurtosis, pearsonr, skew, spearmanr, wasserstein_distance

from enemona.data import AREAS, load_2020_official_params, load_area
from enemona.irt import (
    DEFAULT_D,
    PriorConfig,
    ThreePLModel,
    fit_3pl_mml,
    make_normal_quadrature,
    score_eap,
)

YEARS = (2014, 2015, 2017, 2020)
OUT_DIR = Path("experiments/03_cross_year_stability")
N_TRAIN = 50_000
N_TEST = 50_000
SEED = 2020
# Exact INEP / BILOG-MG quadrature grid verified to 0.025 pt MAE on 2020 official parameters
N_QUAD = 40
QUAD_RANGE = (-4.0, 4.0)


def fit_ols(x: np.ndarray, y: np.ndarray) -> tuple[float, float]:
    xm, ym = float(x.mean()), float(y.mean())
    slope = float(np.sum((x - xm) * (y - ym)) / np.sum((x - xm) ** 2))
    return slope, ym - slope * xm


def quantile_map(x_ref: np.ndarray, y_target_dist: np.ndarray, x_eval: np.ndarray) -> np.ndarray:
    """Strictly monotonic quantile map from x_ref CDF onto y_target_dist CDF."""
    qs = np.linspace(0.0, 1.0, 2001)
    xq = np.quantile(x_ref, qs)
    yq = np.quantile(y_target_dist, qs)
    xq_u, idx = np.unique(xq, return_index=True)
    return np.interp(x_eval, xq_u, yq[idx])


def score_metrics(y_true: np.ndarray, y_pred: np.ndarray) -> dict[str, float]:
    err = y_pred - y_true
    abs_err = np.abs(err)
    p90, p95, p99 = np.percentile(y_true, [90, 95, 99])
    m90, m95, m99 = y_true >= p90, y_true >= p95, y_true >= p99
    ss_res = float(np.sum(err**2))
    ss_tot = float(np.sum((y_true - y_true.mean()) ** 2))
    out = {
        "r2": 1.0 - ss_res / ss_tot,
        "mae": float(np.mean(abs_err)),
        "bias": float(np.mean(err)),
        "p95_ae": float(np.percentile(abs_err, 95)),
        "top10_mae": float(np.mean(abs_err[m90])),
        "top10_bias": float(np.mean(err[m90])),
        "top5_mae": float(np.mean(abs_err[m95])),
        "top5_bias": float(np.mean(err[m95])),
        "top1_mae": float(np.mean(abs_err[m99])),
        "top1_bias": float(np.mean(err[m99])),
    }
    if np.any(y_true >= 800.0):
        m800 = y_true >= 800.0
        out["gt800_n"] = int(m800.sum())
        out["gt800_mae"] = float(np.mean(abs_err[m800]))
        out["gt800_bias"] = float(np.mean(err[m800]))
    return out


def mean_sigma_align(
    a_est: np.ndarray,
    b_est: np.ndarray,
    b_ref: np.ndarray,
) -> tuple[np.ndarray, np.ndarray, float, float]:
    """Mean/Sigma IRT alignment: b_aligned = alpha * b_est + beta, a_aligned = a_est / alpha."""
    alpha = float(np.std(b_ref) / max(np.std(b_est), 1e-8))
    beta = float(np.mean(b_ref) - alpha * np.mean(b_est))
    return a_est / alpha, alpha * b_est + beta, alpha, beta


def main() -> None:
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    results: dict[str, dict] = {
        "score_distributions": {},
        "item_param_distributions": {},
        "out_of_year_normalization": {},
        "official_2020_audit": {},
    }

    # Cache per-(area, year) training/test splits & fitted models
    cached: dict[tuple[str, int], dict] = {}

    for area in AREAS:
        results["score_distributions"][area] = {}
        results["item_param_distributions"][area] = {}
        print(f"\n==================== {area} ====================")

        for year in YEARS:
            ds = load_area(year, area)
            rng = np.random.default_rng(SEED + year)
            perm = rng.permutation(len(ds.scores))
            te_idx = perm[:N_TEST]
            tr_idx = perm[N_TEST : N_TEST + N_TRAIN]

            u_tr, m_tr, y_tr = ds.responses[tr_idx], ds.observed_mask[tr_idx], ds.scores[tr_idx]
            u_te, m_te, y_te = ds.responses[te_idx], ds.observed_mask[te_idx], ds.scores[te_idx]

            # Part A: Official NU_NOTA distribution stats (full cached single-color population)
            y_all = ds.scores
            q10, q50, q90, q95, q99 = np.percentile(y_all, [10, 50, 90, 95, 99])
            results["score_distributions"][area][str(year)] = {
                "co_prova": ds.co_prova,
                "n_valid_rows": int(len(y_all)),
                "n_valid_items": int(ds.responses.shape[1]),
                "mean": round(float(y_all.mean()), 2),
                "sd": round(float(y_all.std()), 2),
                "skew": round(float(skew(y_all)), 3),
                "kurt": round(float(kurtosis(y_all)), 3),
                "p10": round(float(q10), 1),
                "p50": round(float(q50), 1),
                "p90": round(float(q90), 1),
                "p95": round(float(q95), 1),
                "p99": round(float(q99), 1),
                "max": round(float(y_all.max()), 1),
            }

            # Part B: Fit 3PL MML-EM (D=1.7 internally -> 1.7*a gives D=1.0 logistic metric)
            t0 = time.perf_counter()
            model = fit_3pl_mml(
                u_tr,
                m_tr,
                n_quad=N_QUAD,
                quad_range=QUAD_RANGE,
                d_const=DEFAULT_D,
                prior=PriorConfig.bilog_default(),
                max_iter=100,
                tol=2e-4,
            )
            fit_sec = time.perf_counter() - t0
            th_tr, _ = score_eap(model, u_tr, m_tr)
            th_te, _ = score_eap(model, u_te, m_te)
            slope, intercept = fit_ols(th_tr, y_tr)

            a_log = model.a * DEFAULT_D  # D=1.0 logistic discrimination
            results["item_param_distributions"][area][str(year)] = {
                "fit_sec": round(fit_sec, 2),
                "n_iter": model.n_iter,
                "ols_slope": round(slope, 2),
                "ols_intercept": round(intercept, 2),
                "a_log_mean": round(float(a_log.mean()), 3),
                "a_log_sd": round(float(a_log.std()), 3),
                "a_log_p50": round(float(np.median(a_log)), 3),
                "b_mean": round(float(model.b.mean()), 3),
                "b_sd": round(float(model.b.std()), 3),
                "b_p10": round(float(np.percentile(model.b, 10)), 3),
                "b_p50": round(float(np.median(model.b)), 3),
                "b_p90": round(float(np.percentile(model.b, 90)), 3),
                "c_mean": round(float(model.c.mean()), 3),
                "c_sd": round(float(model.c.std()), 3),
                "c_p50": round(float(np.median(model.c)), 3),
            }

            print(
                f"  {year}: NU_NOTA mean={y_all.mean():.1f} sd={y_all.std():.1f} "
                f"skew={skew(y_all):+.2f} P99={q99:.1f} | "
                f"3PL a_log={a_log.mean():.2f}±{a_log.std():.2f}, "
                f"b={model.b.mean():+.2f}±{model.b.std():.2f}, "
                f"c={model.c.mean():.3f} | OLS={slope:.1f}*th+{intercept:.1f} ({fit_sec:.1f}s)"
            )

            cached[(area, year)] = {
                "ds": ds,
                "model": model,
                "th_tr": th_tr,
                "th_te": th_te,
                "y_tr": y_tr,
                "y_te": y_te,
                "slope": slope,
                "intercept": intercept,
            }

        # Pairwise Wasserstein-1 distance between years' official NU_NOTA
        w_pairs = {}
        for i, y1 in enumerate(YEARS):
            for y2 in YEARS[i + 1 :]:
                d1 = cached[(area, y1)]["y_tr"]
                d2 = cached[(area, y2)]["y_tr"]
                w1 = float(wasserstein_distance(d1, d2))
                qs_top = np.linspace(0.90, 0.999, 100)
                top_shift = float(
                    np.mean(np.abs(np.quantile(d1, qs_top) - np.quantile(d2, qs_top)))
                )
                w_pairs[f"{y1}_vs_{y2}"] = {
                    "wasserstein_all": round(w1, 2),
                    "top10_quantile_mae": round(top_shift, 2),
                }
        results["score_distributions"][area]["pairwise_drift"] = w_pairs

        # Part C: True Out-of-Year Normalization (target years 2017 and 2020)
        results["out_of_year_normalization"][area] = {}
        for target_yr, prior_yrs in [(2017, [2014, 2015]), (2020, [2014, 2015, 2017])]:
            tgt = cached[(area, target_yr)]
            th_tr, th_te, y_tr, y_te = tgt["th_tr"], tgt["th_te"], tgt["y_tr"], tgt["y_te"]

            # 1) Oracle same-year OLS & Quantile Map
            pred_oracle_ols = tgt["slope"] * th_te + tgt["intercept"]
            pred_oracle_qm = quantile_map(th_tr, y_tr, th_te)

            # 2) Blind prior-years pooled linear anchor
            mean_slope = float(np.mean([cached[(area, py)]["slope"] for py in prior_yrs]))
            mean_inter = float(np.mean([cached[(area, py)]["intercept"] for py in prior_yrs]))
            pred_prior_ols = mean_slope * th_te + mean_inter

            # 3) Blind prior-years pooled NU_NOTA quantile map
            y_prior_pooled = np.concatenate([cached[(area, py)]["y_tr"] for py in prior_yrs])
            pred_prior_pool_qm = quantile_map(th_tr, y_prior_pooled, th_te)

            # 4) Blind most-recent single prior year quantile map
            recent_yr = prior_yrs[-1]
            pred_prior_recent_qm = quantile_map(th_tr, cached[(area, recent_yr)]["y_tr"], th_te)

            ooy = {
                "oracle_same_yr_ols": score_metrics(y_te, pred_oracle_ols),
                "oracle_same_yr_qm": score_metrics(y_te, pred_oracle_qm),
                "blind_prior_pooled_ols": score_metrics(y_te, pred_prior_ols),
                "blind_prior_pooled_qm": score_metrics(y_te, pred_prior_pool_qm),
                f"blind_prior_{recent_yr}_qm": score_metrics(y_te, pred_prior_recent_qm),
            }
            results["out_of_year_normalization"][area][str(target_yr)] = ooy

            print(f"\n  --- Out-of-Year Norm -> {area} {target_yr} (priors={prior_yrs}) ---")
            for mname, mm in ooy.items():
                print(
                    f"    {mname:24s} | R2={mm['r2']:.4f} | MAE={mm['mae']:5.2f} "
                    f"(bias={mm['bias']:+5.1f}) | Top10={mm['top10_mae']:5.2f} "
                    f"({mm['top10_bias']:+5.1f}) | Top1={mm['top1_mae']:5.2f} "
                    f"({mm['top1_bias']:+5.1f})"
                )

        # Part D: 2020 Ground-Truth Official NU_PARAM_A/B/C Validation
        c20 = cached[(area, 2020)]
        ds20 = c20["ds"]
        mod20 = c20["model"]
        items20 = load_2020_official_params(area, ds20.co_prova)
        vi = items20.filter(items20["string_idx"].is_in(ds20.valid_item_indices.tolist()))
        gab_items = "".join(vi["TX_GABARITO"].to_list())
        gab_pq = "".join(ds20.gabarito[i] for i in ds20.valid_item_indices)
        assert gab_items == gab_pq, f"Gabarito alignment mismatch for 2020 {area}"

        a_off = vi["NU_PARAM_A"].to_numpy()
        b_off = vi["NU_PARAM_B"].to_numpy()
        c_off = vi["NU_PARAM_C"].to_numpy()

        # D1: Exact INEP production scoring reproduction on N_test=50,000
        grid, w = make_normal_quadrature(n_quad=N_QUAD, low=QUAD_RANGE[0], high=QUAD_RANGE[1])
        off_model = ThreePLModel(
            a=a_off,
            b=b_off,
            c=c_off,
            theta_grid=grid,
            prior_weights=w,
            d_const=1.0,
            log_likelihood=0.0,
            n_iter=0,
            converged=True,
            max_param_delta=0.0,
        )
        rng20 = np.random.default_rng(SEED + 2020)
        te_idx20 = rng20.permutation(len(ds20.scores))[:N_TEST]
        th_off, _ = score_eap(off_model, ds20.responses[te_idx20], ds20.observed_mask[te_idx20])
        y_off = ds20.scores[te_idx20]
        a_2009, b_2009 = fit_ols(th_off, y_off)
        pred_off = a_2009 * th_off + b_2009
        ae_off = np.abs(pred_off - y_off)

        # D2: Responses-only parameter recovery vs official NU_PARAM_A/B/C
        a_est_log = mod20.a * DEFAULT_D
        a_al, b_al, alpha_ms, beta_ms = mean_sigma_align(a_est_log, mod20.b, b_off)
        c_est = mod20.c

        # Check quadratic curvature of b_off as a function of b_est (measures latent warp!)
        quad_coef = np.polyfit(mod20.b, b_off, 2)
        b_lin_pred = np.polyval(np.polyfit(mod20.b, b_off, 1), mod20.b)
        b_quad_pred = np.polyval(quad_coef, mod20.b)
        b_lin_rmse = float(np.sqrt(np.mean((b_off - b_lin_pred) ** 2)))
        b_quad_rmse = float(np.sqrt(np.mean((b_off - b_quad_pred) ** 2)))

        audit = {
            "exact_scoring_reproduction": {
                "n_eval": N_TEST,
                "inep_slope_2009": round(a_2009, 4),
                "inep_intercept_2009": round(b_2009, 4),
                "mae": round(float(ae_off.mean()), 4),
                "p99_ae": round(float(np.percentile(ae_off, 99)), 4),
                "max_ae": round(float(ae_off.max()), 4),
                "official_theta_mean": round(float(th_off.mean()), 4),
                "official_theta_sd": round(float(th_off.std()), 4),
                "official_theta_skew": round(float(skew(th_off)), 4),
            },
            "param_recovery_vs_official": {
                "n_items": int(len(a_off)),
                "scale_alpha": round(alpha_ms, 4),
                "scale_beta": round(beta_ms, 4),
                "a_pearson_r": round(float(pearsonr(a_al, a_off).statistic), 4),
                "a_spearman_rho": round(float(spearmanr(a_al, a_off).statistic), 4),
                "a_mae": round(float(np.mean(np.abs(a_al - a_off))), 4),
                "a_rmse": round(float(np.sqrt(np.mean((a_al - a_off) ** 2))), 4),
                "b_pearson_r": round(float(pearsonr(b_al, b_off).statistic), 4),
                "b_spearman_rho": round(float(spearmanr(b_al, b_off).statistic), 4),
                "b_mae": round(float(np.mean(np.abs(b_al - b_off))), 4),
                "b_rmse": round(float(np.sqrt(np.mean((b_al - b_off) ** 2))), 4),
                "b_quad_coef": round(float(quad_coef[0]), 4),
                "b_lin_rmse": round(b_lin_rmse, 4),
                "b_quad_rmse": round(b_quad_rmse, 4),
                "c_pearson_r": round(float(pearsonr(c_est, c_off).statistic), 4),
                "c_spearman_rho": round(float(spearmanr(c_est, c_off).statistic), 4),
                "c_mae": round(float(np.mean(np.abs(c_est - c_off))), 4),
                "c_rmse": round(float(np.sqrt(np.mean((c_est - c_off) ** 2))), 4),
            },
        }
        results["official_2020_audit"][area] = audit
        c20["official"] = {
            "a_off": a_off,
            "b_off": b_off,
            "c_off": c_off,
            "a_al": a_al,
            "b_al": b_al,
            "c_est": c_est,
        }

        pr = audit["param_recovery_vs_official"]
        ex = audit["exact_scoring_reproduction"]
        print(
            f"\n  --- 2020 Official Ground-Truth Audit ({area}) ---\n"
            f"    Exact scoring (D=1.0, 40-node [-4,4]): "
            f"{ex['inep_slope_2009']:.3f}*th + {ex['inep_intercept_2009']:.3f} | "
            f"MAE={ex['mae']:.4f}, Max={ex['max_ae']:.4f} | "
            f"true th_EAP mean={ex['official_theta_mean']:+.3f}, "
            f"sd={ex['official_theta_sd']:.3f}, skew={ex['official_theta_skew']:+.3f}\n"
            f"    Param recovery (N=50k responses-only vs official NU_PARAM):\n"
            f"      a: r={pr['a_pearson_r']:.4f}, rho={pr['a_spearman_rho']:.4f}, "
            f"MAE={pr['a_mae']:.3f}\n"
            f"      b: r={pr['b_pearson_r']:.4f}, rho={pr['b_spearman_rho']:.4f}, "
            f"MAE={pr['b_mae']:.3f}, quad_coef={pr['b_quad_coef']:+.4f} "
            f"(lin_rmse={pr['b_lin_rmse']:.3f} -> quad_rmse={pr['b_quad_rmse']:.3f})\n"
            f"      c: r={pr['c_pearson_r']:.4f}, rho={pr['c_spearman_rho']:.4f}, "
            f"MAE={pr['c_mae']:.3f}"
        )

    (OUT_DIR / "metrics.json").write_text(json.dumps(results, indent=2))

    # Plot 1: Cross-year official NU_NOTA distributions across 2014, 2015, 2017, 2020
    fig, axes = plt.subplots(2, 2, figsize=(12, 8))
    colors = {2014: "#1f77b4", 2015: "#ff7f0e", 2017: "#2ca02c", 2020: "#d62728"}
    for ax, area in zip(axes.flat, AREAS, strict=True):
        for year in YEARS:
            y_s = cached[(area, year)]["y_tr"]
            hist, edges = np.histogram(y_s, bins=60, range=(250, 1000), density=True)
            centers = 0.5 * (edges[:-1] + edges[1:])
            ax.plot(
                centers,
                hist,
                lw=1.8,
                color=colors[year],
                label=(
                    f"{year} (μ={y_s.mean():.0f}, σ={y_s.std():.0f}, "
                    f"P99={np.percentile(y_s, 99):.0f})"
                ),
            )
        ax.set_title(f"{area} — Official NU_NOTA Distribution (2014–2020)")
        ax.set_xlabel("Official NU_NOTA")
        ax.set_ylabel("Density")
        ax.legend(fontsize=8)
        ax.grid(alpha=0.25)
    fig.tight_layout()
    fig.savefig(OUT_DIR / "cross_year_distributions.png", dpi=150)
    plt.close(fig)

    # Plot 2: 2020 Responses-Only Parameter Recovery vs Official NU_PARAM_A/B/C
    fig, axes = plt.subplots(4, 3, figsize=(12, 13))
    for row, area in enumerate(AREAS):
        off = cached[(area, 2020)]["official"]
        pr = results["official_2020_audit"][area]["param_recovery_vs_official"]
        specs = [
            ("a (logistic)", off["a_off"], off["a_al"], pr["a_pearson_r"], pr["a_mae"]),
            ("b (difficulty)", off["b_off"], off["b_al"], pr["b_pearson_r"], pr["b_mae"]),
            ("c (guessing)", off["c_off"], off["c_est"], pr["c_pearson_r"], pr["c_mae"]),
        ]
        for col, (label, x_true, y_est, r_val, mae_val) in enumerate(specs):
            ax = axes[row, col]
            ax.scatter(x_true, y_est, s=22, alpha=0.75)
            lo = min(float(x_true.min()), float(y_est.min()))
            hi = max(float(x_true.max()), float(y_est.max()))
            pad = 0.08 * (hi - lo + 1e-6)
            ax.plot([lo - pad, hi + pad], [lo - pad, hi + pad], "r--", lw=1.0)
            ax.set_title(f"{area} {label}: r={r_val:.3f}, MAE={mae_val:.3f}", fontsize=9)
            ax.set_xlabel(f"Official NU_PARAM_{label[0].upper()}", fontsize=8)
            ax.set_ylabel("Recovered (responses-only)", fontsize=8)
            ax.grid(alpha=0.25)
    fig.tight_layout()
    fig.savefig(OUT_DIR / "2020_param_recovery.png", dpi=150)
    plt.close(fig)

    print(
        f"\nSaved {OUT_DIR / 'metrics.json'}, "
        f"{OUT_DIR / 'cross_year_distributions.png'}, and "
        f"{OUT_DIR / '2020_param_recovery.png'}"
    )


if __name__ == "__main__":
    main()
