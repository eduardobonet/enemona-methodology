"""Experiment 01: Predict ENEM 2017 scores from 2017 single-color (AZUL) random samples.

Fits pure-Python 3PL MML-EM (blind to NU_NOTA during item calibration) across
N in {10_000, 50_000, 100_000} and evaluates held-out score reconstruction and
parameter stability across all 4 ENEM areas (MT, CN, CH, LC).
"""

from __future__ import annotations

import json
import time
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

from enemona.data import AREAS, load_2017_azul_area
from enemona.irt import PriorConfig, fit_3pl_mml, score_eap

OUT_DIR = Path("experiments/01_2017_single_color_baseline")
SAMPLE_SIZES = (10_000, 50_000, 100_000)
TEST_SIZE = 50_000
SEED = 2017


def evaluate_predictions(y_true: np.ndarray, y_pred: np.ndarray) -> dict[str, float]:
    err = y_pred - y_true
    abs_err = np.abs(err)
    ss_res = float(np.sum(err**2))
    ss_tot = float(np.sum((y_true - y_true.mean()) ** 2))
    return {
        "r2": 1.0 - ss_res / ss_tot,
        "pearson_r": float(np.corrcoef(y_true, y_pred)[0, 1]),
        "mae": float(np.mean(abs_err)),
        "median_ae": float(np.median(abs_err)),
        "rmse": float(np.sqrt(np.mean(err**2))),
        "p95_ae": float(np.percentile(abs_err, 95)),
        "p99_ae": float(np.percentile(abs_err, 99)),
        "max_ae": float(np.max(abs_err)),
    }


def decile_breakdown(y_true: np.ndarray, y_pred: np.ndarray) -> list[dict[str, float]]:
    edges = np.percentile(y_true, np.linspace(0, 100, 11))
    rows: list[dict[str, float]] = []
    for d in range(10):
        lo, hi = edges[d], edges[d + 1]
        mask = (y_true >= lo) & (y_true <= hi if d == 9 else y_true < hi)
        err = y_pred[mask] - y_true[mask]
        rows.append(
            {
                "decile": d + 1,
                "score_lo": float(lo),
                "score_hi": float(hi),
                "mae": float(np.mean(np.abs(err))),
                "bias": float(np.mean(err)),
            }
        )
    return rows


def fit_ols_scale(theta: np.ndarray, scores: np.ndarray) -> tuple[float, float]:
    """Fit linear score = alpha * theta + beta by OLS."""
    t_mean = float(theta.mean())
    s_mean = float(scores.mean())
    alpha = float(np.sum((theta - t_mean) * (scores - s_mean)) / np.sum((theta - t_mean) ** 2))
    beta = s_mean - alpha * t_mean
    return alpha, beta


def main() -> None:
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    results: list[dict] = []
    mt_plot_payload: dict | None = None

    for area in AREAS:
        print(f"\n================ {area} (2017 AZUL) ================")
        ds = load_2017_azul_area(area)
        n_total = len(ds.scores)
        pop_mean = float(ds.scores.mean())
        pop_sd = float(ds.scores.std())
        print(
            f"Loaded N={n_total:,}, items={ds.responses.shape[1]}, "
            f"mean={pop_mean:.2f}, sd={pop_sd:.2f}"
        )

        rng = np.random.default_rng(SEED)
        perm = rng.permutation(n_total)
        test_idx = perm[:TEST_SIZE]
        pool_idx = perm[TEST_SIZE:]

        u_test = ds.responses[test_idx]
        m_test = ds.observed_mask[test_idx]
        y_test = ds.scores[test_idx]

        for density in ("normal", "empirical_histogram"):
            fitted_models = {}
            for n_train in SAMPLE_SIZES:
                tr_idx = pool_idx[:n_train]
                u_tr = ds.responses[tr_idx]
                m_tr = ds.observed_mask[tr_idx]
                y_tr = ds.scores[tr_idx]

                t0 = time.perf_counter()
                model = fit_3pl_mml(
                    u_tr,
                    m_tr,
                    prior=PriorConfig.bilog_default(),
                    latent_density=density,
                    max_iter=100,
                    tol=2e-4,
                )
                fit_sec = time.perf_counter() - t0
                fitted_models[n_train] = model

                t1 = time.perf_counter()
                theta_tr, _ = score_eap(model, u_tr, m_tr)
                theta_te, _ = score_eap(model, u_test, m_test)
                score_sec = time.perf_counter() - t1

                # 1) OLS linear alignment fit on training split
                alpha_ols, beta_ols = fit_ols_scale(theta_tr, y_tr)
                pred_ols = alpha_ols * theta_te + beta_ols
                m_ols = evaluate_predictions(y_test, pred_ols)

                # 2) Moment alignment using training mean/sd (standardized theta)
                t_tr_z = (theta_te - theta_tr.mean()) / theta_tr.std()
                pred_mom = y_tr.mean() + y_tr.std() * t_tr_z
                m_mom = evaluate_predictions(y_test, pred_mom)

                # 3) Naive (500, 100) scale
                pred_naive = 500.0 + 100.0 * theta_te
                m_naive = evaluate_predictions(y_test, pred_naive)

                rec = {
                    "area": area,
                    "density": density,
                    "n_train": n_train,
                    "fit_sec": round(fit_sec, 2),
                    "score_sec": round(score_sec, 2),
                    "n_iter": model.n_iter,
                    "converged": model.converged,
                    "max_delta": round(model.max_param_delta, 6),
                    "ols_alpha": round(alpha_ols, 2),
                    "ols_beta": round(beta_ols, 2),
                    "ols": m_ols,
                    "moment": m_mom,
                    "naive_500_100": m_naive,
                    "deciles_ols": decile_breakdown(y_test, pred_ols),
                }
                results.append(rec)
                print(
                    f"  [{density:19s}] N={n_train:6,d} | fit={fit_sec:5.2f}s "
                    f"(it={model.n_iter:3d}, conv={str(model.converged):5s}) | "
                    f"OLS R2={m_ols['r2']:.4f} MAE={m_ols['mae']:5.2f} "
                    f"Med={m_ols['median_ae']:5.2f} P95={m_ols['p95_ae']:5.2f} "
                    f"Max={m_ols['max_ae']:6.2f} | "
                    f"Naive500 MAE={m_naive['mae']:5.2f}"
                )

                if area == "MT" and n_train == 100_000:
                    if mt_plot_payload is None:
                        mt_plot_payload = {"y_test": y_test}
                    mt_plot_payload[density] = {
                        "pred_ols": pred_ols,
                        "deciles": rec["deciles_ols"],
                        "models": {k: (v.a, v.b, v.c) for k, v in fitted_models.items()},
                    }

            # Parameter stability vs 100k reference
            ref = fitted_models[100_000]
            for n_train in (10_000, 50_000):
                mod = fitted_models[n_train]
                r_a = float(np.corrcoef(mod.a, ref.a)[0, 1])
                r_b = float(np.corrcoef(mod.b, ref.b)[0, 1])
                r_c = float(np.corrcoef(mod.c, ref.c)[0, 1])
                mae_a = float(np.mean(np.abs(mod.a - ref.a)))
                mae_b = float(np.mean(np.abs(mod.b - ref.b)))
                mae_c = float(np.mean(np.abs(mod.c - ref.c)))
                for rec in results:
                    if (
                        rec["area"] == area
                        and rec["density"] == density
                        and rec["n_train"] == n_train
                    ):
                        rec["param_vs_100k"] = {
                            "r_a": r_a,
                            "r_b": r_b,
                            "r_c": r_c,
                            "mae_a": mae_a,
                            "mae_b": mae_b,
                            "mae_c": mae_c,
                        }
                print(
                    f"    Stability ({density}, {n_train // 1000}k vs 100k): "
                    f"r(a)={r_a:.4f} MAE(a)={mae_a:.3f} | "
                    f"r(b)={r_b:.4f} MAE(b)={mae_b:.3f} | "
                    f"r(c)={r_c:.4f} MAE(c)={mae_c:.3f}"
                )

    (OUT_DIR / "metrics.json").write_text(json.dumps(results, indent=2))

    # Plot MT diagnostics comparing Normal vs Empirical Histogram at N=100k
    if mt_plot_payload is not None:
        y_te = mt_plot_payload["y_test"]
        fig, axes = plt.subplots(2, 2, figsize=(12, 9))

        for col, dens in enumerate(("normal", "empirical_histogram")):
            pred = mt_plot_payload[dens]["pred_ols"]
            idx_sub = np.arange(0, len(y_te), 5)  # 10k points for readable scatter
            ax = axes[0, col]
            ax.scatter(y_te[idx_sub], pred[idx_sub], s=2, alpha=0.18)
            ax.plot([300, 1000], [300, 1000], "r--", lw=1.2)
            r2 = evaluate_predictions(y_te, pred)["r2"]
            mae = evaluate_predictions(y_te, pred)["mae"]
            ax.set_title(f"MT 2017 AZUL — {dens} (N=100k)\nR²={r2:.4f}, MAE={mae:.2f} pts")
            ax.set_xlabel("Official NU_NOTA_MT")
            ax.set_ylabel("Predicted Score (OLS-scaled EAP)")
            ax.set_xlim(300, 1010)
            ax.set_ylim(300, 1010)

            ax2 = axes[1, col]
            dec = mt_plot_payload[dens]["deciles"]
            xs = [d["decile"] for d in dec]
            ax2.bar(xs, [d["mae"] for d in dec], alpha=0.7, label="MAE")
            ax2.plot(xs, [d["bias"] for d in dec], "ro-", label="Signed Bias (pred - true)")
            ax2.axhline(0, color="k", lw=0.8)
            ax2.set_title(f"Per-Decile MAE & Bias — {dens}")
            ax2.set_xlabel("Official Score Decile (1=lowest, 10=highest)")
            ax2.set_ylabel("ENEM Points")
            ax2.set_xticks(xs)
            ax2.legend()

        fig.tight_layout()
        fig.savefig(OUT_DIR / "mt_diagnostics.png", dpi=150)
        plt.close(fig)
        print(
            f"\nSaved metrics to {OUT_DIR / 'metrics.json'} "
            f"and plot to {OUT_DIR / 'mt_diagnostics.png'}"
        )


if __name__ == "__main__":
    main()
