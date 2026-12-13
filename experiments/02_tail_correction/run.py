"""Experiment 02: Diagnosing and fixing upper-tail error on ENEM 2017 AZUL.

Compares baseline N(0,1) MML-EM against:
  1. Scoring-only fixes (wider Normal EAP prior, MLE/WLE-style flat prior)
  2. Smooth Skew-Normal MML-EM (jointly estimating latent skewness in EM)
  3. Fixed Skew-Normal shape prior MML (preview of cross-year historical-shape prior)
  4. Post-hoc monotonic quantile mapping from baseline N(0,1) EAP
"""

from __future__ import annotations

import json
import time
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from scipy.optimize import minimize, minimize_scalar
from scipy.special import logsumexp
from scipy.stats import kurtosis, skew, skewnorm

from enemona.data import AREAS, load_2017_azul_area
from enemona.irt import (
    DEFAULT_D,
    PriorConfig,
    ThreePLModel,
    _e_step,
    _init_item_params,
    _item_neg_q_and_grad,
    make_normal_quadrature,
    score_eap,
)

OUT_DIR = Path("experiments/02_tail_correction")
N_TRAIN = 50_000
N_TEST = 50_000
SEED = 2017


def make_skewnorm_quadrature(
    skew_alpha: float,
    n_quad: int = 81,
    low: float = -5.0,
    high: float = 5.5,
) -> tuple[np.ndarray, np.ndarray]:
    """Standardized (mean 0, sd 1) Skew-Normal density on a quadrature grid."""
    grid = np.linspace(low, high, n_quad, dtype=np.float64)
    delta = skew_alpha / np.sqrt(1.0 + skew_alpha**2)
    mean0 = delta * np.sqrt(2.0 / np.pi)
    sd0 = np.sqrt(1.0 - 2.0 * delta**2 / np.pi)
    # Transform so standardized variable has mean=0, sd=1
    log_w = skewnorm.logpdf(grid * sd0 + mean0, a=skew_alpha)
    log_w -= logsumexp(log_w)
    w = np.exp(log_w)
    # Exact numerical re-centering on the discrete grid (keeps grid fixed)
    return grid, w


def fit_3pl_mml_skewnorm(
    responses: np.ndarray,
    observed_mask: np.ndarray,
    *,
    fixed_skew_alpha: float | None = None,
    n_quad: int = 81,
    quad_range: tuple[float, float] = (-5.0, 5.5),
    prior: PriorConfig | None = None,
    max_iter: int = 100,
    tol: float = 2e-4,
) -> tuple[ThreePLModel, float]:
    """Fit 3PL MML-EM with either a fixed or jointly-estimated Skew-Normal latent density."""
    if prior is None:
        prior = PriorConfig.bilog_default()
    resp = np.asarray(responses, dtype=np.float64)
    obs_mask = np.asarray(observed_mask, dtype=bool)
    all_observed = bool(obs_mask.all())
    obs_f = obs_mask.astype(np.float64)
    u_pos = resp * obs_f
    u_neg = (1.0 - resp) * obs_f
    n_items = resp.shape[1]

    skew_alpha = 0.0 if fixed_skew_alpha is None else float(fixed_skew_alpha)
    theta_grid, prior_w = make_skewnorm_quadrature(
        skew_alpha, n_quad=n_quad, low=quad_range[0], high=quad_range[1]
    )
    a, b, c = _init_item_params(resp, obs_mask, d_const=DEFAULT_D)
    item_bounds = [(0.05, 5.0), (-6.0, 6.0), (0.001, 0.50)]

    total_ll = float("-inf")
    max_delta = float("inf")
    converged = False
    it = 0

    for it in range(1, max_iter + 1):
        log_prior_w = np.log(np.maximum(prior_w, 1e-300))
        r_mat, n_mat, node_mass, total_ll = _e_step(
            u_pos=u_pos,
            u_neg=u_neg,
            all_observed=all_observed,
            a=a,
            b=b,
            c=c,
            theta_grid=theta_grid,
            log_prior_w=log_prior_w,
            d_const=DEFAULT_D,
        )

        a_new = np.empty_like(a)
        b_new = np.empty_like(b)
        c_new = np.empty_like(c)
        for j in range(n_items):
            x0 = np.array([a[j], b[j], c[j]], dtype=np.float64)
            res = minimize(
                _item_neg_q_and_grad,
                x0,
                args=(theta_grid, r_mat[j], n_mat[j], DEFAULT_D, prior),
                method="L-BFGS-B",
                jac=True,
                bounds=item_bounds,
                options={"maxiter": 25, "ftol": 1e-9},
            )
            a_new[j], b_new[j], c_new[j] = res.x

        max_delta = float(
            max(
                np.max(np.abs(a_new - a)),
                np.max(np.abs(b_new - b)),
                np.max(np.abs(c_new - c)),
            )
        )
        a, b, c = a_new, b_new, c_new

        if fixed_skew_alpha is None and it >= 3:
            # M-step for Skew-Normal shape maximizing sum_q node_mass[q] * log g(theta_q; alpha)
            def neg_expected_prior(alpha_cand: float, mass: np.ndarray = node_mass) -> float:
                _, w_cand = make_skewnorm_quadrature(
                    alpha_cand, n_quad=n_quad, low=quad_range[0], high=quad_range[1]
                )
                return -float(np.sum(mass * np.log(np.maximum(w_cand, 1e-300))))

            opt = minimize_scalar(neg_expected_prior, bounds=(-8.0, 8.0), method="bounded")
            skew_alpha = float(opt.x)
            _, prior_w = make_skewnorm_quadrature(
                skew_alpha, n_quad=n_quad, low=quad_range[0], high=quad_range[1]
            )

        if max_delta < tol:
            converged = True
            break

    model = ThreePLModel(
        a=a,
        b=b,
        c=c,
        theta_grid=theta_grid,
        prior_weights=prior_w,
        d_const=DEFAULT_D,
        log_likelihood=total_ll,
        n_iter=it,
        converged=converged,
        max_param_delta=max_delta,
    )
    return model, skew_alpha


def fit_ols(x: np.ndarray, y: np.ndarray) -> tuple[float, float]:
    xm, ym = float(x.mean()), float(y.mean())
    slope = float(np.sum((x - xm) * (y - ym)) / np.sum((x - xm) ** 2))
    return slope, ym - slope * xm


def quantile_map(x_train: np.ndarray, y_train: np.ndarray, x_test: np.ndarray) -> np.ndarray:
    """Smooth empirical quantile alignment (strictly monotonic rank-to-quantile map)."""
    qs = np.linspace(0.0, 1.0, 2001)
    xq = np.quantile(x_train, qs)
    yq = np.quantile(y_train, qs)
    # Deduplicate xq for np.interp
    xq_u, idx = np.unique(xq, return_index=True)
    yq_u = yq[idx]
    return np.interp(x_test, xq_u, yq_u)


def tail_metrics(y_true: np.ndarray, y_pred: np.ndarray) -> dict[str, float]:
    err = y_pred - y_true
    abs_err = np.abs(err)
    p90, p95, p99 = np.percentile(y_true, [90, 95, 99])
    m90 = y_true >= p90
    m95 = y_true >= p95
    m99 = y_true >= p99
    ss_res = float(np.sum(err**2))
    ss_tot = float(np.sum((y_true - y_true.mean()) ** 2))
    out = {
        "r2": 1.0 - ss_res / ss_tot,
        "mae": float(np.mean(abs_err)),
        "p95_ae": float(np.percentile(abs_err, 95)),
        "top10_mae": float(np.mean(abs_err[m90])),
        "top10_bias": float(np.mean(err[m90])),
        "top5_mae": float(np.mean(abs_err[m95])),
        "top5_bias": float(np.mean(err[m95])),
        "top1_mae": float(np.mean(abs_err[m99])),
        "top1_bias": float(np.mean(err[m99])),
        "max_ae": float(np.max(abs_err)),
    }
    if np.any(y_true >= 800.0):
        m800 = y_true >= 800.0
        out["gt800_n"] = int(m800.sum())
        out["gt800_mae"] = float(np.mean(abs_err[m800]))
        out["gt800_bias"] = float(np.mean(err[m800]))
    return out


def main() -> None:
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    all_results: dict[str, dict] = {}
    mt_preds: dict[str, np.ndarray] = {}
    mt_y_test: np.ndarray | None = None

    for area in AREAS:
        ds = load_2017_azul_area(area)
        rng = np.random.default_rng(SEED)
        perm = rng.permutation(len(ds.scores))
        te_idx = perm[:N_TEST]
        tr_idx = perm[N_TEST : N_TEST + N_TRAIN]

        u_tr, m_tr, y_tr = ds.responses[tr_idx], ds.observed_mask[tr_idx], ds.scores[tr_idx]
        u_te, m_te, y_te = ds.responses[te_idx], ds.observed_mask[te_idx], ds.scores[te_idx]

        # Fit empirical Skew-Normal shape to training NU_NOTA (for Oracle/Historical-shape preview)
        y_std = (y_tr - y_tr.mean()) / y_tr.std()
        alpha_emp, _, _ = skewnorm.fit(y_std)

        print(
            f"\n============ {area} 2017 AZUL (N_tr={N_TRAIN:,}, N_te={N_TEST:,}) ============\n"
            f"  Official NU_NOTA: mean={y_tr.mean():.1f}, sd={y_tr.std():.1f}, "
            f"skew={skew(y_tr):+.3f}, kurt={kurtosis(y_tr):+.3f}, "
            f"skewnorm_alpha={alpha_emp:+.2f}, P99={np.percentile(y_tr, 99):.1f}, "
            f"max={y_tr.max():.1f}"
        )

        area_res: dict[str, dict] = {
            "official_stats": {
                "mean": float(y_tr.mean()),
                "sd": float(y_tr.std()),
                "skew": float(skew(y_tr)),
                "kurt": float(kurtosis(y_tr)),
                "skewnorm_alpha": float(alpha_emp),
                "p99": float(np.percentile(y_tr, 99)),
                "max": float(y_tr.max()),
            },
            "methods": {},
        }

        # 1) Baseline Normal MML
        t0 = time.perf_counter()
        mod_norm, _ = fit_3pl_mml_skewnorm(u_tr, m_tr, fixed_skew_alpha=0.0)
        t_norm = time.perf_counter() - t0
        th_tr_n, _ = score_eap(mod_norm, u_tr, m_tr)
        th_te_n, _ = score_eap(mod_norm, u_te, m_te)
        a_n, b_n = fit_ols(th_tr_n, y_tr)
        pred_norm = a_n * th_te_n + b_n
        area_res["methods"]["M0_normal_eap"] = {
            "fit_sec": round(t_norm, 2),
            **tail_metrics(y_te, pred_norm),
        }

        # 2a) Scoring-only fix: wider Normal prior (sd=1.35) on Normal-calibrated items
        _, w_wide = make_normal_quadrature(n_quad=81, low=-5.0, high=5.5, mean=0.0, sd=1.35)
        th_tr_w, _ = score_eap(mod_norm, u_tr, m_tr, prior_weights=w_wide)
        th_te_w, _ = score_eap(mod_norm, u_te, m_te, prior_weights=w_wide)
        a_w, b_w = fit_ols(th_tr_w, y_tr)
        pred_wide = a_w * th_te_w + b_w
        area_res["methods"]["M1a_normal_cal_wide_eap"] = tail_metrics(y_te, pred_wide)

        # 2b) Scoring-only fix: flat/near-MLE prior (sd=3.0) on Normal-calibrated items
        _, w_flat = make_normal_quadrature(n_quad=81, low=-5.0, high=5.5, mean=0.0, sd=3.0)
        th_tr_f, _ = score_eap(mod_norm, u_tr, m_tr, prior_weights=w_flat)
        th_te_f, _ = score_eap(mod_norm, u_te, m_te, prior_weights=w_flat)
        a_f, b_f = fit_ols(th_tr_f, y_tr)
        pred_flat = a_f * th_te_f + b_f
        area_res["methods"]["M1b_normal_cal_flat_eap"] = tail_metrics(y_te, pred_flat)

        # 3) Joint Skew-Normal MML (blind to NU_NOTA — learns skewness from responses alone!)
        t0 = time.perf_counter()
        mod_sn, learned_alpha = fit_3pl_mml_skewnorm(u_tr, m_tr, fixed_skew_alpha=None)
        t_sn = time.perf_counter() - t0
        th_tr_sn, _ = score_eap(mod_sn, u_tr, m_tr)
        th_te_sn, _ = score_eap(mod_sn, u_te, m_te)
        a_sn, b_sn = fit_ols(th_tr_sn, y_tr)
        pred_sn = a_sn * th_te_sn + b_sn
        area_res["methods"]["M2_joint_skewnorm_mml"] = {
            "fit_sec": round(t_sn, 2),
            "learned_skew_alpha": round(learned_alpha, 3),
            **tail_metrics(y_te, pred_sn),
        }

        # 3b) Joint Skew-Normal MML calibration + Normal N(0,1) EAP scoring
        _, w_n01 = make_normal_quadrature(n_quad=81, low=-5.0, high=5.5, mean=0.0, sd=1.0)
        th_tr_sn_n, _ = score_eap(mod_sn, u_tr, m_tr, prior_weights=w_n01)
        th_te_sn_n, _ = score_eap(mod_sn, u_te, m_te, prior_weights=w_n01)
        a_sn_n, b_sn_n = fit_ols(th_tr_sn_n, y_tr)
        pred_sn_n = a_sn_n * th_te_sn_n + b_sn_n
        area_res["methods"]["M2b_joint_skewnorm_cal_normal_eap"] = tail_metrics(y_te, pred_sn_n)

        # 4) Fixed Historical-Shape Skew-Normal Prior MML (alpha = empirical area shape)
        t0 = time.perf_counter()
        mod_fix, _ = fit_3pl_mml_skewnorm(u_tr, m_tr, fixed_skew_alpha=float(alpha_emp))
        t_fix = time.perf_counter() - t0
        th_tr_fx, _ = score_eap(mod_fix, u_tr, m_tr)
        th_te_fx, _ = score_eap(mod_fix, u_te, m_te)
        a_fx, b_fx = fit_ols(th_tr_fx, y_tr)
        pred_fx = a_fx * th_te_fx + b_fx
        area_res["methods"]["M3_fixed_shape_skewnorm_mml"] = {
            "fit_sec": round(t_fix, 2),
            **tail_metrics(y_te, pred_fx),
        }

        # 4b) Fixed-Shape Skew-Normal MML calibration + Normal N(0,1) EAP scoring (INEP-like!)
        th_tr_fx_n, _ = score_eap(mod_fix, u_tr, m_tr, prior_weights=w_n01)
        th_te_fx_n, _ = score_eap(mod_fix, u_te, m_te, prior_weights=w_n01)
        a_fx_n, b_fx_n = fit_ols(th_tr_fx_n, y_tr)
        pred_fx_n = a_fx_n * th_te_fx_n + b_fx_n
        area_res["methods"]["M3b_fixed_shape_cal_normal_eap"] = tail_metrics(y_te, pred_fx_n)

        # 5) Post-hoc quantile mapping on baseline Normal EAP
        pred_qm = quantile_map(th_tr_n, y_tr, th_te_n)
        area_res["methods"]["M4_normal_eap_quantile_map"] = tail_metrics(y_te, pred_qm)

        # 5b) Post-hoc quantile mapping on Joint Skew-Normal MML EAP
        pred_qm_sn = quantile_map(th_tr_sn, y_tr, th_te_sn)
        area_res["methods"]["M4b_skewnorm_eap_quantile_map"] = tail_metrics(y_te, pred_qm_sn)

        print(
            f"  {'Method':34s} | {'R2':6s} | {'MAE':5s} | {'Top10':5s} ({'Bias':6s}) | "
            f"{'Top5':5s} ({'Bias':6s}) | {'Top1':5s} ({'Bias':6s}) | {'Max':6s}"
        )
        for name, m in area_res["methods"].items():
            extra = f" [alpha={m['learned_skew_alpha']:+.2f}]" if "learned_skew_alpha" in m else ""
            print(
                f"  {name:34s} | {m['r2']:.4f} | {m['mae']:5.2f} | "
                f"{m['top10_mae']:5.2f} ({m['top10_bias']:+6.2f}) | "
                f"{m['top5_mae']:5.2f} ({m['top5_bias']:+6.2f}) | "
                f"{m['top1_mae']:5.2f} ({m['top1_bias']:+6.2f}) | {m['max_ae']:6.2f}{extra}"
            )

        all_results[area] = area_res
        if area == "MT":
            mt_y_test = y_te
            mt_preds = {
                "M0: Normal MML + Normal EAP": pred_norm,
                "M2: Joint Skew-Normal MML": pred_sn,
                "M3: Fixed-Shape SkewNorm MML": pred_fx,
                "M4: Normal EAP + Quantile Map": pred_qm,
            }

    (OUT_DIR / "metrics.json").write_text(json.dumps(all_results, indent=2))

    if mt_y_test is not None:
        fig, axes = plt.subplots(2, 2, figsize=(12, 9))
        idx_sub = np.arange(0, len(mt_y_test), 4)
        for ax, (title, pred) in zip(axes.flat, mt_preds.items(), strict=True):
            m = tail_metrics(mt_y_test, pred)
            ax.scatter(mt_y_test[idx_sub], pred[idx_sub], s=2, alpha=0.18)
            ax.plot([300, 1000], [300, 1000], "r--", lw=1.2)
            ax.set_title(
                f"{title}\nMAE={m['mae']:.2f} | Top1% MAE={m['top1_mae']:.2f} "
                f"(bias={m['top1_bias']:+.1f})"
            )
            ax.set_xlabel("Official NU_NOTA_MT")
            ax.set_ylabel("Predicted Score")
            ax.set_xlim(320, 1005)
            ax.set_ylim(320, 1005)
        fig.tight_layout()
        fig.savefig(OUT_DIR / "mt_tail_comparison.png", dpi=150)
        plt.close(fig)
        print(f"\nSaved {OUT_DIR / 'metrics.json'} and {OUT_DIR / 'mt_tail_comparison.png'}")


if __name__ == "__main__":
    main()
