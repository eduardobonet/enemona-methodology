"""Experiment 07: Fixing the Below-650 Extrapolation Drop Under Severe High-Score Bias & Poisoning.

Compares across all 9 adversarial scenarios (ENEM 2020 MT, N=10,000, zero 2020 official scores):
  - M0_naive: Original Naive 3PL MML + linear [Q15, Q85] item-bank anchor
  - M1_robust_linear: Exp 06 Robust Pipeline (Dedup + Mixture EM + Split-l_z) + linear [Q40, Q85]
  - M2_robust_unwarped: Exp 06 Robust Pipeline + Smooth C-inf Two-Slope Piecewise Unwarping
                        (exact [Q40, Q85] on hard items, unwarps stretched <Q40 easy items onto
                        prior-year 2014-2017 [Q08, Q40] with exact local Jacobian a* = a / phi'(b))
"""

from __future__ import annotations

import importlib.util
import json
import time
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from scipy.stats import pearsonr

from enemona.data import load_2020_official_params, load_area
from enemona.irt import DEFAULT_D, PriorConfig, fit_3pl_mml, score_eap
from enemona.robust_irt import (
    INEP_2009_SCALE,
    INEP_N_QUAD,
    INEP_QUAD_RANGE,
    dedup_cap_responses,
    fit_3pl_mml_robust,
    piecewise_unwarp_params,
    robust_align_params,
    score_on_inep_scale,
)

OUT_DIR = Path("experiments/07_lower_tail_correction")
PRIOR_YEARS = (2014, 2015, 2017)
N_TEST = 60_000
BASE_SEED = 202006


def _load_exp06_module():
    spec = importlib.util.spec_from_file_location(
        "exp06_mod", "experiments/06_adversarial_robustness/run.py"
    )
    mod = importlib.util.module_from_spec(spec)
    assert spec and spec.loader
    spec.loader.exec_module(mod)
    return mod


def build_mt_prior_bank_full() -> dict[str, float]:
    """Compute 2014-2017 MT item-bank quantiles on the 2009 scale (zero 2020 data)."""
    a_2009, b_2009 = INEP_2009_SCALE["MT"]
    b_pool, c_pool = [], []
    for yr in PRIOR_YEARS:
        ds = load_area(yr, "MT")
        idx = np.random.default_rng(1000 + yr).choice(len(ds.scores), size=35_000, replace=False)
        u, m, y = ds.responses[idx], ds.observed_mask[idx], ds.scores[idx]
        mod = fit_3pl_mml(
            u,
            m,
            n_quad=INEP_N_QUAD,
            quad_range=INEP_QUAD_RANGE,
            d_const=DEFAULT_D,
            prior=PriorConfig.bilog_default(),
            max_iter=85,
            tol=3e-4,
        )
        th, _ = score_eap(mod, u, m)
        mu_y = float((y.mean() - b_2009) / a_2009)
        sd_y = float(y.std() / max(a_2009 * th.std(), 1e-6))
        b_pool.append(sd_y * mod.b + mu_y)
        c_pool.append(mod.c)

    b_all = np.concatenate(b_pool)
    c_all = np.concatenate(c_pool)
    q08, q15, q40, q50, q85 = np.quantile(b_all, [0.08, 0.15, 0.40, 0.50, 0.85])
    return {
        "q08": float(q08),
        "q15": float(q15),
        "q40": float(q40),
        "q50": float(q50),
        "q85": float(q85),
        "c_mean": float(np.mean(c_all)),
    }


def eval_full_bands(y_true: np.ndarray, y_pred: np.ndarray) -> dict[str, dict[str, float]]:
    err = y_pred - y_true
    ae = np.abs(err)
    bands = {
        "all": np.ones_like(y_true, dtype=bool),
        "lt_650": y_true < 650.0,
        "lt_550": y_true < 550.0,
        "550_700": (y_true >= 550.0) & (y_true < 700.0),
        "700_800": (y_true >= 700.0) & (y_true < 800.0),
        "800_900": (y_true >= 800.0) & (y_true < 900.0),
        "900_975": y_true >= 900.0,
        "ge_800": y_true >= 800.0,
    }
    return {
        k: {"mae": round(float(ae[m].mean()), 2), "bias": round(float(err[m].mean()), 2)}
        for k, m in bands.items()
    }


def main() -> None:
    t0 = time.perf_counter()
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    e6 = _load_exp06_module()
    ref = build_mt_prior_bank_full()
    c_m = ref["c_mean"]
    robust_prior = PriorConfig(
        log_a_mean=0.0,
        log_a_sd=0.45,
        b_mean=0.0,
        b_sd=2.5,
        c_alpha=40.0 * c_m,
        c_beta=40.0 * (1.0 - c_m),
    )

    ds = load_area(2020, "MT")
    items = load_2020_official_params("MT", ds.co_prova)
    vi = items.filter(items["string_idx"].is_in(ds.valid_item_indices.tolist()))
    a_off = vi["NU_PARAM_A"].to_numpy()
    b_off = vi["NU_PARAM_B"].to_numpy()
    c_off = vi["NU_PARAM_C"].to_numpy()

    rng = np.random.default_rng(BASE_SEED)
    perm = rng.permutation(len(ds.scores))
    te_idx = perm[:N_TEST]
    pool_idx = perm[N_TEST:]
    u_test, m_test, y_test = ds.responses[te_idx], ds.observed_mask[te_idx], ds.scores[te_idx]

    scenarios = [
        ("P0_clean_plus200", "Clean +200 pt Bias (0% Poison)"),
        ("P1_fake_perfects_20pct", "20% Fake Perfects (42-44/44)"),
        ("P2_bot_spam_25pct", "25% Random + All-Same-Letter Bots"),
        ("P3_wrong_booklet_20pct", "20% Wrong Booklet / Half-Shifted"),
        ("P4_viral_clone_20pct", "20% Viral Cloned Key Templates"),
        ("P5_wishful_flippers_20pct", "20% Wishful-Thinking Flippers"),
        ("P6_bimodal_bias_15pct", "Bimodal Selection Bias + 15% Mix"),
        ("P7_hard_gt750_15pct", "Hard Cutoff >=750 (+285pt) + 15%"),
        ("P8_kitchen_sink_30pct", "Kitchen-Sink 30% Attack (+250pt)"),
    ]

    results: dict[str, dict] = {"prior_bank": ref, "scenarios": {}}
    plot_curves: dict[str, dict[str, np.ndarray]] = {}

    print("============= EXPERIMENT 07: Full-Spectrum Lower-Tail Unwarping (2020 MT) =============")
    for idx_s, (s_key, s_title) in enumerate(scenarios):
        u_tr, m_tr, _, y_gen = e6.generate_scenario(ds, pool_idx, s_key, seed=BASE_SEED + idx_s)

        # M0: Original Naive
        m0 = fit_3pl_mml(
            u_tr,
            m_tr,
            n_quad=INEP_N_QUAD,
            quad_range=INEP_QUAD_RANGE,
            d_const=DEFAULT_D,
            prior=PriorConfig.bilog_default(),
            max_iter=85,
            tol=3e-4,
        )
        a0, b0, _, _ = robust_align_params(
            m0.a * DEFAULT_D,
            m0.b,
            ref_b_center=ref["q50"],
            ref_b_scale=ref["q85"] - ref["q15"],
            trim_quantiles=(0.15, 0.85),
        )
        yp0, _ = score_on_inep_scale("MT", a0, b0, m0.c, u_test, m_test)

        # Robust EM fit (shared between M1 linear and M2 piecewise unwarped)
        u_cap, m_cap, _ = dedup_cap_responses(u_tr, m_tr, max_copies=5, seed=BASE_SEED + idx_s)
        rob = fit_3pl_mml_robust(
            u_cap,
            m_cap,
            n_quad=INEP_N_QUAD,
            quad_range=INEP_QUAD_RANGE,
            prior=robust_prior,
            p_perf=0.975,
            split_half_lz_cutoff=-2.2,
            max_iter=85,
            tol=3e-4,
        )
        a_log = rob.model.a * DEFAULT_D

        # M1: Linear [Q40, Q85] alignment
        a1, b1, _, _ = robust_align_params(
            a_log,
            rob.model.b,
            ref_b_center=ref["q50"],
            ref_b_scale=ref["q85"] - ref["q40"],
            trim_quantiles=(0.40, 0.85),
        )
        yp1, _ = score_on_inep_scale("MT", a1, b1, rob.model.c, u_test, m_test)

        # M2: Smooth C-infinity Two-Slope Piecewise Unwarping
        a2, b2, sig_lo, sig_hi = piecewise_unwarp_params(
            a_log,
            rob.model.b,
            ref_b_q08=ref["q08"],
            ref_b_q40=ref["q40"],
            ref_b_q50=ref["q50"],
            ref_b_q85=ref["q85"],
        )
        yp2, _ = score_on_inep_scale("MT", a2, b2, rob.model.c, u_test, m_test)

        def _pack(aa, bb, cc, yp):
            return {
                "b_r": round(float(pearsonr(bb, b_off).statistic), 4),
                "b_mae": round(float(np.mean(np.abs(bb - b_off))), 4),
                "a_r": round(float(pearsonr(aa, a_off).statistic), 4),
                "c_mae": round(float(np.mean(np.abs(cc - c_off))), 4),
                "bands": eval_full_bands(y_test, yp),
            }

        e0 = _pack(a0, b0, m0.c, yp0)
        e1 = _pack(a1, b1, rob.model.c, yp1)
        e2 = _pack(a2, b2, rob.model.c, yp2)

        results["scenarios"][s_key] = {
            "title": s_title,
            "genuine_mean": round(float(y_gen.mean()), 1),
            "sig_lo": round(sig_lo, 4),
            "sig_hi": round(sig_hi, 4),
            "M0_naive": e0,
            "M1_linear": e1,
            "M2_unwarped": e2,
        }
        plot_curves[s_key] = {"yp0": yp0, "yp1": yp1, "yp2": yp2}

        print(f"\n{s_key} (sig_lo={sig_lo:.2f}, sig_hi={sig_hi:.2f})")
        for lbl, ev in [("M0_naive   ", e0), ("M1_linear  ", e1), ("M2_unwarped", e2)]:
            bd = ev["bands"]
            print(
                f"  {lbl} | b_MAE={ev['b_mae']:.3f} | ALL={bd['all']['mae']:4.1f} | "
                f"<650={bd['lt_650']['mae']:4.1f}({bd['lt_650']['bias']:+5.1f}) | "
                f"700-800={bd['700_800']['mae']:4.1f}({bd['700_800']['bias']:+5.1f}) | "
                f"800-900={bd['800_900']['mae']:4.1f}({bd['800_900']['bias']:+5.1f}) | "
                f"900+={bd['900_975']['mae']:4.1f}({bd['900_975']['bias']:+5.1f})"
            )

    (OUT_DIR / "metrics.json").write_text(json.dumps(results, indent=2))

    # Plot 1: 3x3 full-spectrum (400-975) error curves: M0 vs M1 Linear vs M2 Unwarped
    edges = np.arange(400.0, 976.0, 25.0)
    fig, axes = plt.subplots(3, 3, figsize=(15, 11.5), sharex=True, sharey=True)
    for ax, (s_key, s_title) in zip(axes.flat, scenarios, strict=True):
        pc = plot_curves[s_key]
        c0, b0_c, _ = e6.binned_error_curve(y_test, pc["yp0"], edges)
        c1, b1_c, _ = e6.binned_error_curve(y_test, pc["yp1"], edges)
        c2, b2_c, m2_c = e6.binned_error_curve(y_test, pc["yp2"], edges)

        ax.axhline(0.0, color="black", lw=0.9, ls="--", alpha=0.6)
        ax.axvspan(750, 975, color="#e8f4f8", alpha=0.55)
        ax.plot(c0, b0_c, color="#d62728", lw=1.7, alpha=0.85, label="M0: Original Naive")
        ax.plot(c1, b1_c, color="#ff7f0e", lw=1.6, ls="--", label="M1: Robust Linear [Q40,Q85]")
        ax.plot(c2, b2_c, color="#1f77b4", lw=2.3, label="M2: Robust + Piecewise Unwarped")
        ax.fill_between(c2, b2_c - m2_c, b2_c + m2_c, color="#1f77b4", alpha=0.12)

        e1_all = results["scenarios"][s_key]["M1_linear"]["bands"]["all"]["mae"]
        e2_all = results["scenarios"][s_key]["M2_unwarped"]["bands"]["all"]["mae"]
        e2_hi = results["scenarios"][s_key]["M2_unwarped"]["bands"]["ge_800"]["mae"]
        ax.set_title(
            f"{s_title}\nALL MAE: {e1_all:.0f}->{e2_all:.0f} | >=800 MAE: {e2_hi:.0f}",
            fontsize=8.8,
        )
        ax.set_ylim(-85, 85)
        ax.set_xlim(400, 975)
        ax.grid(alpha=0.25)

    axes[0, 0].legend(fontsize=7.8, loc="lower left")
    for ax in axes[2, :]:
        ax.set_xlabel("Official 2020 NU_NOTA_MT")
    for ax in axes[:, 0]:
        ax.set_ylabel("Signed Error: Pred - Official (pts)")
    fig.suptitle(
        "ENEM 2020 MT Full-Spectrum (400-975) Error: M0 vs. M1 Linear vs. M2 Piecewise Unwarped\n"
        "(Zero 2020 official scores; blue ribbon = M2 ±MAE)",
        fontsize=11.5,
    )
    fig.tight_layout()
    fig.savefig(OUT_DIR / "full_spectrum_error_m0_m1_m2.png", dpi=150)
    plt.close(fig)

    # Plot 2: Side-by-side MAE comparison for ALL, <650, and >=800 across all 9 scenarios
    fig, axes = plt.subplots(1, 3, figsize=(15, 5.2))
    labels = [s[0].split("_", 1)[0] + "\n" + s[1].split("(")[0].strip()[:18] for s in scenarios]
    x = np.arange(len(scenarios))
    w = 0.27

    for ax, band_key, title in [
        (axes[0], "all", "Overall Score MAE (400-975)"),
        (axes[1], "lt_650", "Lower-Tail Score MAE (<650)"),
        (axes[2], "ge_800", "Upper-Tail Score MAE (>=800)"),
    ]:
        v0 = [results["scenarios"][s[0]]["M0_naive"]["bands"][band_key]["mae"] for s in scenarios]
        v1 = [results["scenarios"][s[0]]["M1_linear"]["bands"][band_key]["mae"] for s in scenarios]
        v2 = [
            results["scenarios"][s[0]]["M2_unwarped"]["bands"][band_key]["mae"] for s in scenarios
        ]
        ax.bar(x - w, v0, width=w, color="#d62728", alpha=0.85, label="M0: Original Naive")
        ax.bar(x, v1, width=w, color="#ff7f0e", alpha=0.82, label="M1: Robust Linear")
        ax.bar(x + w, v2, width=w, color="#1f77b4", alpha=0.92, label="M2: Robust + Unwarped")
        ax.set_xticks(x)
        ax.set_xticklabels(labels, rotation=42, ha="right", fontsize=7.5)
        ax.set_title(title, fontsize=9.8)
        ax.set_ylabel("MAE (ENEM pts)")
        ax.grid(axis="y", alpha=0.25)
    axes[0].legend(fontsize=8)
    fig.tight_layout()
    fig.savefig(OUT_DIR / "lower_vs_upper_mae_bars.png", dpi=150)
    plt.close(fig)

    print(f"\nCompleted Experiment 07 in {time.perf_counter() - t0:.1f}s. Saved to {OUT_DIR}/")


if __name__ == "__main__":
    main()
