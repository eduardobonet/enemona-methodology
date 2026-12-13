"""Experiment 12: Direct comparison — Bonet (2015, Quero Minha Nota) vs. Enemona (2026 M2).

Evaluates both methods head-to-head on out-of-time ENEM 2021 (zero 2021 leakage) across all 4
areas under:
  1. Unbiased national SRS (the idealized regime tested in the 2015 thesis)
  2. Realistic exam-night conditions (severe high-score self-selection bias + 15% mixed poison)

Produces a publication-quality 4-panel comparison figure:
  fig_2015_vs_2026_comparison.png
"""

from __future__ import annotations

import json
import time
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.special import expit

from enemona.data import (
    AreaDataset,
    filter_dataset_to_active_official_items,
    load_area,
    load_official_params,
)
from enemona.irt import DEFAULT_D, PriorConfig, fit_3pl_mml, score_eap
from enemona.robust_irt import (
    INEP_N_QUAD,
    INEP_QUAD_RANGE,
    dedup_cap_responses,
    fit_3pl_mml_robust,
    piecewise_unwarp_params,
    score_on_inep_scale,
)

ROOT = Path(__file__).resolve().parents[2]
OUT_DIR = Path(__file__).resolve().parent
PARSED_ROOT = ROOT / "parsed_data"
EXP11_METRICS = ROOT / "experiments" / "11_sliding_window_prior" / "metrics.json"

AREAS = ("MT", "CN", "CH", "LC")
# Exact tuned linear constants from Bonet (2015, UFSC PFC Chapter 2)
BONET_2015_SCALE: dict[str, tuple[float, float]] = {
    "MT": (120.0, 505.0),
    "CN": (100.0, 500.0),
    "CH": (100.0, 500.0),
    "LC": (80.0, 495.0),
}
N_CAL = 10_000
N_TEST = 20_000
MAX_ITER = 75
TOL = 3e-4


def draw_biased(
    ds: AreaDataset,
    pool_idx: np.ndarray,
    n_genuine: int,
    gamma_theta: float,
    gamma_ses: float,
    center_pct: float,
    seed: int,
) -> np.ndarray:
    rng = np.random.default_rng(seed)
    if gamma_theta == 0.0 and gamma_ses == 0.0:
        return pool_idx[rng.choice(len(pool_idx), size=n_genuine, replace=False)]
    sc = ds.scores[pool_idx]
    z = (sc - sc.mean()) / max(sc.std(), 1e-6)
    ses = np.zeros(len(pool_idx), dtype=np.float64)
    if "TP_ESCOLA" in ds.metadata.columns:
        ses += (ds.metadata["TP_ESCOLA"].to_numpy()[pool_idx] == 3).astype(np.float64)
    if "Q006" in ds.metadata.columns:
        ses += np.isin(ds.metadata["Q006"].to_numpy()[pool_idx], list("JKLMNOPQ")).astype(
            np.float64
        )
    logits = gamma_theta * z + gamma_ses * ses
    w = np.maximum(expit(logits - np.percentile(logits, center_pct)), 1e-12)
    return pool_idx[rng.choice(len(pool_idx), size=n_genuine, replace=False, p=w / w.sum())]


def inject_mixed_poison(
    u_gen: np.ndarray, m_gen: np.ndarray, n_poison: int, seed: int
) -> tuple[np.ndarray, np.ndarray]:
    if n_poison == 0:
        return u_gen.copy(), m_gen.copy()
    rng = np.random.default_rng(seed)
    n_gen, n_items = u_gen.shape
    n_perf = int(round(n_poison * 0.40))
    n_rand = int(round(n_poison * 0.35))
    n_book = n_poison - n_perf - n_rand

    m_p = m_gen[rng.integers(0, n_gen, size=n_poison)].copy()
    u_p = np.zeros((n_poison, n_items), dtype=np.float64)
    cur = 0
    for i in range(n_perf):
        oj = np.flatnonzero(m_p[cur + i])
        u_p[cur + i, oj] = 1.0
        if rng.random() >= 0.70:
            u_p[cur + i, rng.choice(oj, size=int(rng.integers(1, 3)), replace=False)] = 0.0
    cur += n_perf
    for i in range(n_rand):
        oj = np.flatnonzero(m_p[cur + i])
        u_p[cur + i, oj] = (rng.random(len(oj)) < rng.uniform(0.16, 0.25)).astype(np.float64)
    cur += n_rand
    for i, dr in enumerate(rng.integers(0, n_gen, size=n_book)):
        oj = np.flatnonzero(m_gen[dr])
        m_p[cur + i] = m_gen[dr]
        if i % 2 == 0:
            u_p[cur + i, oj] = (rng.random(len(oj)) < 0.20).astype(np.float64)
        else:
            row = u_gen[dr].copy()
            sp = int(rng.integers(max(1, len(oj) // 3), (2 * len(oj)) // 3))
            row[oj[sp:]] = (rng.random(len(oj) - sp) < 0.20).astype(np.float64)
            u_p[cur + i] = row

    u_all = np.vstack([u_gen, u_p])
    m_all = np.vstack([m_gen, m_p])
    order = rng.permutation(len(u_all))
    return u_all[order], m_all[order]


def run_bonet_2015(
    area: str, u_tr: np.ndarray, m_tr: np.ndarray, u_te: np.ndarray, m_te: np.ndarray
) -> np.ndarray:
    """Bonet (2015): blind N(0,1) 3PL MML + fixed area linear scaling (no dedup/mix/unwarp)."""
    mod = fit_3pl_mml(
        u_tr,
        m_tr,
        n_quad=INEP_N_QUAD,
        quad_range=INEP_QUAD_RANGE,
        prior=PriorConfig.bilog_default(),
        max_iter=MAX_ITER,
        tol=TOL,
    )
    th_eap, _ = score_eap(mod, u_te, m_te)
    slope, intercept = BONET_2015_SCALE[area]
    return slope * th_eap + intercept


def run_enemona_2026(
    area: str,
    u_tr: np.ndarray,
    m_tr: np.ndarray,
    u_te: np.ndarray,
    m_te: np.ndarray,
    ref: dict[str, float],
) -> np.ndarray:
    """Enemona (2026 M2 Blind): dedup + c_mean prior + 3-comp mix + split-half l_z + unwarp."""
    u_d, m_d, _ = dedup_cap_responses(u_tr, m_tr, max_copies=5, seed=42)
    c_m = ref["c_mean"]
    prior = PriorConfig(
        log_a_mean=0.0,
        log_a_sd=0.45,
        b_mean=0.0,
        b_sd=2.5,
        c_alpha=40.0 * c_m,
        c_beta=40.0 * (1.0 - c_m),
    )
    rob = fit_3pl_mml_robust(
        u_d,
        m_d,
        n_quad=INEP_N_QUAD,
        quad_range=INEP_QUAD_RANGE,
        prior=prior,
        max_iter=MAX_ITER,
        tol=TOL,
        p_perf=0.975,
        split_half_lz_cutoff=-2.2,
    )
    a_uw, b_uw, _, _ = piecewise_unwarp_params(
        rob.model.a * DEFAULT_D,
        rob.model.b,
        ref_b_q08=ref["q08"],
        ref_b_q40=ref["q40"],
        ref_b_q50=ref["q50"],
        ref_b_q85=ref["q85"],
    )
    pred, _ = score_on_inep_scale(area, a_uw, b_uw, rob.model.c, u_te, m_te)
    return pred


def binned_error_stats(
    y_true: np.ndarray, y_pred: np.ndarray, edges: np.ndarray
) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    err = y_pred - y_true
    centers, meds, q25s, q75s = [], [], [], []
    for lo, hi in zip(edges[:-1], edges[1:], strict=False):
        sel = (y_true >= lo) & (y_true < hi)
        if sel.sum() >= 30:
            centers.append(0.5 * (lo + hi))
            meds.append(float(np.median(err[sel])))
            q25s.append(float(np.quantile(err[sel], 0.25)))
            q75s.append(float(np.quantile(err[sel], 0.75)))
    return np.array(centers), np.array(meds), np.array(q25s), np.array(q75s)


def main() -> None:
    t0 = time.perf_counter()
    exp11 = json.loads(EXP11_METRICS.read_text(encoding="utf-8"))
    yearly = exp11["part1_historical_recovery"]["yearly_refs"]

    def get_3yr_ref(area: str) -> dict[str, float]:
        yrs = [yearly[area][y] for y in ("2015", "2017", "2020")]
        return {k: float(np.mean([r[k] for r in yrs])) for k in ("q08", "q40", "q50", "q85", "c_mean")}

    def get_2020_ref(area: str) -> dict[str, float]:
        r = yearly[area]["2020"]
        return {k: float(r[k]) for k in ("q08", "q40", "q50", "q85", "c_mean")}

    summary: dict = {"srs": {}, "biased_poisoned": {}}
    saved_curves: dict = {}

    for area in AREAS:
        ds_r = load_area(2021, area, parsed_root=PARSED_ROOT)
        ds, _ = filter_dataset_to_active_official_items(
            ds_r, load_official_params(2021, area, ds_r.co_prova, parsed_root=PARSED_ROOT)
        )
        rng = np.random.default_rng(700 + AREAS.index(area))
        perm = rng.permutation(len(ds.scores))
        te_idx, pool_idx = perm[:N_TEST], perm[N_TEST:]
        u_te, m_te, y_te = ds.responses[te_idx], ds.observed_mask[te_idx], ds.scores[te_idx]

        ref_3yr = get_3yr_ref(area)
        ref_2020 = get_2020_ref(area)

        # 1. Clean unbiased SRS (2015 thesis idealized setting)
        g_srs = draw_biased(ds, pool_idx, N_CAL, 0.0, 0.0, 50.0, seed=100 + AREAS.index(area))
        p15_srs = run_bonet_2015(area, ds.responses[g_srs], ds.observed_mask[g_srs], u_te, m_te)
        p26_srs = run_enemona_2026(
            area, ds.responses[g_srs], ds.observed_mask[g_srs], u_te, m_te, ref_3yr
        )

        # 2. Realistic exam-night: severe bias + 15% mixed poison
        n_pois = int(round(N_CAL * 0.15))
        g_bp = draw_biased(
            ds, pool_idx, N_CAL - n_pois, 3.5, 0.6, 90.0, seed=200 + AREAS.index(area)
        )
        u_bp, m_bp = inject_mixed_poison(
            ds.responses[g_bp], ds.observed_mask[g_bp], n_pois, seed=300 + AREAS.index(area)
        )
        bias_pts = float(ds.scores[g_bp].mean() - ds.scores.mean())
        p15_bp = run_bonet_2015(area, u_bp, m_bp, u_te, m_te)
        p26_3yr_bp = run_enemona_2026(area, u_bp, m_bp, u_te, m_te, ref_3yr)
        p26_20_bp = run_enemona_2026(area, u_bp, m_bp, u_te, m_te, ref_2020)

        def _metrics(yp: np.ndarray, yt: np.ndarray = y_te) -> dict[str, float]:
            err = yp - yt
            ae = np.abs(err)
            p99 = float(np.quantile(yt, 0.99))
            return {
                "mae": round(float(ae.mean()), 2),
                "rmse": round(float(np.sqrt(np.mean(err**2))), 2),
                "bias": round(float(err.mean()), 2),
                "p95": round(float(np.quantile(ae, 0.95)), 2),
                "top1_mae": round(float(ae[yt >= p99].mean()), 2),
            }

        summary["srs"][area] = {
            "bonet_2015": _metrics(p15_srs),
            "enemona_2026_3yr": _metrics(p26_srs),
        }
        summary["biased_poisoned"][area] = {
            "genuine_bias_pts": round(bias_pts, 1),
            "bonet_2015": _metrics(p15_bp),
            "enemona_2026_3yr": _metrics(p26_3yr_bp),
            "enemona_2026_2020prior": _metrics(p26_20_bp),
        }
        print(
            f"2021 {area} | SRS MAE: 2015={summary['srs'][area]['bonet_2015']['mae']:5.1f} -> "
            f"2026={summary['srs'][area]['enemona_2026_3yr']['mae']:4.1f} | "
            f"EXAM-NIGHT (bias={bias_pts:+5.1f}pt, 15% poison) MAE: "
            f"2015={summary['biased_poisoned'][area]['bonet_2015']['mae']:5.1f} -> "
            f"2026(2020)={summary['biased_poisoned'][area]['enemona_2026_2020prior']['mae']:4.1f} / "
            f"2026(3yr)={summary['biased_poisoned'][area]['enemona_2026_3yr']['mae']:4.1f}"
        )

        if area in ("MT", "LC"):
            saved_curves[area] = {
                "y_te": y_te,
                "p15_srs": p15_srs,
                "p26_srs": p26_srs,
                "p15_bp": p15_bp,
                "p26_3yr_bp": p26_3yr_bp,
                "p26_20_bp": p26_20_bp,
            }

    # Build publication-quality 4-panel figure
    fig, axes = plt.subplots(2, 2, figsize=(15, 11.2))
    fig.suptitle(
        "10 Years of ENEM TRI Estimation: Bonet (2015) vs. Enemona (2026 M2 — 100% Blind on ENEM 2021)",
        fontsize=14,
        fontweight="bold",
        y=0.985,
    )

    c_2015 = "#d64541"  # crimson red
    c_2026 = "#1f9d8b"  # teal
    c_2026_alt = "#264653"  # deep navy
    c_srs = "#7f8c8d"  # slate gray

    # Panel A: Scatter Predicted vs Official on 2021 MT Exam-Night (Biased + 15% Poison)
    ax = axes[0, 0]
    mt = saved_curves["MT"]
    rng_p = np.random.default_rng(7)
    sub = rng_p.choice(len(mt["y_te"]), size=2500, replace=False)
    y_sub = mt["y_te"][sub]
    m15_mt = summary["biased_poisoned"]["MT"]["bonet_2015"]["mae"]
    m26_mt = summary["biased_poisoned"]["MT"]["enemona_2026_2020prior"]["mae"]
    ax.scatter(
        y_sub,
        mt["p15_bp"][sub],
        s=7,
        alpha=0.28,
        color=c_2015,
        label=f"Bonet 2015 (MAE = {m15_mt:.1f} pts)",
    )
    ax.scatter(
        y_sub,
        mt["p26_20_bp"][sub],
        s=7,
        alpha=0.28,
        color=c_2026,
        label=f"Enemona 2026 M2 Blind (MAE = {m26_mt:.1f} pts)",
    )
    ax.plot([300, 960], [300, 960], "k--", lw=1.5, label="Perfect Prediction (y = x)")
    ax.set_xlim(320, 960)
    ax.set_ylim(200, 980)
    ax.set_xlabel("Official ENEM 2021 Math Score (NU_NOTA_MT)")
    ax.set_ylabel("Predicted Score")
    ax.set_title(
        "A. 2021 Math — Realistic Exam Night (+183 pt Bias + 15% Poison)",
        fontsize=11,
        fontweight="bold",
    )
    ax.legend(loc="upper left", markerscale=2.5, fontsize=9)
    ax.grid(alpha=0.28)

    # Panel B: Signed Error Profile across Official Score (2021 MT)
    ax = axes[0, 1]
    edges_mt = np.arange(350, 975, 45)
    c15_s, m15_s, _, _ = binned_error_stats(mt["y_te"], mt["p15_srs"], edges_mt)
    c15_b, m15_b, q25_15, q75_15 = binned_error_stats(mt["y_te"], mt["p15_bp"], edges_mt)
    c26_b, m26_b, q25_26, q75_26 = binned_error_stats(mt["y_te"], mt["p26_20_bp"], edges_mt)

    ax.axhline(0.0, color="black", lw=1.2, ls="--")
    ax.plot(
        c15_s,
        m15_s,
        color=c_srs,
        ls=":",
        lw=2.0,
        marker="^",
        ms=5,
        label="Bonet 2015 (Clean Unbiased SRS only)",
    )
    ax.fill_between(c15_b, q25_15, q75_15, color=c_2015, alpha=0.15)
    ax.plot(
        c15_b,
        m15_b,
        color=c_2015,
        lw=2.4,
        marker="o",
        ms=5,
        label="Bonet 2015 (Exam Night: +183pt + 15% Poison)",
    )
    ax.fill_between(c26_b, q25_26, q75_26, color=c_2026, alpha=0.22)
    ax.plot(
        c26_b,
        m26_b,
        color=c_2026,
        lw=2.6,
        marker="s",
        ms=5,
        label="Enemona 2026 M2 Blind (Exam Night, IQR ribbon)",
    )
    ax.set_xlabel("Official ENEM 2021 Math Score")
    ax.set_ylabel("Signed Error: Predicted − Official (ENEM pts)")
    ax.set_title(
        "B. Signed Error Curve Across Score Spectrum (2021 Math)",
        fontsize=11,
        fontweight="bold",
    )
    ax.legend(loc="lower left", fontsize=8.5)
    ax.grid(alpha=0.28)

    # Panel C: Clean Unbiased SRS Comparison (2021 Languages LC — Fixing 2015's U-Shape!)
    ax = axes[1, 0]
    lc = saved_curves["LC"]
    edges_lc = np.arange(320, 740, 30)
    c15_ls, m15_ls, q25_l15, q75_l15 = binned_error_stats(lc["y_te"], lc["p15_srs"], edges_lc)
    c26_ls, m26_ls, q25_l26, q75_l26 = binned_error_stats(lc["y_te"], lc["p26_srs"], edges_lc)
    ax.axhline(0.0, color="black", lw=1.2, ls="--")
    ax.fill_between(c15_ls, q25_l15, q75_l15, color=c_2015, alpha=0.16)
    ax.plot(
        c15_ls,
        m15_ls,
        color=c_2015,
        lw=2.4,
        marker="o",
        ms=5,
        label=f"Bonet 2015 SRS (MAE = {summary['srs']['LC']['bonet_2015']['mae']:.1f} pts)",
    )
    ax.fill_between(c26_ls, q25_l26, q75_l26, color=c_2026, alpha=0.22)
    ax.plot(
        c26_ls,
        m26_ls,
        color=c_2026,
        lw=2.6,
        marker="s",
        ms=5,
        label=f"Enemona 2026 M2 3-Yr Window SRS (MAE = {summary['srs']['LC']['enemona_2026_3yr']['mae']:.1f} pts)",
    )
    ax.set_xlabel("Official ENEM 2021 Languages Score (NU_NOTA_LC)")
    ax.set_ylabel("Signed Error: Predicted − Official (ENEM pts)")
    ax.set_title(
        "C. Even on Unbiased SRS (2021 LC): Eliminating 2015's Tail Drift",
        fontsize=11,
        fontweight="bold",
    )
    ax.legend(loc="lower left", fontsize=9)
    ax.grid(alpha=0.28)

    # Panel D: All 4 Areas Bar Chart under Exam-Night Bias + 15% Poison (ENEM 2021)
    ax = axes[1, 1]
    x = np.arange(len(AREAS))
    w = 0.26
    y_2015 = [summary["biased_poisoned"][a]["bonet_2015"]["mae"] for a in AREAS]
    y_2026_20 = [summary["biased_poisoned"][a]["enemona_2026_2020prior"]["mae"] for a in AREAS]
    y_2026_3y = [summary["biased_poisoned"][a]["enemona_2026_3yr"]["mae"] for a in AREAS]

    b1 = ax.bar(x - w, y_2015, w, color=c_2015, label="Bonet 2015 (Naive MML + Fixed Linear)")
    b2 = ax.bar(x, y_2026_20, w, color=c_2026, label="Enemona 2026 M2 Blind (2020 Prior)")
    b3 = ax.bar(
        x + w, y_2026_3y, w, color=c_2026_alt, label="Enemona 2026 M2 Blind (3-Yr Sliding Window)"
    )

    for bars in (b1, b2, b3):
        for bar in bars:
            h = bar.get_height()
            ax.text(
                bar.get_x() + bar.get_width() / 2.0,
                h + 3.0,
                f"{h:.1f}",
                ha="center",
                va="bottom",
                fontsize=8.5,
                fontweight="bold",
            )

    ax.set_xticks(x)
    ax.set_xticklabels(
        [
            f"{a}\n(bias {summary['biased_poisoned'][a]['genuine_bias_pts']:+.0f}pt)"
            for a in AREAS
        ],
        fontsize=9.5,
    )
    ax.set_ylim(0, max(y_2015) * 1.18)
    ax.set_ylabel("Held-Out ALL MAE (ENEM pts)")
    ax.set_title(
        "D. All 4 Areas on ENEM 2021 — Exam-Night Bias + 15% Poison",
        fontsize=11,
        fontweight="bold",
    )
    ax.legend(loc="upper right", fontsize=8.5)
    ax.grid(axis="y", alpha=0.28)

    plt.tight_layout(rect=(0.0, 0.0, 1.0, 0.96))
    fig_path = OUT_DIR / "fig_2015_vs_2026_comparison.png"
    plt.savefig(fig_path, dpi=160)
    plt.close()

    (OUT_DIR / "metrics.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")
    print(f"\nSaved comparison plot & metrics in {time.perf_counter() - t0:.1f}s -> {fig_path}")


if __name__ == "__main__":
    main()
