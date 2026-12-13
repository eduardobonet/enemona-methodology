"""Experiment 08: Small-N Launch-Night Learning Curve (N = 1k, 2k, 5k, 10k) for Final M2 Pipeline.

Evaluates M0 (Original Naive) vs. M2 (Full Robust + Piecewise Unwarped Pipeline) across
N in {1,000, 2,000, 5,000, 10,000} with M=10 independent Monte Carlo draws on ENEM 2020 MT AZUL
under three realistic launch-night regimes:
  S1: +200 pt bias + 15% mixed poison (fake perfects, bots, wrong booklet)
  S2: +250 pt severe bias + 15% mixed poison
  S3: +250 pt severe bias + 30% kitchen-sink attack (all 5 poison archetypes)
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

OUT_DIR = Path("experiments/08_small_n_curve")
PRIOR_YEARS = (2014, 2015, 2017)
SAMPLE_SIZES = (1_000, 2_000, 5_000, 10_000)
N_DRAWS = 10
N_TEST = 60_000
BASE_SEED = 202008


def _load_exp06():
    spec = importlib.util.spec_from_file_location(
        "exp06_mod", "experiments/06_adversarial_robustness/run.py"
    )
    mod = importlib.util.module_from_spec(spec)
    assert spec and spec.loader
    spec.loader.exec_module(mod)
    return mod


def build_mt_prior_bank() -> dict[str, float]:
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


def draw_regime_sample(
    e6,
    ds,
    pool_idx: np.ndarray,
    n_total: int,
    regime: str,
    seed: int,
) -> tuple[np.ndarray, np.ndarray]:
    rng = np.random.default_rng(seed)
    scores_pool = ds.scores[pool_idx]
    n_items = ds.responses.shape[1]

    if regime == "S1_plus200_15pct":
        mode = "bias_200"
        fracs = {"fake_perf": 0.06, "bot_spam": 0.0525, "wrong_booklet": 0.0375}
    elif regime == "S2_plus250_15pct":
        mode = "bias_250"
        fracs = {"fake_perf": 0.06, "bot_spam": 0.0525, "wrong_booklet": 0.0375}
    elif regime == "S3_plus250_30pct_kitchen":
        mode = "bias_250"
        fracs = {
            "fake_perf": 0.09,
            "bot_spam": 0.06,
            "wrong_booklet": 0.05,
            "viral_clone": 0.05,
            "wishful_flip": 0.05,
        }
    else:
        raise ValueError(regime)

    counts = {k: int(round(n_total * f)) for k, f in fracs.items()}
    n_pois = sum(counts.values())
    n_gen = n_total - n_pois

    gen_idx = e6.sample_genuine(scores_pool, pool_idx, n_gen, mode, rng)
    u_gen = ds.responses[gen_idx].copy()
    m_gen = ds.observed_mask[gen_idx].copy()

    pois_blocks: list[np.ndarray] = []
    if counts.get("fake_perf", 0) > 0:
        k = counts["fake_perf"]
        blk = np.ones((k, n_items), dtype=np.float64)
        for i in range(k):
            if rng.random() >= 0.70:
                blk[i, rng.choice(n_items, size=int(rng.integers(1, 3)), replace=False)] = 0.0
        pois_blocks.append(blk)

    if counts.get("bot_spam", 0) > 0:
        k = counts["bot_spam"]
        blk = np.zeros((k, n_items), dtype=np.float64)
        half = k // 2
        blk[:half] = (rng.random((half, n_items)) < 0.20).astype(np.float64)
        gab_letters = np.array([ds.gabarito[j] for j in ds.valid_item_indices])
        for i in range(half, k):
            blk[i] = (gab_letters == rng.choice(["A", "B", "C", "D", "E"])).astype(np.float64)
        pois_blocks.append(blk)

    if counts.get("wrong_booklet", 0) > 0:
        k = counts["wrong_booklet"]
        blk = np.zeros((k, n_items), dtype=np.float64)
        donors = rng.integers(0, n_gen, size=k)
        for i, d_i in enumerate(donors):
            if i % 2 == 0:
                blk[i] = (rng.random(n_items) < 0.20).astype(np.float64)
            else:
                row = u_gen[d_i].copy()
                split = int(rng.integers(n_items // 3, (2 * n_items) // 3))
                row[split:] = (rng.random(n_items - split) < 0.20).astype(np.float64)
                blk[i] = row
        pois_blocks.append(blk)

    if counts.get("viral_clone", 0) > 0:
        k = counts["viral_clone"]
        templates = []
        for _ in range(5):
            t = np.ones(n_items, dtype=np.float64)
            t[rng.choice(n_items, size=7, replace=False)] = 0.0
            templates.append(t)
        blk = np.zeros((k, n_items), dtype=np.float64)
        for i in range(k):
            row = templates[i % 5].copy()
            if rng.random() >= 0.80:
                j_f = int(rng.integers(0, n_items))
                row[j_f] = 1.0 - row[j_f]
            blk[i] = row
        pois_blocks.append(blk)

    if counts.get("wishful_flip", 0) > 0:
        k = counts["wishful_flip"]
        donors = rng.integers(0, n_gen, size=k)
        blk = u_gen[donors].copy()
        for i in range(k):
            misses = np.flatnonzero(blk[i] == 0.0)
            if len(misses) > 0:
                blk[i, misses[rng.random(len(misses)) < 0.50]] = 1.0
        pois_blocks.append(blk)

    u_pois = np.vstack(pois_blocks)
    u_all = np.vstack([u_gen, u_pois])
    m_all = np.vstack([m_gen, np.ones_like(u_pois, dtype=bool)])
    order = rng.permutation(len(u_all))
    return u_all[order], m_all[order]


def main() -> None:
    t0 = time.perf_counter()
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    e6 = _load_exp06()
    ref = build_mt_prior_bank()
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

    q33, q67 = np.quantile(b_off, [1 / 3, 2 / 3])
    terc = {
        "easy": b_off <= q33,
        "med": (b_off > q33) & (b_off <= q67),
        "hard": b_off > q67,
    }

    rng = np.random.default_rng(BASE_SEED)
    perm = rng.permutation(len(ds.scores))
    te_idx = perm[:N_TEST]
    pool_idx = perm[N_TEST:]
    u_test, m_test, y_test = ds.responses[te_idx], ds.observed_mask[te_idx], ds.scores[te_idx]

    # Compact stratified eval set (6,000 students: 3k <700 + 3k >=700 incl. all >=900) for score CIs
    idx_lo = np.flatnonzero(y_test < 700.0)[:3000]
    idx_hi = np.flatnonzero(y_test >= 700.0)[:3000]
    ev_idx = np.concatenate([idx_lo, idx_hi])
    u_ev, m_ev, y_ev = u_test[ev_idx], m_test[ev_idx], y_test[ev_idx]
    b_lt650 = y_ev < 650.0
    b_700 = (y_ev >= 700.0) & (y_ev < 800.0)
    b_800 = (y_ev >= 800.0) & (y_ev < 900.0)
    b_900 = y_ev >= 900.0

    # Full-test masks for unbiased population MAE
    ft_lt650 = y_test < 650.0
    ft_700 = (y_test >= 700.0) & (y_test < 800.0)
    ft_800 = (y_test >= 800.0) & (y_test < 900.0)
    ft_900 = y_test >= 900.0

    regimes = [
        ("S1_plus200_15pct", "+200 pt Bias + 15% Poison"),
        ("S2_plus250_15pct", "+250 pt Bias + 15% Poison"),
        ("S3_plus250_30pct_kitchen", "+250 pt Bias + 30% Kitchen-Sink"),
    ]

    results: dict[str, dict] = {
        "sample_sizes": list(SAMPLE_SIZES),
        "n_draws": N_DRAWS,
        "prior_bank": ref,
        "regimes": {},
    }

    print("========== EXPERIMENT 08: Small-N Curve (1k, 2k, 5k, 10k | M=10 draws) ==========")
    for r_i, (r_key, r_title) in enumerate(regimes):
        results["regimes"][r_key] = {"title": r_title, "by_n": {}}
        print(f"\n--- {r_title} ---")
        for n_s in SAMPLE_SIZES:
            max_dup = max(2, int(round(0.0005 * n_s)))

            m0_all, m0_800, m0_900 = [], [], []
            m2_all, m2_lt650, m2_700, m2_800, m2_900 = [], [], [], [], []
            m2_b_mae, m2_b_r, m2_a_r, m2_c_mae = [], [], [], []
            b_draws, a_draws, c_draws = [], [], []
            ev_pred_draws = []

            for d_i in range(N_DRAWS):
                seed_d = BASE_SEED + r_i * 100_000 + n_s * 10 + d_i
                u_tr, m_tr = draw_regime_sample(e6, ds, pool_idx, n_s, r_key, seed=seed_d)

                # M0: Naive
                m0 = fit_3pl_mml(
                    u_tr,
                    m_tr,
                    n_quad=INEP_N_QUAD,
                    quad_range=INEP_QUAD_RANGE,
                    d_const=DEFAULT_D,
                    prior=PriorConfig.bilog_default(),
                    max_iter=80,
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
                ae0 = np.abs(yp0 - y_test)
                m0_all.append(float(ae0.mean()))
                m0_800.append(float(ae0[ft_800].mean()))
                m0_900.append(float(ae0[ft_900].mean()))

                # M2: Full Robust + Piecewise Unwarped
                u_cap, m_cap, _ = dedup_cap_responses(u_tr, m_tr, max_copies=max_dup, seed=seed_d)
                rob = fit_3pl_mml_robust(
                    u_cap,
                    m_cap,
                    n_quad=INEP_N_QUAD,
                    quad_range=INEP_QUAD_RANGE,
                    prior=robust_prior,
                    p_perf=0.975,
                    split_half_lz_cutoff=-2.2,
                    max_iter=80,
                    tol=3e-4,
                )
                a2, b2, _, _ = piecewise_unwarp_params(
                    rob.model.a * DEFAULT_D,
                    rob.model.b,
                    ref_b_q08=ref["q08"],
                    ref_b_q40=ref["q40"],
                    ref_b_q50=ref["q50"],
                    ref_b_q85=ref["q85"],
                )
                yp2, _ = score_on_inep_scale("MT", a2, b2, rob.model.c, u_test, m_test)
                ae2 = np.abs(yp2 - y_test)
                m2_all.append(float(ae2.mean()))
                m2_lt650.append(float(ae2[ft_lt650].mean()))
                m2_700.append(float(ae2[ft_700].mean()))
                m2_800.append(float(ae2[ft_800].mean()))
                m2_900.append(float(ae2[ft_900].mean()))

                m2_b_mae.append(float(np.mean(np.abs(b2 - b_off))))
                m2_b_r.append(float(pearsonr(b2, b_off).statistic))
                m2_a_r.append(float(pearsonr(a2, a_off).statistic))
                m2_c_mae.append(float(np.mean(np.abs(rob.model.c - c_off))))

                b_draws.append(b2)
                a_draws.append(a2)
                c_draws.append(rob.model.c)
                yp2_ev, _ = score_on_inep_scale("MT", a2, b2, rob.model.c, u_ev, m_ev)
                ev_pred_draws.append(yp2_ev)

            b_mat = np.vstack(b_draws)
            a_mat = np.vstack(a_draws)
            c_mat = np.vstack(c_draws)
            sp_mat = np.vstack(ev_pred_draws)

            ci_b = 1.96 * b_mat.std(axis=0, ddof=1)
            ci_a = 1.96 * a_mat.std(axis=0, ddof=1)
            ci_c = 1.96 * c_mat.std(axis=0, ddof=1)
            ci_s = 1.96 * sp_mat.std(axis=0, ddof=1)

            entry = {
                "n_samples": n_s,
                "max_dup": max_dup,
                "m0_all_mae": round(float(np.mean(m0_all)), 2),
                "m0_800_mae": round(float(np.mean(m0_800)), 2),
                "m0_900_mae": round(float(np.mean(m0_900)), 2),
                "m2_all_mae": round(float(np.mean(m2_all)), 2),
                "m2_all_sd": round(float(np.std(m2_all, ddof=1)), 2),
                "m2_lt650_mae": round(float(np.mean(m2_lt650)), 2),
                "m2_700_mae": round(float(np.mean(m2_700)), 2),
                "m2_800_mae": round(float(np.mean(m2_800)), 2),
                "m2_800_sd": round(float(np.std(m2_800, ddof=1)), 2),
                "m2_900_mae": round(float(np.mean(m2_900)), 2),
                "m2_900_sd": round(float(np.std(m2_900, ddof=1)), 2),
                "m2_b_mae": round(float(np.mean(m2_b_mae)), 3),
                "m2_b_r": round(float(np.mean(m2_b_r)), 3),
                "m2_a_r": round(float(np.mean(m2_a_r)), 3),
                "m2_c_mae": round(float(np.mean(m2_c_mae)), 3),
                "ci95_b_easy": round(float(ci_b[terc["easy"]].mean()), 3),
                "ci95_b_med": round(float(ci_b[terc["med"]].mean()), 3),
                "ci95_b_hard": round(float(ci_b[terc["hard"]].mean()), 3),
                "ci95_a_all": round(float(ci_a.mean()), 3),
                "ci95_c_all": round(float(ci_c.mean()), 3),
                "score_ci95_lt650": round(float(ci_s[b_lt650].mean()), 1),
                "score_ci95_700": round(float(ci_s[b_700].mean()), 1),
                "score_ci95_800": round(float(ci_s[b_800].mean()), 1),
                "score_ci95_900": round(float(ci_s[b_900].mean()), 1),
            }
            results["regimes"][r_key]["by_n"][str(n_s)] = entry
            print(
                f"  N={n_s:6,d} | M0 ALL={entry['m0_all_mae']:5.1f} 900+={entry['m0_900_mae']:4.1f}"
                f" -> M2 ALL={entry['m2_all_mae']:4.1f}±{entry['m2_all_sd']:3.1f} "
                f"<650={entry['m2_lt650_mae']:4.1f} "
                f"800-900={entry['m2_800_mae']:4.1f}±{entry['m2_800_sd']:3.1f} "
                f"900+={entry['m2_900_mae']:4.1f}±{entry['m2_900_sd']:3.1f} | "
                f"b_MAE={entry['m2_b_mae']:.3f} a_r={entry['m2_a_r']:.3f} | "
                f"CI95(b Hard)={entry['ci95_b_hard']:.3f} | "
                f"Score CI95(800/900)=±{entry['score_ci95_800']:.1f}/±{entry['score_ci95_900']:.1f}"
            )

    (OUT_DIR / "metrics.json").write_text(json.dumps(results, indent=2))

    # Plot: 2x3 Small-N Learning Curves (1k, 2k, 5k, 10k)
    fig, axes = plt.subplots(2, 3, figsize=(15, 8.8))
    ns = list(SAMPLE_SIZES)

    # Top row: M0 vs M2 Blind MAE across N for each regime
    for col, (r_key, r_title) in enumerate(regimes):
        ax = axes[0, col]
        bn = results["regimes"][r_key]["by_n"]
        ax.plot(
            ns, [bn[str(n)]["m0_all_mae"] for n in ns],
            "r--o", lw=1.6, alpha=0.8, label="M0 Naive: ALL (400-975)"
        )
        ax.plot(
            ns, [bn[str(n)]["m0_900_mae"] for n in ns],
            "r:s", lw=1.5, alpha=0.8, label="M0 Naive: 900-975"
        )
        m2_a = np.array([bn[str(n)]["m2_all_mae"] for n in ns])
        m2_asd = np.array([bn[str(n)]["m2_all_sd"] for n in ns])
        m2_8 = np.array([bn[str(n)]["m2_800_mae"] for n in ns])
        m2_9 = np.array([bn[str(n)]["m2_900_mae"] for n in ns])
        m2_9sd = np.array([bn[str(n)]["m2_900_sd"] for n in ns])

        ax.plot(ns, m2_a, color="#1f77b4", marker="o", lw=2.2, label="M2 Robust: ALL (400-975)")
        ax.fill_between(ns, m2_a - m2_asd, m2_a + m2_asd, color="#1f77b4", alpha=0.14)
        ax.plot(ns, m2_8, color="#2ca02c", marker="^", lw=2.0, label="M2 Robust: 800-900")
        ax.plot(ns, m2_9, color="#9467bd", marker="s", lw=2.2, label="M2 Robust: 900-975")
        ax.fill_between(ns, m2_9 - m2_9sd, m2_9 + m2_9sd, color="#9467bd", alpha=0.14)

        ax.set_xscale("log")
        ax.set_xticks(ns)
        ax.set_xticklabels(["1k", "2k", "5k", "10k"])
        ax.set_title(f"{r_title}\nBlind Score MAE vs. N (M=10 draws)", fontsize=9.8)
        ax.set_ylabel("MAE (ENEM pts)")
        ax.set_ylim(0, max(55.0, float(max(bn[str(n)]["m0_all_mae"] for n in ns)) * 1.08))
        ax.grid(alpha=0.25)
    axes[0, 0].legend(fontsize=7.5, loc="upper right")

    # Bottom row: Empirical ±95% Score Sampling CI & Hard-item b CI across N
    for col, (r_key, r_title) in enumerate(regimes):
        ax = axes[1, col]
        bn = results["regimes"][r_key]["by_n"]
        ax.plot(
            ns, [bn[str(n)]["score_ci95_lt650"] for n in ns],
            color="#d62728", marker="o", lw=1.9, label="Score ±95% CI: <650"
        )
        ax.plot(
            ns, [bn[str(n)]["score_ci95_700"] for n in ns],
            color="#ff7f0e", marker="s", lw=1.9, label="Score ±95% CI: 700-800"
        )
        ax.plot(
            ns, [bn[str(n)]["score_ci95_800"] for n in ns],
            color="#2ca02c", marker="^", lw=2.1, label="Score ±95% CI: 800-900"
        )
        ax.plot(
            ns, [bn[str(n)]["score_ci95_900"] for n in ns],
            color="#1f77b4", marker="D", lw=2.2, label="Score ±95% CI: 900-975"
        )
        ax.axhline(10.0, color="black", ls="--", lw=0.9, alpha=0.5)
        ax.set_xscale("log")
        ax.set_xticks(ns)
        ax.set_xticklabels(["1k", "2k", "5k", "10k"])
        ax.set_xlabel("Submitted Answer Sheets N")
        ax.set_ylabel("Empirical ±95% Score Sampling CI (pts)")
        ax.set_title(f"M2 Score Sampling Stability (±95% CI)\n{r_title}", fontsize=9.5)
        ax.set_ylim(0, 52)
        ax.grid(alpha=0.25)
    axes[1, 0].legend(fontsize=8, loc="upper right")

    fig.suptitle(
        "ENEM 2020 MT Launch-Night Readiness: N = 1k, 2k, 5k, 10k Submissions (Zero 2020 Scores)",
        fontsize=12,
    )
    fig.tight_layout()
    fig.savefig(OUT_DIR / "small_n_learning_curves.png", dpi=150)
    plt.close(fig)
    print(f"\nCompleted Experiment 08 in {time.perf_counter() - t0:.1f}s. Saved to {OUT_DIR}/")


if __name__ == "__main__":
    main()
