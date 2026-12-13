"""Experiment 05: Extreme Math Bias (+250/+295 pts) + 15% Poisoning on ENEM 2020 MT.

Tests how 3PL item parameter recovery and high-score prediction (700-800, 800-900, 900-975) behave
when the submitted sample is severely high-score biased (+250 pts above national mean 521 -> ~770)
and poisoned with fake perfects, random spam, and wrong-booklet / half-shifted submissions.
"""

from __future__ import annotations

import json
import time
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from scipy.stats import pearsonr, spearmanr

from enemona.data import load_2020_official_params, load_area
from enemona.irt import DEFAULT_D, PriorConfig, fit_3pl_mml, score_eap
from enemona.robust_irt import (
    INEP_2009_SCALE,
    INEP_N_QUAD,
    INEP_QUAD_RANGE,
    fit_3pl_mml_robust,
    robust_align_params,
    score_on_inep_scale,
    simulate_biased_poisoned_sample,
    upper_quantile_align_params,
)

OUT_DIR = Path("experiments/05_extreme_mt_bias_250")
PRIOR_YEARS = (2014, 2015, 2017)
UPPER_QS = (0.45, 0.55, 0.65, 0.75, 0.85, 0.92)
N_TEST = 60_000
BASE_SEED = 202005


def build_mt_prior_bank() -> dict:
    """Compute 2014-2017 MT item-bank quantiles and c prior on the 2009 scale (zero 2020 data)."""
    a_2009, b_2009 = INEP_2009_SCALE["MT"]
    b_pool, c_pool = [], []
    for yr in PRIOR_YEARS:
        ds = load_area(yr, "MT")
        rng = np.random.default_rng(1000 + yr)
        idx = rng.choice(len(ds.scores), size=35_000, replace=False)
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
    ref = {
        "b_med": float(np.median(b_all)),
        "b_q85_q15": float(np.quantile(b_all, 0.85) - np.quantile(b_all, 0.15)),
        "upper_qs": list(UPPER_QS),
        "ref_upper_b_q": [round(float(np.quantile(b_all, q)), 4) for q in UPPER_QS],
        "c_mean": float(np.mean(c_all)),
    }
    print(
        f"Prior 2014-2017 MT bank: b_med={ref['b_med']:+.3f}, "
        f"upper_q={ref['ref_upper_b_q']}, c_mean={ref['c_mean']:.3f}"
    )
    return ref


def score_band_metrics(y_true: np.ndarray, y_pred: np.ndarray) -> dict[str, dict[str, float]]:
    err = y_pred - y_true
    ae = np.abs(err)
    bands = {
        "all": np.ones_like(y_true, dtype=bool),
        "600_700": (y_true >= 600.0) & (y_true < 700.0),
        "700_800": (y_true >= 700.0) & (y_true < 800.0),
        "800_900": (y_true >= 800.0) & (y_true < 900.0),
        "900_975": y_true >= 900.0,
    }
    out: dict[str, dict[str, float]] = {}
    for bname, mask in bands.items():
        if np.any(mask):
            out[bname] = {
                "n": int(mask.sum()),
                "mae": round(float(ae[mask].mean()), 2),
                "bias": round(float(err[mask].mean()), 2),
                "p95_ae": round(float(np.percentile(ae[mask], 95)), 2),
            }
    return out


def eval_aligned_params(
    a_al: np.ndarray,
    b_al: np.ndarray,
    c_est: np.ndarray,
    a_off: np.ndarray,
    b_off: np.ndarray,
    c_off: np.ndarray,
    u_test: np.ndarray,
    m_test: np.ndarray,
    y_test: np.ndarray,
) -> dict:
    q50 = float(np.median(b_off))
    hard_mask = b_off >= q50
    y_pred, _ = score_on_inep_scale("MT", a_al, b_al, c_est, u_test, m_test)
    return {
        "b_r_all": round(float(pearsonr(b_al, b_off).statistic), 4),
        "b_rho_all": round(float(spearmanr(b_al, b_off).statistic), 4),
        "b_mae_all": round(float(np.mean(np.abs(b_al - b_off))), 4),
        "b_r_hard": round(float(pearsonr(b_al[hard_mask], b_off[hard_mask]).statistic), 4),
        "b_mae_hard": round(float(np.mean(np.abs(b_al[hard_mask] - b_off[hard_mask]))), 4),
        "a_r_all": round(float(pearsonr(a_al, a_off).statistic), 4),
        "a_r_hard": round(float(pearsonr(a_al[hard_mask], a_off[hard_mask]).statistic), 4),
        "c_mae_all": round(float(np.mean(np.abs(c_est - c_off))), 4),
        "bands": score_band_metrics(y_test, y_pred),
        "_y_pred": y_pred,
    }


def strip_preds(d: dict) -> dict:
    return {k: v for k, v in d.items() if k != "_y_pred"}


def main() -> None:
    t0 = time.perf_counter()
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    ref = build_mt_prior_bank()

    ds = load_area(2020, "MT")
    items = load_2020_official_params("MT", ds.co_prova)
    vi = items.filter(items["string_idx"].is_in(ds.valid_item_indices.tolist()))
    a_off = vi["NU_PARAM_A"].to_numpy()
    b_off = vi["NU_PARAM_B"].to_numpy()
    c_off = vi["NU_PARAM_C"].to_numpy()

    off_med = float(np.median(b_off))
    off_spread = float(np.quantile(b_off, 0.85) - np.quantile(b_off, 0.15))
    off_upper_q = np.quantile(b_off, UPPER_QS)
    ref_upper_q = np.asarray(ref["ref_upper_b_q"], dtype=np.float64)

    print(
        f"2020 MT official b: med={off_med:+.3f}, "
        f"upper_q={[round(float(x), 3) for x in off_upper_q]}"
    )

    # Disjoint test split (60k random + extra boost so we have plenty of >=900 held-out students)
    rng = np.random.default_rng(BASE_SEED)
    perm = rng.permutation(len(ds.scores))
    te_idx = perm[:N_TEST]
    pool_idx = perm[N_TEST:]
    u_test, m_test, y_test = ds.responses[te_idx], ds.observed_mask[te_idx], ds.scores[te_idx]
    pop_mean = float(ds.scores.mean())

    # Priors:
    # - exp4_prior: b_sd=2.0 (shrinks easy items under +250 bias)
    # - wide_b_prior: b_sd=3.5 (avoids crushing easy items at b_tilde=-3.5) + historical c prior
    c_m = ref["c_mean"]
    exp4_prior = PriorConfig(
        log_a_mean=0.0, log_a_sd=0.45, b_mean=0.0, b_sd=2.0, c_alpha=40 * c_m, c_beta=40 * (1 - c_m)
    )
    wide_b_prior = PriorConfig(
        log_a_mean=0.0, log_a_sd=0.45, b_mean=0.0, b_sd=3.5, c_alpha=40 * c_m, c_beta=40 * (1 - c_m)
    )

    results: dict[str, dict] = {
        "prior_bank": ref,
        "official_2020_upper_q": [round(float(x), 4) for x in off_upper_q],
        "part1_bias_ladder": {},
        "part2_ci_at_250": {},
    }

    # =========================================================================
    # PART 1: Bias Ladder (+0 -> +295 pts) with 15% Poison at N = 10,000
    # =========================================================================
    ladder = {
        "B0_srs_clean": dict(
            bias_gamma_theta=0.0, bias_gamma_ses=0.0, bias_center_pct=65.0, poison_rate=0.0
        ),
        "B1_plus110_15pct_poison": dict(
            bias_gamma_theta=2.0, bias_gamma_ses=0.6, bias_center_pct=72.0, poison_rate=0.15
        ),
        "B2_plus180_15pct_poison": dict(
            bias_gamma_theta=3.0, bias_gamma_ses=0.6, bias_center_pct=89.0, poison_rate=0.15
        ),
        "B3_plus250_15pct_poison": dict(
            bias_gamma_theta=4.4, bias_gamma_ses=0.6, bias_center_pct=95.8, poison_rate=0.15
        ),
        "B4_plus295_15pct_poison": dict(
            bias_gamma_theta=5.5, bias_gamma_ses=0.6, bias_center_pct=98.2, poison_rate=0.15
        ),
    }

    print("\n============== PART 1: Extreme MT Bias Ladder (N=10,000, 15% Poison) ==============")
    plot_b3_preds: dict[str, np.ndarray] = {}

    for idx_r, (r_name, r_cfg) in enumerate(ladder.items()):
        samp = simulate_biased_poisoned_sample(
            ds,
            pool_idx,
            n_samples=10_000,
            poison_mix=(0.40, 0.35, 0.25),
            seed=BASE_SEED + 100 + idx_r,
            **r_cfg,
        )
        shift = float(samp.genuine_scores.mean() - pop_mean)
        print(
            f"\n--- {r_name}: genuine mean={samp.genuine_scores.mean():.1f} "
            f"(shift={shift:+.1f}, sd={samp.genuine_scores.std():.1f}), "
            f"poison={100*samp.is_poison.mean():.1f}% ---"
        )

        # M0: Naive MML + full [Q15, Q85] alignment
        m0 = fit_3pl_mml(
            samp.responses,
            samp.observed_mask,
            n_quad=INEP_N_QUAD,
            quad_range=INEP_QUAD_RANGE,
            d_const=DEFAULT_D,
            prior=PriorConfig.bilog_default(),
            max_iter=90,
            tol=2e-4,
        )
        a0_or, b0_or, _, _ = robust_align_params(
            m0.a * DEFAULT_D, m0.b, ref_b_center=off_med, ref_b_scale=off_spread
        )
        a0_bl, b0_bl, _, _ = robust_align_params(
            m0.a * DEFAULT_D, m0.b, ref_b_center=ref["b_med"], ref_b_scale=ref["b_q85_q15"]
        )
        ev0_or = eval_aligned_params(
            a0_or, b0_or, m0.c, a_off, b_off, c_off, u_test, m_test, y_test
        )
        ev0_bl = eval_aligned_params(
            a0_bl, b0_bl, m0.c, a_off, b_off, c_off, u_test, m_test, y_test
        )

        # M3 (Exp 04): Mixture EM (b_sd=2.0, p_perf=0.985) + full [Q15, Q85] alignment
        m3 = fit_3pl_mml_robust(
            samp.responses,
            samp.observed_mask,
            prior=exp4_prior,
            p_perf=0.985,
            max_iter=90,
            tol=2e-4,
        )
        a3_or, b3_or, _, _ = robust_align_params(
            m3.model.a * DEFAULT_D, m3.model.b, ref_b_center=off_med, ref_b_scale=off_spread
        )
        a3_bl, b3_bl, _, _ = robust_align_params(
            m3.model.a * DEFAULT_D,
            m3.model.b,
            ref_b_center=ref["b_med"],
            ref_b_scale=ref["b_q85_q15"],
        )
        ev3_or = eval_aligned_params(
            a3_or, b3_or, m3.model.c, a_off, b_off, c_off, u_test, m_test, y_test
        )
        ev3_bl = eval_aligned_params(
            a3_bl, b3_bl, m3.model.c, a_off, b_off, c_off, u_test, m_test, y_test
        )

        # M4 (Upgraded for +250 bias): Mixture EM (p_perf=0.995, b_sd=3.5, quad=[-5,5])
        # + split-half l_z < -2.2 + Upper-Half [Q45..Q92] alignment
        m4 = fit_3pl_mml_robust(
            samp.responses,
            samp.observed_mask,
            n_quad=51,
            quad_range=(-5.0, 5.0),
            prior=wide_b_prior,
            p_perf=0.995,
            split_half_lz_cutoff=-2.2,
            max_iter=90,
            tol=2e-4,
        )
        a4_or, b4_or, _, _ = upper_quantile_align_params(
            m4.model.a * DEFAULT_D, m4.model.b, ref_b_quantiles=off_upper_q, quantiles=UPPER_QS
        )
        a4_bl, b4_bl, _, _ = upper_quantile_align_params(
            m4.model.a * DEFAULT_D, m4.model.b, ref_b_quantiles=ref_upper_q, quantiles=UPPER_QS
        )
        ev4_or = eval_aligned_params(
            a4_or, b4_or, m4.model.c, a_off, b_off, c_off, u_test, m_test, y_test
        )
        ev4_bl = eval_aligned_params(
            a4_bl, b4_bl, m4.model.c, a_off, b_off, c_off, u_test, m_test, y_test
        )

        # Check genuine high-scorer (40-43/44) retention vs poison catch rates
        raw_k = samp.responses.sum(axis=1).astype(int)
        gen_mask = samp.poison_type == 0
        gen_40_43 = gen_mask & (raw_k >= 40) & (raw_k <= 43)
        det_m4 = {
            "genuine_all_kept": round(float((m4.genuine_prob[gen_mask] >= 0.5).mean()), 4),
            "genuine_40_43_n": int(gen_40_43.sum()),
            "genuine_40_43_kept": (
                round(float((m4.genuine_prob[gen_40_43] >= 0.5).mean()), 4)
                if np.any(gen_40_43)
                else 1.0
            ),
        }
        for pname, pcode in [("fake_perf", 1), ("spam", 2), ("wrong_booklet", 3)]:
            pm = samp.poison_type == pcode
            if np.any(pm):
                det_m4[f"{pname}_caught"] = round(float((m4.genuine_prob[pm] < 0.5).mean()), 4)

        results["part1_bias_ladder"][r_name] = {
            "genuine_mean": round(float(samp.genuine_scores.mean()), 1),
            "genuine_shift": round(shift, 1),
            "genuine_sd": round(float(samp.genuine_scores.std()), 1),
            "m4_detection": det_m4,
            "methods": {
                "M0_naive_oracle": strip_preds(ev0_or),
                "M0_naive_blind": strip_preds(ev0_bl),
                "M3_exp4_oracle": strip_preds(ev3_or),
                "M3_exp4_blind": strip_preds(ev3_bl),
                "M4_upper_oracle": strip_preds(ev4_or),
                "M4_upper_blind": strip_preds(ev4_bl),
            },
        }

        for tag, ev in [
            ("M0_naive (Blind)", ev0_bl),
            ("M3_exp4  (Blind)", ev3_bl),
            ("M4_upper (Oracle)", ev4_or),
            ("M4_upper (Blind)", ev4_bl),
        ]:
            bd = ev["bands"]
            print(
                f"  {tag:18s} | b_hard_r={ev['b_r_hard']:.3f} b_hard_MAE={ev['b_mae_hard']:.3f} "
                f"a_hard_r={ev['a_r_hard']:.3f} | "
                f"700-800={bd['700_800']['mae']:5.1f}({bd['700_800']['bias']:+5.1f}) "
                f"800-900={bd['800_900']['mae']:5.1f}({bd['800_900']['bias']:+5.1f}) "
                f"900-975={bd['900_975']['mae']:5.1f}({bd['900_975']['bias']:+5.1f})"
            )
        if "fake_perf_caught" in det_m4:
            print(
                f"  M4 Detection: genuine_all={100*det_m4['genuine_all_kept']:.1f}%, "
                f"genuine_40-43/44={100*det_m4['genuine_40_43_kept']:.1f}% "
                f"(n={det_m4['genuine_40_43_n']}), "
                f"fake_perf={100*det_m4['fake_perf_caught']:.1f}%, "
                f"spam={100*det_m4['spam_caught']:.1f}%, "
                f"wrong_booklet={100*det_m4['wrong_booklet_caught']:.1f}%"
            )

        if r_name == "B3_plus250_15pct_poison":
            plot_b3_preds = {
                "M0: Naive (Blind)": ev0_bl["_y_pred"],
                "M3: Exp04 Full-Align (Blind)": ev3_bl["_y_pred"],
                "M4: Upper-Align + Split-lz (Blind)": ev4_bl["_y_pred"],
            }

    # =========================================================================
    # PART 2: Empirical 95% CIs at Severe +250 pts Bias + 15% Poison (M=8 draws)
    # =========================================================================
    print("\n======== PART 2: Empirical 95% CIs at +250 pts Bias + 15% Poison (M=8 draws) ========")
    q33, q67 = np.quantile(b_off, [1 / 3, 2 / 3])
    terciles = {
        "easy": b_off <= q33,
        "medium": (b_off > q33) & (b_off <= q67),
        "hard": b_off > q67,
    }
    n_draws = 8
    sample_sizes = (2_000, 5_000, 10_000, 25_000)

    # Stratified evaluation subset for score sampling CI (all >=700 in test set, capped at 5k)
    hi_mask_te = y_test >= 700.0
    hi_idx = np.flatnonzero(hi_mask_te)[:5000]
    u_hi, m_hi, y_hi = u_test[hi_idx], m_test[hi_idx], y_test[hi_idx]
    b700 = (y_hi >= 700) & (y_hi < 800)
    b800 = (y_hi >= 800) & (y_hi < 900)
    b900 = y_hi >= 900

    for n_samp in sample_sizes:
        b_or_draws, a_or_draws, c_draws = [], [], []
        pred_hi_bl_draws = []
        mae_800_bl, mae_900_bl, mae_800_or, mae_900_or = [], [], [], []

        for d_i in range(n_draws):
            samp = simulate_biased_poisoned_sample(
                ds,
                pool_idx,
                n_samples=n_samp,
                bias_gamma_theta=4.4,
                bias_gamma_ses=0.6,
                bias_center_pct=95.8,
                poison_rate=0.15,
                poison_mix=(0.40, 0.35, 0.25),
                seed=BASE_SEED + 3000 + n_samp + d_i,
            )
            m4 = fit_3pl_mml_robust(
                samp.responses,
                samp.observed_mask,
                n_quad=51,
                quad_range=(-5.0, 5.0),
                prior=wide_b_prior,
                p_perf=0.995,
                split_half_lz_cutoff=-2.2,
                max_iter=85,
                tol=3e-4,
            )
            a_or, b_or, _, _ = upper_quantile_align_params(
                m4.model.a * DEFAULT_D, m4.model.b, ref_b_quantiles=off_upper_q, quantiles=UPPER_QS
            )
            a_bl, b_bl, _, _ = upper_quantile_align_params(
                m4.model.a * DEFAULT_D, m4.model.b, ref_b_quantiles=ref_upper_q, quantiles=UPPER_QS
            )
            b_or_draws.append(b_or)
            a_or_draws.append(a_or)
            c_draws.append(m4.model.c)

            yp_bl, _ = score_on_inep_scale("MT", a_bl, b_bl, m4.model.c, u_hi, m_hi)
            yp_or, _ = score_on_inep_scale("MT", a_or, b_or, m4.model.c, u_hi, m_hi)
            pred_hi_bl_draws.append(yp_bl)
            mae_800_bl.append(float(np.abs(yp_bl[b800] - y_hi[b800]).mean()))
            mae_900_bl.append(float(np.abs(yp_bl[b900] - y_hi[b900]).mean()))
            mae_800_or.append(float(np.abs(yp_or[b800] - y_hi[b800]).mean()))
            mae_900_or.append(float(np.abs(yp_or[b900] - y_hi[b900]).mean()))

        b_mat = np.vstack(b_or_draws)
        a_mat = np.vstack(a_or_draws)
        c_mat = np.vstack(c_draws)
        sp_mat = np.vstack(pred_hi_bl_draws)

        ci_b = 1.96 * b_mat.std(axis=0, ddof=1)
        ci_a = 1.96 * a_mat.std(axis=0, ddof=1)
        ci_c = 1.96 * c_mat.std(axis=0, ddof=1)
        ci_sc_700 = float(np.mean(1.96 * sp_mat[:, b700].std(axis=0, ddof=1)))
        ci_sc_800 = float(np.mean(1.96 * sp_mat[:, b800].std(axis=0, ddof=1)))
        ci_sc_900 = float(np.mean(1.96 * sp_mat[:, b900].std(axis=0, ddof=1)))

        entry = {
            "n_samples": n_samp,
            "ci95_b_easy": round(float(ci_b[terciles["easy"]].mean()), 3),
            "ci95_b_med": round(float(ci_b[terciles["medium"]].mean()), 3),
            "ci95_b_hard": round(float(ci_b[terciles["hard"]].mean()), 3),
            "ci95_a_hard": round(float(ci_a[terciles["hard"]].mean()), 3),
            "ci95_c_hard": round(float(ci_c[terciles["hard"]].mean()), 3),
            "score_ci95_700_800": round(ci_sc_700, 1),
            "score_ci95_800_900": round(ci_sc_800, 1),
            "score_ci95_900_975": round(ci_sc_900, 1),
            "blind_mae_800_900": round(float(np.mean(mae_800_bl)), 2),
            "blind_mae_900_975": round(float(np.mean(mae_900_bl)), 2),
            "oracle_mae_800_900": round(float(np.mean(mae_800_or)), 2),
            "oracle_mae_900_975": round(float(np.mean(mae_900_or)), 2),
        }
        results["part2_ci_at_250"][str(n_samp)] = entry
        print(
            f"  N={n_samp:6,d} | ±95%CI(b): Easy={entry['ci95_b_easy']:.3f}, "
            f"Med={entry['ci95_b_med']:.3f}, Hard={entry['ci95_b_hard']:.3f} | "
            f"Score CI95: 700-800=±{ci_sc_700:.1f}, 800-900=±{ci_sc_800:.1f}, "
            f"900-975=±{ci_sc_900:.1f} | "
            f"Blind MAE: 800-900={entry['blind_mae_800_900']:.1f}, "
            f"900-975={entry['blind_mae_900_975']:.1f} "
            f"(Oracle: {entry['oracle_mae_800_900']:.1f} / {entry['oracle_mae_900_975']:.1f})"
        )

    (OUT_DIR / "metrics.json").write_text(json.dumps(results, indent=2))

    # Plot 1: Upper-tail scatter at +250 pts bias + 15% poison (600-975)
    fig, axes = plt.subplots(1, 3, figsize=(14, 4.6))
    hi_sub = np.flatnonzero(y_test >= 550.0)[::3]
    for ax, (title, yp) in zip(axes, plot_b3_preds.items(), strict=True):
        bd = score_band_metrics(y_test, yp)
        ax.scatter(y_test[hi_sub], yp[hi_sub], s=3, alpha=0.22)
        ax.plot([550, 985], [550, 985], "r--", lw=1.2)
        ax.set_title(
            f"{title}\n800-900 MAE={bd['800_900']['mae']:.1f} | "
            f"900-975 MAE={bd['900_975']['mae']:.1f}",
            fontsize=9.5,
        )
        ax.set_xlabel("Official 2020 NU_NOTA_MT")
        ax.set_ylabel("Predicted Score (Blind 2014-17 Anchor)")
        ax.set_xlim(550, 985)
        ax.set_ylim(500, 1000)
        ax.grid(alpha=0.25)
    fig.suptitle(
        "ENEM 2020 MT under Severe +250 pt Bias (mean=770) + 15% Poisoning (N=10,000)",
        fontsize=11,
    )
    fig.tight_layout()
    fig.savefig(OUT_DIR / "extreme_mt_score_bands.png", dpi=150)
    plt.close(fig)

    # Plot 2: CI width & High-score MAE vs N at +250 pts bias
    fig, (ax0, ax1) = plt.subplots(1, 2, figsize=(12, 4.8))
    ns = list(sample_sizes)
    p2 = results["part2_ci_at_250"]
    for key, label, col, mk in [
        ("ci95_b_easy", "Easy items (b)", "#d62728", "o"),
        ("ci95_b_med", "Medium items (b)", "#ff7f0e", "s"),
        ("ci95_b_hard", "Hard items (b)", "#2ca02c", "^"),
    ]:
        ax0.plot(ns, [p2[str(n)][key] for n in ns], marker=mk, lw=2.0, color=col, label=label)
    ax0.set_xscale("log")
    ax0.set_xticks(ns)
    ax0.set_xticklabels([f"{n//1000}k" for n in ns])
    ax0.set_title("±95% CI Half-Width on b_i (+250 pt Bias + 15% Poison)")
    ax0.set_xlabel("Sample Size N")
    ax0.set_ylabel("±95% CI Half-Width (theta units)")
    ax0.legend(fontsize=9)
    ax0.grid(alpha=0.25)

    for key, label, col, mk in [
        ("blind_mae_800_900", "Blind MAE: 800-900", "#1f77b4", "o"),
        ("blind_mae_900_975", "Blind MAE: 900-975", "#d62728", "s"),
        ("score_ci95_800_900", "±95% Sampling CI: 800-900", "#1f77b4", "--"),
        ("score_ci95_900_975", "±95% Sampling CI: 900-975", "#d62728", "--"),
    ]:
        ls = "--" if mk == "--" else "-"
        marker = None if mk == "--" else mk
        ax1.plot(
            ns, [p2[str(n)][key] for n in ns], ls=ls, marker=marker, lw=2.0, color=col, label=label
        )
    ax1.set_xscale("log")
    ax1.set_xticks(ns)
    ax1.set_xticklabels([f"{n//1000}k" for n in ns])
    ax1.set_title("Extreme High-Score Accuracy & ±95% CI (+250 pt Bias)")
    ax1.set_xlabel("Sample Size N")
    ax1.set_ylabel("ENEM Math Points")
    ax1.legend(fontsize=8.5)
    ax1.grid(alpha=0.25)

    fig.tight_layout()
    fig.savefig(OUT_DIR / "extreme_mt_ci_250.png", dpi=150)
    plt.close(fig)

    print(f"\nCompleted Experiment 05 in {time.perf_counter() - t0:.1f}s. Saved to {OUT_DIR}/")


if __name__ == "__main__":
    main()
