"""Experiment 04: Biased & Poisoned Sample 3PL Recovery + Empirical 95% CIs on ENEM 2020.

Evaluates parameter recovery against INEP's exact official 2020 NU_PARAM_A/B/C and held-out
student score reconstruction under realistic high-score selection bias and multi-archetype
response poisoning (fake perfects, random spam, wrong-booklet/shifted answer sheets).
"""

from __future__ import annotations

import json
import time
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from scipy.stats import pearsonr, spearmanr

from enemona.data import AREAS, load_2020_official_params, load_area
from enemona.irt import (
    DEFAULT_D,
    PriorConfig,
    fit_3pl_mml,
    score_eap,
)
from enemona.robust_irt import (
    INEP_2009_SCALE,
    INEP_N_QUAD,
    INEP_QUAD_RANGE,
    compute_person_fit_lz,
    fit_3pl_mml_robust,
    robust_align_params,
    score_on_inep_scale,
    simulate_biased_poisoned_sample,
)

OUT_DIR = Path("experiments/04_biased_poisoned_recovery")
PRIOR_YEARS = (2014, 2015, 2017)
N_TEST = 50_000
BASE_SEED = 202004


def build_prior_year_item_bank_refs() -> dict[str, dict[str, float]]:
    """Estimate cross-year item-bank difficulty scale and c-prior strictly from 2014-2017 data."""
    refs: dict[str, dict[str, float]] = {}
    print("Building prior-year (2014-2017) item-bank references (zero 2020 leakage)...")
    for area in AREAS:
        a_2009, b_2009 = INEP_2009_SCALE[area]
        b_pool: list[np.ndarray] = []
        c_pool: list[np.ndarray] = []
        a_pool: list[np.ndarray] = []
        for yr in PRIOR_YEARS:
            ds = load_area(yr, area)
            rng = np.random.default_rng(1000 + yr)
            idx = rng.choice(len(ds.scores), size=30_000, replace=False)
            u, m, y = ds.responses[idx], ds.observed_mask[idx], ds.scores[idx]
            mod = fit_3pl_mml(
                u,
                m,
                n_quad=INEP_N_QUAD,
                quad_range=INEP_QUAD_RANGE,
                d_const=DEFAULT_D,
                prior=PriorConfig.bilog_default(),
                max_iter=80,
                tol=3e-4,
            )
            th, _ = score_eap(mod, u, m)
            # Map prior-year MML b onto INEP's fixed 2009 theta scale using that year's NU_NOTA
            mu_y = float((y.mean() - b_2009) / a_2009)
            sd_y = float(y.std() / max(a_2009 * th.std(), 1e-6))
            b_2009_y = sd_y * mod.b + mu_y
            a_2009_y = (mod.a * DEFAULT_D) / max(sd_y, 1e-6)
            b_pool.append(b_2009_y)
            c_pool.append(mod.c)
            a_pool.append(a_2009_y)

        b_all = np.concatenate(b_pool)
        c_all = np.concatenate(c_pool)
        a_all = np.concatenate(a_pool)
        c_mean = float(np.clip(np.mean(c_all), 0.08, 0.28))
        refs[area] = {
            "ref_b_center": round(float(np.median(b_all)), 4),
            "ref_b_scale": round(
                float(np.quantile(b_all, 0.85) - np.quantile(b_all, 0.15)), 4
            ),
            "c_mean": round(c_mean, 4),
            "c_sd": round(float(np.std(c_all)), 4),
            "a_log_mean": round(float(np.mean(a_all)), 4),
        }
        print(
            f"  {area} prior bank: b_med={refs[area]['ref_b_center']:+.3f}, "
            f"b_q85-q15={refs[area]['ref_b_scale']:.3f}, c_mean={c_mean:.3f}"
        )
    return refs


def make_historical_prior(ref: dict[str, float], kappa_c: float = 40.0) -> PriorConfig:
    """Tightened Beta prior on c_i anchored to 2014-2017 empirical guessing mean."""
    c_m = ref["c_mean"]
    return PriorConfig(
        log_a_mean=0.0,
        log_a_sd=0.45,
        b_mean=0.0,
        b_sd=2.0,
        c_alpha=kappa_c * c_m,
        c_beta=kappa_c * (1.0 - c_m),
    )


def eval_recovery_and_scores(
    area: str,
    a_est_log: np.ndarray,
    b_est: np.ndarray,
    c_est: np.ndarray,
    a_off: np.ndarray,
    b_off: np.ndarray,
    c_off: np.ndarray,
    ref_bank: dict[str, float],
    u_test: np.ndarray,
    m_test: np.ndarray,
    y_test: np.ndarray,
) -> dict[str, dict[str, float]]:
    """Evaluate both Oracle-aligned and Blind Item-Bank-aligned recovery & held-out scores."""
    off_center = float(np.median(b_off))
    off_scale = float(np.quantile(b_off, 0.85) - np.quantile(b_off, 0.15))

    p90, p99 = np.percentile(y_test, [90, 99])
    m90, m99 = y_test >= p90, y_test >= p99

    out: dict[str, dict[str, float]] = {}
    for tag, (rc, rs) in [
        ("oracle_aligned", (off_center, off_scale)),
        ("blind_bank_aligned", (ref_bank["ref_b_center"], ref_bank["ref_b_scale"])),
    ]:
        a_al, b_al, sig_s, mu_s = robust_align_params(
            a_est_log, b_est, ref_b_center=rc, ref_b_scale=rs
        )
        y_pred, _ = score_on_inep_scale(area, a_al, b_al, c_est, u_test, m_test)
        err = y_pred - y_test
        ae = np.abs(err)
        ss_res = float(np.sum(err**2))
        ss_tot = float(np.sum((y_test - y_test.mean()) ** 2))
        out[tag] = {
            "sigma_s": round(sig_s, 4),
            "mu_s": round(mu_s, 4),
            "b_r": round(float(pearsonr(b_al, b_off).statistic), 4),
            "b_rho": round(float(spearmanr(b_al, b_off).statistic), 4),
            "b_mae": round(float(np.mean(np.abs(b_al - b_off))), 4),
            "a_r": round(float(pearsonr(a_al, a_off).statistic), 4),
            "a_rho": round(float(spearmanr(a_al, a_off).statistic), 4),
            "a_mae": round(float(np.mean(np.abs(a_al - a_off))), 4),
            "c_r": round(float(pearsonr(c_est, c_off).statistic), 4),
            "c_mae": round(float(np.mean(np.abs(c_est - c_off))), 4),
            "score_r2": round(1.0 - ss_res / ss_tot, 4),
            "score_mae": round(float(ae.mean()), 2),
            "score_bias": round(float(err.mean()), 2),
            "top10_mae": round(float(ae[m90].mean()), 2),
            "top10_bias": round(float(err[m90].mean()), 2),
            "top1_mae": round(float(ae[m99].mean()), 2),
            "top1_bias": round(float(err[m99].mean()), 2),
        }
    return out


def load_2020_area_with_official(area: str) -> dict:
    ds = load_area(2020, area)
    items = load_2020_official_params(area, ds.co_prova)
    vi = items.filter(items["string_idx"].is_in(ds.valid_item_indices.tolist()))
    rng = np.random.default_rng(BASE_SEED)
    perm = rng.permutation(len(ds.scores))
    te_idx = perm[:N_TEST]
    pool_idx = perm[N_TEST:]
    return {
        "ds": ds,
        "a_off": vi["NU_PARAM_A"].to_numpy(),
        "b_off": vi["NU_PARAM_B"].to_numpy(),
        "c_off": vi["NU_PARAM_C"].to_numpy(),
        "u_test": ds.responses[te_idx],
        "m_test": ds.observed_mask[te_idx],
        "y_test": ds.scores[te_idx],
        "pool_idx": pool_idx,
    }


def main() -> None:
    t_start = time.perf_counter()
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    refs = build_prior_year_item_bank_refs()

    results: dict[str, dict] = {
        "prior_item_bank_refs": refs,
        "part1_mt_ablation": {},
        "part2_mt_ci_sweep": {},
        "part3_all_areas": {},
    }

    # =========================================================================
    # PART 1: Defense Ablation Ladder on 2020 MT AZUL (N = 10,000)
    # =========================================================================
    mt = load_2020_area_with_official("MT")
    mt_hist_prior = make_historical_prior(refs["MT"], kappa_c=40.0)
    pop_mean_mt = float(mt["y_test"].mean())

    regimes_p1 = {
        "R0_clean_srs": dict(bias_gamma_theta=0.0, bias_gamma_ses=0.0, poison_rate=0.0),
        "R1_mod_bias_clean": dict(bias_gamma_theta=1.5, bias_gamma_ses=0.6, poison_rate=0.0),
        "R1_mod_bias_10pct_poison": dict(
            bias_gamma_theta=1.5,
            bias_gamma_ses=0.6,
            poison_rate=0.10,
            poison_mix=(0.40, 0.35, 0.25),
        ),
        "R2_sev_bias_15pct_poison": dict(
            bias_gamma_theta=2.8,
            bias_gamma_ses=0.8,
            poison_rate=0.15,
            poison_mix=(0.40, 0.35, 0.25),
        ),
        "R3_extreme_troll_25pct": dict(
            bias_gamma_theta=2.8,
            bias_gamma_ses=0.8,
            poison_rate=0.25,
            poison_mix=(0.60, 0.20, 0.20),
        ),
    }

    print("\n================ PART 1: 2020 MT Ablation Ladder (N=10,000) ================")
    plot_r3_data: dict = {}

    for r_idx, (r_name, r_cfg) in enumerate(regimes_p1.items()):
        samp = simulate_biased_poisoned_sample(
            mt["ds"], mt["pool_idx"], n_samples=10_000, seed=BASE_SEED + 100 + r_idx, **r_cfg
        )
        mean_shift = float(samp.genuine_scores.mean() - pop_mean_mt)
        print(
            f"\n--- {r_name} (genuine mean={samp.genuine_scores.mean():.1f}, "
            f"shift={mean_shift:+.1f} pts, poison={samp.is_poison.mean()*100:.1f}%) ---"
        )

        # M0: Naive MML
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
        ev_m0 = eval_recovery_and_scores(
            "MT",
            m0.a * DEFAULT_D,
            m0.b,
            m0.c,
            mt["a_off"],
            mt["b_off"],
            mt["c_off"],
            refs["MT"],
            mt["u_test"],
            mt["m_test"],
            mt["y_test"],
        )

        # M1: Classic person-fit l_z < -2.0 filter + refit
        lz = compute_person_fit_lz(m0, samp.responses, samp.observed_mask)
        keep_lz = lz >= -2.0
        m1 = fit_3pl_mml(
            samp.responses[keep_lz],
            samp.observed_mask[keep_lz],
            n_quad=INEP_N_QUAD,
            quad_range=INEP_QUAD_RANGE,
            d_const=DEFAULT_D,
            prior=PriorConfig.bilog_default(),
            max_iter=90,
            tol=2e-4,
        )
        ev_m1 = eval_recovery_and_scores(
            "MT",
            m1.a * DEFAULT_D,
            m1.b,
            m1.c,
            mt["a_off"],
            mt["b_off"],
            mt["c_off"],
            refs["MT"],
            mt["u_test"],
            mt["m_test"],
            mt["y_test"],
        )

        # M2: Contamination-Mixture EM (default prior)
        m2 = fit_3pl_mml_robust(
            samp.responses,
            samp.observed_mask,
            prior=PriorConfig.bilog_default(),
            max_iter=90,
            tol=2e-4,
        )
        ev_m2 = eval_recovery_and_scores(
            "MT",
            m2.model.a * DEFAULT_D,
            m2.model.b,
            m2.model.c,
            mt["a_off"],
            mt["b_off"],
            mt["c_off"],
            refs["MT"],
            mt["u_test"],
            mt["m_test"],
            mt["y_test"],
        )

        # M3: Contamination-Mixture EM + Historical 2014-2017 Priors
        m3 = fit_3pl_mml_robust(
            samp.responses,
            samp.observed_mask,
            prior=mt_hist_prior,
            max_iter=90,
            tol=2e-4,
        )
        ev_m3 = eval_recovery_and_scores(
            "MT",
            m3.model.a * DEFAULT_D,
            m3.model.b,
            m3.model.c,
            mt["a_off"],
            mt["b_off"],
            mt["c_off"],
            refs["MT"],
            mt["u_test"],
            mt["m_test"],
            mt["y_test"],
        )

        # Poison detection diagnostics for M3
        det = {}
        for label, code in [
            ("genuine", 0),
            ("fake_perfect", 1),
            ("random_spam", 2),
            ("wrong_booklet", 3),
        ]:
            mask_c = samp.poison_type == code
            if np.any(mask_c):
                det[label] = {
                    "n": int(mask_c.sum()),
                    "mean_p_genuine": round(float(m3.genuine_prob[mask_c].mean()), 4),
                    "flagged_lt_0.5": round(float((m3.genuine_prob[mask_c] < 0.5).mean()), 4),
                    "lz_flagged_lt_m2": round(float((lz[mask_c] < -2.0).mean()), 4),
                }

        results["part1_mt_ablation"][r_name] = {
            "genuine_mean_score": round(float(samp.genuine_scores.mean()), 1),
            "score_shift_vs_pop": round(mean_shift, 1),
            "m3_learned_pi": m3.pi_weights,
            "m3_detection": det,
            "methods": {
                "M0_naive": ev_m0,
                "M1_lz_filter": ev_m1,
                "M2_mixture_em": ev_m2,
                "M3_mixture_hist_prior": ev_m3,
            },
        }

        for mname, ev in [
            ("M0_naive", ev_m0),
            ("M1_lz_filter", ev_m1),
            ("M2_mixture_em", ev_m2),
            ("M3_mixture_hist", ev_m3),
        ]:
            o = ev["oracle_aligned"]
            b = ev["blind_bank_aligned"]
            print(
                f"  {mname:16s} | b_r={o['b_r']:.3f} b_MAE={o['b_mae']:.3f} "
                f"a_r={o['a_r']:.3f} c_MAE={o['c_mae']:.3f} | "
                f"Oracle MAE={o['score_mae']:5.1f} Top1={o['top1_mae']:5.1f} | "
                f"Blind MAE={b['score_mae']:5.1f} (bias={b['score_bias']:+5.1f}) "
                f"Top1={b['top1_mae']:5.1f} ({b['top1_bias']:+5.1f})"
            )
        if det and "fake_perfect" in det:
            print(
                f"  Detection (M3 vs l_z): "
                f"genuine kept={100*(1-det['genuine']['flagged_lt_0.5']):.1f}%, "
                f"fake_perf caught={100*det['fake_perfect']['flagged_lt_0.5']:.1f}% "
                f"(l_z: {100*det['fake_perfect']['lz_flagged_lt_m2']:.1f}%), "
                f"spam caught={100*det['random_spam']['flagged_lt_0.5']:.1f}%, "
                f"wrong_booklet caught={100*det['wrong_booklet']['flagged_lt_0.5']:.1f}%"
            )

        if r_name == "R3_extreme_troll_25pct":
            off_c = float(np.median(mt["b_off"]))
            off_s = float(np.quantile(mt["b_off"], 0.85) - np.quantile(mt["b_off"], 0.15))
            _, b_m0_al, _, _ = robust_align_params(
                m0.a * DEFAULT_D, m0.b, ref_b_center=off_c, ref_b_scale=off_s
            )
            _, b_m3_al, _, _ = robust_align_params(
                m3.model.a * DEFAULT_D, m3.model.b, ref_b_center=off_c, ref_b_scale=off_s
            )
            plot_r3_data = {
                "poison_type": samp.poison_type,
                "p_genuine": m3.genuine_prob,
                "b_off": mt["b_off"],
                "b_m0": b_m0_al,
                "b_m3": b_m3_al,
            }

    # =========================================================================
    # PART 2: Sample-Size & Empirical 95% CI Study on 2020 MT (M=8 draws)
    # =========================================================================
    print("\n================ PART 2: Empirical 95% CIs on 2020 MT (M=8 draws) ================")
    b_off = mt["b_off"]
    a_off = mt["a_off"]
    c_off = mt["c_off"]
    off_c = float(np.median(b_off))
    off_s = float(np.quantile(b_off, 0.85) - np.quantile(b_off, 0.15))

    # Split 44 MT items into Easy / Medium / Hard terciles by official NU_PARAM_B
    q33, q67 = np.quantile(b_off, [1 / 3, 2 / 3])
    terciles = {
        "easy": b_off <= q33,
        "medium": (b_off > q33) & (b_off <= q67),
        "hard": b_off > q67,
    }

    n_draws = 8
    sample_sizes = (2_000, 5_000, 10_000, 25_000)
    ci_regimes = {
        "R1_mod_bias_10pct_poison": dict(
            bias_gamma_theta=1.5, bias_gamma_ses=0.6, poison_rate=0.10
        ),
        "R2_sev_bias_15pct_poison": dict(
            bias_gamma_theta=2.8, bias_gamma_ses=0.8, poison_rate=0.15
        ),
    }

    for r_name, r_cfg in ci_regimes.items():
        results["part2_mt_ci_sweep"][r_name] = {}
        print(f"\n--- CI Sweep: {r_name} ---")
        for n_samp in sample_sizes:
            b_al_draws = []
            a_al_draws = []
            c_draws = []
            se_b_draws = []
            se_c_draws = []
            blind_top1_maes = []
            blind_all_maes = []
            oracle_top1_maes = []
            score_preds_draws = []

            for d_i in range(n_draws):
                samp = simulate_biased_poisoned_sample(
                    mt["ds"],
                    mt["pool_idx"],
                    n_samples=n_samp,
                    seed=BASE_SEED + 5000 + n_samp + d_i,
                    **r_cfg,
                )
                res = fit_3pl_mml_robust(
                    samp.responses,
                    samp.observed_mask,
                    prior=mt_hist_prior,
                    max_iter=85,
                    tol=3e-4,
                )
                a_al, b_al, sig_s, _ = robust_align_params(
                    res.model.a * DEFAULT_D, res.model.b, ref_b_center=off_c, ref_b_scale=off_s
                )
                b_al_draws.append(b_al)
                a_al_draws.append(a_al)
                c_draws.append(res.model.c)
                se_b_draws.append(res.se_b * sig_s)
                se_c_draws.append(res.se_c)

                ev = eval_recovery_and_scores(
                    "MT",
                    res.model.a * DEFAULT_D,
                    res.model.b,
                    res.model.c,
                    a_off,
                    b_off,
                    c_off,
                    refs["MT"],
                    mt["u_test"],
                    mt["m_test"],
                    mt["y_test"],
                )
                oracle_top1_maes.append(ev["oracle_aligned"]["top1_mae"])
                blind_all_maes.append(ev["blind_bank_aligned"]["score_mae"])
                blind_top1_maes.append(ev["blind_bank_aligned"]["top1_mae"])

                # Track held-out student score sampling variability (blind aligned) on first 5k test
                a_bl, b_bl, _, _ = robust_align_params(
                    res.model.a * DEFAULT_D,
                    res.model.b,
                    ref_b_center=refs["MT"]["ref_b_center"],
                    ref_b_scale=refs["MT"]["ref_b_scale"],
                )
                yp5k, _ = score_on_inep_scale(
                    "MT", a_bl, b_bl, res.model.c, mt["u_test"][:5000], mt["m_test"][:5000]
                )
                score_preds_draws.append(yp5k)

            b_mat = np.vstack(b_al_draws)  # (M, J)
            a_mat = np.vstack(a_al_draws)
            c_mat = np.vstack(c_draws)
            seb_mat = np.vstack(se_b_draws)
            sec_mat = np.vstack(se_c_draws)
            sp_mat = np.vstack(score_preds_draws)  # (M, 5000)

            emp_ci95_b = 1.96 * b_mat.std(axis=0, ddof=1)
            emp_ci95_a = 1.96 * a_mat.std(axis=0, ddof=1)
            emp_ci95_c = 1.96 * c_mat.std(axis=0, ddof=1)
            ana_ci95_b = 1.96 * seb_mat.mean(axis=0)
            ana_ci95_c = 1.96 * sec_mat.mean(axis=0)

            # Empirical 95% score sampling CI half-width across draws (All vs Top 10%)
            y5k = mt["y_test"][:5000]
            m90_5k = y5k >= np.percentile(y5k, 90)
            score_ci95_all = float(np.mean(1.96 * sp_mat.std(axis=0, ddof=1)))
            score_ci95_top10 = float(np.mean(1.96 * sp_mat[:, m90_5k].std(axis=0, ddof=1)))

            terc_summary = {}
            for t_name, t_mask in terciles.items():
                terc_summary[t_name] = {
                    "emp_ci95_b": round(float(emp_ci95_b[t_mask].mean()), 3),
                    "ana_ci95_b": round(float(ana_ci95_b[t_mask].mean()), 3),
                    "b_mae_vs_official": round(
                        float(np.mean(np.abs(b_mat[:, t_mask] - b_off[None, t_mask]))), 3
                    ),
                    "emp_ci95_a": round(float(emp_ci95_a[t_mask].mean()), 3),
                    "emp_ci95_c": round(float(emp_ci95_c[t_mask].mean()), 3),
                }

            entry = {
                "n_samples": n_samp,
                "n_draws": n_draws,
                "all_items_emp_ci95_b": round(float(emp_ci95_b.mean()), 3),
                "all_items_ana_ci95_b": round(float(ana_ci95_b.mean()), 3),
                "all_items_emp_ci95_a": round(float(emp_ci95_a.mean()), 3),
                "all_items_emp_ci95_c": round(float(emp_ci95_c.mean()), 3),
                "all_items_ana_ci95_c": round(float(ana_ci95_c.mean()), 3),
                "terciles": terc_summary,
                "score_sampling_ci95_all_pts": round(score_ci95_all, 1),
                "score_sampling_ci95_top10_pts": round(score_ci95_top10, 1),
                "oracle_top1_mae_mean": round(float(np.mean(oracle_top1_maes)), 2),
                "blind_all_mae_mean": round(float(np.mean(blind_all_maes)), 2),
                "blind_top1_mae_mean": round(float(np.mean(blind_top1_maes)), 2),
            }
            results["part2_mt_ci_sweep"][r_name][str(n_samp)] = entry
            print(
                f"  N={n_samp:6,d} | ±95%CI(b): Easy={terc_summary['easy']['emp_ci95_b']:.3f}, "
                f"Med={terc_summary['medium']['emp_ci95_b']:.3f}, "
                f"Hard={terc_summary['hard']['emp_ci95_b']:.3f} "
                f"(Fisher={entry['all_items_ana_ci95_b']:.3f}) | "
                f"±95%CI(a)={entry['all_items_emp_ci95_a']:.3f}, "
                f"±95%CI(c)={entry['all_items_emp_ci95_c']:.3f} | "
                f"Score CI95(Top10)=±{score_ci95_top10:.1f}pts | "
                f"Oracle Top1 MAE={entry['oracle_top1_mae_mean']:.1f}, "
                f"Blind Top1 MAE={entry['blind_top1_mae_mean']:.1f}"
            )

    # =========================================================================
    # PART 3: All 4 Areas Generalization (N = 10,000, R1 & R2)
    # =========================================================================
    print("\n================ PART 3: All 4 Areas (N=10,000, Naive vs Robust) ================")
    for area in AREAS:
        data_a = mt if area == "MT" else load_2020_area_with_official(area)
        prior_a = make_historical_prior(refs[area], kappa_c=40.0)
        results["part3_all_areas"][area] = {}
        for r_name, r_cfg in ci_regimes.items():
            samp = simulate_biased_poisoned_sample(
                data_a["ds"],
                data_a["pool_idx"],
                n_samples=10_000,
                seed=BASE_SEED + 9000 + AREAS.index(area),
                **r_cfg,
            )
            m0 = fit_3pl_mml(
                samp.responses,
                samp.observed_mask,
                n_quad=INEP_N_QUAD,
                quad_range=INEP_QUAD_RANGE,
                d_const=DEFAULT_D,
                prior=PriorConfig.bilog_default(),
                max_iter=85,
                tol=3e-4,
            )
            m3 = fit_3pl_mml_robust(
                samp.responses,
                samp.observed_mask,
                prior=prior_a,
                max_iter=85,
                tol=3e-4,
            )
            ev0 = eval_recovery_and_scores(
                area,
                m0.a * DEFAULT_D,
                m0.b,
                m0.c,
                data_a["a_off"],
                data_a["b_off"],
                data_a["c_off"],
                refs[area],
                data_a["u_test"],
                data_a["m_test"],
                data_a["y_test"],
            )
            ev3 = eval_recovery_and_scores(
                area,
                m3.model.a * DEFAULT_D,
                m3.model.b,
                m3.model.c,
                data_a["a_off"],
                data_a["b_off"],
                data_a["c_off"],
                refs[area],
                data_a["u_test"],
                data_a["m_test"],
                data_a["y_test"],
            )
            results["part3_all_areas"][area][r_name] = {
                "M0_naive": ev0,
                "M3_mixture_hist_prior": ev3,
                "m3_learned_pi": m3.pi_weights,
            }
            print(
                f"  {area} {r_name:24s} | "
                f"Naive b_r={ev0['oracle_aligned']['b_r']:.3f} "
                f"Top1={ev0['oracle_aligned']['top1_mae']:5.1f} -> "
                f"Robust b_r={ev3['oracle_aligned']['b_r']:.3f} "
                f"b_MAE={ev3['oracle_aligned']['b_mae']:.3f} "
                f"Oracle Top1={ev3['oracle_aligned']['top1_mae']:5.1f} | "
                f"Blind MAE={ev3['blind_bank_aligned']['score_mae']:5.1f} "
                f"Blind Top1={ev3['blind_bank_aligned']['top1_mae']:5.1f}"
            )

    (OUT_DIR / "metrics.json").write_text(json.dumps(results, indent=2))

    # Plot 1: Poison detection separation & R3 (25% troll attack) b-recovery Naive vs Robust
    fig, axes = plt.subplots(1, 2, figsize=(12, 5))
    ax0, ax1 = axes
    pt = plot_r3_data["poison_type"]
    pg = plot_r3_data["p_genuine"]
    for label, code, col in [
        ("Genuine (biased)", 0, "#2ca02c"),
        ("Fake Perfects (15%)", 1, "#d62728"),
        ("Random Spam (5%)", 2, "#ff7f0e"),
        ("Wrong Booklet (5%)", 3, "#9467bd"),
    ]:
        ax0.hist(
            pg[pt == code],
            bins=25,
            range=(0, 1),
            alpha=0.55,
            density=True,
            color=col,
            label=label,
        )
    ax0.set_title(
        "Contamination-Mixture Posterior P(genuine | u)\n(2020 MT, R3: 25% Poison Attack)"
    )
    ax0.set_xlabel("Estimated Posterior P(genuine | response vector)")
    ax0.set_ylabel("Density")
    ax0.legend(fontsize=8)
    ax0.grid(alpha=0.25)

    b_o = plot_r3_data["b_off"]
    ax1.scatter(b_o, plot_r3_data["b_m0"], s=32, alpha=0.65, color="#d62728", label="M0: Naive MML")
    ax1.scatter(
        b_o, plot_r3_data["b_m3"], s=32, alpha=0.80, color="#1f77b4", label="M3: Mixture EM + Prior"
    )
    lo, hi = float(b_o.min()) - 0.3, float(b_o.max()) + 0.3
    ax1.plot([lo, hi], [lo, hi], "k--", lw=1.0)
    ax1.set_title("2020 MT Difficulty Recovery under Severe Bias + 25% Poison")
    ax1.set_xlabel("Official 2020 NU_PARAM_B")
    ax1.set_ylabel("Recovered Difficulty b (aligned)")
    ax1.legend(fontsize=9)
    ax1.grid(alpha=0.25)
    fig.tight_layout()
    fig.savefig(OUT_DIR / "poison_detection_and_ablation.png", dpi=150)
    plt.close(fig)

    # Plot 2: Empirical 95% CI half-width by N & item difficulty tercile
    fig, axes = plt.subplots(1, 2, figsize=(12, 5))
    ns = list(sample_sizes)
    for ax, r_name, title in [
        (axes[0], "R1_mod_bias_10pct_poison", "R1: Moderate Bias + 10% Poison"),
        (axes[1], "R2_sev_bias_15pct_poison", "R2: Severe Bias + 15% Poison"),
    ]:
        sw = results["part2_mt_ci_sweep"][r_name]
        for t_name, col, mk in [
            ("easy", "#d62728", "o"),
            ("medium", "#ff7f0e", "s"),
            ("hard", "#2ca02c", "^"),
        ]:
            vals = [sw[str(n)]["terciles"][t_name]["emp_ci95_b"] for n in ns]
            ax.plot(ns, vals, marker=mk, lw=2.0, color=col, label=f"{t_name.title()} items (b)")
        ana_vals = [sw[str(n)]["all_items_ana_ci95_b"] for n in ns]
        ax.plot(ns, ana_vals, "k--", lw=1.5, label="Analytic Fisher CI95 (all items)")
        ax.set_xscale("log")
        ax.set_xticks(ns)
        ax.set_xticklabels([f"{n//1000}k" for n in ns])
        ax.set_title(f"2020 MT Empirical ±95% CI Half-Width for b_i\n{title}")
        ax.set_xlabel("Sample Size N (submitted answer sheets)")
        ax.set_ylabel("±95% CI Half-Width on b_i (theta units)")
        ax.legend(fontsize=8)
        ax.grid(alpha=0.25)
    fig.tight_layout()
    fig.savefig(OUT_DIR / "ci_widths_by_n_and_difficulty.png", dpi=150)
    plt.close(fig)

    print(
        f"\nCompleted Experiment 04 in {time.perf_counter() - t_start:.1f}s. "
        f"Saved metrics.json and plots under {OUT_DIR}/"
    )


if __name__ == "__main__":
    main()
