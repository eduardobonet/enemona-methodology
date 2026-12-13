"""Experiment 10: Hardened out-of-time ENEM 2021 validation suite (zero 2021 leakage).

Addresses every methodological, statistical, and adversarial critique on ENEM 2021:
  Part 1: Exact INEP 2009 scoring verification on all 4 areas (active items only, IN_ITEM_ABAN==0)
          + reproducible LC English/Spanish audit.
  Part 2: Fair component ablation (M0_linear vs M0_unwarped vs M0_dedup_unwarped vs M2_full)
          on 2021 MT across S0 (unbiased SRS no-harm) and P0-P8, reporting BOTH Blind (2020
          official NU_PARAM_B) and Oracle separately, plus genuine 40-44/44 retention.
  Part 3: Realistic adaptive adversary suite on 2021 MT (35-41/44 varied trolls, 2-4 bit tweaked
          cursinho clones + near_dedup_cap_responses, partial-form abandoners, real Amarela->Azul
          letter permutation, and 2 wrong Sunday-night provisional keys).
  Part 4: Honest 95% CI coverage audit via WITH-REPLACEMENT resampling (M=20, t_19=2.093) at
          N in {1k, 2k, 5k, 10k} on 2021 MT (sampling SD vs Fisher SE vs systematic bias vs
          true coverage of official NU_PARAM_B and NU_NOTA).
  Part 5: All-4-areas 2021 benchmark (MT, CN, CH, LC) using exact official 2020 NU_PARAM_B prior
          (fixing the 2014-2017 EAP-shrinkage inflation bug) + LC 90/10 EN/ES N=2k stress test.
"""

from __future__ import annotations

import json
import time
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import polars as pl
from scipy.special import expit
from scipy.stats import t as student_t

from enemona.data import (
    AreaDataset,
    filter_dataset_to_active_official_items,
    load_area,
    load_official_params,
)
from enemona.irt import DEFAULT_D, PriorConfig, fit_3pl_mml, score_eap
from enemona.robust_irt import (
    INEP_2009_SCALE,
    INEP_N_QUAD,
    INEP_QUAD_RANGE,
    dedup_cap_responses,
    fit_3pl_mml_robust,
    near_dedup_cap_responses,
    piecewise_unwarp_params,
    robust_align_params,
    score_on_inep_scale,
)

OUT_DIR = Path("experiments/10_hardened_2021_validation")
OUT_DIR.mkdir(parents=True, exist_ok=True)
PARSED_ROOT = Path("parsed_data")

AREAS = ("MT", "CN", "CH", "LC")
N_TEST = 20_000
MAX_ITER = 75
TOL = 3e-4


def load_active_year_area(year: int, area: str) -> tuple[AreaDataset, pl.DataFrame, int, int]:
    """Load dataset + active official parameters (excluding IN_ITEM_ABAN == 1 / null params)."""
    ds_raw = load_area(year, area, parsed_root=PARSED_ROOT)
    off_raw = load_official_params(year, area, ds_raw.co_prova, parsed_root=PARSED_ROOT)
    ds_act, off_act = filter_dataset_to_active_official_items(ds_raw, off_raw)
    n_total = len(off_raw)
    n_aban = int((off_raw["IN_ITEM_ABAN"] == 1).sum())
    return ds_act, off_act, n_total, n_aban


def get_official_ref_quantiles(off_df: pl.DataFrame) -> dict[str, float]:
    """Extract reference b quantiles, spread, and c_mean from an official NU_PARAM DataFrame."""
    b = off_df["NU_PARAM_B"].to_numpy().astype(np.float64)
    c = off_df["NU_PARAM_C"].to_numpy().astype(np.float64)
    q08, q15, q40, q50, q85 = [float(x) for x in np.quantile(b, [0.08, 0.15, 0.40, 0.50, 0.85])]
    return {
        "q08": q08,
        "q15": q15,
        "q40": q40,
        "q50": q50,
        "q85": q85,
        "spread_15_85": q85 - q15,
        "c_mean": float(c.mean()),
    }


def make_m2_prior(c_mean: float) -> PriorConfig:
    """Standard M2 Empirical-Bayes prior anchored to prior-year c_mean (zero current-year info)."""
    return PriorConfig(
        log_a_mean=0.0,
        log_a_sd=0.45,
        b_mean=0.0,
        b_sd=2.5,
        c_alpha=40.0 * c_mean,
        c_beta=40.0 * (1.0 - c_mean),
    )


def draw_biased_indices(
    ds: AreaDataset,
    pool_idx: np.ndarray,
    *,
    n_genuine: int,
    gamma_theta: float,
    gamma_ses: float,
    center_pct: float,
    replace: bool,
    seed: int,
) -> np.ndarray:
    """Draw genuine student indices from pool_idx under logistic selection propensity."""
    rng = np.random.default_rng(seed)
    if gamma_theta == 0.0 and gamma_ses == 0.0:
        pos = rng.choice(len(pool_idx), size=n_genuine, replace=replace)
        return pool_idx[pos]

    scores_pool = ds.scores[pool_idx]
    z_score = (scores_pool - scores_pool.mean()) / max(scores_pool.std(), 1e-6)
    ses_ind = np.zeros(len(pool_idx), dtype=np.float64)
    if gamma_ses != 0.0:
        if "TP_ESCOLA" in ds.metadata.columns:
            tp = ds.metadata["TP_ESCOLA"].to_numpy()[pool_idx]
            ses_ind += (tp == 3).astype(np.float64)
        if "Q006" in ds.metadata.columns:
            q006 = ds.metadata["Q006"].to_numpy()[pool_idx]
            ses_ind += np.isin(q006, list("JKLMNOPQ")).astype(np.float64)
    logits = gamma_theta * z_score + gamma_ses * ses_ind
    w = np.maximum(expit(logits - np.percentile(logits, center_pct)), 1e-12)
    p = w / w.sum()
    pos = rng.choice(len(pool_idx), size=n_genuine, replace=replace, p=p)
    return pool_idx[pos]


def inject_standard_poison(
    u_gen: np.ndarray,
    m_gen: np.ndarray,
    *,
    n_poison: int,
    mix: tuple[float, float, float],
    seed: int,
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Append standard poison (1=fake_perfect, 2=random_spam, 3=wrong_booklet) and shuffle."""
    n_gen, n_items = u_gen.shape
    if n_poison == 0:
        return u_gen.copy(), m_gen.copy(), np.zeros(n_gen, dtype=np.int8)

    rng = np.random.default_rng(seed)
    w_perf, w_rand, w_book = mix
    w_sum = w_perf + w_rand + w_book
    w_perf, w_rand, w_book = w_perf / w_sum, w_rand / w_sum, w_book / w_sum
    n_perf = min(n_poison, int(round(n_poison * w_perf)))
    n_rand = min(n_poison - n_perf, int(round(n_poison * w_rand)))
    n_book = n_poison - n_perf - n_rand

    tmpl_pos = rng.integers(0, n_gen, size=n_poison)
    m_pois = m_gen[tmpl_pos].copy()
    u_pois = np.zeros((n_poison, n_items), dtype=np.float64)
    p_types = np.empty(n_poison, dtype=np.int8)

    cur = 0
    for i in range(n_perf):
        obs_j = np.flatnonzero(m_pois[cur + i])
        u_pois[cur + i, obs_j] = 1.0
        if rng.random() >= 0.70:
            n_miss = int(rng.integers(1, 3))
            u_pois[cur + i, rng.choice(obs_j, size=min(n_miss, len(obs_j)), replace=False)] = 0.0
    p_types[cur : cur + n_perf] = 1
    cur += n_perf

    for i in range(n_rand):
        obs_j = np.flatnonzero(m_pois[cur + i])
        p_hit = float(rng.uniform(0.16, 0.25))
        u_pois[cur + i, obs_j] = (rng.random(len(obs_j)) < p_hit).astype(np.float64)
    p_types[cur : cur + n_rand] = 2
    cur += n_rand

    donor_rows = rng.integers(0, n_gen, size=n_book)
    for i, d_row in enumerate(donor_rows):
        obs_j = np.flatnonzero(m_gen[d_row])
        m_pois[cur + i] = m_gen[d_row]
        if i % 2 == 0:
            u_pois[cur + i, obs_j] = (rng.random(len(obs_j)) < 0.20).astype(np.float64)
        else:
            row = u_gen[d_row].copy()
            split = int(rng.integers(len(obs_j) // 3, (2 * len(obs_j)) // 3))
            row[obs_j[split:]] = (rng.random(len(obs_j) - split) < 0.20).astype(np.float64)
            u_pois[cur + i] = row
    p_types[cur : cur + n_book] = 3

    u_all = np.vstack([u_gen, u_pois])
    m_all = np.vstack([m_gen, m_pois])
    pt_all = np.concatenate([np.zeros(n_gen, dtype=np.int8), p_types])
    order = rng.permutation(len(u_all))
    return u_all[order], m_all[order], pt_all[order]


def eval_params_and_scores(
    area: str,
    a_log: np.ndarray,
    b_2009: np.ndarray,
    c: np.ndarray,
    off_a: np.ndarray,
    off_b: np.ndarray,
    off_c: np.ndarray,
    u_test: np.ndarray,
    m_test: np.ndarray,
    y_test: np.ndarray,
) -> dict[str, float]:
    """Evaluate item parameter recovery and held-out student score accuracy across all bands."""
    pred, _ = score_on_inep_scale(area, a_log, b_2009, c, u_test, m_test)
    err = pred - y_test
    abs_err = np.abs(err)
    p99_cut = float(np.quantile(y_test, 0.99))

    out = {
        "b_r": round(float(np.corrcoef(b_2009, off_b)[0, 1]), 4),
        "b_mae": round(float(np.mean(np.abs(b_2009 - off_b))), 4),
        "b_bias": round(float(np.mean(b_2009 - off_b)), 4),
        "a_r": round(float(np.corrcoef(a_log, off_a)[0, 1]), 4),
        "c_mae": round(float(np.mean(np.abs(c - off_c))), 4),
        "ALL_mae": round(float(abs_err.mean()), 2),
        "ALL_rmse": round(float(np.sqrt(np.mean(err**2))), 2),
        "ALL_bias": round(float(err.mean()), 2),
        "P95_err": round(float(np.quantile(abs_err, 0.95)), 2),
        "P99_err": round(float(np.quantile(abs_err, 0.99)), 2),
        "Top1pct_mae": round(float(abs_err[y_test >= p99_cut].mean()), 2),
    }
    if area == "MT":
        bands = [
            ("<600", y_test < 600),
            ("600-750", (y_test >= 600) & (y_test < 750)),
            ("750-850", (y_test >= 750) & (y_test < 850)),
            ("850+", y_test >= 850),
        ]
    else:
        bands = [
            ("<500", y_test < 500),
            ("500-650", (y_test >= 500) & (y_test < 650)),
            ("650-750", (y_test >= 650) & (y_test < 750)),
            ("750+", y_test >= 750),
        ]
    for label, sel in bands:
        if sel.any():
            out[f"{label}_mae"] = round(float(abs_err[sel].mean()), 2)
            out[f"{label}_bias"] = round(float(err[sel].mean()), 2)
    return out


def align_and_eval_both(
    area: str,
    a_raw_d17: np.ndarray,
    b_raw: np.ndarray,
    c_raw: np.ndarray,
    ref_blind: dict[str, float],
    ref_oracle: dict[str, float],
    mode: str,
    off_a: np.ndarray,
    off_b: np.ndarray,
    off_c: np.ndarray,
    u_test: np.ndarray,
    m_test: np.ndarray,
    y_test: np.ndarray,
) -> dict[str, dict[str, float]]:
    """Evaluate BOTH Blind and Oracle alignment for either 'linear' or 'unwarped' mode."""
    a_log = a_raw_d17 * DEFAULT_D
    res = {}
    for tag, ref in (("blind", ref_blind), ("oracle", ref_oracle)):
        if mode == "linear":
            a_al, b_al, _, _ = robust_align_params(
                a_log, b_raw, ref_b_center=ref["q50"], ref_b_scale=ref["spread_15_85"]
            )
        else:
            a_al, b_al, _, _ = piecewise_unwarp_params(
                a_log,
                b_raw,
                ref_b_q08=ref["q08"],
                ref_b_q40=ref["q40"],
                ref_b_q50=ref["q50"],
                ref_b_q85=ref["q85"],
            )
        res[tag] = eval_params_and_scores(
            area, a_al, b_al, c_raw, off_a, off_b, off_c, u_test, m_test, y_test
        )
    return res


def run_part1_exact_scoring_and_lc_audit() -> tuple[dict, dict[str, dict[str, float]]]:
    """Part 1: Exact INEP 2009 scoring check on 2021 (all 4 areas) + reproducible LC audit."""
    print("\n=== PART 1: Exact INEP 2009 Scoring (2021 All 4 Areas) & LC EN/ES Audit ===")
    part1: dict = {
        "exact_scoring_2021": {},
        "ref_2020_vs_2021": {},
        "prior_bank_2020_cal_vs_official": {},
        "lc_audit": {},
    }
    refs_2020: dict[str, dict[str, float]] = {}

    for area in AREAS:
        ds20, off20, n_tot20, n_ab20 = load_active_year_area(2020, area)
        ds21, off21, n_tot21, n_ab21 = load_active_year_area(2021, area)
        refs_2020[area] = get_official_ref_quantiles(off20)
        ref21 = get_official_ref_quantiles(off21)

        # Reproducible audit: single-year 2020 calibrated spread vs. official NU_PARAM_B spread
        rng_cal = np.random.default_rng(42)
        idx20 = rng_cal.choice(len(ds20.scores), size=15_000, replace=False)
        m20 = fit_3pl_mml(
            ds20.responses[idx20],
            ds20.observed_mask[idx20],
            n_quad=INEP_N_QUAD,
            quad_range=INEP_QUAD_RANGE,
            prior=PriorConfig.bilog_default(),
            max_iter=60,
            tol=4e-4,
        )
        th20, _ = score_eap(m20, ds20.responses[idx20], ds20.observed_mask[idx20])
        a2009, b2009 = INEP_2009_SCALE[area]
        s_cal = float(ds20.scores[idx20].std() / (a2009 * th20.std()))
        mu_cal = float((ds20.scores[idx20].mean() - b2009) / a2009 - s_cal * th20.mean())
        b_cal20 = s_cal * m20.b + mu_cal
        sp_cal = float(np.quantile(b_cal20, 0.85) - np.quantile(b_cal20, 0.15))
        sp_off = refs_2020[area]["spread_15_85"]
        part1["prior_bank_2020_cal_vs_official"][area] = {
            "official_spread_15_85": round(sp_off, 4),
            "calibrated_spread_15_85": round(sp_cal, 4),
            "inflation_pct": round(100.0 * (sp_cal - sp_off) / sp_off, 2),
        }

        rng = np.random.default_rng(100)
        idx = rng.choice(len(ds21.scores), size=min(50_000, len(ds21.scores)), replace=False)
        a_off = off21["NU_PARAM_A"].to_numpy().astype(np.float64)
        b_off = off21["NU_PARAM_B"].to_numpy().astype(np.float64)
        c_off = off21["NU_PARAM_C"].to_numpy().astype(np.float64)
        pred, _ = score_on_inep_scale(
            area, a_off, b_off, c_off, ds21.responses[idx], ds21.observed_mask[idx]
        )
        err = np.abs(pred - ds21.scores[idx])
        part1["exact_scoring_2021"][area] = {
            "co_prova": ds21.co_prova,
            "n_students": int(len(ds21.scores)),
            "n_items_total": n_tot21,
            "n_items_abandoned": n_ab21,
            "n_items_active": int(len(off21)),
            "mae": round(float(err.mean()), 4),
            "max_err": round(float(err.max()), 4),
            "pop_mean": round(float(ds21.scores.mean()), 2),
            "pop_sd": round(float(ds21.scores.std()), 2),
        }
        part1["ref_2020_vs_2021"][area] = {
            "ref_2020": {k: round(v, 4) for k, v in refs_2020[area].items()},
            "ref_2021": {k: round(v, 4) for k, v in ref21.items()},
            "delta_q50_pts": round(
                (ref21["q50"] - refs_2020[area]["q50"]) * INEP_2009_SCALE[area][0], 2
            ),
            "delta_spread_pct": round(
                100.0
                * (ref21["spread_15_85"] - refs_2020[area]["spread_15_85"])
                / refs_2020[area]["spread_15_85"],
                2,
            ),
        }
        print(
            f"  2021 {area} (CO_PROVA={ds21.co_prova}, active={len(off21)}/{n_tot21}, aban={n_ab21}): "
            f"exact MAE={err.mean():.4f}, max={err.max():.4f} | "
            f"2020->2021 dQ50={part1['ref_2020_vs_2021'][area]['delta_q50_pts']:+.1f} pts"
        )

        if area == "LC":
            for yr, ds_lc in ((2020, ds20), (2021, ds21)):
                tp = ds_lc.metadata["TP_LINGUA"].to_numpy()
                sc = ds_lc.scores
                p98 = float(np.quantile(sc, 0.98))
                is_en = tp == 0
                is_es = tp == 1
                part1["lc_audit"][str(yr)] = {
                    "n_en": int(is_en.sum()),
                    "n_es": int(is_es.sum()),
                    "en_share_pct": round(100.0 * float(is_en.mean()), 2),
                    "es_share_pct": round(100.0 * float(is_es.mean()), 2),
                    "en_mean": round(float(sc[is_en].mean()), 2),
                    "en_sd": round(float(sc[is_en].std()), 2),
                    "es_mean": round(float(sc[is_es].mean()), 2),
                    "es_sd": round(float(sc[is_es].std()), 2),
                    "en_minus_es_pts": round(float(sc[is_en].mean() - sc[is_es].mean()), 2),
                    "p98_cut": round(p98, 2),
                    "es_share_ge_p98_pct": round(100.0 * float(is_es[sc >= p98].mean()), 2),
                }
            # Also log 2021 LC exact scoring separately for EN vs ES
            tp_sub = ds21.metadata["TP_LINGUA"].to_numpy()[idx]
            part1["lc_audit"]["2021_exact_en_mae"] = round(float(err[tp_sub == 0].mean()), 4)
            part1["lc_audit"]["2021_exact_es_mae"] = round(float(err[tp_sub == 1].mean()), 4)

    return part1, refs_2020


def run_part2_fair_ablation_2021_mt(
    ds_mt: AreaDataset,
    off_mt: pl.DataFrame,
    pool_idx: np.ndarray,
    u_test: np.ndarray,
    m_test: np.ndarray,
    y_test: np.ndarray,
    ref_2020: dict[str, float],
    ref_2021: dict[str, float],
) -> dict:
    """Part 2: Fair 4-way component ablation across S0 (SRS) and P0-P8 on 2021 MT."""
    print("\n=== PART 2: Fair 4-Way Component Ablation on 2021 MT (N=10,000) ===")
    off_a = off_mt["NU_PARAM_A"].to_numpy().astype(np.float64)
    off_b = off_mt["NU_PARAM_B"].to_numpy().astype(np.float64)
    off_c = off_mt["NU_PARAM_C"].to_numpy().astype(np.float64)
    n_cal = 10_000
    prior_m0 = PriorConfig.bilog_default()
    prior_m2 = make_m2_prior(ref_2020["c_mean"])
    sev_gamma, sev_ses, sev_center = 3.5, 0.6, 90.0

    # Helper to build scenarios deterministically
    def make_scenario(name: str, seed: int) -> tuple[np.ndarray, np.ndarray, np.ndarray, float]:
        rng = np.random.default_rng(seed)
        if name == "S0_SRS":
            g_idx = draw_biased_indices(
                ds_mt,
                pool_idx,
                n_genuine=n_cal,
                gamma_theta=0.0,
                gamma_ses=0.0,
                center_pct=50.0,
                replace=False,
                seed=seed,
            )
            return (
                ds_mt.responses[g_idx],
                ds_mt.observed_mask[g_idx],
                np.zeros(n_cal, dtype=np.int8),
                float(ds_mt.scores[g_idx].mean()),
            )

        if name == "P6_Bimodal":
            hi_idx = draw_biased_indices(
                ds_mt,
                pool_idx,
                n_genuine=n_cal // 2,
                gamma_theta=2.8,
                gamma_ses=0.6,
                center_pct=85.0,
                replace=False,
                seed=seed,
            )
            lo_idx = draw_biased_indices(
                ds_mt,
                pool_idx,
                n_genuine=n_cal // 2,
                gamma_theta=-2.5,
                gamma_ses=0.0,
                center_pct=85.0,
                replace=False,
                seed=seed + 1,
            )
            both = np.concatenate([hi_idx, lo_idx])
            rng.shuffle(both)
            return (
                ds_mt.responses[both],
                ds_mt.observed_mask[both],
                np.zeros(n_cal, dtype=np.int8),
                float(ds_mt.scores[both].mean()),
            )

        if name == "P7_HardCliff":
            elig = pool_idx[ds_mt.scores[pool_idx] >= 720.0]
            chosen = rng.choice(elig, size=n_cal, replace=len(elig) < n_cal)
            return (
                ds_mt.responses[chosen],
                ds_mt.observed_mask[chosen],
                np.zeros(n_cal, dtype=np.int8),
                float(ds_mt.scores[chosen].mean()),
            )

        # Severe bias base (+235 to +250 pts on 2021 MT)
        poison_specs = {
            "P0_Clean_Bias": (0.0, (0.4, 0.35, 0.25)),
            "P1_Mixed_15": (0.15, (0.40, 0.35, 0.25)),
            "P2_FakePerf_15": (0.15, (1.0, 0.0, 0.0)),
            "P3_Spam_20": (0.20, (0.0, 1.0, 0.0)),
            "P4_WrongBook_15": (0.15, (0.0, 0.0, 1.0)),
            "P5_Wishful_15": (0.0, (0.0, 0.0, 0.0)),
            "P8_ViralClone_10": (0.0, (0.0, 0.0, 0.0)),
        }
        p_rate, mix = poison_specs[name]
        n_pois = int(round(n_cal * p_rate))
        if name == "P8_ViralClone_10":
            n_clones = int(round(n_cal * 0.10))
            n_gen = n_cal - n_clones
            g_idx = draw_biased_indices(
                ds_mt,
                pool_idx,
                n_genuine=n_gen,
                gamma_theta=sev_gamma,
                gamma_ses=sev_ses,
                center_pct=sev_center,
                replace=False,
                seed=seed,
            )
            u_g, m_g = ds_mt.responses[g_idx], ds_mt.observed_mask[g_idx]
            # Pick a real ~32/44 sheet as viral cursinho key clone
            k_g = u_g.sum(axis=1)
            cand = np.flatnonzero((k_g >= 30) & (k_g <= 34))
            tmpl = u_g[cand[0]]
            u_c = np.tile(tmpl, (n_clones, 1))
            m_c = np.ones_like(u_c, dtype=bool)
            u_all = np.vstack([u_g, u_c])
            m_all = np.vstack([m_g, m_c])
            pt = np.concatenate(
                [np.zeros(n_gen, dtype=np.int8), np.full(n_clones, 4, dtype=np.int8)]
            )
            ord_ = rng.permutation(n_cal)
            return u_all[ord_], m_all[ord_], pt[ord_], float(ds_mt.scores[g_idx].mean())

        if name == "P5_Wishful_15":
            g_idx = draw_biased_indices(
                ds_mt,
                pool_idx,
                n_genuine=n_cal,
                gamma_theta=sev_gamma,
                gamma_ses=sev_ses,
                center_pct=sev_center,
                replace=False,
                seed=seed,
            )
            u_g = ds_mt.responses[g_idx].copy()
            m_g = ds_mt.observed_mask[g_idx].copy()
            pt = np.zeros(n_cal, dtype=np.int8)
            n_wish = int(round(n_cal * 0.15))
            wish_rows = rng.choice(n_cal, size=n_wish, replace=False)
            for r in wish_rows:
                wrong = np.flatnonzero(u_g[r] == 0.0)
                if len(wrong) > 0:
                    k_flip = int(rng.integers(3, 7))
                    u_g[r, rng.choice(wrong, size=min(k_flip, len(wrong)), replace=False)] = 1.0
            pt[wish_rows] = 5
            return u_g, m_g, pt, float(ds_mt.scores[g_idx].mean())

        g_idx = draw_biased_indices(
            ds_mt,
            pool_idx,
            n_genuine=n_cal - n_pois,
            gamma_theta=sev_gamma,
            gamma_ses=sev_ses,
            center_pct=sev_center,
            replace=False,
            seed=seed,
        )
        u_all, m_all, pt = inject_standard_poison(
            ds_mt.responses[g_idx],
            ds_mt.observed_mask[g_idx],
            n_poison=n_pois,
            mix=mix,
            seed=seed + 10,
        )
        return u_all, m_all, pt, float(ds_mt.scores[g_idx].mean())

    scenarios = [
        "S0_SRS",
        "P0_Clean_Bias",
        "P1_Mixed_15",
        "P2_FakePerf_15",
        "P3_Spam_20",
        "P4_WrongBook_15",
        "P5_Wishful_15",
        "P6_Bimodal",
        "P7_HardCliff",
        "P8_ViralClone_10",
    ]
    results = {}
    pop_mean = float(ds_mt.scores.mean())

    for idx_s, name in enumerate(scenarios):
        u_cal, m_cal, pt_cal, gen_mean = make_scenario(name, seed=200 + idx_s * 7)
        bias_pts = round(gen_mean - pop_mean, 1)

        # 1. Naive MML (no dedup) -> M0_linear & M0_unwarped (FAIR baseline!)
        m0 = fit_3pl_mml(
            u_cal,
            m_cal,
            n_quad=INEP_N_QUAD,
            quad_range=INEP_QUAD_RANGE,
            prior=prior_m0,
            max_iter=MAX_ITER,
            tol=TOL,
        )
        r_m0_lin = align_and_eval_both(
            "MT",
            m0.a,
            m0.b,
            m0.c,
            ref_2020,
            ref_2021,
            "linear",
            off_a,
            off_b,
            off_c,
            u_test,
            m_test,
            y_test,
        )
        r_m0_uw = align_and_eval_both(
            "MT",
            m0.a,
            m0.b,
            m0.c,
            ref_2020,
            ref_2021,
            "unwarped",
            off_a,
            off_b,
            off_c,
            u_test,
            m_test,
            y_test,
        )

        # 2. Dedup (tracking surviving indices) + M2 prior + Naive MML + Unwarp
        # Replicate dedup_cap_responses exact bucketing so we audit retention on ACTUAL M2_full!
        rng_dd = np.random.default_rng(42)
        u_clean_dd = np.where(m_cal, u_cal, 0.0)
        p_resp = np.packbits((u_clean_dd >= 0.5).astype(np.uint8), axis=1)
        p_mask = np.packbits(m_cal.astype(np.uint8), axis=1)
        dd_buckets: dict[bytes, list[int]] = {}
        for i_r, row_b in enumerate(np.hstack([p_resp, p_mask])):
            dd_buckets.setdefault(row_b.tobytes(), []).append(i_r)
        keep_dd: list[int] = []
        for idxs in dd_buckets.values():
            if len(idxs) <= 5:
                keep_dd.extend(idxs)
            else:
                keep_dd.extend(rng_dd.choice(idxs, size=5, replace=False).tolist())
        keep_dd.sort()
        keep_arr = np.asarray(keep_dd, dtype=np.int64)
        u_ded, m_ded = u_cal[keep_arr], m_cal[keep_arr]
        n_drop = len(u_cal) - len(keep_arr)
        m0_ded = fit_3pl_mml(
            u_ded,
            m_ded,
            n_quad=INEP_N_QUAD,
            quad_range=INEP_QUAD_RANGE,
            prior=prior_m2,
            max_iter=MAX_ITER,
            tol=TOL,
        )
        r_m0_ded_uw = align_and_eval_both(
            "MT",
            m0_ded.a,
            m0_ded.b,
            m0_ded.c,
            ref_2020,
            ref_2021,
            "unwarped",
            off_a,
            off_b,
            off_c,
            u_test,
            m_test,
            y_test,
        )

        # 3. Full M2 (dedup + M2 prior + robust 3-component mixture + split-half l_z + unwarp)
        rob = fit_3pl_mml_robust(
            u_ded,
            m_ded,
            n_quad=INEP_N_QUAD,
            quad_range=INEP_QUAD_RANGE,
            prior=prior_m2,
            max_iter=MAX_ITER,
            tol=TOL,
            p_perf=0.975,
            split_half_lz_cutoff=-2.2,
        )
        r_m2 = align_and_eval_both(
            "MT",
            rob.model.a,
            rob.model.b,
            rob.model.c,
            ref_2020,
            ref_2021,
            "unwarped",
            off_a,
            off_b,
            off_c,
            u_test,
            m_test,
            y_test,
        )

        # Genuine 40-44/44 & 42-44/44 retention audit on ACTUAL M2_full (post-dedup + mixture + l_z)
        diag: dict = {"dedup_dropped": int(n_drop), "pi_weights": list(rob.pi_weights)}
        if name in ("P0_Clean_Bias", "P1_Mixed_15", "P2_FakePerf_15"):
            eff_g0 = np.zeros(len(u_cal), dtype=np.float64)
            eff_g0[keep_arr] = rob.genuine_prob
            survived = np.zeros(len(u_cal), dtype=bool)
            survived[keep_arr] = True
            k_raw = u_cal.sum(axis=1)
            is_gen = pt_cal == 0
            for lbl, cut in (("gen_40_44", 40), ("gen_42_44", 42), ("gen_44_44", 44)):
                sel = is_gen & (k_raw >= cut)
                diag[f"n_{lbl}"] = int(sel.sum())
                diag[f"{lbl}_dedup_survival_pct"] = (
                    round(100.0 * float(survived[sel].mean()), 1) if sel.any() else None
                )
                diag[f"{lbl}_m2_eff_weight"] = (
                    round(float(eff_g0[sel].mean()), 4) if sel.any() else None
                )
            is_fperf = pt_cal == 1
            if is_fperf.any():
                diag["fake_perf_m2_eff_weight"] = round(float(eff_g0[is_fperf].mean()), 4)
                diag["fake_perf_m2_rejected_pct"] = round(
                    100.0 * (1.0 - float(eff_g0[is_fperf].mean())), 1
                )

        results[name] = {
            "genuine_bias_pts": bias_pts,
            "diagnostics": diag,
            "M0_linear": r_m0_lin,
            "M0_unwarped": r_m0_uw,
            "M0_dedup_unwarped": r_m0_ded_uw,
            "M2_full": r_m2,
        }
        print(
            f"  {name:18s} (bias={bias_pts:+6.1f}pt, drop={n_drop:4d}) | "
            f"BLIND ALL: M0_lin={r_m0_lin['blind']['ALL_mae']:5.1f}  "
            f"M0_uw={r_m0_uw['blind']['ALL_mae']:5.1f}  "
            f"M0_ded={r_m0_ded_uw['blind']['ALL_mae']:5.1f}  "
            f"M2={r_m2['blind']['ALL_mae']:5.1f} | "
            f"ORACLE ALL: M0_uw={r_m0_uw['oracle']['ALL_mae']:5.1f}  "
            f"M2={r_m2['oracle']['ALL_mae']:5.1f} (850+={r_m2['oracle']['850+_mae']:4.1f})"
        )

    return results


def run_part3_adaptive_adversaries_2021_mt(
    ds_mt: AreaDataset,
    off_mt: pl.DataFrame,
    pool_idx: np.ndarray,
    u_test: np.ndarray,
    m_test: np.ndarray,
    y_test: np.ndarray,
    ref_2020: dict[str, float],
    ref_2021: dict[str, float],
) -> dict:
    """Part 3: Realistic adaptive adversary suite on 2021 MT (N=10,000)."""
    print("\n=== PART 3: Realistic Adaptive Adversaries on 2021 MT (N=10,000) ===")
    off_a = off_mt["NU_PARAM_A"].to_numpy().astype(np.float64)
    off_b = off_mt["NU_PARAM_B"].to_numpy().astype(np.float64)
    off_c = off_mt["NU_PARAM_C"].to_numpy().astype(np.float64)
    n_cal = 10_000
    prior_m0 = PriorConfig.bilog_default()
    prior_m2 = make_m2_prior(ref_2020["c_mean"])
    out = {}

    # Helper to run M0_unwarped + M2_full (+ optional M2_near_dedup)
    def eval_pair(
        u_cal: np.ndarray,
        m_cal: np.ndarray,
        run_near: bool = False,
    ) -> dict:
        m0 = fit_3pl_mml(
            u_cal,
            m_cal,
            n_quad=INEP_N_QUAD,
            quad_range=INEP_QUAD_RANGE,
            prior=prior_m0,
            max_iter=MAX_ITER,
            tol=TOL,
        )
        r_m0 = align_and_eval_both(
            "MT",
            m0.a,
            m0.b,
            m0.c,
            ref_2020,
            ref_2021,
            "unwarped",
            off_a,
            off_b,
            off_c,
            u_test,
            m_test,
            y_test,
        )
        u_d, m_d, n_drop = dedup_cap_responses(u_cal, m_cal, max_copies=5, seed=42)
        rob = fit_3pl_mml_robust(
            u_d,
            m_d,
            n_quad=INEP_N_QUAD,
            quad_range=INEP_QUAD_RANGE,
            prior=prior_m2,
            max_iter=MAX_ITER,
            tol=TOL,
            p_perf=0.975,
            split_half_lz_cutoff=-2.2,
        )
        r_m2 = align_and_eval_both(
            "MT",
            rob.model.a,
            rob.model.b,
            rob.model.c,
            ref_2020,
            ref_2021,
            "unwarped",
            off_a,
            off_b,
            off_c,
            u_test,
            m_test,
            y_test,
        )
        res = {
            "exact_dedup_dropped": int(n_drop),
            "M0_unwarped": r_m0,
            "M2_full": r_m2,
        }
        if run_near:
            u_nd, m_nd, n_ndrop = near_dedup_cap_responses(
                u_d,
                m_d,
                max_hamming=4,
                max_cluster_copies=6,
                ceiling_exempt_prop=0.90,
                floor_exempt_prop=0.15,
                seed=42,
            )
            rob_nd = fit_3pl_mml_robust(
                u_nd,
                m_nd,
                n_quad=INEP_N_QUAD,
                quad_range=INEP_QUAD_RANGE,
                prior=prior_m2,
                max_iter=MAX_ITER,
                tol=TOL,
                p_perf=0.975,
                split_half_lz_cutoff=-2.2,
            )
            res["near_dedup_dropped"] = int(n_ndrop)
            res["M2_near_dedup"] = align_and_eval_both(
                "MT",
                rob_nd.model.a,
                rob_nd.model.b,
                rob_nd.model.c,
                ref_2020,
                ref_2021,
                "unwarped",
                off_a,
                off_b,
                off_c,
                u_test,
                m_test,
                y_test,
            )
        return res

    # Harmonize Part 3 severe bias to match Part 2 (gamma=3.5, ses=0.6, center=90.0 -> ~+183 pt)
    sev_g, sev_s, sev_c = 3.5, 0.6, 90.0
    pop_mean_mt = float(ds_mt.scores.mean())

    # Clean false-positive audit for near_dedup (with floor_exempt_prop=0.15) across 3 regimes
    g_srs = draw_biased_indices(
        ds_mt, pool_idx, n_genuine=n_cal, gamma_theta=0.0, gamma_ses=0.0,
        center_pct=50.0, replace=False, seed=299,
    )
    g0_idx = draw_biased_indices(
        ds_mt, pool_idx, n_genuine=n_cal, gamma_theta=sev_g, gamma_ses=sev_s,
        center_pct=sev_c, replace=False, seed=300,
    )
    elig_720 = pool_idx[ds_mt.scores[pool_idx] >= 720.0]
    g_cliff = np.random.default_rng(298).choice(elig_720, size=n_cal, replace=len(elig_720) < n_cal)
    fp_audit = {}
    for fp_name, fp_idx in (("S0_SRS", g_srs), ("P0_SevBias", g0_idx), ("P7_HardCliff", g_cliff)):
        _, _, n_fp = near_dedup_cap_responses(
            ds_mt.responses[fp_idx],
            ds_mt.observed_mask[fp_idx],
            max_hamming=4,
            max_cluster_copies=6,
            ceiling_exempt_prop=0.90,
            floor_exempt_prop=0.15,
            seed=42,
        )
        fp_audit[fp_name] = {
            "dropped": int(n_fp),
            "fp_pct": round(100.0 * n_fp / n_cal, 2),
        }
    out["near_dedup_clean_fp_audit"] = fp_audit
    print(f"  Clean near_dedup FP audit (floor<=0.15 & ceil>=0.90 exempt): {fp_audit}")

    # A1: Varied high-score trolls (15% submitting 35-41/44 randomly chosen correct items)
    rng = np.random.default_rng(301)
    n_troll = int(round(0.15 * n_cal))
    g_idx = draw_biased_indices(
        ds_mt,
        pool_idx,
        n_genuine=n_cal - n_troll,
        gamma_theta=sev_g,
        gamma_ses=sev_s,
        center_pct=sev_c,
        replace=False,
        seed=301,
    )
    u_g = ds_mt.responses[g_idx]
    n_items = u_g.shape[1]
    u_troll = np.zeros((n_troll, n_items), dtype=np.float64)
    for i in range(n_troll):
        k = int(rng.integers(35, 42))
        u_troll[i, rng.choice(n_items, size=k, replace=False)] = 1.0
    u_a1 = np.vstack([u_g, u_troll])
    ord_ = rng.permutation(n_cal)
    out["A1_Varied_Trolls_35_41"] = eval_pair(u_a1[ord_], np.ones_like(u_a1, dtype=bool))
    out["A1_Varied_Trolls_35_41"]["genuine_bias_pts"] = round(
        float(ds_mt.scores[g_idx].mean() - pop_mean_mt), 1
    )
    print(
        f"  A1_Varied_Trolls_35_41 | Blind ALL: M0_uw={out['A1_Varied_Trolls_35_41']['M0_unwarped']['blind']['ALL_mae']:.1f} "
        f"M2={out['A1_Varied_Trolls_35_41']['M2_full']['blind']['ALL_mae']:.1f} | "
        f"Oracle ALL: M0_uw={out['A1_Varied_Trolls_35_41']['M0_unwarped']['oracle']['ALL_mae']:.1f} "
        f"M2={out['A1_Varied_Trolls_35_41']['M2_full']['oracle']['ALL_mae']:.1f}"
    )

    # A2: 10% tweaked cursinho clones (31/44 template + 2-4 random bit flips per copy)
    rng = np.random.default_rng(302)
    n_cl = int(round(0.10 * n_cal))
    g_idx = draw_biased_indices(
        ds_mt,
        pool_idx,
        n_genuine=n_cal - n_cl,
        gamma_theta=sev_g,
        gamma_ses=sev_s,
        center_pct=sev_c,
        replace=False,
        seed=302,
    )
    u_g = ds_mt.responses[g_idx]
    k_g = u_g.sum(axis=1)
    tmpl = u_g[np.flatnonzero((k_g >= 30) & (k_g <= 33))[0]]
    u_cl = np.tile(tmpl, (n_cl, 1))
    for i in range(n_cl):
        flips = rng.choice(n_items, size=int(rng.integers(2, 5)), replace=False)
        u_cl[i, flips] = 1.0 - u_cl[i, flips]
    u_a2 = np.vstack([u_g, u_cl])[rng.permutation(n_cal)]
    out["A2_Tweaked_Clones_2_4bit"] = eval_pair(u_a2, np.ones_like(u_a2, dtype=bool), run_near=True)
    out["A2_Tweaked_Clones_2_4bit"]["genuine_bias_pts"] = round(
        float(ds_mt.scores[g_idx].mean() - pop_mean_mt), 1
    )
    a2 = out["A2_Tweaked_Clones_2_4bit"]
    print(
        f"  A2_Tweaked_Clones_2_4bit (exact_drop={a2['exact_dedup_dropped']}, near_drop={a2['near_dedup_dropped']}) | "
        f"Oracle ALL: M0_uw={a2['M0_unwarped']['oracle']['ALL_mae']:.1f} "
        f"M2={a2['M2_full']['oracle']['ALL_mae']:.1f} "
        f"M2_near={a2['M2_near_dedup']['oracle']['ALL_mae']:.1f}"
    )

    # A3: 15% partial-form abandoners (answer first 29 items genuinely, leave last 15 blank=0)
    rng = np.random.default_rng(303)
    g_idx = draw_biased_indices(
        ds_mt,
        pool_idx,
        n_genuine=n_cal,
        gamma_theta=sev_g,
        gamma_ses=sev_s,
        center_pct=sev_c,
        replace=False,
        seed=303,
    )
    u_a3 = ds_mt.responses[g_idx].copy()
    ab_rows = rng.choice(n_cal, size=int(round(0.15 * n_cal)), replace=False)
    u_a3[ab_rows, -15:] = 0.0
    out["A3_Partial_Abandon_Last15"] = eval_pair(u_a3, np.ones_like(u_a3, dtype=bool))
    out["A3_Partial_Abandon_Last15"]["genuine_bias_pts"] = round(
        float(ds_mt.scores[g_idx].mean() - pop_mean_mt), 1
    )
    a3 = out["A3_Partial_Abandon_Last15"]
    print(
        f"  A3_Partial_Abandon_Last15 | Blind ALL: M0_uw={a3['M0_unwarped']['blind']['ALL_mae']:.1f} "
        f"M2={a3['M2_full']['blind']['ALL_mae']:.1f} | "
        f"Oracle ALL: M0_uw={a3['M0_unwarped']['oracle']['ALL_mae']:.1f} "
        f"M2={a3['M2_full']['oracle']['ALL_mae']:.1f}"
    )

    # A4: 15% REAL Amarela (900) -> Azul (899) cross-booklet letter permutation
    rng = np.random.default_rng(304)
    off_amar = load_official_params(2021, "MT", 900, parsed_root=PARSED_ROOT)
    off_azul_full = load_official_params(2021, "MT", 899, parsed_root=PARSED_ROOT)
    azul_pos_by_item = {
        int(row["CO_ITEM"]): int(row["string_idx"]) for row in off_azul_full.iter_rows(named=True)
    }
    amar_to_azul_raw = np.array(
        [azul_pos_by_item[int(ci)] for ci in off_amar["CO_ITEM"].to_list()], dtype=np.int64
    )
    mt_parquet = sorted((PARSED_ROOT / "2021").glob("enem_2021_mt_*.parquet"))[0]
    raw_df = pl.read_parquet(mt_parquet).filter(pl.col("NU_NOTA") > 0.0)
    gab_str = ds_mt.gabarito
    raw_df = raw_df.filter(
        (pl.col("TX_GABARITO") == gab_str)
        & (pl.col("TX_RESPOSTAS").str.len_bytes() == len(gab_str))
    )
    raw_resps = raw_df["TX_RESPOSTAS"].to_list()
    gab_bytes = np.frombuffer(gab_str.encode("ascii"), dtype=np.uint8)
    active_raw_idx = ds_mt.valid_item_indices

    n_wrong = int(round(0.15 * n_cal))
    g_idx = draw_biased_indices(
        ds_mt,
        pool_idx,
        n_genuine=n_cal,
        gamma_theta=sev_g,
        gamma_ses=sev_s,
        center_pct=sev_c,
        replace=False,
        seed=304,
    )
    u_a4 = ds_mt.responses[g_idx].copy()
    wrong_pos = rng.choice(n_cal, size=n_wrong, replace=False)
    for pos in wrong_pos:
        src_i = int(g_idx[pos])
        letters_azul = np.frombuffer(raw_resps[src_i].encode("ascii"), dtype=np.uint8)
        letters_as_amarela = letters_azul[amar_to_azul_raw]
        graded_wrong = (letters_as_amarela[active_raw_idx] == gab_bytes[active_raw_idx]).astype(
            np.float64
        )
        u_a4[pos] = graded_wrong
    out["A4_Real_Amarela_In_Azul_15"] = eval_pair(u_a4, np.ones_like(u_a4, dtype=bool))
    out["A4_Real_Amarela_In_Azul_15"]["genuine_bias_pts"] = round(
        float(ds_mt.scores[g_idx].mean() - pop_mean_mt), 1
    )
    out["A4_Real_Amarela_In_Azul_15"]["wrong_booklet_mean_hit_rate"] = round(
        float(u_a4[wrong_pos].mean()), 4
    )
    a4 = out["A4_Real_Amarela_In_Azul_15"]
    print(
        f"  A4_Real_Amarela_In_Azul_15 (hit={a4['wrong_booklet_mean_hit_rate']:.3f}) | "
        f"Blind ALL: M0_uw={a4['M0_unwarped']['blind']['ALL_mae']:.1f} "
        f"M2={a4['M2_full']['blind']['ALL_mae']:.1f} | "
        f"Oracle ALL: M0_uw={a4['M0_unwarped']['oracle']['ALL_mae']:.1f} "
        f"M2={a4['M2_full']['oracle']['ALL_mae']:.1f}"
    )

    # A5: 2 wrong Sunday-night provisional cursinho keys (popular distractor replaces official key)
    g_idx = draw_biased_indices(
        ds_mt,
        pool_idx,
        n_genuine=n_cal,
        gamma_theta=sev_g,
        gamma_ses=sev_s,
        center_pct=sev_c,
        replace=False,
        seed=305,
    )
    u_a5 = ds_mt.responses[g_idx].copy()
    hard_items = np.argsort(off_b)[-15:-5]
    wrong_key_cols = [int(hard_items[2]), int(hard_items[7])]
    sub_letters = np.vstack(
        [np.frombuffer(raw_resps[int(i)].encode("ascii"), dtype=np.uint8) for i in g_idx]
    )
    for col in wrong_key_cols:
        raw_j = int(active_raw_idx[col])
        true_key = gab_bytes[raw_j]
        best_alt, best_cnt = None, -1
        for alt in b"ABCDE":
            if alt == true_key:
                continue
            cnt = int((sub_letters[:, raw_j] == alt).sum())
            if cnt > best_cnt:
                best_cnt, best_alt = cnt, alt
        u_a5[:, col] = (sub_letters[:, raw_j] == best_alt).astype(np.float64)
    out["A5_Wrong_Provisional_Key_2"] = eval_pair(u_a5, np.ones_like(u_a5, dtype=bool))
    out["A5_Wrong_Provisional_Key_2"]["genuine_bias_pts"] = round(
        float(ds_mt.scores[g_idx].mean() - pop_mean_mt), 1
    )
    out["A5_Wrong_Provisional_Key_2"]["corrupted_item_cols"] = wrong_key_cols
    a5 = out["A5_Wrong_Provisional_Key_2"]
    print(
        f"  A5_Wrong_Provisional_Key_2 | Blind ALL: M0_uw={a5['M0_unwarped']['blind']['ALL_mae']:.1f} "
        f"M2={a5['M2_full']['blind']['ALL_mae']:.1f} | "
        f"Oracle ALL: M0_uw={a5['M0_unwarped']['oracle']['ALL_mae']:.1f} "
        f"M2={a5['M2_full']['oracle']['ALL_mae']:.1f}"
    )

    return out


def run_part4_honest_ci_coverage_2021_mt(
    ds_mt: AreaDataset,
    off_mt: pl.DataFrame,
    pool_idx: np.ndarray,
    u_test: np.ndarray,
    m_test: np.ndarray,
    y_test: np.ndarray,
    ref_2020: dict[str, float],
    ref_2021: dict[str, float],
) -> dict:
    """Part 4: True 95% CI coverage audit via WITH-REPLACEMENT resampling (M=20, t_19=2.093)."""
    print("\n=== PART 4: Honest 95% CI Coverage Audit (With-Replacement, M=20, 2021 MT) ===")
    off_b = off_mt["NU_PARAM_B"].to_numpy().astype(np.float64)
    prior_m2 = make_m2_prior(ref_2020["c_mean"])

    # Use a 5,000-student fixed evaluation subset for per-student coverage auditing
    u_ev, m_ev, y_ev = u_test[:5000], m_test[:5000], y_test[:5000]
    m_draws = 20
    t_crit = float(student_t.ppf(0.975, df=m_draws - 1))  # 2.0930
    n_grid = [1000, 2000, 5000, 10000]

    # Cross-year MT drift SD budget (~0.20 logit / ~25 pt typical inter-year scale/location drift)
    drift_sd_b = 0.20
    drift_sd_score = 25.0

    scenarios = {
        "S1_Mod_10pct": (1.5, 0.3, 65.0, 0.10),
        "S2_Sev_15pct": (3.5, 0.6, 90.0, 0.15),
        "S3_Sev_Clean": (3.5, 0.6, 90.0, 0.00),
    }

    out: dict = {"m_draws": m_draws, "t_crit_df19": round(t_crit, 4), "scenarios": {}}

    for s_idx, (s_name, (g_th, g_ses, c_pct, p_rate)) in enumerate(scenarios.items()):
        out["scenarios"][s_name] = {}
        for n_idx, n_s in enumerate(n_grid):
            b_blind_draws = np.empty((m_draws, len(off_b)), dtype=np.float64)
            b_oracle_draws = np.empty((m_draws, len(off_b)), dtype=np.float64)
            fisher_se_b_draws = np.empty((m_draws, len(off_b)), dtype=np.float64)
            score_blind_draws = np.empty((m_draws, len(y_ev)), dtype=np.float64)
            score_oracle_draws = np.empty((m_draws, len(y_ev)), dtype=np.float64)
            all_mae_blind = []
            all_mae_oracle = []
            top_mae_blind = []
            top_mae_oracle = []

            for d in range(m_draws):
                # Deterministic cross-process seed (no PYTHONHASHSEED dependence)
                seed = 5000 + s_idx * 10_000 + n_idx * 1_000 + d * 10
                n_pois = int(round(n_s * p_rate))
                # WITH-REPLACEMENT resampling fixes finite-population overlap bias!
                g_idx = draw_biased_indices(
                    ds_mt,
                    pool_idx,
                    n_genuine=n_s - n_pois,
                    gamma_theta=g_th,
                    gamma_ses=g_ses,
                    center_pct=c_pct,
                    replace=True,
                    seed=seed,
                )
                u_c, m_c, _ = inject_standard_poison(
                    ds_mt.responses[g_idx],
                    ds_mt.observed_mask[g_idx],
                    n_poison=n_pois,
                    mix=(0.40, 0.35, 0.25),
                    seed=seed + 1,
                )
                u_d, m_d, _ = dedup_cap_responses(u_c, m_c, max_copies=5, seed=seed + 2)
                rob = fit_3pl_mml_robust(
                    u_d,
                    m_d,
                    n_quad=INEP_N_QUAD,
                    quad_range=INEP_QUAD_RANGE,
                    prior=prior_m2,
                    max_iter=65,
                    tol=4e-4,
                    p_perf=0.975,
                    split_half_lz_cutoff=-2.2,
                )
                a_log = rob.model.a * DEFAULT_D
                a_bl, b_bl, _, sig_hi_bl = piecewise_unwarp_params(
                    a_log,
                    rob.model.b,
                    ref_b_q08=ref_2020["q08"],
                    ref_b_q40=ref_2020["q40"],
                    ref_b_q50=ref_2020["q50"],
                    ref_b_q85=ref_2020["q85"],
                )
                a_or, b_or, _, _ = piecewise_unwarp_params(
                    a_log,
                    rob.model.b,
                    ref_b_q08=ref_2021["q08"],
                    ref_b_q40=ref_2021["q40"],
                    ref_b_q50=ref_2021["q50"],
                    ref_b_q85=ref_2021["q85"],
                )
                b_blind_draws[d] = b_bl
                b_oracle_draws[d] = b_or
                # Exact per-item local Jacobian phi'(b_j) = a_log / a_bl
                local_slope_bl = a_log / np.maximum(a_bl, 1e-8)
                fisher_se_b_draws[d] = rob.se_b * local_slope_bl

                pr_bl, _ = score_on_inep_scale("MT", a_bl, b_bl, rob.model.c, u_ev, m_ev)
                pr_or, _ = score_on_inep_scale("MT", a_or, b_or, rob.model.c, u_ev, m_ev)
                score_blind_draws[d] = pr_bl
                score_oracle_draws[d] = pr_or
                all_mae_blind.append(float(np.abs(pr_bl - y_ev).mean()))
                all_mae_oracle.append(float(np.abs(pr_or - y_ev).mean()))
                top_mae_blind.append(float(np.abs(pr_bl[y_ev >= 850] - y_ev[y_ev >= 850]).mean()))
                top_mae_oracle.append(float(np.abs(pr_or[y_ev >= 850] - y_ev[y_ev >= 850]).mean()))

            # Compute sampling SD, systematic bias, total RMSE, and TRUE 95% coverage!
            def summarize_draws(b_draws: np.ndarray, sc_draws: np.ndarray) -> dict[str, float]:
                b_sd = b_draws.std(axis=0, ddof=1)
                b_bias = b_draws.mean(axis=0) - off_b
                b_rmse = np.sqrt(np.mean((b_draws - off_b[None, :]) ** 2, axis=0))
                # True coverage of sampling-only CI [b_hat - t*sd, b_hat + t*sd] averaged over draws & items
                hw_b_samp = t_crit * b_sd[None, :]
                cov_b_samp = float(np.mean(np.abs(b_draws - off_b[None, :]) <= hw_b_samp))
                hw_b_tot = 1.96 * np.sqrt(b_sd**2 + drift_sd_b**2)[None, :]
                cov_b_tot = float(np.mean(np.abs(b_draws - off_b[None, :]) <= hw_b_tot))

                sc_sd = sc_draws.std(axis=0, ddof=1)
                sc_bias = sc_draws.mean(axis=0) - y_ev
                sc_rmse = np.sqrt(np.mean((sc_draws - y_ev[None, :]) ** 2, axis=0))
                hw_sc_samp = t_crit * sc_sd[None, :]
                cov_sc_samp = float(np.mean(np.abs(sc_draws - y_ev[None, :]) <= hw_sc_samp))
                hw_sc_tot = 1.96 * np.sqrt(sc_sd**2 + drift_sd_score**2)[None, :]
                cov_sc_tot = float(np.mean(np.abs(sc_draws - y_ev[None, :]) <= hw_sc_tot))

                top = y_ev >= 850
                cov_top_samp = float(
                    np.mean(np.abs(sc_draws[:, top] - y_ev[None, top]) <= hw_sc_samp[:, top])
                )
                cov_top_tot = float(
                    np.mean(np.abs(sc_draws[:, top] - y_ev[None, top]) <= hw_sc_tot[:, top])
                )
                hard_b = off_b >= float(np.quantile(off_b, 0.75))
                easy_b = off_b <= float(np.quantile(off_b, 0.25))
                return {
                    "b_samp_sd_med": round(float(np.median(b_sd)), 4),
                    "b_samp_ci95_hw_med": round(float(t_crit * np.median(b_sd)), 4),
                    "b_samp_ci95_hard_hw": round(float(t_crit * np.median(b_sd[hard_b])), 4),
                    "b_samp_ci95_easy_hw": round(float(t_crit * np.median(b_sd[easy_b])), 4),
                    "b_abs_bias_med": round(float(np.median(np.abs(b_bias))), 4),
                    "b_total_rmse_med": round(float(np.median(b_rmse)), 4),
                    "b_true_cov95_samp_only_pct": round(100.0 * cov_b_samp, 1),
                    "b_true_cov95_with_drift_pct": round(100.0 * cov_b_tot, 1),
                    "score_samp_sd_med": round(float(np.median(sc_sd)), 2),
                    "score_samp_ci95_hw_med": round(float(t_crit * np.median(sc_sd)), 2),
                    "score_samp_ci95_850_hw": round(float(t_crit * np.median(sc_sd[top])), 2),
                    "score_abs_bias_med": round(float(np.median(np.abs(sc_bias))), 2),
                    "score_total_rmse_med": round(float(np.median(sc_rmse)), 2),
                    "score_true_cov95_samp_only_pct": round(100.0 * cov_sc_samp, 1),
                    "score_true_cov95_with_drift_pct": round(100.0 * cov_sc_tot, 1),
                    "score_850_cov95_samp_only_pct": round(100.0 * cov_top_samp, 1),
                    "score_850_cov95_with_drift_pct": round(100.0 * cov_top_tot, 1),
                }

            fisher_med = float(np.median(fisher_se_b_draws.mean(axis=0)))
            bl_sum = summarize_draws(b_blind_draws, score_blind_draws)
            or_sum = summarize_draws(b_oracle_draws, score_oracle_draws)
            ratio_samp_to_fisher = round(bl_sum["b_samp_sd_med"] / max(fisher_med, 1e-6), 2)

            out["scenarios"][s_name][str(n_s)] = {
                "all_mae_blind_mean": round(float(np.mean(all_mae_blind)), 2),
                "all_mae_oracle_mean": round(float(np.mean(all_mae_oracle)), 2),
                "top850_mae_blind_mean": round(float(np.mean(top_mae_blind)), 2),
                "top850_mae_oracle_mean": round(float(np.mean(top_mae_oracle)), 2),
                "fisher_complete_data_se_b_med": round(fisher_med, 4),
                "empirical_to_fisher_se_ratio": ratio_samp_to_fisher,
                "blind": bl_sum,
                "oracle": or_sum,
            }
            print(
                f"  {s_name:12s} N={n_s:5d} | Blind ALL={np.mean(all_mae_blind):4.1f} (Or={np.mean(all_mae_oracle):4.1f}) | "
                f"b_CI95=±{bl_sum['b_samp_ci95_hw_med']:.3f} (cov_samp={bl_sum['b_true_cov95_samp_only_pct']:4.1f}%, +drift={bl_sum['b_true_cov95_with_drift_pct']:4.1f}%) | "
                f"sc_CI95=±{bl_sum['score_samp_ci95_hw_med']:4.1f}pt (cov_samp={bl_sum['score_true_cov95_samp_only_pct']:4.1f}%, +drift={bl_sum['score_true_cov95_with_drift_pct']:4.1f}%) | "
                f"SD/Fisher={ratio_samp_to_fisher:.2f}x"
            )

    return out


def run_part5_all_4_areas_and_lc_stress(refs_2020: dict[str, dict[str, float]]) -> dict:
    """Part 5: All 4 areas on 2021 (exact 2020 NU_PARAM_B prior vs Oracle) + LC 90/10 N=2k test."""
    print("\n=== PART 5: All 4 Areas on 2021 (Exact 2020 Prior vs Oracle) + LC 90/10 Stress ===")
    prior_m0 = PriorConfig.bilog_default()
    out: dict = {"areas": {}, "lc_90_10_imbalance_n2k": {}}

    for area in AREAS:
        ds, off, _, _ = load_active_year_area(2021, area)
        off_a = off["NU_PARAM_A"].to_numpy().astype(np.float64)
        off_b = off["NU_PARAM_B"].to_numpy().astype(np.float64)
        off_c = off["NU_PARAM_C"].to_numpy().astype(np.float64)
        ref_2021 = get_official_ref_quantiles(off)
        ref_2020 = refs_2020[area]
        prior_m2 = make_m2_prior(ref_2020["c_mean"])

        rng = np.random.default_rng(700 + AREAS.index(area))
        perm = rng.permutation(len(ds.scores))
        test_idx = perm[:N_TEST]
        pool_idx = perm[N_TEST:]
        u_test, m_test, y_test = (
            ds.responses[test_idx],
            ds.observed_mask[test_idx],
            ds.scores[test_idx],
        )

        out["areas"][area] = {}
        area_scens = [
            ("S0_SRS", 0.0, 0.0, 50.0, 0.0),
            ("S1_Mod_10pct", 1.5, 0.3, 65.0, 0.10),
            ("S2_Sev_15pct", 3.5, 0.6, 90.0, 0.15),
        ]
        for s_name, g_th, g_ses, c_pct, p_rate in area_scens:
            n_cal = 10_000
            n_pois = int(round(n_cal * p_rate))
            g_idx = draw_biased_indices(
                ds,
                pool_idx,
                n_genuine=n_cal - n_pois,
                gamma_theta=g_th,
                gamma_ses=g_ses,
                center_pct=c_pct,
                replace=False,
                seed=800
                + AREAS.index(area) * 10
                + area_scens.index((s_name, g_th, g_ses, c_pct, p_rate)),
            )
            bias_pts = round(float(ds.scores[g_idx].mean() - ds.scores.mean()), 1)
            u_c, m_c, _ = inject_standard_poison(
                ds.responses[g_idx],
                ds.observed_mask[g_idx],
                n_poison=n_pois,
                mix=(0.40, 0.35, 0.25),
                seed=900,
            )
            # Fair baseline: M0_unwarped
            m0 = fit_3pl_mml(
                u_c,
                m_c,
                n_quad=INEP_N_QUAD,
                quad_range=INEP_QUAD_RANGE,
                prior=prior_m0,
                max_iter=MAX_ITER,
                tol=TOL,
            )
            r_m0 = align_and_eval_both(
                area,
                m0.a,
                m0.b,
                m0.c,
                ref_2020,
                ref_2021,
                "unwarped",
                off_a,
                off_b,
                off_c,
                u_test,
                m_test,
                y_test,
            )
            # M2_full
            u_d, m_d, _ = dedup_cap_responses(u_c, m_c, max_copies=5, seed=42)
            rob = fit_3pl_mml_robust(
                u_d,
                m_d,
                n_quad=INEP_N_QUAD,
                quad_range=INEP_QUAD_RANGE,
                prior=prior_m2,
                max_iter=MAX_ITER,
                tol=TOL,
                p_perf=0.975,
                split_half_lz_cutoff=-2.2,
            )
            r_m2 = align_and_eval_both(
                area,
                rob.model.a,
                rob.model.b,
                rob.model.c,
                ref_2020,
                ref_2021,
                "unwarped",
                off_a,
                off_b,
                off_c,
                u_test,
                m_test,
                y_test,
            )
            out["areas"][area][s_name] = {
                "genuine_bias_pts": bias_pts,
                "M0_unwarped": r_m0,
                "M2_full": r_m2,
            }
            print(
                f"  2021 {area} {s_name:12s} (bias={bias_pts:+6.1f}pt) | "
                f"Blind ALL: M0_uw={r_m0['blind']['ALL_mae']:4.1f} M2={r_m2['blind']['ALL_mae']:4.1f} "
                f"(Top1% M2={r_m2['blind']['Top1pct_mae']:4.1f}) | "
                f"Oracle ALL: M0_uw={r_m0['oracle']['ALL_mae']:4.1f} M2={r_m2['oracle']['ALL_mae']:4.1f} "
                f"(Top1% M2={r_m2['oracle']['Top1pct_mae']:4.1f})"
            )

        # LC 90/10 EN/ES severe imbalance at N=2,000
        if area == "LC":
            tp_pool = ds.metadata["TP_LINGUA"].to_numpy()[pool_idx]
            en_pool = pool_idx[tp_pool == 0]
            es_pool = pool_idx[tp_pool == 1]
            g_en = draw_biased_indices(
                ds,
                en_pool,
                n_genuine=1530,
                gamma_theta=2.2,
                gamma_ses=0.5,
                center_pct=80.0,
                replace=False,
                seed=991,
            )  # 90% of 1700 genuine
            g_es = draw_biased_indices(
                ds,
                es_pool,
                n_genuine=170,
                gamma_theta=2.2,
                gamma_ses=0.5,
                center_pct=80.0,
                replace=False,
                seed=992,
            )  # 10% of 1700 genuine
            g_both = np.concatenate([g_en, g_es])
            u_c, m_c, _ = inject_standard_poison(
                ds.responses[g_both],
                ds.observed_mask[g_both],
                n_poison=300,
                mix=(0.40, 0.35, 0.25),
                seed=993,
            )
            u_d, m_d, _ = dedup_cap_responses(u_c, m_c, max_copies=5, seed=42)
            rob = fit_3pl_mml_robust(
                u_d,
                m_d,
                n_quad=INEP_N_QUAD,
                quad_range=INEP_QUAD_RANGE,
                prior=prior_m2,
                max_iter=MAX_ITER,
                tol=TOL,
                p_perf=0.975,
                split_half_lz_cutoff=-2.2,
            )
            a_bl, b_bl, _, _ = piecewise_unwarp_params(
                rob.model.a * DEFAULT_D,
                rob.model.b,
                ref_b_q08=ref_2020["q08"],
                ref_b_q40=ref_2020["q40"],
                ref_b_q50=ref_2020["q50"],
                ref_b_q85=ref_2020["q85"],
            )
            a_or, b_or, _, _ = piecewise_unwarp_params(
                rob.model.a * DEFAULT_D,
                rob.model.b,
                ref_b_q08=ref_2021["q08"],
                ref_b_q40=ref_2021["q40"],
                ref_b_q50=ref_2021["q50"],
                ref_b_q85=ref_2021["q85"],
            )
            str_idxs = ds.valid_item_indices
            en_cols = str_idxs < 5
            es_cols = (str_idxs >= 5) & (str_idxs < 10)
            cm_cols = str_idxs >= 10
            tp_test = ds.metadata["TP_LINGUA"].to_numpy()[test_idx]

            for tag, a_al, b_al in (("blind", a_bl, b_bl), ("oracle", a_or, b_or)):
                pred, _ = score_on_inep_scale("LC", a_al, b_al, rob.model.c, u_test, m_test)
                err = np.abs(pred - y_test)
                out["lc_90_10_imbalance_n2k"][tag] = {
                    "b_mae_en_5items": round(
                        float(np.mean(np.abs(b_al[en_cols] - off_b[en_cols]))), 4
                    ),
                    "b_mae_es_5items": round(
                        float(np.mean(np.abs(b_al[es_cols] - off_b[es_cols]))), 4
                    ),
                    "b_mae_common": round(
                        float(np.mean(np.abs(b_al[cm_cols] - off_b[cm_cols]))), 4
                    ),
                    "score_mae_en_students": round(float(err[tp_test == 0].mean()), 2),
                    "score_mae_es_students": round(float(err[tp_test == 1].mean()), 2),
                    "score_mae_all": round(float(err.mean()), 2),
                }
            print(
                f"  2021 LC 90/10 EN/ES N=2k (170 ES genuine) | "
                f"Oracle b_MAE: EN={out['lc_90_10_imbalance_n2k']['oracle']['b_mae_en_5items']:.3f}, "
                f"ES={out['lc_90_10_imbalance_n2k']['oracle']['b_mae_es_5items']:.3f}, "
                f"Common={out['lc_90_10_imbalance_n2k']['oracle']['b_mae_common']:.3f} | "
                f"Score MAE: EN={out['lc_90_10_imbalance_n2k']['oracle']['score_mae_en_students']:.1f}, "
                f"ES={out['lc_90_10_imbalance_n2k']['oracle']['score_mae_es_students']:.1f}"
            )

    return out


def make_plots(part2: dict, part3: dict, part4: dict, part5: dict) -> None:
    """Generate clean publication-quality figures for the rewritten technical report."""
    # Figure 1: Fair 4-Way Component Ablation on 2021 MT (Oracle & Blind)
    scens = [
        "S0_SRS",
        "P0_Clean_Bias",
        "P1_Mixed_15",
        "P2_FakePerf_15",
        "P3_Spam_20",
        "P4_WrongBook_15",
        "P5_Wishful_15",
        "P6_Bimodal",
        "P7_HardCliff",
        "P8_ViralClone_10",
    ]
    labels = [
        "S0\nSRS",
        "P0\nBias",
        "P1\nMix15",
        "P2\nPerf15",
        "P3\nSpam20",
        "P4\nBook15",
        "P5\nWish15",
        "P6\nBimod",
        "P7\nCliff",
        "P8\nClone10",
    ]
    x = np.arange(len(scens))
    w = 0.20

    fig, axes = plt.subplots(1, 2, figsize=(15, 5.2), sharey=True)
    for ax, mode, title in [
        (axes[0], "oracle", "ENEM 2021 MT — Oracle Scale (Isolates Parameter & Unwarp Quality)"),
        (axes[1], "blind", "ENEM 2021 MT — Blind Scale (2020 Official Prior, Includes Year Drift)"),
    ]:
        y_lin = [part2[s]["M0_linear"][mode]["ALL_mae"] for s in scens]
        y_uw = [part2[s]["M0_unwarped"][mode]["ALL_mae"] for s in scens]
        y_ded = [part2[s]["M0_dedup_unwarped"][mode]["ALL_mae"] for s in scens]
        y_m2 = [part2[s]["M2_full"][mode]["ALL_mae"] for s in scens]

        ax.bar(x - 1.5 * w, y_lin, w, label="M0 (Linear)", color="#9e9e9e")
        ax.bar(x - 0.5 * w, y_uw, w, label="M0 + Unwarp (Fair Baseline)", color="#e07a5f")
        ax.bar(x + 0.5 * w, y_ded, w, label="M0 + Dedup + Prior + Unwarp", color="#f2cc8f")
        ax.bar(x + 1.5 * w, y_m2, w, label="M2 Full (Dedup+Mix+lz+Unwarp)", color="#2a9d8f")
        ax.set_xticks(x)
        ax.set_xticklabels(labels, fontsize=8.5)
        ax.set_title(title, fontsize=10.5, fontweight="bold")
        ax.set_ylabel("Held-Out ALL MAE (ENEM pts)")
        ax.grid(axis="y", alpha=0.3)
        ax.legend(fontsize=8)
    plt.tight_layout()
    plt.savefig(OUT_DIR / "fig1_2021_mt_fair_ablation.png", dpi=150)
    plt.close()

    # Figure 2: Honest Small-N Convergence & True 95% Coverage (2021 MT, With-Replacement)
    n_grid = [1000, 2000, 5000, 10000]
    fig, axes = plt.subplots(1, 3, figsize=(15, 4.6))
    colors = {"S1_Mod_10pct": "#264653", "S2_Sev_15pct": "#e76f51", "S3_Sev_Clean": "#2a9d8f"}
    pretty = {
        "S1_Mod_10pct": "S1: Mod Bias + 10% Poison",
        "S2_Sev_15pct": "S2: Sev Bias + 15% Poison",
        "S3_Sev_Clean": "S3: Sev Bias (Clean)",
    }

    for s_name in ("S1_Mod_10pct", "S2_Sev_15pct", "S3_Sev_Clean"):
        d_s = part4["scenarios"][s_name]
        # Panel A: Blind vs Oracle ALL MAE
        axes[0].plot(
            n_grid,
            [d_s[str(n)]["all_mae_oracle_mean"] for n in n_grid],
            marker="o",
            color=colors[s_name],
            label=f"{pretty[s_name]} (Oracle)",
        )
        axes[0].plot(
            n_grid,
            [d_s[str(n)]["all_mae_blind_mean"] for n in n_grid],
            marker="s",
            ls="--",
            color=colors[s_name],
            alpha=0.7,
        )
        # Panel B: Sampling 95% CI Half-Width vs Total RMSE (b)
        axes[1].plot(
            n_grid,
            [d_s[str(n)]["blind"]["b_samp_ci95_hw_med"] for n in n_grid],
            marker="o",
            color=colors[s_name],
            label=pretty[s_name],
        )
        # Panel C: True 95% Coverage of Student Score (Sampling-only vs +Drift)
        axes[2].plot(
            n_grid,
            [d_s[str(n)]["blind"]["score_true_cov95_samp_only_pct"] for n in n_grid],
            marker="o",
            ls="--",
            color=colors[s_name],
            alpha=0.7,
        )
        axes[2].plot(
            n_grid,
            [d_s[str(n)]["blind"]["score_true_cov95_with_drift_pct"] for n in n_grid],
            marker="s",
            color=colors[s_name],
            label=f"{pretty[s_name]} (+Drift)",
        )

    for ax in axes:
        ax.set_xscale("log")
        ax.set_xticks(n_grid)
        ax.set_xticklabels(["1k", "2k", "5k", "10k"])
        ax.set_xlabel("Sample Size N (with-replacement, M=20)")
        ax.grid(alpha=0.3)

    axes[0].set_title(
        "2021 MT Score MAE (Solid=Oracle, Dash=Blind)", fontsize=10, fontweight="bold"
    )
    axes[0].set_ylabel("ALL MAE (ENEM pts)")
    axes[0].legend(fontsize=7.5)

    axes[1].set_title("Item Difficulty Sampling 95% CI Half-Width", fontsize=10, fontweight="bold")
    axes[1].set_ylabel("Median ±95% Sampling Half-Width (logits)")
    axes[1].legend(fontsize=7.5)

    axes[2].axhline(95.0, color="black", ls=":", lw=1.2, label="Nominal 95%")
    axes[2].set_title(
        "True 95% Score Coverage (Dash=Samp Only, Solid=+Drift)", fontsize=10, fontweight="bold"
    )
    axes[2].set_ylabel("Empirical Coverage (%)")
    axes[2].set_ylim(0, 102)
    axes[2].legend(fontsize=7.5)

    plt.tight_layout()
    plt.savefig(OUT_DIR / "fig2_2021_mt_small_n_coverage.png", dpi=150)
    plt.close()

    # Figure 3: All 4 Areas on 2021 (Exact 2020 Official Prior vs Oracle, S2 Severe + 15% Poison)
    fig, axes = plt.subplots(1, 2, figsize=(13, 4.6), sharey=True)
    xa = np.arange(len(AREAS))
    wa = 0.28
    for ax, mode, title in [
        (axes[0], "oracle", "All 4 Areas (2021 S2 Severe+15% Poison) — Oracle Scale"),
        (axes[1], "blind", "All 4 Areas (2021 S2 Severe+15% Poison) — Blind (Exact 2020 Prior)"),
    ]:
        m0_all = [part5["areas"][a]["S2_Sev_15pct"]["M0_unwarped"][mode]["ALL_mae"] for a in AREAS]
        m2_all = [part5["areas"][a]["S2_Sev_15pct"]["M2_full"][mode]["ALL_mae"] for a in AREAS]
        m2_top = [part5["areas"][a]["S2_Sev_15pct"]["M2_full"][mode]["Top1pct_mae"] for a in AREAS]
        ax.bar(xa - wa, m0_all, wa, label="M0 + Unwarp (ALL)", color="#e07a5f")
        ax.bar(xa, m2_all, wa, label="M2 Full (ALL)", color="#2a9d8f")
        ax.bar(xa + wa, m2_top, wa, label="M2 Full (Top-1%)", color="#264653")
        ax.set_xticks(xa)
        ax.set_xticklabels(AREAS)
        ax.set_title(title, fontsize=10, fontweight="bold")
        ax.set_ylabel("Held-Out MAE (ENEM pts)")
        ax.grid(axis="y", alpha=0.3)
        ax.legend(fontsize=8.5)
    plt.tight_layout()
    plt.savefig(OUT_DIR / "fig3_2021_all_4_areas.png", dpi=150)
    plt.close()


def main() -> None:
    t0 = time.perf_counter()
    part1, refs_2020 = run_part1_exact_scoring_and_lc_audit()

    # Load 2021 MT once and split into disjoint held-out test (20k) and calibration pool
    ds_mt, off_mt, _, _ = load_active_year_area(2021, "MT")
    ref_2021_mt = get_official_ref_quantiles(off_mt)
    rng = np.random.default_rng(2021)
    perm = rng.permutation(len(ds_mt.scores))
    test_idx = perm[:N_TEST]
    pool_idx = perm[N_TEST:]
    u_test = ds_mt.responses[test_idx]
    m_test = ds_mt.observed_mask[test_idx]
    y_test = ds_mt.scores[test_idx]

    part2 = run_part2_fair_ablation_2021_mt(
        ds_mt, off_mt, pool_idx, u_test, m_test, y_test, refs_2020["MT"], ref_2021_mt
    )
    part3 = run_part3_adaptive_adversaries_2021_mt(
        ds_mt, off_mt, pool_idx, u_test, m_test, y_test, refs_2020["MT"], ref_2021_mt
    )
    part4 = run_part4_honest_ci_coverage_2021_mt(
        ds_mt, off_mt, pool_idx, u_test, m_test, y_test, refs_2020["MT"], ref_2021_mt
    )
    part5 = run_part5_all_4_areas_and_lc_stress(refs_2020)

    make_plots(part2, part3, part4, part5)

    elapsed = round(time.perf_counter() - t0, 1)
    payload = {
        "elapsed_seconds": elapsed,
        "part1_exact_and_lc": part1,
        "part2_fair_ablation_2021_mt": part2,
        "part3_adaptive_adversaries_2021_mt": part3,
        "part4_ci_coverage_2021_mt": part4,
        "part5_all_4_areas_2021": part5,
    }
    (OUT_DIR / "metrics.json").write_text(json.dumps(payload, indent=2), encoding="utf-8")
    print(f"\nDone in {elapsed:.1f}s! Saved metrics & figures to {OUT_DIR}/")


if __name__ == "__main__":
    main()
