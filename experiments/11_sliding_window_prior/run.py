"""Experiment 11: 3-year sliding-window prior bank (using score-inverted pre-2020 weights).

Tests whether anchoring M2's blind scale to a 3-year sliding window of prior editions
(combining exact official 2020+ NU_PARAM_B/C with score-inverted pre-2020 item weights for
2014/2015/2017) outperforms single-year anchoring — including under realistic 2-year INEP
publication delays (Lag-2+, using ZERO t-1 data!).

Evaluated across ALL 4 areas on TWO out-of-time target years (ENEM 2020 and ENEM 2021):
  - Part 1: Validate recover_params_from_official_scores on 2020 (all 4 areas), then recover
            2014, 2015, and 2017 item parameters and log the 5-edition item-bank trajectory.
  - Part 2: Out-of-time ENEM 2021 (all 4 areas x S0/S1/S2 + MT P0-P8) comparing:
              * Single_2020 (1-year lag-1)
              * Window_3yr_Lag1 ({2015_rec, 2017_rec, 2020_off})
              * Single_2017_Lag2 (1-year lag-2+, zero 2020)
              * Window_3yr_Lag2 ({2014_rec, 2015_rec, 2017_rec}, realistic lag-2+, zero 2020)
              * Oracle (unreachable diagnostic ceiling, true 2021)
  - Part 3: Out-of-time ENEM 2020 (all 4 areas x S2_Sev_15pct) comparing Single_2017 vs.
            Window_3yr ({2014_rec, 2015_rec, 2017_rec}) vs. Oracle (true 2020).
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
from enemona.irt import DEFAULT_D, PriorConfig
from enemona.robust_irt import (
    INEP_2009_SCALE,
    INEP_N_QUAD,
    INEP_QUAD_RANGE,
    dedup_cap_responses,
    fit_3pl_mml_robust,
    piecewise_unwarp_params,
    recover_params_from_official_scores,
    score_on_inep_scale,
)

OUT_DIR = Path("experiments/11_sliding_window_prior")
OUT_DIR.mkdir(parents=True, exist_ok=True)
PARSED_ROOT = Path("parsed_data")

AREAS = ("MT", "CN", "CH", "LC")
N_TEST = 20_000
N_CAL = 10_000
MAX_ITER = 75
TOL = 3e-4


def quantiles_from_arrays(b: np.ndarray, c: np.ndarray) -> dict[str, float]:
    q08, q15, q40, q50, q85 = [float(x) for x in np.quantile(b, [0.08, 0.15, 0.40, 0.50, 0.85])]
    return {
        "q08": q08,
        "q15": q15,
        "q40": q40,
        "q50": q50,
        "q85": q85,
        "spread_15_85": q85 - q15,
        "c_mean": float(np.mean(c)),
    }


def average_refs(ref_list: list[dict[str, float]]) -> dict[str, float]:
    """Equal-weighted sliding-window average of yearly reference quantiles and c_mean."""
    keys = ("q08", "q15", "q40", "q50", "q85", "spread_15_85", "c_mean")
    return {k: float(np.mean([r[k] for r in ref_list])) for k in keys}


def make_m2_prior(c_mean: float) -> PriorConfig:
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
    seed: int,
) -> np.ndarray:
    rng = np.random.default_rng(seed)
    if gamma_theta == 0.0 and gamma_ses == 0.0:
        return pool_idx[rng.choice(len(pool_idx), size=n_genuine, replace=False)]
    scores_pool = ds.scores[pool_idx]
    z = (scores_pool - scores_pool.mean()) / max(scores_pool.std(), 1e-6)
    ses = np.zeros(len(pool_idx), dtype=np.float64)
    if gamma_ses != 0.0:
        if "TP_ESCOLA" in ds.metadata.columns:
            ses += (ds.metadata["TP_ESCOLA"].to_numpy()[pool_idx] == 3).astype(np.float64)
        if "Q006" in ds.metadata.columns:
            ses += np.isin(ds.metadata["Q006"].to_numpy()[pool_idx], list("JKLMNOPQ")).astype(
                np.float64
            )
    logits = gamma_theta * z + gamma_ses * ses
    w = np.maximum(expit(logits - np.percentile(logits, center_pct)), 1e-12)
    return pool_idx[rng.choice(len(pool_idx), size=n_genuine, replace=False, p=w / w.sum())]


def inject_poison(
    u_gen: np.ndarray,
    m_gen: np.ndarray,
    *,
    n_poison: int,
    mix: tuple[float, float, float],
    seed: int,
) -> tuple[np.ndarray, np.ndarray]:
    n_gen, n_items = u_gen.shape
    if n_poison == 0:
        return u_gen.copy(), m_gen.copy()
    rng = np.random.default_rng(seed)
    w_perf, w_rand, w_book = mix
    w_sum = w_perf + w_rand + w_book
    n_perf = min(n_poison, int(round(n_poison * w_perf / w_sum)))
    n_rand = min(n_poison - n_perf, int(round(n_poison * w_rand / w_sum)))
    n_book = n_poison - n_perf - n_rand

    m_pois = m_gen[rng.integers(0, n_gen, size=n_poison)].copy()
    u_pois = np.zeros((n_poison, n_items), dtype=np.float64)
    cur = 0
    for i in range(n_perf):
        obs_j = np.flatnonzero(m_pois[cur + i])
        u_pois[cur + i, obs_j] = 1.0
        if rng.random() >= 0.70:
            n_miss = int(rng.integers(1, 3))
            u_pois[cur + i, rng.choice(obs_j, size=min(n_miss, len(obs_j)), replace=False)] = 0.0
    cur += n_perf
    for i in range(n_rand):
        obs_j = np.flatnonzero(m_pois[cur + i])
        u_pois[cur + i, obs_j] = (rng.random(len(obs_j)) < rng.uniform(0.16, 0.25)).astype(
            np.float64
        )
    cur += n_rand
    for i, d_row in enumerate(rng.integers(0, n_gen, size=n_book)):
        obs_j = np.flatnonzero(m_gen[d_row])
        m_pois[cur + i] = m_gen[d_row]
        if i % 2 == 0:
            u_pois[cur + i, obs_j] = (rng.random(len(obs_j)) < 0.20).astype(np.float64)
        else:
            row = u_gen[d_row].copy()
            split = int(rng.integers(max(1, len(obs_j) // 3), (2 * len(obs_j)) // 3))
            row[obs_j[split:]] = (rng.random(len(obs_j) - split) < 0.20).astype(np.float64)
            u_pois[cur + i] = row

    u_all = np.vstack([u_gen, u_pois])
    m_all = np.vstack([m_gen, m_pois])
    order = rng.permutation(len(u_all))
    return u_all[order], m_all[order]


def eval_with_ref(
    area: str,
    a_raw_d17: np.ndarray,
    b_raw: np.ndarray,
    c_raw: np.ndarray,
    ref: dict[str, float],
    off_b: np.ndarray,
    u_test: np.ndarray,
    m_test: np.ndarray,
    y_test: np.ndarray,
) -> dict[str, float]:
    a_uw, b_uw, _, _ = piecewise_unwarp_params(
        a_raw_d17 * DEFAULT_D,
        b_raw,
        ref_b_q08=ref["q08"],
        ref_b_q40=ref["q40"],
        ref_b_q50=ref["q50"],
        ref_b_q85=ref["q85"],
    )
    pred, _ = score_on_inep_scale(area, a_uw, b_uw, c_raw, u_test, m_test)
    err = pred - y_test
    abs_err = np.abs(err)
    p99 = float(np.quantile(y_test, 0.99))
    res = {
        "b_mae": round(float(np.mean(np.abs(b_uw - off_b))), 4),
        "ALL_mae": round(float(abs_err.mean()), 2),
        "ALL_rmse": round(float(np.sqrt(np.mean(err**2))), 2),
        "ALL_bias": round(float(err.mean()), 2),
        "P95_err": round(float(np.quantile(abs_err, 0.95)), 2),
        "Top1pct_mae": round(float(abs_err[y_test >= p99].mean()), 2),
    }
    if area == "MT":
        res["<600_mae"] = round(float(abs_err[y_test < 600].mean()), 2)
        res["850+_mae"] = round(float(abs_err[y_test >= 850].mean()), 2)
    return res


def run_part1_recover_historical_banks() -> tuple[dict, dict[str, dict[int, dict[str, float]]]]:
    """Recover pre-2020 item weights via exact score-inversion + validate on 2020."""
    print("\n=== PART 1: Pre-2020 Score-Inversion Recovery (2014, 2015, 2017) & 2020 Validation ===")
    part1: dict = {"validation_2020_recovery": {}, "yearly_refs": {}}
    yearly_refs: dict[str, dict[int, dict[str, float]]] = {}

    for area in AREAS:
        yearly_refs[area] = {}
        part1["yearly_refs"][area] = {}

        # Validate score-inversion on 2020 against official NU_PARAM_A/B/C
        ds20_r = load_area(2020, area, parsed_root=PARSED_ROOT)
        ds20, off20 = filter_dataset_to_active_official_items(
            ds20_r, load_official_params(2020, area, ds20_r.co_prova, parsed_root=PARSED_ROOT)
        )
        ao20 = off20["NU_PARAM_A"].to_numpy().astype(np.float64)
        bo20 = off20["NU_PARAM_B"].to_numpy().astype(np.float64)
        co20 = off20["NU_PARAM_C"].to_numpy().astype(np.float64)
        rng = np.random.default_rng(42)
        idx20 = rng.choice(len(ds20.scores), size=30_000, replace=False)
        ah20, bh20, ch20, rmse20 = recover_params_from_official_scores(
            area, ds20.responses[idx20], ds20.scores[idx20], ds20.observed_mask[idx20]
        )
        ref20_off = quantiles_from_arrays(bo20, co20)
        ref20_rec = quantiles_from_arrays(bh20, ch20)
        sp_err_pct = (
            100.0
            * (ref20_rec["spread_15_85"] - ref20_off["spread_15_85"])
            / ref20_off["spread_15_85"]
        )
        part1["validation_2020_recovery"][area] = {
            "a_r": round(float(np.corrcoef(ah20, ao20)[0, 1]), 6),
            "b_r": round(float(np.corrcoef(bh20, bo20)[0, 1]), 5),
            "b_mae": round(float(np.mean(np.abs(bh20 - bo20))), 4),
            "c_r": round(float(np.corrcoef(ch20, co20)[0, 1]), 4),
            "c_mae": round(float(np.mean(np.abs(ch20 - co20))), 4),
            "score_rmse_pts": round(rmse20, 4),
            "spread_err_pct": round(sp_err_pct, 2),
            "q50_err_pts": round((ref20_rec["q50"] - ref20_off["q50"]) * INEP_2009_SCALE[area][0], 2),
        }
        print(
            f"  2020 {area} recovery check: a_r={part1['validation_2020_recovery'][area]['a_r']:.5f} "
            f"b_r={part1['validation_2020_recovery'][area]['b_r']:.4f} "
            f"c_mae={part1['validation_2020_recovery'][area]['c_mae']:.4f} "
            f"sp_err={sp_err_pct:+.2f}% score_RMSE={rmse20:.3f}pt"
        )

        # Recover 2014, 2015, 2017 via score-inversion
        for yr in (2014, 2015, 2017):
            ds_y = load_area(yr, area, parsed_root=PARSED_ROOT)
            rng_y = np.random.default_rng(100 + yr)
            idx_y = rng_y.choice(len(ds_y.scores), size=min(30_000, len(ds_y.scores)), replace=False)
            _, bh_y, ch_y, rmse_y = recover_params_from_official_scores(
                area, ds_y.responses[idx_y], ds_y.scores[idx_y], ds_y.observed_mask[idx_y]
            )
            ref_y = quantiles_from_arrays(bh_y, ch_y)
            yearly_refs[area][yr] = ref_y
            part1["yearly_refs"][area][str(yr)] = {
                **{k: round(v, 4) for k, v in ref_y.items()},
                "source": "score_inverted",
                "score_rmse_pts": round(rmse_y, 3),
            }

        # Exact official 2020 & 2021
        yearly_refs[area][2020] = ref20_off
        part1["yearly_refs"][area]["2020"] = {
            **{k: round(v, 4) for k, v in ref20_off.items()},
            "source": "official_inep",
        }
        ds21_r = load_area(2021, area, parsed_root=PARSED_ROOT)
        _, off21 = filter_dataset_to_active_official_items(
            ds21_r, load_official_params(2021, area, ds21_r.co_prova, parsed_root=PARSED_ROOT)
        )
        ref21_off = quantiles_from_arrays(
            off21["NU_PARAM_B"].to_numpy().astype(np.float64),
            off21["NU_PARAM_C"].to_numpy().astype(np.float64),
        )
        yearly_refs[area][2021] = ref21_off
        part1["yearly_refs"][area]["2021"] = {
            **{k: round(v, 4) for k, v in ref21_off.items()},
            "source": "official_inep",
        }
        print(
            f"  {area} Q50 / Spread trajectory: "
            + " | ".join(
                f"{yr}:{yearly_refs[area][yr]['q50']:+.2f}({yearly_refs[area][yr]['spread_15_85']:.2f})"
                for yr in (2014, 2015, 2017, 2020, 2021)
            )
        )

    return part1, yearly_refs


def run_part2_and_3_eval_sliding_windows(
    yearly_refs: dict[str, dict[int, dict[str, float]]],
) -> tuple[dict, dict]:
    """Compare single-year vs 3-year sliding window (Lag-1 & Lag-2+) on 2021 AND 2020."""
    print("\n=== PART 2: Out-of-Time ENEM 2021 — Single-Year vs 3-Year Sliding Window (Lag-1 & Lag-2+) ===")
    part2: dict = {"all_4_areas": {}, "mt_adversarial": {}}
    part3: dict = {"all_4_areas_2020": {}}

    for area in AREAS:
        ds21_r = load_area(2021, area, parsed_root=PARSED_ROOT)
        ds21, off21 = filter_dataset_to_active_official_items(
            ds21_r, load_official_params(2021, area, ds21_r.co_prova, parsed_root=PARSED_ROOT)
        )
        off_b21 = off21["NU_PARAM_B"].to_numpy().astype(np.float64)
        rng = np.random.default_rng(700 + AREAS.index(area))
        perm = rng.permutation(len(ds21.scores))
        te_idx, pool_idx = perm[:N_TEST], perm[N_TEST:]
        u_te, m_te, y_te = ds21.responses[te_idx], ds21.observed_mask[te_idx], ds21.scores[te_idx]

        refs_2021 = {
            "Single_2020_Lag1": yearly_refs[area][2020],
            "Window_3yr_Lag1": average_refs(
                [yearly_refs[area][2015], yearly_refs[area][2017], yearly_refs[area][2020]]
            ),
            "Single_2017_Lag2": yearly_refs[area][2017],
            "Window_3yr_Lag2": average_refs(
                [yearly_refs[area][2014], yearly_refs[area][2015], yearly_refs[area][2017]]
            ),
            "Oracle_2021": yearly_refs[area][2021],
        }

        part2["all_4_areas"][area] = {}
        scens = [
            ("S0_SRS", 0.0, 0.0, 50.0, 0.0),
            ("S1_Mod_10pct", 1.5, 0.3, 65.0, 0.10),
            ("S2_Sev_15pct", 3.5, 0.6, 90.0, 0.15),
        ]
        for s_i, (s_name, g_th, g_ses, c_pct, p_rate) in enumerate(scens):
            n_pois = int(round(N_CAL * p_rate))
            g_idx = draw_biased_indices(
                ds21,
                pool_idx,
                n_genuine=N_CAL - n_pois,
                gamma_theta=g_th,
                gamma_ses=g_ses,
                center_pct=c_pct,
                seed=800 + AREAS.index(area) * 10 + s_i,
            )
            u_c, m_c = inject_poison(
                ds21.responses[g_idx],
                ds21.observed_mask[g_idx],
                n_poison=n_pois,
                mix=(0.40, 0.35, 0.25),
                seed=900,
            )
            u_d, m_d, _ = dedup_cap_responses(u_c, m_c, max_copies=5, seed=42)
            # Fit M2 once per prior c_mean (lag1 vs lag2 c_mean differ by <0.005, still keep strictly leak-free!)
            res_s: dict = {
                "genuine_bias_pts": round(float(ds21.scores[g_idx].mean() - ds21.scores.mean()), 1)
            }
            for r_name, r_dict in refs_2021.items():
                # Strictly leak-free c_mean (Oracle uses 2020 c_mean for EM, only Oracle b quantiles for alignment)
                c_prior = (
                    refs_2021["Single_2020_Lag1"]["c_mean"]
                    if r_name == "Oracle_2021"
                    else r_dict["c_mean"]
                )
                rob = fit_3pl_mml_robust(
                    u_d,
                    m_d,
                    n_quad=INEP_N_QUAD,
                    quad_range=INEP_QUAD_RANGE,
                    prior=make_m2_prior(c_prior),
                    max_iter=MAX_ITER,
                    tol=TOL,
                    p_perf=0.975,
                    split_half_lz_cutoff=-2.2,
                )
                res_s[r_name] = eval_with_ref(
                    area, rob.model.a, rob.model.b, rob.model.c, r_dict, off_b21, u_te, m_te, y_te
                )
            part2["all_4_areas"][area][s_name] = res_s
            print(
                f"  2021 {area} {s_name:12s} | "
                f"1yr_L1={res_s['Single_2020_Lag1']['ALL_mae']:4.1f}  "
                f"3yr_L1={res_s['Window_3yr_Lag1']['ALL_mae']:4.1f} | "
                f"1yr_L2={res_s['Single_2017_Lag2']['ALL_mae']:4.1f}  "
                f"3yr_L2={res_s['Window_3yr_Lag2']['ALL_mae']:4.1f} | "
                f"Oracle={res_s['Oracle_2021']['ALL_mae']:4.1f}"
            )

        # Also evaluate on 2021 MT P0, P1, P2, P3, P4, P8
        if area == "MT":
            print("  --- 2021 MT Key Adversarial Scenarios (Single 2020 vs 3-Yr Lag-1 vs 3-Yr Lag-2) ---")
            mt_adv_specs = [
                ("P0_Clean_Bias", 0.0, (0.4, 0.35, 0.25)),
                ("P1_Mixed_15", 0.15, (0.40, 0.35, 0.25)),
                ("P2_FakePerf_15", 0.15, (1.0, 0.0, 0.0)),
                ("P3_Spam_20", 0.20, (0.0, 1.0, 0.0)),
                ("P4_WrongBook_15", 0.15, (0.0, 0.0, 1.0)),
            ]
            for a_i, (a_name, p_rate, mix) in enumerate(mt_adv_specs):
                n_pois = int(round(N_CAL * p_rate))
                g_idx = draw_biased_indices(
                    ds21, pool_idx, n_genuine=N_CAL - n_pois,
                    gamma_theta=3.5, gamma_ses=0.6, center_pct=90.0, seed=200 + a_i * 7
                )
                u_c, m_c = inject_poison(
                    ds21.responses[g_idx], ds21.observed_mask[g_idx],
                    n_poison=n_pois, mix=mix, seed=210 + a_i * 7
                )
                u_d, m_d, _ = dedup_cap_responses(u_c, m_c, max_copies=5, seed=42)
                # Fit once with Lag-1 c_mean and once with Lag-2 c_mean
                rob_l1 = fit_3pl_mml_robust(
                    u_d, m_d, n_quad=INEP_N_QUAD, quad_range=INEP_QUAD_RANGE,
                    prior=make_m2_prior(refs_2021["Window_3yr_Lag1"]["c_mean"]),
                    max_iter=MAX_ITER, tol=TOL, p_perf=0.975, split_half_lz_cutoff=-2.2,
                )
                rob_l2 = fit_3pl_mml_robust(
                    u_d, m_d, n_quad=INEP_N_QUAD, quad_range=INEP_QUAD_RANGE,
                    prior=make_m2_prior(refs_2021["Window_3yr_Lag2"]["c_mean"]),
                    max_iter=MAX_ITER, tol=TOL, p_perf=0.975, split_half_lz_cutoff=-2.2,
                )
                entry = {
                    "Single_2020_Lag1": eval_with_ref(
                        "MT", rob_l1.model.a, rob_l1.model.b, rob_l1.model.c,
                        refs_2021["Single_2020_Lag1"], off_b21, u_te, m_te, y_te,
                    ),
                    "Window_3yr_Lag1": eval_with_ref(
                        "MT", rob_l1.model.a, rob_l1.model.b, rob_l1.model.c,
                        refs_2021["Window_3yr_Lag1"], off_b21, u_te, m_te, y_te,
                    ),
                    "Window_3yr_Lag2": eval_with_ref(
                        "MT", rob_l2.model.a, rob_l2.model.b, rob_l2.model.c,
                        refs_2021["Window_3yr_Lag2"], off_b21, u_te, m_te, y_te,
                    ),
                    "Oracle_2021": eval_with_ref(
                        "MT", rob_l1.model.a, rob_l1.model.b, rob_l1.model.c,
                        refs_2021["Oracle_2021"], off_b21, u_te, m_te, y_te,
                    ),
                }
                part2["mt_adversarial"][a_name] = entry
                print(
                    f"    2021 MT {a_name:16s} | "
                    f"1yr_2020={entry['Single_2020_Lag1']['ALL_mae']:4.1f}  "
                    f"3yr_Lag1={entry['Window_3yr_Lag1']['ALL_mae']:4.1f}  "
                    f"3yr_Lag2={entry['Window_3yr_Lag2']['ALL_mae']:4.1f}  "
                    f"Oracle={entry['Oracle_2021']['ALL_mae']:4.1f}"
                )

    # PART 3: Second out-of-time target year (ENEM 2020, all 4 areas, S2_Sev_15pct)
    print("\n=== PART 3: Second Target Year (ENEM 2020, S2_Sev_15pct) — Single 2017 vs 3-Yr Window ===")
    for area in AREAS:
        ds20_r = load_area(2020, area, parsed_root=PARSED_ROOT)
        ds20, off20 = filter_dataset_to_active_official_items(
            ds20_r, load_official_params(2020, area, ds20_r.co_prova, parsed_root=PARSED_ROOT)
        )
        off_b20 = off20["NU_PARAM_B"].to_numpy().astype(np.float64)
        rng = np.random.default_rng(1700 + AREAS.index(area))
        perm = rng.permutation(len(ds20.scores))
        te_idx, pool_idx = perm[:N_TEST], perm[N_TEST:]
        u_te, m_te, y_te = ds20.responses[te_idx], ds20.observed_mask[te_idx], ds20.scores[te_idx]

        n_pois = int(round(N_CAL * 0.15))
        g_idx = draw_biased_indices(
            ds20, pool_idx, n_genuine=N_CAL - n_pois,
            gamma_theta=3.5, gamma_ses=0.6, center_pct=90.0, seed=1800 + AREAS.index(area)
        )
        u_c, m_c = inject_poison(
            ds20.responses[g_idx], ds20.observed_mask[g_idx],
            n_poison=n_pois, mix=(0.40, 0.35, 0.25), seed=1900
        )
        u_d, m_d, _ = dedup_cap_responses(u_c, m_c, max_copies=5, seed=42)

        ref_1yr = yearly_refs[area][2017]
        ref_3yr = average_refs(
            [yearly_refs[area][2014], yearly_refs[area][2015], yearly_refs[area][2017]]
        )
        ref_or = yearly_refs[area][2020]

        rob_1 = fit_3pl_mml_robust(
            u_d, m_d, n_quad=INEP_N_QUAD, quad_range=INEP_QUAD_RANGE,
            prior=make_m2_prior(ref_1yr["c_mean"]),
            max_iter=MAX_ITER, tol=TOL, p_perf=0.975, split_half_lz_cutoff=-2.2,
        )
        rob_3 = fit_3pl_mml_robust(
            u_d, m_d, n_quad=INEP_N_QUAD, quad_range=INEP_QUAD_RANGE,
            prior=make_m2_prior(ref_3yr["c_mean"]),
            max_iter=MAX_ITER, tol=TOL, p_perf=0.975, split_half_lz_cutoff=-2.2,
        )
        res20 = {
            "genuine_bias_pts": round(float(ds20.scores[g_idx].mean() - ds20.scores.mean()), 1),
            "Single_2017": eval_with_ref(
                area, rob_1.model.a, rob_1.model.b, rob_1.model.c, ref_1yr, off_b20, u_te, m_te, y_te
            ),
            "Window_3yr_14_15_17": eval_with_ref(
                area, rob_3.model.a, rob_3.model.b, rob_3.model.c, ref_3yr, off_b20, u_te, m_te, y_te
            ),
            "Oracle_2020": eval_with_ref(
                area, rob_3.model.a, rob_3.model.b, rob_3.model.c, ref_or, off_b20, u_te, m_te, y_te
            ),
        }
        part3["all_4_areas_2020"][area] = res20
        print(
            f"  2020 {area} S2_Sev_15pct (bias={res20['genuine_bias_pts']:+5.1f}pt) | "
            f"Single_2017={res20['Single_2017']['ALL_mae']:4.1f}  "
            f"Window_3yr={res20['Window_3yr_14_15_17']['ALL_mae']:4.1f}  "
            f"Oracle={res20['Oracle_2020']['ALL_mae']:4.1f}"
        )

    return part2, part3


def make_plot(part2: dict, part3: dict) -> None:
    fig, axes = plt.subplots(1, 2, figsize=(14, 4.8), sharey=True)
    x = np.arange(len(AREAS))

    # Left: ENEM 2021 S2_Sev_15pct
    w = 0.16
    s2_21 = part2["all_4_areas"]
    axes[0].bar(x - 2 * w, [s2_21[a]["S2_Sev_15pct"]["Single_2020_Lag1"]["ALL_mae"] for a in AREAS], w, label="Single Year (2020, Lag-1)", color="#e07a5f")
    axes[0].bar(x - w, [s2_21[a]["S2_Sev_15pct"]["Window_3yr_Lag1"]["ALL_mae"] for a in AREAS], w, label="3-Yr Window (15,17,20; Lag-1)", color="#2a9d8f")
    axes[0].bar(x, [s2_21[a]["S2_Sev_15pct"]["Single_2017_Lag2"]["ALL_mae"] for a in AREAS], w, label="Single Year (2017, Lag-2+)", color="#f2cc8f")
    axes[0].bar(x + w, [s2_21[a]["S2_Sev_15pct"]["Window_3yr_Lag2"]["ALL_mae"] for a in AREAS], w, label="3-Yr Window (14,15,17; Lag-2+)", color="#264653")
    axes[0].bar(x + 2 * w, [s2_21[a]["S2_Sev_15pct"]["Oracle_2021"]["ALL_mae"] for a in AREAS], w, label="Oracle (Diagnostic Only)", color="#9e9e9e")
    axes[0].set_xticks(x)
    axes[0].set_xticklabels(AREAS)
    axes[0].set_title("ENEM 2021 (S2 Severe Bias + 15% Poison)", fontweight="bold")
    axes[0].set_ylabel("Held-Out ALL MAE (ENEM pts)")
    axes[0].grid(axis="y", alpha=0.3)
    axes[0].legend(fontsize=7.5)

    # Right: ENEM 2020 S2_Sev_15pct
    w2 = 0.24
    s2_20 = part3["all_4_areas_2020"]
    axes[1].bar(x - w2, [s2_20[a]["Single_2017"]["ALL_mae"] for a in AREAS], w2, label="Single Year (2017)", color="#f2cc8f")
    axes[1].bar(x, [s2_20[a]["Window_3yr_14_15_17"]["ALL_mae"] for a in AREAS], w2, label="3-Yr Window (14,15,17)", color="#264653")
    axes[1].bar(x + w2, [s2_20[a]["Oracle_2020"]["ALL_mae"] for a in AREAS], w2, label="Oracle (Diagnostic Only)", color="#9e9e9e")
    axes[1].set_xticks(x)
    axes[1].set_xticklabels(AREAS)
    axes[1].set_title("ENEM 2020 (S2 Severe Bias + 15% Poison)", fontweight="bold")
    axes[1].grid(axis="y", alpha=0.3)
    axes[1].legend(fontsize=8)

    plt.tight_layout()
    plt.savefig(OUT_DIR / "fig1_sliding_window_2021_and_2020.png", dpi=150)
    plt.close()


def main() -> None:
    t0 = time.perf_counter()
    part1, yearly_refs = run_part1_recover_historical_banks()
    part2, part3 = run_part2_and_3_eval_sliding_windows(yearly_refs)
    make_plot(part2, part3)

    elapsed = round(time.perf_counter() - t0, 1)
    payload = {
        "elapsed_seconds": elapsed,
        "part1_historical_recovery": part1,
        "part2_enem_2021_sliding_window": part2,
        "part3_enem_2020_sliding_window": part3,
    }
    (OUT_DIR / "metrics.json").write_text(json.dumps(payload, indent=2), encoding="utf-8")
    print(f"\nDone in {elapsed:.1f}s! Saved metrics & plot to {OUT_DIR}/")


if __name__ == "__main__":
    main()
