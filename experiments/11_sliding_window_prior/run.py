"""Experiment 11: Gapped 3-edition historical prior banks (using score-inverted pre-2020 weights).

Tests whether anchoring M2's blind scale to an equal-weighted 3-edition historical average
(combining exact official 2020+ NU_PARAM_B/C with score-inverted pre-2020 item weights for
2014/2015/2017, after exact zero-effect abandoned-item filtering) outperforms single-year
anchoring — including when year t-1 is unavailable due to INEP's 12-24 month publication lag.

NOTE ON AVAILABLE EDITIONS: Because our local archive caches {2014, 2015, 2017, 2020, 2021}
(missing 2016, 2018, 2019), the tested 3-edition banks are GAPPED historical averages rather
than consecutive 3-year sliding windows:
  - Bank3Ed_15_17_20 for 2021: lags (t-1, t-4, t-6), mean age 3.7 yrs
  - Bank3Ed_14_15_17 for 2021: lags (t-4, t-6, t-7), mean age 5.7 yrs (zero 2020 data)
  - Bank3Ed_14_15_17 for 2020: lags (t-3, t-5, t-6), mean age 4.7 yrs

All Part 2 & Part 3 evaluations run M = 5 independent draws (mean +/- SD) using the full
hardened M2 pipeline (exact dedup + Hamming-ball near-dedup + c_mean prior + 3-comp Mixture EM
+ split-half l_z + piecewise unwarping) with strictly leak-free per-prior c_mean fitting.
"""

from __future__ import annotations

import json
import time
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from enemona.data import (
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
    detect_abandoned_items_from_scores,
    fit_3pl_mml_robust,
    near_dedup_cap_responses,
    piecewise_unwarp_params,
    recover_params_from_official_scores,
    score_on_inep_scale,
    simulate_biased_poisoned_sample,
)

ROOT = Path(__file__).resolve().parents[2]
OUT_DIR = Path(__file__).resolve().parent
PARSED_ROOT = ROOT / "parsed_data"

AREAS = ("MT", "CN", "CH", "LC")
N_TEST = 20_000
N_CAL = 10_000
N_SEEDS = 5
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
        "b_mae": float(np.mean(np.abs(b_uw - off_b))),
        "ALL_mae": float(abs_err.mean()),
        "ALL_rmse": float(np.sqrt(np.mean(err**2))),
        "ALL_bias": float(err.mean()),
        "P95_err": float(np.quantile(abs_err, 0.95)),
        "Top1pct_mae": float(abs_err[y_test >= p99].mean()),
    }
    if area == "MT":
        res["<600_mae"] = float(abs_err[y_test < 600].mean())
        res["850+_mae"] = float(abs_err[y_test >= 850].mean())
    return res


def aggregate_seed_dicts(runs: list[dict[str, float]]) -> dict[str, float]:
    """Compute mean and sample SD (ddof=1) across M independent seeds."""
    out: dict[str, float] = {}
    for k in runs[0]:
        vals = np.array([r[k] for r in runs], dtype=np.float64)
        dec = 4 if k == "b_mae" else 2
        out[k] = round(float(vals.mean()), dec)
        out[f"{k}_sd"] = round(float(vals.std(ddof=1)) if len(vals) > 1 else 0.0, dec)
    return out


def fit_m2_hardened(
    u_raw: np.ndarray,
    m_raw: np.ndarray,
    c_prior: float,
    dedup_seed: int,
):
    u_e, m_e, _ = dedup_cap_responses(u_raw, m_raw, max_copies=5, seed=dedup_seed)
    u_d, m_d, _ = near_dedup_cap_responses(
        u_e,
        m_e,
        max_hamming=4,
        max_cluster_copies=6,
        ceiling_exempt_prop=0.90,
        floor_exempt_prop=0.15,
        seed=dedup_seed + 1,
    )
    return fit_3pl_mml_robust(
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


def run_part1_recover_historical_banks() -> tuple[dict, dict[str, dict[int, dict[str, float]]]]:
    """Recover pre-2020 item weights via hardened score-inversion + held-out validation."""
    print(
        "\n=== PART 1: Pre-2020 Abandoned-Item Detection, Score-Inversion Recovery & 2020 Validation ===",
        flush=True,
    )
    part1: dict = {"validation_2020_recovery": {}, "yearly_refs": {}}
    yearly_refs: dict[str, dict[int, dict[str, float]]] = {}

    for area in AREAS:
        yearly_refs[area] = {}
        part1["yearly_refs"][area] = {}

        # Validate score-inversion on 2020 with disjoint 30k train / 20k held-out val
        ds20_r = load_area(2020, area, parsed_root=PARSED_ROOT)
        ds20, off20 = filter_dataset_to_active_official_items(
            ds20_r, load_official_params(2020, area, ds20_r.co_prova, parsed_root=PARSED_ROOT)
        )
        ao20 = off20["NU_PARAM_A"].to_numpy().astype(np.float64)
        bo20 = off20["NU_PARAM_B"].to_numpy().astype(np.float64)
        co20 = off20["NU_PARAM_C"].to_numpy().astype(np.float64)
        rng = np.random.default_rng(42)
        perm20 = rng.permutation(len(ds20.scores))
        tr20, va20 = perm20[:30_000], perm20[30_000:50_000]
        ah20, bh20, ch20, tr_rmse20, info20 = recover_params_from_official_scores(
            area,
            ds20.responses[tr20],
            ds20.scores[tr20],
            ds20.observed_mask[tr20],
            return_info=True,
        )
        pred_va20, _ = score_on_inep_scale(
            area, ah20, bh20, ch20, ds20.responses[va20], ds20.observed_mask[va20]
        )
        va_rmse20 = float(np.sqrt(np.mean((pred_va20 - ds20.scores[va20]) ** 2)))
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
            "train_score_rmse_pts": round(tr_rmse20, 4),
            "heldout_score_rmse_pts": round(va_rmse20, 4),
            "spread_err_pct": round(sp_err_pct, 2),
            "q50_err_pts": round(
                (ref20_rec["q50"] - ref20_off["q50"]) * INEP_2009_SCALE[area][0], 2
            ),
            "converged": bool(info20["converged"]),
            "nit": int(info20["nit"]),
        }
        v20 = part1["validation_2020_recovery"][area]
        print(
            f"  2020 {area}: ok={v20['converged']} nit={v20['nit']:3d} "
            f"a_r={v20['a_r']:.6f} b_r={v20['b_r']:.5f} c_r={v20['c_r']:.4f} c_mae={v20['c_mae']:.4f} "
            f"q50_err={v20['q50_err_pts']:+.2f}pt sp_err={sp_err_pct:+.2f}% "
            f"val_RMSE={va_rmse20:.4f}pt",
            flush=True,
        )

        # Recover 2014, 2015, 2017 after exact zero-effect abandoned-item filtering
        for yr in (2014, 2015, 2017):
            ds_y = load_area(yr, area, parsed_root=PARSED_ROOT)
            active_mask = detect_abandoned_items_from_scores(
                ds_y.responses, ds_y.scores, ds_y.observed_mask
            )
            aban_idx = np.flatnonzero(~active_mask).tolist()
            u_act = ds_y.responses[:, active_mask]
            m_act = ds_y.observed_mask[:, active_mask]

            rng_y = np.random.default_rng(100 + yr + AREAS.index(area))
            perm_y = rng_y.permutation(len(ds_y.scores))
            tr_y, va_y = perm_y[:30_000], perm_y[30_000:50_000]
            ah_y, bh_y, ch_y, tr_rmse_y, info_y = recover_params_from_official_scores(
                area, u_act[tr_y], ds_y.scores[tr_y], m_act[tr_y], return_info=True
            )
            pred_va_y, _ = score_on_inep_scale(
                area, ah_y, bh_y, ch_y, u_act[va_y], m_act[va_y]
            )
            va_rmse_y = float(np.sqrt(np.mean((pred_va_y - ds_y.scores[va_y]) ** 2)))
            ref_y = quantiles_from_arrays(bh_y, ch_y)
            yearly_refs[area][yr] = ref_y
            part1["yearly_refs"][area][str(yr)] = {
                **{k: round(v, 4) for k, v in ref_y.items()},
                "source": "score_inverted",
                "n_items_active": int(active_mask.sum()),
                "abandoned_indices": aban_idx,
                "train_score_rmse_pts": round(tr_rmse_y, 4),
                "heldout_score_rmse_pts": round(va_rmse_y, 4),
                "converged": bool(info_y["converged"]),
                "nit": int(info_y["nit"]),
            }
            print(
                f"  {yr} {area}: active={int(active_mask.sum())}/{len(active_mask)} "
                f"aban={aban_idx} ok={info_y['converged']} nit={info_y['nit']:3d} "
                f"val_RMSE={va_rmse_y:.4f}pt Q50={ref_y['q50']:+.3f} sp={ref_y['spread_15_85']:.3f}",
                flush=True,
            )

        # Exact official 2020 & 2021
        yearly_refs[area][2020] = ref20_off
        part1["yearly_refs"][area]["2020"] = {
            **{k: round(v, 4) for k, v in ref20_off.items()},
            "source": "official_inep",
            "n_items_active": int(len(bo20)),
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
            "n_items_active": int(len(off21)),
        }

    return part1, yearly_refs


def run_part2_and_3_eval_banks(
    yearly_refs: dict[str, dict[int, dict[str, float]]],
) -> tuple[dict, dict]:
    """Compare single-edition vs gapped 3-edition banks across M=5 independent seeds."""
    print(
        f"\n=== PART 2: Out-of-Time ENEM 2021 (M={N_SEEDS} seeds, Hardened M2 w/ Near-Dedup) ===",
        flush=True,
    )
    part2: dict = {"n_seeds": N_SEEDS, "all_4_areas": {}, "mt_adversarial": {}}
    part3: dict = {"n_seeds": N_SEEDS, "all_4_areas_2020": {}}

    for a_idx, area in enumerate(AREAS):
        ds21_r = load_area(2021, area, parsed_root=PARSED_ROOT)
        ds21, off21 = filter_dataset_to_active_official_items(
            ds21_r, load_official_params(2021, area, ds21_r.co_prova, parsed_root=PARSED_ROOT)
        )
        off_b21 = off21["NU_PARAM_B"].to_numpy().astype(np.float64)
        rng = np.random.default_rng(700 + a_idx)
        perm = rng.permutation(len(ds21.scores))
        te_idx, pool_idx = perm[:N_TEST], perm[N_TEST:]
        u_te, m_te, y_te = ds21.responses[te_idx], ds21.observed_mask[te_idx], ds21.scores[te_idx]

        refs_2021 = {
            "Single_2020_Lag1": yearly_refs[area][2020],
            "Bank3Ed_15_17_20": average_refs(
                [yearly_refs[area][2015], yearly_refs[area][2017], yearly_refs[area][2020]]
            ),
            "Single_2017_Lag4": yearly_refs[area][2017],
            "Bank3Ed_14_15_17": average_refs(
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
            seed_results: dict[str, list[dict[str, float]]] = {k: [] for k in refs_2021}
            biases: list[float] = []
            for rep in range(N_SEEDS):
                draw_seed = 10_000 + a_idx * 1000 + s_i * 100 + rep
                sim = simulate_biased_poisoned_sample(
                    ds21,
                    pool_idx,
                    n_samples=N_CAL,
                    bias_gamma_theta=g_th,
                    bias_gamma_ses=g_ses,
                    bias_center_pct=c_pct,
                    poison_rate=p_rate,
                    poison_mix=(0.40, 0.35, 0.25),
                    seed=draw_seed,
                )
                biases.append(float(sim.genuine_scores.mean() - ds21.scores.mean()))
                # Fit each strictly leak-free prior with its OWN c_mean
                fitted_by_c: dict[str, object] = {}
                for r_name, r_dict in refs_2021.items():
                    c_key = "Single_2020_Lag1" if r_name == "Oracle_2021" else r_name
                    if c_key not in fitted_by_c:
                        fitted_by_c[c_key] = fit_m2_hardened(
                            sim.responses,
                            sim.observed_mask,
                            refs_2021[c_key]["c_mean"],
                            dedup_seed=draw_seed + 50,
                        )
                    rob = fitted_by_c[c_key]
                    seed_results[r_name].append(
                        eval_with_ref(
                            area,
                            rob.model.a,
                            rob.model.b,
                            rob.model.c,
                            r_dict,
                            off_b21,
                            u_te,
                            m_te,
                            y_te,
                        )
                    )
            res_s: dict = {
                "genuine_bias_pts": round(float(np.mean(biases)), 1),
                **{r_name: aggregate_seed_dicts(runs) for r_name, runs in seed_results.items()},
            }
            part2["all_4_areas"][area][s_name] = res_s
            print(
                f"  2021 {area} {s_name:12s} | "
                f"2020={res_s['Single_2020_Lag1']['ALL_mae']:4.1f}±{res_s['Single_2020_Lag1']['ALL_mae_sd']:3.1f}  "
                f"3Ed(15,17,20)={res_s['Bank3Ed_15_17_20']['ALL_mae']:4.1f}±{res_s['Bank3Ed_15_17_20']['ALL_mae_sd']:3.1f} | "
                f"2017={res_s['Single_2017_Lag4']['ALL_mae']:4.1f}±{res_s['Single_2017_Lag4']['ALL_mae_sd']:3.1f}  "
                f"3Ed(14,15,17)={res_s['Bank3Ed_14_15_17']['ALL_mae']:4.1f}±{res_s['Bank3Ed_14_15_17']['ALL_mae_sd']:3.1f} | "
                f"Oracle={res_s['Oracle_2021']['ALL_mae']:4.1f}",
                flush=True,
            )

        # 2021 MT Key Adversarial Scenarios (P0-P4) with strictly leak-free per-prior c_mean!
        if area == "MT":
            print(
                "  --- 2021 MT Key Adversarial Scenarios (M=5 seeds, leak-free per-prior c_mean) ---",
                flush=True,
            )
            mt_adv_specs = [
                ("P0_Clean_Bias", 0.0, (0.40, 0.35, 0.25)),
                ("P1_Mixed_15", 0.15, (0.40, 0.35, 0.25)),
                ("P2_FakePerf_15", 0.15, (1.0, 0.0, 0.0)),
                ("P3_Spam_20", 0.20, (0.0, 1.0, 0.0)),
                ("P4_WrongBook_15", 0.15, (0.0, 0.0, 1.0)),
            ]
            adv_prior_keys = (
                "Single_2020_Lag1",
                "Bank3Ed_15_17_20",
                "Bank3Ed_14_15_17",
                "Oracle_2021",
            )
            for p_i, (a_name, p_rate, mix) in enumerate(mt_adv_specs):
                seed_res: dict[str, list[dict[str, float]]] = {k: [] for k in adv_prior_keys}
                for rep in range(N_SEEDS):
                    draw_seed = 30_000 + p_i * 100 + rep
                    sim = simulate_biased_poisoned_sample(
                        ds21,
                        pool_idx,
                        n_samples=N_CAL,
                        bias_gamma_theta=3.5,
                        bias_gamma_ses=0.6,
                        bias_center_pct=90.0,
                        poison_rate=p_rate,
                        poison_mix=mix,
                        seed=draw_seed,
                    )
                    # Fit each distinct blind prior with its OWN c_mean (fixing prior leakage bug!)
                    rob_2020 = fit_m2_hardened(
                        sim.responses,
                        sim.observed_mask,
                        refs_2021["Single_2020_Lag1"]["c_mean"],
                        dedup_seed=draw_seed + 50,
                    )
                    rob_b1 = fit_m2_hardened(
                        sim.responses,
                        sim.observed_mask,
                        refs_2021["Bank3Ed_15_17_20"]["c_mean"],
                        dedup_seed=draw_seed + 50,
                    )
                    rob_b2 = fit_m2_hardened(
                        sim.responses,
                        sim.observed_mask,
                        refs_2021["Bank3Ed_14_15_17"]["c_mean"],
                        dedup_seed=draw_seed + 50,
                    )
                    for k, rob in [
                        ("Single_2020_Lag1", rob_2020),
                        ("Bank3Ed_15_17_20", rob_b1),
                        ("Bank3Ed_14_15_17", rob_b2),
                        ("Oracle_2021", rob_2020),
                    ]:
                        seed_res[k].append(
                            eval_with_ref(
                                "MT",
                                rob.model.a,
                                rob.model.b,
                                rob.model.c,
                                refs_2021[k],
                                off_b21,
                                u_te,
                                m_te,
                                y_te,
                            )
                        )
                entry = {k: aggregate_seed_dicts(runs) for k, runs in seed_res.items()}
                part2["mt_adversarial"][a_name] = entry
                print(
                    f"    2021 MT {a_name:16s} | "
                    f"2020={entry['Single_2020_Lag1']['ALL_mae']:4.1f} (850+={entry['Single_2020_Lag1']['850+_mae']:4.1f})  "
                    f"3Ed_L1={entry['Bank3Ed_15_17_20']['ALL_mae']:4.1f} (850+={entry['Bank3Ed_15_17_20']['850+_mae']:4.1f})  "
                    f"3Ed_L4={entry['Bank3Ed_14_15_17']['ALL_mae']:4.1f} (850+={entry['Bank3Ed_14_15_17']['850+_mae']:4.1f})  "
                    f"Oracle={entry['Oracle_2021']['ALL_mae']:4.1f}",
                    flush=True,
                )

    # PART 3: Out-of-time ENEM 2020 (all 4 areas, S2_Sev_15pct, M=5 seeds)
    print(
        f"\n=== PART 3: Second Target Year ENEM 2020 (S2_Sev_15pct, M={N_SEEDS} seeds) ===",
        flush=True,
    )
    for a_idx, area in enumerate(AREAS):
        ds20_r = load_area(2020, area, parsed_root=PARSED_ROOT)
        ds20, off20 = filter_dataset_to_active_official_items(
            ds20_r, load_official_params(2020, area, ds20_r.co_prova, parsed_root=PARSED_ROOT)
        )
        off_b20 = off20["NU_PARAM_B"].to_numpy().astype(np.float64)
        rng = np.random.default_rng(1700 + a_idx)
        perm = rng.permutation(len(ds20.scores))
        te_idx, pool_idx = perm[:N_TEST], perm[N_TEST:]
        u_te, m_te, y_te = ds20.responses[te_idx], ds20.observed_mask[te_idx], ds20.scores[te_idx]

        refs_2020 = {
            "Single_2017_Lag3": yearly_refs[area][2017],
            "Bank3Ed_14_15_17": average_refs(
                [yearly_refs[area][2014], yearly_refs[area][2015], yearly_refs[area][2017]]
            ),
            "Oracle_2020": yearly_refs[area][2020],
        }
        seed_res20: dict[str, list[dict[str, float]]] = {k: [] for k in refs_2020}
        biases20: list[float] = []
        for rep in range(N_SEEDS):
            draw_seed = 50_000 + a_idx * 100 + rep
            sim = simulate_biased_poisoned_sample(
                ds20,
                pool_idx,
                n_samples=N_CAL,
                bias_gamma_theta=3.5,
                bias_gamma_ses=0.6,
                bias_center_pct=90.0,
                poison_rate=0.15,
                poison_mix=(0.40, 0.35, 0.25),
                seed=draw_seed,
            )
            biases20.append(float(sim.genuine_scores.mean() - ds20.scores.mean()))
            rob_1 = fit_m2_hardened(
                sim.responses,
                sim.observed_mask,
                refs_2020["Single_2017_Lag3"]["c_mean"],
                dedup_seed=draw_seed + 50,
            )
            rob_3 = fit_m2_hardened(
                sim.responses,
                sim.observed_mask,
                refs_2020["Bank3Ed_14_15_17"]["c_mean"],
                dedup_seed=draw_seed + 50,
            )
            for k, rob in [
                ("Single_2017_Lag3", rob_1),
                ("Bank3Ed_14_15_17", rob_3),
                ("Oracle_2020", rob_3),
            ]:
                seed_res20[k].append(
                    eval_with_ref(
                        area,
                        rob.model.a,
                        rob.model.b,
                        rob.model.c,
                        refs_2020[k],
                        off_b20,
                        u_te,
                        m_te,
                        y_te,
                    )
                )
        res20 = {
            "genuine_bias_pts": round(float(np.mean(biases20)), 1),
            **{k: aggregate_seed_dicts(runs) for k, runs in seed_res20.items()},
        }
        part3["all_4_areas_2020"][area] = res20
        print(
            f"  2020 {area} S2_Sev_15pct (bias={res20['genuine_bias_pts']:+5.1f}pt) | "
            f"2017={res20['Single_2017_Lag3']['ALL_mae']:4.1f}±{res20['Single_2017_Lag3']['ALL_mae_sd']:3.1f}  "
            f"3Ed(14,15,17)={res20['Bank3Ed_14_15_17']['ALL_mae']:4.1f}±{res20['Bank3Ed_14_15_17']['ALL_mae_sd']:3.1f}  "
            f"Oracle={res20['Oracle_2020']['ALL_mae']:4.1f}",
            flush=True,
        )

    return part2, part3


def make_plot(part2: dict, part3: dict) -> None:
    fig, axes = plt.subplots(1, 2, figsize=(14.4, 5.0), sharey=True)
    x = np.arange(len(AREAS))

    # Left: ENEM 2021 S2_Sev_15pct (mean +/- 1 SD across M=5 seeds)
    w = 0.16
    specs_21 = [
        ("Single_2020_Lag1", "Single 2020 (t-1)", "#e76f51"),
        ("Bank3Ed_15_17_20", "3-Ed Bank {15,17,20}", "#2a9d8f"),
        ("Single_2017_Lag4", "Single 2017 (t-4)", "#f4a261"),
        ("Bank3Ed_14_15_17", "3-Ed Bank {14,15,17} (Lag 4+)", "#264653"),
        ("Oracle_2021", "Oracle (Diagnostic Ceiling)", "#999999"),
    ]
    for i, (k, lbl, col) in enumerate(specs_21):
        vals = [part2["all_4_areas"][a]["S2_Sev_15pct"][k]["ALL_mae"] for a in AREAS]
        sds = [part2["all_4_areas"][a]["S2_Sev_15pct"][k]["ALL_mae_sd"] for a in AREAS]
        axes[0].bar(
            x + (i - 2) * w,
            vals,
            w,
            yerr=sds,
            capsize=2.5,
            label=lbl,
            color=col,
            alpha=0.92,
            error_kw={"lw": 1.0},
        )
    axes[0].set_xticks(x)
    axes[0].set_xticklabels(AREAS, fontsize=11, fontweight="bold")
    axes[0].set_ylabel("Held-Out ALL MAE (ENEM pts, Mean ± 1 SD)", fontsize=10)
    axes[0].set_title(
        f"Out-of-Time ENEM 2021 (S2 Severe Bias + 15% Poison, M={N_SEEDS})",
        fontsize=11,
        fontweight="bold",
    )
    axes[0].legend(fontsize=8.5, loc="upper right")
    axes[0].grid(axis="y", alpha=0.3)

    # Right: ENEM 2020 S2_Sev_15pct
    w2 = 0.24
    specs_20 = [
        ("Single_2017_Lag3", "Single 2017 (t-3)", "#e76f51"),
        ("Bank3Ed_14_15_17", "3-Ed Bank {14,15,17}", "#264653"),
        ("Oracle_2020", "Oracle (Diagnostic Ceiling)", "#999999"),
    ]
    for i, (k, lbl, col) in enumerate(specs_20):
        vals = [part3["all_4_areas_2020"][a][k]["ALL_mae"] for a in AREAS]
        sds = [part3["all_4_areas_2020"][a][k]["ALL_mae_sd"] for a in AREAS]
        axes[1].bar(
            x + (i - 1) * w2,
            vals,
            w2,
            yerr=sds,
            capsize=3.0,
            label=lbl,
            color=col,
            alpha=0.92,
            error_kw={"lw": 1.0},
        )
    axes[1].set_xticks(x)
    axes[1].set_xticklabels(AREAS, fontsize=11, fontweight="bold")
    axes[1].set_title(
        f"Out-of-Time ENEM 2020 (S2 Severe Bias + 15% Poison, M={N_SEEDS})",
        fontsize=11,
        fontweight="bold",
    )
    axes[1].legend(fontsize=8.5, loc="upper right")
    axes[1].grid(axis="y", alpha=0.3)

    fig.suptitle(
        "Single-Edition vs. Gapped 3-Edition Historical Banks (Score-Inverted Pre-2020 + Official 2020)",
        fontsize=12.5,
        fontweight="bold",
    )
    fig.tight_layout()
    fig.savefig(OUT_DIR / "fig1_sliding_window_2021_and_2020.png", dpi=160)
    plt.close(fig)


def write_results_md(part1: dict, part2: dict, part3: dict, elapsed: float) -> None:
    lines: list[str] = [
        "# Experiment 11: Gapped 3-Edition Historical Prior Banks (Hardened Multi-Seed Audit)",
        "",
        f"**Runtime:** `{elapsed:.1f}s` | **Seeds per cell:** `M = {N_SEEDS}` (mean ± 1 SD) | **Pipeline:** Full Hardened `M2` (`dedup_cap_responses` + `near_dedup_cap_responses` + leak-free per-prior `c_mean` + 3-component Mixture EM + split-half `l_z` + piecewise unwarping).",
        "",
        "> **Terminology & Lag Transparency:** Because our cached archive covers `{2014, 2015, 2017, 2020, 2021}` (missing `2016, 2018, 2019`), these 3-edition averages are **gapped historical banks**, not consecutive 3-year sliding windows:",
        "> - **`Bank3Ed_15_17_20` (for 2021):** lags `(t-1, t-4, t-6)` (mean age `3.7` yrs; combines 2020 official + score-inverted 2015/2017).",
        "> - **`Bank3Ed_14_15_17` (for 2021, zero 2020 data):** lags `(t-4, t-6, t-7)` (mean age `5.7` yrs; 100% score-inverted pre-2020).",
        "> - **`Bank3Ed_14_15_17` (for 2020):** lags `(t-3, t-5, t-6)` (mean age `4.7` yrs) vs. `Single_2017_Lag3` (`t-3`).",
        "",
        "---",
        "",
        "## Part 1: Pre-2020 Abandoned-Item Detection & Hardened Score-Inversion Validation",
        "",
        "### 1A. Validation on ENEM 2020 (Disjoint 30k Train / 20k Held-Out Val vs. Official `NU_PARAM_A/B/C`)",
        "",
        "| 2020 Area | Converged (iters) | `a_r` | `b_r` | `b_MAE` | `c_r` | `c_MAE` | `Q50` Err | Spread Err | Train RMSE | Held-Out RMSE |",
        "| :---: | :---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |",
    ]
    for a in AREAS:
        v = part1["validation_2020_recovery"][a]
        lines.append(
            f"| **{a}** | `{v['converged']}` (`{v['nit']}`) | `{v['a_r']:.6f}` | `{v['b_r']:.5f}` | "
            f"`{v['b_mae']:.4f}` | `{v['c_r']:.4f}` | `{v['c_mae']:.4f}` | "
            f"`{v['q50_err_pts']:+.2f} pt` | `{v['spread_err_pct']:+.2f}%` | "
            f"`{v['train_score_rmse_pts']:.4f} pt` | **`{v['heldout_score_rmse_pts']:.4f} pt`** |"
        )

    total_aban = sum(
        len(part1["yearly_refs"][a][yr]["abandoned_indices"])
        for yr in ("2014", "2015", "2017")
        for a in AREAS
    )
    lines += [
        "",
        "### 1B. Pre-2020 Recovery Diagnostics (After Exact Zero-Effect Abandoned-Item Filtering)",
        "",
        f"Using `detect_abandoned_items_from_scores` (validated to `8/8` exact match against official `IN_ITEM_ABAN == 1` on 2020–2021), we detected and excluded **{total_aban} non-`'X'` abandoned items** across `2014`, `2015`, and `2017` before score-inversion:",
        "",
        "| Year | Area | Active / Total | Detected Abandoned Indices | Converged (iters) | Held-Out RMSE | `Q50` | `Q85−Q15` Spread | `c_mean` |",
        "| :---: | :---: | :---: | :--- | :---: | ---: | ---: | ---: | ---: |",
    ]
    for yr in ("2014", "2015", "2017"):
        for a in AREAS:
            r = part1["yearly_refs"][a][yr]
            tot = r["n_items_active"] + len(r["abandoned_indices"])
            lines.append(
                f"| `{yr}` | **{a}** | `{r['n_items_active']}/{tot}` | `{r['abandoned_indices']}` | "
                f"`{r['converged']}` (`{r['nit']}`) | `{r['heldout_score_rmse_pts']:.4f} pt` | "
                f"`{r['q50']:+.3f}` | `{r['spread_15_85']:.3f}` | `{r['c_mean']:.4f}` |"
            )

    lines += [
        "",
        "### 1C. 5-Edition Item-Bank Trajectory (`Q50` / `Q85−Q15` Spread)",
        "",
        "| Area | 2014 *(inv)* | 2015 *(inv)* | 2017 *(inv)* | 2020 *(official)* | 2021 *(official)* |",
        "| :---: | :---: | :---: | :---: | :---: | :---: |",
    ]
    for a in AREAS:
        row_vals = [
            f"`{part1['yearly_refs'][a][yr]['q50']:+.2f}` / `{part1['yearly_refs'][a][yr]['spread_15_85']:.2f}`"
            for yr in ("2014", "2015", "2017", "2020", "2021")
        ]
        lines.append(f"| **{a}** | " + " | ".join(row_vals) + " |")

    lines += [
        "",
        "---",
        "",
        f"## Part 2: Out-of-Time ENEM 2021 — All 4 Areas × `S0 / S1 / S2` (`M = {N_SEEDS}` Seeds, Mean ± SD)",
        "",
        "| Area | Scenario | Bias | `Single_2020` (t-1) ALL / Top-1% | `Bank3Ed {15,17,20}` ALL / Top-1% | `Single_2017` (t-4) ALL / Top-1% | `Bank3Ed {14,15,17}` (Lag 4+) ALL / Top-1% | `Oracle` *(Diag.)* ALL / Top-1% |",
        "| :---: | :--- | ---: | :---: | :---: | :---: | :---: | :---: |",
    ]
    for a in AREAS:
        for sc in ("S0_SRS", "S1_Mod_10pct", "S2_Sev_15pct"):
            d = part2["all_4_areas"][a][sc]
            cells = []
            for k in (
                "Single_2020_Lag1",
                "Bank3Ed_15_17_20",
                "Single_2017_Lag4",
                "Bank3Ed_14_15_17",
                "Oracle_2021",
            ):
                m = d[k]
                cells.append(f"`{m['ALL_mae']:.1f}±{m['ALL_mae_sd']:.1f}` / `{m['Top1pct_mae']:.1f}`")
            lines.append(
                f"| **{a}** | `{sc}` | `{d['genuine_bias_pts']:+.1f}` | " + " | ".join(cells) + " |"
            )

    lines += [
        "",
        f"### Part 2B: 2021 `MT` Key Adversarial Scenarios (`P0–P4`, `M = {N_SEEDS}` Seeds, Leak-Free Per-Prior `c_mean`)",
        "",
        "Disclosing `MT`'s secular downward drift honestly: because `2014–2017` `MT` editions were substantially harder and wider than `2021 MT`, pooling them degrades both ALL MAE and `850+` MAE on `2021 MT` across all five adversarial scenarios:",
        "",
        "| 2021 `MT` Scenario | `Single_2020` ALL (`850+`) | `Bank3Ed {15,17,20}` ALL (`850+`) | `Bank3Ed {14,15,17}` ALL (`850+`) | `Oracle` *(Diag.)* ALL (`850+`) |",
        "| :--- | :---: | :---: | :---: | :---: |",
    ]
    for a_name, d in part2["mt_adversarial"].items():
        cells = []
        for k in ("Single_2020_Lag1", "Bank3Ed_15_17_20", "Bank3Ed_14_15_17", "Oracle_2021"):
            m = d[k]
            cells.append(f"`{m['ALL_mae']:.1f}±{m['ALL_mae_sd']:.1f}` (`{m['850+_mae']:.1f}`)")
        lines.append(f"| `{a_name}` | " + " | ".join(cells) + " |")

    lines += [
        "",
        "---",
        "",
        f"## Part 3: Out-of-Time ENEM 2020 (`S2_Sev_15pct`, `M = {N_SEEDS}` Seeds, Mean ± SD)",
        "",
        "| 2020 Area | Bias | `Single_2017` (t-3) ALL / Top-1% | `Bank3Ed {14,15,17}` (t-3,5,6) ALL / Top-1% | `Oracle` *(Diag.)* ALL / Top-1% |",
        "| :---: | ---: | :---: | :---: | :---: |",
    ]
    for a in AREAS:
        d = part3["all_4_areas_2020"][a]
        cells = []
        for k in ("Single_2017_Lag3", "Bank3Ed_14_15_17", "Oracle_2020"):
            m = d[k]
            cells.append(f"`{m['ALL_mae']:.1f}±{m['ALL_mae_sd']:.1f}` / `{m['Top1pct_mae']:.1f}`")
        lines.append(f"| **{a}** | `{d['genuine_bias_pts']:+.1f}` | " + " | ".join(cells) + " |")

    lines += [
        "",
        "![Single-Edition vs Gapped 3-Edition Historical Banks](fig1_sliding_window_2021_and_2020.png)",
        "",
    ]
    (OUT_DIR / "results.md").write_text("\n".join(lines), encoding="utf-8")


def main() -> None:
    t0 = time.perf_counter()
    part1, yearly_refs = run_part1_recover_historical_banks()
    part2, part3 = run_part2_and_3_eval_banks(yearly_refs)
    make_plot(part2, part3)

    elapsed = round(time.perf_counter() - t0, 1)
    out = {
        "elapsed_seconds": elapsed,
        "part1_historical_recovery": part1,
        "part2_enem_2021_banks": part2,
        "part3_enem_2020_banks": part3,
    }
    (OUT_DIR / "metrics.json").write_text(json.dumps(out, indent=2), encoding="utf-8")
    write_results_md(part1, part2, part3, elapsed)
    print(f"\nDone in {elapsed:.1f}s -> {OUT_DIR / 'metrics.json'} & results.md", flush=True)


if __name__ == "__main__":
    main()
