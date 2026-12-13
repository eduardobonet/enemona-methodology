"""Experiment 09: True Out-of-Time Replication on ENEM 2021 (All 4 Areas + 9 MT Regimes).

Zero hyperparameter changes from Experiments 06-08! Tests whether every single assumption and
result established on 2020 holds out-of-time on brand-new ENEM 2021 microdata:
  1. Exact INEP 2009 scoring engine verification on 2021 official NU_PARAM_A/B/C (MT, CN, CH, LC,
     plus LC English vs. Spanish separately!).
  2. Full-spectrum adversarial stress suite (all 9 regimes P0-P8) on 2021 MT AZUL (N=10,000,
     blind prior-year 2014+2015+2017+2020 item-bank anchor — ZERO 2021 official scores!).
  3. Small-N launch-night sweep (N = 1k, 2k, 5k, 10k, M=5 draws) on 2021 MT under +250 pt bias +
     15% poison and +250 pt bias + 30% kitchen-sink attack.
  4. All-4-areas generalization (MT, CN, CH, LC) under +150/+200 pt bias + 15% poison on 2021!
"""

from __future__ import annotations

import importlib.util
import json
import time
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from scipy.stats import pearsonr, spearmanr

from enemona.data import AREAS, load_area, load_official_params
from enemona.irt import (
    DEFAULT_D,
    PriorConfig,
    ThreePLModel,
    fit_3pl_mml,
    make_normal_quadrature,
    score_eap,
)
from enemona.robust_irt import (
    INEP_2009_SCALE,
    INEP_N_QUAD,
    INEP_QUAD_RANGE,
    dedup_cap_responses,
    fit_3pl_mml_robust,
    piecewise_unwarp_params,
    robust_align_params,
    score_on_inep_scale,
    simulate_biased_poisoned_sample,
)

OUT_DIR = Path("experiments/09_2021_replication")
PRIOR_YEARS = (2014, 2015, 2017, 2020)
N_TEST = 50_000
BASE_SEED = 202109


def _load_mod(name: str, path: str):
    spec = importlib.util.spec_from_file_location(name, path)
    mod = importlib.util.module_from_spec(spec)
    assert spec and spec.loader
    spec.loader.exec_module(mod)
    return mod


def build_prior_bank_through_2020() -> dict[str, dict[str, float]]:
    """Build strictly pre-2021 item-bank quantiles & c priors from 2014, 2015, 2017, 2020."""
    refs: dict[str, dict[str, float]] = {}
    print("Building pre-2021 item-bank references (2014+2015+2017+2020, zero 2021 leakage)...")
    for area in AREAS:
        a_2009, b_2009 = INEP_2009_SCALE[area]
        b_pool, c_pool = [], []
        for yr in PRIOR_YEARS:
            ds = load_area(yr, area)
            if yr == 2020:
                # For 2020 we already have exact official NU_PARAM_B & NU_PARAM_C (pre-2021!)
                items = load_official_params(2020, area, ds.co_prova)
                vi = items.filter(items["string_idx"].is_in(ds.valid_item_indices.tolist()))
                b_pool.append(vi["NU_PARAM_B"].to_numpy())
                c_pool.append(vi["NU_PARAM_C"].to_numpy())
            else:
                idx = np.random.default_rng(1000 + yr).choice(
                    len(ds.scores), size=30_000, replace=False
                )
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
                mu_y = float((y.mean() - b_2009) / a_2009)
                sd_y = float(y.std() / max(a_2009 * th.std(), 1e-6))
                b_pool.append(sd_y * mod.b + mu_y)
                c_pool.append(mod.c)

        b_all = np.concatenate(b_pool)
        c_all = np.concatenate(c_pool)
        q08, q15, q40, q50, q85 = np.quantile(b_all, [0.08, 0.15, 0.40, 0.50, 0.85])
        refs[area] = {
            "q08": round(float(q08), 4),
            "q15": round(float(q15), 4),
            "q40": round(float(q40), 4),
            "q50": round(float(q50), 4),
            "q85": round(float(q85), 4),
            "c_mean": round(float(np.mean(c_all)), 4),
        }
        print(
            f"  {area} pre-2021 bank: q08={q08:+.3f}, q40={q40:+.3f}, "
            f"q50={q50:+.3f}, q85={q85:+.3f}, c_mean={refs[area]['c_mean']:.3f}"
        )
    return refs


def eval_bands(y_true: np.ndarray, y_pred: np.ndarray) -> dict[str, dict[str, float]]:
    err = y_pred - y_true
    ae = np.abs(err)
    bands = {
        "all": np.ones_like(y_true, dtype=bool),
        "lt_650": y_true < 650.0,
        "700_800": (y_true >= 700.0) & (y_true < 800.0),
        "800_900": (y_true >= 800.0) & (y_true < 900.0),
        "900_plus": y_true >= 900.0,
        "top1": y_true >= np.percentile(y_true, 99),
    }
    out = {}
    for k, m in bands.items():
        if np.any(m):
            out[k] = {
                "n": int(m.sum()),
                "mae": round(float(ae[m].mean()), 2),
                "bias": round(float(err[m].mean()), 2),
            }
    return out


def main() -> None:
    t0 = time.perf_counter()
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    e6 = _load_mod("e6_mod", "experiments/06_adversarial_robustness/run.py")
    e8 = _load_mod("e8_mod", "experiments/08_small_n_curve/run.py")

    refs = build_prior_bank_through_2020()
    results: dict[str, dict] = {
        "pre_2021_refs": refs,
        "part1_exact_2021_scoring": {},
        "part2_mt_adversarial": {},
        "part3_mt_small_n": {},
        "part4_all_areas": {},
    }

    # =========================================================================
    # PART 1: Verify INEP's Exact 2009 Scoring Constants Still Hold in 2021!
    # =========================================================================
    print("\n======== PART 1: Verify Exact INEP 2009 Scoring Engine on ENEM 2021 ========")
    grid, w = make_normal_quadrature(INEP_N_QUAD, INEP_QUAD_RANGE[0], INEP_QUAD_RANGE[1])
    areas_2021: dict[str, dict] = {}
    for area in AREAS:
        ds = load_area(2021, area)
        items = load_official_params(2021, area, ds.co_prova)
        vi = items.filter(items["string_idx"].is_in(ds.valid_item_indices.tolist()))
        gab_items = "".join(vi["TX_GABARITO"].to_list())
        gab_pq = "".join(ds.gabarito[i] for i in ds.valid_item_indices)
        assert gab_items == gab_pq, f"2021 {area} gabarito mismatch!"

        a_off = vi["NU_PARAM_A"].to_numpy()
        b_off = vi["NU_PARAM_B"].to_numpy()
        c_off = vi["NU_PARAM_C"].to_numpy()

        rng = np.random.default_rng(BASE_SEED)
        perm = rng.permutation(len(ds.scores))
        te_idx = perm[:N_TEST]
        pool_idx = perm[N_TEST:]
        u_te, m_te, y_te = ds.responses[te_idx], ds.observed_mask[te_idx], ds.scores[te_idx]

        # Test FIXED 2009 constants (learned ONLY from 2020!) directly on 2021!
        off_mod = ThreePLModel(
            a=a_off,
            b=b_off,
            c=c_off,
            theta_grid=grid,
            prior_weights=w,
            d_const=1.0,
            log_likelihood=0.0,
            n_iter=0,
            converged=True,
            max_param_delta=0.0,
        )
        th, _ = score_eap(off_mod, u_te, m_te)
        s_a, s_b = INEP_2009_SCALE[area]
        pred_fixed = s_a * th + s_b
        ae_fixed = np.abs(pred_fixed - y_te)

        # Also check 2021 item-bank quantiles vs pre-2021 ref
        q08_21, q40_21, q50_21, q85_21 = np.quantile(b_off, [0.08, 0.40, 0.50, 0.85])
        entry = {
            "co_prova": ds.co_prova,
            "n_rows": int(len(ds.scores)),
            "n_valid_items": int(ds.responses.shape[1]),
            "score_mean": round(float(ds.scores.mean()), 1),
            "score_sd": round(float(ds.scores.std()), 1),
            "score_p99": round(float(np.percentile(ds.scores, 99)), 1),
            "score_max": round(float(ds.scores.max()), 1),
            "fixed_2009_const_mae": round(float(ae_fixed.mean()), 4),
            "fixed_2009_const_max": round(float(ae_fixed.max()), 4),
            "official_b_q08_q40_q50_q85": [
                round(float(x), 3) for x in (q08_21, q40_21, q50_21, q85_21)
            ],
            "official_c_mean": round(float(c_off.mean()), 3),
        }
        if area == "LC" and "TP_LINGUA" in ds.metadata.columns:
            l_te = ds.metadata["TP_LINGUA"].to_numpy()[te_idx]
            entry["lc_en_mae"] = round(float(ae_fixed[l_te == 0].mean()), 4)
            entry["lc_es_mae"] = round(float(ae_fixed[l_te == 1].mean()), 4)

        results["part1_exact_2021_scoring"][area] = entry
        areas_2021[area] = {
            "ds": ds,
            "a_off": a_off,
            "b_off": b_off,
            "c_off": c_off,
            "u_te": u_te,
            "m_te": m_te,
            "y_te": y_te,
            "pool_idx": pool_idx,
        }
        print(
            f"  2021 {area} (cp={ds.co_prova}, N={len(ds.scores):,}, J={ds.responses.shape[1]}): "
            f"mean={ds.scores.mean():.1f} sd={ds.scores.std():.1f} max={ds.scores.max():.1f} | "
            f"FIXED 2009 scale MAE={entry['fixed_2009_const_mae']:.4f} "
            f"(max={entry['fixed_2009_const_max']:.4f}) | "
            f"b_med={q50_21:+.3f} (ref={refs[area]['q50']:+.3f}), c={c_off.mean():.3f}"
        )

    # =========================================================================
    # PART 2: All 9 Adversarial Scenarios on 2021 MT (M0 vs M2, N=10,000)
    # =========================================================================
    print("\n======== PART 2: 2021 MT Out-of-Time 9 Adversarial Scenarios (N=10,000) ========")
    mt = areas_2021["MT"]
    ref_mt = refs["MT"]
    c_m = ref_mt["c_mean"]
    robust_prior_mt = PriorConfig(
        log_a_mean=0.0,
        log_a_sd=0.45,
        b_mean=0.0,
        b_sd=2.5,
        c_alpha=40.0 * c_m,
        c_beta=40.0 * (1.0 - c_m),
    )

    scenarios = [
        ("P0_clean_plus200", "Clean +200 pt Bias (0% Poison)"),
        ("P1_fake_perfects_20pct", "20% Fake Perfects (42-44/44)"),
        ("P2_bot_spam_25pct", "25% Random + All-Same-Letter Bots"),
        ("P3_wrong_booklet_20pct", "20% Wrong Booklet / Half-Shifted"),
        ("P4_viral_clone_20pct", "20% Viral Cloned Key Templates"),
        ("P5_wishful_flippers_20pct", "20% Wishful-Thinking Flippers"),
        ("P6_bimodal_bias_15pct", "Bimodal Selection Bias + 15% Mix"),
        ("P7_hard_gt750_15pct", "Hard Cutoff >=750 (+265pt) + 15%"),
        ("P8_kitchen_sink_30pct", "Kitchen-Sink 30% Attack (+235pt)"),
    ]

    plot_curves: dict[str, dict[str, np.ndarray]] = {}
    for idx_s, (s_key, s_title) in enumerate(scenarios):
        u_tr, m_tr, _, y_gen = e6.generate_scenario(
            mt["ds"], mt["pool_idx"], s_key, seed=BASE_SEED + idx_s
        )
        shift = float(y_gen.mean() - mt["ds"].scores.mean())

        # M0 Naive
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
            ref_b_center=ref_mt["q50"],
            ref_b_scale=ref_mt["q85"] - ref_mt["q15"],
            trim_quantiles=(0.15, 0.85),
        )
        yp0, _ = score_on_inep_scale("MT", a0, b0, m0.c, mt["u_te"], mt["m_te"])

        # M2 Full Robust + Smooth Piecewise Unwarping (IDENTICAL config to 2020!)
        u_cap, m_cap, _ = dedup_cap_responses(u_tr, m_tr, max_copies=5, seed=BASE_SEED + idx_s)
        rob = fit_3pl_mml_robust(
            u_cap,
            m_cap,
            n_quad=INEP_N_QUAD,
            quad_range=INEP_QUAD_RANGE,
            prior=robust_prior_mt,
            p_perf=0.975,
            split_half_lz_cutoff=-2.2,
            max_iter=85,
            tol=3e-4,
        )
        a2, b2, _, _ = piecewise_unwarp_params(
            rob.model.a * DEFAULT_D,
            rob.model.b,
            ref_b_q08=ref_mt["q08"],
            ref_b_q40=ref_mt["q40"],
            ref_b_q50=ref_mt["q50"],
            ref_b_q85=ref_mt["q85"],
        )
        yp2, _ = score_on_inep_scale("MT", a2, b2, rob.model.c, mt["u_te"], mt["m_te"])

        def _pack(aa, bb, cc, yp):
            return {
                "b_r": round(float(pearsonr(bb, mt["b_off"]).statistic), 4),
                "b_rho": round(float(spearmanr(bb, mt["b_off"]).statistic), 4),
                "b_mae": round(float(np.mean(np.abs(bb - mt["b_off"]))), 4),
                "a_r": round(float(pearsonr(aa, mt["a_off"]).statistic), 4),
                "c_mae": round(float(np.mean(np.abs(cc - mt["c_off"]))), 4),
                "bands": eval_bands(mt["y_te"], yp),
            }

        e0 = _pack(a0, b0, m0.c, yp0)
        e2 = _pack(a2, b2, rob.model.c, yp2)
        results["part2_mt_adversarial"][s_key] = {
            "title": s_title,
            "genuine_mean": round(float(y_gen.mean()), 1),
            "genuine_shift": round(shift, 1),
            "M0_naive": e0,
            "M2_unwarped": e2,
        }
        plot_curves[s_key] = {"yp0": yp0, "yp2": yp2}

        bd0, bd2 = e0["bands"], e2["bands"]
        p900_0 = bd0.get("900_plus", bd0["top1"])
        p900_2 = bd2.get("900_plus", bd2["top1"])
        print(
            f"  {s_key:26s} (shift={shift:+4.0f}) | "
            f"M0 ALL={bd0['all']['mae']:5.1f} 800={bd0['800_900']['mae']:4.1f} "
            f"900+={p900_0['mae']:4.1f} -> "
            f"M2 ALL={bd2['all']['mae']:4.1f} <650={bd2['lt_650']['mae']:4.1f} "
            f"700={bd2['700_800']['mae']:4.1f} 800={bd2['800_900']['mae']:4.1f} "
            f"900+={p900_2['mae']:4.1f} | b_MAE={e2['b_mae']:.3f} a_r={e2['a_r']:.3f}"
        )

    # =========================================================================
    # PART 3: Small-N Sweep on 2021 MT (N = 1k, 2k, 5k, 10k | M=5 draws)
    # =========================================================================
    print("\n======== PART 3: 2021 MT Small-N Curve (1k, 2k, 5k, 10k | M=5 draws) ========")
    for r_key in ("S2_plus250_15pct", "S3_plus250_30pct_kitchen"):
        results["part3_mt_small_n"][r_key] = {}
        print(f"  --- {r_key} ---")
        for n_s in (1_000, 2_000, 5_000, 10_000):
            max_dup = max(2, int(round(0.0005 * n_s)))
            alls, b800s, b900s, bmaes = [], [], [], []
            for d_i in range(5):
                sd = BASE_SEED + 50_000 + n_s + d_i
                u_tr, m_tr = e8.draw_regime_sample(e6, mt["ds"], mt["pool_idx"], n_s, r_key, sd)
                u_cap, m_cap, _ = dedup_cap_responses(u_tr, m_tr, max_copies=max_dup, seed=sd)
                rob = fit_3pl_mml_robust(
                    u_cap,
                    m_cap,
                    n_quad=INEP_N_QUAD,
                    quad_range=INEP_QUAD_RANGE,
                    prior=robust_prior_mt,
                    p_perf=0.975,
                    split_half_lz_cutoff=-2.2,
                    max_iter=80,
                    tol=3e-4,
                )
                a2, b2, _, _ = piecewise_unwarp_params(
                    rob.model.a * DEFAULT_D,
                    rob.model.b,
                    ref_b_q08=ref_mt["q08"],
                    ref_b_q40=ref_mt["q40"],
                    ref_b_q50=ref_mt["q50"],
                    ref_b_q85=ref_mt["q85"],
                )
                yp2, _ = score_on_inep_scale("MT", a2, b2, rob.model.c, mt["u_te"], mt["m_te"])
                bd = eval_bands(mt["y_te"], yp2)
                alls.append(bd["all"]["mae"])
                b800s.append(bd["800_900"]["mae"])
                b900s.append(bd.get("900_plus", bd["top1"])["mae"])
                bmaes.append(float(np.mean(np.abs(b2 - mt["b_off"]))))
            ent = {
                "all_mae": round(float(np.mean(alls)), 2),
                "mae_800_900": round(float(np.mean(b800s)), 2),
                "mae_900_plus": round(float(np.mean(b900s)), 2),
                "b_mae": round(float(np.mean(bmaes)), 3),
            }
            results["part3_mt_small_n"][r_key][str(n_s)] = ent
            print(
                f"    N={n_s:6,d} | ALL={ent['all_mae']:4.1f} | "
                f"800-900={ent['mae_800_900']:4.1f} | 900+={ent['mae_900_plus']:4.1f} | "
                f"b_MAE={ent['b_mae']:.3f}"
            )

    # =========================================================================
    # PART 4: All 4 Areas on 2021 (N=10,000, Severe Bias + 15% Poison)
    # =========================================================================
    print("\n======== PART 4: All 4 ENEM 2021 Areas (N=10,000, Severe Bias + 15% Poison) ========")
    for area in AREAS:
        da = areas_2021[area]
        rf = refs[area]
        pr_a = PriorConfig(
            log_a_mean=0.0,
            log_a_sd=0.45,
            b_mean=0.0,
            b_sd=2.5,
            c_alpha=40.0 * rf["c_mean"],
            c_beta=40.0 * (1.0 - rf["c_mean"]),
        )
        samp = simulate_biased_poisoned_sample(
            da["ds"],
            da["pool_idx"],
            n_samples=10_000,
            bias_gamma_theta=2.8,
            bias_gamma_ses=0.6,
            bias_center_pct=85.0,
            poison_rate=0.15,
            poison_mix=(0.40, 0.35, 0.25),
            seed=BASE_SEED + 800 + AREAS.index(area),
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
        a0, b0, _, _ = robust_align_params(
            m0.a * DEFAULT_D,
            m0.b,
            ref_b_center=rf["q50"],
            ref_b_scale=rf["q85"] - rf["q15"],
            trim_quantiles=(0.15, 0.85),
        )
        yp0, _ = score_on_inep_scale(area, a0, b0, m0.c, da["u_te"], da["m_te"])

        u_cap, m_cap, _ = dedup_cap_responses(
            samp.responses, samp.observed_mask, max_copies=5, seed=BASE_SEED
        )
        rob = fit_3pl_mml_robust(
            u_cap,
            m_cap,
            n_quad=INEP_N_QUAD,
            quad_range=INEP_QUAD_RANGE,
            prior=pr_a,
            p_perf=0.975,
            split_half_lz_cutoff=-2.2,
            max_iter=85,
            tol=3e-4,
        )
        a2, b2, _, _ = piecewise_unwarp_params(
            rob.model.a * DEFAULT_D,
            rob.model.b,
            ref_b_q08=rf["q08"],
            ref_b_q40=rf["q40"],
            ref_b_q50=rf["q50"],
            ref_b_q85=rf["q85"],
        )
        yp2, _ = score_on_inep_scale(area, a2, b2, rob.model.c, da["u_te"], da["m_te"])
        # Oracle-aligned M2 to separate pure item calibration from cross-year exam difficulty drift
        q08_o, q40_o, q50_o, q85_o = np.quantile(da["b_off"], [0.08, 0.40, 0.50, 0.85])
        a2_o, b2_o, _, _ = piecewise_unwarp_params(
            rob.model.a * DEFAULT_D,
            rob.model.b,
            ref_b_q08=float(q08_o),
            ref_b_q40=float(q40_o),
            ref_b_q50=float(q50_o),
            ref_b_q85=float(q85_o),
        )
        yp2_o, _ = score_on_inep_scale(area, a2_o, b2_o, rob.model.c, da["u_te"], da["m_te"])

        bd0, bd2, bdo = (
            eval_bands(da["y_te"], yp0),
            eval_bands(da["y_te"], yp2),
            eval_bands(da["y_te"], yp2_o),
        )
        results["part4_all_areas"][area] = {
            "shift": round(float(samp.genuine_scores.mean() - da["ds"].scores.mean()), 1),
            "M0_all_mae": bd0["all"]["mae"],
            "M0_top1_mae": bd0["top1"]["mae"],
            "M2_blind_all_mae": bd2["all"]["mae"],
            "M2_blind_top1_mae": bd2["top1"]["mae"],
            "M2_oracle_all_mae": bdo["all"]["mae"],
            "M2_oracle_top1_mae": bdo["top1"]["mae"],
            "M2_b_r": round(float(pearsonr(b2, da["b_off"]).statistic), 4),
            "M2_b_mae": round(float(np.mean(np.abs(b2 - da["b_off"]))), 4),
            "M2_a_r": round(float(pearsonr(a2, da["a_off"]).statistic), 4),
        }
        r4 = results["part4_all_areas"][area]
        print(
            f"  2021 {area} (shift={r4['shift']:+5.1f}) | "
            f"M0 ALL={r4['M0_all_mae']:5.1f} Top1={r4['M0_top1_mae']:4.1f} -> "
            f"M2 Blind ALL={r4['M2_blind_all_mae']:4.1f} Top1={r4['M2_blind_top1_mae']:4.1f} "
            f"(Oracle ALL={r4['M2_oracle_all_mae']:4.1f} Top1={r4['M2_oracle_top1_mae']:4.1f}) | "
            f"b_r={r4['M2_b_r']:.3f} a_r={r4['M2_a_r']:.3f}"
        )

    (OUT_DIR / "metrics.json").write_text(json.dumps(results, indent=2))

    # Plot: 3x3 Full-spectrum error on brand-new 2021 MT (M0 vs M2)
    edges = np.arange(400.0, 961.0, 25.0)
    fig, axes = plt.subplots(3, 3, figsize=(15, 11.5), sharex=True, sharey=True)
    for ax, (s_key, s_title) in zip(axes.flat, scenarios, strict=True):
        pc = plot_curves[s_key]
        c0, b0_c, _ = e6.binned_error_curve(mt["y_te"], pc["yp0"], edges)
        c2, b2_c, m2_c = e6.binned_error_curve(mt["y_te"], pc["yp2"], edges)

        ax.axhline(0.0, color="black", lw=0.9, ls="--", alpha=0.6)
        ax.axvspan(750, 960, color="#e8f4f8", alpha=0.55)
        ax.plot(c0, b0_c, color="#d62728", lw=1.8, alpha=0.85, label="M0: Original Naive")
        ax.plot(c2, b2_c, color="#1f77b4", lw=2.3, label="M2: Robust + Piecewise Unwarped")
        ax.fill_between(c2, b2_c - m2_c, b2_c + m2_c, color="#1f77b4", alpha=0.14)

        bd0 = results["part2_mt_adversarial"][s_key]["M0_naive"]["bands"]
        bd2 = results["part2_mt_adversarial"][s_key]["M2_unwarped"]["bands"]
        ax.set_title(
            f"{s_title}\nALL: {bd0['all']['mae']:.0f}->{bd2['all']['mae']:.0f} | "
            f"800-900: {bd0['800_900']['mae']:.0f}->{bd2['800_900']['mae']:.0f}",
            fontsize=8.8,
        )
        ax.set_ylim(-85, 85)
        ax.set_xlim(400, 960)
        ax.grid(alpha=0.25)

    axes[0, 0].legend(fontsize=8, loc="lower left")
    for ax in axes[2, :]:
        ax.set_xlabel("Official 2021 NU_NOTA_MT")
    for ax in axes[:, 0]:
        ax.set_ylabel("Signed Error: Pred - Official (pts)")
    fig.suptitle(
        "OUT-OF-TIME REPLICATION — ENEM 2021 MT: M0 Naive vs. M2 Final Pipeline\n"
        "(Zero 2021 official scores; zero hyperparameter changes from 2020)",
        fontsize=11.5,
    )
    fig.tight_layout()
    fig.savefig(OUT_DIR / "2021_mt_replication_curves.png", dpi=150)
    plt.close(fig)
    print(f"\nCompleted Experiment 09 in {time.perf_counter() - t0:.1f}s. Saved to {OUT_DIR}/")


if __name__ == "__main__":
    main()
