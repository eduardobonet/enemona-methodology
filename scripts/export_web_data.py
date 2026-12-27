"""Export compact data assets for the Enemona interactive PWA.

Generates:
1. web/public/data/experiments.json — compact structured metrics for ALL 18 experiments (Exp 01–18)
2. web/public/data/enem_2021_mt_25k.bin — 25,000 real ENEM 2021 MT students (8 bytes/student = 200 KB)
3. web/public/data/enem_2021_mt_meta.json — official 2021 MT 3PL parameters + causal 2020 MT prior stats
"""

from __future__ import annotations

import json
from pathlib import Path
from typing import Any

import numpy as np
import polars as pl

from enemona.robust_irt import INEP_2009_SCALE, score_on_inep_scale

ROOT = Path(__file__).resolve().parent.parent
OUT_DIR = ROOT / "web" / "public" / "data"
N_SAMPLE = 25_000
SEED = 42


def _load_json(rel: str) -> Any:
    return json.loads((ROOT / rel).read_text())


def export_experiments() -> None:
    m01 = _load_json("experiments/01_2017_single_color_baseline/metrics.json")
    m02 = _load_json("experiments/02_tail_correction/metrics.json")
    m03 = _load_json("experiments/03_cross_year_stability/metrics.json")
    m04 = _load_json("experiments/04_biased_poisoned_recovery/metrics.json")
    m05 = _load_json("experiments/05_extreme_mt_bias_250/metrics.json")
    m06 = _load_json("experiments/06_adversarial_robustness/metrics.json")
    m07 = _load_json("experiments/07_lower_tail_correction/metrics.json")
    m08 = _load_json("experiments/08_small_n_curve/metrics.json")
    m09 = _load_json("experiments/09_2021_replication/metrics.json")
    m10 = _load_json("experiments/10_hardened_2021_validation/metrics.json")
    m11 = _load_json("experiments/11_sliding_window_prior/metrics.json")
    m12 = _load_json("experiments/12_2015_vs_2026_comparison/metrics.json")
    m13 = _load_json("experiments/13_monotonicity_consistency/metrics.json")
    m14 = _load_json("experiments/14_selection_assumption_sensitivity/metrics.json")
    m15 = _load_json("experiments/15_robustness_cv_ablation/metrics.json")
    m16 = _load_json("experiments/16_multiyear_2018_2021_validation/metrics.json")
    m17 = _load_json("experiments/17_lean_adaptive_m3_validation/metrics.json")
    m18 = _load_json("experiments/18_upper_tail_skew_prior/metrics.json")

    # Exp 01: Normal MML across 4 areas and sample sizes (10k, 50k, 100k)
    exp01 = [
        {
            "area": r["area"],
            "n_train": r["n_train"],
            "fit_sec": round(r["fit_sec"], 2),
            "mae": round(r["ols"]["mae"], 2),
            "median_ae": round(r["ols"]["median_ae"], 2),
            "r2": round(r["ols"]["r2"], 4),
        }
        for r in m01
        if r.get("density") == "normal"
    ]

    # Exp 02: Tail correction methods on 2017 MT
    exp02_keys = [
        "M0_normal_eap",
        "M2_joint_skewnorm_mml",
        "M3_fixed_shape_skewnorm_mml",
        "M4_normal_eap_quantile_map",
    ]
    exp02 = {
        area: {
            k: {
                "mae": round(m02[area]["methods"][k]["mae"], 2),
                "top1_mae": round(m02[area]["methods"][k].get("top1_mae", m02[area]["methods"][k].get("top10_mae", 0)), 2),
                "p95_ae": round(m02[area]["methods"][k]["p95_ae"], 2),
            }
            for k in exp02_keys
            if k in m02[area]["methods"]
        }
        for area in ["MT", "CN", "CH", "LC"]
    }

    # Exp 03: Exact 2020 INEP scoring reproduction across 4 areas
    exp03 = {
        area: {
            "slope": round(m03["official_2020_audit"][area]["exact_scoring_reproduction"]["inep_slope_2009"], 3),
            "intercept": round(m03["official_2020_audit"][area]["exact_scoring_reproduction"]["inep_intercept_2009"], 3),
            "mae": round(m03["official_2020_audit"][area]["exact_scoring_reproduction"]["mae"], 4),
            "max_ae": round(m03["official_2020_audit"][area]["exact_scoring_reproduction"]["max_ae"], 4),
            "b_r": round(m03["official_2020_audit"][area]["param_recovery_vs_official"]["b_pearson_r"], 3),
        }
        for area in ["MT", "CN", "CH", "LC"]
    }

    # Exp 04: Biased + poisoned recovery across 4 areas (R2 severe bias + 15% poison)
    exp04 = {
        area: {
            "m0_mae": round(m04["part3_all_areas"][area]["R2_sev_bias_15pct_poison"]["M0_naive"]["blind_bank_aligned"]["score_mae"], 1),
            "m0_top1": round(m04["part3_all_areas"][area]["R2_sev_bias_15pct_poison"]["M0_naive"]["blind_bank_aligned"]["top1_mae"], 1),
            "m3_mae": round(m04["part3_all_areas"][area]["R2_sev_bias_15pct_poison"]["M3_mixture_hist_prior"]["blind_bank_aligned"]["score_mae"], 1),
            "m3_top1": round(m04["part3_all_areas"][area]["R2_sev_bias_15pct_poison"]["M3_mixture_hist_prior"]["blind_bank_aligned"]["top1_mae"], 1),
            "m3_a_r": round(m04["part3_all_areas"][area]["R2_sev_bias_15pct_poison"]["M3_mixture_hist_prior"]["blind_bank_aligned"]["a_r"], 3),
            "m0_a_r": round(m04["part3_all_areas"][area]["R2_sev_bias_15pct_poison"]["M0_naive"]["blind_bank_aligned"]["a_r"], 3),
        }
        for area in ["MT", "CN", "CH", "LC"]
    }

    # Exp 05: Bias ladder B0..B4 on 2020 MT
    exp05 = []
    for k, cell in m05["part1_bias_ladder"].items():
        meth = cell["methods"]
        exp05.append(
            {
                "key": k,
                "shift": round(cell["genuine_shift"], 1),
                "m0_mae": round(meth["M0_naive_blind"]["bands"]["all"]["mae"], 1),
                "m4_mae": round(meth["M4_upper_blind"]["bands"]["all"]["mae"], 1),
                "m0_top1": round(meth["M0_naive_blind"]["bands"]["900_975"]["mae"], 1),
                "m4_top1": round(meth["M4_upper_blind"]["bands"]["900_975"]["mae"], 1),
            }
        )

    # Exp 06 & Exp 07: Adversarial scenarios on 2020 MT (comparing M0, M1 linear, M2 unwarped)
    exp06 = []
    for k, sc in m06["scenarios"].items():
        exp06.append(
            {
                "key": k,
                "title": sc["title"],
                "m0_all": round(sc["M0_naive"]["bands"]["all"]["mae"], 1),
                "m1_all": round(sc["M1_robust"]["bands"]["all"]["mae"], 1),
                "m1_500_700": round(sc["M1_robust"]["bands"]["500_700"]["mae"], 1),
                "m1_900_975": round(sc["M1_robust"]["bands"]["900_975"]["mae"], 1),
            }
        )

    exp07 = []
    for k, sc in m07["scenarios"].items():
        exp07.append(
            {
                "key": k,
                "title": sc["title"],
                "m0_all": round(sc["M0_naive"]["bands"]["all"]["mae"], 1),
                "m1_all": round(sc["M1_linear"]["bands"]["all"]["mae"], 1),
                "m2_all": round(sc["M2_unwarped"]["bands"]["all"]["mae"], 1),
                "m2_900": round(sc["M2_unwarped"]["bands"]["900_975"]["mae"], 1),
            }
        )

    # Exp 08: Small-N scaling curve on 2020 MT
    exp08 = {
        reg: {
            "title": m08["regimes"][reg]["title"],
            "points": [
                {
                    "n": int(n_str),
                    "m0_all": round(cell["m0_all_mae"], 1),
                    "m2_all": round(cell["m2_all_mae"], 1),
                    "m2_all_sd": round(cell["m2_all_sd"], 1),
                    "m2_900": round(cell["m2_900_mae"], 1),
                    "ci95_b_easy": round(cell["ci95_b_easy"], 2),
                    "ci95_b_hard": round(cell["ci95_b_hard"], 2),
                }
                for n_str, cell in sorted(m08["regimes"][reg]["by_n"].items(), key=lambda kv: int(kv[0]))
            ],
        }
        for reg in m08["regimes"]
    }

    # Exp 09: First 2021 out-of-time replication across 4 areas
    exp09 = {
        area: {
            "shift": round(m09["part4_all_areas"][area]["shift"], 1),
            "m0_all": round(m09["part4_all_areas"][area]["M0_all_mae"], 1),
            "m2_blind_all": round(m09["part4_all_areas"][area]["M2_blind_all_mae"], 1),
            "m2_oracle_all": round(m09["part4_all_areas"][area]["M2_oracle_all_mae"], 1),
            "m2_blind_top1": round(m09["part4_all_areas"][area]["M2_blind_top1_mae"], 1),
        }
        for area in ["MT", "CN", "CH", "LC"]
    }

    # Exp 10: Fair 4-way ablation + 5 adaptive adversaries on 2021 MT
    exp10_ablation = []
    for k in ["S0_SRS", "P0_Clean_Bias", "P1_Mixed_15", "P2_FakePerf_15", "P3_Spam_20", "P4_WrongBook_15", "P8_ViralClone_10"]:
        if k not in m10["part2_fair_ablation_2021_mt"]:
            continue
        c = m10["part2_fair_ablation_2021_mt"][k]
        exp10_ablation.append(
            {
                "key": k,
                "m0_lin": round(c["M0_linear"]["blind"]["ALL_mae"], 1),
                "m0_unw": round(c["M0_unwarped"]["blind"]["ALL_mae"], 1),
                "m2_blind": round(c["M2_full"]["blind"]["ALL_mae"], 1),
                "m2_oracle": round(c["M2_full"]["oracle"]["ALL_mae"], 1),
                "m2_top1": round(c["M2_full"]["blind"]["Top1pct_mae"], 1),
            }
        )

    exp10_adaptive = []
    for k in ["A1_Varied_Trolls_35_41", "A2_Tweaked_Clones_2_4bit", "A3_Partial_Abandon_Last15", "A4_Real_Amarela_In_Azul_15", "A5_Wrong_Provisional_Key_2"]:
        if k not in m10["part3_adaptive_adversaries_2021_mt"]:
            continue
        c = m10["part3_adaptive_adversaries_2021_mt"][k]
        exp10_adaptive.append(
            {
                "key": k,
                "m0_unw": round(c["M0_unwarped"]["blind"]["ALL_mae"], 1),
                "m2_blind": round(c["M2_full"]["blind"]["ALL_mae"], 1),
                "m2_top1": round(c["M2_full"]["blind"]["Top1pct_mae"], 1),
            }
        )

    # Exp 11: Gapped 3-edition historical banks on 2021 S2_Sev_15pct
    exp11 = {
        area: {
            "single_2020": round(m11["part2_enem_2021_banks"]["all_4_areas"][area]["S2_Sev_15pct"]["Single_2020_Lag1"]["ALL_mae"], 1),
            "bank_3ed": round(m11["part2_enem_2021_banks"]["all_4_areas"][area]["S2_Sev_15pct"]["Bank3Ed_15_17_20"]["ALL_mae"], 1),
            "single_2017_lag4": round(m11["part2_enem_2021_banks"]["all_4_areas"][area]["S2_Sev_15pct"]["Single_2017_Lag4"]["ALL_mae"], 1),
            "oracle": round(m11["part2_enem_2021_banks"]["all_4_areas"][area]["S2_Sev_15pct"]["Oracle_2021"]["ALL_mae"], 1),
        }
        for area in ["MT", "CN", "CH", "LC"]
    }

    # Exp 13: Dominance monotonicity audit
    exp13 = {
        "flips": {
            area: {
                "n_flips": m13["part1_single_bit_flips"][area]["enemona_m2_blind"]["n_flips"],
                "inversions": m13["part1_single_bit_flips"][area]["enemona_m2_blind"]["raw_inversions_lt0"],
                "pass_pct": m13["part1_single_bit_flips"][area]["enemona_m2_blind"]["raw_strict_pass_pct"],
                "median_delta": round(m13["part1_single_bit_flips"][area]["enemona_m2_blind"]["delta_median"], 2),
            }
            for area in ["MT", "CN", "CH", "LC"]
        },
        "real_pairs": m13["part2_real_2021_mt_pairs"],
    }

    # Exp 14: Selection assumption sensitivity (9 key regimes on 2021 MT & LC)
    exp14_keys = [
        "gamma_0x",
        "gamma_0.5x",
        "baseline_1x",
        "gamma_2x",
        "gamma_neg1x",
        "struct_middle_only",
        "struct_bimodal",
        "struct_private_only",
        "struct_public_only",
    ]
    exp14 = {
        area: [
            {
                "key": k,
                "label": m14["results"][area][k]["short_label"],
                "bias": round(m14["results"][area][k]["genuine_bias_pts"], 1),
                "b_r": round(m14["results"][area][k]["b_r_m2"], 3),
                "m2_blind": round(m14["results"][area][k]["models"]["m2_uw_3ed"]["mae"], 1),
                "m2_oracle": round(m14["results"][area][k]["models"]["m2_uw_oracle"]["mae"], 1),
                "m0_lin": round(m14["results"][area][k]["models"]["m0_lin_3ed"]["mae"], 1),
            }
            for k in exp14_keys
            if k in m14["results"][area]
        ]
        for area in ["MT", "LC"]
    }

    # Exp 15: 5-fold CV leave-one-out delta_mae across 4 areas and 4 scales
    exp15_techs = ["MixEM", "Unwarp", "c_prior", "Dedup", "Split-lz"]
    exp15 = {
        area: {
            sc: {
                tech: round(m15["results"][area][sc]["oracle"]["deltas"][tech]["delta_mae"], 2)
                for tech in exp15_techs
            }
            for sc in ["0x", "0.5x", "1x", "2x"]
        }
        for area in ["MT", "CN", "CH", "LC"]
    }

    # Exp 16: Multi-year 2018-2021 causal validation (Exam Night across 4 years x 4 areas)
    exp16 = {
        str(y): {
            area: {
                "bonet": round(m16["eval"][str(y)][area]["exam_night"]["models"]["bonet_2015"]["mae"], 1),
                "m2_win3": round(m16["eval"][str(y)][area]["exam_night"]["models"]["m2_win3_recent"]["mae"], 1),
                "m2_oracle": round(m16["eval"][str(y)][area]["exam_night"]["models"]["m2_oracle"]["mae"], 1),
                "srs_bonet": round(m16["eval"][str(y)][area]["srs"]["models"]["bonet_2015"]["mae"], 1),
                "srs_m2": round(m16["eval"][str(y)][area]["srs"]["models"]["m2_win3_recent"]["mae"], 1),
            }
            for area in ["MT", "CN", "CH", "LC"]
        }
        for y in m16["target_years"]
    }

    # Exp 18: Upper-tail skew prior (param audit + 4-year grid)
    exp18 = {
        "param_audit_mt": {
            y: {
                k: {
                    "ge850_mae": round(v["ge850_mae"], 1),
                    "ge850_bias": round(v["ge850_bias"], 1),
                    "c_err_mid": round(v["c_err_mid"], 3),
                    "perf_44_survival": round(v["perf_44_survival"] * 100, 1),
                }
                for k, v in m18["param_audit_mt"][y].items()
            }
            for y in ["2020", "2021"]
        },
        "grid_4yr": {
            sc: {
                "base_oracle_top1": round(
                    float(np.mean([m18["multiyear_grid"][str(y)][a][sc]["m3_base_oracle"]["top1_mae"] for y in [2018, 2019, 2020, 2021] for a in ["MT", "CN", "CH", "LC"]])),
                    1,
                ),
                "skew_oracle_top1": round(
                    float(np.mean([m18["multiyear_grid"][str(y)][a][sc]["m3_skew_oracle"]["top1_mae"] for y in [2018, 2019, 2020, 2021] for a in ["MT", "CN", "CH", "LC"]])),
                    1,
                ),
                "base_blind_top1": round(
                    float(np.mean([m18["multiyear_grid"][str(y)][a][sc]["m3_base_blind"]["top1_mae"] for y in [2018, 2019, 2020, 2021] for a in ["MT", "CN", "CH", "LC"]])),
                    1,
                ),
                "skew_blind_top1": round(
                    float(np.mean([m18["multiyear_grid"][str(y)][a][sc]["m3_skew_blind"]["top1_mae"] for y in [2018, 2019, 2020, 2021] for a in ["MT", "CN", "CH", "LC"]])),
                    1,
                ),
            }
            for sc in ["0x", "0.5x", "1x", "2x"]
        },
    }

    payload = {
        "exp01": exp01,
        "exp02": exp02,
        "exp03": exp03,
        "exp04": exp04,
        "exp05": exp05,
        "exp06": exp06,
        "exp07": exp07,
        "exp08": exp08,
        "exp09": exp09,
        "exp10": {"ablation": exp10_ablation, "adaptive": exp10_adaptive},
        "exp11": exp11,
        "exp12": {
            "n_seeds": m12["n_seeds"],
            "srs": m12["srs"],
            "biased_poisoned": m12["biased_poisoned"],
            "consistent_exam_night_ratios": m12["consistent_exam_night_ratios"],
        },
        "exp13": exp13,
        "exp14": exp14,
        "exp15": exp15,
        "exp16": exp16,
        "exp17": {
            "target_years": m17["target_years"],
            "areas": m17["areas"],
            "n_seeds": m17["n_seeds"],
            "avg_fit_sec_m2": m17["avg_fit_sec_m2"],
            "avg_fit_sec_m3": m17["avg_fit_sec_m3"],
            "avg_speedup_m3_vs_m2": m17["avg_speedup_m3_vs_m2"],
            "eval": m17["eval"],
            "structural_2021": m17["structural_2021"],
        },
        "exp18": exp18,
    }
    out_path = OUT_DIR / "experiments.json"

    def _clean_nan(obj: Any) -> Any:
        if isinstance(obj, float) and (np.isnan(obj) or np.isinf(obj)):
            return None
        if isinstance(obj, dict):
            return {k: _clean_nan(v) for k, v in obj.items()}
        if isinstance(obj, list):
            return [_clean_nan(v) for v in obj]
        return obj

    out_path.write_text(json.dumps(_clean_nan(payload), separators=(",", ":"), allow_nan=False))
    print(f"Wrote {out_path} ({out_path.stat().st_size / 1024:.1f} KB)")


def _load_official_mt_items(year: int, co_prova: int) -> pl.DataFrame:
    items_path = ROOT / f"parsed_data/{year}/ITENS_PROVA_{year}.csv"
    df = pl.read_csv(items_path, separator=";", encoding="latin1", infer_schema_length=10000)
    return (
        df.filter(
            (pl.col("CO_PROVA") == co_prova)
            & (pl.col("SG_AREA") == "MT")
            & (pl.col("IN_ITEM_ABAN") == 0)
            & pl.col("NU_PARAM_A").is_not_null()
            & pl.col("NU_PARAM_B").is_not_null()
            & pl.col("NU_PARAM_C").is_not_null()
        )
        .sort("CO_POSICAO")
        .select(["CO_POSICAO", "CO_ITEM", "TX_GABARITO", "NU_PARAM_A", "NU_PARAM_B", "NU_PARAM_C"])
    )


def export_2021_mt_dataset() -> None:
    parquet_path = ROOT / "parsed_data/2021/enem_2021_mt_single_899.parquet"
    df = pl.read_parquet(parquet_path).filter(pl.col("NU_NOTA").is_not_null() & (pl.col("NU_NOTA") > 0))

    items_2021 = _load_official_mt_items(2021, 899)
    min_pos = int(items_2021["CO_POSICAO"].min())
    active_offsets = [int(p) - min_pos for p in items_2021["CO_POSICAO"].to_list()]
    a_true = items_2021["NU_PARAM_A"].to_numpy().astype(np.float64)
    b_true = items_2021["NU_PARAM_B"].to_numpy().astype(np.float64)
    c_true = items_2021["NU_PARAM_C"].to_numpy().astype(np.float64)
    n_items = len(active_offsets)

    rng = np.random.default_rng(SEED)
    idx = rng.choice(df.height, size=N_SAMPLE, replace=False)
    idx.sort()
    sub = df[idx]

    resps = sub["TX_RESPOSTAS"].to_list()
    gabs = sub["TX_GABARITO"].to_list()
    scores = sub["NU_NOTA"].to_numpy().astype(np.float64)

    u = np.zeros((N_SAMPLE, n_items), dtype=np.uint8)
    for i, (r, g) in enumerate(zip(resps, gabs)):
        for j, off in enumerate(active_offsets):
            if r[off] == g[off]:
                u[i, j] = 1

    pred_scores, _ = score_on_inep_scale("MT", a_true, b_true, c_true, u.astype(np.float64))
    mae_verify = float(np.mean(np.abs(pred_scores - scores)))
    print(f"Verified exact INEP 2009 EAP on 25k sample: MAE = {mae_verify:.4f} pts")
    assert mae_verify < 0.2

    buf = np.zeros((N_SAMPLE, 8), dtype=np.uint8)
    for j in range(n_items):
        buf[:, j // 8] |= u[:, j] << (j % 8)

    scores_u16 = np.clip(np.round(scores * 10.0), 0, 65535).astype(np.uint16)
    buf[:, 6] = (scores_u16 & 0xFF).astype(np.uint8)
    buf[:, 7] = ((scores_u16 >> 8) & 0xFF).astype(np.uint8)

    bin_path = OUT_DIR / "enem_2021_mt_25k.bin"
    bin_path.write_bytes(buf.tobytes())
    print(f"Wrote {bin_path} ({bin_path.stat().st_size / 1024:.1f} KB)")

    items_2020_all = pl.read_csv(
        ROOT / "parsed_data/2020/ITENS_PROVA_2020.csv",
        separator=";",
        encoding="latin1",
        infer_schema_length=10000,
    )
    mt_2020_prov = (
        items_2020_all.filter(
            (pl.col("SG_AREA") == "MT")
            & (pl.col("IN_ITEM_ABAN") == 0)
            & pl.col("NU_PARAM_B").is_not_null()
        )
        .group_by("CO_PROVA")
        .len()
        .sort("len", descending=True)["CO_PROVA"][0]
    )
    items_2020 = _load_official_mt_items(2020, int(mt_2020_prov))
    b_2020 = items_2020["NU_PARAM_B"].to_numpy().astype(np.float64)
    a_2020 = items_2020["NU_PARAM_A"].to_numpy().astype(np.float64)
    c_2020 = items_2020["NU_PARAM_C"].to_numpy().astype(np.float64)

    slope, intercept = INEP_2009_SCALE["MT"]
    meta = {
        "year": 2021,
        "area": "MT",
        "co_prova": 899,
        "n_students": N_SAMPLE,
        "n_items": n_items,
        "record_bytes": 8,
        "inep_scale": {"slope": slope, "intercept": intercept},
        "population_stats": {
            "mean_score": round(float(np.mean(scores)), 2),
            "sd_score": round(float(np.std(scores)), 2),
            "p99_score": round(float(np.percentile(scores, 99)), 2),
        },
        "prior_2020_bank": {
            "n_items": len(b_2020),
            "b_mean": round(float(np.mean(b_2020)), 4),
            "b_sd": round(float(np.std(b_2020)), 4),
            "b_q25": round(float(np.percentile(b_2020, 25)), 4),
            "b_q50": round(float(np.percentile(b_2020, 50)), 4),
            "b_q75": round(float(np.percentile(b_2020, 75)), 4),
            "log_a_mean": round(float(np.mean(np.log(np.clip(a_2020, 0.05, 10.0)))), 4),
            "c_mean": round(float(np.mean(c_2020)), 4),
        },
        "items": [
            {
                "idx": j,
                "pos": int(items_2021["CO_POSICAO"][j]),
                "co_item": int(items_2021["CO_ITEM"][j]),
                "a": round(float(a_true[j]), 5),
                "b": round(float(b_true[j]), 5),
                "c": round(float(c_true[j]), 5),
                "p_correct": round(float(np.mean(u[:, j])), 4),
            }
            for j in range(n_items)
        ],
    }
    meta_path = OUT_DIR / "enem_2021_mt_meta.json"
    meta_path.write_text(json.dumps(meta, separators=(",", ":")))
    print(f"Wrote {meta_path} ({meta_path.stat().st_size / 1024:.1f} KB)")


if __name__ == "__main__":
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    export_experiments()
    export_2021_mt_dataset()
