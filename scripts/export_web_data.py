"""Export compact data assets for the Enemona interactive PWA.

Generates:
1. web/public/data/experiments.json — compact structured metrics for Exp 12 & Exp 17
2. web/public/data/enem_2021_mt_25k.bin — 25,000 real ENEM 2021 MT students (8 bytes/student = 200 KB)
3. web/public/data/enem_2021_mt_meta.json — official 2021 MT 3PL parameters + causal 2020 MT prior stats
"""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import polars as pl

from enemona.robust_irt import INEP_2009_SCALE, score_on_inep_scale

ROOT = Path(__file__).resolve().parent.parent
OUT_DIR = ROOT / "web" / "public" / "data"
N_SAMPLE = 25_000
SEED = 42


def export_experiments() -> None:
    m12 = json.loads((ROOT / "experiments/12_2015_vs_2026_comparison/metrics.json").read_text())
    m17 = json.loads((ROOT / "experiments/17_lean_adaptive_m3_validation/metrics.json").read_text())

    payload = {
        "exp12": {
            "n_seeds": m12["n_seeds"],
            "srs": m12["srs"],
            "biased_poisoned": m12["biased_poisoned"],
            "consistent_exam_night_ratios": m12["consistent_exam_night_ratios"],
        },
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
    }
    out_path = OUT_DIR / "experiments.json"
    out_path.write_text(json.dumps(payload, separators=(",", ":")))
    print(f"Wrote {out_path} ({out_path.stat().st_size / 1024:.1f} KB)")


def _load_official_mt_items(year: int, co_prova: int) -> pl.DataFrame:
    items_path = ROOT / f"parsed_data/{year}/ITENS_PROVA_{year}.csv"
    df = pl.read_csv(items_path, separator=";", encoding="latin1", infer_schema_length=10000)
    sub = (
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
    return sub


def export_2021_mt_dataset() -> None:
    parquet_path = ROOT / "parsed_data/2021/enem_2021_mt_single_899.parquet"
    df = pl.read_parquet(parquet_path).filter(pl.col("NU_NOTA").is_not_null() & (pl.col("NU_NOTA") > 0))

    items_2021 = _load_official_mt_items(2021, 899)
    # CO_POSICAO for MT is 136..180 (0-based index = CO_POSICAO - 136)
    min_pos = int(items_2021["CO_POSICAO"].min())
    active_offsets = [int(p) - min_pos for p in items_2021["CO_POSICAO"].to_list()]
    a_true = items_2021["NU_PARAM_A"].to_numpy().astype(np.float64)
    b_true = items_2021["NU_PARAM_B"].to_numpy().astype(np.float64)
    c_true = items_2021["NU_PARAM_C"].to_numpy().astype(np.float64)
    n_items = len(active_offsets)
    assert n_items <= 48, f"Expected <= 48 items, got {n_items}"

    # Sample N_SAMPLE students deterministically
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

    # Verify exact INEP 2009 EAP score reconstruction on the exported 25k sample
    pred_scores, _ = score_on_inep_scale("MT", a_true, b_true, c_true, u.astype(np.float64))
    mae_verify = float(np.mean(np.abs(pred_scores - scores)))
    print(f"Verified exact INEP 2009 EAP on 25k sample: MAE = {mae_verify:.4f} pts")
    assert mae_verify < 0.2, f"Unexpected verification MAE: {mae_verify}"

    # Pack into 8 bytes per student:
    # bytes 0..5: 48-bit little-endian bitmask of item responses (bits 0..n_items-1)
    # bytes 6..7: uint16 little-endian round(NU_NOTA * 10)
    buf = np.zeros((N_SAMPLE, 8), dtype=np.uint8)
    for j in range(n_items):
        byte_idx = j // 8
        bit_idx = j % 8
        buf[:, byte_idx] |= (u[:, j] << bit_idx)

    scores_u16 = np.clip(np.round(scores * 10.0), 0, 65535).astype(np.uint16)
    buf[:, 6] = (scores_u16 & 0xFF).astype(np.uint8)
    buf[:, 7] = ((scores_u16 >> 8) & 0xFF).astype(np.uint8)

    bin_path = OUT_DIR / "enem_2021_mt_25k.bin"
    bin_path.write_bytes(buf.tobytes())
    print(f"Wrote {bin_path} ({bin_path.stat().st_size / 1024:.1f} KB)")

    # Load causal 2020 MT official item parameters for item-bank anchoring in browser
    # Find primary MT booklet in 2020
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
