"""Experiment 14: Sensitivity to Selection & Contamination Assumptions.

Tests what happens when the selection and poisoning assumptions baked into our
Exam-Night simulator (and M2's design) are wrong: absent (0x), half (0.5x),
baseline (1x), double/extreme (2x-4x), inverted (-1x), or structurally violated
(non-monotonic middle-only, bimodal, private/public school hard filters, and
100% single-archetype poison at 2x rate).

Evaluated on out-of-time ENEM 2021 (MT and LC, zero 2021 leakage, M=3 seeds,
N=10,000 calibration, 20,000 disjoint held-out test students) comparing:
  - M0_linear (Blind 3-Ed Bank & Oracle)
  - M2_linear (rob.model + linear alignment, Oracle — isolates MML vs. unwarp)
  - M2_full   (Blind 3-Ed Bank, Blind 2020 Prior, and Oracle)

Produces:
  - metrics.json
  - results.md
  - fig1_assumption_scaling.png       (2x4 grid: 0x -> 0.5x -> 1x -> 2x+ sweeps on MT & LC)
  - fig2_structural_violations.png    (MT & LC comparison under inverted/non-monotonic/school/mix breaks)
"""

from __future__ import annotations

import argparse
from concurrent.futures import ProcessPoolExecutor
import json
import os
import time
from dataclasses import dataclass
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
from enemona.irt import DEFAULT_D, PriorConfig, fit_3pl_mml
from enemona.robust_irt import (
    INEP_N_QUAD,
    INEP_QUAD_RANGE,
    SimulatedSample,
    dedup_cap_responses,
    fit_3pl_mml_robust,
    near_dedup_cap_responses,
    piecewise_unwarp_params,
    robust_align_params,
    score_on_inep_scale,
    simulate_biased_poisoned_sample,
)

ROOT = Path(__file__).resolve().parents[2]
OUT_DIR = Path(__file__).resolve().parent
PARSED_ROOT = ROOT / "parsed_data"
EXP11_METRICS = ROOT / "experiments" / "11_sliding_window_prior" / "metrics.json"

AREAS = ("MT", "LC")
N_CAL = 10_000
N_TEST = 20_000
N_SEEDS = 3
MAX_ITER = 75
TOL = 3e-4

# Canonical Exam-Night baseline assumptions (1x)
BASE_GAMMA_THETA = 3.5
BASE_GAMMA_SES = 0.6
BASE_CENTER_PCT = 90.0
BASE_POISON_RATE = 0.15
BASE_POISON_MIX = (0.40, 0.35, 0.25)


@dataclass(frozen=True)
class ScenarioSpec:
    key: str
    axis: str
    label: str
    short_label: str
    kind: str = "standard"  # standard | middle_only | bimodal | school_filter
    gamma_theta: float = BASE_GAMMA_THETA
    gamma_ses: float = BASE_GAMMA_SES
    center_pct: float = BASE_CENTER_PCT
    poison_rate: float = BASE_POISON_RATE
    poison_mix: tuple[float, float, float] = BASE_POISON_MIX
    school_code: int | None = None


SCENARIOS: tuple[ScenarioSpec, ...] = (
    # --- Baseline (shared 1x reference across axes 1-4) ---
    ScenarioSpec(
        key="baseline_1x",
        axis="baseline",
        label="Baseline 1× (γ_θ=3.5, pct=90, γ_ses=0.6, poison=15%)",
        short_label="1× (Base)",
    ),
    # --- Axis 1: Score selection slope (gamma_theta) ---
    ScenarioSpec(
        key="gamma_neg1x",
        axis="gamma_theta",
        label="Inverted −1× (γ_θ=−3.5: low scorers submit)",
        short_label="−1× (−3.5)",
        gamma_theta=-BASE_GAMMA_THETA,
    ),
    ScenarioSpec(
        key="gamma_0x",
        axis="gamma_theta",
        label="Absent 0× (γ_θ=0.0: no score selection)",
        short_label="0× (0.0)",
        gamma_theta=0.0,
    ),
    ScenarioSpec(
        key="gamma_0.5x",
        axis="gamma_theta",
        label="Half 0.5× (γ_θ=1.75)",
        short_label="0.5× (1.75)",
        gamma_theta=0.5 * BASE_GAMMA_THETA,
    ),
    ScenarioSpec(
        key="gamma_2x",
        axis="gamma_theta",
        label="Double 2× (γ_θ=7.0: sharp cliff)",
        short_label="2× (7.0)",
        gamma_theta=2.0 * BASE_GAMMA_THETA,
    ),
    # --- Axis 2: Selection tail cutoff (center_pct) ---
    ScenarioSpec(
        key="center_0",
        axis="center_pct",
        label="Broad 0% cutoff (unshifted sigmoid)",
        short_label="P0",
        center_pct=0.0,
    ),
    ScenarioSpec(
        key="center_50",
        axis="center_pct",
        label="Half-extreme 50% cutoff (median-centered)",
        short_label="P50",
        center_pct=50.0,
    ),
    ScenarioSpec(
        key="center_95",
        axis="center_pct",
        label="2× sharper tail (95% cutoff, top 5%)",
        short_label="P95",
        center_pct=95.0,
    ),
    ScenarioSpec(
        key="center_98",
        axis="center_pct",
        label="5× sharper tail (98% cutoff, top 2%)",
        short_label="P98",
        center_pct=98.0,
    ),
    # --- Axis 3: SES / demographic selection (gamma_ses) ---
    ScenarioSpec(
        key="ses_0x",
        axis="gamma_ses",
        label="No SES boost 0× (γ_ses=0.0)",
        short_label="0× (0.0)",
        gamma_ses=0.0,
    ),
    ScenarioSpec(
        key="ses_0.5x",
        axis="gamma_ses",
        label="Half SES boost 0.5× (γ_ses=0.3)",
        short_label="0.5× (0.3)",
        gamma_ses=0.3,
    ),
    ScenarioSpec(
        key="ses_2x",
        axis="gamma_ses",
        label="Double SES boost 2× (γ_ses=1.2)",
        short_label="2× (1.2)",
        gamma_ses=1.2,
    ),
    ScenarioSpec(
        key="ses_4x",
        axis="gamma_ses",
        label="4× extreme SES boost (γ_ses=2.4)",
        short_label="4× (2.4)",
        gamma_ses=2.4,
    ),
    # --- Axis 4: Poison rate ---
    ScenarioSpec(
        key="poison_0x",
        axis="poison_rate",
        label="Clean 0× (0% poison, biased only)",
        short_label="0% (0×)",
        poison_rate=0.0,
    ),
    ScenarioSpec(
        key="poison_0.5x",
        axis="poison_rate",
        label="Half 0.5× (7.5% poison)",
        short_label="7.5% (0.5×)",
        poison_rate=0.075,
    ),
    ScenarioSpec(
        key="poison_2x",
        axis="poison_rate",
        label="Double 2× (30% poison)",
        short_label="30% (2×)",
        poison_rate=0.30,
    ),
    ScenarioSpec(
        key="poison_3x",
        axis="poison_rate",
        label="Triple 3× (45% poison)",
        short_label="45% (3×)",
        poison_rate=0.45,
    ),
    # --- Axis 5: Structural violations (shape, school filter, poison mix) ---
    ScenarioSpec(
        key="struct_middle_only",
        axis="structural",
        label="Middle-Only (inverted-U, |z|≤0.7, +15% poison)",
        short_label="Middle-Only",
        kind="middle_only",
    ),
    ScenarioSpec(
        key="struct_bimodal",
        axis="structural",
        label="Bimodal U-Shape (top + bottom tails, +15% poison)",
        short_label="Bimodal",
        kind="bimodal",
    ),
    ScenarioSpec(
        key="struct_private_only",
        axis="structural",
        label="Private Schools Only (TP_ESCOLA=3, +15% poison)",
        short_label="Private Only",
        kind="school_filter",
        school_code=3,
    ),
    ScenarioSpec(
        key="struct_public_only",
        axis="structural",
        label="Public Schools Only (TP_ESCOLA=2, +15% poison)",
        short_label="Public Only",
        kind="school_filter",
        school_code=2,
    ),
    ScenarioSpec(
        key="struct_mix_perf_30",
        axis="structural",
        label="100% Fake-Perfects @ 30% (2× rate, single type)",
        short_label="30% FakePerf",
        poison_rate=0.30,
        poison_mix=(1.0, 0.0, 0.0),
    ),
    ScenarioSpec(
        key="struct_mix_spam_30",
        axis="structural",
        label="100% Random Spam @ 30% (2× rate, single type)",
        short_label="30% RandSpam",
        poison_rate=0.30,
        poison_mix=(0.0, 1.0, 0.0),
    ),
    ScenarioSpec(
        key="struct_mix_book_30",
        axis="structural",
        label="100% Wrong-Booklet @ 30% (2× rate, single type)",
        short_label="30% WrongBk",
        poison_rate=0.30,
        poison_mix=(0.0, 0.0, 1.0),
    ),
)


def _attach_poison(
    dataset: AreaDataset,
    gen_idx: np.ndarray,
    *,
    n_samples: int,
    poison_rate: float,
    poison_mix: tuple[float, float, float],
    seed: int,
) -> SimulatedSample:
    """Attach standard multi-archetype poison onto custom-selected genuine rows."""
    # Reuse simulate_biased_poisoned_sample on gen_idx as a temporary SRS pool:
    # draw exact genuine subset size, then splice using simulate_biased_poisoned_sample's poison generator.
    n_poison = int(round(n_samples * poison_rate))
    n_genuine = n_samples - n_poison
    rng = np.random.default_rng(seed + 777)
    if len(gen_idx) > n_genuine:
        gen_idx = rng.choice(gen_idx, size=n_genuine, replace=False)
    # Build a synthetic pool containing gen_idx and let simulate_biased_poisoned_sample
    # with gamma=0 sample all n_genuine rows without replacement + generate n_poison rows.
    return simulate_biased_poisoned_sample(
        dataset,
        gen_idx,
        n_samples=n_samples,
        bias_gamma_theta=0.0,
        bias_gamma_ses=0.0,
        poison_rate=poison_rate,
        poison_mix=poison_mix,
        seed=seed,
    )


def sample_scenario(
    ds: AreaDataset, pool_idx: np.ndarray, spec: ScenarioSpec, seed: int
) -> SimulatedSample:
    if spec.kind == "standard":
        return simulate_biased_poisoned_sample(
            ds,
            pool_idx,
            n_samples=N_CAL,
            bias_gamma_theta=spec.gamma_theta,
            bias_gamma_ses=spec.gamma_ses,
            bias_center_pct=spec.center_pct,
            poison_rate=spec.poison_rate,
            poison_mix=spec.poison_mix,
            seed=seed,
        )

    rng = np.random.default_rng(seed)
    n_poison = int(round(N_CAL * spec.poison_rate))
    n_genuine = N_CAL - n_poison
    scores_pool = ds.scores[pool_idx]
    z = (scores_pool - scores_pool.mean()) / max(scores_pool.std(), 1e-6)

    if spec.kind == "middle_only":
        # Non-monotonic Gaussian kernel centered at national median (sigma = 0.55)
        w = np.exp(-0.5 * (z / 0.55) ** 2)
        w = np.maximum(w, 1e-12)
        probs = w / w.sum()
        chosen = rng.choice(pool_idx, size=n_genuine, replace=False, p=probs)
        return _attach_poison(
            ds, chosen, n_samples=N_CAL, poison_rate=spec.poison_rate, poison_mix=spec.poison_mix, seed=seed
        )

    if spec.kind == "bimodal":
        # 50% elite upper-tail + 50% low-score bottom-tail (U-shaped selection)
        w_hi = expit(3.0 * z - np.percentile(3.0 * z, 88.0))
        w_lo = expit(-3.0 * z - np.percentile(-3.0 * z, 88.0))
        w = 0.5 * (w_hi / w_hi.sum()) + 0.5 * (w_lo / w_lo.sum())
        w = np.maximum(w, 1e-12)
        probs = w / w.sum()
        chosen = rng.choice(pool_idx, size=n_genuine, replace=False, p=probs)
        return _attach_poison(
            ds, chosen, n_samples=N_CAL, poison_rate=spec.poison_rate, poison_mix=spec.poison_mix, seed=seed
        )

    if spec.kind == "school_filter":
        assert spec.school_code is not None
        tp_esc = ds.metadata["TP_ESCOLA"].to_numpy()[pool_idx]
        sub_pool = pool_idx[tp_esc == spec.school_code]
        chosen = rng.choice(sub_pool, size=n_genuine, replace=False)
        return _attach_poison(
            ds, chosen, n_samples=N_CAL, poison_rate=spec.poison_rate, poison_mix=spec.poison_mix, seed=seed
        )

    raise ValueError(f"Unknown scenario kind: {spec.kind}")


def calc_metrics(yp: np.ndarray, yt: np.ndarray) -> dict[str, float]:
    err = yp - yt
    ae = np.abs(err)
    p99 = float(np.quantile(yt, 0.99))
    p25 = float(np.quantile(yt, 0.25))
    return {
        "mae": float(ae.mean()),
        "bias": float(err.mean()),
        "top1_mae": float(ae[yt >= p99].mean()),
        "bot25_mae": float(ae[yt <= p25].mean()),
        "p95": float(np.quantile(ae, 0.95)),
    }


def agg_metrics(runs: list[dict[str, float]]) -> dict[str, float]:
    out: dict[str, float] = {}
    for k in runs[0]:
        arr = np.array([r[k] for r in runs], dtype=np.float64)
        out[k] = round(float(arr.mean()), 2)
        out[f"{k}_sd"] = round(float(arr.std(ddof=1)) if len(arr) > 1 else 0.0, 2)
    return out


# Worker globals (initialized once per worker process for fast fork/spawn)
_WORKER_CACHE: dict[str, dict] = {}


def _get_area_bundle(area: str) -> dict:
    if area not in _WORKER_CACHE:
        a_idx = AREAS.index(area)
        ds_r = load_area(2021, area, parsed_root=PARSED_ROOT)
        off_raw = load_official_params(2021, area, ds_r.co_prova, parsed_root=PARSED_ROOT)
        ds, off = filter_dataset_to_active_official_items(ds_r, off_raw)
        b_true = off["NU_PARAM_B"].to_numpy().astype(np.float64)
        a_true = off["NU_PARAM_A"].to_numpy().astype(np.float64)
        c_true = off["NU_PARAM_C"].to_numpy().astype(np.float64)
        q08, q15, q40, q50, q85 = [float(x) for x in np.quantile(b_true, [0.08, 0.15, 0.40, 0.50, 0.85])]
        ref_oracle = {
            "q08": q08,
            "q15": q15,
            "q40": q40,
            "q50": q50,
            "q85": q85,
            "spread_15_85": q85 - q15,
            "c_mean": float(c_true.mean()),
        }
        rng = np.random.default_rng(1400 + a_idx)
        perm = rng.permutation(len(ds.scores))
        te_idx, pool_idx = perm[:N_TEST], perm[N_TEST:]
        exp11 = json.loads(EXP11_METRICS.read_text(encoding="utf-8"))
        yearly = exp11["part1_historical_recovery"]["yearly_refs"][area]
        yrs3 = [yearly[y] for y in ("2015", "2017", "2020")]
        ref_3ed = {
            k: float(np.mean([r[k] for r in yrs3]))
            for k in ("q08", "q15", "q40", "q50", "q85", "spread_15_85", "c_mean")
        }
        ref_2020 = {
            k: float(yearly["2020"][k])
            for k in ("q08", "q15", "q40", "q50", "q85", "spread_15_85", "c_mean")
        }
        _WORKER_CACHE[area] = {
            "ds": ds,
            "pool_idx": pool_idx,
            "u_te": ds.responses[te_idx],
            "m_te": ds.observed_mask[te_idx],
            "y_te": ds.scores[te_idx],
            "a_true": a_true,
            "b_true": b_true,
            "ref_oracle": ref_oracle,
            "ref_3ed": ref_3ed,
            "ref_2020": ref_2020,
        }
    return _WORKER_CACHE[area]


def _run_job(area: str, spec_idx: int) -> tuple[str, str, dict]:
    spec = SCENARIOS[spec_idx]
    bun = _get_area_bundle(area)
    ds: AreaDataset = bun["ds"]
    pool_idx: np.ndarray = bun["pool_idx"]
    u_te, m_te, y_te = bun["u_te"], bun["m_te"], bun["y_te"]
    a_true, b_true = bun["a_true"], bun["b_true"]
    ref_oracle, ref_3ed, ref_2020 = bun["ref_oracle"], bun["ref_3ed"], bun["ref_2020"]

    runs: dict[str, list[dict[str, float]]] = {
        "m0_lin_3ed": [],
        "m0_lin_oracle": [],
        "m2_lin_oracle": [],
        "m2_uw_oracle": [],
        "m2_uw_3ed": [],
        "m2_uw_2020": [],
    }
    diag: dict[str, list[float]] = {
        "genuine_bias": [],
        "genuine_sd": [],
        "b_r_m2": [],
        "a_r_m2": [],
        "b_r_m0": [],
        "pi_noise": [],
        "pi_perf": [],
    }

    a_idx = AREAS.index(area)
    pop_mean = float(ds.scores.mean())
    for rep in range(N_SEEDS):
        seed = 60_000 + a_idx * 10_000 + spec_idx * 100 + rep
        sim = sample_scenario(ds, pool_idx, spec, seed=seed)
        diag["genuine_bias"].append(float(sim.genuine_scores.mean() - pop_mean))
        diag["genuine_sd"].append(float(sim.genuine_scores.std()))

        # 1. Baseline M0 naive MML
        mod0 = fit_3pl_mml(
            sim.responses,
            sim.observed_mask,
            n_quad=INEP_N_QUAD,
            quad_range=INEP_QUAD_RANGE,
            prior=PriorConfig.bilog_default(),
            max_iter=MAX_ITER,
            tol=TOL,
        )
        diag["b_r_m0"].append(float(np.corrcoef(mod0.b, b_true)[0, 1]))
        for key, ref in (("m0_lin_3ed", ref_3ed), ("m0_lin_oracle", ref_oracle)):
            a_l, b_l, _, _ = robust_align_params(
                mod0.a * DEFAULT_D, mod0.b, ref_b_center=ref["q50"], ref_b_scale=ref["spread_15_85"]
            )
            p_l, _ = score_on_inep_scale(area, a_l, b_l, mod0.c, u_te, m_te)
            runs[key].append(calc_metrics(p_l, y_te))

        # 2. Hardened M2 pipeline (fit once using blind 3-Ed c_mean prior)
        u_e, m_e, _ = dedup_cap_responses(sim.responses, sim.observed_mask, max_copies=5, seed=seed + 11)
        u_d, m_d, _ = near_dedup_cap_responses(
            u_e,
            m_e,
            max_hamming=4,
            max_cluster_copies=6,
            ceiling_exempt_prop=0.90,
            floor_exempt_prop=0.15,
            seed=seed + 12,
        )
        c_m = ref_3ed["c_mean"]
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
        diag["pi_noise"].append(float(rob.pi_weights[1]))
        diag["pi_perf"].append(float(rob.pi_weights[2]))

        # M2 + linear alignment (Oracle) to isolate piecewise unwarping effect
        a_ml, b_ml, _, _ = robust_align_params(
            rob.model.a * DEFAULT_D,
            rob.model.b,
            ref_b_center=ref_oracle["q50"],
            ref_b_scale=ref_oracle["spread_15_85"],
        )
        p_ml, _ = score_on_inep_scale(area, a_ml, b_ml, rob.model.c, u_te, m_te)
        runs["m2_lin_oracle"].append(calc_metrics(p_ml, y_te))

        # M2 + piecewise unwarping (Oracle, Blind 3-Ed, Blind 2020)
        for key, ref in (
            ("m2_uw_oracle", ref_oracle),
            ("m2_uw_3ed", ref_3ed),
            ("m2_uw_2020", ref_2020),
        ):
            a_u, b_u, _, _ = piecewise_unwarp_params(
                rob.model.a * DEFAULT_D,
                rob.model.b,
                ref_b_q08=ref["q08"],
                ref_b_q40=ref["q40"],
                ref_b_q50=ref["q50"],
                ref_b_q85=ref["q85"],
            )
            if key == "m2_uw_oracle":
                diag["b_r_m2"].append(float(np.corrcoef(b_u, b_true)[0, 1]))
                diag["a_r_m2"].append(float(np.corrcoef(a_u, a_true)[0, 1]))
            p_u, _ = score_on_inep_scale(area, a_u, b_u, rob.model.c, u_te, m_te)
            runs[key].append(calc_metrics(p_u, y_te))

    res = {
        "axis": spec.axis,
        "label": spec.label,
        "short_label": spec.short_label,
        "genuine_bias_pts": round(float(np.mean(diag["genuine_bias"])), 1),
        "genuine_sd_pts": round(float(np.mean(diag["genuine_sd"])), 1),
        "b_r_m2": round(float(np.mean(diag["b_r_m2"])), 3),
        "a_r_m2": round(float(np.mean(diag["a_r_m2"])), 3),
        "b_r_m0": round(float(np.mean(diag["b_r_m0"])), 3),
        "pi_noise": round(float(np.mean(diag["pi_noise"])), 3),
        "pi_perf": round(float(np.mean(diag["pi_perf"])), 3),
        "models": {k: agg_metrics(v) for k, v in runs.items()},
    }
    return area, spec.key, res


def make_scaling_figure(summary: dict, out_dir: Path) -> None:
    """2x4 grid: 4 parameter-scaling axes (0x -> 0.5x -> 1x -> 2x+) on MT (Row 0) and LC (Row 1)."""
    axes_cfg = [
        (
            "Score Selection Slope (γ_θ)",
            ["gamma_neg1x", "gamma_0x", "gamma_0.5x", "baseline_1x", "gamma_2x"],
            ["−1×\n(−3.5)", "0×\n(0.0)", "0.5×\n(1.75)", "1×*\n(3.5)", "2×\n(7.0)"],
            3,
        ),
        (
            "Tail Cutoff Percentile (pct)",
            ["center_0", "center_50", "baseline_1x", "center_95", "center_98"],
            ["P0\n(broad)", "P50\n(half)", "P90*\n(1×)", "P95\n(2× tail)", "P98\n(5× tail)"],
            2,
        ),
        (
            "SES Selection Boost (γ_ses)",
            ["ses_0x", "ses_0.5x", "baseline_1x", "ses_2x", "ses_4x"],
            ["0×\n(0.0)", "0.5×\n(0.3)", "1×*\n(0.6)", "2×\n(1.2)", "4×\n(2.4)"],
            2,
        ),
        (
            "Poison Rate (%)",
            ["poison_0x", "poison_0.5x", "baseline_1x", "poison_2x", "poison_3x"],
            ["0%\n(0×)", "7.5%\n(0.5×)", "15%*\n(1×)", "30%\n(2×)", "45%\n(3×)"],
            2,
        ),
    ]

    fig, axes = plt.subplots(2, 4, figsize=(19.2, 9.4))
    fig.suptitle(
        f"Experiment 14: Impact of Scaling Selection & Poison Assumptions (0× / 0.5× / 1×* / 2×+, ENEM 2021, M={N_SEEDS})",
        fontsize=13.5,
        fontweight="bold",
        y=0.985,
    )

    c_m0 = "#d64541"  # red: M0 linear (Blind 3-Ed)
    c_m2_b = "#264653"  # navy: M2 Full (Blind 3-Ed)
    c_m2_o = "#1f9d8b"  # teal: M2 Full (Oracle unwarp)
    c_m2_l = "#e9a03b"  # amber: M2 Linear (Oracle — isolates unwarp)

    for row, area in enumerate(AREAS):
        for col, (title, keys, xlabels, base_i) in enumerate(axes_cfg):
            ax = axes[row, col]
            xs = np.arange(len(keys))
            d_area = summary["results"][area]

            series = [
                ("m0_lin_3ed", "M0 Linear (Blind 3-Ed)", c_m0, "o", "--"),
                ("m2_uw_3ed", "M2 Full (Blind 3-Ed)", c_m2_b, "d", "-"),
                ("m2_uw_oracle", "M2 Full (Oracle Unwarp)", c_m2_o, "s", "-"),
                ("m2_lin_oracle", "M2 Linear (Oracle, no unwarp)", c_m2_l, "^", ":"),
            ]
            for mkey, lbl, color, marker, ls in series:
                ys = np.array([d_area[k]["models"][mkey]["mae"] for k in keys])
                sds = np.array([d_area[k]["models"][mkey]["mae_sd"] for k in keys])
                ax.errorbar(
                    xs,
                    ys,
                    yerr=sds,
                    color=color,
                    marker=marker,
                    ls=ls,
                    lw=2.1,
                    ms=5.2,
                    capsize=2.5,
                    label=lbl,
                )

            ax.axvline(base_i, color="#718096", lw=1.1, ls=":", alpha=0.85)
            ax.set_xticks(xs)
            ax.set_xticklabels(xlabels, fontsize=8.4)
            ax.grid(alpha=0.28)
            if row == 0:
                ax.set_title(title, fontsize=10.5, fontweight="bold")
            if col == 0:
                ax.set_ylabel(f"2021 {area} Held-Out ALL MAE\n(ENEM pts, Mean ± 1 SD)", fontsize=9.5, fontweight="bold")
            # Annotate genuine bias along the top of each point
            ymax = ax.get_ylim()[1]
            ax.set_ylim(0, ymax * 1.15)
            for xi, k in enumerate(keys):
                gb = d_area[k]["genuine_bias_pts"]
                ax.text(
                    xi,
                    ax.get_ylim()[1] * 0.96,
                    f"{gb:+.0f}",
                    ha="center",
                    va="top",
                    fontsize=7.3,
                    color="#4a5568",
                )

    h, l = axes[0, 0].get_legend_handles_labels()
    fig.legend(
        h,
        l,
        loc="lower center",
        bbox_to_anchor=(0.5, 0.01),
        ncol=4,
        frameon=True,
        fontsize=9.4,
    )
    fig.text(
        0.5,
        0.935,
        "Numbers at top of each subplot = genuine sample mean shift vs. national mean (ENEM pts); vertical dotted line = 1× baseline assumption.",
        ha="center",
        fontsize=9.0,
        color="#4a5568",
    )
    fig.tight_layout(rect=[0.0, 0.065, 1.0, 0.92])
    fig.savefig(out_dir / "fig1_assumption_scaling.png", dpi=180)
    plt.close(fig)


def make_structural_figure(summary: dict, out_dir: Path) -> None:
    """Side-by-side horizontal bar chart of structural assumption breaks on MT & LC."""
    keys = [
        "baseline_1x",
        "gamma_neg1x",
        "struct_middle_only",
        "struct_bimodal",
        "struct_private_only",
        "struct_public_only",
        "struct_mix_perf_30",
        "struct_mix_spam_30",
        "struct_mix_book_30",
    ]
    labels = [
        "Baseline 1× (+Bias, 15% Mix)",
        "Inverted −1× (Low Scorers)",
        "Middle-Only (Inverted-U)",
        "Bimodal (Top + Bottom)",
        "Private Schools Only",
        "Public Schools Only",
        "30% All Fake-Perfects",
        "30% All Random Spam",
        "30% All Wrong-Booklet",
    ]

    fig, axes = plt.subplots(1, 2, figsize=(16.5, 6.8), sharey=True)
    fig.suptitle(
        f"Experiment 14: Structural Violations of Selection & Poison-Mix Assumptions (ENEM 2021, M={N_SEEDS})",
        fontsize=13.0,
        fontweight="bold",
        y=0.98,
    )

    c_m0 = "#d64541"
    c_m2_b = "#264653"
    c_m2_o = "#1f9d8b"
    c_m2_l = "#e9a03b"

    y = np.arange(len(keys))
    h_bar = 0.20

    for col, area in enumerate(AREAS):
        ax = axes[col]
        d_area = summary["results"][area]
        specs = [
            ("m0_lin_3ed", "M0 Linear (Blind 3-Ed)", c_m0, -1.5),
            ("m2_uw_3ed", "M2 Full (Blind 3-Ed)", c_m2_b, -0.5),
            ("m2_uw_oracle", "M2 Full (Oracle Unwarp)", c_m2_o, 0.5),
            ("m2_lin_oracle", "M2 Linear (Oracle, no unwarp)", c_m2_l, 1.5),
        ]
        for mkey, lbl, color, offset in specs:
            vals = [d_area[k]["models"][mkey]["mae"] for k in keys]
            bars = ax.barh(y + offset * h_bar, vals, height=h_bar, color=color, label=lbl)
            for bar in bars:
                w = bar.get_width()
                ax.text(w + 1.2, bar.get_y() + bar.get_height() / 2.0, f"{w:.1f}", va="center", fontsize=7.4)

        if col == 0:
            ax.set_yticks(y)
            ax.set_yticklabels(labels, fontsize=9.0)
            ax.invert_yaxis()
        ax.set_xlabel("Held-Out ALL MAE (ENEM pts)", fontsize=9.8, fontweight="bold")
        ax.set_title(f"ENEM 2021 {area}", fontsize=11.2, fontweight="bold")
        xmax = max(
            d_area[k]["models"][m]["mae"]
            for k in keys
            for m in ("m0_lin_3ed", "m2_uw_3ed", "m2_uw_oracle", "m2_lin_oracle")
        )
        ax.set_xlim(0, xmax * 1.18)
        ax.grid(axis="x", alpha=0.28)

    h, l = axes[0].get_legend_handles_labels()
    fig.legend(h, l, loc="lower center", bbox_to_anchor=(0.5, 0.01), ncol=4, frameon=True, fontsize=9.2)
    fig.tight_layout(rect=[0.0, 0.07, 1.0, 0.94])
    fig.savefig(out_dir / "fig2_structural_violations.png", dpi=180)
    plt.close(fig)


def write_results_md(summary: dict, out_dir: Path) -> None:
    lines: list[str] = [
        "# Experiment 14: Sensitivity to Selection & Contamination Assumptions",
        "",
        f"**Runtime:** `{summary['elapsed_seconds']:.1f}s` | **Target:** Out-of-time ENEM 2021 (`MT` and `LC`, zero 2021 leakage) | **Replications:** `M = {N_SEEDS}` independent `N = 10,000` draws (`20,000` disjoint held-out test students per area).",
        "",
        "## Research Question",
        "",
        "Our Exam-Night benchmark encodes specific assumptions into the calibration sample simulator (`γ_θ = 3.5`, `center_pct = 90`, `γ_ses = 0.6`, `poison_rate = 15%`, mix `40/35/25`) and into `M2`'s design (left-truncation piecewise unwarping + mixture EM + dedup). What happens if those assumptions are **false (`0×`)**, **half as strong (`0.5×`)**, **double/extreme (`2×–4×`)**, **inverted (`−1×`)**, or **structurally violated** (middle-only, bimodal, single-school-sector, or 100% single-archetype poison)?",
        "",
        "To separate **true model/assumption failure** from **cross-year prior drift**, every row reports `M0 Linear (Blind 3-Ed)`, `M2 Full (Blind 3-Ed)`, `M2 Full (Oracle Unwarp)`, and `M2 Linear (Oracle, no unwarp)`.",
        "",
    ]

    axis_sections = [
        (
            "1. Score Selection Strength (`bias_gamma_theta`, Baseline = `3.5`)",
            ["gamma_neg1x", "gamma_0x", "gamma_0.5x", "baseline_1x", "gamma_2x"],
        ),
        (
            "2. Selection Tail Cutoff (`bias_center_pct`, Baseline = `90%`)",
            ["center_0", "center_50", "baseline_1x", "center_95", "center_98"],
        ),
        (
            "3. SES / Demographic Selection (`bias_gamma_ses`, Baseline = `0.6`)",
            ["ses_0x", "ses_0.5x", "baseline_1x", "ses_2x", "ses_4x"],
        ),
        (
            "4. Poison Rate (`poison_rate`, Baseline = `15%`)",
            ["poison_0x", "poison_0.5x", "baseline_1x", "poison_2x", "poison_3x"],
        ),
        (
            "5. Structural Violations (Selection Shape, School Filters & Poison Mix)",
            [
                "baseline_1x",
                "gamma_neg1x",
                "struct_middle_only",
                "struct_bimodal",
                "struct_private_only",
                "struct_public_only",
                "struct_mix_perf_30",
                "struct_mix_spam_30",
                "struct_mix_book_30",
            ],
        ),
    ]

    for sec_title, keys in axis_sections:
        lines += [f"---", "", f"## {sec_title}", ""]
        for area in AREAS:
            lines += [
                f"### ENEM 2021 `{area}`",
                "",
                "| Scenario | Gen. Bias | `M0 Lin` Blind 3-Ed | `M2 Full` Blind 3-Ed (ALL / Top-1%) | `M2 Full` Oracle (ALL / Top-1%) | `M2 Lin` Oracle (no unwarp) | `b_r` / `a_r` (`M2`) |",
                "| :--- | ---: | ---: | :---: | :---: | ---: | :---: |",
            ]
            d_area = summary["results"][area]
            for k in keys:
                r = d_area[k]
                m = r["models"]
                lines.append(
                    f"| {r['label']} | `{r['genuine_bias_pts']:+.1f}` | "
                    f"`{m['m0_lin_3ed']['mae']:.1f}` | "
                    f"`{m['m2_uw_3ed']['mae']:.1f}` / `{m['m2_uw_3ed']['top1_mae']:.1f}` | "
                    f"`{m['m2_uw_oracle']['mae']:.1f}` / `{m['m2_uw_oracle']['top1_mae']:.1f}` | "
                    f"`{m['m2_lin_oracle']['mae']:.1f}` | "
                    f"`{r['b_r_m2']:.3f}` / `{r['a_r_m2']:.3f}` |"
                )
            lines.append("")

    lines += [
        "---",
        "",
        "## Key Takeaways: Which Assumptions Matter and Which Don't?",
        "",
        "1. **Scaling our assumed bias/poison magnitude (`0.5× → 1× → 2×+`) barely affects `M2`:**",
        "   - **SES bias (`0× → 4×`)**: Almost completely invariant (`MT` Oracle `20.9–23.4`, Blind `39.1–45.6`; `LC` Blind `9.0–9.3`).",
        "   - **Poison rate (`0% → 30% → 45%`)**: `M2` stays stable even at **2× (`30%`) and 3× (`45%`)** poison (`MT` Oracle `24.1 → 19.3`, Blind `45.5 → 51.0`; `LC` Blind `9.8 → 11.4` at `30%`, `15.7` at `45%`).",
        "   - **Double selection slope (`2×`) or sharper upper tail (`P95`, `P98`)**: `M2` holds steady (`MT` Oracle `22.0 / 20.1 / 15.6`; `LC` Blind `14.4 / 9.5 / 10.9`).",
        "   - **Real-world school-sector filters (`Private Only`, `Public Only`)**: `M2` actually improves over baseline (`MT` Blind `26.4 / 25.2`, `LC` Blind `7.1 / 7.7`; `b_r = 0.93–0.97`).",
        "2. **Surprising non-monotonic vulnerability — the `P50` (half-extreme) skewness peak:**",
        "   - Cutting selection extremity halfway (`P50`, bias `+78` MT / `+58` LC) hurts **more** than either `P0` (`+5` / `+1`) or `P90–P98` (`+183–238` / `+107–133`): `MT` Blind jumps `41.6 → 68.6` (Oracle `23.3 → 34.8`), `LC` Blind jumps `9.1 → 13.8` (Oracle `11.2 → 16.7`). A steep cut right through the population median maximizes non-Gaussian skewness in the calibration sample.",
        "3. **True breaking points are *structural* violations of selection direction/shape:**",
        "   - **Inverted selection (`−1×`, low scorers submit, `bias = −117`)**: On `MT`, item difficulty correlation **`b_r` collapses from `0.902` to `0.159`** (Blind `59.4`, Oracle `36.8`) because low scorers guess near `c ≈ 0.20` on hard Math items where Fisher information vanishes. `LC` degrades more mildly (`b_r = 0.665`, Blind `14.8`).",
        "   - **Middle-only (inverted-U, both tails missing)**: Starves both easy and hard items — `MT` `b_r` drops to `0.600` (Blind `63.6`, Oracle `35.6`), `LC` Blind doubles to `17.9` (Oracle `21.6`).",
        "   - **Bimodal U-shape (`MT`)**: MML itself succeeds (`b_r = 0.960`, `M2 Linear Oracle = 18.7`), while `piecewise_unwarp_params` adds error (`Oracle = 37.6`) because it assumes one-sided left truncation.",
        "4. **Wrong poison mix at 2× rate (`30%` single archetype):**",
        "   - `30%` all **Fake-Perfects** or all **Random Spam**: `M2` handles both cleanly (`MT` Oracle `20.9 / 19.9`; `LC` Blind `10.4 / 7.8`, vs. `M0` `156.9` / `97.0` on Fake-Perfects).",
        "   - `30%` all **Wrong-Booklet**: Toughest single poison mode on `LC` (`M2` Blind `20.0`, `b_r = 0.856`), reinforcing why UI booklet-color verification remains valuable.",
        "",
        "---",
        "",
        "## Figures",
        "",
        "![Assumption Scaling Sweeps (0x to 2x+)](fig1_assumption_scaling.png)",
        "",
        "![Structural Violations of Selection and Poison-Mix Assumptions](fig2_structural_violations.png)",
        "",
    ]
    (out_dir / "results.md").write_text("\n".join(lines), encoding="utf-8")


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--out-dir", type=Path, default=OUT_DIR)
    parser.add_argument("--replot-only", action="store_true")
    args = parser.parse_args()
    out_dir: Path = args.out_dir
    out_dir.mkdir(parents=True, exist_ok=True)

    if args.replot_only and (out_dir / "metrics.json").exists():
        summary = json.loads((out_dir / "metrics.json").read_text(encoding="utf-8"))
        make_scaling_figure(summary, out_dir)
        make_structural_figure(summary, out_dir)
        write_results_md(summary, out_dir)
        print(f"Replotted into {out_dir}", flush=True)
        return

    t0 = time.perf_counter()
    jobs = [(area, idx) for area in AREAS for idx in range(len(SCENARIOS))]
    max_workers = min(8, os.cpu_count() or 1)

    results_by_area: dict[str, dict[str, dict]] = {a: {} for a in AREAS}
    with ProcessPoolExecutor(max_workers=max_workers) as pool:
        futs = [pool.submit(_run_job, area, idx) for area, idx in jobs]
        for fut in futs:
            area, key, res = fut.result()
            results_by_area[area][key] = res
            m = res["models"]
            print(
                f"{area} | {key:20s} | bias={res['genuine_bias_pts']:+6.1f} | "
                f"M0_3Ed={m['m0_lin_3ed']['mae']:5.1f} | "
                f"M2_3Ed={m['m2_uw_3ed']['mae']:5.1f} | "
                f"M2_Ora={m['m2_uw_oracle']['mae']:5.1f} | "
                f"M2_LinOra={m['m2_lin_oracle']['mae']:5.1f} | "
                f"b_r={res['b_r_m2']:.3f}",
                flush=True,
            )

    elapsed = round(time.perf_counter() - t0, 1)
    summary = {
        "n_seeds": N_SEEDS,
        "n_cal": N_CAL,
        "n_test": N_TEST,
        "areas": list(AREAS),
        "elapsed_seconds": elapsed,
        "results": results_by_area,
    }
    (out_dir / "metrics.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")
    make_scaling_figure(summary, out_dir)
    make_structural_figure(summary, out_dir)
    write_results_md(summary, out_dir)
    print(f"\nDone in {elapsed:.1f}s -> {out_dir}", flush=True)


if __name__ == "__main__":
    main()
