"""Experiment 06: Original M0 vs. New Robust M1 across 8 Poisoning & Biased-Sampling Stress Tests.

Compares:
  - M0 (Original Naive 3PL MML + prior-year item-bank alignment)
  - M1_lz (Classic l_z < -2.0 filter only)
  - M1_robust (New Contamination-Mixture EM + Historical Priors + Split-Half l_z +
               Duplicate-Pattern Weight Cap + [Q25, Q85] Item-Bank Alignment)

Across 8 distinct poisoning & biased-sampling regimes on ENEM 2020 MT AZUL (N=10,000):
  P0: Clean +200 pt biased baseline (0% poison)
  P1: 20% Fake Perfect / Near-Perfect Trolls
  P2: 25% Bot / Random & Constant-Letter Spam
  P3: 20% Wrong-Booklet & Half-Shifted Answer Sheets
  P4: 20% Viral Cloned / Cursinho Wrong-Key Duplicate Cluster
  P5: 20% Wishful-Thinking / Partial-Inflation Cheaters (flip 50% of misses to correct)
  P6: Bimodal / Polarized Selection Bias (cursinho elite + mid-tier, gap in middle) + 15% mix
  P7: Hard Truncation Cutoff (NU_NOTA >= 750 ONLY, +285 pt shift!) + 15% mix
  P8: Kitchen-Sink 30% Combined Adversarial Attack (+250 pt severe bias)
"""

from __future__ import annotations

import json
import time
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from scipy.special import expit
from scipy.stats import pearsonr

from enemona.data import load_2020_official_params, load_area
from enemona.irt import DEFAULT_D, PriorConfig, fit_3pl_mml, score_eap
from enemona.robust_irt import (
    INEP_2009_SCALE,
    INEP_N_QUAD,
    INEP_QUAD_RANGE,
    compute_person_fit_lz,
    fit_3pl_mml_robust,
    robust_align_params,
    score_on_inep_scale,
)

OUT_DIR = Path("experiments/06_adversarial_robustness")
PRIOR_YEARS = (2014, 2015, 2017)
N_SAMPLE = 10_000
N_TEST = 60_000
BASE_SEED = 202006


def build_mt_prior_bank() -> dict[str, float]:
    """Compute 2014-2017 MT item-bank reference strictly from prior years (zero 2020 leakage)."""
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
    return {
        "b_med": float(np.median(b_all)),
        "b_q15_q85": float(np.quantile(b_all, 0.85) - np.quantile(b_all, 0.15)),
        "b_q40_q85": float(np.quantile(b_all, 0.85) - np.quantile(b_all, 0.40)),
        "c_mean": float(np.mean(c_all)),
    }


def dedup_cap_responses(
    responses: np.ndarray,
    observed_mask: np.ndarray,
    *,
    max_copies: int = 8,
    seed: int = 42,
) -> tuple[np.ndarray, np.ndarray, int]:
    """Cap identical response vectors to at most max_copies (stops viral template/bot clones)."""
    rng = np.random.default_rng(seed)
    # Pack binary rows to bytes for O(N) grouping
    packed = np.packbits(responses.astype(np.uint8), axis=1)
    keys = [row.tobytes() for row in packed]
    buckets: dict[bytes, list[int]] = {}
    for i, k in enumerate(keys):
        buckets.setdefault(k, []).append(i)

    keep_idx: list[int] = []
    n_dropped = 0
    for idxs in buckets.values():
        if len(idxs) <= max_copies:
            keep_idx.extend(idxs)
        else:
            chosen = rng.choice(idxs, size=max_copies, replace=False).tolist()
            keep_idx.extend(chosen)
            n_dropped += len(idxs) - max_copies

    keep_idx.sort()
    arr = np.asarray(keep_idx, dtype=np.int64)
    return responses[arr], observed_mask[arr], n_dropped


def sample_genuine(
    scores_pool: np.ndarray,
    pool_idx: np.ndarray,
    n: int,
    mode: str,
    rng: np.random.Generator,
) -> np.ndarray:
    z = (scores_pool - scores_pool.mean()) / max(scores_pool.std(), 1e-6)
    if mode == "bias_200":
        logits = 3.5 * z
        w = expit(logits - np.percentile(logits, 91.5))
    elif mode == "bias_250":
        logits = 4.4 * z
        w = expit(logits - np.percentile(logits, 95.8))
    elif mode == "bimodal":
        # Two clusters: cursinho elite (~800) + anxious mid-tier (~540), valley near 660
        w_hi = np.exp(-0.5 * ((scores_pool - 810.0) / 48.0) ** 2)
        w_lo = 0.65 * np.exp(-0.5 * ((scores_pool - 540.0) / 45.0) ** 2)
        w = 0.01 + w_hi + w_lo
    elif mode == "hard_gt750":
        eligible = np.flatnonzero(scores_pool >= 750.0)
        chosen = rng.choice(eligible, size=min(n, len(eligible)), replace=False)
        return pool_idx[chosen]
    else:
        raise ValueError(f"Unknown sampling mode: {mode}")

    p = np.maximum(w, 1e-12)
    p /= p.sum()
    chosen = rng.choice(len(pool_idx), size=n, replace=False, p=p)
    return pool_idx[chosen]


def generate_scenario(
    ds,
    pool_idx: np.ndarray,
    scenario: str,
    seed: int,
) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Generate (responses, mask, is_poison, genuine_scores) for one adversarial scenario."""
    rng = np.random.default_rng(seed)
    scores_pool = ds.scores[pool_idx]
    n_items = ds.responses.shape[1]

    # Configure (sampling_mode, {poison_kind: count})
    cfg: dict[str, tuple[str, dict[str, int]]] = {
        "P0_clean_plus200": ("bias_200", {}),
        "P1_fake_perfects_20pct": ("bias_200", {"fake_perf": 2000}),
        "P2_bot_spam_25pct": ("bias_200", {"bot_spam": 2500}),
        "P3_wrong_booklet_20pct": ("bias_200", {"wrong_booklet": 2000}),
        "P4_viral_clone_20pct": ("bias_200", {"viral_clone": 2000}),
        "P5_wishful_flippers_20pct": ("bias_200", {"wishful_flip": 2000}),
        "P6_bimodal_bias_15pct": (
            "bimodal",
            {"fake_perf": 600, "bot_spam": 500, "wrong_booklet": 400},
        ),
        "P7_hard_gt750_15pct": (
            "hard_gt750",
            {"fake_perf": 600, "bot_spam": 500, "wrong_booklet": 400},
        ),
        "P8_kitchen_sink_30pct": (
            "bias_250",
            {
                "fake_perf": 900,
                "bot_spam": 600,
                "wrong_booklet": 500,
                "viral_clone": 500,
                "wishful_flip": 500,
            },
        ),
    }
    mode, p_counts = cfg[scenario]
    n_pois = sum(p_counts.values())
    n_gen = N_SAMPLE - n_pois

    gen_idx = sample_genuine(scores_pool, pool_idx, n_gen, mode, rng)
    u_gen = ds.responses[gen_idx].copy()
    m_gen = ds.observed_mask[gen_idx].copy()
    y_gen = ds.scores[gen_idx].copy()

    if n_pois == 0:
        return u_gen, m_gen, np.zeros(n_gen, dtype=bool), y_gen

    pois_blocks: list[np.ndarray] = []

    if "fake_perf" in p_counts:
        k = p_counts["fake_perf"]
        blk = np.ones((k, n_items), dtype=np.float64)
        for i in range(k):
            if rng.random() >= 0.70:
                n_miss = int(rng.integers(1, 3))
                blk[i, rng.choice(n_items, size=n_miss, replace=False)] = 0.0
        pois_blocks.append(blk)

    if "bot_spam" in p_counts:
        k = p_counts["bot_spam"]
        blk = np.zeros((k, n_items), dtype=np.float64)
        # Half random A-E (~20%), half constant single-letter mash (fixed gabarito match pattern)
        half = k // 2
        blk[:half] = (rng.random((half, n_items)) < 0.20).astype(np.float64)
        gab_letters = np.array([ds.gabarito[j] for j in ds.valid_item_indices])
        for i in range(half, k):
            letter = rng.choice(["A", "B", "C", "D", "E"])
            blk[i] = (gab_letters == letter).astype(np.float64)
        pois_blocks.append(blk)

    if "wrong_booklet" in p_counts:
        k = p_counts["wrong_booklet"]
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

    if "viral_clone" in p_counts:
        # 5 viral cursinho/leaked-key templates copied by hundreds of students (some with 1 edit)
        k = p_counts["viral_clone"]
        n_templates = 5
        templates = []
        for _ in range(n_templates):
            # High-accuracy key (37/44 right) with 7 controversial items wrong
            t = np.ones(n_items, dtype=np.float64)
            t[rng.choice(n_items, size=7, replace=False)] = 0.0
            templates.append(t)
        blk = np.zeros((k, n_items), dtype=np.float64)
        for i in range(k):
            row = templates[i % n_templates].copy()
            # 80% exact copy-paste, 20% tweak 1 answer
            if rng.random() >= 0.80:
                j_flip = int(rng.integers(0, n_items))
                row[j_flip] = 1.0 - row[j_flip]
            blk[i] = row
        pois_blocks.append(blk)

    if "wishful_flip" in p_counts:
        # Genuine students who optimistically mark 50% of their missed items as correct
        k = p_counts["wishful_flip"]
        donors = rng.integers(0, n_gen, size=k)
        blk = u_gen[donors].copy()
        for i in range(k):
            misses = np.flatnonzero(blk[i] == 0.0)
            if len(misses) > 0:
                flips = misses[rng.random(len(misses)) < 0.50]
                blk[i, flips] = 1.0
        pois_blocks.append(blk)

    u_pois = np.vstack(pois_blocks)
    m_pois = np.ones_like(u_pois, dtype=bool)
    u_all = np.vstack([u_gen, u_pois])
    m_all = np.vstack([m_gen, m_pois])
    is_p = np.concatenate([np.zeros(n_gen, dtype=bool), np.ones(n_pois, dtype=bool)])
    order = rng.permutation(len(u_all))
    return u_all[order], m_all[order], is_p[order], y_gen


def eval_band_errors(y_true: np.ndarray, y_pred: np.ndarray) -> dict:
    err = y_pred - y_true
    ae = np.abs(err)
    bands = {
        "all": np.ones_like(y_true, dtype=bool),
        "500_700": (y_true >= 500) & (y_true < 700),
        "700_800": (y_true >= 700) & (y_true < 800),
        "800_900": (y_true >= 800) & (y_true < 900),
        "900_975": y_true >= 900,
    }
    res = {}
    for bname, mask in bands.items():
        res[bname] = {
            "mae": round(float(ae[mask].mean()), 2),
            "bias": round(float(err[mask].mean()), 2),
        }
    return res


def binned_error_curve(
    y_true: np.ndarray, y_pred: np.ndarray, edges: np.ndarray
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Return (bin_centers, mean_signed_error, mae) across official score bins."""
    centers, biases, maes = [], [], []
    err = y_pred - y_true
    for lo, hi in zip(edges[:-1], edges[1:], strict=True):
        m = (y_true >= lo) & (y_true < hi)
        if m.sum() >= 30:
            centers.append(0.5 * (lo + hi))
            biases.append(float(err[m].mean()))
            maes.append(float(np.abs(err[m]).mean()))
    return np.asarray(centers), np.asarray(biases), np.asarray(maes)


def main() -> None:
    t0 = time.perf_counter()
    OUT_DIR.mkdir(parents=True, exist_ok=True)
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

    rng = np.random.default_rng(BASE_SEED)
    perm = rng.permutation(len(ds.scores))
    te_idx = perm[:N_TEST]
    pool_idx = perm[N_TEST:]
    u_test, m_test, y_test = ds.responses[te_idx], ds.observed_mask[te_idx], ds.scores[te_idx]
    pop_mean = float(ds.scores.mean())

    scenarios = [
        ("P0_clean_plus200", "Clean +200 pt Bias (0% Poison)"),
        ("P1_fake_perfects_20pct", "20% Fake Perfects (42-44/44)"),
        ("P2_bot_spam_25pct", "25% Random + All-Same-Letter Bots"),
        ("P3_wrong_booklet_20pct", "20% Wrong Booklet / Half-Shifted"),
        ("P4_viral_clone_20pct", "20% Viral Cloned Key Templates"),
        ("P5_wishful_flippers_20pct", "20% Wishful-Thinking Flippers"),
        ("P6_bimodal_bias_15pct", "Bimodal Selection Bias + 15% Mix"),
        ("P7_hard_gt750_15pct", "Hard Cutoff >=750 (+285pt) + 15%"),
        ("P8_kitchen_sink_30pct", "Kitchen-Sink 30% Attack (+250pt)"),
    ]

    results: dict[str, dict] = {"prior_bank": ref, "scenarios": {}}
    plot_curves: dict[str, dict[str, np.ndarray]] = {}

    print("==================== EXPERIMENT 06: M0 vs M1_robust (2020 MT) ====================")
    for idx_s, (s_key, s_title) in enumerate(scenarios):
        u_tr, m_tr, is_p, y_gen = generate_scenario(ds, pool_idx, s_key, seed=BASE_SEED + idx_s)
        shift = float(y_gen.mean() - pop_mean)

        # M0: Original Naive 3PL MML + full [Q15, Q85] blind alignment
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
            ref_b_center=ref["b_med"],
            ref_b_scale=ref["b_q15_q85"],
            trim_quantiles=(0.15, 0.85),
        )
        yp0, _ = score_on_inep_scale("MT", a0, b0, m0.c, u_test, m_test)

        # M1_lz: Classic l_z < -2.0 filter only (for reference)
        lz0 = compute_person_fit_lz(m0, u_tr, m_tr)
        keep_lz = lz0 >= -2.0
        m1_lz = fit_3pl_mml(
            u_tr[keep_lz],
            m_tr[keep_lz],
            n_quad=INEP_N_QUAD,
            quad_range=INEP_QUAD_RANGE,
            d_const=DEFAULT_D,
            prior=PriorConfig.bilog_default(),
            max_iter=85,
            tol=3e-4,
        )
        a1l, b1l, _, _ = robust_align_params(
            m1_lz.a * DEFAULT_D,
            m1_lz.b,
            ref_b_center=ref["b_med"],
            ref_b_scale=ref["b_q15_q85"],
            trim_quantiles=(0.15, 0.85),
        )
        yp1_lz, _ = score_on_inep_scale("MT", a1l, b1l, m1_lz.c, u_test, m_test)

        # M1_robust: Duplicate-pattern cap + Contamination-Mixture EM + Historical Prior
        #            + Split-Half l_z + [Q40, Q85] unsaturated medium-hard item-bank alignment
        u_cap, m_cap, n_dedup = dedup_cap_responses(
            u_tr, m_tr, max_copies=5, seed=BASE_SEED + idx_s
        )
        m1_rob = fit_3pl_mml_robust(
            u_cap,
            m_cap,
            n_quad=INEP_N_QUAD,
            quad_range=INEP_QUAD_RANGE,
            prior=robust_prior,
            p_perf=0.975,
            split_half_lz_cutoff=-2.2,
            max_iter=85,
            tol=3e-4,
        )
        a1r, b1r, _, _ = robust_align_params(
            m1_rob.model.a * DEFAULT_D,
            m1_rob.model.b,
            ref_b_center=ref["b_med"],
            ref_b_scale=ref["b_q40_q85"],
            trim_quantiles=(0.40, 0.85),
        )
        yp1_r, _ = score_on_inep_scale("MT", a1r, b1r, m1_rob.model.c, u_test, m_test)

        def _pack(a_al, b_al, c_al, yp):
            return {
                "b_r": round(float(pearsonr(b_al, b_off).statistic), 4),
                "b_mae": round(float(np.mean(np.abs(b_al - b_off))), 4),
                "a_r": round(float(pearsonr(a_al, a_off).statistic), 4),
                "c_mae": round(float(np.mean(np.abs(c_al - c_off))), 4),
                "bands": eval_band_errors(y_test, yp),
            }

        e0 = _pack(a0, b0, m0.c, yp0)
        e1l = _pack(a1l, b1l, m1_lz.c, yp1_lz)
        e1r = _pack(a1r, b1r, m1_rob.model.c, yp1_r)

        results["scenarios"][s_key] = {
            "title": s_title,
            "genuine_mean": round(float(y_gen.mean()), 1),
            "genuine_shift": round(shift, 1),
            "poison_pct": round(float(100 * is_p.mean()), 1),
            "dedup_dropped": int(n_dedup),
            "M0_naive": e0,
            "M1_lz_only": e1l,
            "M1_robust": e1r,
        }
        plot_curves[s_key] = {"title": s_title, "yp0": yp0, "yp1_lz": yp1_lz, "yp1_r": yp1_r}

        print(
            f"\n{s_key:26s} (gen_mean={y_gen.mean():.0f} [{shift:+.0f}], "
            f"poison={100*is_p.mean():.0f}%, dedup_drop={n_dedup})"
        )
        for lbl, ev in [("M0_naive ", e0), ("M1_lz    ", e1l), ("M1_robust", e1r)]:
            bd = ev["bands"]
            print(
                f"  {lbl} | b_r={ev['b_r']:.3f} b_MAE={ev['b_mae']:.3f} a_r={ev['a_r']:.3f} | "
                f"700-800={bd['700_800']['mae']:5.1f}({bd['700_800']['bias']:+5.1f}) "
                f"800-900={bd['800_900']['mae']:5.1f}({bd['800_900']['bias']:+5.1f}) "
                f"900-975={bd['900_975']['mae']:5.1f}({bd['900_975']['bias']:+5.1f})"
            )

    (OUT_DIR / "metrics.json").write_text(json.dumps(results, indent=2))

    # Plot 1: 3x3 Grid of Signed Error & MAE curves (M0 vs M1_lz vs M1_robust) from 400 to 975
    edges = np.arange(400.0, 976.0, 25.0)
    fig, axes = plt.subplots(3, 3, figsize=(15, 11.5), sharex=True, sharey=True)
    for ax, (s_key, s_title) in zip(axes.flat, scenarios, strict=True):
        pc = plot_curves[s_key]
        c0, b0_c, m0_c = binned_error_curve(y_test, pc["yp0"], edges)
        cl, bl_c, ml_c = binned_error_curve(y_test, pc["yp1_lz"], edges)
        cr, br_c, mr_c = binned_error_curve(y_test, pc["yp1_r"], edges)

        ax.axhline(0.0, color="black", lw=0.9, ls="--", alpha=0.6)
        ax.axvspan(750, 975, color="#e8f4f8", alpha=0.55)
        ax.plot(c0, b0_c, color="#d62728", lw=2.0, label="M0 Naive (Bias)")
        ax.plot(cl, bl_c, color="#ff7f0e", lw=1.4, ls=":", label="M1 l_z-only (Bias)")
        ax.plot(cr, br_c, color="#1f77b4", lw=2.2, label="M1 Robust (Bias)")
        ax.fill_between(cr, br_c - mr_c, br_c + mr_c, color="#1f77b4", alpha=0.12)

        e0_hi = results["scenarios"][s_key]["M0_naive"]["bands"]["800_900"]["mae"]
        er_hi = results["scenarios"][s_key]["M1_robust"]["bands"]["800_900"]["mae"]
        e0_900 = results["scenarios"][s_key]["M0_naive"]["bands"]["900_975"]["mae"]
        er_900 = results["scenarios"][s_key]["M1_robust"]["bands"]["900_975"]["mae"]
        ax.set_title(
            f"{s_title}\n"
            f"800-900 MAE: {e0_hi:.0f}->{er_hi:.0f} | 900+ MAE: {e0_900:.0f}->{er_900:.0f}",
            fontsize=8.8,
        )
        ax.set_ylim(-85, 85)
        ax.set_xlim(400, 975)
        ax.grid(alpha=0.25)

    axes[0, 0].legend(fontsize=8, loc="lower left")
    for ax in axes[2, :]:
        ax.set_xlabel("Official 2020 NU_NOTA_MT")
    for ax in axes[:, 0]:
        ax.set_ylabel("Signed Error: Pred - Official (pts)")
    fig.suptitle(
        "ENEM 2020 MT: Original M0 vs. New M1 Robust Error Profile Across 9 Adversarial Regimes\n"
        "(Shaded blue region = target high-score zone 750-975; band = M1 Robust ±MAE)",
        fontsize=11.5,
    )
    fig.tight_layout()
    fig.savefig(OUT_DIR / "error_profile_m0_vs_m1.png", dpi=150)
    plt.close(fig)

    # Plot 2: Side-by-side MAE comparison bar chart (800-900, 900-975, and item a_r)
    fig, axes = plt.subplots(1, 3, figsize=(15, 5.2))
    labels = [s[0].split("_", 1)[0] + "\n" + s[1].split("(")[0].strip()[:18] for s in scenarios]
    x = np.arange(len(scenarios))
    w = 0.27

    for ax, metric_fn, title, ylabel in [
        (
            axes[0],
            lambda d: d["bands"]["800_900"]["mae"],
            "800-900 Score MAE (Lower = Better)",
            "MAE (ENEM pts)",
        ),
        (
            axes[1],
            lambda d: d["bands"]["900_975"]["mae"],
            "900-975 Score MAE (Lower = Better)",
            "MAE (ENEM pts)",
        ),
        (
            axes[2],
            lambda d: d["a_r"],
            "Item Discrimination Recovery r(a) (Higher = Better)",
            "Pearson r vs Official NU_PARAM_A",
        ),
    ]:
        v0 = [metric_fn(results["scenarios"][s[0]]["M0_naive"]) for s in scenarios]
        vl = [metric_fn(results["scenarios"][s[0]]["M1_lz_only"]) for s in scenarios]
        vr = [metric_fn(results["scenarios"][s[0]]["M1_robust"]) for s in scenarios]
        ax.bar(x - w, v0, width=w, color="#d62728", alpha=0.85, label="M0: Original Naive")
        ax.bar(x, vl, width=w, color="#ff7f0e", alpha=0.80, label="M1: l_z-only Filter")
        ax.bar(x + w, vr, width=w, color="#1f77b4", alpha=0.90, label="M1: New Robust Pipeline")
        ax.set_xticks(x)
        ax.set_xticklabels(labels, rotation=42, ha="right", fontsize=7.5)
        ax.set_title(title, fontsize=9.5)
        ax.set_ylabel(ylabel)
        ax.grid(axis="y", alpha=0.25)
    axes[0].legend(fontsize=8)
    fig.tight_layout()
    fig.savefig(OUT_DIR / "adversarial_summary_bars.png", dpi=150)
    plt.close(fig)

    print(f"\nCompleted Experiment 06 in {time.perf_counter() - t0:.1f}s. Saved to {OUT_DIR}/")


if __name__ == "__main__":
    main()
