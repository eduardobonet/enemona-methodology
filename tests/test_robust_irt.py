"""Unit tests for Contamination-Mixture robust 3PL MML-EM, person-fit l_z, and alignment."""

from __future__ import annotations

import numpy as np
import polars as pl
import pytest
from scipy.optimize import check_grad

from enemona.data import AreaDataset
from enemona.irt import DEFAULT_D, PriorConfig, fit_3pl_mml, icc_3pl, make_normal_quadrature
from enemona.robust_irt import (
    INEP_2009_SCALE,
    INEP_N_QUAD,
    INEP_QUAD_RANGE,
    _estimate_empirical_prior_weights,
    _score_inversion_loss_and_grad,
    compute_item_fisher_se,
    compute_person_fit_lz,
    compute_split_half_lz,
    dedup_cap_responses,
    detect_abandoned_items_from_scores,
    fit_3pl_mml_robust,
    near_dedup_cap_responses,
    piecewise_unwarp_params,
    recover_params_from_official_scores,
    robust_align_params,
    score_on_inep_scale,
    simulate_biased_poisoned_sample,
)


def test_piecewise_unwarp_preserves_monotonicity_and_fixes_stretched_easy_tail() -> None:
    b_true = np.linspace(-0.2, 3.0, 45)
    # Simulate Gaussian MML stretch on easy tail (slope 2.5x wider below Q40)
    q40 = float(np.quantile(b_true, 0.40))
    b_est = np.where(b_true >= q40, (b_true - 1.5) / 0.7, (q40 - 1.5) / 0.7 + (b_true - q40) / 0.3)
    a_est = np.full(45, 1.2)
    q08_r, q40_r, q50_r, q85_r = np.quantile(b_true, [0.08, 0.40, 0.50, 0.85])

    a_uw, b_uw, sig_lo, sig_hi = piecewise_unwarp_params(
        a_est,
        b_est,
        ref_b_q08=float(q08_r),
        ref_b_q40=float(q40_r),
        ref_b_q50=float(q50_r),
        ref_b_q85=float(q85_r),
    )
    assert np.all(np.diff(b_uw) > 0.0)  # strictly monotonic
    assert sig_lo < sig_hi
    assert float(np.mean(np.abs(b_uw - b_true))) < 0.08
    assert np.all(a_uw > 0.0)


def test_dedup_cap_responses_caps_viral_clones() -> None:
    rng = np.random.default_rng(7)
    unique_rows = (rng.random((20, 44)) < 0.5).astype(np.float64)
    clones = np.ones((50, 44), dtype=np.float64)
    u = np.vstack([unique_rows, clones])
    u_cap, mask_cap, dropped = dedup_cap_responses(u, max_copies=5, seed=7)
    assert mask_cap is None
    assert dropped == 45
    assert u_cap.shape == (25, 44)


def test_robust_mixture_em_recovers_params_under_bias_and_15pct_poison() -> None:
    rng = np.random.default_rng(123)
    n_genuine = 5100
    n_perf = 360  # 6% fake perfects
    n_spam = 300  # 5% random clickers
    n_shift = 240  # 4% shifted/wrong-booklet
    n_items = 35

    a_true = rng.uniform(0.8, 1.8, size=n_items)
    b_true = np.linspace(-0.8, 2.4, n_items)
    c_true = rng.uniform(0.14, 0.24, size=n_items)

    # High-score biased genuine sample: theta ~ N(+0.9, 0.8^2)
    theta_gen = rng.normal(0.9, 0.8, size=n_genuine)
    p_gen = icc_3pl(theta_gen, a_true, b_true, c_true).T
    u_gen = (rng.random(p_gen.shape) < p_gen).astype(np.float64)

    # Poisoned submissions: fake perfects + random spam + wrong-booklet
    u_perf = np.ones((n_perf, n_items), dtype=np.float64)
    u_spam = (rng.random((n_spam, n_items)) < 0.20).astype(np.float64)
    u_shift = (rng.random((n_shift, n_items)) < 0.22).astype(np.float64)

    u_all = np.vstack([u_gen, u_perf, u_spam, u_shift])
    p_type = np.concatenate(
        [
            np.zeros(n_genuine, dtype=np.int8),
            np.ones(n_perf, dtype=np.int8),
            np.full(n_spam, 2, dtype=np.int8),
            np.full(n_shift, 3, dtype=np.int8),
        ]
    )
    order = rng.permutation(len(u_all))
    u_all = u_all[order]
    p_type = p_type[order]
    is_poison = p_type > 0

    naive = fit_3pl_mml(u_all, n_quad=40, quad_range=(-4.0, 4.0), max_iter=80, tol=5e-4)
    rob = fit_3pl_mml_robust(
        u_all, n_quad=40, quad_range=(-4.0, 4.0), prior=PriorConfig.bilog_default(), max_iter=80
    )

    # Align both to true b_true quantile scale
    ref_center = float(np.median(b_true))
    ref_scale = float(np.quantile(b_true, 0.85) - np.quantile(b_true, 0.15))

    a_nv, b_nv, _, _ = robust_align_params(
        naive.a * DEFAULT_D, naive.b, ref_b_center=ref_center, ref_b_scale=ref_scale
    )
    a_rb, b_rb, _, _ = robust_align_params(
        rob.model.a * DEFAULT_D, rob.model.b, ref_b_center=ref_center, ref_b_scale=ref_scale
    )

    a_true_log = a_true * DEFAULT_D
    # Robust mixture EM should strongly beat naive MML on both a and b under 15% poison
    b_mae_naive = float(np.mean(np.abs(b_nv - b_true)))
    b_mae_rob = float(np.mean(np.abs(b_rb - b_true)))
    a_corr_rob = float(np.corrcoef(a_rb, a_true_log)[0, 1])

    assert b_mae_rob < b_mae_naive
    assert b_mae_rob < 0.12
    assert float(np.corrcoef(b_rb, b_true)[0, 1]) > 0.985
    assert a_corr_rob > 0.88

    # Contamination posterior should cleanly separate genuine vs poisoned
    assert float(rob.genuine_prob[~is_poison].mean()) > 0.85
    assert float(rob.genuine_prob[is_poison].mean()) < 0.25

    # Fisher SEs should be positive and finite
    assert np.all(np.isfinite(rob.se_b)) and np.all(rob.se_b > 0.0)

    # Person-fit l_z flags spam/wrong-booklet lower than genuine (while fake perfects have l_z > 0)
    lz = compute_person_fit_lz(rob.model, u_all)
    assert np.all(np.isfinite(lz))
    assert float(lz[p_type == 0].mean()) > float(lz[p_type >= 2].mean())
    assert float(rob.perfect_prob[p_type == 1].mean()) > 0.80


def test_compute_item_fisher_se_positive_for_high_discrimination() -> None:
    theta, w = make_normal_quadrature(n_quad=40, low=-4.0, high=4.0)
    a = np.array([0.5, 2.2, 3.8, 4.8])
    b = np.array([-1.0, 0.5, 1.5, 2.5])
    c = np.array([0.2, 0.2, 0.15, 0.18])
    n_mat = np.broadcast_to(500.0 * w[None, :], (len(a), len(theta))).copy()

    se_a, se_b, se_c = compute_item_fisher_se(
        a, b, c, theta, n_mat, d_const=1.0, prior=PriorConfig.bilog_default()
    )
    assert np.all(np.isfinite(se_a)) and np.all(se_a > 0.0)
    assert np.all(np.isfinite(se_b)) and np.all(se_b > 0.0)
    assert np.all(np.isfinite(se_c)) and np.all(se_c > 0.0)


def test_dedup_cap_responses_respects_observed_mask_and_nans() -> None:
    # 6 EN students and 6 ES students with identical bits on common items (cols 4..9)
    u = np.ones((12, 10), dtype=np.float64)
    mask = np.ones((12, 10), dtype=bool)
    mask[:6, 2:4] = False  # EN skips ES
    mask[6:, 0:2] = False  # ES skips EN
    u[~mask] = np.nan

    u_cap, m_cap, dropped = dedup_cap_responses(u, mask, max_copies=4, seed=42)
    assert m_cap is not None
    # Each track has 6 identical rows -> capped to 4 each -> 8 total, 4 dropped (not collapsed!)
    assert u_cap.shape == (8, 10)
    assert dropped == 4
    assert int(m_cap[:, 0].sum()) == 4
    assert int(m_cap[:, 2].sum()) == 4

    with pytest.raises(ValueError, match="max_copies"):
        dedup_cap_responses(u, mask, max_copies=0)


def test_near_dedup_cap_responses_caps_tweaked_clones_and_preserves_ceiling() -> None:
    rng = np.random.default_rng(19)
    n_items = 44
    # 200 unique genuine students (around 50-85% correct)
    u_gen = (rng.random((200, n_items)) < 0.65).astype(np.float64)
    # 30 genuine top scorers (42-44/44) that should be ceiling-exempt
    u_top = np.ones((30, n_items), dtype=np.float64)
    for i in range(30):
        u_top[i, rng.choice(n_items, size=2, replace=False)] = 0.0
    # 120 tweaked clones of a 31/44 cursinho template (2 random bit flips each)
    template = np.zeros(n_items, dtype=np.float64)
    template[:31] = 1.0
    u_clones = np.tile(template, (120, 1))
    for i in range(120):
        flip = rng.choice(n_items, size=2, replace=False)
        u_clones[i, flip] = 1.0 - u_clones[i, flip]

    u_all = np.vstack([u_gen, u_top, u_clones])
    u_cap, _, dropped = near_dedup_cap_responses(
        u_all, max_hamming=4, max_cluster_copies=6, ceiling_exempt_prop=0.90, seed=19
    )
    # Clones should be heavily pruned while genuine and top rows remain essentially intact
    assert dropped >= 90
    assert u_cap.shape[0] <= 260
    # All 30 ceiling-exempt top rows (>=40/44) preserved
    assert int((u_cap.sum(axis=1) >= 40).sum()) >= 30

    # Floor-exemption check: genuine sparse low-score rows (<= 6/44) must NOT be wiped out
    u_low = np.zeros((40, n_items), dtype=np.float64)
    for i in range(40):
        u_low[i, rng.choice(n_items, size=4, replace=False)] = 1.0
    u_low_cap, _, low_dropped = near_dedup_cap_responses(
        u_low, max_hamming=4, max_cluster_copies=5, floor_exempt_prop=0.15, seed=19
    )
    assert low_dropped == 0 and u_low_cap.shape[0] == 40

    # Edge case: max_hamming >= n_items must still merge all same-mask non-exempt patterns
    u_small = np.array([[1, 1, 0, 0], [0, 0, 1, 1], [1, 0, 1, 0], [0, 1, 0, 1]], dtype=np.float64)
    u_sm_cap, _, sm_drop = near_dedup_cap_responses(
        u_small, max_hamming=4, max_cluster_copies=2, seed=19
    )
    assert sm_drop == 2 and u_sm_cap.shape == (2, 4)


def test_simulate_biased_poisoned_sample_rounding_and_alignment() -> None:
    rng = np.random.default_rng(99)
    n_pool, n_items = 50, 10
    u = (rng.random((n_pool, n_items)) < 0.5).astype(np.float64)
    mask = np.ones((n_pool, n_items), dtype=bool)
    scores = np.linspace(400.0, 900.0, n_pool)
    ds = AreaDataset(
        year=2021,
        area="MT",
        co_prova=899,
        responses=u,
        observed_mask=mask,
        scores=scores,
        gabarito="A" * n_items,
        valid_item_indices=np.arange(n_items),
        metadata=pl.DataFrame({"id": np.arange(n_pool)}),
    )

    # Edge case that previously caused n_book = -1 crash under banker's rounding
    sim = simulate_biased_poisoned_sample(
        ds,
        np.arange(n_pool),
        n_samples=20,
        poison_rate=0.15,  # n_poison = 3
        poison_mix=(0.5, 0.5, 0.0),
        seed=5,
    )
    assert sim.responses.shape == (20, n_items)
    assert int(sim.is_poison.sum()) == 3
    # Verify exact 1-to-1 alignment of responses[~is_poison], genuine_scores, and source indices
    np.testing.assert_array_equal(sim.genuine_scores, ds.scores[sim.genuine_source_indices])
    np.testing.assert_array_equal(
        sim.responses[~sim.is_poison], ds.responses[sim.genuine_source_indices]
    )

    with pytest.raises(ValueError, match="poison_rate"):
        simulate_biased_poisoned_sample(ds, np.arange(n_pool), n_samples=10, poison_rate=1.0)
    with pytest.raises(ValueError, match="non-negative"):
        simulate_biased_poisoned_sample(
            ds, np.arange(n_pool), n_samples=10, poison_rate=0.2, poison_mix=(-0.1, 0.6, 0.5)
        )


def test_piecewise_unwarp_exact_q50_recentering_and_jacobian() -> None:
    b_true = np.linspace(-0.2, 3.0, 45)
    q40 = float(np.quantile(b_true, 0.40))
    b_est = np.where(b_true >= q40, (b_true - 1.5) / 0.7, (q40 - 1.5) / 0.7 + (b_true - q40) / 0.3)
    a_est = np.full(45, 1.2)
    q08_r, q40_r, q50_r, q85_r = [float(x) for x in np.quantile(b_true, [0.08, 0.40, 0.50, 0.85])]

    a_uw, b_uw, sig_lo, sig_hi = piecewise_unwarp_params(
        a_est,
        b_est,
        ref_b_q08=q08_r,
        ref_b_q40=q40_r,
        ref_b_q50=q50_r,
        ref_b_q85=q85_r,
    )
    # Exact recentering: median item (index 22 of 45 sorted) maps to ref_b_q50 to machine precision
    assert abs(b_uw[22] - q50_r) < 1e-10
    assert sig_lo >= 0.10 and sig_hi >= 0.10
    # Check local Jacobian matches true finite difference of phi(b) holding quantiles fixed
    eps = 1e-6
    q40_e, q50_e, q85_e = [float(x) for x in np.quantile(b_est, [0.40, 0.50, 0.85])]
    w = max(0.20 * (q85_e - q40_e), 0.15)
    offset_q50 = (sig_hi - sig_lo) * w * float(np.logaddexp(0.0, (q40_e - q50_e) / w))
    mu_hi = q50_r - sig_hi * q50_e - offset_q50

    def _phi(x: np.ndarray) -> np.ndarray:
        return (sig_hi * x + mu_hi) + (sig_hi - sig_lo) * w * np.logaddexp(0.0, (q40_e - x) / w)

    fd_slope = (_phi(b_est + eps) - _phi(b_est - eps)) / (2.0 * eps)
    np.testing.assert_allclose(a_est / a_uw, fd_slope, rtol=1e-7)


def test_split_half_lz_observed_midpoint_nans_and_p_perf_validation() -> None:
    rng = np.random.default_rng(77)
    n_students, n_items = 300, 20
    a_t = rng.uniform(0.8, 1.5, size=n_items)
    b_t = np.linspace(-1.0, 1.5, n_items)
    c_t = np.full(n_items, 0.2)
    th = rng.normal(0.0, 1.0, size=n_students)
    u = (rng.random((n_students, n_items)) < icc_3pl(th, a_t, b_t, c_t).T).astype(np.float64)
    mask = np.ones_like(u, dtype=bool)
    mask[:150, 4:8] = False  # EN track
    mask[150:, 0:4] = False  # ES track
    u[~mask] = np.nan

    with pytest.raises(ValueError, match="p_perf"):
        fit_3pl_mml_robust(u, mask, p_perf=1.0)

    res = fit_3pl_mml_robust(u, mask, max_iter=20, tol=1e-3, split_half_lz_cutoff=-3.0)
    lz_f, lz_h1, lz_h2 = compute_split_half_lz(res.model, u, mask)
    assert np.all(np.isfinite(lz_f))
    assert np.all(np.isfinite(lz_h1))
    assert np.all(np.isfinite(lz_h2))
    assert np.all(np.isfinite(res.model.b))


def test_recover_params_from_official_scores_recovers_synthetic_3pl() -> None:
    rng = np.random.default_rng(1234)
    n_students, n_items = 2500, 18
    a_true = rng.uniform(1.0, 2.8, size=n_items)
    b_true = np.linspace(-0.2, 2.4, n_items)
    c_true = rng.uniform(0.10, 0.25, size=n_items)
    theta = rng.normal(0.2, 1.0, size=n_students)
    p = icc_3pl(theta, a_true, b_true, c_true, d_const=1.0).T
    u = (rng.random(p.shape) < p).astype(np.float64)
    y_true, _ = score_on_inep_scale("MT", a_true, b_true, c_true, u)

    a_h, b_h, c_h, rmse = recover_params_from_official_scores("MT", u, y_true, max_iter=200)
    assert rmse < 0.25
    assert float(np.corrcoef(a_h, a_true)[0, 1]) > 0.995
    assert float(np.corrcoef(b_h, b_true)[0, 1]) > 0.98
    assert float(np.mean(np.abs(b_h - b_true))) < 0.12
    assert float(np.mean(np.abs(c_h - c_true))) < 0.04


def test_score_on_inep_scale_strict_dominance_monotonicity() -> None:
    """Property test: if X got right every item Y got right plus >=1 more, Score(X) > Score(Y)."""
    rng = np.random.default_rng(2026)
    n_items = 44
    a_log = rng.uniform(0.4, 3.5, size=n_items)
    b_2009 = np.linspace(-0.5, 3.0, n_items)
    c = rng.uniform(0.08, 0.28, size=n_items)

    # 30 diverse baseline response sheets spanning low, medium, and near-ceiling raw counts
    y_sheets = (rng.random((30, n_items)) < rng.uniform(0.15, 0.90, size=(30, 1))).astype(
        np.float64
    )
    base_scores, _ = score_on_inep_scale("MT", a_log, b_2009, c, y_sheets)

    miss_r, miss_c = np.nonzero(y_sheets < 0.5)
    x_sheets = y_sheets[miss_r].copy()
    x_sheets[np.arange(len(miss_r)), miss_c] = 1.0
    flipped_scores, _ = score_on_inep_scale("MT", a_log, b_2009, c, x_sheets)

    deltas = flipped_scores - base_scores[miss_r]
    assert np.all(deltas > 0.0), f"Strict monotonicity violated: min delta = {deltas.min()}"


def test_score_inversion_gradient_matches_finite_difference() -> None:
    rng = np.random.default_rng(99)
    n_students, n_items = 60, 10
    a_t = rng.uniform(0.7, 2.5, size=n_items)
    b_t = np.linspace(-0.8, 2.2, n_items)
    c_t = rng.uniform(0.10, 0.25, size=n_items)
    th = rng.normal(0.5, 0.8, size=n_students)
    u = (rng.random((n_students, n_items)) < icc_3pl(th, a_t, b_t, c_t, d_const=1.0).T).astype(
        np.float64
    )
    mask = np.ones_like(u, dtype=bool)
    mask[:30, 2:4] = False
    mask[30:, 0:2] = False
    u_masked = np.where(mask, u, np.nan)
    y, _ = score_on_inep_scale("LC", a_t, b_t, c_t, u_masked, mask)
    a2009, b2009 = INEP_2009_SCALE["LC"]
    th_star = (y - b2009) / a2009

    grid, pw = make_normal_quadrature(
        n_quad=INEP_N_QUAD, low=INEP_QUAD_RANGE[0], high=INEP_QUAD_RANGE[1]
    )
    log_pw = np.log(np.maximum(pw, 1e-300))
    log_emp = np.log(_estimate_empirical_prior_weights(th_star, grid))
    x_eval = np.concatenate(
        [
            np.log(rng.uniform(0.8, 2.2, size=n_items)),
            rng.uniform(-0.5, 2.0, size=n_items),
            np.log(rng.uniform(0.12, 0.28, size=n_items) / 0.8),
        ]
    )

    for all_obs, lam_eff in [(True, 0.05), (False, 0.05), (False, 0.0)]:
        if all_obs:
            u_pos, u_neg = u, 1.0 - u
        else:
            u_pos = np.where(mask, u, 0.0)
            u_neg = np.where(mask, 1.0 - u, 0.0)

        def _f(
            x: np.ndarray,
            up: np.ndarray = u_pos,
            un: np.ndarray = u_neg,
            ao: bool = all_obs,
            le: float = lam_eff,
        ) -> float:
            val, _ = _score_inversion_loss_and_grad(
                x, up, un, ao, th_star, grid, log_pw, log_emp, lam_eff=le
            )
            return val

        def _g(
            x: np.ndarray,
            up: np.ndarray = u_pos,
            un: np.ndarray = u_neg,
            ao: bool = all_obs,
            le: float = lam_eff,
        ) -> np.ndarray:
            _, grad = _score_inversion_loss_and_grad(
                x, up, un, ao, th_star, grid, log_pw, log_emp, lam_eff=le
            )
            return grad

        grad_norm = float(np.linalg.norm(_g(x_eval)))
        err = float(check_grad(_f, _g, x_eval))
        assert err / max(grad_norm, 1.0) < 1e-5


def test_recover_params_observed_mask_nans_nonstandard_pop_and_validation() -> None:
    rng = np.random.default_rng(2025)
    n_tr, n_va, n_items = 2000, 1000, 16
    a_t = rng.uniform(1.0, 2.6, size=n_items)
    b_t = np.linspace(-0.4, 2.0, n_items)
    c_t = rng.uniform(0.10, 0.24, size=n_items)
    # Non-N(0, 1) population with EN/ES missing-by-design tracks
    th = rng.normal(0.65, 0.72, size=n_tr + n_va)
    u = (rng.random((n_tr + n_va, n_items)) < icc_3pl(th, a_t, b_t, c_t, d_const=1.0).T).astype(
        np.float64
    )
    mask = np.ones_like(u, dtype=bool)
    mask[::2, 3:6] = False
    mask[1::2, 0:3] = False
    u[~mask] = np.nan
    y, _ = score_on_inep_scale("LC", a_t, b_t, c_t, u, mask)

    a_h, b_h, c_h, tr_rmse, info = recover_params_from_official_scores(
        "LC", u[:n_tr], y[:n_tr], mask[:n_tr], lam_nll=1.5, max_iter=250, return_info=True
    )
    pred_va, _ = score_on_inep_scale("LC", a_h, b_h, c_h, u[n_tr:], mask[n_tr:])
    va_rmse = float(np.sqrt(np.mean((pred_va - y[n_tr:]) ** 2)))
    assert info["nit"] >= 1
    assert tr_rmse < 0.25 and va_rmse < 0.30
    assert float(np.corrcoef(a_h, a_t)[0, 1]) > 0.995
    assert float(np.corrcoef(b_h, b_t)[0, 1]) > 0.97

    # lam_nll=0.0 works cleanly without error
    a0, b0, c0, rmse0 = recover_params_from_official_scores(
        "LC", u[:600], y[:600], mask[:600], lam_nll=0.0, max_iter=60
    )
    assert np.all(np.isfinite(a0)) and np.all(np.isfinite(b0)) and np.all(np.isfinite(c0))
    assert rmse0 >= 0.0

    # Input validation checks
    with pytest.raises(ValueError, match="Unknown ENEM area"):
        recover_params_from_official_scores("XX", u[:20], y[:20], mask[:20])
    with pytest.raises(ValueError, match="lam_nll"):
        recover_params_from_official_scores("LC", u[:20], y[:20], mask[:20], lam_nll=-0.1)
    with pytest.raises(ValueError, match="non-finite"):
        recover_params_from_official_scores("LC", u[:20], y[:20], None)
    with pytest.raises(ValueError, match="2D"):
        recover_params_from_official_scores("LC", u[0], y[:1])
    with pytest.raises(ValueError, match="scores length"):
        recover_params_from_official_scores("LC", u[:20], y[:10], mask[:20])


def test_detect_abandoned_items_from_scores() -> None:
    rng = np.random.default_rng(314)
    n_items = 10
    a_t = rng.uniform(1.0, 2.2, size=n_items)
    b_t = np.linspace(-1.0, 1.5, n_items)
    c_t = np.full(n_items, 0.18)
    # Generate 4000 responses over 10 items so exact k=1 pairs exist for every item
    th = rng.normal(0.0, 1.0, size=4000)
    u = (rng.random((4000, n_items)) < icc_3pl(th, a_t, b_t, c_t, d_const=1.0).T).astype(np.float64)
    # Exclude item 3 from official scoring (simulating non-'X' abandoned item)
    active_true = np.ones(n_items, dtype=bool)
    active_true[3] = False
    y, _ = score_on_inep_scale(
        "MT", a_t[active_true], b_t[active_true], c_t[active_true], u[:, active_true]
    )
    y_round = np.round(y, 1)

    detected = detect_abandoned_items_from_scores(u, y_round)
    np.testing.assert_array_equal(detected, active_true)
