"""Pure-Python vectorized 3PL IRT (Bock-Aitkin MML-EM) and EAP proficiency scoring."""

from __future__ import annotations

from dataclasses import dataclass
from typing import Literal

import numpy as np
from scipy.optimize import minimize
from scipy.special import expit, log_expit, logsumexp

DEFAULT_D = 1.7
EPS = 1e-12


@dataclass(frozen=True)
class PriorConfig:
    """Weakly/moderately informative item parameter priors for 3PL MAP-MML.

    Defaults follow standard BILOG-MG / ENEM 5-choice conventions:
      - log(a) ~ Normal(log_a_mean, log_a_sd^2)
      - b      ~ Normal(b_mean, b_sd^2)
      - c      ~ Beta(c_alpha, c_beta)  (Beta(5, 20) has mean 0.20, mode 0.174)
    """

    log_a_mean: float = 0.0
    log_a_sd: float = 0.5
    b_mean: float = 0.0
    b_sd: float = 2.0
    c_alpha: float = 5.0
    c_beta: float = 20.0

    @classmethod
    def bilog_default(cls) -> PriorConfig:
        return cls()


@dataclass
class ThreePLModel:
    """Fitted 3-Parameter Logistic IRT model."""

    a: np.ndarray  # shape (J,), discrimination (on D-scaled metric)
    b: np.ndarray  # shape (J,), difficulty
    c: np.ndarray  # shape (J,), pseudo-guessing
    theta_grid: np.ndarray  # shape (Q,)
    prior_weights: np.ndarray  # shape (Q,), sums to 1
    d_const: float = DEFAULT_D
    log_likelihood: float = float("nan")
    n_iter: int = 0
    converged: bool = False
    max_param_delta: float = float("nan")


def log_icc_3pl(
    theta: np.ndarray,
    a: np.ndarray,
    b: np.ndarray,
    c: np.ndarray,
    d_const: float = DEFAULT_D,
) -> tuple[np.ndarray, np.ndarray]:
    """Evaluate exact log P(U=1 | theta) and log Q(U=0 | theta) without tail clipping.

    Uses log_expit so extreme |z| > 30 remains numerically exact and never suffers from
    1 - 1e-12 saturation.

    Args:
        theta: shape (Q,)
        a, b, c: shape (J,)
    Returns:
        (log_p, log_q): each shape (J, Q)
    """
    z = d_const * a[:, None] * (theta[None, :] - b[:, None])
    c_safe = np.clip(c[:, None], EPS, 1.0 - EPS)
    log_c = np.log(c_safe)
    log_1mc = np.log1p(-c_safe)
    log_p = np.logaddexp(log_c, log_1mc + log_expit(z))
    log_q = log_1mc + log_expit(-z)
    return log_p, log_q


def icc_3pl(
    theta: np.ndarray,
    a: np.ndarray,
    b: np.ndarray,
    c: np.ndarray,
    d_const: float = DEFAULT_D,
) -> np.ndarray:
    """Evaluate 3PL item characteristic curves P(U=1 | theta).

    Args:
        theta: shape (Q,)
        a, b, c: shape (J,)
    Returns:
        P: shape (J, Q) clipped to [EPS, 1 - EPS]
    """
    z = d_const * a[:, None] * (theta[None, :] - b[:, None])
    sig = expit(z)
    p = c[:, None] + (1.0 - c[:, None]) * sig
    return np.clip(p, EPS, 1.0 - EPS)


def make_normal_quadrature(
    n_quad: int = 61,
    low: float = -5.0,
    high: float = 5.0,
    mean: float = 0.0,
    sd: float = 1.0,
) -> tuple[np.ndarray, np.ndarray]:
    """Create equally spaced quadrature grid with normalized Gaussian prior weights."""
    grid = np.linspace(low, high, n_quad, dtype=np.float64)
    log_w = -0.5 * ((grid - mean) / sd) ** 2
    log_w -= logsumexp(log_w)
    return grid, np.exp(log_w)


def _init_item_params(
    responses: np.ndarray,
    observed_mask: np.ndarray,
    d_const: float = DEFAULT_D,
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Warm-start (a, b, c) from classical p-values and point-biserial correlations."""
    obs_bool = np.asarray(observed_mask, dtype=bool)
    obs_f = obs_bool.astype(np.float64)
    resp_clean = np.where(obs_bool, responses, 0.0)
    counts = np.maximum(obs_f.sum(axis=0), 1.0)
    p_val = np.clip(resp_clean.sum(axis=0) / counts, 0.05, 0.95)

    # Approximate student standardized raw proportion score
    student_counts = np.maximum(obs_f.sum(axis=1), 1.0)
    raw_prop = resp_clean.sum(axis=1) / student_counts
    z_score = (raw_prop - raw_prop.mean()) / max(raw_prop.std(), 1e-6)

    # Point-biserial correlation per item
    u_centered = np.where(obs_bool, resp_clean - p_val[None, :], 0.0)
    cov = (u_centered * z_score[:, None]).sum(axis=0) / counts
    item_sd = np.sqrt(np.maximum(p_val * (1.0 - p_val), 1e-4))
    r_pb = np.clip(cov / item_sd, 0.10, 0.85)

    c0 = np.full(responses.shape[1], 0.18, dtype=np.float64)
    p_adj = np.clip((p_val - c0) / (1.0 - c0), 0.03, 0.97)
    b0 = np.clip(-np.log(p_adj / (1.0 - p_adj)) / 1.5, -3.0, 3.0)
    a0 = np.clip((r_pb / np.sqrt(1.0 - r_pb**2)) * (1.7 / d_const), 0.35, 2.5)
    return a0, b0, c0


def _item_neg_q_and_grad(
    params: np.ndarray,
    theta: np.ndarray,
    r_j: np.ndarray,
    n_j: np.ndarray,
    d_const: float,
    prior: PriorConfig | None,
) -> tuple[float, np.ndarray]:
    """Negative expected complete-data log-posterior and exact log-space analytic gradient."""
    a, b, c = float(params[0]), float(params[1]), float(params[2])
    diff = theta - b
    z = d_const * a * diff
    c_safe = float(np.clip(c, EPS, 1.0 - EPS))
    log_c = np.log(c_safe)
    log_1mc = np.log1p(-c_safe)

    log_sig = log_expit(z)
    log_1msig = log_expit(-z)
    log_p = np.logaddexp(log_c, log_1mc + log_sig)
    log_q = log_1mc + log_1msig

    # Expected complete-data log-likelihood (exact even for |z| > 30)
    n_minus_r = n_j - r_j
    ll = float(np.sum(r_j * log_p + n_minus_r * log_q))

    # Cancelled exact derivatives:
    # d(log P)/dz = (1-c) * sig * (1-sig) / P,  d(log Q)/dz = -sig
    # d(log P)/dc = (1-sig) / P,                d(log Q)/dc = -1 / (1-c)
    dlogp_dz = np.exp(log_1mc + log_sig + log_1msig - log_p)
    sig = expit(z)
    dl_dz = r_j * dlogp_dz - n_minus_r * sig

    grad_a = float(np.sum(dl_dz * (d_const * diff)))
    grad_b = float(np.sum(dl_dz * (-d_const * a)))
    dlogp_dc = np.exp(log_1msig - log_p)
    grad_c = float(np.sum(r_j * dlogp_dc - n_minus_r / (1.0 - c_safe)))

    if prior is not None:
        # log(a) ~ Normal(log_a_mean, log_a_sd^2) -> density on a includes -log(a) Jacobian
        log_a = np.log(max(a, EPS))
        ll += -0.5 * ((log_a - prior.log_a_mean) / prior.log_a_sd) ** 2 - log_a
        grad_a += -((log_a - prior.log_a_mean) / (prior.log_a_sd**2) + 1.0) / max(a, EPS)

        # b ~ Normal(b_mean, b_sd^2)
        ll += -0.5 * ((b - prior.b_mean) / prior.b_sd) ** 2
        grad_b += -(b - prior.b_mean) / (prior.b_sd**2)

        # c ~ Beta(c_alpha, c_beta)
        ll += (prior.c_alpha - 1.0) * np.log(c_safe) + (prior.c_beta - 1.0) * log_1mc
        grad_c += (prior.c_alpha - 1.0) / c_safe - (prior.c_beta - 1.0) / (1.0 - c_safe)

    return -ll, np.array([-grad_a, -grad_b, -grad_c], dtype=np.float64)


def _e_step(
    u_pos: np.ndarray,
    u_neg: np.ndarray,
    all_observed: bool,
    a: np.ndarray,
    b: np.ndarray,
    c: np.ndarray,
    theta_grid: np.ndarray,
    log_prior_w: np.ndarray,
    d_const: float,
) -> tuple[np.ndarray, np.ndarray, np.ndarray, float]:
    """Vectorized BLAS E-step returning sufficient stats (r, n), updated node mass, and log-lik."""
    log_p, log_q = log_icc_3pl(theta_grid, a, b, c, d_const=d_const)  # (J, Q)

    if all_observed:
        # Single BLAS dgemm: U @ (logP - logQ) + sum(logQ)
        log_lik = u_pos @ (log_p - log_q)
        log_lik += log_q.sum(axis=0)[None, :]
    else:
        log_lik = u_pos @ log_p + u_neg @ log_q

    log_joint = log_lik + log_prior_w[None, :]
    log_z = logsumexp(log_joint, axis=1)  # (N,)
    total_ll = float(log_z.sum())

    post_w = np.exp(log_joint - log_z[:, None])  # (N, Q)
    r_mat = u_pos.T @ post_w  # (J, Q)
    if all_observed:
        node_mass = post_w.sum(axis=0)  # (Q,)
        n_mat = np.broadcast_to(node_mass[None, :], r_mat.shape).copy()
    else:
        obs_f = u_pos + u_neg
        n_mat = obs_f.T @ post_w  # (J, Q)
        node_mass = post_w.sum(axis=0)
    return r_mat, n_mat, node_mass, total_ll


def _restandardize_histogram(
    theta_grid: np.ndarray,
    weights: np.ndarray,
) -> tuple[np.ndarray, np.ndarray]:
    """Keep empirical histogram prior anchored to mean 0, SD 1 via smooth linear interpolation."""
    w = np.maximum(weights, 1e-12)
    w /= w.sum()
    mu = float(np.sum(theta_grid * w))
    sd = float(np.sqrt(np.sum(((theta_grid - mu) ** 2) * w)))
    if sd < 1e-6:
        return theta_grid, w
    # Evaluate shifted density back onto the fixed theta_grid so grid stays constant
    shifted_coords = (theta_grid - mu) / sd
    w_interp = np.interp(theta_grid, shifted_coords, w, left=1e-12, right=1e-12)
    w_interp = np.maximum(w_interp, 1e-12)
    w_interp /= w_interp.sum()
    return theta_grid, w_interp


DEFAULT_PRIOR = PriorConfig()


def fit_3pl_mml(
    responses: np.ndarray,
    observed_mask: np.ndarray | None = None,
    *,
    d_const: float = DEFAULT_D,
    n_quad: int = 61,
    quad_range: tuple[float, float] = (-5.0, 5.0),
    prior: PriorConfig | None = DEFAULT_PRIOR,
    latent_density: Literal["normal", "empirical_histogram"] = "normal",
    max_iter: int = 120,
    tol: float = 1e-4,
    bounds_a: tuple[float, float] = (0.05, 5.0),
    bounds_b: tuple[float, float] = (-6.0, 6.0),
    bounds_c: tuple[float, float] = (0.001, 0.50),
) -> ThreePLModel:
    """Fit a unidimensional 3PL IRT model via vectorized Bock-Aitkin MML-EM.

    Supports missing-by-design responses (e.g., ENEM LC foreign language items) via observed_mask,
    optional Empirical-Bayes priors (MAP-MML), and optional Empirical Histogram latent density.
    """
    resp = np.asarray(responses, dtype=np.float64)
    if observed_mask is None:
        all_observed = True
        obs_mask = np.ones_like(resp, dtype=bool)
        u_pos = resp
        u_neg = 1.0 - resp
    else:
        obs_mask = np.asarray(observed_mask, dtype=bool)
        all_observed = bool(obs_mask.all())
        u_pos = np.where(obs_mask, resp, 0.0)
        u_neg = np.where(obs_mask, 1.0 - resp, 0.0)

    n_items = resp.shape[1]
    theta_grid, prior_w = make_normal_quadrature(
        n_quad=n_quad, low=quad_range[0], high=quad_range[1]
    )
    a, b, c = _init_item_params(resp, obs_mask, d_const=d_const)
    item_bounds = [bounds_a, bounds_b, bounds_c]

    total_ll = float("-inf")
    max_delta = float("inf")
    converged = False
    it = 0

    for it in range(1, max_iter + 1):
        log_prior_w = np.log(np.maximum(prior_w, 1e-300))
        r_mat, n_mat, node_mass, total_ll = _e_step(
            u_pos=u_pos,
            u_neg=u_neg,
            all_observed=all_observed,
            a=a,
            b=b,
            c=c,
            theta_grid=theta_grid,
            log_prior_w=log_prior_w,
            d_const=d_const,
        )

        a_new = np.empty_like(a)
        b_new = np.empty_like(b)
        c_new = np.empty_like(c)

        for j in range(n_items):
            x0 = np.array([a[j], b[j], c[j]], dtype=np.float64)
            res = minimize(
                _item_neg_q_and_grad,
                x0,
                args=(theta_grid, r_mat[j], n_mat[j], d_const, prior),
                method="L-BFGS-B",
                jac=True,
                bounds=item_bounds,
                options={"maxiter": 25, "ftol": 1e-9},
            )
            a_new[j], b_new[j], c_new[j] = res.x

        max_delta = float(
            max(
                np.max(np.abs(a_new - a)),
                np.max(np.abs(b_new - b)),
                np.max(np.abs(c_new - c)),
            )
        )
        a, b, c = a_new, b_new, c_new

        if latent_density == "empirical_histogram" and it >= 3:
            _, prior_w = _restandardize_histogram(theta_grid, node_mass)

        if max_delta < tol:
            converged = True
            break

    return ThreePLModel(
        a=a,
        b=b,
        c=c,
        theta_grid=theta_grid,
        prior_weights=prior_w,
        d_const=d_const,
        log_likelihood=total_ll,
        n_iter=it,
        converged=converged,
        max_param_delta=max_delta,
    )


def score_eap(
    model: ThreePLModel,
    responses: np.ndarray,
    observed_mask: np.ndarray | None = None,
    *,
    prior_weights: np.ndarray | None = None,
    batch_size: int = 50_000,
) -> tuple[np.ndarray, np.ndarray]:
    """Compute Expected A Posteriori (EAP) proficiency estimates and posterior SEs.

    Returns:
        theta_eap: shape (N,)
        theta_se: shape (N,)
    """
    resp = np.asarray(responses, dtype=np.float64)
    n_students = resp.shape[0]
    weights = (
        model.prior_weights
        if prior_weights is None
        else np.asarray(prior_weights, dtype=np.float64)
    )
    log_prior_w = np.log(np.maximum(weights, 1e-300))

    log_p, log_q = log_icc_3pl(model.theta_grid, model.a, model.b, model.c, d_const=model.d_const)
    log_pq_diff = log_p - log_q
    sum_log_q = log_q.sum(axis=0)

    obs_bool = None if observed_mask is None else np.asarray(observed_mask, dtype=bool)
    all_observed = obs_bool is None or bool(obs_bool.all())

    theta_eap = np.empty(n_students, dtype=np.float64)
    theta_se = np.empty(n_students, dtype=np.float64)

    for start in range(0, n_students, batch_size):
        end = min(start + batch_size, n_students)
        u_b = resp[start:end]
        if all_observed:
            log_lik = u_b @ log_pq_diff + sum_log_q[None, :]
        else:
            m_b = obs_bool[start:end]  # type: ignore[index]
            u_pos_b = np.where(m_b, u_b, 0.0)
            u_neg_b = np.where(m_b, 1.0 - u_b, 0.0)
            log_lik = u_pos_b @ log_p + u_neg_b @ log_q

        log_post = log_lik + log_prior_w[None, :]
        log_post -= logsumexp(log_post, axis=1, keepdims=True)
        post = np.exp(log_post)

        eap = post @ model.theta_grid
        var = np.maximum(post @ (model.theta_grid**2) - eap**2, 0.0)
        theta_eap[start:end] = eap
        theta_se[start:end] = np.sqrt(var)

    return theta_eap, theta_se
