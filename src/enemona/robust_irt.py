"""Robust 3PL IRT calibration under high-score selection bias and response poisoning.

Provides:
- Realistic biased + poisoned sample simulation (fake perfects, random spam, wrong-booklet errors)
- Drasgow, Levine & Williams (1985) standardized log-likelihood person-fit index (l_z)
- Exact and Hamming-ball near-duplicate response capping
- 3-component Contamination-Mixture 3PL MML-EM (genuine 3PL + random/misaligned + fake-perfect)
- Item-level complete-data MAP/Fisher standard errors (log-a reparameterized)
- Item-bank-anchored scale alignment & C-infinity piecewise unwarping onto INEP's 2009 ENEM scale
"""

from __future__ import annotations

import warnings
from dataclasses import dataclass

import numpy as np
from scipy.optimize import minimize
from scipy.special import expit, log_expit, logsumexp

from enemona.data import AreaDataset
from enemona.irt import (
    DEFAULT_D,
    DEFAULT_PRIOR,
    EPS,
    PriorConfig,
    ThreePLModel,
    _init_item_params,
    _item_neg_q_and_grad,
    log_icc_3pl,
    make_normal_quadrature,
    score_eap,
)

_POPCOUNT_LUT = np.array([bin(i).count("1") for i in range(256)], dtype=np.uint8)

# Exact INEP 2009 fixed linear scoring constants verified to 0.025 pt MAE on 2020 official params
# (D=1.0, 40-node equally spaced quadrature on [-4.0, 4.0], N(0,1) EAP prior)
INEP_2009_SCALE: dict[str, tuple[float, float]] = {
    "MT": (129.646, 500.020),
    "CN": (113.102, 501.144),
    "CH": (112.310, 501.489),
    "LC": (108.086, 499.978),
}
INEP_N_QUAD = 40
INEP_QUAD_RANGE = (-4.0, 4.0)


@dataclass(frozen=True)
class SimulatedSample:
    """Biased and/or poisoned ENEM response sample with ground-truth provenance labels."""

    responses: np.ndarray  # (N, J), float64 in {0, 1}
    observed_mask: np.ndarray  # (N, J), bool
    is_poison: np.ndarray  # (N,), bool
    poison_type: np.ndarray  # (N,), int: 0=genuine, 1=fake_perfect, 2=random_spam, 3=wrong_booklet
    genuine_scores: np.ndarray  # (N_genuine,), official NU_NOTA of genuine respondents
    genuine_source_indices: np.ndarray  # indices into source pool


@dataclass(frozen=True)
class RobustThreePLResult:
    """Result of Contamination-Mixture 3PL MML-EM calibration."""

    model: ThreePLModel
    genuine_prob: np.ndarray  # (N,) posterior P(genuine | u_i)
    noise_prob: np.ndarray  # (N,) posterior P(random/misaligned | u_i)
    perfect_prob: np.ndarray  # (N,) posterior P(fake-perfect | u_i)
    pi_weights: tuple[float, float, float]  # (pi_genuine, pi_noise, pi_perfect)
    p_noise_est: float
    se_a: np.ndarray  # (J,) analytic MAP/Fisher SE for a (in model's d_const metric)
    se_b: np.ndarray  # (J,) analytic MAP/Fisher SE for b
    se_c: np.ndarray  # (J,) analytic MAP/Fisher SE for c


def simulate_biased_poisoned_sample(
    dataset: AreaDataset,
    pool_indices: np.ndarray,
    *,
    n_samples: int,
    bias_gamma_theta: float = 0.0,
    bias_gamma_ses: float = 0.0,
    bias_center_pct: float = 65.0,
    poison_rate: float = 0.0,
    poison_mix: tuple[float, float, float] = (0.40, 0.35, 0.25),
    seed: int = 42,
) -> SimulatedSample:
    """Draw a self-selected (high-score-biased) and optionally poisoned sample from real ENEM data.

    Args:
        dataset: Loaded ENEM AreaDataset.
        pool_indices: Allowed candidate indices (disjoint from held-out test set).
        n_samples: Total returned submissions (genuine + poisoned).
        bias_gamma_theta: Logistic slope on standardized NU_NOTA (0=SRS, 1.5=moderate, 2.8=severe).
        bias_gamma_ses: Additional logistic boost for private-school / high-income students.
        poison_rate: Fraction of returned submissions that are fake/poisoned (in [0, 0.5]).
        poison_mix: Fractions of (fake_perfect, random_spam, wrong_booklet) summing to 1.0.
        seed: Random seed for reproducibility.
    """
    if not (0.0 <= poison_rate < 1.0):
        raise ValueError(f"poison_rate must lie in [0, 1), got {poison_rate}")
    rng = np.random.default_rng(seed)
    pool_idx = np.asarray(pool_indices, dtype=np.int64)
    scores_pool = dataset.scores[pool_idx]

    n_poison = int(round(n_samples * poison_rate))
    n_genuine = n_samples - n_poison
    if n_genuine < 1:
        raise ValueError(f"n_genuine must be >= 1, got {n_genuine}")

    # 1. Sample genuine students under logistic selection propensity
    if bias_gamma_theta == 0.0 and bias_gamma_ses == 0.0:
        chosen_pos = rng.choice(len(pool_idx), size=n_genuine, replace=False)
    else:
        z_score = (scores_pool - scores_pool.mean()) / max(scores_pool.std(), 1e-6)
        ses_ind = np.zeros(len(pool_idx), dtype=np.float64)
        if bias_gamma_ses != 0.0:
            meta = dataset.metadata
            if "TP_ESCOLA" in meta.columns:
                tp_esc = meta["TP_ESCOLA"].to_numpy()[pool_idx]
                ses_ind += (tp_esc == 3).astype(np.float64)  # private high school
            if "Q006" in meta.columns:
                q006 = meta["Q006"].to_numpy()[pool_idx]
                # High-income brackets J..Q in ENEM socioeconomic questionnaire
                high_inc = np.isin(q006, list("JKLMNOPQ"))
                ses_ind += high_inc.astype(np.float64)
        logits = bias_gamma_theta * z_score + bias_gamma_ses * ses_ind
        # Shift logits so selection stays in the realistic upper-tail curve
        weights = expit(logits - np.percentile(logits, bias_center_pct))
        weights = np.maximum(weights, 1e-12)
        probs = weights / weights.sum()
        chosen_pos = rng.choice(len(pool_idx), size=n_genuine, replace=False, p=probs)

    gen_idx = pool_idx[chosen_pos]
    u_gen = dataset.responses[gen_idx].copy()
    m_gen = dataset.observed_mask[gen_idx].copy()
    y_gen = dataset.scores[gen_idx].copy()

    if n_poison == 0:
        return SimulatedSample(
            responses=u_gen,
            observed_mask=m_gen,
            is_poison=np.zeros(n_genuine, dtype=bool),
            poison_type=np.zeros(n_genuine, dtype=np.int8),
            genuine_scores=y_gen,
            genuine_source_indices=gen_idx,
        )

    # 2. Generate realistic multi-archetype poisoned submissions
    w_perf, w_rand, w_book = poison_mix
    if w_perf < 0.0 or w_rand < 0.0 or w_book < 0.0:
        raise ValueError(f"poison_mix weights must be non-negative, got {poison_mix}")
    w_sum = w_perf + w_rand + w_book
    if w_sum <= 0.0:
        raise ValueError(f"poison_mix must have positive sum, got {poison_mix}")
    w_perf, w_rand, w_book = w_perf / w_sum, w_rand / w_sum, w_book / w_sum
    n_perf = min(n_poison, int(round(n_poison * w_perf)))
    n_rand = min(n_poison - n_perf, int(round(n_poison * w_rand)))
    n_book = n_poison - n_perf - n_rand
    n_items = u_gen.shape[1]

    # Sample observed_mask templates from genuine rows (preserves EN/ES mix in LC)
    tmpl_pos = rng.integers(0, n_genuine, size=n_poison)
    m_pois = m_gen[tmpl_pos].copy()
    u_pois = np.zeros((n_poison, n_items), dtype=np.float64)
    p_types = np.empty(n_poison, dtype=np.int8)

    # Archetype 1: Fake perfect / near-perfect trolls ("testing what 45/45 scores")
    cursor = 0
    if n_perf > 0:
        for i in range(n_perf):
            obs_j = np.flatnonzero(m_pois[cursor + i])
            if len(obs_j) == 0:
                continue
            u_pois[cursor + i, obs_j] = 1.0
            # 70% exact 100% correct, 30% 1-2 random misses
            if rng.random() >= 0.70:
                n_miss = int(rng.integers(1, 3))
                miss_j = rng.choice(obs_j, size=min(n_miss, len(obs_j)), replace=False)
                u_pois[cursor + i, miss_j] = 0.0
        p_types[cursor : cursor + n_perf] = 1
        cursor += n_perf

    # Archetype 2: Random clickers / spam / constant-letter mashers (~20% match rate)
    if n_rand > 0:
        for i in range(n_rand):
            obs_j = np.flatnonzero(m_pois[cursor + i])
            if len(obs_j) == 0:
                continue
            p_hit = float(rng.uniform(0.16, 0.25))
            u_pois[cursor + i, obs_j] = (rng.random(len(obs_j)) < p_hit).astype(np.float64)
        p_types[cursor : cursor + n_rand] = 2
        cursor += n_rand

    # Archetype 3: Wrong-booklet / shifted answer sheet (half permuted, half shifted midway)
    if n_book > 0:
        donor_rows = rng.integers(0, n_genuine, size=n_book)
        for i, d_row in enumerate(donor_rows):
            obs_j = np.flatnonzero(m_gen[d_row])
            m_pois[cursor + i] = m_gen[d_row]
            if len(obs_j) == 0:
                continue
            if i % 2 == 0 or len(obs_j) < 2:
                # Wrong color booklet: answers match key only by chance (~20%)
                u_pois[cursor + i, obs_j] = (rng.random(len(obs_j)) < 0.20).astype(np.float64)
            else:
                # Skipped a question halfway through: first half genuine, second half misaligned
                u_row = u_gen[d_row].copy()
                lo = max(1, len(obs_j) // 3)
                hi = (2 * len(obs_j)) // 3
                split = int(rng.integers(lo, hi)) if hi > lo else max(1, len(obs_j) // 2)
                tail_j = obs_j[split:]
                u_row[tail_j] = (rng.random(len(tail_j)) < 0.20).astype(np.float64)
                u_pois[cursor + i] = u_row
        p_types[cursor : cursor + n_book] = 3

    # Combine and shuffle order (aligning genuine_scores & source_indices to responses[~is_poison])
    u_all = np.vstack([u_gen, u_pois])
    m_all = np.vstack([m_gen, m_pois])
    is_p = np.concatenate([np.zeros(n_genuine, dtype=bool), np.ones(n_poison, dtype=bool)])
    pt_all = np.concatenate([np.zeros(n_genuine, dtype=np.int8), p_types])

    order = rng.permutation(n_samples)
    gen_order = order[order < n_genuine]
    return SimulatedSample(
        responses=u_all[order],
        observed_mask=m_all[order],
        is_poison=is_p[order],
        poison_type=pt_all[order],
        genuine_scores=y_gen[gen_order],
        genuine_source_indices=gen_idx[gen_order],
    )


def dedup_cap_responses(
    responses: np.ndarray,
    observed_mask: np.ndarray | None = None,
    *,
    max_copies: int = 5,
    seed: int = 42,
) -> tuple[np.ndarray, np.ndarray | None, int]:
    """Cap identical (response, observed_mask) pairs to at most max_copies rows.

    Includes observed_mask in the bucket key (masking unobserved entries to 0) so distinct
    missingness patterns (such as ENEM LC English vs. Spanish foreign-language tracks) never
    collide, and NaNs in unobserved cells are safely ignored.
    """
    if max_copies < 1:
        raise ValueError(f"max_copies must be >= 1, got {max_copies}")
    rng = np.random.default_rng(seed)
    resp = np.asarray(responses, dtype=np.float64)
    if observed_mask is None:
        resp_clean = np.where(np.isnan(resp), 0.0, resp)
        packed_resp = np.packbits((resp_clean >= 0.5).astype(np.uint8), axis=1)
        keys = [row.tobytes() for row in packed_resp]
    else:
        obs_mask = np.asarray(observed_mask, dtype=bool)
        resp_clean = np.where(obs_mask, resp, 0.0)
        packed_resp = np.packbits((resp_clean >= 0.5).astype(np.uint8), axis=1)
        packed_mask = np.packbits(obs_mask.astype(np.uint8), axis=1)
        packed_both = np.hstack([packed_resp, packed_mask])
        keys = [row.tobytes() for row in packed_both]

    buckets: dict[bytes, list[int]] = {}
    for i, key in enumerate(keys):
        buckets.setdefault(key, []).append(i)

    keep_idx: list[int] = []
    n_dropped = 0
    for idxs in buckets.values():
        if len(idxs) <= max_copies:
            keep_idx.extend(idxs)
        else:
            keep_idx.extend(rng.choice(idxs, size=max_copies, replace=False).tolist())
            n_dropped += len(idxs) - max_copies

    keep_idx.sort()
    arr = np.asarray(keep_idx, dtype=np.int64)
    mask_out = None if observed_mask is None else np.asarray(observed_mask)[arr]
    return resp[arr], mask_out, n_dropped


def near_dedup_cap_responses(
    responses: np.ndarray,
    observed_mask: np.ndarray | None = None,
    *,
    max_hamming: int = 3,
    max_cluster_copies: int = 5,
    ceiling_exempt_prop: float = 0.90,
    floor_exempt_prop: float = 0.15,
    seed: int = 42,
) -> tuple[np.ndarray, np.ndarray | None, int]:
    """Cap dense Hamming-distance <= max_hamming clusters to neutralize tweaked answer-key clones.

    Uses pigeonhole band-hashing across (max_hamming + 1) interleaved item blocks so every pair
    within Hamming distance <= max_hamming (and identical observed_mask) is guaranteed to collide
    in at least one block (falling back to mask-only grouping when max_hamming >= n_items).
    Consumed patterns are pruned from inverted buckets immediately to avoid quadratic re-scans.

    Near-ceiling (prop >= ceiling_exempt_prop) AND near-floor (prop <= floor_exempt_prop) rows
    are exempt from Hamming merging so genuine 41-44/44 top scorers and genuine sparse low
    scorers (<= 6/44) are not over-pruned (exact duplicates should still be capped via
    dedup_cap_responses).
    """
    if max_hamming < 0:
        raise ValueError(f"max_hamming must be >= 0, got {max_hamming}")
    if max_cluster_copies < 1:
        raise ValueError(f"max_cluster_copies must be >= 1, got {max_cluster_copies}")
    if max_hamming == 0:
        return dedup_cap_responses(
            responses, observed_mask, max_copies=max_cluster_copies, seed=seed
        )

    rng = np.random.default_rng(seed)
    resp = np.asarray(responses, dtype=np.float64)
    n_rows, n_items = resp.shape
    if n_rows == 0:
        mask_out = None if observed_mask is None else np.asarray(observed_mask)
        return resp.copy(), mask_out, 0

    if observed_mask is None:
        obs_mask = np.ones_like(resp, dtype=bool)
    else:
        obs_mask = np.asarray(observed_mask, dtype=bool)

    bits = np.where(obs_mask, resp >= 0.5, False).astype(np.uint8)
    n_obs = np.maximum(obs_mask.sum(axis=1), 1)
    prop = bits.sum(axis=1) / n_obs

    exempt = (prop >= ceiling_exempt_prop) | (prop <= floor_exempt_prop)
    keep_idx: list[int] = np.flatnonzero(exempt).tolist()
    cand_rows = np.flatnonzero(~exempt)

    if len(cand_rows) == 0:
        keep_idx.sort()
        arr = np.asarray(keep_idx, dtype=np.int64)
        mask_out = None if observed_mask is None else np.asarray(observed_mask)[arr]
        return resp[arr], mask_out, 0

    # Group non-exempt rows by exact (mask, bits) pattern first
    packed_bits = np.packbits(bits[cand_rows], axis=1)
    packed_mask = np.packbits(obs_mask[cand_rows].astype(np.uint8), axis=1)

    pat_buckets: dict[bytes, int] = {}
    pat_mask_key: list[bytes] = []
    pat_bits_rows: list[np.ndarray] = []
    pat_packed_rows: list[np.ndarray] = []
    pat_row_indices: list[list[int]] = []

    for local_i, orig_i in enumerate(cand_rows):
        b_row = packed_bits[local_i]
        m_key = packed_mask[local_i].tobytes()
        full_key = m_key + b_row.tobytes()
        if full_key not in pat_buckets:
            pat_id = len(pat_row_indices)
            pat_buckets[full_key] = pat_id
            pat_mask_key.append(m_key)
            pat_bits_rows.append(bits[orig_i])
            pat_packed_rows.append(b_row)
            pat_row_indices.append([int(orig_i)])
        else:
            pat_row_indices[pat_buckets[full_key]].append(int(orig_i))

    n_pat = len(pat_row_indices)
    pat_bits_mat = np.vstack(pat_bits_rows)  # (U, J)
    pat_packed_mat = np.vstack(pat_packed_rows)  # (U, ceil(J/8))
    pat_counts = np.array([len(r) for r in pat_row_indices], dtype=np.int64)

    # Build pigeonhole interleaved block inverted index (or mask-only bucket if max_hamming >= J)
    if max_hamming >= n_items:
        n_blocks = 1
        block_tables: list[dict[bytes, set[int]]] = [{}]
        pat_block_keys: list[list[bytes]] = [[pat_mask_key[u]] for u in range(n_pat)]
        for u in range(n_pat):
            block_tables[0].setdefault(pat_mask_key[u], set()).add(u)
    else:
        n_blocks = max_hamming + 1
        block_tables = [{} for _ in range(n_blocks)]
        pat_block_keys = [[] for _ in range(n_pat)]
        for b_idx in range(n_blocks):
            blk_bits = np.packbits(pat_bits_mat[:, b_idx::n_blocks], axis=1)
            tbl = block_tables[b_idx]
            for u in range(n_pat):
                k = pat_mask_key[u] + blk_bits[u].tobytes()
                pat_block_keys[u].append(k)
                tbl.setdefault(k, set()).add(u)

    def _prune_pattern(pat_id: int) -> None:
        for b_idx in range(n_blocks):
            block_tables[b_idx][pat_block_keys[pat_id][b_idx]].discard(pat_id)

    # Order candidate centers by descending exact multiplicity (ties randomized)
    tie_noise = rng.random(n_pat)
    order = np.lexsort((tie_noise, -pat_counts))
    assigned = np.zeros(n_pat, dtype=bool)
    n_dropped = 0

    for u in order:
        if assigned[u]:
            continue
        # Gather active candidates sharing >=1 interleaved block with u
        cand_set: set[int] = set()
        for b_idx in range(n_blocks):
            cand_set.update(block_tables[b_idx][pat_block_keys[u][b_idx]])
        cand_arr = np.fromiter(cand_set, dtype=np.int64)
        xor_mat = np.bitwise_xor(pat_packed_mat[cand_arr], pat_packed_mat[u])
        dists = _POPCOUNT_LUT[xor_mat].sum(axis=1)
        nbrs = cand_arr[dists <= max_hamming]
        total_in_ball = int(pat_counts[nbrs].sum())

        if total_in_ball <= max_cluster_copies:
            assigned[u] = True
            _prune_pattern(int(u))
            keep_idx.extend(pat_row_indices[int(u)])
        else:
            assigned[nbrs] = True
            ball_rows: list[int] = []
            for v in nbrs:
                iv = int(v)
                _prune_pattern(iv)
                ball_rows.extend(pat_row_indices[iv])
            chosen = rng.choice(ball_rows, size=max_cluster_copies, replace=False).tolist()
            keep_idx.extend(chosen)
            n_dropped += len(ball_rows) - max_cluster_copies

    keep_idx.sort()
    arr = np.asarray(keep_idx, dtype=np.int64)
    mask_out = None if observed_mask is None else np.asarray(observed_mask)[arr]
    return resp[arr], mask_out, n_dropped


def compute_person_fit_lz(
    model: ThreePLModel,
    responses: np.ndarray,
    observed_mask: np.ndarray | None = None,
    theta: np.ndarray | None = None,
) -> np.ndarray:
    """Compute standardized log-likelihood person-fit index l_z (Drasgow, Levine & Williams 1985).

    Note: Uses the classical Drasgow (1985) variance formula (without Snijders 2001 estimated-theta
    variance adjustment). Genuine respondents cluster near ~N(0, 1) (slightly narrower at finite J);
    random clickers and wrong-booklet entries yield l_z << -2.
    """
    resp = np.asarray(responses, dtype=np.float64)
    obs_bool = (
        np.ones_like(resp, dtype=bool)
        if observed_mask is None
        else np.asarray(observed_mask, dtype=bool)
    )
    obs = obs_bool.astype(np.float64)
    u_pos = np.where(obs_bool, resp, 0.0)
    u_neg = np.where(obs_bool, 1.0 - resp, 0.0)
    if theta is None:
        theta, _ = score_eap(model, resp, observed_mask)

    # Exact log P(u_ij = 1 | theta_i) and log Q(u_ij = 0 | theta_i) -> shape (N, J)
    log_p_jq, log_q_jq = log_icc_3pl(theta, model.a, model.b, model.c, d_const=model.d_const)
    log_p = log_p_jq.T
    log_q = log_q_jq.T
    p = np.exp(log_p)
    q = np.exp(log_q)

    ll = np.sum(u_pos * log_p + u_neg * log_q, axis=1)
    exp_ll = np.sum(obs * (p * log_p + q * log_q), axis=1)
    logit_p = log_p - log_q
    var_ll = np.sum(obs * p * q * (logit_p**2), axis=1)
    return (ll - exp_ll) / np.sqrt(np.maximum(var_ll, 1e-8))


def compute_split_half_lz(
    model: ThreePLModel,
    responses: np.ndarray,
    observed_mask: np.ndarray | None = None,
    theta: np.ndarray | None = None,
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Compute full, first-half, and second-half Drasgow (1985) l_z per student.

    Splits each student at their own observed-item midpoint (so ENEM LC English and Spanish
    students both get balanced 22/23 splits rather than skewed 25/20 vs. 20/25 column splits).
    """
    resp = np.asarray(responses, dtype=np.float64)
    obs_bool = (
        np.ones_like(resp, dtype=bool)
        if observed_mask is None
        else np.asarray(observed_mask, dtype=bool)
    )
    obs = obs_bool.astype(np.float64)
    u_pos = np.where(obs_bool, resp, 0.0)
    u_neg = np.where(obs_bool, 1.0 - resp, 0.0)
    if theta is None:
        theta, _ = score_eap(model, resp, observed_mask)

    log_p_jq, log_q_jq = log_icc_3pl(theta, model.a, model.b, model.c, d_const=model.d_const)
    log_p = log_p_jq.T
    log_q = log_q_jq.T
    p = np.exp(log_p)
    q = np.exp(log_q)

    term_ll = u_pos * log_p + u_neg * log_q
    term_exp = obs * (p * log_p + q * log_q)
    term_var = obs * p * q * ((log_p - log_q) ** 2)

    cum_obs = np.cumsum(obs_bool, axis=1)
    half_obs = obs_bool.sum(axis=1, keepdims=True) // 2
    mask_h1 = (obs_bool & (cum_obs <= half_obs)).astype(np.float64)
    mask_h2 = (obs_bool & (cum_obs > half_obs)).astype(np.float64)

    def _lz_mask(w_mask: np.ndarray) -> np.ndarray:
        num = np.sum(w_mask * (term_ll - term_exp), axis=1)
        den = np.sqrt(np.maximum(np.sum(w_mask * term_var, axis=1), 1e-8))
        return num / den

    return _lz_mask(obs), _lz_mask(mask_h1), _lz_mask(mask_h2)


def compute_item_fisher_se(
    a: np.ndarray,
    b: np.ndarray,
    c: np.ndarray,
    theta_grid: np.ndarray,
    n_mat: np.ndarray,
    *,
    d_const: float = DEFAULT_D,
    prior: PriorConfig | None = None,
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Compute complete-data MAP/Fisher item SEs (SE_a, SE_b, SE_c) in (log a, b, c) coordinates.

    Reparameterizing discrimination as alpha = log(a) makes the LogNormal(m, s^2) prior strictly
    concave (positive curvature 1/s^2 for all a > 0), avoiding the negative Hessian curvature
    that occurs in raw-a coordinates for a > exp(m + 1 - s^2). SE(a) is recovered by the delta
    method: SE(a) = a * SE(log a).

    Note: This is a complete-data Cramér-Rao / MAP curvature lower bound evaluated at posterior
    expected counts n_mat. It does NOT include Louis's missing-information loss (latent-theta
    uncertainty) or cross-year scale-alignment variance; empirical resampling CIs are wider.
    """
    n_items = len(a)
    se_a = np.empty(n_items, dtype=np.float64)
    se_b = np.empty(n_items, dtype=np.float64)
    se_c = np.empty(n_items, dtype=np.float64)

    for j in range(n_items):
        aj = max(float(a[j]), EPS)
        bj = float(b[j])
        cj = float(np.clip(c[j], EPS, 1.0 - EPS))

        diff = theta_grid - bj
        z = d_const * aj * diff
        log_c = np.log(cj)
        log_1mc = np.log1p(-cj)
        log_sig = log_expit(z)
        log_1msig = log_expit(-z)
        log_p = np.logaddexp(log_c, log_1mc + log_sig)
        log_q = log_1mc + log_1msig
        half_log_pq = 0.5 * (log_p + log_q)

        # Scaled derivatives g_phi = (dP/dphi) / sqrt(P * Q) in (alpha=log a, b, c) coordinates
        # Exact in log-space even for |z| > 30
        base_z = np.exp(log_1mc + log_sig + log_1msig - half_log_pq)
        g_alpha = (d_const * aj * diff) * base_z
        g_b = (-d_const * aj) * base_z
        g_c = np.exp(log_1msig - half_log_pq)

        g_mat = np.vstack([g_alpha, g_b, g_c])  # (3, Q)
        info = (g_mat * n_mat[j][None, :]) @ g_mat.T  # (3, 3) PSD expected Fisher info

        if prior is not None:
            # Strictly positive diagonal prior precisions in (alpha=log a, b, c)
            info[0, 0] += 1.0 / (prior.log_a_sd**2)
            info[1, 1] += 1.0 / (prior.b_sd**2)
            info[2, 2] += max(
                (prior.c_alpha - 1.0) / (cj**2)
                + (prior.c_beta - 1.0) / ((1.0 - cj) ** 2),
                0.0,
            )

        cov = np.linalg.pinv(info + 1e-9 * np.eye(3))
        diag = np.maximum(np.diag(cov), 0.0)
        se_a[j] = aj * np.sqrt(diag[0])  # Delta method: SE(a) = a * SE(log a)
        se_b[j] = np.sqrt(diag[1])
        se_c[j] = np.sqrt(diag[2])

    return se_a, se_b, se_c


def fit_3pl_mml_robust(
    responses: np.ndarray,
    observed_mask: np.ndarray | None = None,
    *,
    d_const: float = DEFAULT_D,
    n_quad: int = INEP_N_QUAD,
    quad_range: tuple[float, float] = INEP_QUAD_RANGE,
    prior: PriorConfig | None = DEFAULT_PRIOR,
    max_iter: int = 100,
    tol: float = 2e-4,
    p_perf: float = 0.995,
    max_contam_rate: float = 0.40,
    split_half_lz_cutoff: float | None = None,
    bounds_a: tuple[float, float] = (0.05, 5.0),
    bounds_b: tuple[float, float] = (-7.5, 6.0),
    bounds_c: tuple[float, float] = (0.001, 0.50),
) -> RobustThreePLResult:
    """Fit Contamination-Mixture 3PL MML-EM robust to fake perfects, spam, and misaligned keys.

    Models P(u_i) = pi_0 * P_3PL(u_i) + pi_noise * Bern(p_noise)^J + pi_perf * Bern(p_perf)^J.
    In each EM step, respondents are softly weighted by their posterior probability of being
    genuine P(genuine | u_i), protecting item parameters from trolls and random clickers.
    """
    if not (0.0 < p_perf < 1.0):
        raise ValueError(f"p_perf must lie strictly in (0, 1), got {p_perf}")

    resp = np.asarray(responses, dtype=np.float64)
    n_students, n_items = resp.shape
    if observed_mask is None:
        all_observed = True
        obs_mask = np.ones_like(resp, dtype=bool)
        obs_f = np.ones_like(resp, dtype=np.float64)
        u_pos = resp
        u_neg = 1.0 - resp
    else:
        obs_mask = np.asarray(observed_mask, dtype=bool)
        all_observed = bool(obs_mask.all())
        obs_f = obs_mask.astype(np.float64)
        u_pos = np.where(obs_mask, resp, 0.0)
        u_neg = np.where(obs_mask, 1.0 - resp, 0.0)

    n_obs_raw = obs_f.sum(axis=1)
    k_corr_i = u_pos.sum(axis=1)
    prop_i = k_corr_i / np.maximum(n_obs_raw, 1.0)

    # Clean initialization: exclude extreme perfect (>=97%), near-zero (<=5%), and empty rows
    init_keep = (n_obs_raw > 0) & (prop_i > 0.05) & (prop_i < 0.97)
    if init_keep.sum() < max(100, int(0.2 * n_students)):
        init_keep = n_obs_raw > 0
        if not init_keep.any():
            init_keep = np.ones(n_students, dtype=bool)
    a, b, c = _init_item_params(resp[init_keep], obs_mask[init_keep], d_const=d_const)

    theta_grid, prior_w = make_normal_quadrature(
        n_quad=n_quad, low=quad_range[0], high=quad_range[1]
    )
    log_prior_w = np.log(np.maximum(prior_w, 1e-300))
    item_bounds = [bounds_a, bounds_b, bounds_c]

    # Mixture parameters: (genuine, random/misaligned, fake-perfect)
    pi_0, pi_noise, pi_perf = 0.92, 0.05, 0.03
    p_noise = 0.22
    log_p_perf = float(np.log(p_perf))
    log_q_perf = float(np.log(1.0 - p_perf))
    ll_perf_i = k_corr_i * log_p_perf + (n_obs_raw - k_corr_i) * log_q_perf

    gamma_0 = np.ones(n_students, dtype=np.float64)
    gamma_noise = np.zeros(n_students, dtype=np.float64)
    gamma_perf = np.zeros(n_students, dtype=np.float64)
    n_mat = np.ones((n_items, n_quad), dtype=np.float64)

    total_ll = float("-inf")
    max_delta = float("inf")
    converged = False
    n_iter = 0

    for _ in range(max_iter):
        n_iter += 1
        # E-step: exact log-space 3PL marginal log-likelihood per student
        log_p, log_q = log_icc_3pl(theta_grid, a, b, c, d_const=d_const)  # (J, Q)
        if all_observed:
            log_lik_3pl = u_pos @ (log_p - log_q) + log_q.sum(axis=0)[None, :]
        else:
            log_lik_3pl = u_pos @ log_p + u_neg @ log_q

        log_joint_3pl = log_lik_3pl + log_prior_w[None, :]
        ll_3pl_i = logsumexp(log_joint_3pl, axis=1)  # (N,)
        post_theta = np.exp(log_joint_3pl - ll_3pl_i[:, None])  # (N, Q)

        # Contamination component log-likelihoods (0 for empty rows with n_obs_raw == 0)
        ll_noise_i = k_corr_i * np.log(p_noise) + (n_obs_raw - k_corr_i) * np.log(1.0 - p_noise)

        comp = np.column_stack(
            [
                np.log(max(pi_0, 1e-6)) + ll_3pl_i,
                np.log(max(pi_noise, 1e-6)) + ll_noise_i,
                np.log(max(pi_perf, 1e-6)) + ll_perf_i,
            ]
        )
        log_mix = logsumexp(comp, axis=1)
        total_ll = float(log_mix.sum())
        resp_mix = np.exp(comp - log_mix[:, None])
        gamma_0 = resp_mix[:, 0]
        gamma_noise = resp_mix[:, 1]
        gamma_perf = resp_mix[:, 2]

        # Weighted sufficient statistics for 3PL M-step (downweights poisoned submissions)
        post_w = post_theta * gamma_0[:, None]  # (N, Q)
        r_mat = u_pos.T @ post_w  # (J, Q)
        if all_observed:
            node_mass = post_w.sum(axis=0)
            n_mat = np.broadcast_to(node_mass[None, :], r_mat.shape).copy()
        else:
            n_mat = obs_f.T @ post_w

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

        # M-step for mixture weights & noise rate (with gentle Dirichlet smoothing)
        pi_noise_new = float((gamma_noise.sum() + 0.5) / (n_students + 3.0))
        pi_perf_new = float((gamma_perf.sum() + 0.5) / (n_students + 3.0))
        contam_sum = pi_noise_new + pi_perf_new
        if contam_sum > max_contam_rate:
            scale = max_contam_rate / contam_sum
            pi_noise_new *= scale
            pi_perf_new *= scale
        pi_0 = 1.0 - pi_noise_new - pi_perf_new
        pi_noise, pi_perf = pi_noise_new, pi_perf_new

        denom_noise = float(np.sum(gamma_noise * n_obs_raw))
        if denom_noise > 50.0:
            p_noise = float(
                np.clip(np.sum(gamma_noise * k_corr_i) / denom_noise, 0.04, 0.42)
            )

        max_delta = float(
            max(
                np.max(np.abs(a_new - a)),
                np.max(np.abs(b_new - b)),
                np.max(np.abs(c_new - c)),
            )
        )
        a, b, c = a_new, b_new, c_new

        if max_delta < tol:
            converged = True
            break

    se_a, se_b, se_c = compute_item_fisher_se(
        a, b, c, theta_grid, n_mat, d_const=d_const, prior=prior
    )
    model = ThreePLModel(
        a=a,
        b=b,
        c=c,
        theta_grid=theta_grid,
        prior_weights=prior_w,
        d_const=d_const,
        log_likelihood=total_ll,
        n_iter=n_iter,
        converged=converged,
        max_param_delta=max_delta,
    )

    # Optional second-pass split-half person-fit check to catch half-shifted answer sheets
    if split_half_lz_cutoff is not None:
        th_est, _ = score_eap(model, resp, obs_mask)
        lz_full, lz_h1, lz_h2 = compute_split_half_lz(model, resp, obs_mask, theta=th_est)
        # Flag if full or either half has extreme negative misfit (classic skipped-line shift)
        aberrant = (
            (lz_full < split_half_lz_cutoff)
            | (lz_h1 < split_half_lz_cutoff - 0.3)
            | (lz_h2 < split_half_lz_cutoff - 0.3)
        )
        # Do not touch fake-perfects already absorbed by gamma_perf; refine remaining genuine set
        keep = ~aberrant
        if keep.sum() >= max(200, int(0.5 * n_students)) and aberrant.any():
            refit = fit_3pl_mml_robust(
                resp[keep],
                obs_mask[keep],
                d_const=d_const,
                n_quad=n_quad,
                quad_range=quad_range,
                prior=prior,
                max_iter=max_iter,
                tol=tol,
                p_perf=p_perf,
                max_contam_rate=max_contam_rate,
                split_half_lz_cutoff=None,
                bounds_a=bounds_a,
                bounds_b=bounds_b,
                bounds_c=bounds_c,
            )
            g0_full = np.zeros(n_students, dtype=np.float64)
            gn_full = np.ones(n_students, dtype=np.float64)
            gp_full = np.zeros(n_students, dtype=np.float64)
            g0_full[keep] = refit.genuine_prob
            gn_full[keep] = refit.noise_prob
            gp_full[keep] = refit.perfect_prob
            # Preserve fake-perfect label if aberrant overlapped
            was_perf = aberrant & (gamma_perf > 0.5)
            gp_full[was_perf] = gamma_perf[was_perf]
            gn_full[was_perf] = 1.0 - gamma_perf[was_perf]
            return RobustThreePLResult(
                model=refit.model,
                genuine_prob=g0_full,
                noise_prob=gn_full,
                perfect_prob=gp_full,
                pi_weights=(
                    round(float(g0_full.mean()), 5),
                    round(float(gn_full.mean()), 5),
                    round(float(gp_full.mean()), 5),
                ),
                p_noise_est=refit.p_noise_est,
                se_a=refit.se_a,
                se_b=refit.se_b,
                se_c=refit.se_c,
            )

    return RobustThreePLResult(
        model=model,
        genuine_prob=gamma_0,
        noise_prob=gamma_noise,
        perfect_prob=gamma_perf,
        pi_weights=(round(pi_0, 5), round(pi_noise, 5), round(pi_perf, 5)),
        p_noise_est=round(p_noise, 4),
        se_a=se_a,
        se_b=se_b,
        se_c=se_c,
    )


def robust_align_params(
    a_est_log: np.ndarray,
    b_est: np.ndarray,
    *,
    ref_b_center: float,
    ref_b_scale: float,
    trim_quantiles: tuple[float, float] = (0.15, 0.85),
) -> tuple[np.ndarray, np.ndarray, float, float]:
    """Align biased-sample (a_log, b) to a reference difficulty scale via robust quantile spread.

    If biased-sample calibration produces b_est = (b* - mu_S) / sigma_S, then aligning
    median(b_est) and quantile-spread(b_est) to the prior-year item-bank reference recovers
    (sigma_S, mu_S) without using any student demographics or current-year official scores.
    """
    q_lo, q_hi = trim_quantiles
    est_spread = float(np.quantile(b_est, q_hi) - np.quantile(b_est, q_lo))
    est_center = float(np.median(b_est))
    sigma_s = ref_b_scale / max(est_spread, 1e-6)
    mu_s = ref_b_center - sigma_s * est_center
    b_aligned = sigma_s * b_est + mu_s
    a_aligned = a_est_log / max(sigma_s, 1e-6)
    return a_aligned, b_aligned, sigma_s, mu_s


def upper_quantile_align_params(
    a_est_log: np.ndarray,
    b_est: np.ndarray,
    *,
    ref_b_quantiles: np.ndarray,
    quantiles: tuple[float, ...] = (0.45, 0.55, 0.65, 0.75, 0.85, 0.92),
) -> tuple[np.ndarray, np.ndarray, float, float]:
    """Align (a_log, b) using ONLY the upper-half difficulty quantiles.

    Under severe high-score bias (+200 to +250 pts on MT), easy items saturate (>95% correct)
    and become noisy, while the top ~55% hardest items sit directly inside the biased sample's
    ability support. Fitting b_ref(q) = sigma_s * b_est(q) + mu_s on upper quantiles ignores
    easy-item saturation and recovers accurate scale & location for high-scoring students.
    """
    q_arr = np.asarray(quantiles, dtype=np.float64)
    est_q = np.quantile(b_est, q_arr)
    ref_q = np.asarray(ref_b_quantiles, dtype=np.float64)
    xm, ym = float(est_q.mean()), float(ref_q.mean())
    denom = float(np.sum((est_q - xm) ** 2))
    sigma_s = float(np.sum((est_q - xm) * (ref_q - ym)) / max(denom, 1e-8))
    sigma_s = max(sigma_s, 0.10)
    mu_s = ym - sigma_s * xm
    b_aligned = sigma_s * b_est + mu_s
    a_aligned = a_est_log / sigma_s
    return a_aligned, b_aligned, sigma_s, mu_s


def piecewise_unwarp_params(
    a_est_log: np.ndarray,
    b_est: np.ndarray,
    *,
    ref_b_q08: float,
    ref_b_q40: float,
    ref_b_q50: float,
    ref_b_q85: float,
    smooth_frac: float = 0.20,
) -> tuple[np.ndarray, np.ndarray, float, float]:
    """Smooth C-infinity two-slope item-bank unwarping for left-truncated biased samples.

    Under strong high-score bias (+200 to +250 pts), forcing theta ~ N(0, 1) stretches easy
    items (b < Q40) too far negative while keeping medium/hard items (b >= Q40) linear.
    This transformation:
      1. Matches the exact linear [Q40, Q85] asymptote on medium/hard items (slope = sig_hi),
         preserving upper-tail (750-975) score accuracy.
      2. Smoothly bends below Q40 to slope sig_lo = (b_pivot - Q08_ref) / (Q40_est - Q08_est),
         unwarping easy items onto the prior-year item-bank distribution and rescuing <650 scores.
      3. Adjusts discrimination by the exact local Jacobian: a* = a_log / phi'(b_est).
    """
    q08_e, q40_e, q50_e, q85_e = np.quantile(b_est, [0.08, 0.40, 0.50, 0.85])
    sig_hi = float((ref_b_q85 - ref_b_q40) / max(q85_e - q40_e, 1e-6))
    sig_hi = max(sig_hi, 0.10)
    mu_hi_raw = float(ref_b_q50 - sig_hi * q50_e)
    b_pivot_r = sig_hi * float(q40_e) + mu_hi_raw

    raw_sig_lo = (b_pivot_r - ref_b_q08) / max(float(q40_e - q08_e), 1e-6)
    sig_lo = float(np.clip(raw_sig_lo, max(0.10, 0.15 * sig_hi), 1.5 * sig_hi))

    w = max(smooth_frac * float(q85_e - q40_e), 0.15)
    # Recenter mu_hi so phi(q50_e) == ref_b_q50 identically (removes softplus(0) bias)
    offset_q50 = (sig_hi - sig_lo) * w * float(np.logaddexp(0.0, (float(q40_e) - float(q50_e)) / w))
    mu_hi = mu_hi_raw - offset_q50

    z = (float(q40_e) - b_est) / w  # positive on easy tail (b < Q40), negative on hard tail
    softplus_z = np.logaddexp(0.0, z)

    b_unwarped = (sig_hi * b_est + mu_hi) + (sig_hi - sig_lo) * w * softplus_z
    local_slope = sig_hi - (sig_hi - sig_lo) * expit(z)  # strictly >= 0.10 everywhere
    a_unwarped = a_est_log / local_slope
    return a_unwarped, b_unwarped, sig_lo, sig_hi


def score_on_inep_scale(
    area: str,
    a_log: np.ndarray,
    b_2009: np.ndarray,
    c: np.ndarray,
    responses: np.ndarray,
    observed_mask: np.ndarray | None = None,
) -> tuple[np.ndarray, np.ndarray]:
    """Score responses using INEP's exact 2009 production EAP engine (D=1.0, 40-node [-4, 4])."""
    grid, w = make_normal_quadrature(
        n_quad=INEP_N_QUAD, low=INEP_QUAD_RANGE[0], high=INEP_QUAD_RANGE[1]
    )
    mod = ThreePLModel(
        a=a_log,
        b=b_2009,
        c=c,
        theta_grid=grid,
        prior_weights=w,
        d_const=1.0,
        log_likelihood=0.0,
        n_iter=0,
        converged=True,
        max_param_delta=0.0,
    )
    th, th_se = score_eap(mod, responses, observed_mask)
    slope, intercept = INEP_2009_SCALE[area.upper()]
    return slope * th + intercept, slope * th_se


def detect_abandoned_items_from_scores(
    responses: np.ndarray,
    scores: np.ndarray,
    observed_mask: np.ndarray | None = None,
    *,
    min_pairs: int = 5,
    max_pairs_per_item: int = 100,
    tol_pts: float = 0.05,
) -> np.ndarray:
    """Detect zero-weight abandoned items (non-'X' gabarito) directly from official scores.

    For pre-2020 ENEM editions where INEP did not publish `IN_ITEM_ABAN`, an item excluded from
    EAP scoring produces an exact 0.0-point score difference between any two examinees whose
    binary response vectors and observed masks are identical on every other item.

    Scanning unique (response, observed_mask) patterns from highest to lowest score avoids
    false positives from floor-tied genuine items. Returns a boolean `active_mask` of shape
    `(n_items,)` where `False` flags detected zero-effect abandoned items.
    """
    resp = np.asarray(responses, dtype=np.float64)
    y = np.asarray(scores, dtype=np.float64)
    if resp.ndim != 2:
        raise ValueError(f"responses must be 2D, got shape {resp.shape}")
    if y.ndim != 1 or len(y) != resp.shape[0]:
        raise ValueError(f"scores length {len(y)} must match responses rows {resp.shape[0]}")
    n_rows, n_items = resp.shape
    if n_rows == 0 or n_items == 0:
        return np.ones(n_items, dtype=bool)
    if n_items > 64:
        raise ValueError(
            f"detect_abandoned_items_from_scores supports up to 64 items, got {n_items}"
        )

    if observed_mask is None:
        obs = np.ones_like(resp, dtype=bool)
    else:
        obs = np.asarray(observed_mask, dtype=bool)
        if obs.shape != resp.shape:
            raise ValueError(f"observed_mask shape {obs.shape} != responses shape {resp.shape}")

    u_bits = np.where(obs, resp >= 0.5, False).astype(np.uint64)
    m_bits = obs.astype(np.uint64)
    pow2 = np.uint64(1) << np.arange(n_items, dtype=np.uint64)
    r_int = (u_bits * pow2[None, :]).sum(axis=1)
    m_int = (m_bits * pow2[None, :]).sum(axis=1)

    # Deduplicate (r_int, m_int) and sort descending by score so non-floor pairs are checked first
    keys = np.empty(n_rows, dtype=[("r", np.uint64), ("m", np.uint64)])
    keys["r"] = r_int
    keys["m"] = m_int
    uniq, first_idx = np.unique(keys, return_index=True)
    u_scores = y[first_idx]
    order = np.argsort(-u_scores)
    r_list = uniq["r"][order].tolist()
    m_list = uniq["m"][order].tolist()
    s_list = u_scores[order].tolist()
    lut = dict(zip(zip(r_list, m_list, strict=True), s_list, strict=True))

    active = np.ones(n_items, dtype=bool)
    for j in range(n_items):
        bit_j = 1 << j
        n_found = 0
        max_abs_diff = 0.0
        for r_val, m_val, sc_val in zip(r_list, m_list, s_list, strict=True):
            if (m_val & bit_j) and not (r_val & bit_j):
                sc_flip = lut.get((r_val | bit_j, m_val))
                if sc_flip is not None:
                    diff = abs(sc_flip - sc_val)
                    if diff > max_abs_diff:
                        max_abs_diff = diff
                    n_found += 1
                    if max_abs_diff >= tol_pts or n_found >= max_pairs_per_item:
                        break
        if n_found >= min_pairs and max_abs_diff < tol_pts:
            active[j] = False
    return active


def _estimate_empirical_prior_weights(
    th_star: np.ndarray, grid: np.ndarray
) -> np.ndarray:
    """Estimate smooth empirical latent density on `grid` via Silverman-bandwidth histogram KDE."""
    n_s = len(th_star)
    sd = float(np.std(th_star))
    bw = max(1.06 * sd * (max(n_s, 1) ** (-0.2)), 0.12)
    lo = min(float(grid[0]) - 0.5, float(np.min(th_star)) - 0.5)
    hi = max(float(grid[-1]) + 0.5, float(np.max(th_star)) + 0.5)
    edges = np.linspace(lo, hi, 181)
    centers = 0.5 * (edges[:-1] + edges[1:])
    hist, _ = np.histogram(th_star, bins=edges)
    hist_w = hist.astype(np.float64) / max(float(hist.sum()), 1.0)
    kern = np.exp(-0.5 * ((grid[:, None] - centers[None, :]) / bw) ** 2)
    emp_w = np.maximum(kern @ hist_w, 1e-12)
    return emp_w / emp_w.sum()


def _warm_start_score_inversion(
    resp: np.ndarray, obs_bool: np.ndarray, th_star: np.ndarray
) -> np.ndarray:
    """Compute item-specific (log_a, b, logit_c) warm start from responses and official theta*."""
    _, n_items = resp.shape
    a0 = np.full(n_items, 1.5, dtype=np.float64)
    b0 = np.full(n_items, 0.5, dtype=np.float64)
    c0 = np.full(n_items, 0.18, dtype=np.float64)
    for j in range(n_items):
        ok = obs_bool[:, j]
        if int(ok.sum()) < 20:
            continue
        uj = resp[ok, j]
        tj = th_star[ok]
        q15 = float(np.quantile(tj, 0.15))
        lo_m = tj <= q15
        cj = float(np.clip(np.mean(uj[lo_m]) if lo_m.any() else 0.18, 0.05, 0.32))
        pj = float(np.mean(uj))
        p_adj = float(np.clip((pj - cj) / max(1.0 - cj, 0.10), 0.02, 0.98))
        sd_u = float(np.std(uj))
        sd_t = float(np.std(tj))
        if sd_u > 1e-6 and sd_t > 1e-6:
            r = float(np.clip(np.corrcoef(uj, tj)[0, 1], 0.05, 0.85))
        else:
            r = 0.30
        aj = float(np.clip(1.7 * (r / np.sqrt(1.0 - r * r)) / max(sd_t, 0.30), 0.30, 4.0))
        bj = float(
            np.clip(float(np.mean(tj)) - np.log(p_adj / (1.0 - p_adj)) / max(aj, 0.50), -3.0, 5.0)
        )
        a0[j], b0[j], c0[j] = aj, bj, cj
    return np.concatenate([np.log(a0), b0, np.log(c0 / (1.0 - c0))])


def _score_inversion_loss_and_grad(
    x: np.ndarray,
    u_pos: np.ndarray,
    u_neg: np.ndarray,
    all_obs: bool,
    th_star: np.ndarray,
    grid: np.ndarray,
    log_pw: np.ndarray,
    log_emp_w: np.ndarray,
    lam_eff: float,
    loss_scale: float = 1e4,
) -> tuple[float, np.ndarray]:
    """Objective and analytic gradient for hybrid EAP score-inversion + empirical-density NLL."""
    n_students, n_items = u_pos.shape
    log_a = x[:n_items]
    b = x[n_items : 2 * n_items]
    logit_c = x[2 * n_items :]
    a = np.exp(log_a)
    c = expit(logit_c)

    z = a[:, None] * (grid[None, :] - b[:, None])
    log_c = log_expit(logit_c)[:, None]
    log_1mc = log_expit(-logit_c)[:, None]
    log_sig = log_expit(z)
    log_1msig = log_expit(-z)
    log_p = np.logaddexp(log_c, log_1mc + log_sig)
    log_q = log_1mc + log_1msig

    if all_obs:
        ll = u_pos @ (log_p - log_q) + log_q.sum(axis=0)[None, :]
    else:
        ll = u_pos @ log_p + u_neg @ log_q
    lj = ll + log_pw[None, :]
    lz = logsumexp(lj, axis=1, keepdims=True)
    w_post = np.exp(lj - lz)  # (N, Q)
    th_hat = w_post @ grid  # (N,)

    err = th_hat - th_star
    loss_mse = 0.5 * loss_scale * float(np.mean(err**2))
    e = (loss_scale / n_students) * err
    g_ll = (e[:, None] * w_post) * (grid[None, :] - th_hat[:, None])

    if lam_eff > 0.0:
        lj_e = ll + log_emp_w[None, :]
        lz_e = logsumexp(lj_e, axis=1, keepdims=True)
        w_e = np.exp(lj_e - lz_e)
        loss_nll = -lam_eff * float(np.mean(lz_e))
        g_ll = g_ll - (lam_eff / n_students) * w_e
    else:
        loss_nll = 0.0

    dl_dlogp = u_pos.T @ g_ll
    dl_dlogq = u_neg.T @ g_ll

    sig = expit(z)
    dlogp_dz = np.exp(log_1mc + log_sig + log_1msig - log_p)
    dl_dz = dl_dlogp * dlogp_dz - dl_dlogq * sig

    g_loga = np.sum(dl_dz * z, axis=1)
    g_b = np.sum(dl_dz * (-a[:, None]), axis=1)
    dlogp_dlogitc = c[:, None] * (1.0 - c[:, None]) * np.exp(log_1msig - log_p)
    g_logitc = np.sum(dl_dlogp * dlogp_dlogitc - dl_dlogq * c[:, None], axis=1)
    return loss_mse + loss_nll, np.concatenate([g_loga, g_b, g_logitc])


def recover_params_from_official_scores(
    area: str,
    responses: np.ndarray,
    scores: np.ndarray,
    observed_mask: np.ndarray | None = None,
    *,
    lam_nll: float = 1.5,
    max_iter: int = 500,
    return_info: bool = False,
) -> (
    tuple[np.ndarray, np.ndarray, np.ndarray, float]
    | tuple[np.ndarray, np.ndarray, np.ndarray, float, dict[str, object]]
):
    """Recover INEP-scale 3PL parameters (a_log, b_2009, c) for pre-2020 years with official scores.

    Minimizes a hybrid objective combining exact differentiable EAP score-inversion MSE against
    official NU_NOTA scores (on INEP's 40-node [-4, 4], D=1.0, N(0, 1) engine) plus a
    J-normalized marginal negative log-likelihood term (`lam_nll / mean_observed_items`) evaluated
    under an empirical KDE latent density estimated from `scores` (avoiding N(0, 1) NLL bias on
    non-standard year populations). Warm-started from item point-biserials and lower-tail pass
    rates to prevent symmetric L-BFGS-B stalling.

    Returns:
        `(a_log, b_2009, c, score_rmse_pts)` by default, or
        `(a_log, b_2009, c, score_rmse_pts, info)` when `return_info=True`.
    """
    area_u = area.upper()
    if area_u not in INEP_2009_SCALE:
        raise ValueError(f"Unknown ENEM area {area!r}; expected one of {tuple(INEP_2009_SCALE)}")
    if lam_nll < 0.0:
        raise ValueError(f"lam_nll must be >= 0, got {lam_nll}")
    if max_iter < 1:
        raise ValueError(f"max_iter must be >= 1, got {max_iter}")

    resp = np.asarray(responses, dtype=np.float64)
    y = np.asarray(scores, dtype=np.float64)
    if resp.ndim != 2:
        raise ValueError(f"responses must be 2D, got shape {resp.shape}")
    if y.ndim != 1:
        raise ValueError(f"scores must be 1D, got shape {y.shape}")
    n_students, n_items = resp.shape
    if n_students == 0 or n_items == 0:
        raise ValueError(f"responses must be non-empty, got shape {resp.shape}")
    if len(y) != n_students:
        raise ValueError(f"scores length ({len(y)}) must match responses rows ({n_students})")
    if not np.all(np.isfinite(y)):
        raise ValueError("scores must contain only finite values")

    a2009, b2009 = INEP_2009_SCALE[area_u]
    th_star = (y - b2009) / a2009

    if observed_mask is None:
        if not np.all(np.isfinite(resp)):
            raise ValueError("responses contain non-finite values with observed_mask=None")
        all_obs = True
        obs_bool = np.ones_like(resp, dtype=bool)
        u_pos = resp
        u_neg = 1.0 - resp
    else:
        obs_bool = np.asarray(observed_mask, dtype=bool)
        if obs_bool.shape != resp.shape:
            raise ValueError(
                f"observed_mask shape {obs_bool.shape} != responses shape {resp.shape}"
            )
        if not np.all(np.isfinite(resp[obs_bool])):
            raise ValueError("responses contain non-finite values in observed positions")
        all_obs = bool(obs_bool.all())
        u_pos = np.where(obs_bool, resp, 0.0)
        u_neg = np.where(obs_bool, 1.0 - resp, 0.0)

    j_bar = max(float(np.mean(obs_bool.sum(axis=1))), 1.0)
    lam_eff = lam_nll / j_bar

    grid, prior_w = make_normal_quadrature(
        n_quad=INEP_N_QUAD, low=INEP_QUAD_RANGE[0], high=INEP_QUAD_RANGE[1]
    )
    log_pw = np.log(np.maximum(prior_w, 1e-300))
    emp_w = _estimate_empirical_prior_weights(th_star, grid)
    log_emp_w = np.log(emp_w)

    x0 = _warm_start_score_inversion(resp, obs_bool, th_star)
    bounds = (
        [(float(np.log(0.05)), float(np.log(8.0)))] * n_items
        + [(-4.0, 6.0)] * n_items
        + [(float(np.log(0.0005 / 0.9995)), float(np.log(0.49 / 0.51)))] * n_items
    )

    res = minimize(
        _score_inversion_loss_and_grad,
        x0,
        args=(u_pos, u_neg, all_obs, th_star, grid, log_pw, log_emp_w, lam_eff, 1e4),
        method="L-BFGS-B",
        jac=True,
        bounds=bounds,
        options={"maxiter": max_iter, "ftol": 1e-10, "gtol": 1e-6, "maxcor": 30},
    )
    if not res.success:
        warnings.warn(
            f"recover_params_from_official_scores({area_u}) did not converge cleanly "
            f"after {res.nit} iters: {res.message}",
            RuntimeWarning,
            stacklevel=2,
        )

    a_hat = np.exp(res.x[:n_items])
    b_hat = res.x[n_items : 2 * n_items]
    c_hat = expit(res.x[2 * n_items :])

    pred_y, _ = score_on_inep_scale(area_u, a_hat, b_hat, c_hat, resp, observed_mask)
    rmse_pts = float(np.sqrt(np.mean((pred_y - y) ** 2)))
    if return_info:
        info: dict[str, object] = {
            "converged": bool(res.success),
            "nit": int(res.nit),
            "message": str(res.message),
            "lam_nll": float(lam_nll),
            "j_bar": float(j_bar),
        }
        return a_hat, b_hat, c_hat, rmse_pts, info
    return a_hat, b_hat, c_hat, rmse_pts
