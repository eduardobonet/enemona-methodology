"""Unit and synthetic recovery tests for data encoding and 3PL MML-EM + EAP."""

from __future__ import annotations

from pathlib import Path

import numpy as np
import polars as pl
import pytest
from scipy.optimize import check_grad

from enemona.data import (
    AreaDataset,
    encode_responses_to_binary,
    filter_dataset_to_active_official_items,
    load_2020_official_params,
)
from enemona.irt import (
    PriorConfig,
    _item_neg_q_and_grad,
    fit_3pl_mml,
    icc_3pl,
    make_normal_quadrature,
    score_eap,
)


def test_encode_responses_handles_cancelled_and_lc_language() -> None:
    # 12-char mock LC gabarito: 5 EN, 5 ES, 2 PT (one cancelled 'X')
    gab = "ABCDEEDCBAXA"
    resps = [
        "ABCDE99999AA",  # EN student: all 5 EN right, 1 valid PT right
        "99999EDCBA.A",  # ES student: all 5 ES right, 1 valid PT right
    ]
    tp_lingua = np.array([0, 1])
    u, mask, valid_idx = encode_responses_to_binary(resps, gab, area="LC", tp_lingua=tp_lingua)

    assert len(valid_idx) == 11  # position 10 ('X') dropped
    assert u.shape == (2, 11)
    assert mask.shape == (2, 11)
    # Student 0 answered EN (0..4) + PT (10), skipped ES (5..9)
    assert mask[0, :5].all()
    assert not mask[0, 5:10].any()
    assert mask[0, 10]
    assert u[0].sum() == 6.0
    # Student 1 answered ES (5..9) + PT (10), skipped EN (0..4)
    assert not mask[1, :5].any()
    assert mask[1, 5:10].all()
    assert mask[1, 10]
    assert u[1].sum() == 6.0


def test_encode_responses_drops_all_non_abcde_keys() -> None:
    gab = "ABX* C"
    u, mask, valid_idx = encode_responses_to_binary(["ABAAAA", "CDAAAA"], gab, area="MT")
    assert valid_idx.tolist() == [0, 1, 5]
    assert u.shape == (2, 3)
    assert mask.all()
    assert u[0].tolist() == [1.0, 1.0, 0.0]
    assert u[1].tolist() == [0.0, 0.0, 0.0]


def test_3pl_mml_recovers_synthetic_parameters_and_theta() -> None:
    rng = np.random.default_rng(42)
    n_students = 8000
    n_items = 30

    a_true = rng.uniform(0.7, 1.8, size=n_items)
    b_true = np.linspace(-1.8, 1.8, n_items)
    c_true = rng.uniform(0.12, 0.28, size=n_items)
    theta_true = rng.normal(0.0, 1.0, size=n_students)

    p = icc_3pl(theta_true, a_true, b_true, c_true).T  # (N, J)
    u = (rng.random(p.shape) < p).astype(np.float64)

    model = fit_3pl_mml(u, prior=PriorConfig.bilog_default(), max_iter=100, tol=5e-4)
    theta_hat, theta_se = score_eap(model, u)

    assert np.corrcoef(a_true, model.a)[0, 1] > 0.92
    assert np.corrcoef(b_true, model.b)[0, 1] > 0.99
    assert np.mean(np.abs(b_true - model.b)) < 0.12
    assert np.mean(np.abs(c_true - model.c)) < 0.06
    assert np.corrcoef(theta_true, theta_hat)[0, 1] > 0.90
    assert np.all(theta_se > 0.0)


def test_item_neg_q_and_grad_matches_finite_differences_normal_and_extreme() -> None:
    theta, w = make_normal_quadrature(n_quad=40, low=-4.0, high=4.0)
    n_j = 1000.0 * w
    # Synthetic counts with some tail mass so extreme z has non-trivial (n - r) gradient
    p_true = icc_3pl(theta, np.array([1.2]), np.array([0.0]), np.array([0.2]), d_const=1.7)[0]
    r_j = n_j * p_true

    for prior in (None, PriorConfig.bilog_default()):
        for params in (
            np.array([1.2, 0.3, 0.2]),
            np.array([4.5, -4.5, 0.15]),  # extreme z = 1.7 * 4.5 * 8.5 = 65.0
            np.array([4.0, 4.5, 0.05]),  # extreme negative z = -57.8
        ):
            err = check_grad(
                lambda x, p=prior: _item_neg_q_and_grad(x, theta, r_j, n_j, 1.7, p)[0],
                lambda x, p=prior: _item_neg_q_and_grad(x, theta, r_j, n_j, 1.7, p)[1],
                params,
                epsilon=1e-7,
            )
            grad_norm = float(
                np.linalg.norm(_item_neg_q_and_grad(params, theta, r_j, n_j, 1.7, prior)[1])
            )
            assert err / max(grad_norm, 1.0) < 1e-5


def test_fit_and_score_handle_observed_mask_with_nans_and_empty_row() -> None:
    rng = np.random.default_rng(11)
    n_students, n_items = 400, 12
    a_t = rng.uniform(0.8, 1.5, size=n_items)
    b_t = np.linspace(-1.2, 1.2, n_items)
    c_t = np.full(n_items, 0.2)
    th = rng.normal(0.0, 1.0, size=n_students)
    u = (rng.random((n_students, n_items)) < icc_3pl(th, a_t, b_t, c_t).T).astype(np.float64)
    mask = np.ones_like(u, dtype=bool)
    mask[:200, :2] = False
    mask[200:, 2:4] = False
    mask[0, :] = False  # completely unobserved row
    u_with_nan = u.copy()
    u_with_nan[~mask] = np.nan

    model = fit_3pl_mml(u_with_nan, observed_mask=mask, max_iter=25, tol=1e-3)
    assert np.all(np.isfinite(model.a))
    assert np.all(np.isfinite(model.b))
    assert np.all(np.isfinite(model.c))

    eap, se = score_eap(model, u_with_nan, observed_mask=mask)
    assert np.all(np.isfinite(eap))
    assert np.all(np.isfinite(se))
    assert abs(eap[0]) < 1e-12  # empty row falls back cleanly to N(0, 1) prior mean


def test_encode_responses_rejects_ragged_strings_with_same_total_len() -> None:
    with pytest.raises(ValueError, match="length mismatch"):
        encode_responses_to_binary(["AAA", "A"], gabarito="AA", area="MT")


def test_load_official_params_custom_path_and_active_filter(tmp_path: Path) -> None:
    csv_path = tmp_path / "custom_itens.csv"
    csv_path.write_text(
        "CO_POSICAO;SG_AREA;CO_ITEM;TX_GABARITO;CO_HABILIDADE;IN_ITEM_ABAN;TX_MOTIVO_ABAN;"
        "NU_PARAM_A;NU_PARAM_B;NU_PARAM_C;TX_COR;CO_PROVA;TP_LINGUA;IN_ITEM_ADAPTADO\n"
        "1;CN;101;A;1;0;;1.5;0.2;0.2;AZUL;909;;0\n"
        "2;CN;102;B;2;1;ANULADO;;;;AZUL;909;;0\n"
        "3;CN;103;C;3;0;;2.0;1.1;0.18;AZUL;909;;0\n",
        encoding="latin1",
    )
    params_df = load_2020_official_params(area="CN", co_prova=909, items_csv=csv_path)
    assert len(params_df) == 3

    u, mask, valid_idx = encode_responses_to_binary(["ABC", "AAA"], gabarito="ABC", area="CN")
    ds = AreaDataset(
        year=2021,
        area="CN",
        co_prova=909,
        responses=u,
        observed_mask=mask,
        scores=np.array([600.0, 500.0]),
        gabarito="ABC",
        valid_item_indices=valid_idx,
        metadata=pl.DataFrame({"id": [1, 2]}),
    )
    ds_act, params_act = filter_dataset_to_active_official_items(ds, params_df)
    assert ds_act.responses.shape == (2, 2)
    assert ds_act.valid_item_indices.tolist() == [0, 2]
    assert params_act["CO_ITEM"].to_list() == [101, 103]
    assert np.all(np.isfinite(params_act["NU_PARAM_A"].to_numpy()))

    # Wrong-booklet gabarito mismatch must be rejected
    ds_wrong = AreaDataset(
        year=2021,
        area="CN",
        co_prova=910,
        responses=u,
        observed_mask=mask,
        scores=np.array([600.0, 500.0]),
        gabarito="CBA",
        valid_item_indices=valid_idx,
        metadata=pl.DataFrame({"id": [1, 2]}),
    )
    with pytest.raises(ValueError, match="Gabarito mismatch"):
        filter_dataset_to_active_official_items(ds_wrong, params_df)
