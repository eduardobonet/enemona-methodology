"""Data extraction and binary response-matrix builders for ENEM microdata."""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path

import duckdb
import numpy as np
import polars as pl

AREAS = ("MT", "CN", "CH", "LC")

# 2017 1st-application AZUL booklet codes (verified from ITENS_PROVA_2017.csv)
ENEM_2017_AZUL_CO_PROVA: dict[str, int] = {
    "CN": 391,
    "CH": 395,
    "LC": 399,
    "MT": 403,
}


@dataclass(frozen=True)
class AreaDataset:
    """Prepared binary response dataset for a single ENEM area and booklet."""

    year: int
    area: str
    co_prova: int
    responses: np.ndarray  # shape (N, J), float64 in {0.0, 1.0}
    observed_mask: np.ndarray  # shape (N, J), bool (False for unselected LC language / cancelled)
    scores: np.ndarray  # shape (N,), float64 official NU_NOTA
    gabarito: str
    valid_item_indices: np.ndarray  # 0-based indices into raw gabarito string
    metadata: pl.DataFrame  # lightweight student metadata (NU_INSCRICAO, TP_ESCOLA, etc.)


def build_2017_azul_parquets(
    raw_csv: Path = Path("raw_data/2017/DADOS/MICRODADOS_ENEM_2017.csv"),
    out_dir: Path = Path("parsed_data/2017"),
) -> dict[str, Path]:
    """Stream 2017 microdata once with DuckDB and write compact AZUL Parquet files per area."""
    out_dir.mkdir(parents=True, exist_ok=True)
    con = duckdb.connect()

    # Single scan of the 3.8 GB CSV into a slim filtered view for any student with >=1 AZUL exam
    con.execute(
        f"""
        CREATE TEMP TABLE azul_slim AS
        SELECT
            NU_INSCRICAO,
            TP_ESCOLA,
            TP_ST_CONCLUSAO,
            SG_UF_RESIDENCIA,
            CO_ESCOLA,
            Q006,
            TP_LINGUA,
            TP_PRESENCA_CN, CO_PROVA_CN, NU_NOTA_CN, TX_RESPOSTAS_CN, TX_GABARITO_CN,
            TP_PRESENCA_CH, CO_PROVA_CH, NU_NOTA_CH, TX_RESPOSTAS_CH, TX_GABARITO_CH,
            TP_PRESENCA_LC, CO_PROVA_LC, NU_NOTA_LC, TX_RESPOSTAS_LC, TX_GABARITO_LC,
            TP_PRESENCA_MT, CO_PROVA_MT, NU_NOTA_MT, TX_RESPOSTAS_MT, TX_GABARITO_MT
        FROM read_csv('{raw_csv.as_posix()}', delim=';', header=true,
                      encoding='latin-1', sample_size=10000)
        WHERE CO_PROVA_CN = {ENEM_2017_AZUL_CO_PROVA['CN']}
           OR CO_PROVA_CH = {ENEM_2017_AZUL_CO_PROVA['CH']}
           OR CO_PROVA_LC = {ENEM_2017_AZUL_CO_PROVA['LC']}
           OR CO_PROVA_MT = {ENEM_2017_AZUL_CO_PROVA['MT']}
        """
    )

    outputs: dict[str, Path] = {}
    for area, co_prova in ENEM_2017_AZUL_CO_PROVA.items():
        out_path = out_dir / f"enem_2017_{area.lower()}_azul_{co_prova}.parquet"
        con.execute(
            f"""
            COPY (
                SELECT
                    NU_INSCRICAO,
                    TP_ESCOLA,
                    TP_ST_CONCLUSAO,
                    SG_UF_RESIDENCIA,
                    CO_ESCOLA,
                    Q006,
                    TP_LINGUA,
                    CO_PROVA_{area} AS CO_PROVA,
                    CAST(NU_NOTA_{area} AS DOUBLE) AS NU_NOTA,
                    TX_RESPOSTAS_{area} AS TX_RESPOSTAS,
                    TX_GABARITO_{area} AS TX_GABARITO
                FROM azul_slim
                WHERE TP_PRESENCA_{area} = 1
                  AND CO_PROVA_{area} = {co_prova}
                  AND NU_NOTA_{area} IS NOT NULL
                  AND TX_RESPOSTAS_{area} IS NOT NULL
                  AND TX_GABARITO_{area} IS NOT NULL
            ) TO '{out_path.as_posix()}' (FORMAT PARQUET, COMPRESSION ZSTD)
            """
        )
        outputs[area] = out_path
    return outputs


def encode_responses_to_binary(
    responses: list[str] | pl.Series,
    gabarito: str,
    area: str,
    tp_lingua: np.ndarray | None = None,
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Convert raw ENEM letter strings to binary (N, J) matrix and observed mask.

    - Excludes cancelled items ('X' in gabarito).
    - For LC (length 50), positions 0..4 are English (TP_LINGUA==0) and 5..9 are Spanish
      (TP_LINGUA==1), with '99999' marking unselected items. Those unselected positions get
      observed_mask=False so a joint 50-item IRT model handles both languages seamlessly.
    """
    resp_list = responses.to_list() if isinstance(responses, pl.Series) else list(responses)
    n_students = len(resp_list)
    n_raw = len(gabarito)
    if n_raw == 0:
        raise ValueError("gabarito must be non-empty")

    # Per-row type & length check prevents ragged strings whose lengths happen to sum to N * n_raw
    bad_idx = next(
        (i for i, s in enumerate(resp_list) if not isinstance(s, str) or len(s) != n_raw),
        None,
    )
    if bad_idx is not None:
        bad_val = resp_list[bad_idx]
        got_desc = (
            f"type {type(bad_val).__name__}" if not isinstance(bad_val, str) else len(bad_val)
        )
        raise ValueError(
            f"Response string length mismatch at row {bad_idx}: expected {n_raw}, got {got_desc}"
        )

    gab_bytes = np.frombuffer(gabarito.encode("ascii"), dtype=np.uint8)
    valid_keys = np.frombuffer(b"ABCDE", dtype=np.uint8)
    valid_idx = np.flatnonzero(np.isin(gab_bytes, valid_keys))

    if n_students == 0:
        return (
            np.empty((0, len(valid_idx)), dtype=np.float64),
            np.empty((0, len(valid_idx)), dtype=bool),
            valid_idx,
        )

    # Fast ASCII byte decoding into (N, n_raw) uint8 array
    joined = "".join(resp_list).encode("ascii")
    resp_bytes = np.frombuffer(joined, dtype=np.uint8).reshape(n_students, n_raw)
    resp_valid = resp_bytes[:, valid_idx]
    gab_valid = gab_bytes[valid_idx]

    correct = (resp_valid == gab_valid[None, :]).astype(np.float64)
    observed = np.ones((n_students, len(valid_idx)), dtype=bool)

    if area.upper() == "LC":
        # Unselected foreign-language slots are marked with '9' in TX_RESPOSTAS_LC
        observed = resp_valid != ord("9")
        if tp_lingua is not None:
            # Double-check consistency with TP_LINGUA if present
            is_en = tp_lingua == 0
            is_es = tp_lingua == 1
            pos_en = np.flatnonzero(valid_idx < 5)
            pos_es = np.flatnonzero((valid_idx >= 5) & (valid_idx < 10))
            if len(pos_en) > 0:
                observed[np.ix_(is_es, pos_en)] = False
            if len(pos_es) > 0:
                observed[np.ix_(is_en, pos_es)] = False
        correct = np.where(observed, correct, 0.0)

    return correct, observed, valid_idx


def _load_area_from_dir(
    year: int,
    area: str,
    year_dir: Path,
    exclude_zero_scores: bool = True,
) -> AreaDataset:
    """Internal helper loading a single-color Parquet file from an explicit directory."""
    area_u = area.upper()
    matches = sorted(year_dir.glob(f"enem_{year}_{area_u.lower()}_*.parquet"))
    if len(matches) != 1:
        raise FileNotFoundError(
            f"Expected 1 Parquet for {year} {area_u} in {year_dir}, found {matches}"
        )
    path = matches[0]
    df = pl.read_parquet(path)

    if exclude_zero_scores:
        df = df.filter(pl.col("NU_NOTA") > 0.0)

    co_prova = int(df["CO_PROVA"][0])
    # Pick the canonical (most frequent) gabarito with deterministic tie-breaking
    gab_counts = (
        df.group_by("TX_GABARITO")
        .len()
        .sort(["len", "TX_GABARITO"], descending=[True, False])
    )
    gabarito = str(gab_counts["TX_GABARITO"][0])
    if len(gab_counts) > 1:
        df = df.filter(pl.col("TX_GABARITO") == gabarito)

    # ENEM 2014 LC quirk: TX_GABARITO has length 50 (EN[0..4] + ES[5..9] + Common[10..49]),
    # while TX_RESPOSTAS has length 45 (chosen language[0..4] + Common[5..44]) without '99999' pad.
    if area_u == "LC" and len(gabarito) == 50 and "TP_LINGUA" in df.columns:
        df = df.filter(
            (pl.col("TX_RESPOSTAS").str.len_bytes() == 50)
            | (
                (pl.col("TX_RESPOSTAS").str.len_bytes() == 45)
                & pl.col("TP_LINGUA").is_in([0, 1])
            )
        ).with_columns(
            pl.when(pl.col("TX_RESPOSTAS").str.len_bytes() == 50)
            .then(pl.col("TX_RESPOSTAS"))
            .when(pl.col("TP_LINGUA") == 0)
            .then(
                pl.col("TX_RESPOSTAS").str.slice(0, 5)
                + pl.lit("99999")
                + pl.col("TX_RESPOSTAS").str.slice(5)
            )
            .otherwise(pl.lit("99999") + pl.col("TX_RESPOSTAS"))
            .alias("TX_RESPOSTAS")
        )
    else:
        df = df.filter(pl.col("TX_RESPOSTAS").str.len_bytes() == len(gabarito))

    tp_lingua = df["TP_LINGUA"].to_numpy() if "TP_LINGUA" in df.columns else None
    responses, observed_mask, valid_idx = encode_responses_to_binary(
        df["TX_RESPOSTAS"], gabarito=gabarito, area=area_u, tp_lingua=tp_lingua
    )
    scores = df["NU_NOTA"].to_numpy().astype(np.float64)
    core_cols = {"CO_PROVA", "NU_NOTA", "TX_RESPOSTAS", "TX_GABARITO"}
    meta_cols = [c for c in df.columns if c not in core_cols]
    meta = df.select(meta_cols)
    return AreaDataset(
        year=year,
        area=area_u,
        co_prova=co_prova,
        responses=responses,
        observed_mask=observed_mask,
        scores=scores,
        gabarito=gabarito,
        valid_item_indices=valid_idx,
        metadata=meta,
    )


def load_area(
    year: int,
    area: str,
    parsed_root: Path = Path("parsed_data"),
    exclude_zero_scores: bool = True,
) -> AreaDataset:
    """Load a single-color Parquet file for any cached ENEM year into an AreaDataset."""
    return _load_area_from_dir(
        year=year,
        area=area,
        year_dir=parsed_root / str(year),
        exclude_zero_scores=exclude_zero_scores,
    )


def _load_official_params_from_csv(
    items_csv: Path,
    area: str,
    co_prova: int,
) -> pl.DataFrame:
    """Internal helper loading INEP official 3PL item parameters from an explicit CSV path."""
    area_u = area.upper()
    df = pl.read_csv(items_csv, separator=";", encoding="latin1")
    sub = df.filter((pl.col("SG_AREA") == area_u) & (pl.col("CO_PROVA") == co_prova))
    if "TP_VERSAO_DIGITAL" in sub.columns:
        non_digital = sub.filter(
            pl.col("TP_VERSAO_DIGITAL").is_null() | (pl.col("TP_VERSAO_DIGITAL") == 0)
        )
        if len(non_digital) > 0:
            sub = non_digital
    if area_u == "LC":
        sub = sub.with_columns(pl.col("TP_LINGUA").fill_null(2).alias("_lang_ord")).sort(
            ["_lang_ord", "CO_POSICAO"]
        )
        sub = sub.drop("_lang_ord")
    else:
        sub = sub.sort("CO_POSICAO")
    return sub.with_row_index("string_idx").select(
        [
            "string_idx",
            "CO_POSICAO",
            "CO_ITEM",
            "TX_GABARITO",
            "IN_ITEM_ABAN",
            "NU_PARAM_A",
            "NU_PARAM_B",
            "NU_PARAM_C",
        ]
    )


def load_official_params(
    year: int,
    area: str,
    co_prova: int,
    parsed_root: Path = Path("parsed_data"),
) -> pl.DataFrame:
    """Load INEP's official 3PL item parameters (2020+) aligned to TX_GABARITO string order.

    For LC (50 positions), orders English (TP_LINGUA=0, pos 1..5), Spanish (TP_LINGUA=1, pos 1..5),
    then common items (TP_LINGUA=null, pos 6..45), matching TX_RESPOSTAS_LC / TX_GABARITO_LC.
    """
    items_csv = parsed_root / str(year) / f"ITENS_PROVA_{year}.csv"
    return _load_official_params_from_csv(items_csv=items_csv, area=area, co_prova=co_prova)


def filter_dataset_to_active_official_items(
    dataset: AreaDataset,
    official_params: pl.DataFrame,
) -> tuple[AreaDataset, pl.DataFrame]:
    """Filter an AreaDataset and official_params to active, calibrated items only.

    Handles the ENEM 2021+ gotcha where INEP marks an item IN_ITEM_ABAN == 1 with null
    NU_PARAM_A/B/C even though TX_GABARITO still contains an A-E letter instead of 'X'.
    Returns a synchronized (AreaDataset, active_official_params) pair with identical column order.
    """
    if official_params["string_idx"].n_unique() != len(official_params):
        raise ValueError("official_params contains duplicate string_idx entries")

    active_df = official_params.filter(
        (pl.col("IN_ITEM_ABAN") == 0)
        & pl.col("NU_PARAM_A").is_not_null()
        & pl.col("NU_PARAM_A").cast(pl.Float64).is_finite()
        & pl.col("NU_PARAM_B").is_not_null()
        & pl.col("NU_PARAM_B").cast(pl.Float64).is_finite()
        & pl.col("NU_PARAM_C").is_not_null()
        & pl.col("NU_PARAM_C").cast(pl.Float64).is_finite()
    ).sort("string_idx")

    valid_list = dataset.valid_item_indices.tolist()
    pos_by_str_idx = {str_idx: col_pos for col_pos, str_idx in enumerate(valid_list)}
    active_str_idxs = [
        int(x) for x in active_df["string_idx"].to_list() if int(x) in pos_by_str_idx
    ]
    keep_cols = np.array([pos_by_str_idx[s] for s in active_str_idxs], dtype=np.int64)
    active_aligned = active_df.filter(
        pl.col("string_idx").is_in(active_str_idxs)
    ).sort("string_idx")

    # Guard against accidentally pairing a different booklet's official_params with dataset
    if "TX_GABARITO" in active_aligned.columns:
        off_gabs = [str(g) for g in active_aligned["TX_GABARITO"].to_list()]
        ds_gabs = [dataset.gabarito[s] for s in active_str_idxs]
        if off_gabs != ds_gabs:
            raise ValueError(
                "Gabarito mismatch between dataset and official_params — check CO_PROVA alignment"
            )

    filtered_ds = AreaDataset(
        year=dataset.year,
        area=dataset.area,
        co_prova=dataset.co_prova,
        responses=dataset.responses[:, keep_cols],
        observed_mask=dataset.observed_mask[:, keep_cols],
        scores=dataset.scores,
        gabarito=dataset.gabarito,
        valid_item_indices=dataset.valid_item_indices[keep_cols],
        metadata=dataset.metadata,
    )
    return filtered_ds, active_aligned


def load_2020_official_params(
    area: str,
    co_prova: int,
    items_csv: Path = Path("parsed_data/2020/ITENS_PROVA_2020.csv"),
) -> pl.DataFrame:
    """Load INEP's official 2020 3PL item parameters aligned to TX_GABARITO string order."""
    return _load_official_params_from_csv(items_csv=items_csv, area=area, co_prova=co_prova)


def load_2017_azul_area(
    area: str,
    parsed_dir: Path = Path("parsed_data/2017"),
    exclude_zero_scores: bool = True,
) -> AreaDataset:
    """Load a single-color 2017 AZUL Parquet file into an AreaDataset."""
    return _load_area_from_dir(
        year=2017,
        area=area,
        year_dir=parsed_dir,
        exclude_zero_scores=exclude_zero_scores,
    )
