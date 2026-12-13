# GCS Data Index — `gs://enem-microdados-pristinos`

Catalog of pristine ENEM microdata stored in Google Cloud Storage so local disk stays minimal (compact single-color Parquet slices under `parsed_data/<year>/`, ~80–110 MB/year) while full raw files can be pulled on demand.

- **Bucket**: `gs://enem-microdados-pristinos/`
- **Region**: `EUROPE-WEST4` (Netherlands) | **Storage Class**: `NEARLINE` | **Requester Pays**: `true`
- **GCP Project**: `<private-gcp-project>` | **Access**: Requester-pays private archive (see internal ops runbook for account/project flags)
- **Total Stored (as of 2026-12-13)**: 379 objects, **30.82 GiB**

> Pass the configured `--account` and `--project` (and `--billing-project` from GCE VMs) flags when accessing this requester-pays bucket.

---

## Inventory by Year

| Year | Objects | Total Size | Main Microdata CSV (Size) | Compressed Archive | Item Metadata File(s) | Official `NU_PARAM_A/B/C`? |
| :---: | :---: | :---: | :--- | :--- | :--- | :---: |
| **2014** | 38 | 7.43 GB | `2014/DADOS/MICRODADOS_ENEM_2014.csv` (6.11 GB) | `2014/microdados_enem2014.zip` (1.20 GB) | `2014/PLANILHAS/ITENS_ENEM_2014.xlsx` (61 KB) | No |
| **2015** | 50 | 6.63 GB | `2015/DADOS/MICRODADOS_ENEM_2015.csv` (5.28 GB) | `2015/microdados_enem2015.zip` (1.16 GB) | `2015/PLANILHAS/ITENS_ENEM_2015.xlsx` (81 KB) | No |
| **2016** | 46 | 6.86 GB | `2016/DADOS/microdados_enem_2016.csv` (5.69 GB) | `2016/microdados_enem2016.zip` (1.15 GB) | `2016/DADOS/itens_prova_2016.csv` (80 KB) | No |
| **2017** | 145 | 9.33 GB | `2017/DADOS/MICRODADOS_ENEM_2017.csv` (4.05 GB) *(note: duplicated under `2017/Microdados Enem 2017/`)* | `2017/microdados_enem2017.zip` (912 MB) | `2017/DADOS/ITENS_PROVA_2017.csv` (57 KB) | No |
| **2020** | 100 | 2.84 GB | `2020/DADOS/MICRODADOS_ENEM_2020.csv` (2.02 GB) | `2020/microdados_enem_2020.zip` (621 MB) | `2020/DADOS/ITENS_PROVA_2020.csv` (263 KB) | **Yes** (`NU_PARAM_A/B/C`, `IN_ITEM_ABAN`, `TX_MOTIVO_ABAN`) |
| **2021** | 2 | 498 MB | *(inside archive)* | `2021/microdados_enem_2021.zip` (498 MB) | `2021/DADOS/ITENS_PROVA_2021.csv` | **Yes** (`NU_PARAM_A/B/C`, `IN_ITEM_ABAN`, `TX_MOTIVO_ABAN`) |

---

## Auxiliary Contents Available On-Demand Per Year
- `DICIONÁRIO/` (`.xlsx`, `.ods`): Full variable dictionaries (column names, codes, booklet color IDs).
- `INPUTS/` (`.R`, `.sas`, `.sps`): Official INEP import scripts with exact schema & factor labels.
- `LEIA-ME e DOCUMENTOS TÉCNICOS/` (`.pdf`): Exam rules (*Edital*), reference matrix, technical readmes.
- `PROVAS E GABARITOS/` (`.pdf`): Original exam booklets and official answer keys by color & application.
- `PLANILHAS/` (`2014`, `2015`): School-level ENEM spreadsheets (`PLANILHA_ENEM_ESCOLA_*.xlsx`).

---

## Local Slim Cache Policy (`parsed_data/<year>/`)
To keep local storage lightweight (~100 MB/year instead of 3–9 GB/year):
- Store only **one regular-application booklet color** (AZUL / largest regular booklet, capped at ≤1,000,000 rows per area) with lightweight metadata (`NU_INSCRICAO`, school/region/SES/language fields) + responses + scores in ZSTD Parquet.
- Keep tiny item metadata files (`ITENS_PROVA_<year>.csv` / `ITENS_ENEM_<year>.xlsx`) alongside the Parquets.
- Keep `raw_data/` empty when not actively ingesting new years; pull additional booklets, covariates, or years from `gs://enem-microdados-pristinos/` whenever needed.
- Pre-sliced slim Parquets are cached in GCS under `gs://enem-microdados-pristinos/parsed/<year>/` for instant re-sync:

| Year | GCS Prefix | Booklets (`CN / CH / LC / MT`) | Rows / Area | Total Size |
| :---: | :--- | :--- | :---: | :---: |
| **2014** | `gs://enem-microdados-pristinos/parsed/2014/` | `199 / 195 / 203 / 207` | 1,000,000 | 107.5 MB |
| **2015** | `gs://enem-microdados-pristinos/parsed/2015/` | `235 / 231 / 239 / 243` | 1,000,000 | 109.2 MB |
| **2017** | *(local `parsed_data/2017/`)* | `391 / 395 / 399 / 403` (AZUL) | 1.11M–1.18M | 109.0 MB |
| **2020** | `gs://enem-microdados-pristinos/parsed/2020/` | `597 / 567 / 577 / 587` (AZUL) | 625k–664k | 65.0 MB |
| **2021** | `gs://enem-microdados-pristinos/parsed/2021/` | `909 / 879 / 889 / 899` (AZUL) | 534k–564k | 55.6 MB |
