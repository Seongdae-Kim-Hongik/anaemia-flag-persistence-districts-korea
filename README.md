# anaemia-flag-persistence-districts-korea

Analysis code for the paper "Do district differences in anaemia flags at national health screening persist? Fourteen years of district data from the Republic of Korea".

Author: Seongdae Kim, SNU College, Seoul National University, Seoul, Republic of Korea (ORCID 0000-0002-1525-0091). Version 1.0.1, MIT licence.

Archived on Zenodo: https://doi.org/10.5281/zenodo.25051742 (all versions).

This repository contains code only. No raw data, processed panels, model results, figures or manuscript text are included. The two small files `config.json` and `models.csv` are the run configuration and model list of the main fitting-kit folder (`runs/K_main/`), written by step 3.

## What the code does

District-year analysis (229 districts, 2011–2024) of the number of examinees whose National Health Insurance Service (NHIS) general health screening result was judged as suspected anaemia (an "anaemia flag"). The denominator is the number of examinees with a judgement, and expected counts (E) are standardised for sex and age using national sex-age rates. The main model is a negative binomial model with a BYM2 district effect, a first-order random walk over years, a year iid term and a district-by-year iid term, fitted with R-INLA. The model list adds likelihood comparisons (Poisson, beta-binomial), alternative spatial and spatio-temporal structures (including Knorr-Held types II–IV), a different prior, single-year and period exclusions, data-row exclusions, alternative variable definitions, leave-one-covariate-out and single-covariate models, negative-control exposures and period-window models. Descriptive persistence measures (rank correlation of period-specific standardised ratios between windows, year-to-year correlation, retention of the highest-ratio districts, dispersion by year) and a variance decomposition of the fitted main model are computed from the fixed panel and the fitted results.

## Data sources (not redistributed)

The data are not included in this repository and are not redistributed. They come from public sources:

- NHIS national health screening statistics published on KOSIS (Korean Statistical Information Service):
  - `DT_35007_N098`: examinees with a judgement by district and sex (item 001, total), used as the denominator.
  - `DT_35007_N103`: examinees judged as suspected disease by district and sex (item 00307, anaemia), used as the outcome.
  - `DT_35007_N099` and `DT_35007_N104`: the national counterparts of the two tables by sex and age group, used for sex-age standardisation.
  - `DT_35007_N001_1`: first-stage examinees (2018–2024), used only in a consistency check.
- Korea Community Health Survey (KCHS) district indicators (for example high-risk drinking, obesity, current smoking, walking and moderate physical activity), and other public district-level statistics used as covariates.

## Expected input files

Paths are relative to the repository root.

| Path | Content |
|---|---|
| `data/nhis/DT_35007_N098.csv`, `data/nhis/DT_35007_N103.csv`, `data/nhis/DT_35007_N001_1.csv` | KOSIS long exports with columns `C1, C1_NM, C2_NM, C3, PRD_DE, DT` (N001_1 also `ITM_NM`; N103 also `C3_NM`) |
| `data/nhis/DT_35007_N099_national_long.csv`, `data/nhis/DT_35007_N104_national_long.csv` | National tables in long form with columns `grp, grp_code, year, sex, age, value` |
| `data/districts/district_codes_229.csv` | 229-district code table with columns `sigungu_cd, key, fbd_region` |
| `data/population/sex_age_population_229x14.csv` | Resident population by district (`t`), year, sex and age bands `0-4, 5-9, 10-14, 15-19, 20-24, …, 80-84, 85+` |
| `data/legacy/reference_screening.sqlite` | An earlier build of the screening case counts, table `region_year` with columns `fbd_region, year` and the anaemia-flag count column; used only in the cross-check section of step 1, which stops without it |
| `data/covariates/covariates.csv`, `data/covariates/covariates_cell_status.csv` | District-year covariate panel with an `excluded` indicator, and its cell status table; step 2 asserts their SHA-256 prefixes |
| `area_map_229.csv` | District order table with columns `sigungu_cd, area, key, map_region` |
| `graph_593.graph` | INLA adjacency graph of the 229 districts (593 edges); a copy is also expected in `kit/`, because the kit hashes its own files |
| `data/criteria/criteria_versions.csv`, `data/criteria/conv/*_rows.txt` | Version table and text conversions of the National Health Screening implementation standards (step 1b only) |
| `data/map/final.shp` (with its `.dbf`, `.shx`) | 229-district boundary file with a `region` column matching `map_region` (figures only) |

## Pipeline order

Run from the repository root.

1. `python3 scripts/10_outcome_E.py`: cases, denominator and E (sex-age standardised, age-15–19 variant and crude) by district-year, with consistency checks, written to `checks/`.
2. `python3 scripts/15_criteria.py` (optional): documentation check that prints the haemoglobin row and anaemia wording of each version of the screening standards.
3. `python3 scripts/20_panel_vif.py`: full panel (`panel/panel_full_3206.csv`, 3,206 cells of which 3,200 are fitted), VIF tables and cell-status counts in `checks/`.
4. `python3 scripts/30_model_spec.py`: model list (`spec/model_list.csv`), robustness denominators, standardisation values, and nine fitting-kit folders under `runs/`: `K_main` (the main model with all comparison models) and eight single-model folders `S_*` for models whose year range differs from 2011–2024. The `models.csv` and `config.json` in this repository are the versions written to `runs/K_main/`.
5. Fitting kit (`kit/`), once per folder in `runs/` (`<F>` below), with the empty `frozen/` folder already created by step 4:
   - `python3 -I kit/kit_prepare.py runs/<F>` freezes the model list, input signatures and denominators and writes `00_SHA256_prefit.txt`.
   - Add the line `first <SHA-256 of 00_SHA256_prefit.txt>` to `runs/<F>/frozen/allowed.txt`, then `python3 -I kit/kit_drive.py runs/<F> first` fits the first model (the main model).
   - `python3 -I kit/kit_check.py runs/<F> shape`, then `python3 -I kit/kit_check.py runs/<F> freeze <number of hyperparameters>`.
   - Add `all <prefit SHA-256> <SHA-256 of frozen/output_shape.json>` to `allowed.txt`, then `python3 -I kit/kit_drive.py runs/<F> all` fits the remaining models (none are left in the `S_*` folders).
   - `python3 -I kit/kit_check.py runs/<F> complete`, add `summary <SHA-256 of logs/complete.json>` to `allowed.txt`, then `python3 -I kit/kit_summary.py runs/<F>` (writes `runs/<F>/summary/`).
6. `python3 scripts/50_robustness.py`: robustness judgement from the nine summaries (`results/robustness.csv`).
7. `python3 scripts/60_persistence.py`: persistence measures (`results/persistence_*.csv`, `results/window_SIR.csv`, `results/national_rate_and_dispersion_by_year.csv`).
8. `Rscript scripts/40_decompose.R runs/K_main/results/M00_main/model.rds`: variance decomposition of the fitted main model (`results/decomposition_*.csv`, no new fit).
9. `python3 scripts/70_figures.py`: Figures 1–3 (written to `figs/`).

The kit runs one R process per model with INLA threads fixed at `1:1` and `safe=TRUE`. It checks R process count, load and free disk before each model, and uses `/usr/bin/caffeinate` (macOS) while fitting.

## Software

R 4.6.0 with R-INLA 25.10.19, Matrix 1.7.5, jsonlite 2.0.0 and digest 0.6.39. Python 3.9.6 with pandas 2.3.3, numpy 2.0.2, scipy 1.13.1, matplotlib 3.9.4 and geopandas 1.0.1, plus Pillow. Other INLA versions may change posterior summaries and WAIC slightly.

## Reproducibility

Steps 1, 3 and 4 of this public code were re-run against the original input files and reproduced the outcome/E table, the full panel and the kit panels, adjacency and area tables byte for byte; the model lists (`models.csv`) match the earlier ones except for the English role labels. Steps 6–9 were re-run on the original fitted summaries and model object and reproduced the robustness, persistence and decomposition tables and the figure data byte for byte. The models were not refitted from this repository in a clean folder. Several inputs (district code table, population table, covariate panel and the cross-check files) are derived tables built from public sources by separate code that is not part of this repository, and step 1 stops at its cross-check section without the reference database. Full reproduction therefore needs the public source tables prepared and placed as described above.

## Non-ASCII identifiers

Comments, messages and labels are in English. A number of Korean string literals are kept because they are values in the source tables that the code matches on:

- KOSIS row labels: `합계` (total), `남자` (male), `여자` (female), `계`, `전국`, `소계` (totals), the item name `수검인원` (examinees), age labels `19세이하`, `85세이상` and the suffix `세` (years).
- Region names matched in the source tables or the code table: province abbreviations and names, city names whose wards are summed (for example `수원시`, `창원시`), former-name mappings (for example `여주군`, `청원군`, `연기군`), `세종`, and district keys such as `세종시|세종시`, `충청북도|청주시`, `충청남도|공주시`, `경상남도|창원시`, `제주도|제주시`, `제주도|서귀포시`, `경기도|부천시`, `대구시|군위군`.
- Source-table values: `시군구` (district), `일반구` (non-autonomous ward), `청원`, `시도 모름` (unlinked province); cell-status flags `관측` (observed), `합` (summed) and `보간` (interpolated); the reference-database column `chk__질환의심_빈혈증`; the criteria-table column `적용검진연도` (applied screening year) and the dates `시행일`, `발령일`.
- Screening-standard text patterns: `혈색소` (haemoglobin) and `빈혈` (anaemia).

Each occurrence is listed in `hangul_identifiers.txt` as `file:line:string`.
