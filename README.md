# Data and code: eGFR < 30 mL/min/1.73 m² among health-checkup examinees in 335 secondary medical areas of Japan, FY2018–2023

This repository contains the area-level analysis dataset, the R code and the result tables of the main analysis, the sensitivity analyses and the supplementary models of the associated article (submitted to *The Lancet Regional Health – Western Pacific*; the reference will be added after publication). With it, every table and figure of the article that comes from a model can be regenerated from the shared dataset.

* **Design:** ecological study of 335 secondary medical areas × six fiscal years (FY2018–FY2023; 2,010 area-years).
* **Outcome:** number of specific-health-checkup examinees with eGFR < 30 mL/min/1.73 m² (229,838 examinees in total), by area and fiscal year.
* **Expected counts (offset):** indirect standardisation by sex × 5-year age class (40–74 years) × fiscal year among examinees with an eGFR value, using each area's published age cells (section 6.2).
* **Models:** Poisson regression with a BYM2 spatial term, an RW1 time term and a Type I space–time interaction, fitted with R-INLA. `C4` = main model with 14 standardised area-level covariates; `C4i` = `C4` + the product of bridging social capital and the number of public health nurses.
* **Clinical covariate for proteinuria:** proportion of examinees with urine protein **2+ or higher** (`urine_protein_ge2plus_rate_pct`).
* **Data:** published aggregate statistics only (NDB Open Data, e-Stat, National Land Numerical Information). No individual-level data are included.

Contents: [1 Repository layout](#1-repository-layout) · [2 Tables and figures of the article](#2-tables-and-figures-of-the-article) · [3 Requirements](#3-requirements) · [4 How to run](#4-how-to-run) · [5 Comparing a new run with the reference outputs](#5-comparing-a-new-run-with-the-reference-outputs) · [6 Analysis dataset](#6-analysis-dataset) · [7 Notes on specific data points](#7-notes-on-specific-data-points) · [8 Data sources, licences and terms of use](#8-data-sources-licences-and-terms-of-use) · [9 Citation and contact](#9-citation-and-contact) · [日本語の要約](#日本語の要約)

## 1. Repository layout

```
README.md                  this file
LICENSE                    MIT licence (code)
LICENSE-DATA.md            CC BY 4.0 (derived data, result tables, documentation) and the terms of the original sources
CITATION.cff               how to cite this repository
MANIFEST_SHA256.csv        SHA-256 of every other file (checked by verification/verify_package.py)
data/
  data_dictionary.csv      definition, unit, use in the models and source of every column of the analysis dataset and of the model covariates
  final_input/             analysis dataset (2,010 rows × 135 columns), CSV一覧.csv (its SHA-256 lock), final_audit/ (preprocessing checks read by the kits)
  panel_inputs/            social-capital, deprivation and medical-resource panels merged into the model input
  geo/                     polygons of the 335 secondary medical areas (GeoJSON)
  raw_ndb_open_data/       list of the 78 published NDB Open Data Excel tables used to build the dataset (with SHA-256); the Excel files are not included
  table1_inputs/           auxiliary area-level tables read by the Table 1 script
code/
  main_analysis/           models C4 / C4i, Figures 2–3, appendix Figure S1, Table 2, appendix Tables S2 and S5, post-hoc squared-term check
  figure1/                 Figure 1 (relative risk and exceedance probability with the national average as reference)
  sensitivity_S2_S3/       appendix Tables S3 (prior distributions) and S4 (outcome of four areas set to missing)
  extra_models/            appendix Table S6 (unadjusted models and models without the clinical covariates)
  table1/                  Table 1 (characteristics of the areas and examinees)
reference_outputs/         result tables of the authors' runs (the source of the numbers in the article)
  main_analysis_run/       coefficient tables, model input, Word tables, posterior draws and draw-based values, figure PDFs (English)
  figure1/                 Figure 1: area-level values (`01_全国平均基準_335圏.csv`), summary, `Fig1_en.pdf`, legend
  sensitivity_S2_S3_run/   appendix Tables S3 and S4
  extra_models_run/        appendix Table S6
  table1/                  Table 1
verification/
  verify_package.py        checks MANIFEST_SHA256.csv and the SHA-256 lock of the dataset (Python standard library only)
  reproduce_draw_based_values.R   recomputes the draw-based values of the article from the shipped posterior draws (base R only)
```

The main and sensitivity kits contain `00_run.R` (entry point), `config.R`, `launch.ps1` (Windows launcher), `R/` (kit scripts), `engine/` (statistical engine; its files are SHA-256-locked in `engine_changes.json`) and `_compat_root/` (a placeholder folder, holding only a short README, that the figure scripts expect as a default location). The extra-model kit (`00_run_extra.R`, `run_extra.ps1`, `R/`) uses the engine and settings of `code/main_analysis`; the Table 1 kit is a single script.

Not included: the R-INLA model objects (`.rds`), logs, PNG figures, Japanese-language figure files, the Excel source tables, and the preprocessing code that built the analysis dataset from the Excel tables (the steps are described in section 6).

Many file names, column names and console messages are in Japanese (UTF-8). Frequently used terms: **eGFR30 / A30** = the outcome eGFR < 30 with the denominator "examinees with an eGFR value"; **6時点** = six fiscal years; **02_one_agefloor** = the suppressed-cell rule "1-fill + published age floor" (section 6.1); **全係数_ロング** = all coefficients (long format); **主分析** = main analysis; **感度分析** = sensitivity analysis; **追加モデル** = additional models; **表 / 図** = table / figure; **RERI** = relative excess risk due to interaction; **2乗項** = squared terms; **符号反転点** = sign-reversal point; **同時効果** = joint effect.

## 2. Tables and figures of the article

Some code and file names keep the numbering of an earlier draft; this table gives the correspondence.

| Article | Produced by | Reference output |
|---|---|---|
| Table 1 | `code/table1/table1_baseline.R` | `reference_outputs/table1/` (`Table1_表示値_*.csv` = displayed values, `Table1_数値_*.csv` = numbers) |
| Table 2 | main kit, step 01 (estimates) and step 08 (Word table) | `main_analysis_run/02_one_agefloor/03_outputs/01_全係数_ロング_eGFR30.csv` (round the log-scale columns), `Tables/` |
| Figure 1 | `code/figure1/` (section 4, step 5) | `reference_outputs/figure1/` (`01_全国平均基準_335圏.csv`: columns `全国_*` = national-average reference used in the article; `Fig1_en.pdf`) |
| Figure 2 | main kit, step 03 | `03_outputs/Fig2_A30/` |
| Figure 3 | main kit, steps 04, 06, 10 and 05 | `03_outputs/Fig3_A30/`, `03_outputs/単純傾斜CrI/11_*`, `14_符号反転点_eGFR30.csv` |
| Appendix Table S2 (WAIC of five covariate-free space–time structures) | main kit, step 02 (saved); step 09 prints the formatted table | `03_outputs/Fig1_A30/00_WAIC構造比較_共変量なし_eGFR30_A30.csv` |

**Figure 1 and step 02.** Step 02 of the main kit maps the area effect exp(u_i) relative to the *average area* (the sum-to-zero constraint of the BYM2 term) and writes it to `03_outputs/Fig1_A30/01_超過確率_RR中央値_eGFR30_A30.csv` (199 / 37 / 99 areas above / undetermined / below). The article uses the *national average* as reference: `code/figure1/01_national_reference_exceedance.R` re-fits the same covariate-free model (S4: BYM2 + RW1 + Type I interaction) and obtains exp(α + u_i) with INLA linear combinations; because the expected counts are internally standardised (Σ E = Σ y in every year), α + u_i = 0 is the national average. This gives 103 / 56 / 176 areas with P(RR > 1) > 0·8 / 0·2–0·8 / < 0·2 and a median relative risk of 0·96 (IQR 0·79–1·06, range 0·23–1·71). The script stops unless it reproduces the step-02 classification of the same run. The shipped values were computed on the authors' PC from a main-analysis run with identical outcome counts and expected counts (S4 uses no covariates); re-running the script on `reference_outputs/main_analysis_run` reproduced every area's class, with differences of at most 0·0004 in the probabilities and relative risks.
| Appendix Table S3 (prior distributions) | sensitivity kit, part `S2` | `sensitivity_S2_S3_run/results/S2_*`, `表S2_S3_*.docx` |
| Appendix Table S4 (outcome of four areas of one prefecture set to missing) | sensitivity kit, part `S3` | `sensitivity_S2_S3_run/results/S3_*`, `表S2_S3_*.docx` |
| Appendix Table S5, upper block (joint rate ratios) and Figure S1 | main kit, step 06 (`Fig4` in the names) and step 08 (`Table 3` in the Word tables) | `03_outputs/単純傾斜CrI/22_*`, `23_*`, `03_outputs/Fig4_A30/` |
| Appendix Table S5, lower block (RERI) | main kit, step 11 | `03_outputs/RERI/` |
| Appendix Table S6 | extra-model kit | `extra_models_run/fit/03_outputs/02_全係数_ロング.csv` (round the log-scale columns), `01_*`–`03_*` |
| Post-hoc check with squared terms (supplementary methods) | main kit, step 12 | `03_outputs/2乗項/` |
| Descriptive spatial diagnostics (SMR, overdispersion, Moran's I) | main kit, step 07 | `03_outputs/RQ1補助診断_A30/` |

Rate ratios in the article are rounded half-up from the log-scale columns (`mean`, `q025`, `q975`), not from the rounded rate-ratio columns. Rate ratios per 1 SD of each covariate are reported with 95% credible intervals (CrI); no hypothesis tests are performed.

## 3. Requirements

* R ≥ 4.3 with the packages `INLA`, `sf`, `spdep`, `dplyr`, `ggplot2`, `patchwork`, `MASS`, `officer`, `flextable` (and `digest` if R < 4.5). R-INLA is installed with
  `install.packages("INLA", repos = c(getOption("repos"), INLA = "https://inla.r-inla-download.org/R/stable"), dep = TRUE)`; `dep = TRUE` also installs the package `sn`, which `inla.posterior.sample()` needs (step 06).
* Environment of the reference outputs: R 4.6.0, INLA 25.10.19, sf 1.1.1, spdep 1.4.2, ggplot2 4.0.3, officer 0.7.6, flextable 0.10.0 on Windows 11 (Japanese locale, UTF-8).
* Run R in a UTF-8 locale. On Windows, `launch.ps1` sets one. If the path of the user's temporary folder (`TEMP`/`TMP`) contains non-ASCII characters, set `TMP` and `TEMP` to an ASCII-only folder such as `C:\Rtemp` before starting R.
* Python 3 (standard library only) for `verification/verify_package.py`.
* Disk: a full run of the main kit writes about 75 MB to `code/main_analysis/runs/`, the sensitivity kit about 150 MB.
* Git users on Windows: `.gitattributes` keeps all files byte-identical (no line-ending conversion), which the SHA-256 checks require.

## 4. How to run

Run the commands from the repository root. Every call creates a new folder `runs/<timestamp>/` (or `checks/<timestamp>/`) inside the kit and never overwrites earlier results. **Use the outputs of a run only if its `STATUS.txt` starts with `COMPLETED`.** Run each kit from a fresh R process (`Rscript --vanilla`, or `launch.ps1` / `run_extra.ps1` on Windows), not from an interactive RStudio session: the kits stop if environment variables of another analysis are left over.

```
# 0. integrity of the repository and the draw-based values of the article (seconds; no model is fitted)
python  verification/verify_package.py
Rscript --vanilla verification/reproduce_draw_based_values.R

# 1. main analysis (models C4 and C4i)
Rscript --vanilla code/main_analysis/00_run.R --check                       # validates inputs, code and design matrices (no inference)
Rscript --vanilla code/main_analysis/00_run.R --fit --figures --posthoc     # estimation (step 01), figures and tables (steps 02-11), squared-term check (step 12)

# 2. sensitivity analyses (appendix Tables S3 and S4); compared with reference_outputs/main_analysis_run by default
Rscript --vanilla code/sensitivity_S2_S3/00_run.R --check
Rscript --vanilla code/sensitivity_S2_S3/00_run.R --fit                     # options: --only=S2 | --only=S3, --no-p0, --resume=<folder under runs/>

# 3. extra models (appendix Table S6); needs a COMPLETED run of step 1 in code/main_analysis/runs/
Rscript --vanilla code/extra_models/00_run_extra.R --check-only
Rscript --vanilla code/extra_models/00_run_extra.R                          # option: --ref=<folder under code/main_analysis/runs/>

# 4. Table 1; needs a COMPLETED run of step 1
Rscript --vanilla code/table1/table1_baseline.R code/main_analysis/runs/<timestamp> code/table1/outputs

# 5. Figure 1 (national-average reference); default input reference_outputs/main_analysis_run, or give your own run (about 1 minute)
Rscript --vanilla code/figure1/01_national_reference_exceedance.R [code/main_analysis/runs/<timestamp>] [code/figure1/outputs]
Rscript --vanilla code/figure1/02_draw_figure1.R [code/figure1/outputs]      # writes code/figure1/outputs/figure1/Fig1_en.pdf, Fig1_ja.pdf and the legends
```

On Windows the same can be started with `.\launch.ps1 -Mode check` / `.\launch.ps1 -Mode fit -Figures -Posthoc` in `code/main_analysis`, `.\launch.ps1 -Mode check|fit [-Only S2|S3]` in `code/sensitivity_S2_S3`, and `.\run_extra.ps1 [-CheckOnly]` in `code/extra_models` (if PowerShell refuses to run scripts: `powershell -NoProfile -ExecutionPolicy Bypass -File .\launch.ps1 -Mode check`).

Run times on the authors' PC: main kit 25–45 minutes with figures and the post-hoc step; sensitivity kit about 75 minutes (12 model fits); extra-model kit about 60 minutes (22 model fits); Table 1 about 1 minute. To compare the sensitivity kit with your own main run instead of the shipped one, set the environment variable `RQ_REF_RUN_DIR=<path to code/main_analysis/runs/<timestamp>>`.

Safeguards built into the kits: the SHA-256 of the analysis dataset is locked in `data/final_input/CSV一覧.csv`; input, code and engine files are hashed at the start and re-checked before every step; every step runs in a fresh R process; the design matrices, the offsets (Σ y = Σ E in every year) and the ranks are checked before any model is fitted; after fitting, `mode.status`, the names of the fixed effects and the data stored in the fit are checked.

## 5. Comparing a new run with the reference outputs

R-INLA results depend slightly on the platform and the version, so a new run does not reproduce every digit. Compare the tables of `code/main_analysis/runs/<timestamp>/02_one_agefloor/03_outputs/` with `reference_outputs/main_analysis_run/02_one_agefloor/03_outputs/`.

| Quantity | Expected agreement |
|---|---|
| Model input (`audit/model_ready_panel.csv`) | identical values (line endings can differ between Windows and Linux) |
| Fixed effects of C4 and C4i (log scale) | absolute difference of about 0.002 or less |
| Whether a 95% CrI excludes rate ratio 1 | identical, except for interval ends that lie within about 0.002 of 0 on the log scale |
| Diagnostics that do not use R-INLA (SMR, overdispersion test, Moran's I, LISA, Getis-Ord G*), VIF and correlations | identical up to rounding |
| Hyperparameters | relative difference up to about 20% (the precision of the RW1 time term is weakly identified) |
| WAIC | difference of about 1 |
| Values computed from posterior draws (sign-reversal point, joint rate ratios, RERI) | small differences, because a new run draws from its own fit |

The values of the article that come from posterior draws (sign-reversal point of Figure 3, appendix Table S5 and Figure S1) were computed from 4,000 joint posterior draws of the three coefficients of C4i (public health nurses, bridging social capital and their product; `inla.posterior.sample`, seed 20260816, step 06 of the authors' run). Because these draws are not exactly repeatable, they are shipped (`03_outputs/単純傾斜CrI/_事後抽出_C4i_seed20260816.csv`), and `verification/reproduce_draw_based_values.R` recomputes the article's values from them and prints `ALL PASSED` when they agree with the shipped tables. The RERI uses as reference the combination with the lowest rate (both variables at +1 SD).

The 95% CrIs of the fixed effects come from `int.strategy = "eb"`, so the posterior median equals the mean. Figure 1 re-fits covariate-free models, so the area-level relative risks can move in the last digits between runs.

## 6. Analysis dataset

`data/final_input/NDB統一補完_BYM2期待数付_閾値追加.csv` has one row per area and fiscal year (2,010 rows) and 135 columns; every column is defined in `data/data_dictionary.csv`. It was built from the 78 published Excel tables listed in `data/raw_ndb_open_data/source_manifest.csv` (official pages and SHA-256 as published). The preprocessing code is not part of this repository; its rules are given below.

### 6.1 Suppressed cells: "1-fill + published age floor"

The NDB Open Data give, for each area, fiscal year, sex and published tier of a test, the numbers of examinees in seven 5-year age classes (40–74 years) and their subtotal; cells with 1–9 persons are suppressed (0 is not suppressed), and some larger cells are suppressed to prevent back-calculation. Each subtotal was set as follows:

1. a published subtotal is used as published;
2. a suppressed subtotal with at least one suppressed age cell is set to `max(1, sum of its published age cells)`;
3. a suppressed subtotal whose seven age cells are all published is set to their exact sum.

The rule is applied in the same way to every tier of the numerator and the denominator of the outcome and of the five clinical covariates; counts are summed over tiers by sex and then over both sexes, and the rate is 100 × numerator / denominator. The dataset records, per area-year, how many subtotals were suppressed and how many of them were set to the sum of the published age cells.

| Prefix | Numerator | Denominator | Suppressed subtotals (numerator / denominator) | of which set to the published age floor |
|---|---|---|---:|---:|
| `eGFR_lt30` | eGFR < 30 mL/min/1.73 m² | examinees with an eGFR value | 940 / 1,084 | 28 / 45 |
| `BMI_ge25` | BMI ≥ 25 kg/m² | examinees with a BMI value | 243 / 243 | 13 / 13 |
| `SBP_ge140` | systolic blood pressure ≥ 140 mmHg | examinees with a value | 12 / 12 | 0 / 0 |
| `urine_protein_ge2plus` | urine protein 2+ or 3+ | examinees with a urine-protein result | 690 / 690 | 22 / 22 |
| `anemia` | haemoglobin ≤ 13.0 g/dL (men), ≤ 12.0 g/dL (women) | examinees with a haemoglobin value | 18 / 18 | 3 / 3 |
| `HbA1c_ge8` | HbA1c ≥ 8.0% | examinees with an HbA1c value | 397 / 397 | 24 / 24 |

Counts are summed over the 2,010 area-years. The columns `urine_protein_ge1plus_*` and `HbA1c_ge6.5_*` are built in the same way but are not used in the article (the urine-protein ≥1+ columns are used only for consistency checks).

### 6.2 Expected counts

For fiscal year t, sex s and 5-year age class a, the national reference rate p[t,s,a] is the national number of examinees with eGFR < 30 divided by the national number of examinees with an eGFR value. The expected count of area i is E[i,t] = Σ over s, a of (examinees with an eGFR value in area i, sex s, age class a) × p[t,s,a]. The age-specific numbers of each area are the area's published age cells; only the suppressed age cells receive "subtotal − sum of the published age cells", allocated with the age composition of the same prefecture, year, sex and eGFR tier. The reference rates are recomputed each year, so Σ E = Σ y in every year. Only the expected counts of eGFR < 30 (`eGFR_lt30_expected_n` = `offset`) are used; the expected-count columns of the other indicators come from an earlier method and are not used.

### 6.3 Health-checkup participation rate

`特定健診受診率` = 100 × `kenshin_participants_total_n` / `kenshin_population_40_74_n`: participants are the answers "yes" plus "no" to questionnaire item Q01 by sex (no subtotal suppressed), and the denominator is the 2020-census population aged 40–74 years (the same in all years).

### 6.4 Model input

`code/main_analysis/R/prepare.R` builds the model panel: the outcome, the expected counts, the participation rate and the five clinical covariates are taken from the analysis dataset; deprivation (JADI), social capital (bonding, bridging, linking) come from `data/panel_inputs/spatiotemporal_bym2_data_6時点_A30_1埋め版.csv` and the medical resources from `medical_access_raw_panel_6時点.csv`. The legacy columns `y`, `offset`, the participation rate and the clinical rates of that older panel are overwritten. Covariates are standardised over the 2,010 area-years (sample SD). The exact model input of the authors' run is `reference_outputs/main_analysis_run/02_one_agefloor/audit/model_ready_panel.csv`. The area code is written without the leading zero in the dataset (e.g. `101`) and with four digits in the GeoJSON and the medical-resource panels (e.g. `0101`); join on the integer value.

The 14 covariates of C4: participation rate, JADI rank, bonding, bridging and linking social capital, nephrologists, general hospitals, clinics and public health nurses (per 10,000 population), and the proportions with HbA1c ≥ 8.0%, systolic blood pressure ≥ 140 mmHg, urine protein ≥ 2+, BMI ≥ 25 kg/m² and anaemia. Definitions, time resolution and sources are given in `data/data_dictionary.csv` and in appendix Table S1 of the article.

## 7. Notes on specific data points

* **Four areas of one prefecture (area codes 1901–1904):** the number of examinees with eGFR < 30 rises sharply from FY2020 to FY2021 and falls again in FY2022 (flag `eGFR_lt30_source_quality_flag` in FY2021 and FY2022). Appendix Table S4 re-estimates the models with the outcome of these four areas set to missing in all six years.
* **Area code 707, FY2020:** the published proportions with HbA1c ≥ 8.0% and anaemia deviate strongly from the adjacent years, while the number of examinees does not. They were judged to be errors of the published table and replaced by the mean of the sex-specific rates of FY2019 and FY2021, applied to the FY2020 denominator (columns `*_time_interpolated` = True; values before the replacement in `*_before_time_interpolation_*`). The outcome and its expected counts are not affected.
* **Area code 4701, FY2019 and FY2020:** the published urine-protein values are used as published (flag `*_user_accepted_published_values`).

## 8. Data sources, licences and terms of use

| Data | Source | Terms |
|---|---|---|
| Health-checkup aggregates (eGFR, BMI, HbA1c, systolic blood pressure, urine protein, haemoglobin; questionnaire item Q01), FY2018–2023 | Ministry of Health, Labour and Welfare, NDB Open Data (6th–11th editions), https://www.mhlw.go.jp/stf/seisakunitsuite/bunya/0000177182.html | Public Data License 1.0 (compatible with CC BY 4.0); attribution required |
| Population (2015 and 2020 census), physicians, hospitals and clinics, public health nurses, and the statistics used for the social-capital and deprivation indices | e-Stat, https://www.e-stat.go.jp/ | Government Standard Terms of Use 2.0 / Public Data License 1.0 |
| Municipality statistics used for some social-capital indicators | National Statistics Center, SSDSE-A, https://www.nstac.go.jp/use/literacy/ssdse/ | credit "SSDSE-A" |
| Polygons of the secondary medical areas | MLIT National Land Numerical Information A38 (v2.0, FY2020), https://nlftp.mlit.go.jp/ksj/gml/datalist/KsjTmplt-A38-v2_0.html | Public Data License 1.0; the processed file is not a government product |
| Social-capital indices | computed by the authors from public statistics following Fraser T. *Int J Disaster Risk Reduct* 2021;52:101965 | — |
| Japanese areal deprivation index (JADI) | computed by the authors from census tables following Nakaya T, et al. *PLoS ONE* 2014;9:e97802 | — |

* **Code:** MIT licence (`LICENSE`).
* **Derived data, result tables and documentation:** CC BY 4.0 (`LICENSE-DATA.md`). The terms of the original sources continue to apply to the published figures they contain; please cite the original sources as well.

## 9. Citation and contact

Please cite the associated article (reference to be added after publication) and this repository (`CITATION.cff`), and the data sources in section 8. Questions: the corresponding author named in the article.

Parts of the analysis code were written with the assistance of Claude (Anthropic); the authors reviewed and ran all code and checked the aggregated input data against the published values.

---

## 日本語の要約

**内容:** 全国335二次医療圏 × 2018〜2023年度（2,010地域年）の特定健診受診者における eGFR 30 mL/min/1.73 m² 未満の人数を、BYM2（空間）＋RW1（年度）＋Type I 時空間交互作用のポアソンモデル（R-INLA）で解析した、関連論文の主分析（モデル C4、橋渡し型ソーシャルキャピタル×行政保健師数の交互作用を加えた C4i）・感度分析・補足モデルのデータ、Rコード、結果表一式です。共変量の尿蛋白は「2+以上割合」、期待数は各医療圏で公表された性・5歳年齢階級別の人数による間接標準化です。データはすべて公表済みの集計統計で、個票は含みません。

**論文の図表との対応（第2節）:** 表1は `code/table1`、図1は `code/figure1`（全国平均を基準にした相対リスクと超過確率。主分析のステップ02の地図は「平均的な1圏」が基準の旧版で、論文の図1ではありません）、表2・図2〜3・付録の表S2・表S5・図S1と2乗項の確認は `code/main_analysis`、付録の表S3（事前分布）・表S4（1県4医療圏のアウトカムを欠測）は `code/sensitivity_S2_S3`（コード内の名前は S2・S3）、付録の表S6は `code/extra_models` で作られます。論文の数値は `reference_outputs/` の結果表（対数スケールの列から四捨五入）に対応します。

**使い方（第4節）:** リポジトリの直下で次の順に実行します。
1. `python verification/verify_package.py`（ファイルの完全性の確認）と `Rscript --vanilla verification/reproduce_draw_based_values.R`（同梱の事後抽出から論文の符号反転点・表S5・図S1の値を再計算）
2. `Rscript --vanilla code/main_analysis/00_run.R --check`、続けて `--fit --figures --posthoc`
3. `code/sensitivity_S2_S3/00_run.R`（既定では同梱の参照結果と比較）
4. `code/extra_models/00_run_extra.R`、`code/table1/table1_baseline.R`（2の実行が `COMPLETED` になってから）
5. `code/figure1/01_national_reference_exceedance.R` → `02_draw_figure1.R`（図1。既定では同梱の参照結果を入力にします）

Windows では各キットの `launch.ps1`・`run_extra.ps1` も使えます。結果は実行ごとに `runs/<日時>/` に作られ、`STATUS.txt` が `COMPLETED` で始まるものだけを使ってください。R-INLAは環境によって末尾の桁が動くため、固定効果は対数スケールで0.002程度までの差が出ます（第5節）。

**データ（第6・7節）:** 解析データセットは2,010行×135列で、全列の定義・単位・出典は `data/data_dictionary.csv` にあります。NDBオープンデータの秘匿セル（1〜9人）は、秘匿された中計に max(1, 公表された年齢階級の人数の合計) を割り当てています（年齢階級がすべて公表されていればその合計）。公表Excelから解析データセットを作った前処理のコードは含めていませんが、手順は第6節に記載しています。元のExcel 78本は `data/raw_ndb_open_data/source_manifest.csv` の公式ページから再取得できます。

**ライセンス（第8節）:** コードは MIT、データ・結果表・文書は CC BY 4.0 です（出典の表示を条件に、自由に利用・再配布できます）。元の統計には各公表機関の利用条件が適用されます。
