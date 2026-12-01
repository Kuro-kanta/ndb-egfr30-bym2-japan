# Main analysis kit (eGFR<30, BYM2; models C4 and C4i) for ONE input dataset:
#   02_one_agefloor = preprocessing "②: 1-fill + published age floor"
#   (a suppressed subtotal is set to max(1, sum of the published age cells); exact age sum if all 7 age cells are published).
# All paths used by 00_run.R are resolved from this package and passed explicitly to the engine (A30_PROJ_DIR, SIP_BASE_DIR, ...).
# The engine still contains legacy fallback search lists that use getwd(); they are never reached when the run is started with 00_run.R.
# Expected package layout (relative to the package root, two levels above this folder):
#   data/final_input/NDB統一補完_BYM2期待数付_閾値追加.csv   the 2010 x 135 input (SHA-256 locked in CSV一覧.csv)
#   data/final_input/final_audit/                  preprocessing checks that must be PASS records
#   data/panel_inputs/                             SDOH / social-capital / medical-resource panels
#   data/geo/sma_boundaries.geojson                secondary medical area polygons
RQ_SINGLE_IDS <- c("02_one_agefloor")
RQ_PATTERN_LABELS <- c(`02_one_agefloor` = "②1埋め+公表年齢下限 (1-fill + published age floor)")
RQ_EXPECTED_AGE_REF <- "prefecture_profiles_fukushima2020_HbA1c_anemia_interpolated_2019_2021"
# Clinical covariates whose z-score is re-derived from the dataset (name in model -> CSV rate column).
RQ_CLINICAL_MAP <- c(BMI_ge25_pct = "BMI_ge25_rate_pct", SBP_140_pct = "SBP_ge140_rate_pct",
                     尿蛋白_2plus_pct = "urine_protein_ge2plus_rate_pct",
                     ヘモグロビン_貧血_pct = "anemia_rate_pct", `HbA1c_8.0_pct` = "HbA1c_ge8_rate_pct")
RQ_UPTAKE <- "特定健診受診率"

# ---- 尿蛋白2+以上の主分析一式（2026-11-10）-------------------------------------------------------
# 入力は E1 の111列＋尿蛋白2+以上12列＋HbA1c6.5%以上12列の135列（閾値変更キットの前処理と同じCSV。SHA-256 は CSV一覧.csv）。
# 共変量の尿蛋白は「2+以上割合」で固定。モデル内の変数名も 尿蛋白_2plus_pct(_z) にして、図表のラベルが
# 「尿蛋白2+以上割合」「Proteinuria ≥2+」で出るようにした（engine の3ファイル。engine_changes.json に記録）。
# 1+以上の列（urine_protein_ge1plus_*）は入力の整合性検査にだけ使い、モデルには入らない。
RQ_N_COLUMNS <- 135L
RQ_URINE_RAW <- "urine_protein_ge2plus_rate_pct"
RQ_URINE_MODEL <- "尿蛋白_2plus_pct"
# 環境変数の残留ガード：別の解析キットの設定（Sys.setenv の残り）が入ったまま実行しない。
# このキットの子プロセスに必要な値は 00_run.R が rq_run_child() で毎回明示して渡し、終了時に元へ戻す。
RQ_FOREIGN_ENV <- c("RQ_COV_VARIANT", "RQ_SEX", "RQ_REF_RUN_DIR", "A30_PROJ_DIR", "A30_HBA1C_4CAT_OVERRIDE",
                    "TABLES_OUT_DIR", "RQ12_EXECUTION", "A30_SETUP_PATH")
rq_env_guard <- function(allow = character()) {
  v <- setdiff(RQ_FOREIGN_ENV, allow)
  set <- v[nzchar(Sys.getenv(v, unset = ""))]
  rq_assert(!length(set), paste0("環境変数が残っています（別の解析の設定が残留している可能性）: ", paste(set, collapse = ", "),
                                 "。PowerShell／RStudio を開き直すか、run_all.ps1 から実行してください。"))
  invisible(TRUE)
}

rq_config <- function(package_dir) {
  root <- normalizePath(file.path(package_dir, "..", ".."), winslash = "/", mustWork = TRUE)
  data_root <- file.path(root, "data", "final_input")
  panels <- file.path(root, "data", "panel_inputs")
  # The legacy figure scripts build "<SIP_BASE_DIR>/RQ1,2論文投稿用_eGFR" as a default location.
  # An (empty) placeholder folder of that name is shipped so that this default exists; every real
  # input/output path is passed explicitly through A30_PROJ_DIR.
  compat <- file.path(package_dir, "_compat_root")
  list(
    sip = normalizePath(compat, winslash = "/", mustWork = TRUE),
    package_root = root,
    data_root = data_root,
    csv_index = file.path(data_root, "CSV一覧.csv"),
    # Preprocessing checks of the input dataset (must be PASS records).
    final_audit = file.path(data_root, "final_audit", "検証結果.json"),
    final_csv_check = file.path(data_root, "final_audit", "最終CSV検証.csv"),
    base_panel = file.path(panels, "spatiotemporal_bym2_data_6時点_A30_1埋め版.csv"),
    medical = file.path(panels, "medical_access_raw_panel_6時点.csv"),
    beds = file.path(panels, "bed_function_panel_6時点.csv"),
    geojson = file.path(root, "data", "geo", "sma_boundaries.geojson"),
    # Existing R scripts use as.integer(round(y)); keep this explicit and audited.
    y_policy = "legacy_round_ties_to_even",
    # The legacy HbA1c >5% median+3MAD cap is disabled (see engine_changes.json).
    hba1c_cap = "disabled",
    years = 2018:2023,
    model_ids = c("C4", "C4i"),
    packages = c("INLA", "sf", "spdep", "dplyr", "ggplot2", "patchwork", "MASS", "officer", "flextable")
  )
}

# Reads CSV一覧.csv, verifies it lists exactly the one dataset and that the file exists,
# has the recorded SHA-256, 2010 rows and 111 columns. Returns one row.
rq_datasets <- function(cfg, index_path = cfg$csv_index) {
  idx <- rq_read(index_path)
  need <- c("method", "imputation_id", "relative_path", "sha256", "rows", "columns")
  rq_assert(all(need %in% names(idx)), "CSV一覧.csv lacks required columns")
  rq_assert(identical(sort(idx$method), sort(RQ_SINGLE_IDS)) && !anyDuplicated(idx$method),
            "CSV一覧.csv does not list exactly the dataset 02_one_agefloor")
  idx <- idx[match(RQ_SINGLE_IDS, idx$method), , drop = FALSE]
  idx$id <- idx$method
  idx$kind <- "single"
  idx$imputation_id <- as.integer(idx$imputation_id)
  rq_assert(all(idx$imputation_id == 0L), "Unexpected imputation ids in CSV一覧.csv")
  idx$path <- file.path(cfg$data_root, idx$relative_path)
  rq_assert(all(file.exists(idx$path)), paste("Missing dataset:", paste(idx$path[!file.exists(idx$path)], collapse = "; ")))
  rq_assert(all(idx$rows == 2010L) && all(idx$columns == RQ_N_COLUMNS), paste("CSV一覧.csv rows/columns differ from 2010 x", RQ_N_COLUMNS))
  actual <- rq_sha256(idx$path)
  rq_assert(identical(actual, tolower(as.character(idx$sha256))),
            paste("SHA-256 differs from CSV一覧.csv:", paste(idx$id[actual != tolower(idx$sha256)], collapse = ", ")))
  idx[, c("id", "kind", "imputation_id", "path", "sha256")]
}
