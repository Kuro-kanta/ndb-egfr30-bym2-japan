# Sensitivity-analysis kit (Table S2: prior distributions / Table S3: exclusion of the four Yamanashi areas)
# for the dataset 02_one_agefloor (preprocessing ②: 1-fill + published age floor).
# The reference is a COMPLETED run of the main-analysis kit (code/main_analysis). By default it is the shipped
# reference_outputs/main_analysis_run; to compare against your own run set the environment variable
# RQ_REF_RUN_DIR to that run folder (e.g. code/main_analysis/runs/<timestamp>). This kit never modifies the reference.
# All settings are collected in this file (no numbers are hard-coded in the estimation code).

RQ_DATASET_ID <- "02_one_agefloor"          # 1-fill + published age floor (suppressed denominator cells = 1)
RQ_REF_RUN    <- if (nzchar(Sys.getenv("RQ_REF_RUN_DIR"))) basename(normalizePath(Sys.getenv("RQ_REF_RUN_DIR"), winslash = "/", mustWork = FALSE)) else "main_analysis_run"   # label of the reference run
RQ_MODELS     <- c("C4", "C4i")
RQ_YAM_CODES  <- c("1901", "1902", "1903", "1904")   # 山梨県 中北・峡東・峡南・富士東部
RQ_YAM_EXPECT_ROWS <- 24L                            # 4圏 x 6年
RQ_P0_FAIL_LOG  <- 0.005   # P0再推定と主分析の係数(対数)差がこれを超えたら停止（配線ミスの検出）
RQ_P0_WARN_LOG  <- 0.002   # これを超えたら警告（推定の揺らぎは通常 0.0013 以下）

RQ_EXPECTED_AGE_REF <- "prefecture_profiles_fukushima2020_HbA1c_anemia_interpolated_2019_2021"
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

# ---- 事前分布セット（原稿 方法「感度分析」・表S2 の定義）-------------------------------
# bym2 : BYM2 の精度(prec)と混合パラメータ(phi)。phi は全設定で pc(0.5, 0.5) に固定
#        （INLA は phi に PC 事前分布しか受け付けない）。
# prec : RW1（時間）と iid（時空間 Type I）の精度。
# fixed: 共変量係数の事前分布。NULL は INLA 既定（切片は常に既定のまま）。
RQ_PHI_PC <- list(prior = "pc", param = c(0.5, 0.5))
RQ_PRIOR_SETS <- list(
  P0 = list(label_ja = "P0（主分析）: 全分散成分 pc.prec(1, 0.01)",
            label_en = "P0 (main): PC prior P(sigma > 1) = 0.01 on all variance components",
            bym2 = list(prec = list(prior = "pc.prec", param = c(1, 0.01)), phi = RQ_PHI_PC),
            prec = list(prec = list(prior = "pc.prec", param = c(1, 0.01))), fixed = NULL),
  P1 = list(label_ja = "P1: 弱いPC事前分布 pc.prec(1, 0.5)",
            label_en = "P1: weaker PC prior P(sigma > 1) = 0.5",
            bym2 = list(prec = list(prior = "pc.prec", param = c(1, 0.5)), phi = RQ_PHI_PC),
            prec = list(prec = list(prior = "pc.prec", param = c(1, 0.5))), fixed = NULL),
  P2 = list(label_ja = "P2: 強いPC事前分布 pc.prec(0.5, 0.01)",
            label_en = "P2: stronger PC prior P(sigma > 0.5) = 0.01",
            bym2 = list(prec = list(prior = "pc.prec", param = c(0.5, 0.01)), phi = RQ_PHI_PC),
            prec = list(prec = list(prior = "pc.prec", param = c(0.5, 0.01))), fixed = NULL),
  P3 = list(label_ja = "P3: 精度に対数ガンマ loggamma(1, 5e-5)",
            label_en = "P3: log-gamma(1, 5e-5) on the precisions",
            bym2 = list(prec = list(prior = "loggamma", param = c(1, 5e-5)), phi = RQ_PHI_PC),
            prec = list(prec = list(prior = "loggamma", param = c(1, 5e-5))), fixed = NULL),
  P4 = list(label_ja = "P4: 標準化共変量の係数に N(0, 1)",
            label_en = "P4: N(0, 1) on the standardised covariate coefficients",
            bym2 = list(prec = list(prior = "pc.prec", param = c(1, 0.01)), phi = RQ_PHI_PC),
            prec = list(prec = list(prior = "pc.prec", param = c(1, 0.01))),
            fixed = list(mean = 0, prec = 1))
)
RQ_PRIOR_IDS <- names(RQ_PRIOR_SETS)

# 事前分布設定の指紋（meta に残し、集計で P0〜P4 が意図どおりかを確認する）
rq_prior_fingerprint <- function(ps) paste(deparse(ps$bym2), deparse(ps$prec), deparse(ps$fixed), collapse = " | ")

rq_config <- function(package_dir) {
  root <- normalizePath(file.path(package_dir, "..", ".."), winslash = "/", mustWork = TRUE)
  data_root <- file.path(root, "data", "final_input")
  panels <- file.path(root, "data", "panel_inputs")
  ref_env <- Sys.getenv("RQ_REF_RUN_DIR", unset = "")
  ref_run <- if (nzchar(ref_env)) normalizePath(ref_env, winslash = "/", mustWork = TRUE) else
    file.path(root, "reference_outputs", "main_analysis_run")
  # The legacy figure scripts of the engine build "<SIP_BASE_DIR>/RQ1,2論文投稿用_eGFR" as a default location.
  # An empty placeholder folder of that name is shipped in _compat_root so that this default exists.
  compat <- file.path(package_dir, "_compat_root")
  list(
    sip = normalizePath(compat, winslash = "/", mustWork = TRUE),
    package_root = root, data_root = data_root, dataset_id = RQ_DATASET_ID,
    csv_index = file.path(data_root, "CSV一覧.csv"),
    final_audit = file.path(data_root, "final_audit", "検証結果.json"),
    final_csv_check = file.path(data_root, "final_audit", "最終CSV検証.csv"),
    base_panel = file.path(panels, "spatiotemporal_bym2_data_6時点_A30_1埋め版.csv"),
    medical = file.path(panels, "medical_access_raw_panel_6時点.csv"),
    beds = file.path(panels, "bed_function_panel_6時点.csv"),
    geojson = file.path(root, "data", "geo", "sma_boundaries.geojson"),
    ref_run = ref_run,
    ref_dir = file.path(ref_run, RQ_DATASET_ID),
    y_policy = "legacy_round_ties_to_even",
    hba1c_cap = "disabled",
    years = 2018:2023,
    model_ids = RQ_MODELS,
    packages = c("INLA", "sf", "spdep", "dplyr", "officer", "flextable")
  )
}

# 主分析の本実行（基準）の検査。完了済みであること・必要ファイルがあることを確認して返す。
rq_reference <- function(cfg) {
  rq_assert(dir.exists(cfg$ref_run), paste("Reference run folder not found:", cfg$ref_run))
  st <- readLines(file.path(cfg$ref_run, "STATUS.txt"), warn = FALSE, encoding = "UTF-8")
  rq_assert(length(st) >= 1L && grepl("^COMPLETED", sub("^﻿", "", st[1])),
            paste("Reference run is not COMPLETED:", st[1]))
  f <- list(coef = file.path(cfg$ref_dir, "03_outputs", "01_全係数_ロング_eGFR30.csv"),
            ready = file.path(cfg$ref_dir, "audit", "model_ready_panel.csv"),
            panel = file.path(cfg$ref_dir, "01_data", "spatiotemporal_bym2_data_6時点_A30.csv"),
            hba = file.path(cfg$ref_dir, "01_data", "HbA1c_8.0以上_割合_6時点.csv"))
  rq_assert(all(file.exists(unlist(f))), paste("Reference run lacks:", paste(unlist(f)[!file.exists(unlist(f))], collapse = "; ")))
  # 参照は、このキット（kit_合算）の主分析で、尿蛋白2+以上を使った実行に限る（E1の1+以上版などを参照させない）
  # Repository version (2026-11-30): the shipped reference run reference_outputs/main_analysis_run is the default;
  # a run given with RQ_REF_RUN_DIR must be a run of this repository's main analysis (code/main_analysis/runs/<timestamp>).
  shipped <- normalizePath(file.path(cfg$package_root, "reference_outputs", "main_analysis_run"), winslash = "/", mustWork = FALSE)
  if (!identical(normalizePath(cfg$ref_run, winslash = "/", mustWork = TRUE), shipped)) {
    own_runs <- normalizePath(file.path(cfg$package_root, "code", "main_analysis", "runs"), winslash = "/", mustWork = FALSE)
    rq_assert(identical(normalizePath(dirname(cfg$ref_run), winslash = "/"), own_runs),
              paste("RQ_REF_RUN_DIR must be a run of this repository's main analysis:", own_runs))
  }
  rs <- rq_read(file.path(cfg$ref_run, "run_settings.csv"))
  rq_assert("urine_column" %in% names(rs) && identical(as.character(rs$urine_column), RQ_URINE_RAW),
            "The reference run did not use the urine-protein 2+ column")
  f
}

# CSV一覧.csv の 02_one_agefloor の1行だけを検証して返す。
rq_dataset <- function(cfg, index_path = cfg$csv_index) {
  idx <- rq_read(index_path)
  need <- c("method", "imputation_id", "relative_path", "sha256", "rows", "columns")
  rq_assert(all(need %in% names(idx)), "CSV一覧.csv lacks required columns")
  hit <- idx[idx$method == cfg$dataset_id, , drop = FALSE]
  rq_assert(nrow(hit) == 1L, paste("CSV一覧.csv must list", cfg$dataset_id, "exactly once"))
  hit$id <- hit$method
  hit$kind <- "single"
  hit$imputation_id <- as.integer(hit$imputation_id)
  rq_assert(hit$imputation_id == 0L, "Unexpected imputation id")
  hit$path <- file.path(cfg$data_root, hit$relative_path)
  rq_assert(file.exists(hit$path), paste("Missing dataset:", hit$path))
  rq_assert(hit$rows == 2010L && hit$columns == RQ_N_COLUMNS, paste("CSV一覧.csv rows/columns differ from 2010 x", RQ_N_COLUMNS))
  actual <- rq_sha256(hit$path)
  rq_assert(identical(actual, tolower(as.character(hit$sha256))), "SHA-256 differs from CSV一覧.csv")
  hit[, c("id", "kind", "imputation_id", "path", "sha256")]
}
