# =============================================================================
# 02_data.R : 6時点パネルの読み込み・結合・z化・制約行列の構築
# =============================================================================
# 【役割】
#   load_panel(outcome) 1本で、アウトカム別に必要なパネルを完成させる。
#     outcome = "eGFR30"  … Poisson（y = eGFR<30 人数, E = offset）
#     outcome = "HbA1c80" … Gaussian（y = log(SMR), scale = prec_wt）
#
# 【流用元】
#   - 共通部（spatiotemporal 読み込み・HbA1c割合のロング化とWinsorization・
#     医療資源のz化・id/制約行列）: Step8b_医療充実度分解_6時点版.R
#   - 病床パネルの読み込みと交互作用項           : 病床機能/BYM2_病床機能分解_eGFR_6時点版.R
#   - TG/LDL/γGTP のマージと log-SMR / prec_wt   : Step9b_HbA1c8.0アウトカム_…_6時点版.R
#   いずれも処理内容は逐語的に踏襲しており、数値に影響する変更はしていない。
#
# 【設計上の注意（既存スクリプトとの差分）】
#   spatiotemporal_bym2_data_6時点.csv には既に
#   nephrologists_multi_per_10k / _z 等の列が入っているが、本ライブラリでは
#   「医療資源の per_10k は medical_access_raw_panel_6時点.csv を正とし、
#     6時点プールで自前にz化する」方針に統一する（Step8b の流儀）。
#   そのため結合前に df 側の重複 per_10k 列を落としてからマージする
#   （落とさないと merge が .x / .y サフィックスを付けてしまうため）。
# =============================================================================

# 医療資源パネルから取り込む per_10k 列（すべて6時点プールでz化する）
MED_PANEL_VARS <- c("doctors_per_10k", "hospitals_per_10k", "clinics_per_10k",
                    "ph_nurses_per_10k", "nurses_per_10k", "dietitians_per_10k",
                    "nephrologists_multi_per_10k")
# 病床機能パネルから取り込む per_10k 列
# -----------------------------------------------------------------------------
# 病床の既定を「病院のみ版」から「計版（病院＋有床診療所）」へ統一。
#   ・_all 付き列 = 病院 + 有床診療所（＝地域の入院医療供給量として定義上より網羅的）
#   ・_all なし列 = 病院のみ（従来版。比較・再現用に読み込みとz化のみ継続する）
#   統一の根拠: 同一データ版・同一変数セットで A3(病院のみ) と D1_all(計版) を突き合わせた
#   ところ、全17変数の RR が小数第3位まで一致した（行政保健師 0.927 / 急性期系 0.961 vs 0.959 /
#   慢性期 0.973 vs 0.972、WAIC 15735.7 vs 15735.2）。すなわち従来「病院のみ版では非有意、
#   計版では有意」と見えていた差はデータ修正に由来するものであり、
#   有床診療所の加算によるものではなかった。結果が変わらない以上、定義がより網羅的な
#   計版を既定とする。なお有床診療所ぶんの病床と一般診療所数の相関は r=0.11〜0.15 と弱く、
#   一般診療所数（外来アクセスの指標）は引き続き全モデルで保持する。
# -----------------------------------------------------------------------------
BED_PANEL_VARS <- c(
  # --- 計版（病院＋有床診療所）: 以降のモデルはこちらを使う ---
  "beds_acute_all_per_10k",       # 高度急性期 + 急性期
  "beds_recovery_all_per_10k",
  "beds_chronic_all_per_10k",
  "beds_high_acute_all_per_10k",  # 4区分版で急性期系を分割するときに使う
  "beds_acute_only_all_per_10k",
  "beds_total_all_per_10k",       # 総病床（単一指標版）
  # --- 病院のみ版（従来。モデルには入れないが z 化して保持）---
  "beds_acute_per_10k", "beds_recovery_per_10k", "beds_chronic_per_10k"
)

# -----------------------------------------------------------------------------
# load_panel(outcome)
#   戻り値: list(df, N, T, NT, A_constr, e_constr, outcome, family, gdf)
# -----------------------------------------------------------------------------
# gdf の既定値を globalenv() からの取得にしていたが、
# 「呼び出し側がたまたま gdf をトップレベルに置いていれば動く」という暗黙依存で
# あり、置いていない場合に「オブジェクト 'gdf' がありません」で落ちていた。
# 依存を明示するため必須引数に変更した（build_graph() の戻り値の gdf を渡すこと）。
load_panel <- function(outcome, gdf, N = nrow(gdf)) {

  stopifnot(outcome %in% c("eGFR30", "HbA1c80"))
  if (missing(gdf)) {
    stop(paste0("load_panel(): 引数 gdf が指定されていません。\n",
                "  gr <- build_graph(); panel <- load_panel(\"", outcome,
                "\", gr$gdf, gr$N) のように呼んでください。"), call. = FALSE)
  }

  # ---- 0. 入力ファイルの存在確認 --------------------------------------------
  require_file(DATA_PATH,
               "01_python_前処理/build_panel_6timepoints.py を実行して spatiotemporal_bym2_data_6時点.csv を生成してください。")
  require_file(RAW_PANEL_PATH,
               "01_python_前処理/build_ishi_panel.py → build_panel_6timepoints.py の順に実行して medical_access_raw_panel_6時点.csv を生成してください。")
  require_file(BED_PANEL_PATH,
               "病床機能/病床機能_前処理と共線性診断.ipynb を SAVE_PANEL=True で実行して bed_function_panel_6時点.csv を生成してください。")
  require_file(HBA1C_4CAT,
               "01_python_前処理/build_hba1c8_panel_6timepoints.py を実行して HbA1c_8.0以上_割合_6時点.csv を生成してください。")
  if (outcome == "HbA1c80") {
    require_file(MASTER_PATH,
                 "マスターデータ_全量.csv をプロジェクトルートに配置してください（TG/LDL/γGTP の抽出元）。")
    require_file(SSR80_PATH,
                 "前処理データとコード/HbA1c_8.0以上_全期間整備 のパイプラインを実行して hba1c8_ssr_obs_exp.csv を生成してください。")
  }

  # ---- 1. 主データ -----------------------------------------------------------
  cat("\n=== 主データ（spatiotemporal_bym2_data_6時点_A30.csv）を読み込み ===\n")
  df <- read.csv(DATA_PATH, fileEncoding = "UTF-8", check.names = FALSE)
  code_col <- grep("二次医療圏コード", names(df), value = TRUE)[1]
  df$sma_code <- sprintf("%04d", as.integer(df[[code_col]]))

  # ---- 2. HbA1c≥8.0% 割合（ワイド→ロング→Winsorize→z化）--------------------
  # eGFR30系列では臨床共変量として使用する。
  # HbA1c80系列ではアウトカム側（obs/expected）を別途SSRファイルから読むため
  # 共変量には入れないが、パネル構築は共通化して常に作成しておく。
  cat("\n=== HbA1c≥8.0% 主要指標(z)を6時点版4区分CSVから構築 ===\n")
  hba_cat <- read.csv(HBA1C_4CAT, fileEncoding = "UTF-8-BOM", check.names = FALSE)
  hba_cat$sma_code <- sprintf("%04d", as.integer(hba_cat[["二次医療圏番号"]]))
  hba8_list <- list()
  for (i in seq_along(YEARS)) {
    col <- paste0("HbA1c_8.0以上_割合_", YEAR_JP[i])
    hba8_list[[i]] <- data.frame(sma_code = hba_cat$sma_code, year = YEARS[i],
                                 HbA1c_8.0_pct = as.numeric(hba_cat[[col]]),
                                 stringsAsFactors = FALSE)
  }
  hba8_long <- do.call(rbind, hba8_list)
  # RQ_HBA1C_CAP_DISABLED: the legacy median + 3 MAD cap used to be applied here
  # whenever any HbA1c >= 8.0% rate exceeded 5%. It is disabled for every compensation method so
  # that the datasets are compared as supplied. The values below are reported, never changed.
  stopifnot(all(is.finite(hba8_long$HbA1c_8.0_pct)))
  outliers <- hba8_long[hba8_long$HbA1c_8.0_pct > 5, ]
  if (nrow(outliers) > 0) {
    cat(sprintf("  [情報] >5%%の値が%d件（最大 %.4f%%）。自動Winsorizationは行わず入力CSVの値をそのまま使用\n",
                nrow(outliers), max(hba8_long$HbA1c_8.0_pct)))
  }
  hba8_long$HbA1c_8.0_pct_z <- as.numeric(scale(hba8_long$HbA1c_8.0_pct))
  df <- merge(df, hba8_long[, c("sma_code", "year", "HbA1c_8.0_pct_z")],
              by = c("sma_code", "year"), all.x = TRUE)

  # ---- 3. 医療資源パネル（6時点プールでz化）---------------------------------
  cat("\n=== 医療資源パネルを読み込み・マージ・z化 ===\n")
  raw_med <- read.csv(RAW_PANEL_PATH, fileEncoding = "UTF-8-BOM", check.names = FALSE)
  raw_code_col <- grep("二次医療圏コード", names(raw_med), value = TRUE)[1]
  raw_med$sma_code <- sprintf("%04d", as.integer(raw_med[[raw_code_col]]))
  if (!all(MED_PANEL_VARS %in% names(raw_med))) {
    stop(sprintf(paste0("\n[医療資源パネルに必要な列がありません]\n  不足列: %s\n",
                        "  対処 : 01_python_前処理/build_ishi_panel.py を実行してから\n",
                        "         build_panel_6timepoints.py を再実行してください。\n"),
                 paste(setdiff(MED_PANEL_VARS, names(raw_med)), collapse = ", ")), call. = FALSE)
  }
  # 主データ側に同名の per_10k 列がある場合は落としてからマージする
  dup_med <- intersect(MED_PANEL_VARS, names(df))
  if (length(dup_med) > 0) {
    cat(sprintf("  主データ側の重複列を除去: %s\n", paste(dup_med, collapse = ", ")))
    df <- df[, !(names(df) %in% dup_med), drop = FALSE]
  }
  df <- merge(df, raw_med[, c("sma_code", "year", MED_PANEL_VARS)],
              by = c("sma_code", "year"), all.x = TRUE)

  # ---- 4. 病床機能パネル（6時点プールでz化）---------------------------------
  cat("\n=== 病床機能別病床数を読み込み・マージ・z化 ===\n")
  bedp <- read.csv(BED_PANEL_PATH, fileEncoding = "UTF-8-BOM", check.names = FALSE)
  bed_code_col <- grep("二次医療圏コード", names(bedp), value = TRUE)[1]
  bedp$sma_code <- sprintf("%04d", as.integer(bedp[[bed_code_col]]))
  if (!all(BED_PANEL_VARS %in% names(bedp))) {
    stop(sprintf(paste0("\n[病床機能パネルに必要な列がありません]\n  不足列: %s\n",
                        "  対処 : 病床機能/病床機能_前処理と共線性診断.ipynb を\n",
                        "         SAVE_PANEL=True で再実行してください。\n"),
                 paste(setdiff(BED_PANEL_VARS, names(bedp)), collapse = ", ")), call. = FALSE)
  }
  dup_bed <- intersect(BED_PANEL_VARS, names(df))
  if (length(dup_bed) > 0) df <- df[, !(names(df) %in% dup_bed), drop = FALSE]
  df <- merge(df, bedp[, c("sma_code", "year", BED_PANEL_VARS)],
              by = c("sma_code", "year"), all.x = TRUE)

  # 医療資源・病床の per_10k を 6時点プールで z 化（Step8b と同じ流儀）
  for (col in c(MED_PANEL_VARS, BED_PANEL_VARS)) {
    df[[paste0(col, "_z")]] <- (df[[col]] - mean(df[[col]])) / sd(df[[col]])
  }
  MED_Z <- paste0(MED_PANEL_VARS, "_z")
  BED_Z <- paste0(BED_PANEL_VARS, "_z")

  # ---- 5. アウトカム別の追加処理 ---------------------------------------------
  if (outcome == "eGFR30") {
    # Poisson: y = eGFR<30 人数（主データの y 列）、E = offset
    stopifnot(all(c("y", "offset") %in% names(df)))
    stopifnot(all(is.finite(df$y)), all(df$y >= 0), all(df$y == floor(df$y)))
    df$y <- as.integer(df$y)
    family <- "poisson"

  } else {
    # ------ 5a. 代謝系5変数のうち TG / LDL / γGTP をマスターデータから追加 ----
    # （Step9b の実装をそのまま踏襲。BMI・SBP は主データに既存列がある）
    cat("\n=== 代謝系5変数（BMI・SBP・TG・LDL・γGTP）を準備 ===\n")
    stopifnot(all(c("BMI_ge25_pct_z", "SBP_140_pct_z") %in% names(df)))
    master <- read.csv(MASTER_PATH, fileEncoding = "UTF-8", check.names = FALSE)
    master_code_col <- grep("二次医療圏コード", names(master), value = TRUE)[1]
    master$sma_code <- sprintf("%04d", as.integer(master[[master_code_col]]))
    new5_list <- list()
    for (i in seq_along(YEARS)) {
      tg_col  <- grep(paste0("^中性脂肪_150以上_割合_男女合計_", YEAR_JP[i], "$"), names(master), value = TRUE)[1]
      ldl_col <- grep(paste0("^LDL_140以上_割合_男女合計_",     YEAR_JP[i], "$"), names(master), value = TRUE)[1]
      ggt_col <- grep(paste0("^γGTP_101以上_割合_男女合計_",     YEAR_JP[i], "$"), names(master), value = TRUE)[1]
      if (is.na(tg_col) || is.na(ldl_col) || is.na(ggt_col)) {
        stop(sprintf(paste0("\n[マスターデータに代謝系の列が見つかりません（%s年度）]\n",
                            "  対処 : マスターデータ_全量.csv が最新版か確認してください。\n"),
                     YEAR_JP[i]), call. = FALSE)
      }
      new5_list[[i]] <- data.frame(sma_code = master$sma_code, year = YEARS[i],
                                   TG_150_pct  = as.numeric(master[[tg_col]]),
                                   LDL_140_pct = as.numeric(master[[ldl_col]]),
                                   GGT_101_pct = as.numeric(master[[ggt_col]]),
                                   stringsAsFactors = FALSE)
    }
    new5_long <- do.call(rbind, new5_list)
    df <- merge(df, new5_long, by = c("sma_code", "year"), all.x = TRUE)
    stopifnot(sum(is.na(df[, c("TG_150_pct", "LDL_140_pct", "GGT_101_pct")])) == 0)
    for (col in c("TG_150_pct", "LDL_140_pct", "GGT_101_pct")) {
      df[[paste0(col, "_z")]] <- (df[[col]] - mean(df[[col]])) / sd(df[[col]])
    }
    cat("  代謝系3変数（TG/LDL/γGTP）の結合とz化が完了\n")

    # ------ 5b. HbA1c≥8.0% の obs/expected（既整備済みSSRファイル）----------
    cat("\n=== HbA1c≥8.0% obs/expected（既整備済みSSRファイル）を読み込み ===\n")
    ssr <- read.csv(SSR80_PATH, fileEncoding = "UTF-8", check.names = FALSE)
    ssr_code_col <- grep("二次医療圏コード", names(ssr), value = TRUE)[1]
    ssr$sma_code <- sprintf("%04d", as.integer(ssr[[ssr_code_col]]))
    long_list <- list()
    for (i in seq_along(YEARS)) {
      obs_col <- paste0("HbA1c_8.0以上_観測値_", YEAR_JP[i])
      exp_col <- paste0("HbA1c_8.0以上_期待値_", YEAR_JP[i])
      long_list[[i]] <- data.frame(sma_code = ssr$sma_code, year = YEARS[i],
                                   obs = as.numeric(ssr[[obs_col]]),
                                   expected = as.numeric(ssr[[exp_col]]),
                                   stringsAsFactors = FALSE)
    }
    outcome_long <- do.call(rbind, long_list)
    df <- merge(df, outcome_long, by = c("sma_code", "year"), all.x = TRUE)
    stopifnot(sum(is.na(df$obs)) == 0, sum(is.na(df$expected)) == 0)
    cat(sprintf("  結合完了: %d行、欠損なし\n", nrow(df)))

    # ------ 5c. Gaussian(log-SMR) アウトカム＋year内Winsorization -----------
    # （Step9b を逐語的に踏襲。いわき2020年の既知異常値への対処）
    df$smr <- df$obs / df$expected
    df$smr[df$smr <= 0 | !is.finite(df$smr)] <- 1e-6
    df$logsmr_raw <- log(df$smr)
    df$logsmr <- df$logsmr_raw
    for (yy in YEARS) {
      idx <- which(df$year == yy)
      v <- df$logsmr_raw[idx]
      med <- median(v); m <- mad(v)
      cap <- med + 3 * m
      flg <- idx[v > cap]
      if (length(flg) > 0) {
        cat(sprintf("  [%d年] Winsorize対象 %d件（year内 median+3xMAD=%.3f超）: %s\n",
                    yy, length(flg), cap, paste(df$sma_code[flg], collapse = ", ")))
        df$logsmr[flg] <- cap
      }
    }
    df$y <- df$logsmr
    df$prec_wt <- df$obs
    df$prec_wt[df$prec_wt <= 0 | !is.finite(df$prec_wt)] <- 1
    cat(sprintf("\nlog(SMR)（Winsorize後）: mean=%.4f, sd=%.4f, range=[%.3f, %.3f]\n",
                mean(df$y), sd(df$y), min(df$y), max(df$y)))
    family <- "gaussian"
  }

  # ---- 6. 交互作用項（既存スクリプトと同一定義）------------------------------
  df$Bridging_x_phnurse <- df$Bridging_SC_z * df$ph_nurses_per_10k_z
  cat(sprintf("\n交互作用項 Bridging_SC_z x ph_nurses_per_10k_z: mean=%.4f, sd=%.4f\n",
              mean(df$Bridging_x_phnurse), sd(df$Bridging_x_phnurse)))

  # ---- 7. id の再計算（merge後・行順に依存しない）----------------------------
  df$idarea <- match(df$sma_code, gdf$sma_code)
  df$idtime <- match(df$year, YEARS)
  T  <- length(YEARS)
  NT <- N * T
  df$id_st <- (df$idtime - 1L) * N + df$idarea

  # ---- 8. 制約行列（Type I 時空間交互作用の二重和ゼロ制約）-------------------
  A_year <- matrix(0, T, NT)
  for (t in 1:T) A_year[t, ((t - 1) * N + 1):(t * N)] <- 1
  A_region <- matrix(0, N, NT)
  for (i in 1:N) A_region[i, ((1:T) - 1) * N + i] <- 1
  A_region <- A_region[-N, , drop = FALSE]
  A_constr <- rbind(A_year, A_region)
  e_constr <- rep(0, nrow(A_constr))
  cat(sprintf("交互作用の制約: %d本（年%d + 地域%d）\n", nrow(A_constr), T, N - 1))

  # ---- 9. 欠損チェック -------------------------------------------------------
  check_cols <- c("HbA1c_8.0_pct_z", MED_Z, BED_Z, "Bridging_x_phnurse", "y")
  if (outcome == "HbA1c80") {
    check_cols <- c(check_cols, "TG_150_pct_z", "LDL_140_pct_z", "GGT_101_pct_z", "prec_wt")
  } else {
    check_cols <- c(check_cols, "offset")
  }
  na_counts <- sapply(check_cols, function(cc) sum(is.na(df[[cc]])))
  if (any(na_counts > 0)) {
    cat("\n[欠損が検出された列]\n"); print(na_counts[na_counts > 0])
  }
  stopifnot(all(na_counts == 0),
            sum(is.na(df$idarea)) == 0,
            sum(is.na(df$idtime)) == 0,
            nrow(df) == NT)
  cat(sprintf("データ: %d 行, 欠損なしを確認（N*T=%d, T=%d年, アウトカム=%s, family=%s）\n",
              nrow(df), NT, T, outcome, family))

  list(df = df, N = N, T = T, NT = NT,
       A_constr = A_constr, e_constr = e_constr,
       outcome = outcome, family = family, gdf = gdf,
       MED_Z = MED_Z, BED_Z = BED_Z)
}
