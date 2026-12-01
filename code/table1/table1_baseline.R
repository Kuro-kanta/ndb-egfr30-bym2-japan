# Table 1 of the article (characteristics of the 335 areas and their examinees, FY2018-23), English and Japanese Word tables
# and CSVs (Table1_表示値_* = displayed values, Table1_数値_* = numbers). Repository version (2026-11-30):
#   Rscript --vanilla code/table1/table1_baseline.R code/main_analysis/runs/<timestamp> code/table1/outputs
# Reads the model input of a COMPLETED main run and the auxiliary tables in data/table1_inputs/.
# The article uses a shortened footnote; the numbers are those of Table1_表示値_*.csv. The Japanese table uses the font
# 游明朝 (change FONT_JA on systems without it).
# =============================================================================
# 10e_表1_ベースライン特性_尿蛋白2plus_規定形式.R（2026-11-27）
#   10d（変更していない）を投稿先の規定（観察研究ガイドラインの表1見本：Data are n (%), median (IQR), mean (SD), or n/N (%)。
#   Information for Authors：%には人数を添える）に合わせた版。10d からの変更点：
#     - 範囲（最小–最大）を表から外す（中央値には IQR のみ）。範囲は数値CSVの min・max 列に残し、本文の1文に使う
#     - %だけの「eGFR測定率」の行を削り、「eGFRが記録された受診者数」を n/N（%）（N＝特定健診受診者数）にする
#     - 地域年あたりの特定健診受診者数（千人）を追加し、地域年あたりのeGFRが記録された受診者数も千人（小数1桁）にする
#     - 脚注に、形式の使い分け（共変量は平均（SD）、それ以外の連続量は中央値（IQR））を明記
# ---- 以下は 10d の説明 ----
# 10d_表1_ベースライン特性_尿蛋白2plus_測定率追加.R（2026-11-27）
#   近藤先生コメント #6・#17・#19 対応。10c（変更していない）からの変更点：
#     - 特定健診受診者数（質問票Q01の「はい」＋「いいえ」。二次医療圏×性別で秘匿なし）を
#       01_data/補完7方式比較_20261016/uptake_component/uptake_common_2010.csv から読み、
#       100×受診者数／40〜74歳人口 がモデルの特定健診受診率と一致することを検査する
#     - 行を追加：「特定健診受診者数」（合計）、「eGFR測定率（%）」（合計どうしの比）、
#       「地域年あたりのeGFR測定率（%）」（中央値〔IQR; 範囲〕）
#     - 「地域年あたり受診者数」を「地域年あたりのeGFRが記録された受診者数」に改名し、範囲（最小–最大）を追加
#     - 数値CSVに min・max 列を追加
#     - 人口（総人口）の行を中央値（IQR; 範囲）に。「40〜74歳人口（千人）」の行を「受診者とアウトカム」の先頭に追加
#       （uptake_common_2010.csv の 40_74歳人口_総数_2020。2020年国勢調査、全年度共通であることを検査）
# ---- 以下は 10c の説明 ----
# 10c_表1_ベースライン特性_尿蛋白2plus.R（2026-11-10）
#   表1（分析対象の特性）を「E1期待数＋尿蛋白2+以上」の主分析（code/main_analysis）の実行から作る。
#   元は 02_R/10b_Table1_ベースライン特性_NDB統一補完.R（変更していない）。10b からの変更点：
#     - データセットはパターンA（02_one_agefloor）のみ
#     - 尿蛋白の行を「2+以上割合」（urine_protein_ge2plus_rate_pct）に。z の照合も 尿蛋白_2plus_pct_z
#     - 秘匿セル数の脚注の尿蛋白は 2+以上の列から数える（分母は1+以上と同一なので値は変わらない）
#     - 65〜74歳の人数を E1 と同じ方式（各圏の公表年齢セル。秘匿された年齢セルだけ県の年齢構成で配分）に。
#       期待数_医療圏年齢セル_20261031/audit/01 の share65_74_sma_pct × eGFR記録者数 で作り、
#       合計が同 audit/05 の「医療圏の公表年齢セル」（全期間・2018・2023）と一致することを検査する
#     - 女性の人数は従来どおり二次医療圏×性別の集計の合計。男女別入力（../01_男女別入力）の女性の
#       eGFR記録者数と一致することを検査する
#     - パスは環境変数を使わず、このファイルの位置から決める。出力先は第2引数
#   ★ 脚注は 10b の長い版（65〜74歳の説明だけ E1 方式に直した）。論文の表1は脚注を短縮した別の Word で
#     管理しているので、論文へは「Table1_表示値_*.csv」の数値だけを移す。
#   実行： Rscript --vanilla code/table1/table1_baseline.R code/main_analysis/runs/<日時> <出力フォルダ>
#   （run_all.ps1 -Part Table1 が、COMPLETED の最新の主分析を選んで実行する）
# =============================================================================

suppressPackageStartupMessages({
  library(officer)
  library(flextable)
})

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2L) stop("Usage: Rscript --vanilla code/table1/table1_baseline.R code/main_analysis/runs/<timestamp> <output folder>", call. = FALSE)
BATCH <- normalizePath(args[1], winslash = "/", mustWork = TRUE)
for (v in c("RQ_COV_VARIANT", "RQ_SEX", "RQ_REF_RUN_DIR", "A30_PROJ_DIR", "A30_HBA1C_4CAT_OVERRIDE", "T1_OUT_DIR"))
  if (nzchar(Sys.getenv(v))) stop("環境変数が残っています（別の解析の設定）: ", v, call. = FALSE)
st <- readLines(file.path(BATCH, "STATUS.txt"), warn = FALSE, encoding = "UTF-8")[1]
if (!grepl("^COMPLETED", sub("^\ufeff", "", st))) stop("STATUS が COMPLETED の実行だけを使えます: ", st, call. = FALSE)
rs0 <- read.csv(file.path(BATCH, "run_settings.csv"), fileEncoding = "UTF-8-BOM", check.names = FALSE)
if (!identical(as.character(rs0$urine_column), "urine_protein_ge2plus_rate_pct"))
  stop("尿蛋白2+以上の主分析の実行ではありません: ", BATCH, call. = FALSE)
SELF <- sub("^--file=", "", grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE))
if (length(SELF) != 1L) stop("Rscript --vanilla で実行してください", call. = FALSE)
HERE <- dirname(normalizePath(SELF, winslash = "/", mustWork = TRUE))

# ---- 設定 ------------------------------------------------------------------
IDS     <- c("02_one_agefloor")
LANGS   <- c("en", "ja")
YEARS   <- 2018:2023
COLS    <- list(pooled = YEARS, fy2018 = 2018L, fy2023 = 2023L)

FONT_EN <- "Times New Roman"
FONT_JA <- "游明朝"      # Windows 標準。無い環境では "MS Mincho" に変える
SZ_BODY <- 8
SZ_HEAD <- 10
SZ_NOTE <- 10

MDOT   <- "·"
ENDASH <- "–"
MINUS  <- "−"

# ---- パス ------------------------------------------------------------------
# Repository version (2026-11-30): all auxiliary inputs are in data/table1_inputs/ of the repository.
T1_IN <- normalizePath(file.path(HERE, "..", "..", "data", "table1_inputs"), winslash = "/", mustWork = TRUE)
COMP_PATH <- file.path(T1_IN, "table1_男女年齢構成_2データセット.csv")              # 女性の人数（受診者総数の照合にも使う）
E1_AGE_PATH <- file.path(T1_IN, "01_医療圏年別_期待数の比較.csv")
E1_T1_PATH  <- file.path(T1_IN, "05_表1_65-74歳_現行と新方式.csv")
FEMALE_PANEL <- file.path(T1_IN, "NDB統一補完_BYM2期待数付_E1_尿蛋白2plus_女性.csv")
Q01_PATH <- file.path(T1_IN, "uptake_common_2010.csv")  # 特定健診受診者数
OUT_DIR <- args[2]
if (file.exists(OUT_DIR) && length(list.files(OUT_DIR))) stop("出力フォルダが空ではありません（上書きしない）: ", OUT_DIR, call. = FALSE)
dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)
for (p in c(COMP_PATH, E1_AGE_PATH, E1_T1_PATH, FEMALE_PANEL, Q01_PATH)) if (!file.exists(p)) stop("入力ファイルが見つかりません: ", p, call. = FALSE)

# ---- ヘルパ ----------------------------------------------------------------
read_csv_bom <- function(p) {
  if (!file.exists(p)) stop("入力ファイルが見つかりません: ", p, call. = FALSE)
  read.csv(p, fileEncoding = "UTF-8-BOM", stringsAsFactors = FALSE, check.names = FALSE)
}
code4 <- function(x) sprintf("%04d", as.integer(x))

# half-up 丸め（R の round() は銀行家丸め）
rnd <- function(x, d) sign(x) * floor(abs(x) * 10^d + 0.5) / 10^d
fdec <- function(x, d) {
  s <- formatC(rnd(x, d), format = "f", digits = d)
  s <- gsub(".", MDOT, s, fixed = TRUE)
  gsub("^-", MINUS, s)
}
# 整数の桁区切り: 英語は Lancet 流（5桁以上を半角スペース区切り、4桁はそのまま）、日本語はカンマ区切り
fint <- function(n, lang) {
  n <- rnd(n, 0)
  if (lang == "en") {
    if (abs(n) >= 10000) formatC(n, format = "d", big.mark = " ") else formatC(n, format = "d")
  } else {
    formatC(n, format = "d", big.mark = ",")
  }
}
n_pct   <- function(n, N, d, lang) sprintf("%s (%s%%)", fint(n, lang), fdec(100 * n / N, d))
mean_sd <- function(x, d) sprintf("%s (%s)", fdec(mean(x), d), fdec(sd(x), d))
med_iqr <- function(x, d, lang = NULL, int = FALSE) {
  q <- quantile(x, c(0.5, 0.25, 0.75), type = 7, names = FALSE)
  f <- if (int) function(v) fint(v, lang) else function(v) fdec(v, d)
  sprintf("%s (%s%s%s)", f(q[1]), f(q[2]), ENDASH, f(q[3]))
}
# n/N（%）
nN_pct <- function(n, N, d, lang) sprintf("%s/%s (%s%%)", fint(n, lang), fint(N, lang), fdec(100 * n / N, d))
# 中央値（IQR; 範囲）（10e では表に使わない。互換のため残す）
med_iqr_rng <- function(x, d, lang = NULL, int = FALSE) {
  q <- quantile(x, c(0.5, 0.25, 0.75), type = 7, names = FALSE)
  f <- if (int) function(v) fint(v, lang) else function(v) fdec(v, d)
  sprintf("%s (%s%s%s; %s%s%s)", f(q[1]), f(q[2]), ENDASH, f(q[3]), f(min(x)), ENDASH, f(max(x)))
}

# =============================================================================
# 1. データ構築（データセットごと）
# =============================================================================
comp_all <- read_csv_bom(COMP_PATH)
MED_VARS <- c("nephrologists_multi_per_10k", "hospitals_per_10k", "clinics_per_10k", "ph_nurses_per_10k")
PREFIX   <- c(eGFR = "eGFR_lt30", HbA1c = "HbA1c_ge8", SBP = "SBP_ge140", proteinuria = "urine_protein_ge2plus",
              BMI = "BMI_ge25", anaemia = "anemia")

build_dataset <- function(id) {
  inp <- read_csv_bom(file.path(BATCH, id, "01_data", "NDB統一補完_BYM2期待数付_入力保存.csv"))
  mr  <- read_csv_bom(file.path(BATCH, id, "audit", "model_ready_panel.csv"))
  stopifnot(nrow(inp) == 2010L, nrow(mr) == 2010L)
  inp$sma_code <- code4(inp[["二次医療圏コード"]]); inp$year <- as.integer(inp$year)
  mr$sma_code  <- code4(mr[["二次医療圏コード"]]);  mr$year  <- as.integer(mr$year)
  stopifnot(length(unique(inp$sma_code)) == 335L, setequal(unique(inp$year), YEARS),
            !anyDuplicated(inp[, c("sma_code", "year")]), all(inp$suppression_method == id))
  mr <- mr[match(paste(inp$sma_code, inp$year), paste(mr$sma_code, mr$year)), ]
  stopifnot(!anyNA(mr$sma_code))
  pop_col <- grep("^人口_総数", names(mr), value = TRUE)
  stopifnot(length(pop_col) == 1L)
  cp <- comp_all[comp_all$dataset == id, ]
  cp$sma_code <- code4(cp$code)
  cp <- cp[match(paste(inp$sma_code, inp$year), paste(cp$sma_code, cp$year)), ]
  stopifnot(!anyNA(cp$tested), nrow(cp) == 2010L)
  # 受診者総数（eGFR記録者）が構成ファイルと一致
  stopifnot(max(abs(as.numeric(cp$tested) - as.numeric(inp$eGFR_lt30_denominator_n))) < 1e-6)
  # 女性：男女別入力の女性の eGFR 記録者数と一致
  fp <- read_csv_bom(FEMALE_PANEL)
  fp <- fp[match(paste(inp$sma_code, inp$year), paste(code4(fp[["二次医療圏コード"]]), fp$year)), ]
  stopifnot(!anyNA(fp$year), max(abs(as.numeric(fp$eGFR_lt30_denominator_n) - as.numeric(cp$women))) < 1e-6)
  # 65〜74歳：E1 と同じ方式（各圏の公表年齢セル）。audit/01 の割合×eGFR記録者数
  ea <- read_csv_bom(E1_AGE_PATH)
  ea <- ea[match(paste(inp$sma_code, inp$year), paste(code4(ea$code), ea$year)), ]
  stopifnot(!anyNA(ea$year), max(abs(as.numeric(ea$den_eGFR_recorded) - as.numeric(inp$eGFR_lt30_denominator_n))) < 1e-6)
  age6574_e1 <- as.numeric(ea$den_eGFR_recorded) * as.numeric(ea$share65_74_sma_pct) / 100
  t1ref <- read_csv_bom(E1_T1_PATH)
  t1ref <- t1ref[t1ref[["方式"]] == "医療圏の公表年齢セル", ]
  stopifnot(nrow(t1ref) == 3L)
  for (k in seq_len(3L)) {
    yy <- list(YEARS, 2018L, 2023L)[[k]]
    got <- sum(age6574_e1[inp$year %in% yy]); want <- as.numeric(t1ref[["65〜74歳"]][k])
    if (abs(got / want - 1) > 1e-9) stop(sprintf("65〜74歳の合計が E1 の audit/05 と一致しません（%s: %.3f vs %.3f）",
                                                 t1ref[["区分"]][k], got, want), call. = FALSE)
  }

  # 特定健診受診者数（Q01）：受診率の分子と一致すること、eGFR記録者数以上であること
  q1 <- read_csv_bom(Q01_PATH)
  q1 <- q1[match(paste(inp$sma_code, inp$year), paste(code4(q1[["二次医療圏コード"]]), as.integer(q1$year))), ]
  stopifnot(!anyNA(q1$year), nrow(q1) == 2010L)
  part_n <- as.numeric(q1[["参加者数"]])
  stopifnot(all(part_n > 0), all(part_n == round(part_n)))
  du <- max(abs(100 * part_n / as.numeric(q1[["40_74歳人口_総数_2020"]]) - as.numeric(inp[["特定健診受診率"]])))
  if (du > 1e-9) stop(sprintf("%s: Q01受診者数から作った受診率がモデル入力と一致しません（最大差 %.3g）", id, du), call. = FALSE)
  if (any(as.numeric(inp$eGFR_lt30_denominator_n) > part_n))
    stop(id, ": eGFR記録者数が特定健診受診者数を上回る地域年があります", call. = FALSE)

  d <- data.frame(
    sma_code = inp$sma_code, year = inp$year,
    participants = part_n,
    pop4074 = as.numeric(q1[["40_74歳人口_総数_2020"]]),
    pop     = as.numeric(mr[[pop_col]]),
    tested  = as.numeric(inp$eGFR_lt30_denominator_n),
    y       = as.numeric(inp$eGFR_lt30_numerator_n),
    E       = as.numeric(inp$offset),
    women   = as.numeric(cp$women),
    age65   = age6574_e1,
    uptake  = as.numeric(inp[["特定健診受診率"]]),
    jadi    = as.numeric(mr$JADI_rank),
    bond    = as.numeric(mr$Bonding_SC),
    bridge  = as.numeric(mr$Bridging_SC),
    link    = as.numeric(mr$Linking_SC),
    neph    = as.numeric(mr$nephrologists_multi_per_10k),
    hosp    = as.numeric(mr$hospitals_per_10k),
    clin    = as.numeric(mr$clinics_per_10k),
    phn     = as.numeric(mr$ph_nurses_per_10k),
    hba     = as.numeric(inp$HbA1c_ge8_rate_pct),
    sbp     = as.numeric(inp$SBP_ge140_rate_pct),
    urine   = as.numeric(inp$urine_protein_ge2plus_rate_pct),
    bmi     = as.numeric(inp$BMI_ge25_rate_pct),
    anaemia = as.numeric(inp$anemia_rate_pct),
    stringsAsFactors = FALSE)
  d$sir   <- d$y / d$E
  d$crude <- 100 * d$y / d$tested
  d$egfr_rate <- 100 * d$tested / d$participants   # eGFR測定率（%）
  # 40〜74歳人口は医療圏ごとに全年度で同じ値（2020年国勢調査）
  if (any(tapply(d$pop4074, d$sma_code, function(v) length(unique(v))) != 1L))
    stop(id, ": 40〜74歳人口が年度によって異なる医療圏があります", call. = FALSE)
  if (any(d$pop4074 > d$pop)) stop(id, ": 40〜74歳人口が総人口を上回る医療圏があります", call. = FALSE)
  d <- d[order(d$year, d$sma_code), ]

  # ---- 自己検証（表を作る前に止める）-----------------------------------------
  num_cols <- setdiff(names(d), c("sma_code", "year"))
  if (anyNA(d[, num_cols])) stop(id, ": 欠損があります: ",
                                 paste(num_cols[colSums(is.na(d[, num_cols])) > 0], collapse = ", "), call. = FALSE)
  # (1) アウトカムの人数が、モデルに渡した y と一致する
  yy <- mr$y[match(paste(d$sma_code, d$year), paste(mr$sma_code, mr$year))]
  stopifnot(max(abs(d$y - yy)) < 1e-9)
  # (2) 期待数が年度内で内部標準化されている（Σy = ΣE）
  for (y0 in YEARS) stopifnot(abs(sum(d$y[d$year == y0]) / sum(d$E[d$year == y0]) - 1) < 1e-8)
  # (3) 女性・65–74歳は 0 以上受診者数以下、女性割合・65–74歳割合は 0–1
  stopifnot(all(d$women >= 0), all(d$women <= d$tested + 1e-7), all(d$age65 >= 0), all(d$age65 <= d$tested + 1e-7))
  # (4) 全期間の平均・SDで標準化した値が、モデル投入 z 値と一致する（13変数）
  zchk <- c(uptake = "特定健診受診率_z", jadi = "JADI_rank_z", bond = "Bonding_SC_z", bridge = "Bridging_SC_z",
            link = "Linking_SC_z", sbp = "SBP_140_pct_z", urine = "尿蛋白_2plus_pct_z", bmi = "BMI_ge25_pct_z",
            anaemia = "ヘモグロビン_貧血_pct_z", hba = "HbA1c_8.0_pct_z",
            neph = "nephrologists_multi_per_10k_z", hosp = "hospitals_per_10k_z", clin = "clinics_per_10k_z",
            phn = "ph_nurses_per_10k_z")
  mz <- mr[match(paste(d$sma_code, d$year), paste(mr$sma_code, mr$year)), ]
  for (v in names(zchk)) {
    dz <- max(abs((d[[v]] - mean(d[[v]])) / sd(d[[v]]) - mz[[zchk[[v]]]]))
    if (dz > 1e-8) stop(sprintf("%s: %s の標準化がモデル投入値と一致しません（最大差 %.3g）", id, v, dz), call. = FALSE)
  }
  cat(sprintf("[%s] self-check OK: y一致・ΣE=Σy(6年)・女性/65–74歳の範囲・z値一致(%d変数)・Q01受診率一致・測定率<=1\n", id, length(zchk)))

  # ---- 秘匿セル数（脚注＝変数別の欠測情報）------------------------------------
  den_sup <- vapply(PREFIX, function(p) sum(inp[[paste0(p, "_denominator_suppressed_cells")]]), numeric(1))
  num_sup <- sum(inp[["eGFR_lt30_numerator_suppressed_cells"]])
  floor_n <- vapply(PREFIX, function(p) sum(inp[[paste0(p, "_denominator_public_age_floor_cells")]]), numeric(1))
  cat(sprintf("[%s] 秘匿セル: eGFR %d（分子 %d）／HbA1c %d／SBP %d／尿蛋白 %d／BMI %d／貧血 %d＝計 %d、うち年齢下限採用 %d\n",
              id, den_sup[["eGFR"]], num_sup, den_sup[["HbA1c"]], den_sup[["SBP"]], den_sup[["proteinuria"]],
              den_sup[["BMI"]], den_sup[["anaemia"]], sum(den_sup), sum(floor_n)))
  list(d = d, den_sup = den_sup, num_sup = num_sup, floor_n = floor_n,
       den10 = 0)
}

# =============================================================================
# 2. 表の中身
#   kind: H = 小見出し行 / D = データ行
# =============================================================================
spec <- list(
 list("H", "Study units", "分析単位"),
 list("D", "Secondary medical areas, n", "二次医療圏数", "n_area"),
 list("D", "Region-years, n", "地域年数", "n_ry"),
 list("D", "Population, thousands", "人口（千人）", "pop", 0),
 list("H", "Participants and outcome", "受診者とアウトカム"),
 list("D", paste0("Population aged 40", ENDASH, "74 years, thousands"), "40〜74歳人口（千人）", "pop4074", 0),
 list("D", "Specific health check-up participants, n", "特定健診受診者数", "sum", "participants"),
 list("D", "Participants with a recorded eGFR, n/N (%)", "eGFRが記録された受診者数", "nN", "tested", 1),
 list("D", "Participants per region-year, thousands", "地域年あたりの特定健診受診者数（千人）", "med_k", "participants", 1),
 list("D", "Participants with a recorded eGFR per region-year, thousands",
           "地域年あたりのeGFRが記録された受診者数（千人）", "med_k", "tested", 1),
 list("D", "Proportion with a recorded eGFR per region-year, %", "地域年あたりのeGFR測定率（%）", "med", "egfr_rate", 1),
 # SAGER（info for authors）: NDB の区分は性（sex）なので英語は Female（Women はジェンダー語）
 list("D", "Female", "女性", "npct", "women", 1),
 list("D", paste0("Aged 65", ENDASH, "74 years"), "65〜74歳", "npct", "age65", 1),
 list("D", paste0("eGFR <30 mL/min per 1", MDOT, "73 m²"),
           paste0("eGFR 30 mL/min/1", MDOT, "73 m²未満"), "npct_y", "y", 3),
 list("D", paste0("Proportion with eGFR <30 mL/min per 1", MDOT, "73 m² per region-year, %"),
           paste0("地域年あたりのeGFR 30 mL/min/1", MDOT, "73 m²未満の割合（%）"), "med", "crude", 3),
 list("D", "Standardised ratio, observed/expected", "標準化比（観測数／期待数）", "med", "sir", 2),
 list("H", "Health-check uptake", "受診行動"),
 list("D", "Specific health check-up uptake, %", "特定健診受診率（%）", "mean", "uptake", 1),
 list("H", "Socioeconomic", "社会経済"),
 list("D", paste0("Areal deprivation index (JADI) rank, 0", ENDASH, "1"),
           paste0("地域剥奪指標（JADI）順位（0", ENDASH, "1）"), "mean", "jadi", 2),
 list("H", paste0("Social capital, 0", ENDASH, "1"), paste0("ソーシャルキャピタル（0", ENDASH, "1）")),
 list("D", "Bonding", "結束型", "mean", "bond", 2),
 list("D", "Bridging", "橋渡し型", "mean", "bridge", 2),
 list("D", "Linking", "連結型", "mean", "link", 2),
 list("H", "Health-care resources, per 10 000 population", "医療資源（人口1万人あたり）"),
 list("D", "Nephrologists", "腎臓内科医師数", "mean", "neph", 2),
 list("D", "General hospitals", "一般病院数", "mean", "hosp", 2),
 list("D", "Clinics", "一般診療所数", "mean", "clin", 2),
 list("D", "Public health nurses", "行政保健師数", "mean", "phn", 2),
 list("H", "Clinical indicators, % of participants tested", "臨床指標（当該検査を受けた受診者に占める%）"),
 list("D", paste0("HbA1c ≥8", MDOT, "0%"), paste0("HbA1c 8", MDOT, "0%以上"), "mean", "hba", 2),
 list("D", "Systolic blood pressure ≥140 mm Hg", "収縮期血圧 140 mmHg以上", "mean", "sbp", 1),
 list("D", "Proteinuria ≥2+", "尿蛋白 2+以上", "mean", "urine", 2),
 list("D", "BMI ≥25 kg/m²", "BMI 25 kg/m²以上", "mean", "bmi", 1),
 list("D", "Anaemia", "貧血（ヘモグロビン低値）", "mean", "anaemia", 1)
)

cell <- function(s, sub, lang) {
  st <- s[[4]]
  switch(st,
    n_area  = fint(length(unique(sub$sma_code)), lang),
    n_ry    = as.character(nrow(sub)),   # 地域年数は英日とも桁区切りなし（本文の「2010地域年」に合わせる）
    pop     = { a <- sub[!duplicated(sub$sma_code), ]; med_iqr(a$pop / 1000, 0, lang, int = TRUE) },
    pop4074 = { a <- sub[!duplicated(sub$sma_code), ]; med_iqr(a$pop4074 / 1000, 0, lang, int = TRUE) },
    nN      = nN_pct(sum(sub$tested), sum(sub$participants), s[[6]], lang),
    med_k   = med_iqr(sub[[s[[5]]]] / 1000, s[[6]]),
    sum     = fint(sum(sub[[s[[5]]]]), lang),
    med_int = med_iqr(sub[[s[[5]]]], 0, lang, int = TRUE),
    med_int_rng = med_iqr_rng(sub[[s[[5]]]], 0, lang, int = TRUE),
    med_rng = med_iqr_rng(sub[[s[[5]]]], s[[6]]),
    ratio   = fdec(100 * sum(sub$tested) / sum(sub$participants), s[[6]]),
    npct    = n_pct(sum(sub[[s[[5]]]]), sum(sub$tested), s[[6]], lang),
    npct_y  = n_pct(sum(sub$y), sum(sub$tested), s[[6]], lang),
    med     = med_iqr(sub[[s[[5]]]], s[[6]]),
    mean    = mean_sd(sub[[s[[5]]]], s[[6]]),
    stop("未知の stat: ", st))
}

build_t <- function(d, lang) {
  li <- if (lang == "en") 2 else 3
  do.call(rbind, lapply(spec, function(s) {
    if (s[[1]] == "H") {
      data.frame(lab = s[[li]], pooled = "", fy2018 = "", fy2023 = "", kind = "H", stringsAsFactors = FALSE)
    } else {
      v <- vapply(COLS, function(yy) cell(s, d[d$year %in% yy, ], lang), "")
      data.frame(lab = s[[li]], pooled = v[["pooled"]], fy2018 = v[["fy2018"]],
                 fy2023 = v[["fy2023"]], kind = "D", stringsAsFactors = FALSE)
    }
  }))
}

# ---- 丸め前の数値（照合用 CSV）----------------------------------------------
build_num <- function(d) {
  num_rows <- list()
  for (s in spec) {
    if (s[[1]] != "D" || !(s[[4]] %in% c("mean", "med", "med_int", "med_int_rng", "med_rng", "ratio", "nN", "med_k", "sum", "npct", "npct_y"))) next
    v <- if (s[[4]] == "npct_y") "y" else s[[5]]
    for (cn in names(COLS)) {
      x <- d[[v]][d$year %in% COLS[[cn]]]
      q <- quantile(x, c(0.25, 0.5, 0.75), type = 7, names = FALSE)
      num_rows[[length(num_rows) + 1]] <- data.frame(
        variable = if (s[[4]] %in% c("ratio", "nN")) "tested_over_participants" else if (s[[4]] == "med_k") paste0(v, "_count") else v, column = cn, n = length(x), sum = sum(x),
        mean = mean(x), sd = sd(x), q1 = q[1], median = q[2], q3 = q[3], min = min(x), max = max(x),
        denom_tested = sum(d$tested[d$year %in% COLS[[cn]]]),
        participants = sum(d$participants[d$year %in% COLS[[cn]]]),
        pooled_ratio_pct = 100 * sum(d$tested[d$year %in% COLS[[cn]]]) / sum(d$participants[d$year %in% COLS[[cn]]]),
        stringsAsFactors = FALSE)
    }
  }
  do.call(rbind, num_rows)
}

# =============================================================================
# 3. タイトル・脚注
# =============================================================================
make_txt <- function(id, ds) {
  ms <- ds$den_sup; nf <- ds$floor_n
  b_en <- if (FALSE)   # 10b のパターンB用の文（今回は使わない）
     paste0(
    " In this sensitivity dataset, the 121 denominator cells that had no published age group and a ",
    "derived upper bound of at least 10 were set to 10 instead of 1 (",
    fint(ds$den10, "en"), " additional participants).") else ""
  b_ja <- if (FALSE)   # 10b のパターンB用の文（今回は使わない）
     paste0(
    "この感度分析用データでは、分母の秘匿セルのうち、公表された年齢区分がなく県残差から導かれる上限が10以上の",
    "121セルを1ではなく10とした（受診者数は", fint(ds$den10, "ja"), "人増加）。") else ""
  list(
   en = list(
    title = paste0("Table 1: Characteristics of the 335 secondary medical areas and their specific ",
                   "health check-up participants, fiscal years 2018", ENDASH, "23"),
    note = paste0(
     "Data are n, n/N (%), n (%), median (IQR), or mean (SD); region-years were not weighted by population. ",
     "Model covariates are shown as the mean (SD) used for standardisation and other continuous variables as median (IQR). ",
     "Specific health check-up participants are respondents to questionnaire item 1, published for every area, sex, and year ",
     "without suppression; N for participants with a recorded eGFR is the number of participants. ",
     "Participant counts are person-records summed over fiscal years. Population and the population aged 40", ENDASH, "74 years ",
     "(the denominator of health check-up uptake) are from the 2020 census and are the same in every column. The number of women is the sum of the sex-specific area ",
     "totals; the number aged 65", ENDASH, "74 years is the sum of each area's published age-group counts, with ",
     "suppressed age groups allocated by the prefecture's age distribution, as for the expected numbers. Standardised ",
     "ratio=observed/expected number with eGFR <30 mL/min per 1", MDOT, "73 m², by indirect ",
     "standardisation for sex, 5-year age group, and fiscal year. The pooled means and SDs are those used ",
     "to standardise the covariates, so 1 SD in table 2, table 3, and figures 2", ENDASH, "4 corresponds to ",
     "the SD shown here. No values were missing. Cells suppressed by the data provider (sex-specific ",
     "area totals, six fiscal years combined) were set to the sum of their published age-group counts ",
     "when at least one age group was published (", sum(nf), " cells) and otherwise to 1: eGFR tabulation ",
     ms[["eGFR"]], " (", ds$num_sup, " in the outcome numerator), HbA1c ", ms[["HbA1c"]],
     ", systolic blood pressure ", ms[["SBP"]], ", proteinuria ", ms[["proteinuria"]],
     ", BMI ", ms[["BMI"]], ", and anaemia ", ms[["anaemia"]], ".", b_en,
     " JADI rank: a composite of eight census variables (proportions of older-couple households, ",
     "older single-person households, lone-mother households, rented households, sales, service, ",
     "and security workers, agriculture, forestry, and fishery workers, and blue-collar workers, ",
     "and the unemployment rate) weighted by the method of Nakaya and colleagues{sup:19,20} and ",
     "normalised as a population-weighted cumulative rank (0", ENDASH, "1); higher values denote greater ",
     "deprivation. Social capital follows the framework of Fraser:{sup:17} 21 structural ",
     "indicators were transformed to 0", ENDASH, "1 and averaged with equal weights within each dimension; ",
     "bonding (seven indicators) covers the homogeneity of the resident population; bridging ",
     "(eight) covers voluntary activity, electoral turnout, community learning centres and ",
     "libraries, and organisational density; and linking (six) covers the staffing density of ",
     "municipal employees, prefectural employees, and police, with electoral and assembly ",
     "measures; higher values denote richer social capital. Health-care resources are per 10 000 ",
     "population in the 2020 census. Municipal public health nurses: regular full-time municipal ",
     "nurses in the Survey of Public Health Nursing Activities, excluding part-time and ",
     "prefecture-employed nurses (public health centre nurses are included in designated and core ",
     "cities and Tokyo's special wards). General hospitals: hospitals with 20 beds or more, ",
     "excluding psychiatric hospitals (Survey of Medical Institutions). Clinics: facilities with ",
     "fewer than 20 beds, excluding dental-only clinics (same survey). Nephrologists: physicians ",
     "working in medical facilities who reported nephrology, possibly among other specialties ",
     "(biennial Survey of Physicians, Dentists and Pharmacists). ",
     "BMI=body-mass index. eGFR=estimated glomerular filtration rate. HbA1c=glycated haemoglobin. ",
     "IQR=interquartile range. JADI=Japanese Areal Deprivation Index. SD=standard deviation.")),
   ja = list(
    title = "表1：分析対象とした335二次医療圏とその特定健診受診者の特性（2018〜23年度）",
    note = paste0(
     "数値は n、n/N（%）、n（%）、中央値（IQR）または平均（SD）であり、地域年は人口で重み付けしていない。",
     "モデルの共変量は標準化に用いた平均（SD）で、それ以外の連続量は中央値（IQR）で示した。",
     "特定健診受診者数は質問票の質問1への回答者数（二次医療圏・性別・年度ごとに秘匿なく公表）であり、",
     "eGFRが記録された受診者数のNは特定健診受診者数である。eGFR測定率＝eGFRが記録された受診者数／特定健診受診者数。",
     "受診者数は年度ごとの延べ数である。人口と40〜74歳人口（特定健診受診率の分母）は2020年国勢調査の値で、全列に共通である。",
     "女性の人数は二次医療圏×性別の集計の合計であり、65〜74歳の人数は、期待数と同様に、各圏で公表された",
     "年齢区分の人数の合計（秘匿された年齢区分は県の年齢構成で配分）である。",
     "標準化比＝eGFR 30 mL/min/1", MDOT, "73 m²未満の観測数／期待数（性別・5歳年齢階級・年度による",
     "間接標準化）。全期間列の平均とSDは各共変量の標準化に用いた値であり、表2・表3および図2〜4の",
     "「1標準偏差」はここに示したSDに相当する。欠測はない。データ提供者が秘匿したセル",
     "（二次医療圏×性別、6年度計）は、公表された年齢区分が1つでもあればその合計（", sum(nf),
     "セル）、なければ1とした。秘匿セル数は、eGFRの集計表", ms[["eGFR"]], "（うちアウトカムの分子", ds$num_sup,
     "）、HbA1c ", ms[["HbA1c"]], "、収縮期血圧", ms[["SBP"]], "、尿蛋白", ms[["proteinuria"]],
     "、BMI ", ms[["BMI"]], "、貧血", ms[["anaemia"]], "である。", b_ja,
     "日本版地域剥奪指標（JADI）順位：国勢調査の8変数（高齢夫婦世帯割合、高齢単身世帯割合、母子世帯割合、借家世帯割合、販",
     "売・サービス・保安職就業者割合、農林漁業職就業者割合、ブルーカラー職就業者割合、完全失業率）を中谷らの方法[19,20]",
     "で重み付けして合成した指数を、人口で重み付けした累積順位（0", ENDASH, "1）として正規化したもの。値が大きいほど社会経済的に不利で",
     "ある。ソーシャルキャピタル：Fraserの枠組み[17]に従い、21の構造的指標を0", ENDASH, "1に変換し、次元ごとに等重みで平均",
     "した。結束型（7指標）は住民構成の同質性、橋渡し型（8指標）はボランティア活動、選挙の投票、公民館・図書館、組織の密度、",
     "連結型（6指標）は市区町村職員・都道府県職員・警察官の配置密度と選挙・議会に関する指標からなる。値が大きいほどその次元が",
     "豊かである。医療資源はいずれも2020年国勢調査人口1万人あたり。行政保健師数：保健師活動領域調査による市町村の常勤正規",
     "職員数（非常勤と都道府県雇用の保健師を除く。政令市・中核市・東京都特別区では保健所勤務の保健師を含む）。一般病院数：医療",
     "施設調査による病院（20床以上）のうち精神科病院を除く施設数。一般診療所数：同調査による診療所（無床または19床以下）の",
     "うち歯科医業のみの施設を除く施設数。腎臓内科医師数：医師・歯科医師・薬剤師統計（隔年）の医療施設従事医師のうち、診療科（",
     "複数回答）に腎臓内科を挙げた実人数。",
     "BMI＝体格指数。eGFR＝推算糸球体濾過量。HbA1c＝ヘモグロビンA1c。IQR＝四分位範囲。JADI＝日本版地域剥奪指標。",
     "SD＝標準偏差。")))
}

# ---- 脚注の {sup:19,20} を上付きの文献番号として出力する ----
note_fpar <- function(txt, fp, pp) {
  parts  <- regmatches(txt, gregexpr("\\{sup:[^}]*\\}|[^{]+", txt))[[1]]
  fp_sup <- update(fp, vertical.align = "superscript")
  runs <- lapply(parts, function(s) {
    if (startsWith(s, "{sup:")) ftext(sub("^\\{sup:(.*)\\}$", "\\1", s), fp_sup) else ftext(s, fp)
  })
  do.call(fpar, c(runs, list(fp_p = pp)))
}

HEADERS <- list(
  en = c("", paste0("Pooled, 2018", ENDASH, "23"), "Fiscal year 2018", "Fiscal year 2023"),
  ja = c("", "全期間（2018〜23年度）", "2018年度", "2023年度"))
WIDTHS <- list(en = c(2.90, 1.20, 1.20, 1.20), ja = c(2.50, 1.33, 1.33, 1.33))

# =============================================================================
# 4. flextable 化（08_Tables_LANWPC_docx.R の mk_ft と同一仕様）
# =============================================================================
mk_ft <- function(df, headers, widths, fontname) {
  kind <- df$kind
  dat  <- df[, setdiff(names(df), "kind"), drop = FALSE]
  names(dat) <- paste0("c", seq_along(dat))
  ft <- flextable(dat)
  ft <- set_header_labels(ft, values = setNames(as.list(headers), names(dat)))
  ft <- font(ft, fontname = fontname, part = "all")
  ft <- fontsize(ft, size = SZ_BODY, part = "all")
  ft <- bold(ft, bold = TRUE, part = "header")
  ft <- bold(ft, i = which(kind == "H"), j = 1, bold = TRUE, part = "body")
  ft <- align(ft, align = "left", part = "all")
  ft <- padding(ft, padding.top = 1, padding.bottom = 1,
                padding.left = 3, padding.right = 3, part = "all")
  ft <- line_spacing(ft, space = 1, part = "all")
  bd <- fp_border(color = "black", width = 0.5)
  ft <- border_outer(ft, part = "all", border = bd)
  ft <- border_inner_h(ft, part = "all", border = bd)
  ft <- border_inner_v(ft, part = "all", border = bd)
  for (i in seq_along(widths)) ft <- width(ft, j = i, width = widths[i])
  ft
}

# =============================================================================
# 5. 出力（データセットごと）
# =============================================================================
for (id in IDS) {
  ds  <- build_dataset(id)
  d   <- ds$d
  TXT <- make_txt(id, ds)
  write.csv(build_num(d), file.path(OUT_DIR, paste0("Table1_数値_", id, ".csv")),
            row.names = FALSE, fileEncoding = "UTF-8")
  shown <- list()
  for (lang in LANGS) {
    fontname <- if (lang == "en") FONT_EN else FONT_JA
    t1 <- build_t(d, lang)
    shown[[lang]] <- t1

    # ---- 表の自己検証 ------------------------------------------------------
    vals <- unlist(t1[t1$kind == "D", c("pooled", "fy2018", "fy2023")], use.names = FALSE)
    bad <- grep("[0-9]\\.[0-9]|NA|NaN|Inf", vals, value = TRUE)
    if (length(bad)) stop("表示値に不正な文字列: ", paste(bad, collapse = ", "), call. = FALSE)
    if (any(vals == "")) stop("空のデータセルがあります", call. = FALSE)

    ft <- mk_ft(t1, HEADERS[[lang]], WIDTHS[[lang]], fontname)
    fp_title <- fp_text(font.family = fontname, font.size = SZ_HEAD, bold = TRUE)
    fp_note  <- fp_text(font.family = fontname, font.size = SZ_NOTE)
    pp <- fp_par(text.align = "left", padding.top = 0, padding.bottom = 4, line_spacing = 1)

    doc <- read_docx()
    doc <- body_add_fpar(doc, fpar(ftext(TXT[[lang]]$title, fp_title), fp_p = pp))
    doc <- body_add_flextable(doc, ft)
    doc <- body_add_fpar(doc, note_fpar(TXT[[lang]]$note, fp_note, pp))

    outfile <- file.path(OUT_DIR, if (lang == "en") paste0("Table1_Baseline_LANWPC_", id, ".docx")
                                  else paste0("表1_ベースライン_LANWPC_ja_", id, ".docx"))
    print(doc, target = outfile)
    cat("saved:", outfile, "\n")
  }
  disp <- data.frame(
    label_en = shown$en$lab, pooled_en = shown$en$pooled, fy2018_en = shown$en$fy2018, fy2023_en = shown$en$fy2023,
    label_ja = shown$ja$lab, pooled_ja = shown$ja$pooled, fy2018_ja = shown$ja$fy2018, fy2023_ja = shown$ja$fy2023,
    kind = shown$en$kind, stringsAsFactors = FALSE)
  write.csv(disp, file.path(OUT_DIR, paste0("Table1_表示値_", id, ".csv")), row.names = FALSE, fileEncoding = "UTF-8")
  cat(sprintf("[%s] 本文照合用: 検査件数 %s／eGFR<30 %s／割合 %s%%\n\n", id,
              fint(sum(d$tested), "en"), fint(sum(d$y), "en"), fdec(100 * sum(d$y) / sum(d$tested), 3)))
}
cat("完了:", OUT_DIR, "\n")
