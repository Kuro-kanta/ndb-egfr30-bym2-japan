# This copy is intentionally callable only from the isolated launcher.
if (!identical(Sys.getenv("RQ12_EXECUTION"), "fit")) stop("Inference disabled: use 00_run.R --fit", call.=FALSE)
if (!nzchar(Sys.getenv("A30_PROJ_DIR"))) stop("Missing isolated run directory")
.rq_batch <- dirname(normalizePath(Sys.getenv("A30_PROJ_DIR"), winslash="/", mustWork=TRUE))
for (.rq_name in c("source_manifest.csv", "prepared_manifest.csv")) {
  .rq_m <- read.csv(file.path(.rq_batch, .rq_name), check.names=FALSE, fileEncoding="UTF-8-BOM")
  stopifnot(all(file.exists(.rq_m$path)), identical(unname(tools::md5sum(.rq_m$path)), as.character(.rq_m$md5)))
}
rm(.rq_batch, .rq_m, .rq_name)
# =============================================================================
# 09_TableS4_時空間構造選択_WAIC.R
#   付録 表S4：共変量を含まない5構成のWAIC比較（時空間ランダム効果の構造選択）
# =============================================================================
# 【目的】
#   本文Methods「データの時空間構造を特徴づけるため、共変量を除外し、空間ランダム
#   効果を出発点として時間ランダム効果と時空間交互作用を段階的に加えた5つの時空間
#   モデルを評価した。最良のモデルはWAICに基づいて特定し、以降のすべてのモデルの
#   骨格として用いた（付録の表S4）」に対応する数値を、独立した1本のスクリプトとして
#   再現し、表S4の形で出力する。
#
# 【先行研究との対応（Hamroun et al. 2025, Clin Kidney J 18:sfaf266）】
#   先行研究のMethodsは
#     "we evaluated multiple spatiotemporal models excluding covariates ...
#      The optimal model was identified based on WAIC"
#   と記述している。本研究が実際に評価したのは下記の**入れ子の5構成**であり、
#   「時間効果と時空間交互作用のすべての組み合わせ」（RW1単独・地域年単独）は
#   評価していない。そのため本スクリプトでは「段階的に加えた5つの」構成として扱い、
#   specs（S0〜S4）と1対1で対応させている。構造の名称を変える場合はここも直すこと。
#
#     S0  なし（ポアソン変動のみ）
#     S1  地域（独立iid）
#     S2  地域（BYM2）
#     S3  BYM2 ＋ 時間ランダムウォーク（RW1）
#     S4  BYM2 ＋ RW1 ＋ 地域年（Knorr-Held type I）   ← 主分析の骨格
#
#   S0→S1/S2 のWAIC低下 = ポアソン変動を超える地域差の存在
#   S1→S2 のWAIC低下   = その地域差が空間的に構造化されていること
#     （本文第3段落「空間依存に最も直接関わる比較」はこの差である）
#
# 【02_Fig1_超過確率地図.R との関係】
#   S0〜S4の推定そのものは 02_Fig1 の STEP3 が既に行っている。本スクリプトは
#   その**キャッシュ（03_outputs/Fig1_A30/_cache/eGFR30_S*.rds）を再利用**し、
#   モデル選択の手順と表S4の生成だけを担う。specs の定義は 02_Fig1 から逐語
#   コピーしており、独自の変更はしていない。02_Fig1 は無改変（既存Fig1の
#   再現性に影響しない）。キャッシュが無い構成があればそれだけ推定する。
#   FORCE_REFIT <- TRUE で5構成すべてを再推定できる（再現性確認用）。
#
# 【入力】
#   <PROJ>/01_data/spatiotemporal_bym2_data_6時点_A30.csv
#   <PROJ>/03_outputs/Fig1_A30/_cache/eGFR30_S{0..4}_*.rds        （02_Fig1 が作成）
#   <PROJ>/03_outputs/Fig1_A30/00_WAIC構造比較_共変量なし_eGFR30_A30.csv（照合用・任意）
#   sma_boundaries.geojson（S2〜S4の空間グラフ）
#
# 【出力】既定では**ファイルを書かない**。コンソールに表S4（日本語・英語の
#   Markdown）まで表示するので、まずはそれを確認すること。
#   SAVE_OUTPUTS <- TRUE にしたときのみ <PROJ>/03_outputs/TableS4/ に保存する：
#     TableS4_時空間構造選択_eGFR30.csv  … 丸めない生値（OSF公開用）
#     TableS4_ja.md / TableS4_en.md      … 原稿貼付用（mid-dot「·」・桁区切り空白）
#
# 【実行方法】
#   本スクリプトは 00_run.R（--fit --figures）から呼び出される。単独実行は想定しない。
#
#   本パッケージでは 00_run.R が環境変数 A30_PROJ_DIR を設定する。単独で実行する場合は事前に
#     Sys.setenv(A30_PROJ_DIR = "<入力フォルダ>")
#   を設定し、使用後は Sys.unsetenv("A30_PROJ_DIR") で消す（環境変数はRセッションに残る）。
# =============================================================================

# ---- 実行制御 ---------------------------------------------------------------
FORCE_REFIT      <- FALSE  # TRUE でキャッシュを無視して5構成すべて再推定
INLA_VERBOSE     <- FALSE  # TRUE で inla() の詳細ログ
SAVE_OUTPUTS     <- FALSE  # TRUE のときだけ CSV / Markdown を書き出す
CHECK_MANUSCRIPT <- FALSE   # 外部の参照値との突き合わせ（本パッケージでは参照値を同梱しない）

# 照合用の参照WAICを入れるベクトル（空のまま。計算には使わない）。
MANUSCRIPT_WAIC <- numeric(0)

# ---- セットアップ（02_Fig1 と同じ自己位置解決 → _setup_A30.R を source）------
source(local({
  .resolve <- function() {
    args <- commandArgs(trailingOnly = FALSE)
    m <- grep("^--file=", args)
    if (length(m) > 0) {
      p <- sub("^--file=", "", args[m[1]])
      return(dirname(normalizePath(p, winslash = "/", mustWork = FALSE)))
    }
    n <- sys.nframe()
    if (n > 0) {
      for (i in seq_len(n)) {
        of <- tryCatch(get("ofile", envir = sys.frame(i), inherits = FALSE),
                       error = function(e) NULL)
        if (!is.null(of) && is.character(of) && nzchar(of[1])) {
          return(dirname(normalizePath(of[1], winslash = "/", mustWork = FALSE)))
        }
      }
    }
    if (requireNamespace("rstudioapi", quietly = TRUE)) {
      p <- tryCatch(rstudioapi::getSourceEditorContext()$path, error = function(e) "")
      if (!is.null(p) && nzchar(p)) {
        return(dirname(normalizePath(p, winslash = "/", mustWork = FALSE)))
      }
    }
    normalizePath(getwd(), winslash = "/", mustWork = FALSE)
  }
  .d <- .resolve()
  .cands <- c(file.path(.d, "_setup_A30.R"),
              file.path(getwd(), "_setup_A30.R"),
              file.path(getwd(), "02_R", "_setup_A30.R"))
  .hit <- .cands[file.exists(.cands)]
  if (length(.hit) == 0L) {
    stop(paste0("\n[_setup_A30.R が見つかりません]\n  探索したパス:\n    ",
                paste(.cands, collapse = "\n    "), "\n\n",
                "  対処: setwd(\"<プロジェクトルート>/RQ1,2論文投稿用_eGFR/02_R\") から実行\n"),
         call. = FALSE)
  }
  assign("A30_SETUP_PATH", normalizePath(.hit[1], winslash = "/"), envir = globalenv())
  .hit[1]
}), encoding = "UTF-8", local = FALSE)

# ---- 対象フォルダの決定（既定＝主分析 共変量も秘匿１）-----------------------
R02_DIR       <- dirname(A30_SETUP_PATH)
.default_proj <- file.path(R02_DIR, "秘匿セル1埋め", "共変量も秘匿１")

if (nzchar(Sys.getenv("A30_PROJ_DIR"))) {
  PROJ <- normalizePath(Sys.getenv("A30_PROJ_DIR"), winslash = "/", mustWork = TRUE)
  cat(sprintf("\n[A30_PROJ_DIR] 環境変数で指定されたフォルダを使います: %s\n", PROJ))
  if (!identical(normalizePath(PROJ, winslash = "/"),
                 normalizePath(.default_proj, winslash = "/", mustWork = FALSE))) {
    cat("  入力フォルダは A30_PROJ_DIR で指定されています。\n")
  }
} else if (dir.exists(.default_proj)) {
  PROJ <- normalizePath(.default_proj, winslash = "/", mustWork = TRUE)
} else {
  PROJ <- A30_DIR   # _setup_A30.R の既定（秘匿セル1埋め）
  cat("\n[注記] 共変量も秘匿１フォルダが見つからないため、_setup_A30.R の既定を使います。\n")
}

if (nzchar(Sys.getenv("A30_HBA1C_4CAT_OVERRIDE"))) {
  cat(sprintf("[注記] A30_HBA1C_4CAT_OVERRIDE が残留しています: %s\n",
              Sys.getenv("A30_HBA1C_4CAT_OVERRIDE")))
  cat("  本スクリプトは共変量を使わないため影響しませんが、他スクリプトへの残留に注意。\n")
}

DATA_PATH <- file.path(PROJ, "01_data", "spatiotemporal_bym2_data_6時点_A30.csv")
if (!file.exists(DATA_PATH)) {
  .alt <- file.path(PROJ, "01_data", "spatiotemporal_bym2_data_6時点_A30_1埋め版.csv")
  if (!file.exists(.alt)) {
    stop(sprintf("\n[パネルが見つかりません]\n  %s\n  %s\n", DATA_PATH, .alt), call. = FALSE)
  }
  cat(sprintf("[注記] 標準名のパネルが無いため 1埋め版を使います: %s\n", basename(.alt)))
  DATA_PATH <- .alt
}
OUT_DIR        <- file.path(PROJ, "03_outputs")
FIG1_OUT_DIR   <- file.path(OUT_DIR, "Fig1_A30")
FIG1_CACHE_DIR <- file.path(FIG1_OUT_DIR, "_cache")   # 02_Fig1 と共有（読み書き）
S4_OUT_DIR     <- file.path(OUT_DIR, "TableS4")
dir.create(FIG1_CACHE_DIR, showWarnings = FALSE, recursive = TRUE)

cat("\n--- 表S4（時空間構造選択）のパス設定 ---\n")
cat(sprintf("  対象フォルダ: %s\n", PROJ))
cat(sprintf("  入力パネル  : %s\n", DATA_PATH))
cat(sprintf("  キャッシュ  : %s\n", FIG1_CACHE_DIR))
cat(sprintf("  保存        : %s\n", if (isTRUE(SAVE_OUTPUTS)) S4_OUT_DIR else "しない（SAVE_OUTPUTS = FALSE）"))

# =============================================================================
# 1. 空間グラフ・パネル・制約行列（02_Fig1 STEP1・STEP2 と同一処理）
# =============================================================================
banner("STEP 1 / 5  空間隣接グラフの構築（build_graph() 再利用）")
gr  <- build_graph()
gdf <- gr$gdf; N <- gr$N; g <- gr$g

YEARS <- 2018:2023
T  <- length(YEARS)
NT <- N * T

A_year <- matrix(0, T, NT)
for (t in 1:T) A_year[t, ((t - 1) * N + 1):(t * N)] <- 1
A_region <- matrix(0, N, NT)
for (i in 1:N) A_region[i, ((1:T) - 1) * N + i] <- 1
A_region <- A_region[-N, , drop = FALSE]
A_constr <- rbind(A_year, A_region)
e_constr <- rep(0, nrow(A_constr))

banner("STEP 2 / 5  A30パネルの読み込み（共変量なし・軽量処理）")
df1 <- read.csv(DATA_PATH, fileEncoding = "UTF-8", check.names = FALSE)
code_col <- grep("二次医療圏コード", names(df1), value = TRUE)[1]
stopifnot(!is.na(code_col), all(c("y", "offset", "year") %in% names(df1)))
df1$sma_code <- sprintf("%04d", as.integer(df1[[code_col]]))
df1$idarea <- match(df1$sma_code, gdf$sma_code)
df1$idtime <- match(df1$year, YEARS)
df1$id_st  <- (df1$idtime - 1L) * N + df1$idarea
df1$y <- as.integer(round(df1$y))
stopifnot(nrow(df1) == NT, all(!is.na(df1$idarea)), all(df1$offset > 0))
cat(sprintf("  %d行（%d圏 × %d年）、y合計 %d、offset範囲 %.2f〜%.2f\n",
            nrow(df1), N, T, sum(df1$y), min(df1$offset), max(df1$offset)))

# ---- パネル指紋（キャッシュ誤用の防止）--------------------------------------
# _setup_A30.R の compute_offset_md5() と同じ考え方。ここでは y と offset の
# 両方を1つのmd5にまとめ、キャッシュ内の fit が「いま読んだパネル」で推定された
# ものかどうかを機械的に確かめる。
panel_fp <- function(y, offset) {
  tf <- tempfile(fileext = ".txt"); on.exit(unlink(tf), add = TRUE)
  writeLines(c(sprintf("%.0f", as.numeric(y)), sprintf("%.10g", as.numeric(offset))), tf)
  unname(tools::md5sum(tf))
}
FP_NOW <- panel_fp(df1$y, df1$offset)
cat(sprintf("  パネル指紋(y+offset md5): %s\n", FP_NOW))

`%||%` <- function(a, b) if (is.null(a) || length(a) == 0L) b else a

# キャッシュ済み fit から、推定に使われたデータの指紋を復元する
# （inla() は呼び出し引数を fit$.args に保持している）
fp_of_fit <- function(fit) {
  d <- tryCatch(fit$.args$data, error = function(e) NULL)
  E <- tryCatch(fit$.args$E,    error = function(e) NULL)
  if (is.null(d) || is.null(d$y) || is.null(E)) return(NA_character_)
  tryCatch(panel_fp(d$y, E), error = function(e) NA_character_)
}
# INLAの設定（WAICはモード・積分戦略が違うと別物になりうる）
setting_now <- sprintf("inla.mode=%s / strategy=%s / int.strategy=%s",
                       inla.getOption("inla.mode"), CTRL_INLA$strategy, CTRL_INLA$int.strategy)
setting_of_fit <- function(fit) {
  ci <- tryCatch(fit$.args$control.inla, error = function(e) NULL)
  sprintf("inla.mode=%s / strategy=%s / int.strategy=%s",
          tryCatch(fit$.args$inla.mode %||% "?", error = function(e) "?"),
          ci$strategy %||% "?", ci$int.strategy %||% "?")
}

# =============================================================================
# 2. S0〜S4 の定義（02_Fig1_超過確率地図.R から逐語コピー）と推定
# =============================================================================
banner("STEP 3 / 5  共変量なし5構成の推定（キャッシュ再利用）")

specs <- list(
  S0_null = list(
    rhs = "",
    has_spatial = FALSE,
    desc = "ランダム効果なし（純Poisson、Poissonサンプリング変動のみ）",
    ja = "なし（ポアソン変動のみ）",
    en = "None (Poisson variation only)"),
  S1_iid = list(
    rhs = "f(idarea, model='iid', hyper=PC_PREC)",
    has_spatial = FALSE,
    desc = "地域iid（空間構造を仮定しない地域差）",
    ja = "地域（独立）",
    en = "Area (independent)"),
  S2_bym2 = list(
    rhs = "f(idarea, model='bym2', graph=g, scale.model=TRUE, hyper=PC_BYM2)",
    has_spatial = TRUE,
    desc = "地域BYM2（空間的に構造化された地域差）",
    ja = "地域（BYM2）",
    en = "Area (BYM2)"),
  S3_bym2_rw1 = list(
    rhs = paste("f(idarea, model='bym2', graph=g, scale.model=TRUE, hyper=PC_BYM2)",
                "f(idtime, model='rw1', scale.model=TRUE, hyper=PC_PREC)", sep = " + "),
    has_spatial = TRUE,
    desc = "BYM2 + 時間RW1",
    ja = "BYM2＋時間ランダムウォーク",
    en = "BYM2 + temporal random walk"),
  S4_bym2_rw1_int = list(
    rhs = paste("f(idarea, model='bym2', graph=g, scale.model=TRUE, hyper=PC_BYM2)",
                "f(idtime, model='rw1', scale.model=TRUE, hyper=PC_PREC)",
                "f(id_st, model='iid', hyper=PC_PREC, extraconstr=list(A=A_constr, e=e_constr))",
                sep = " + "),
    has_spatial = TRUE,
    desc = "BYM2 + RW1 + Type I時空間交互作用（本プロジェクトの標準構造）",
    ja = "BYM2＋時間ランダムウォーク＋地域年（Knorr-Held type I）",
    en = "BYM2 + temporal random walk + area–year (Knorr-Held type I)")
)

fit_structure <- function(id, rhs, label) {
  cache_path <- file.path(FIG1_CACHE_DIR, sprintf("eGFR30_%s.rds", id))

  if (!isTRUE(FORCE_REFIT) && file.exists(cache_path)) {
    cached <- readRDS(cache_path)
    fit <- cached$fit
    fp  <- fp_of_fit(fit)
    cat(sprintf("\n[%s] キャッシュを再利用: %s\n", id, basename(cache_path)))
    if (is.na(fp)) {
      cat("  [!] キャッシュ内のデータを復元できず、パネルとの一致を確認できません。\n")
      cat("      再現性を厳密に確かめる場合は FORCE_REFIT <- TRUE で再推定してください。\n")
    } else if (!identical(fp, FP_NOW)) {
      stop(sprintf(paste0("\n[%s] キャッシュが現在のパネルと一致しません。\n",
                          "  キャッシュ指紋: %s\n  現在のパネル  : %s\n",
                          "  対処: FORCE_REFIT <- TRUE で再推定するか、対象フォルダを見直してください。\n"),
                   id, fp, FP_NOW), call. = FALSE)
    } else {
      cat("  指紋一致（同一のy・offsetで推定されたキャッシュ）\n")
    }
    cat(sprintf("  推定時の設定: %s\n", setting_of_fit(fit)))
    return(list(fit = fit, elapsed_sec = cached$elapsed_sec %||% NA_real_, cached = TRUE))
  }

  form <- as.formula(paste("y ~ 1", if (nchar(rhs) > 0) paste("+", rhs) else ""),
                     env = globalenv())
  cat(sprintf("\n[%s] %s : 推定中…\n", id, label))
  t0 <- Sys.time()

  # with_ascii_wd(): 日本語・空白を含むパスで inla() を呼ぶと結果回収に失敗する
  # ことがあるため、ASCIIのみの作業ディレクトリへ一時退避する（00_setup.R 参照）
  run_inla <- function(vb) {
    with_ascii_wd({
      inla(form, family = "poisson", data = df1, E = df1$offset,
           control.compute = list(waic = TRUE),
           control.inla = CTRL_INLA, verbose = vb)
    })
  }
  fit <- tryCatch(run_inla(INLA_VERBOSE), error = function(e1) {
    if (!isTRUE(INLA_VERBOSE)) {
      cat(sprintf("  [%s] verbose=FALSE で失敗（%s）。verbose=TRUE で再試行します…\n",
                  id, conditionMessage(e1)))
      return(tryCatch(run_inla(TRUE), error = function(e2) {
        structure(list(error = conditionMessage(e2)), class = "sip_fit_error")
      }))
    }
    structure(list(error = conditionMessage(e1)), class = "sip_fit_error")
  })
  elapsed <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
  if (inherits(fit, "sip_fit_error")) {
    stop(sprintf("[%s] 推定に失敗しました: %s\n  INLA_VERBOSE <- TRUE で詳細ログを確認してください。",
                 id, fit$error), call. = FALSE)
  }
  cat(sprintf("  完了（%.1f秒）: WAIC=%.1f, pD(waic)=%.1f\n",
              elapsed, fit$waic$waic, fit$waic$p.eff))
  saveRDS(list(fit = fit, elapsed_sec = elapsed, panel_fp = FP_NOW,
               setting = setting_now, saved_at = format(Sys.time(), "%Y-%m-%d %H:%M:%S")),
          file = cache_path)
  list(fit = fit, elapsed_sec = elapsed, cached = FALSE)
}

res  <- list()
for (nm in names(specs)) res[[nm]] <- fit_structure(nm, specs[[nm]]$rhs, specs[[nm]]$desc)
fits <- lapply(res, function(r) r$fit)

# モード診断（WAICはモードが違うと比較できない）
cat("\n--- モード診断（mode.status は0付近が正常）---\n")
for (nm in names(fits)) {
  ms <- tryCatch(fits[[nm]]$mode$mode.status, error = function(e) NULL)
  cat(sprintf("  %-16s mode.status = %s\n", nm,
              if (is.null(ms)) "（未取得）" else paste(format(ms), collapse = ", ")))
}
cat(sprintf("  現在の設定: %s\n", setting_now))

# =============================================================================
# 3. 表S4 の組み立て
# =============================================================================
banner("STEP 4 / 5  表S4の組み立てと自己検証")

raw <- data.frame(
  model_id    = names(specs),
  label_ja    = vapply(specs, function(s) s$ja,   character(1)),
  label_en    = vapply(specs, function(s) s$en,   character(1)),
  description = vapply(specs, function(s) s$desc, character(1)),
  has_spatial = vapply(specs, function(s) s$has_spatial, logical(1)),
  WAIC        = vapply(fits,  function(m) m$waic$waic,  numeric(1)),
  p_eff_waic  = vapply(fits,  function(m) m$waic$p.eff, numeric(1)),
  stringsAsFactors = FALSE, row.names = NULL)
raw$delta_WAIC <- raw$WAIC - min(raw$WAIC)
raw[["構成"]] <- sub("_.*$", "", raw$model_id)   # S0〜S4

# --- 体裁（Lancet: 小数点は mid-dot「·」、千の位は半角スペース）--------------
MDOT <- "·"
round_half_up <- function(x, d = 1) sign(x) * floor(abs(x) * 10^d + 0.5) / 10^d
fmt <- function(x, d = 1) {
  gsub("\\.", MDOT, formatC(round_half_up(x, d), format = "f", digits = d, big.mark = " "))
}

tbl_ja <- data.frame(
  `構成`         = raw[["構成"]],
  `ランダム効果` = raw$label_ja,
  `WAIC`         = fmt(raw$WAIC, 1),
  `有効パラメータ数` = fmt(raw$p_eff_waic, 1),
  `ΔWAIC`        = fmt(raw$delta_WAIC, 1),
  check.names = FALSE, stringsAsFactors = FALSE)

tbl_en <- data.frame(
  `Model`            = raw[["構成"]],
  `Random effects`   = raw$label_en,
  `WAIC`             = fmt(raw$WAIC, 1),
  `Effective parameters` = fmt(raw$p_eff_waic, 1),
  `ΔWAIC`       = fmt(raw$delta_WAIC, 1),
  check.names = FALSE, stringsAsFactors = FALSE)

cat("\n===== 表S4（入れ子の順。原稿の並び）=====\n")
print(tbl_ja, row.names = FALSE)
cat("\n===== 参考: WAIC昇順 =====\n")
print(raw[order(raw$WAIC), c("model_id", "WAIC", "p_eff_waic", "delta_WAIC")], row.names = FALSE)

# ---- 自己検証 ---------------------------------------------------------------
cat("\n--- 自己検証 ---\n")
best_id <- raw$model_id[which.min(raw$WAIC)]
cat(sprintf(" 1) WAIC最良構成: %s（%s）\n", best_id, raw$label_ja[raw$model_id == best_id]))
if (!identical(best_id, "S4_bym2_rw1_int")) {
  cat("    ★最良がS4ではありません。主分析の構造（S4）と食い違います。\n")
  cat("      共変量モデルの構造選定を確認してください。\n")
}
w <- setNames(raw$WAIC, raw$model_id)
cat(sprintf(" 2) S1→S2（空間依存の直接証拠）: %s の低下\n", fmt(w["S1_iid"] - w["S2_bym2"], 1)))
cat(sprintf(" 3) S2→S3（時間RW1の追加）    : %s の%s\n",
            fmt(abs(w["S3_bym2_rw1"] - w["S2_bym2"]), 1),
            if (w["S3_bym2_rw1"] > w["S2_bym2"]) "上昇（期待数を年次別に標準化しているため）" else "低下"))
cat(sprintf(" 4) S3→S4（地域年変動の追加）  : %s の低下\n",
            fmt(w["S3_bym2_rw1"] - w["S4_bym2_rw1_int"], 1)))

# 既存の 02_Fig1 出力CSVとの照合（同じ推定が2系統で一致するかの確認）
fig1_csv <- file.path(FIG1_OUT_DIR, "00_WAIC構造比較_共変量なし_eGFR30_A30.csv")
if (file.exists(fig1_csv)) {
  ref <- read.csv(fig1_csv, fileEncoding = "UTF-8-BOM", check.names = FALSE)
  cmp <- merge(raw[, c("model_id", "WAIC")], ref[, c("model_id", "WAIC")],
               by = "model_id", suffixes = c("_now", "_fig1"))
  cmp$diff <- cmp$WAIC_now - cmp$WAIC_fig1
  cat("\n 5) 02_Fig1 出力CSVとの照合:\n")
  print(cmp, row.names = FALSE)
  if (max(abs(cmp$diff)) > 0.5) {
    cat("    ★0·5を超える差があります。同じデータ・同じ式でも、INLAの数値解の\n")
    cat("      当たり方（モード）が変わるとWAICは1〜2程度動きます。ΔWAICは数千の\n")
    cat("      オーダーなので結論は変わりませんが、表に載せる値はどのrunの値かを\n")
    cat("      1つに決め、表S4・本文・CSVで揃えてください。\n")
  } else {
    cat("    → 一致（|差| ≤ 0·5）\n")
  }
} else {
  cat("\n 5) 02_Fig1 出力CSVが無いため照合をスキップ\n")
}

# 原稿記載値との照合
if (isTRUE(CHECK_MANUSCRIPT)) {
  cat("\n 6) 原稿記載値との照合（小数第1位）:\n")
  ok <- TRUE
  for (id in raw$model_id) {
    if (!id %in% names(MANUSCRIPT_WAIC)) next
    d <- round_half_up(raw$WAIC[raw$model_id == id], 1) - MANUSCRIPT_WAIC[[id]]
    flag <- if (abs(d) < 0.05) "一致" else sprintf("不一致（差 %s）", fmt(d, 1))
    if (abs(d) >= 0.05) ok <- FALSE
    cat(sprintf("    %-16s 計算 %12s / 原稿 %12s  … %s\n",
                id, fmt(raw$WAIC[raw$model_id == id], 1), fmt(MANUSCRIPT_WAIC[[id]], 1), flag))
  }
  if (!ok) {
    cat("    ★不一致があります。本スクリプト冒頭の MANUSCRIPT_WAIC と今回の値を\n")
    cat("      見比べ、どちらを採用するか決めてから転記してください。\n")
  }
}

# =============================================================================
# 4. 原稿貼付用 Markdown（コンソール表示。保存は SAVE_OUTPUTS = TRUE のときのみ）
# =============================================================================
banner("STEP 5 / 5  原稿貼付用の表S4")

md_table <- function(tb, align = c("l", "l", "r", "r", "r")) {
  c(paste0("| ", paste(names(tb), collapse = " | "), " |"),
    paste0("|", paste0(ifelse(align == "r", "---:", "---"), collapse = "|"), "|"),
    apply(tb, 1, function(r) paste0("| ", paste(r, collapse = " | "), " |")))
}

legend_ja <- paste0(
  "ΔWAICは今回の最良モデル（", sub("_.*$", "", best_id), "）との差。値が小さいほど適合度と簡潔性のバランスが良い。",
  "有効パラメータ数はWAICに基づくペナルティ項。各構成の差は今回の推定値から評価する。",
  "推定はいずれも共変量を含まず、335二次医療圏×6年（2018〜2023年度）のポアソンモデル。",
  "オフセットは方式別に作成した性・年齢階級・年度による間接標準化期待数。")
legend_en <- paste0(
  "Delta WAIC is the difference from the current best model (", sub("_.*$", "", best_id), "). ",
  "Lower values indicate a better balance of fit and parsimony. Effective parameters is the WAIC penalty term. ",
  "All models exclude covariates and are Poisson models over 335 secondary medical areas and six fiscal years (2018-2023). ",
  "Expected counts are standardized by sex, age group and year within each imputation method.")

lines_ja <- c(
  "**表S4　共変量を含まない5つの時空間構成のWAIC比較**", "",
  md_table(tbl_ja), "",
  paste0("**凡例：**", legend_ja))
lines_en <- c(
  "**Table S4  WAIC comparison of five spatiotemporal specifications without covariates**", "",
  md_table(tbl_en), "",
  paste0("**Legend:** ", legend_en))

cat("\n----- 日本語版 -----\n"); cat(paste(lines_ja, collapse = "\n"), "\n")
cat("\n----- 英語版 -----\n");   cat(paste(lines_en, collapse = "\n"), "\n")

if (isTRUE(SAVE_OUTPUTS)) {
  dir.create(S4_OUT_DIR, showWarnings = FALSE, recursive = TRUE)
  save_csv_excel(raw[, c("構成", "model_id", "label_ja", "label_en", "description",
                         "has_spatial", "WAIC", "p_eff_waic", "delta_WAIC")],
                 file.path(S4_OUT_DIR, "TableS4_時空間構造選択_eGFR30.csv"))
  save_text_utf8(lines_ja, file.path(S4_OUT_DIR, "TableS4_ja.md"))
  save_text_utf8(lines_en, file.path(S4_OUT_DIR, "TableS4_en.md"))
  cat(sprintf("\n保存しました: %s\n", S4_OUT_DIR))
} else {
  cat("\n[保存なし] ファイルに残す場合は冒頭の SAVE_OUTPUTS <- TRUE にして再実行してください。\n")
}
