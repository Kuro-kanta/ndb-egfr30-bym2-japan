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
# Fig1（A30版）: 共変量なしWAIC構造比較 + 超過確率地図
# =============================================================================
# 目的:
#   1) 共変量なしのeGFR<30モデルで、時空間ランダム効果の構造（S0〜S4）をWAICで
#      比較する。Hamroun et al. (2025, Clin Kidney J 18:sfaf266) のMethodsに
#      準拠した最小構成:
#        "we evaluated multiple spatiotemporal models excluding covariates...
#         The optimal model was identified based on WAIC"
#        "we calculated the posterior probability that the spatial RR
#         exceeded 1... thresholds of 0.2 and 0.8"
#      frequentistのfunnel plot・過剰分散検定・Moran's Iの代わりに、WAICに
#      よるモデル構造比較で「地域差の存在」と「その空間構造化」の両方を
#      同じベイズ枠組みの中で評価する。
#        S0→S1/S2でWAICが改善 = Poisson変動を超える地域差が存在する
#        S1→S2でWAICが改善    = その地域差は空間的に構造化されている
#      frequentist版の予備診断（funnel plot・Pearson/Dean検定・Moran's I/LISA/
#      Gi*）は run_A30_RQ1補助診断_funnel_過剰分散_Moran.R に別途用意しており、
#      必要になれば単独で実行できる（本スクリプトの実行には不要）。
#
#   2) 選定された構造の事後超過確率 P(RR>1) と事後中央値RRを算出する
#      （既存 Step5_超過確率_6時点版.R と同一ロジック。閾値0.8/0.2）。
#
#   3) Fig1（2パネル：(a)事後中央値RR地図 (b)超過確率3分類地図）を、
#      日本語版・英語版 × PDF/PNG で出力する（投稿用、LANWPC）。
#
# 【共通基盤の再利用について】
#   run_A30_コア12.R と同じ _setup_A30.R を source することで、以下を
#   独自実装せず共有する（重複コード・設定の食い違いを避けるため）:
#     - 自己位置解決ヘッダー（Rscript / source() / RStudio のいずれでも動く）
#     - build_graph()      : 空間隣接グラフ（Queen+KNN補完）
#     - with_ascii_wd()    : inla() 呼び出し時の作業ディレクトリASCII退避
#         【重要】本プロジェクトのパスは日本語・空白を含むため、これを
#         挟まずに inla() を呼ぶと「The inla result collection failed.」
#         で失敗することがある（00_setup.R 参照）。S0〜S4 のすべての
#         inla() 呼び出しをこれで包んでいる。
#     - banner() / save_csv_excel() : 既存スクリプトと同じ出力書式
#     - PC_PREC / PC_BYM2 / CTRL_INLA / DATA_PATH / OUT_DIR / GEOJSON_PATH
#   S0〜S4は共変量なしの比較用モデルであり、load_panel()（医療資源・病床等の
#   マージが必要）は使わず、パネルCSVを直接読む軽量な自前処理にしている。
#
# 入力: <WORKDIR>/01_data/spatiotemporal_bym2_data_6時点_A30.csv
#       sma_boundaries.geojson
# 出力: <WORKDIR>/03_outputs/Fig1_A30/ 以下
#       00_WAIC構造比較_共変量なし_eGFR30_A30.csv
#       01_超過確率_RR中央値_eGFR30_A30.csv
#       Fig1_ja.pdf / Fig1_ja.png / Fig1_en.pdf / Fig1_en.png
#
# 必要パッケージ: INLA, sf, spdep, dplyr（_lib/00_setup.R が読み込む）
#                 + ggplot2, patchwork（本スクリプトが読み込む。未導入なら自動インストール）
# 実行時間の目安: 共変量なしモデル5本（S0〜S4）で数分〜十数分程度
#   （2回目以降はキャッシュにより数秒。既存の共変量あり12モデル・約1時間よりかなり軽い）
# =============================================================================

# ---- 実行制御 -----------------------------------------------------------------
FORCE_REFIT  <- FALSE   # TRUE にするとキャッシュを無視して必ず再推定する
INLA_VERBOSE <- FALSE   # TRUE にすると inla() の詳細ログを表示する
SAVE_OUTPUTS <- TRUE
SAVE_FIG     <- TRUE

# ---- セットアップ（_lib を共有 source ＋ パス上書き）--------------------------
# run_A30_コア12.R と全く同じ自己位置解決の方式（Rscript / source() / RStudio の
# いずれでも動く）。詳細はそちらのコメントを参照。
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
        fr <- sys.frame(i)
        of <- tryCatch(get("ofile", envir = fr, inherits = FALSE), error = function(e) NULL)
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
  .cands <- c(
    file.path(.d, "_setup_A30.R"),
    file.path(getwd(), "_setup_A30.R"),
    file.path(getwd(), "02_R", "_setup_A30.R"),
    file.path(getwd(), "10_A30オフセット再分析", "02_R", "_setup_A30.R"),
    file.path(getwd(), "RQ2", "10_A30オフセット再分析", "02_R", "_setup_A30.R")
  )
  .hit <- .cands[file.exists(.cands)]
  if (length(.hit) == 0L) {
    stop(paste0(
      "\n[_setup_A30.R が見つかりません]\n",
      "  探索したパス:\n    ", paste(.cands, collapse = "\n    "), "\n\n",
      "  対処: 00_run.R（--fit --figures）から実行してください。\n"),
      call. = FALSE)
  }
  assign("A30_SETUP_PATH", normalizePath(.hit[1], winslash = "/"), envir = globalenv())
  .hit[1]
}), encoding = "UTF-8", local = FALSE)

# ---- 図表用パッケージ（_lib は読み込まないため個別に用意。未導入なら自動導入）---
.ensure_pkg <- function(pkg) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    cat(sprintf("パッケージ '%s' が見つからないため自動インストールします…\n", pkg))
    stop(paste("Missing preflight dependency:", pkg), call.=FALSE)
  }
  suppressMessages(library(pkg, character.only = TRUE))
}
.ensure_pkg("ggplot2")
.ensure_pkg("patchwork")

FIG1_OUT_DIR   <- file.path(OUT_DIR, "Fig1_A30")
FIG1_CACHE_DIR <- file.path(FIG1_OUT_DIR, "_cache")
dir.create(FIG1_OUT_DIR,   showWarnings = FALSE, recursive = TRUE)
dir.create(FIG1_CACHE_DIR, showWarnings = FALSE, recursive = TRUE)

# =============================================================================
# 1. 空間グラフ（_lib/01_graph.R の build_graph() を再利用。重複実装しない）
# =============================================================================
banner("STEP 1  空間隣接グラフの構築（build_graph() 再利用）")
gr  <- build_graph()
gdf <- gr$gdf; N <- gr$N; g <- gr$g

YEARS <- 2018:2023
T <- length(YEARS); NT <- N * T

# 時空間交互作用の二重和ゼロ制約（S4専用。_lib/02_data.R と同一ロジック）
A_year <- matrix(0, T, NT)
for (t in 1:T) A_year[t, ((t - 1) * N + 1):(t * N)] <- 1
A_region <- matrix(0, N, NT)
for (i in 1:N) A_region[i, ((1:T) - 1) * N + i] <- 1
A_region <- A_region[-N, , drop = FALSE]
A_constr <- rbind(A_year, A_region)
e_constr <- rep(0, nrow(A_constr))

# =============================================================================
# 2. データ読み込み（A30オフセット、eGFR<30、共変量なし）
# =============================================================================
banner("STEP 2  A30パネルの読み込み（共変量なし版・軽量処理）")
# load_panel() は医療資源・病床パネル等のマージまで行うため、共変量を使わない
# 本スクリプトでは使わず、DATA_PATH（_setup_A30.R が既にA30版に上書き済み）を
# 直接読む。read.csv の呼び出し方は _lib/02_data.R・run_A30_コア12.R と同一。
df1 <- read.csv(DATA_PATH, fileEncoding = "UTF-8", check.names = FALSE)
code_col <- grep("二次医療圏コード", names(df1), value = TRUE)[1]
stopifnot(!is.na(code_col), all(c("y", "offset", "year") %in% names(df1)))
df1$sma_code <- sprintf("%04d", as.integer(df1[[code_col]]))
df1$idarea <- match(df1$sma_code, gdf$sma_code)
df1$idtime <- match(df1$year, YEARS)
df1$id_st  <- (df1$idtime - 1L) * N + df1$idarea
df1$y <- as.integer(round(df1$y))
stopifnot(nrow(df1) == NT, all(!is.na(df1$idarea)), all(df1$offset > 0))
cat(sprintf("データ読み込み完了: %d行（%d圏 x %d年）, offset(A30) 範囲 %.2f〜%.2f\n",
            nrow(df1), N, T, min(df1$offset), max(df1$offset)))

# =============================================================================
# 3. S0〜S4 の推定とWAIC比較
# =============================================================================
banner("STEP 3  共変量なしモデルのWAIC構造比較（S0〜S4）")

specs <- list(
  S0_null = list(
    rhs = "",
    has_spatial = FALSE,
    desc = "ランダム効果なし（純Poisson、Poissonサンプリング変動のみ）"),
  S1_iid = list(
    rhs = "f(idarea, model='iid', hyper=PC_PREC)",
    has_spatial = FALSE,
    desc = "地域iid（空間構造を仮定しない地域差）"),
  S2_bym2 = list(
    rhs = "f(idarea, model='bym2', graph=g, scale.model=TRUE, hyper=PC_BYM2)",
    has_spatial = TRUE,
    desc = "地域BYM2（空間的に構造化された地域差）"),
  S3_bym2_rw1 = list(
    rhs = paste("f(idarea, model='bym2', graph=g, scale.model=TRUE, hyper=PC_BYM2)",
                "f(idtime, model='rw1', scale.model=TRUE, hyper=PC_PREC)", sep = " + "),
    has_spatial = TRUE,
    desc = "BYM2 + 時間RW1"),
  S4_bym2_rw1_int = list(
    rhs = paste("f(idarea, model='bym2', graph=g, scale.model=TRUE, hyper=PC_BYM2)",
                "f(idtime, model='rw1', scale.model=TRUE, hyper=PC_PREC)",
                "f(id_st, model='iid', hyper=PC_PREC, extraconstr=list(A=A_constr, e=e_constr))",
                sep = " + "),
    has_spatial = TRUE,
    desc = "BYM2 + RW1 + Type I時空間交互作用")
)

# fit_model()（_lib/03_fit.R）と同型のASCII退避・verboseリトライ・キャッシュ付き
# 推定関数。S0〜S4はレジストリ形式（05_registry.R）に乗らないため個別に用意する。
fit_structure <- function(id, rhs, label) {
  cache_path <- file.path(FIG1_CACHE_DIR, sprintf("eGFR30_%s.rds", id))
  if (!isTRUE(FORCE_REFIT) && file.exists(cache_path)) {
    cached <- readRDS(cache_path)
    cat(sprintf("\n===== [%s] キャッシュを再利用（%s）=====\n", id, basename(cache_path)))
    return(cached$fit)
  }

  form <- as.formula(paste("y ~ 1", if (nchar(rhs) > 0) paste("+", rhs) else ""),
                     env = globalenv())
  cat(sprintf("\n===== [%s] %s : 推定中 =====\n", id, label))
  t0 <- Sys.time()

  # with_ascii_wd(): 本プロジェクトのパス（日本語・空白含む）で inla() を
  # そのまま呼ぶと「The inla result collection failed.」が起きうるため、
  # ASCIIのみの作業ディレクトリへ一時退避してから呼ぶ（00_setup.R 参照）。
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
        cat(sprintf("  !!! [%s] 再試行も失敗しました: %s\n", id, conditionMessage(e2)))
        structure(list(error = conditionMessage(e2)), class = "sip_fit_error")
      }))
    }
    structure(list(error = conditionMessage(e1)), class = "sip_fit_error")
  })
  elapsed <- as.numeric(difftime(Sys.time(), t0, units = "secs"))

  if (inherits(fit, "sip_fit_error")) {
    stop(sprintf(paste0("[%s] 推定に失敗しました: %s\n",
                        "  「The inla result collection failed.」が続く場合は、\n",
                        "  INLA_VERBOSE <- TRUE にして詳細ログを確認してください。"),
                id, fit$error), call. = FALSE)
  }

  cat(sprintf("  完了（%.1f秒）: WAIC=%.1f, pD(waic)=%.1f\n",
              elapsed, fit$waic$waic, fit$waic$p.eff))
  saveRDS(list(fit = fit, elapsed_sec = elapsed), file = cache_path)
  fit
}

fits <- list()
for (nm in names(specs)) fits[[nm]] <- fit_structure(nm, specs[[nm]]$rhs, specs[[nm]]$desc)

waic_tbl <- data.frame(
  model_id    = names(specs),
  description = vapply(specs, function(s) s$desc, character(1)),
  has_spatial = vapply(specs, function(s) s$has_spatial, logical(1)),
  WAIC        = vapply(fits, function(m) m$waic$waic, numeric(1)),
  p_eff_waic  = vapply(fits, function(m) m$waic$p.eff, numeric(1)),
  stringsAsFactors = FALSE
)
waic_tbl$delta_WAIC <- round(waic_tbl$WAIC - min(waic_tbl$WAIC), 1)
waic_tbl <- waic_tbl[order(waic_tbl$WAIC), ]

cat("\n===== WAIC構造比較（共変量なし、eGFR<30、A30） =====\n")
print(waic_tbl, row.names = FALSE)
cat("\n【解釈の目安（Hamroun et al. 2025 準拠）】\n")
cat("  S0→S1/S2でWAICが大きく改善 = Poisson変動を超える地域差が存在する\n")
cat("  S1→S2でWAICが改善          = その地域差は空間的に構造化されている\n")

# =============================================================================
# 4. 最適構造での超過確率・事後中央値RR
# =============================================================================
banner("STEP 4  最適構造での超過確率・事後中央値RR")

best_id <- waic_tbl$model_id[1]
if (!specs[[best_id]]$has_spatial) {
  warning(sprintf(
    "WAIC最良モデル(%s)には空間項がありません。地図描画には空間項を持つ構造のうちWAIC最良のものを使用します。",
    best_id))
  best_id <- waic_tbl$model_id[waic_tbl$has_spatial][1]
}
cat(sprintf("\n地図描画に使用するモデル: %s（%s）\n", best_id, specs[[best_id]]$desc))
if (best_id != "S4_bym2_rw1_int") {
  cat("  ★注意: 標準構造（S4）とWAIC最良構造が異なります。\n")
  cat("    共変量モデルの構造選定は WAIC 比較表（Fig1_A30/00_WAIC構造比較）を参照してください。\n")
}
m_best <- fits[[best_id]]

compute_exceedance <- function(model, gdf_in) {
  marg <- model$marginals.random$idarea[1:N]
  exc <- vapply(marg, function(mm) 1 - inla.pmarginal(0, mm), numeric(1))
  rr_med <- vapply(marg, function(mm) exp(inla.qmarginal(0.5, mm)), numeric(1))
  data.frame(
    sma_code = gdf_in$sma_code,
    exc_prob = round(exc, 4),
    rr_median = round(rr_med, 4),
    class = ifelse(exc > 0.8, "hot", ifelse(exc < 0.2, "cold", "mid")),
    stringsAsFactors = FALSE
  )
}
exc_df <- compute_exceedance(m_best, gdf)
cat("\n分類結果:\n"); print(table(exc_df$class))
cat(sprintf("空間RR(事後中央値)の範囲: %.3f 〜 %.3f（最大/最小 = %.2f倍）\n",
            min(exc_df$rr_median), max(exc_df$rr_median),
            max(exc_df$rr_median) / min(exc_df$rr_median)))

if (SAVE_OUTPUTS) {
  save_csv_excel(waic_tbl, file.path(FIG1_OUT_DIR, "00_WAIC構造比較_共変量なし_eGFR30_A30.csv"))
  save_csv_excel(exc_df,   file.path(FIG1_OUT_DIR, "01_超過確率_RR中央値_eGFR30_A30.csv"))
  cat(sprintf("\nCSV保存完了: %s\n", FIG1_OUT_DIR))
}

# =============================================================================
# 5. Fig1 地図描画（(a)事後中央値RR (b)超過確率3分類、日英2言語×PDF/PNG）
# =============================================================================
if (SAVE_FIG) {
banner("STEP 5  Fig1 地図描画")

LANGS <- c("ja", "en")

# 【LANWPC体裁】図中の文字サイズは全図8ptに統一する（Info for Authors: "Be
#   consistent with the font size throughout"）。
FS <- 8
# 【LANWPC体裁】小数点は mid-line（0·95）。Info for Authors: "Type decimal points
#   midline (ie, 23·4, not 23.4)"。数字に挟まれたピリオドのみを置換する。
md <- function(s) gsub("(?<=[0-9])\\.(?=[0-9])", "\u00b7", s, perl = TRUE)
# 軸目盛の数値も mid-line 小数点にする（format で桁を揃えてから置換する）。
mdnum <- function(x) md(format(x, trim = TRUE))

structure_note_ja <- sprintf("共変量なしの%sモデルによる（ランダム効果の構造はS0〜S4のWAIC比較で選定）。",
                              specs[[best_id]]$desc)
# 【体裁】凡例に内部ファイル名を書かない。
structure_note_en <- "Covariate-free model; the random-effect structure was selected by WAIC comparison among S0–S4."

LABELS <- list(
  ja = list(
    title = "図1　eGFR<30 の二次医療圏間格差（2018–2023年、335圏）",
    a = "(a) 空間相対リスク（事後中央値）", b = "(b) ベイズ超過確率による分類",
    cbar = "相対リスク RR",
    # 「高リスクと書かない／意味を先に、閾値を括弧に」の表記方針に従い、
    #   ホットスポット・コールドスポットの語を使わない。
    hot = "全国平均を上回ると判断される：P(RR>1) > 0.8",
    mid = "いずれとも判断されない：0.2–0.8",
    cold = "全国平均を下回ると判断される：P(RR>1) < 0.2",
    note = paste0(structure_note_ja, "\n",
                   "RRは全国平均を1としたときの各圏の空間相対リスク。",
                   "右下の差込図は南西諸島（沖縄5圏・奄美）。"),
    font = "Yu Gothic"),
  en = list(
    title = "Figure 1  Between-area disparities in eGFR<30 across 335 secondary medical areas (2018–2023)",
    a = "(a) Spatial relative risk (posterior median)",
    b = "(b) Classification by Bayesian exceedance probability",
    cbar = "Relative risk (RR)",
    hot = "Above the national average: P(RR>1) > 0.8",
    mid = "Not determined: 0.2–0.8",
    cold = "Below the national average: P(RR>1) < 0.2",
    note = paste0(structure_note_en, "\n",
                   "RR is the area-level spatial relative risk relative to the national average.",
                   " Inset (bottom right): Okinawa (5 areas) and Amami."),
    font = "sans")
)

# 【LANWPC体裁】投稿図の刷り上がり幅に合わせる（Info for Authors: "width 107 mm"
#   が最小。2パネル図は全幅 223mm = 8.78 inch を想定）。タイトル・脚注を作画から
#   外したぶん、高さは従来 7.1 から詰めている。
FIG_W <- 8.78
FIG_H <- 5.00

CLASS_COLORS <- c(hot = "#B2182B", mid = "#F0F0F0", cold = "#2166AC")
CLASS_LEVELS <- c("hot", "mid", "cold")

# ファイルサイズ対策（元解像度のままだとPDFが大きくなるため約500m相当に間引く）
SIMPLIFY_TOL <- 0.005
gdf1 <- gdf
gdf1$geometry <- sf::st_simplify(sf::st_geometry(gdf1), dTolerance = SIMPLIFY_TOL, preserveTopology = TRUE)
gdf1 <- merge(gdf1, exc_df, by = "sma_code", all.x = TRUE)
gdf1$class <- factor(gdf1$class, levels = CLASS_LEVELS)
if (any(is.na(gdf1$rr_median))) {
  warning(sprintf("%d圏でrr_medianが欠損しています（sma_codeの不一致の可能性）。", sum(is.na(gdf1$rr_median))))
}

RR_MIN <- min(exc_df$rr_median); RR_MAX <- max(exc_df$rr_median)

MAIN_XLIM  <- c(128.0, 146.5); MAIN_YLIM  <- c(30.0, 45.8)
INSET_XLIM <- c(122.5, 131.4); INSET_YLIM <- c(23.8, 29.2)

draw_panel <- function(kind, lang, legend = TRUE) {
  L <- LABELS[[lang]]
  if (kind == "rr") {
    p <- ggplot(gdf1) +
      geom_sf(aes(fill = rr_median), color = "grey60", linewidth = 0.08) +
      scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B",
                            midpoint = 1, limits = c(RR_MIN, RR_MAX), name = L$cbar,
                            labels = function(x) md(sprintf("%.2f", x)))
  } else {
    p <- ggplot(gdf1) +
      geom_sf(aes(fill = class), color = "grey60", linewidth = 0.08) +
      scale_fill_manual(values = CLASS_COLORS,
                         labels = c(hot = md(L$hot), mid = md(L$mid), cold = md(L$cold)),
                         name = NULL, drop = FALSE, na.value = "grey85",
                         # 「意味＋閾値」表記でラベルが長くなったため、下部凡例を
                         # 横並びにするとパネル幅（約4.4in）を超える。1列に縦積みする。
                         guide = guide_legend(ncol = 1, byrow = TRUE))
  }
  p <- p + theme_void(base_family = L$font, base_size = FS)
  if (!legend) p <- p + theme(legend.position = "none")
  p
}

build_main <- function(kind, lang) {
  L <- LABELS[[lang]]
  draw_panel(kind, lang, legend = TRUE) +
    coord_sf(xlim = MAIN_XLIM, ylim = MAIN_YLIM, expand = FALSE) +
    # 【LANWPC体裁】作画内にタイトルは置かない（"Do not use titles in the graph or
    #   artwork"）。パネル記号は小文字（"Use lowercase font (a, b, c...)"）。
    #   パネルの説明文は Fig1_legend_*.txt に出力し、本文の figure legend に置く。
    labs(tag = if (kind == "rr") "a" else "b") +
    theme(plot.tag = element_text(size = FS, face = "bold", family = L$font),
          legend.position = "bottom", legend.text = element_text(size = FS, family = L$font),
          legend.title = element_text(size = FS, family = L$font))
}

build_inset <- function(kind, lang) {
  draw_panel(kind, lang, legend = FALSE) +
    coord_sf(xlim = INSET_XLIM, ylim = INSET_YLIM, expand = FALSE) +
    theme(panel.border = element_rect(color = "#999999", fill = NA, linewidth = 0.5),
          plot.background = element_rect(fill = "white", color = NA))
}

panel_with_inset <- function(kind, lang) {
  build_main(kind, lang) +
    inset_element(build_inset(kind, lang),
                  left = 0.68, bottom = 0.0, right = 0.985, top = 0.36,
                  align_to = "panel")
}

# 本文へ貼る figure legend（タイトル + パネル説明 + 脚注）をテキストに書き出す。
write_legend <- function(lang) {
  L <- LABELS[[lang]]
  txt <- paste0(md(L$title), "\n\n",
                md(L$a), "  ", md(L$b), "\n",
                md(gsub("\n", " ", L$note)), "\n")
  fp  <- file.path(FIG1_OUT_DIR, sprintf("Fig1_legend_%s.txt", lang))
  con <- file(fp, open = "wt", encoding = "UTF-8"); writeLines(txt, con); close(con)
  cat(sprintf("Fig1_legend_%s.txt 保存完了\n", lang))
}

save_fig1 <- function(lang) {
  L <- LABELS[[lang]]
  panel_a <- panel_with_inset("rr", lang)
  panel_b <- panel_with_inset("class", lang)
  # 【LANWPC体裁】タイトル・脚注は作画に焼き込まず、本文の figure legend に置く
  #   （"Titles should appear at the beginning of the figure legend"）。
  #   貼り付け用のテキストを Fig1_legend_*.txt に書き出す。
  combined <- (panel_a | panel_b) +
    plot_annotation(theme = theme(plot.margin = margin(5.5, 5.5, 5.5, 5.5)))
  write_legend(lang)

  # 
  #   PDF（cairo_pdf）はベクター形式であり、Lancetの受理形式（.eps/.ps/.pdf/.svg）に
  #   合致する。本パッケージの図はこのPDFを正とする。
  #   PNGはベクターデータを持たない形式のためLancetは正式には受理しない
  #   （"vector drawing data is absent from .png, jpeg, .tiff, .bmp"）。
  #   ここでのPNGは確認用プレビューに限定する。
  for (ext in c("pdf", "png")) {
    fn <- file.path(FIG1_OUT_DIR, sprintf("Fig1_%s.%s", lang, ext))
    # caption を2行にしたぶん、高さに余裕を持たせている（6.6→7.1）。
    # それでも下端が切れる場合はさらに height を上げるか caption のフォントサイズを下げること。
    if (ext == "pdf") {
      # 日本語埋め込みには cairo_pdf を推奨。Cairoが使えない環境ではエラーになる
      # ことがあるので、その場合は device="pdf" に切り替えてフォント埋め込みを
      # 別途確認すること。
      ggsave(fn, combined, width = FIG_W, height = FIG_H, device = grDevices::cairo_pdf)
    } else {
      # プレビュー専用（Lancetには非提出）。300dpi以上を確保（現状400dpi）。
      ggsave(fn, combined, width = FIG_W, height = FIG_H, dpi = 400, device = "png")
    }
  }
  cat(sprintf("Fig1_%s.pdf / .png 保存完了\n", lang))
}

for (lang in LANGS) save_fig1(lang)

}

cat("\n完了。\n")
