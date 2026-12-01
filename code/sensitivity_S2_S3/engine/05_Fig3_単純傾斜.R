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
# Fig3（A30版）: 橋渡し型SCの水準別にみた行政保健師の単純傾斜
# =============================================================================
# 目的: 主分析（交互作用モデル）の単純傾斜（lincomb、95%CrI）と符号反転点を、
#       橋渡し型SC（標準化スコアz）の実測分布とあわせて可視化する。
#       日英2言語 × PDF/PNG で出力する。
#
# 図は主分析1系列のみ。系列が1本のため凡例は非表示とし、キャプションで補足する。
#
# 入力: 03_outputs/単純傾斜CrI/11_単純傾斜_保健師_CrI付き_eGFR30.csv
#       03_outputs/単純傾斜CrI/14_符号反転点_eGFR30.csv
#       01_data/spatiotemporal_bym2_data_6時点_A30.csv（Bridging_SC_zの実測分布用）
# 出力: 03_outputs/Fig3_A30/Fig3_ja.pdf/.png, Fig3_en.pdf/.png
# =============================================================================

# 未導入パッケージがあれば自動インストールする（CRANのミラーはcloud.r-project.org）
.ensure_pkg <- function(pkg) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    cat(sprintf("パッケージ '%s' が見つからないため自動インストールします…\n", pkg))
    stop(paste("Missing preflight dependency:", pkg), call.=FALSE)
  }
  suppressMessages(library(pkg, character.only = TRUE))
}
invisible(lapply(c("dplyr", "ggplot2", "patchwork"), .ensure_pkg))

SAVE_FIG <- TRUE

BASE_DIR <- Sys.getenv("SIP_BASE_DIR")
A30_DIR  <- file.path(BASE_DIR, "RQ1,2論文投稿用_eGFR")

# ---- 主分析は「秘匿セル1埋め（④）」に一本化 -------------------
# ①（全年0埋め）の 01_data / 03_outputs、②人口按分済み、③山梨県除外は
# これらの旧パターンの結果は本パッケージには含まれない。
# A30_PROJ_DIR が未設定のときは ④ のフォルダを既定として使う。
if (!nzchar(Sys.getenv("A30_PROJ_DIR"))) {
  .one_fill <- file.path(A30_DIR, "02_R", "秘匿セル1埋め")
  if (dir.exists(.one_fill)) {
    Sys.setenv(A30_PROJ_DIR = normalizePath(.one_fill, winslash = "/", mustWork = TRUE))
    cat(sprintf("  [既定] 主分析フォルダ（秘匿セル1埋め）を使用: %s\n", Sys.getenv("A30_PROJ_DIR")))
  }
}

# ---- 感度分析フォルダ用の上書き口（後方互換。未設定なら挙動は一切変わらない）----
# 環境変数 A30_PROJ_DIR に「01_data と 03_outputs を持つフォルダ」を指定すると、
# 入力パネル・出力先・キャッシュをそのフォルダ配下へ切り替える。
# 例: 秘匿セル1埋め版を主分析として図表まで作り直す場合
#     Sys.setenv(A30_PROJ_DIR = "<...>/02_R/秘匿セル1埋め")
if (nzchar(Sys.getenv("A30_PROJ_DIR"))) {
  A30_DIR <- normalizePath(Sys.getenv("A30_PROJ_DIR"), winslash = "/", mustWork = TRUE)
  cat(sprintf("  [A30_PROJ_DIR] A30_DIR を切り替えました: %s\n", A30_DIR))
}
SLOPE_PATH    <- file.path(A30_DIR, "03_outputs", "単純傾斜CrI", "11_単純傾斜_保健師_CrI付き_eGFR30.csv")
REVERSAL_PATH <- file.path(A30_DIR, "03_outputs", "単純傾斜CrI", "14_符号反転点_eGFR30.csv")
PANEL_PATH    <- file.path(A30_DIR, "01_data", "spatiotemporal_bym2_data_6時点_A30.csv")
OUT_DIR       <- file.path(A30_DIR, "03_outputs", "Fig3_A30")
dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)

COL_MAIN <- "#B2182B"   # 主分析（交互作用モデル）

# ---- 1. 読み込み ----
slope <- read.csv(SLOPE_PATH, fileEncoding = "UTF-8", check.names = FALSE, stringsAsFactors = FALSE)
# dplyr::rename() \u306e\u5f15\u6570\u540d\u306b\u30d0\u30c3\u30af\u30af\u30a9\u30fc\u30c8+\u\u30a8\u30b9\u30b1\u30fc\u30d7\u3092\u4f7f\u3046\u3068
# \u300c\uxxxx sequences not supported inside backticks\u300d\u3067\u5931\u6557\u3059\u308b\u305f\u3081\u3001
# base R \u306e\u5217\u540d\u7f6e\u63db\uff08\u30c0\u30d6\u30eb\u30af\u30a9\u30fc\u30c8\u6587\u5b57\u5217\u306f\u\u30a8\u30b9\u30b1\u30fc\u30d7\u306b\u5bfe\u5fdc\uff09\u3067\u884c\u3046\u3002
names(slope)[names(slope) == "model_id"] <- "model"
names(slope)[names(slope) == "\u6a4b\u6e21\u3057\u578bSC_z"] <- "z"
names(slope)[names(slope) == "\u6709\u610f"] <- "sig"
# 主分析（交互作用モデル）の系列のみを使う。感度分析（病床3区分版）は本図から削除した。
d4 <- slope %>% filter(model == "C4i") %>% arrange(z)
stopifnot(nrow(d4) > 0)

rev <- read.csv(REVERSAL_PATH, fileEncoding = "UTF-8", check.names = FALSE, stringsAsFactors = FALSE)
rev_c4i <- rev[rev$model_id == "C4i", ]
stopifnot(nrow(rev_c4i) == 1)
REV_MED <- rev_c4i[["\u4e2d\u592e\u5024"]]
REV_LO  <- rev_c4i[["CrI\u4e0b\u9650"]]
REV_HI  <- rev_c4i[["CrI\u4e0a\u9650"]]
REV_PCT <- as.numeric(sub("%", "", rev_c4i[["\u5272\u5408"]]))

panel <- read.csv(PANEL_PATH, fileEncoding = "UTF-8", check.names = FALSE, stringsAsFactors = FALSE)
stopifnot("Bridging_SC_z" %in% names(panel))
bridge_z <- as.numeric(panel$Bridging_SC_z)

obs_pct <- mean(bridge_z < REV_MED) * 100
cat(sprintf("符号反転点 z = %.4f  95%%CrI [%.4f, %.4f]\n", REV_MED, REV_LO, REV_HI))
cat(sprintf("反転点より左側の地域年: %.1f%%（実測再計算 %.1f%%、CSV記載 %.1f%%）\n",
            REV_PCT, obs_pct, REV_PCT))
if (abs(obs_pct - REV_PCT) > 1.0) {
  warning("反転点より左側の割合が実測再計算とCSV記載で1ポイント以上ずれています。データ整合性を確認してください。")
}

oor_pct <- mean(abs(bridge_z) > 2) * 100
cat(sprintf("橋渡し型SC_z の実測範囲: %.2f 〜 %.2f（|z|>2 は %.1f%%）\n",
            min(bridge_z), max(bridge_z), oor_pct))

# ---- 2. z=0, z=+1 の代表値（C4i） ----
rep_pts <- d4[d4$z %in% c(0, 1), c("z", "RR", "RR_lo", "RR_hi")]

# 【数値の正】z=0 の単純傾斜は「交互作用モデルの行政保健師の主効果係数」と
#   同一の推定量だが、lincomb 経路の出力は 4桁丸め済みで係数と 1e-4 ずれる
#   （0.9676 vs 0.967480）。表・本文と食い違わないよう、z=0 の代表値だけは
#   係数CSVの対数スケール列から作り直す。
COEF_PATH_F3 <- file.path(A30_DIR, "03_outputs", "01_全係数_ロング_eGFR30.csv")
if (file.exists(COEF_PATH_F3)) {
  .cf <- read.csv(COEF_PATH_F3, fileEncoding = "UTF-8", check.names = FALSE,
                  stringsAsFactors = FALSE)
  .cf <- .cf[.cf$model_id == "C4i" & .cf$variable == "ph_nurses_per_10k_z", ]
  if (nrow(.cf) == 1) {
    .i <- which(rep_pts$z == 0)
    rep_pts$RR[.i]    <- exp(.cf$mean[1])
    rep_pts$RR_lo[.i] <- exp(.cf$q025[1])
    rep_pts$RR_hi[.i] <- exp(.cf$q975[1])
    cat(sprintf("z=0 の代表値を係数CSVから再構成: %.6f (%.6f, %.6f)\n",
                rep_pts$RR[.i], rep_pts$RR_lo[.i], rep_pts$RR_hi[.i]))
  } else warning("係数CSVに C4i / ph_nurses_per_10k_z が1行で見つかりません。")
} else warning(sprintf("係数CSVが見つかりません: %s", COEF_PATH_F3))

# ---- 3. 描画 ----
# 【LANWPC体裁】図中の文字サイズは全図8ptに統一する。
FS <- 8
# 【LANWPC体裁】小数点は mid-line（0·924）。数字に挟まれたピリオドのみ置換。
md <- function(s) gsub("(?<=[0-9])\\.(?=[0-9])", "\u00b7", s, perl = TRUE)
# 軸目盛の数値も mid-line 小数点にする（format で桁を揃えてから置換する）。
# 【LANWPC体裁】負号は ASCII ハイフンではなく minus sign（U+2212）にする。
mdnum <- function(x) md(gsub("^-", "\u2212", format(x, trim = TRUE)))

LABELS <- list(
  ja = list(title = "\u56f33\u3000\u6a4b\u6e21\u3057\u578bSC\u306e\u6c34\u6e96\u5225\u306b\u307f\u305f\u884c\u653f\u4fdd\u5065\u5e2b\u306e\u5358\u7d14\u50be\u659c",
            x = "\u6a4b\u6e21\u3057\u578b\u30bd\u30fc\u30b7\u30e3\u30eb\u30ad\u30e3\u30d4\u30bf\u30eb\uff08\u6a19\u6e96\u5316\u30b9\u30b3\u30a2 z\uff09",
            y = "\u884c\u653f\u4fdd\u5065\u5e2b +1SD \u3042\u305f\u308a\u306e\u7387\u6bd4\n\uff0895%\u4fe1\u7528\u533a\u9593\uff09",
            rug_y = "\u5730\u57df\u5e74\u6570",
            note = sprintf("\u4e0b\u6bb5\u306f\u6a4b\u6e21\u3057\u578bSC\uff08\u6a19\u6e96\u5316\uff09\u306e\u5b9f\u6e2c\u5206\u5e03\uff08335\u570f \u00d7 6\u5e74 = 2,010\u5730\u57df\u5e74\uff09\u3002\n\u5b9f\u7dda\u306f\u4e3b\u5206\u6790\uff08\u4ea4\u4e92\u4f5c\u7528\u30e2\u30c7\u30eb\uff09\u306e\u63a8\u5b9a\u5024\u3001\u5e2f\u306f95%%\u4fe1\u7528\u533a\u9593\u3001\u7070\u8272\u306e\u7e26\u5e2f\u306f\u7b26\u53f7\u53cd\u8ee2\u70b9\u306e95%%\u4fe1\u7528\u533a\u9593\u3002z\u306e\u63a8\u5b9a\u306f\u22122\u301c+2\u306e\u7bc4\u56f2\u3067\u7b97\u51fa\uff08|z|>2\u306e%.1f%%\u306f\u8868\u793a\u7bc4\u56f2\u5916\uff09\u3002", oor_pct),
            font = "Yu Gothic"),
  en = list(title = "Figure 3  Simple slopes of public health nurses across levels of bridging social capital",
            x = "Bridging social capital (standardised score z)",
            y = "Rate ratio per +1 SD in public\nhealth nurses (95% CrI)",
            rug_y = "Region-years",
            note = sprintf("Bottom panel shows the observed distribution of standardised bridging social capital (335 areas \u00d7 6 years = 2010 region-years).\nSolid line = main (interaction) model estimate; band = 95%% CrI; grey vertical band = 95%% CrI for the reversal point. Estimates computed over z in [\u22122, 2] (%.1f%% of observations have |z|>2 and fall outside this range).", oor_pct),
            font = "sans")
)

plot_fig3 <- function(lang) {
  L <- LABELS[[lang]]

  p_top <- ggplot() +
    geom_hline(yintercept = 1, color = "black", linewidth = 0.4, linetype = "dotted") +
    annotate("rect", xmin = REV_LO, xmax = REV_HI, ymin = -Inf, ymax = Inf,
              fill = "#999999", alpha = 0.12) +
    # 【LANWPC体裁】点線は1種類に絞る（Artwork guidelines: "Avoid multiple
    #   instances of dotted lines"）。反転点の縦線は実線グレーにする。
    geom_vline(xintercept = REV_MED, color = "#666666", linewidth = 0.55) +
    geom_ribbon(data = d4, aes(x = z, ymin = RR_lo, ymax = RR_hi), fill = COL_MAIN, alpha = 0.16) +
    geom_line(data = d4, aes(x = z, y = RR), color = COL_MAIN, linewidth = 1.0) +
    geom_point(data = rep_pts, aes(x = z, y = RR), color = COL_MAIN, size = 2.4,
                fill = "white", shape = 21, stroke = 1.3) +
    geom_text(data = rep_pts,
               aes(x = z, y = RR, label = md(sprintf("%s\n%.3f (%.3f\u2013%.3f)",
                                            ifelse(z == 0, "z=0", sprintf("z=%+.0f", z)),
                                            RR, RR_lo, RR_hi))),
               size = FS / .pt, vjust = -0.8, color = "#333333") +
    scale_y_continuous(labels = function(x) md(sprintf("%.2f", x))) +
    coord_cartesian(xlim = c(-2, 2)) +
    # 【LANWPC体裁】作画内にタイトルは置かない（"Do not use titles in the graph or
    #   artwork"）。パネル記号は小文字（"Use lowercase font (a, b, c...)"）。
    labs(tag = "a", y = L$y, x = NULL) +
    theme_minimal(base_family = L$font, base_size = FS) +
    # 系列が主分析1本のみになったため凡例は表示しない（legend テキストで補足）
    theme(axis.text.x = element_blank(), axis.ticks.x = element_blank(),
          axis.text  = element_text(size = FS, family = L$font),
          axis.title = element_text(size = FS, family = L$font),
          plot.tag   = element_text(size = FS, face = "bold", family = L$font),
          legend.position = "none")

  p_rug <- ggplot(data.frame(z = bridge_z), aes(x = z)) +
    geom_histogram(binwidth = 0.1, fill = "#888888", color = NA, boundary = 0) +
    annotate("rect", xmin = REV_LO, xmax = REV_HI, ymin = -Inf, ymax = Inf,
              fill = "#999999", alpha = 0.12) +
    geom_vline(xintercept = REV_MED, color = "#666666", linewidth = 0.55) +
    scale_x_continuous(labels = mdnum) +
    scale_y_continuous(labels = mdnum) +
    coord_cartesian(xlim = c(-2, 2)) +
    labs(tag = "b", x = L$x, y = L$rug_y) +
    theme_minimal(base_family = L$font, base_size = FS) +
    theme(axis.text  = element_text(size = FS, family = L$font),
          axis.title = element_text(size = FS, family = L$font),
          plot.tag   = element_text(size = FS, face = "bold", family = L$font))

  # 【LANWPC体裁】タイトル・脚注は作画に焼き込まず、本文の figure legend に置く
  #   （"Titles should appear at the beginning of the figure legend"）。
  combined <- p_top / p_rug + plot_layout(heights = c(4.2, 1.0)) +
    plot_annotation(theme = theme(plot.margin = margin(5.5, 5.5, 5.5, 5.5)))
  combined
}

# 本文へ貼る figure legend（タイトル + パネル説明 + 脚注）をテキストに書き出す。
write_legend3 <- function(lang) {
  L    <- LABELS[[lang]]
  pane <- if (lang == "ja") "(a) 橋渡し型SCの水準別にみた行政保健師の単純傾斜。(b) 橋渡し型SC（標準化）の実測分布。"
          else "(a) Simple slopes of public health nurses across levels of bridging social capital. (b) Observed distribution of standardised bridging social capital."
  txt  <- paste0(md(L$title), "\n\n", md(pane), "\n", md(gsub("\n", " ", L$note)), "\n")
  fp   <- file.path(OUT_DIR, sprintf("Fig3_legend_%s.txt", lang))
  con  <- file(fp, open = "wt", encoding = "UTF-8"); writeLines(txt, con); close(con)
  cat(sprintf("Fig3_legend_%s.txt 保存完了\n", lang))
}

# 【LANWPC体裁】刷り上がり幅に合わせる（"width 107 mm" が最小。単独パネル図の
#   ため 152mm = 6.0 inch を想定）。脚注を作画から外したぶん高さを詰めている。
FIG3_W <- 6.0
FIG3_H <- 4.6

if (SAVE_FIG) {
  # PDF（cairo_pdf）がベクター形式で
  #   投稿用。PNGはベクターデータを持たないためLancetは正式受理せず、プレビュー用途に限る。
  for (lang in c("ja", "en")) {
    p <- plot_fig3(lang)
    write_legend3(lang)
    ggsave(file.path(OUT_DIR, sprintf("Fig3_%s.pdf", lang)), p, width = FIG3_W, height = FIG3_H, device = grDevices::cairo_pdf)
    ggsave(file.path(OUT_DIR, sprintf("Fig3_%s.png", lang)), p, width = FIG3_W, height = FIG3_H, dpi = 400)  # プレビュー専用
    cat(sprintf("Fig3_%s.pdf / .png 保存完了\n", lang))
  }
}

cat("\n完了。\n")
