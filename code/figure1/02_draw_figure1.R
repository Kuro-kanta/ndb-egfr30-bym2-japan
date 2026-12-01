# =============================================================================
# 02_図1作図_全国平均基準.R   (2026-11-04)
#   論文用の図1（日本語・英語、PDF/PNG）を、全国平均基準の超過確率・RRで描き直す。
#   入力: 02_出力/01_全国平均基準_335圏.csv（01_全国平均基準の超過確率.R の出力）
#   作図部分は E1キット engine/02_Fig1_超過確率地図.R の STEP 5 を一字一句そのまま転記
#   （下の「---- 以下、転記 ----」以降）。変更は入力の差し替えのみ。
#   出力: 04_論文用図1/（既存の図は書き換えない）
# -----------------------------------------------------------------------------
# Repository version (2026-12-02). Draws Figure 1 (English and Japanese, PDF and PNG) and its legend text from the
# output of 01_national_reference_exceedance.R.
#   Rscript --vanilla code/figure1/02_draw_figure1.R [<folder with 01_全国平均基準_335圏.csv>]   (default code/figure1/outputs)
# The figures are written to <folder>/figure1/. The Japanese figure needs a Japanese font (Windows: Yu Gothic / Meiryo).
# =============================================================================
suppressMessages({ library(sf); library(ggplot2); library(patchwork) })
HERE <- local({
  a <- commandArgs(trailingOnly = FALSE); f <- sub("^--file=", "", a[grep("^--file=", a)])
  if (length(f)) dirname(normalizePath(f, winslash = "/")) else getwd()
})
ROOT <- normalizePath(file.path(HERE, "..", ".."), winslash = "/", mustWork = TRUE)
ARGS <- commandArgs(trailingOnly = TRUE)
IN_DIR <- normalizePath(if (length(ARGS) >= 1L) ARGS[1] else file.path(HERE, "outputs"), winslash = "/", mustWork = TRUE)
FIG1_OUT_DIR <- file.path(IN_DIR, "figure1")
if (file.exists(file.path(FIG1_OUT_DIR, "Fig1_ja.pdf"))) stop("結果が既にあります。上書きしないため停止します: ", FIG1_OUT_DIR)
dir.create(FIG1_OUT_DIR, showWarnings = FALSE, recursive = TRUE)
GEOJSON_PATH <- file.path(ROOT, "data", "geo", "sma_boundaries.geojson")

gdf <- st_read(GEOJSON_PATH, quiet = TRUE)
gdf$sma_code <- sprintf("%04d", as.integer(gdf$sma_code))
gdf <- gdf[order(gdf$sma_code), ]

res <- read.csv(file.path(IN_DIR, "01_全国平均基準_335圏.csv"), fileEncoding = "UTF-8", check.names = FALSE)
res$sma_code <- sprintf("%04d", as.integer(res$sma_code))
exc_df <- data.frame(
  sma_code  = res$sma_code,
  exc_prob  = res[["全国_超過確率"]],
  rr_median = res[["全国_RR中央値"]],
  class     = ifelse(res[["全国_超過確率"]] > 0.8, "hot", ifelse(res[["全国_超過確率"]] < 0.2, "cold", "mid")),
  stringsAsFactors = FALSE)
stopifnot(nrow(exc_df) == 335, setequal(exc_df$sma_code, gdf$sma_code))
cat("分類（全国平均基準）:\n"); print(table(exc_df$class))
cat(sprintf("RR範囲 %.3f〜%.3f\n", min(exc_df$rr_median), max(exc_df$rr_median)))

specs <- list(S4_bym2_rw1_int = list(desc = "BYM2 + RW1 + Type I時空間交互作用")); best_id <- "S4_bym2_rw1_int"
# ---- 以下、転記 ----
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
cat("\n完了。\n")
