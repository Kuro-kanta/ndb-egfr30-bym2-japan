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
# Fig2（A30版）: 主分析C4・交互作用モデルC4i の全共変量フォレストプロット
# =============================================================================
# 目的: 03_outputs/01_全係数_ロング_eGFR30.csv（A30、C4/C4i）から、
#       ブロック分け（ソーシャルキャピタル／社会経済要因／医療資源／臨床指標／
#       交互作用）済みのフォレストプロットを、日英2言語 × PDF/PNG で出力する。
#       塗りつぶしマーカー = 95%信用区間が1を含まない（有意）。
#
# 設計メモ:
#   ブロックごとの行数に応じてパネル高さを自動調整するため、手作業のy座標計算
#   ではなく facet_grid(block ~ ., scales="free_y", space="free_y") を使う
#   （ブロック行を増減しても崩れにくい）。
#
# 入力: <WORKDIR>/03_outputs/01_全係数_ロング_eGFR30.csv
# 出力: <WORKDIR>/03_outputs/Fig2_A30/Fig2_ja.pdf/.png, Fig2_en.pdf/.png
# =============================================================================

# 未導入パッケージがあれば自動インストールする（CRANのミラーはcloud.r-project.org）
.ensure_pkg <- function(pkg) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    cat(sprintf("パッケージ '%s' が見つからないため自動インストールします…\n", pkg))
    stop(paste("Missing preflight dependency:", pkg), call.=FALSE)
  }
  suppressMessages(library(pkg, character.only = TRUE))
}
invisible(lapply(c("dplyr", "ggplot2"), .ensure_pkg))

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
COEF_PATH <- file.path(A30_DIR, "03_outputs", "01_全係数_ロング_eGFR30.csv")
OUT_DIR   <- file.path(A30_DIR, "03_outputs", "Fig2_A30")
dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)

# ---- ブロック定義（Python版 03_論文Figure_Fig1-3.ipynb の構成を踏襲） ----
# ブロックの構成・並び順・名称を Table 1 に一致させる。
#   特定健診受診率は社会経済要因ではなく「受診行動（分母の自己選択）」であり、
#   Discussion が self-selected denominator として独立に論じているため、
#   Table 1 と同じく独立ブロックにする。読者が Table 1 と Fig 2 を行単位で
#   照合できることを優先する。
BLOCKS <- list(
  list(ja = "\u53d7\u8a3a\u884c\u52d5", en = "Health-check uptake",
       vars = c("\u7279\u5b9a\u5065\u8a3a\u53d7\u8a3a\u7387_z")),
  list(ja = "\u793e\u4f1a\u7d4c\u6e08", en = "Socioeconomic",
       vars = c("JADI_rank_z")),
  list(ja = "\u30bd\u30fc\u30b7\u30e3\u30eb\u30ad\u30e3\u30d4\u30bf\u30eb", en = "Social capital",
       vars = c("Bonding_SC_z", "Bridging_SC_z", "Linking_SC_z")),
  list(ja = "\u533b\u7642\u8cc7\u6e90", en = "Health-care resources",
       vars = c("nephrologists_multi_per_10k_z", "hospitals_per_10k_z",
                 "clinics_per_10k_z", "ph_nurses_per_10k_z")),
  list(ja = "\u81e8\u5e8a\u6307\u6a19", en = "Clinical indicators",
       vars = c("HbA1c_8.0_pct_z", "SBP_140_pct_z", "\u5c3f\u86cb\u767d_2plus_pct_z",
                 "BMI_ge25_pct_z", "\u30d8\u30e2\u30b0\u30ed\u30d3\u30f3_\u8ca7\u8840_pct_z")),
  list(ja = "\u4ea4\u4e92\u4f5c\u7528\u9805", en = "Interaction term",
       vars = c("Bridging_x_phnurse"))
)

# 変数名を Table 1・本文の表記に統一する（Lancetは英国綴り）。
#   Fig2は率比軸なので単位（per 10 000）は残し、Table 1 は列見出しの
#   「per 1 SD increase」で単位を担保しているため省略している、という違い。
VAR_LABELS <- list(
  "\u7279\u5b9a\u5065\u8a3a\u53d7\u8a3a\u7387_z" = list(ja = "\u7279\u5b9a\u5065\u8a3a\u53d7\u8a3a\u7387", en = "Specific health check-up uptake"),
  JADI_rank_z = list(ja = "\u5730\u57df\u5265\u5965\u6307\u6a19\uff08JADI\uff09\u9806\u4f4d", en = "Areal deprivation index (JADI) rank"),
  Bonding_SC_z = list(ja = "\u7d50\u675f\u578bSC", en = "Bonding"),
  Bridging_SC_z = list(ja = "\u6a4b\u6e21\u3057\u578bSC", en = "Bridging"),
  Linking_SC_z = list(ja = "\u9023\u7d50\u578bSC", en = "Linking"),
  nephrologists_multi_per_10k_z = list(ja = "\u814e\u81d3\u5185\u79d1\u533b\u5e2b\u6570", en = "Nephrologists per 10 000"),
  hospitals_per_10k_z = list(ja = "\u4e00\u822c\u75c5\u9662\u6570", en = "General hospitals per 10 000"),
  clinics_per_10k_z = list(ja = "\u4e00\u822c\u8a3a\u7642\u6240\u6570", en = "Clinics per 10 000"),
  ph_nurses_per_10k_z = list(ja = "\u884c\u653f\u4fdd\u5065\u5e2b\u6570", en = "Public health nurses per 10 000"),
  HbA1c_8.0_pct_z = list(ja = "HbA1c 8.0%\u4ee5\u4e0a\u5272\u5408", en = "HbA1c \u22658.0%"),
  SBP_140_pct_z = list(ja = "\u53ce\u7e2e\u671f\u8840\u5727 140 mmHg\u4ee5\u4e0a\u5272\u5408", en = "SBP \u2265140 mm Hg"),
  "\u5c3f\u86cb\u767d_2plus_pct_z" = list(ja = "\u5c3f\u86cb\u767d 2+\u4ee5\u4e0a\u5272\u5408", en = "Proteinuria \u22652+"),
  BMI_ge25_pct_z = list(ja = "BMI 25 kg/m\u00b2\u4ee5\u4e0a\u5272\u5408", en = "BMI \u226525 kg/m\u00b2"),
  "\u30d8\u30e2\u30b0\u30ed\u30d3\u30f3_\u8ca7\u8840_pct_z" = list(ja = "\u8ca7\u8840\uff08\u30d8\u30e2\u30b0\u30ed\u30d3\u30f3\u4f4e\u5024\uff09\u5272\u5408", en = "Anaemia"),
  Bridging_x_phnurse = list(ja = "\u6a4b\u6e21\u3057\u578bSC \u00d7 \u884c\u653f\u4fdd\u5065\u5e2b\u6570", en = "Bridging social capital \u00d7 public health nurses")
)

# ---- 配色・形状（グレースケール印刷対応） ----
# 旧配色（#1F497D 濃紺 / #B2182B 赤）は輝度がほぼ同一（66 / 72）で、白黒変換すると
# 両者が同じ濃さになり判別できなかった。輝度差の大きい2色に変更したうえで、
# マーカー形状（丸／三角）と線幅でも二重に符号化する。
#   主モデル       #1A3A5F 濃紺（輝度 53・暗）／丸 21／線幅 0.70
#   交互作用モデル #D95F02 橙  （輝度121・明）／三角 24／線幅 0.50
# 【LANWPC体裁】フォレストプロットは編集部で白黒にスタイルされる（Artwork
#   guidelines: "The exception being in forest plots and trial profiles, which we
#   style in black and white"）。色が落とされても情報が失われないよう、モデルの
#   区別は形状（丸/三角）と線幅で行い、色は黒に統一する。
MODEL_COLORS <- c(C4 = "#000000", C4i = "#000000")
MODEL_SHAPES <- c(C4 = 21, C4i = 24)
MODEL_LWD    <- c(C4 = 0.70, C4i = 0.50)

# 描画順（dodge順）。coord_flip() を使うため、levels の先頭が「下側」に描かれる。
# 主モデル（C4）を各行の上側に置くため C4i → C4 の順にする。
# 凡例の並びは scale_*_manual(breaks=) で「主モデル → 交互作用モデル」を維持する。
MODEL_DRAW_ORDER <- c("C4i", "C4")
MODEL_LEGEND_ORDER <- c("C4", "C4i")

# 【LANWPC体裁】図中の文字サイズは全図8ptに統一する。
FS <- 8
# 【LANWPC体裁】小数点は mid-line（1·068）。数字に挟まれたピリオドのみ置換。
md <- function(s) gsub("(?<=[0-9])\\.(?=[0-9])", "\u00b7", s, perl = TRUE)
# 軸目盛の数値も mid-line 小数点にする（format で桁を揃えてから置換する）。
mdnum <- function(x) md(format(x, trim = TRUE))

# 凡例キーの塗り色（本体では fill を「有意/非有意」に使っているため上書きが必要）
LEGEND_KEY_FILL <- list(fill = unname(MODEL_COLORS[MODEL_LEGEND_ORDER]))

# ---- 係数の読み込み・整形 ----
coef_raw <- read.csv(COEF_PATH, fileEncoding = "UTF-8", check.names = FALSE, stringsAsFactors = FALSE)
coef_raw <- coef_raw[coef_raw$model_id %in% c("C4", "C4i") & coef_raw$variable != "(Intercept)", ]

all_vars <- unlist(lapply(BLOCKS, function(b) b$vars))
missing_labels <- setdiff(all_vars, names(VAR_LABELS))
stopifnot(length(missing_labels) == 0)
missing_in_csv <- setdiff(all_vars, unique(coef_raw$variable))
stopifnot(length(missing_in_csv) == 0)
extra_in_csv <- setdiff(unique(coef_raw$variable), all_vars)
if (length(extra_in_csv) > 0) {
  warning(sprintf("CSVにあるがBLOCKSに未配置の変数があります（描画されません）: %s",
                   paste(extra_in_csv, collapse = ", ")))
}

build_plot_df <- function(lang) {
  block_levels <- vapply(BLOCKS, function(b) b[[lang]], character(1))
  rows <- list()
  for (b in BLOCKS) {
    for (v in b$vars) {
      # 【LANWPC体裁】変数ラベル中の小数点も mid-line にする（例: HbA1c ≥8·0%）
      rows[[length(rows) + 1]] <- data.frame(
        variable = v, block = b[[lang]], var_label = md(VAR_LABELS[[v]][[lang]]),
        stringsAsFactors = FALSE)
    }
  }
  meta <- do.call(rbind, rows)
  meta$block <- factor(meta$block, levels = block_levels)
  # ブロック内の表示順を維持するため、var_labelを出現順の因子にする
  meta$var_label <- factor(meta$var_label, levels = rev(unique(meta$var_label)))

  d <- merge(meta, coef_raw, by = "variable")
  # 【数値の正】RR/RR_lo/RR_hi 列は4桁に丸め済みで、そこから3桁に落とすと
  #   二重丸めで Table 1 と末尾桁がずれる（例: 橋渡し型SC上限 1·016 vs 1·017）。
  #   点も数値ラベルも対数スケール列 mean/q025/q975 から exp して作り、
  #   丸めは 08_Tables_LANWPC_docx.R と同一の r3()（四捨五入）に揃える。
  d$RR    <- exp(d$mean)
  d$RR_lo <- exp(d$q025)
  d$RR_hi <- exp(d$q975)
  r3 <- function(x) floor(abs(x) * 1000 + 0.5) / 1000 * sign(x)
  d$lab_rr <- r3(d$RR); d$lab_lo <- r3(d$RR_lo); d$lab_hi <- r3(d$RR_hi)
  d$sig <- !is.na(d$significant) & trimws(d$significant) == "*"
  d$model_id <- factor(d$model_id, levels = MODEL_DRAW_ORDER)
  d$fill_grp <- ifelse(d$sig, as.character(d$model_id), "none")
  d
}

LABELS <- list(
  ja = list(title = "\u56f32\u3000eGFR<30\u306b\u5bfe\u3059\u308b\u5404\u5171\u5909\u91cf\u306e\u7387\u6bd4\uff08\u5171\u5909\u91cf1SD\u5897\u52a0\u3042\u305f\u308a\uff09",
            x = "\u7387\u6bd4\uff08\u5bfe\u6570\u76ee\u76db\uff09",
            m1 = "\u4e3b\u30e2\u30c7\u30eb\uff08\u4ea4\u4e92\u4f5c\u7528\u306a\u3057\uff09",
            m2 = "\u4ea4\u4e92\u4f5c\u7528\u30e2\u30c7\u30eb\uff08\u6a4b\u6e21\u3057\u578bSC\u00d7\u884c\u653f\u4fdd\u5065\u5e2b\uff09",
            note = "\u5857\u308a\u3064\u3076\u3057 = 95%\u4fe1\u7528\u533a\u9593\u304c1\u3092\u542b\u307e\u306a\u3044\u3002\u4e38=\u4e3b\u30e2\u30c7\u30eb\u3001\u4e09\u89d2=\u4ea4\u4e92\u4f5c\u7528\u30e2\u30c7\u30eb\u3002\u4e21\u30e2\u30c7\u30eb\u3068\u3082BYM2\uff08\u7a7a\u9593\uff09+ RW1\uff08\u6642\u9593\uff09+ Type I\u6642\u7a7a\u9593\u4ea4\u4e92\u4f5c\u7528\u3092\u542b\u3080\u3002",
            font = "Yu Gothic"),
  en = list(title = "Figure 2  Rate ratios for eGFR<30 per 1-SD increase in each covariate",
            x = "Rate ratio (log scale)",
            m1 = "Main model (without interaction)",
            m2 = "Interaction model (bridging SC \u00d7 public health nurses)",
            note = "Filled markers indicate 95% credible intervals excluding 1. Circles = main model; triangles = interaction model. Both models include BYM2 (spatial) + RW1 (temporal) + Type I space-time interaction.",
            font = "sans")
)

plot_fig2 <- function(lang) {
  L <- LABELS[[lang]]
  d <- build_plot_df(lang)

  # \u6570\u5024\u30e9\u30d9\u30eb\u306e\u914d\u7f6e\uff1a
  #   \u5404\u70b9\u306eRR\u5024\u304b\u3089\u306e\u76f8\u5bfe\u30aa\u30d5\u30bb\u30c3\u30c8\u3060\u3068\u3001CI\u304c\u72ed\u3044\u884c\u3084RR\u304c1\u306b\u8fd1\u3044\u884c\u3067
  #   \u30a8\u30e9\u30fc\u30d0\u30fc\u3068\u91cd\u306a\u3063\u3066\u3057\u307e\u3046\u3002\u3059\u3079\u3066\u306e\u884c\u3092\u300c\u5171\u901a\u306e\u56fa\u5b9ax\u4f4d\u7f6e\u300d\u304b\u3089\u66f8\u304d\u59cb\u3081\u308b
  #   \u5217\u306b\u3057\u3001\u305d\u306e\u5217\u3092\u30d1\u30cd\u30eb\uff08\u30d7\u30ed\u30c3\u30c8\u9818\u57df\uff09\u306e\u5916\u5074\u306e\u4f59\u767d\u306b\u7f6e\u304f\u3053\u3068\u3067\u3001\u69cb\u9020\u7684\u306b
  #   \u91cd\u306a\u308a\u3092\u9632\u3050\u3002\u5177\u4f53\u7684\u306b\u306f\u8ef8\u7bc4\u56f2\u3092\u30c7\u30fc\u30bf\u7bc4\u56f2+3%\u306b\u7d5e\u308a\uff08\u65e7\u7248\u306f mult=0.18 \u3067
  #   \u53f3\u306b\u5e83\u304f\u4f38\u3073\u3001\u6570\u5024\u5217\u304c\u30d1\u30cd\u30eb\u5185\u306b\u5165\u3063\u3066\u3044\u305f\uff09\u3001text_x \u3092\u305d\u306e\u5916\u306b\u53d6\u308b\u3002
  #   clip="off" + \u53f3\u30de\u30fc\u30b8\u30f3\u62e1\u5927\u3067\u3001\u4f59\u767d\u306b\u306f\u307f\u51fa\u3057\u3066\u63cf\u753b\u3059\u308b\u3002
  rr_min <- min(d$RR_lo, na.rm = TRUE)
  rr_max <- max(d$RR_hi, na.rm = TRUE)
  text_x <- rr_max * 1.015

  # \u8ef8\u7bc4\u56f2\u3092\u7d5e\u308b\u3068 log10 \u306e\u65e2\u5b9a\u76ee\u76db\uff081.0 \u3060\u3051\u7b49\uff09\u304c\u758e\u306b\u306a\u308b\u305f\u3081\u3001\u76ee\u76db\u3092\u660e\u793a\u3059\u308b\u3002
  brk <- seq(floor(rr_min * 20) / 20, ceiling(rr_max * 20) / 20, by = 0.05)

  # ★position_dodge のグループは「離散審美マッピングの交互作用」で決まる。
  #   geom_pointrange には fill = fill_grp が入るため、group を明示しないと
  #   点は interaction(model_id, fill_grp)、数値ラベルは model_id でドッジされ、
  #   区間が1を除く変数の行だけ点とラベルの上下が入れ替わる。
  #   両レイヤで group = model_id を強制して揃える。
  p <- ggplot(d, aes(x = var_label, y = RR, ymin = RR_lo, ymax = RR_hi,
                      color = model_id, shape = model_id, group = model_id)) +
    geom_hline(yintercept = 1, linetype = "dotted", color = "grey30") +
    # linewidth はここでのみ割当てる（geom_text に継承されると無用な警告のもとになる）
    geom_pointrange(aes(fill = fill_grp, linewidth = model_id),
                     position = position_dodge(width = 0.55),
                     size = 0.42, fatten = 2.4, stroke = 0.9) +
    geom_text(aes(y = text_x, label = md(sprintf("%.3f (%.3f\u2013%.3f)", lab_rr, lab_lo, lab_hi))),
               position = position_dodge(width = 0.55),
               hjust = 0, size = FS / .pt, show.legend = FALSE) +
    coord_flip(clip = "off") +
    scale_y_log10(breaks = brk, labels = md(sprintf("%.2f", brk)),
                   expand = expansion(mult = c(0.03, 0.03))) +
    facet_grid(block ~ ., scales = "free_y", space = "free_y", switch = "y") +
    scale_color_manual(values = MODEL_COLORS, breaks = MODEL_LEGEND_ORDER,
                        labels = c(C4 = L$m1, C4i = L$m2), name = NULL) +
    scale_shape_manual(values = MODEL_SHAPES, breaks = MODEL_LEGEND_ORDER,
                        labels = c(C4 = L$m1, C4i = L$m2), name = NULL) +
    scale_linewidth_manual(values = MODEL_LWD, breaks = MODEL_LEGEND_ORDER,
                            labels = c(C4 = L$m1, C4i = L$m2), name = NULL) +
    scale_fill_manual(values = c(C4 = MODEL_COLORS[["C4"]], C4i = MODEL_COLORS[["C4i"]], none = "white"),
                       guide = "none") +
    # \u51e1\u4f8b\u30ad\u30fc\u306e\u5857\u308a\u3092\u30e2\u30c7\u30eb\u8272\u3067\u57cb\u3081\u308b\uff08fill \u306f fill_grp \u306b\u5272\u5f53\u3066\u3066\u3044\u308b\u305f\u3081\u3001
    # \u4e0a\u66f8\u304d\u3057\u306a\u3044\u3068\u51e1\u4f8b\u306e\u30de\u30fc\u30ab\u30fc\u304c\u767d\u629c\u304d\u306b\u306a\u308b\uff09\u3002
    # color / shape / linewidth \u306e3\u30b9\u30b1\u30fc\u30eb\u306f name\u30fblabels \u304c\u540c\u4e00\u306a\u306e\u30671\u3064\u306e\u51e1\u4f8b\u306b
    # \u7d71\u5408\u3055\u308c\u308b\u3002\u7d71\u5408\u3092\u78ba\u5b9f\u306b\u3059\u308b\u305f\u3081\u30013\u3064\u3068\u3082\u540c\u4e00\u306e guide \u6307\u5b9a\u3092\u4e0e\u3048\u308b\u3002
    guides(color     = guide_legend(override.aes = LEGEND_KEY_FILL),
            shape     = guide_legend(override.aes = LEGEND_KEY_FILL),
            linewidth = guide_legend(override.aes = LEGEND_KEY_FILL)) +
    # 【LANWPC体裁】作画内にタイトル・脚注は置かない（"Do not use titles in the
    #   graph or artwork. Titles should appear at the beginning of the figure
    #   legend"）。両者は Fig2_legend_*.txt に書き出して本文 legend に置く。
    labs(x = NULL, y = L$x) +
    theme_minimal(base_family = L$font, base_size = FS) +
    theme(
      legend.position = "top",
      legend.text = element_text(size = FS, family = L$font),
      strip.placement = "outside",
      strip.text.y.left = element_text(angle = 0, face = "bold", hjust = 0,
                                        size = FS, family = L$font),
      strip.background = element_blank(),
      panel.spacing.y = unit(4, "pt"),
      axis.text  = element_text(size = FS, family = L$font),
      axis.title = element_text(size = FS, family = L$font),
      # 右側の数値ラベル分の余白（固定列がここに入る）。8pt・最長19字で
      # 「パネル右端〜数値列の隙間 約27pt + ラベル約78pt = 約105pt」。
      plot.margin = margin(5.5, 105, 5.5, 5.5)
    )
  p
}

# 本文へ貼る figure legend（タイトル + 脚注）をテキストに書き出す。
write_legend2 <- function(lang) {
  L   <- LABELS[[lang]]
  txt <- paste0(md(L$title), "\n\n", md(gsub("\n", " ", L$note)), "\n")
  fp  <- file.path(OUT_DIR, sprintf("Fig2_legend_%s.txt", lang))
  con <- file(fp, open = "wt", encoding = "UTF-8"); writeLines(txt, con); close(con)
  cat(sprintf("Fig2_legend_%s.txt 保存完了\n", lang))
}

# 【LANWPC体裁】刷り上がり幅に合わせる（"width 107 mm" が最小。数値列を右に
#   置く本図は全幅 223mm = 8.78 inch を想定）。タイトル・脚注を外したぶん
#   高さの定数項を 2.2 から 1.4 に詰めている。
FIG2_W <- 8.78

if (SAVE_FIG) {
  for (lang in c("ja", "en")) {
    p <- plot_fig2(lang)
    write_legend2(lang)
    n_vars <- length(unlist(lapply(BLOCKS, function(b) b$vars)))
    # 8pt統一で1変数あたり2行（主モデル・交互作用モデル）の数値ラベルを重ねずに
    # 収めるには、1変数あたり約0.44インチ必要。
    h <- 0.44 * n_vars + 1.4   # 変数数に応じた高さの目安。崩れる場合は手動調整すること。
    # PDF（cairo_pdf）がベクター形式で
    #   投稿用。PNGはベクターデータを持たないためLancetは正式受理せず、プレビュー用途に限る。
    #   本図はフォレストプロットのため、Lancetの規定に従い作画そのものを白黒に
    #   している。モデルの区別は形状（丸/三角）・線幅・塗りつぶしの
    #   有無で行っており、色に依存しないためカバーレターでの色の申告も不要。
    ggsave(file.path(OUT_DIR, sprintf("Fig2_%s.pdf", lang)), p, width = FIG2_W, height = h, device = grDevices::cairo_pdf)
    ggsave(file.path(OUT_DIR, sprintf("Fig2_%s.png", lang)), p, width = FIG2_W, height = h, dpi = 400)  # プレビュー専用
    cat(sprintf("Fig2_%s.pdf / .png 保存完了\n", lang))
  }
}

cat("\n完了。\n")
