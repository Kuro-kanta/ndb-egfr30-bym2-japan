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
# 08_Tables_LANWPC_docx.R
#   LANWPC 投稿用 Table を .docx で生成する（英語版＝投稿用／日本語版＝共有用）
#     本文 Table 1 … 主分析／交互作用モデルの係数比較
#     本文 Table 2 … 共通参照点による同時効果（ロング形式）
#     付録 Table S1 … 変数定義・データ源・時間解像度
#
#   出力
#     03_outputs/Tables/Tables_LANWPC_<実行日>.docx      （英語）
#     03_outputs/Tables/Tables_LANWPC_ja_<実行日>.docx   （日本語）
#
#   Lancet の Formatting guidelines に準拠（日本語版も同じ体裁を維持する）
#   表3（同時効果）は小数2桁。表2・表3とも、丸めると端が 1·000 / 1·00 になるセルに
#     † (区間は1を含む) / ‡ (区間は1を含まない) を付け、脚注で説明する。
#     - 表は本文とは別の Word ファイル・編集可能・罫線を可視化
#     - セル結合を使わない（カテゴリは「太字の小見出し行」で代替）
#     - 表を A/B に分割しない（A/Bを1表に統合）
#     - 欠損・非該当は mid-dot 2つ（··）／小数点は mid-line（1·068）／範囲は en rule（–）
#     - セル内に手動改行を入れない（自動折返しは可）／左上セルは空欄
#     - 有意マーク（* や ●）と本文太字は使わない（太字は小見出しのみ）
#     - 本文 8pt／表タイトル 10pt／シングルスペース
#
#   入力（すべて既存の出力。モデルの再フィットは行わない）
#     03_outputs/01_全係数_ロング_eGFR30.csv                     … C4・C4i
#     03_outputs/単純傾斜CrI/01_全係数_ロング_eGFR30.csv          … C4i（別run）
#     03_outputs/単純傾斜CrI/22_同時効果グリッド_5x5表_eGFR30.csv
#     03_outputs/単純傾斜CrI/23_観測支持域診断_eGFR30.csv          … 脚注の数値の出所
#
#   C4i 列の出典 run は下の SOURCE_C4I で切り替える。
#      現在は "main"（「係数表は 03_outputs 直下を正とする」ルール）。
#      3桁丸めで両 run が食い違うのは C4i 列の次の4か所のみ：
#        特定健診受診率 CrI下限   0·980（main） / 0·981（lincomb）
#        結束型SC       CrI上限   1·038（main） / 1·037（lincomb）
#        HbA1c          点推定    1·018（main） / 1·019（lincomb）
#        交互作用項     CrI下限   0·923（main） / 0·924（lincomb）
#      同時効果グリッド表（出力 docx では Table 3）は lincomb run が唯一の出典なので、
#      係数表（Table 2）＝主分析run／同時効果グリッド表＝lincomb run の併用になる。これは
#      上記ルールが明示的に想定している組み合わせであり、揃える必要はない。
#
#   ★ Table S1 で訂正している2点
#      1. 分母は A30（eGFR 値をもつ受診者＝クレアチニン検査を受けた者。eGFR 表の受診者総数）。
#         「eGFR<60 の CKD 患者数」は B30 版の誤記。
#      2. 管理栄養士数は載せない。現行 C4 は「腎内＋一般病院数−管理栄養士」。
# =============================================================================

suppressPackageStartupMessages({
  library(officer)
  library(flextable)
})

# ---- 設定 ------------------------------------------------------------------
SOURCE_C4I <- "main"   # "main" = 03_outputs/ ／ "lincomb" = 03_outputs/単純傾斜CrI/

# 区間の書き方。
#   "paren_dash"    1·068 (1·037–1·100)   … Lancet 誌面の体裁。丸括弧は「補足の括弧」で
#                                            あって区間記号ではなく、区切りが en rule なので
#                                            開区間 (a,b) とは読まれない。
#   "bracket_comma" 1·068 [1·037, 1·100]  … 数学的に厳密な閉区間表記（従来の書き方）。
#   "paren_to"      1·068 (1·037 to 1·100)… 負値を含む区間でダッシュがマイナスと紛れる場合に有効。
# ※ 丸括弧＋コンマ "(a, b)" は開区間・座標と紛らわしいので用意していない。
CI_STYLE <- "paren_dash"
LANGS      <- c("en", "ja")

FONT_EN <- "Times New Roman"
FONT_JA <- "游明朝"      # Windows 標準。無い環境では "MS Mincho" に変える
SZ_BODY <- 8    # 表の中身・列見出し（Info for Authors: "Tables should be in 8 point"）
SZ_HEAD <- 10   # 表タイトル（同: "Main table heading should be in 10 point ... BOLD"）
SZ_NOTE <- 10   # 表の脚注・凡例（同: "Legends should be in 10 point, single spaced"）

MDOT   <- "·"   # ·  mid-line decimal point
ENDASH <- "–"   # –  en rule（範囲）
MINUS  <- "−"   # −  minus sign
NA_    <- paste0(MDOT, MDOT)   # ··
# 丸めると区間の端が 1·000（表3は 1·00）になるセルに付ける脚注記号（表2・表3で共通の意味）
#   † = 区間は1を含む（丸め前の端が1をわずかに越えない）  ‡ = 区間は1を含まない
MARK_INC <- "\u2020"   # †
MARK_EXC <- "\u2021"   # ‡

# ---- パス ------------------------------------------------------------------
# 02_R/ を作業ディレクトリにして実行する想定（他の 0x_*.R と同じ）。
# RStudio なら Session > Set Working Directory > To Source File Location。

# ---- 主分析は「秘匿セル1埋め（④）」に一本化 -------------------
# ①（全年0埋め）の 01_data / 03_outputs、②人口按分済み、③山梨県除外は
# これらの旧パターンの結果は本パッケージには含まれない。
# A30_PROJ_DIR が未設定のときは ④ のフォルダを既定として使う。
if (!nzchar(Sys.getenv("A30_PROJ_DIR"))) {
  # 既定を「秘匿セル1埋め/共変量も秘匿１」（主分析の出力フォルダ）に変更。
  #   旧既定（秘匿セル1埋め 直下）は 08-30 の旧出力を読んでしまうため使わない。
  .one_fill <- if (dir.exists(file.path("秘匿セル1埋め", "共変量も秘匿１"))) file.path("秘匿セル1埋め", "共変量も秘匿１") else
               file.path("02_R", "秘匿セル1埋め", "共変量も秘匿１")
  if (dir.exists(.one_fill)) {
    Sys.setenv(A30_PROJ_DIR = normalizePath(.one_fill, winslash = "/", mustWork = TRUE))
    cat(sprintf("  [既定] 主分析フォルダ（秘匿セル1埋め/共変量も秘匿１）を使用: %s\n", Sys.getenv("A30_PROJ_DIR")))
  }
}

# ---- 感度分析フォルダ用の上書き口（後方互換。未設定なら挙動は一切変わらない）----
# 環境変数 A30_PROJ_DIR に「01_data と 03_outputs を持つフォルダ」を指定すると、
# 入力パネル・出力先・キャッシュをそのフォルダ配下へ切り替える。
# 例: 秘匿セル1埋め版を主分析として図表まで作り直す場合
#     Sys.setenv(A30_PROJ_DIR = "<...>/02_R/秘匿セル1埋め")
PROJ <- if (nzchar(Sys.getenv("A30_PROJ_DIR"))) {
  normalizePath(Sys.getenv("A30_PROJ_DIR"), winslash = "/", mustWork = TRUE)
} else if (dir.exists("03_outputs")) "." else ".."
stopifnot(dir.exists(file.path(PROJ, "03_outputs")))
OUT <- file.path(PROJ, "03_outputs")
DIR <- file.path(OUT, "Tables")
dir.create(DIR, showWarnings = FALSE, recursive = TRUE)

# ---- ヘルパ ----------------------------------------------------------------
# R の round() は銀行家丸め。3桁目が 5 ちょうどの境界で意図せぬ値になるため
# 明示的に half-up で丸める。（交互作用項の CrI 下限がまさにこの境界にある）
rN <- function(x, digits = 3) {
  y <- floor(abs(x) * 10^digits + 0.5) / 10^digits * sign(x)
  formatC(y, format = "f", digits = digits)
}
r3 <- function(x) rN(x, 3)
md <- function(s) gsub("(?<=[0-9])\\.(?=[0-9])", MDOT, s, perl = TRUE)

read_csv_bom <- function(p) {
  read.csv(p, fileEncoding = "UTF-8-BOM", stringsAsFactors = FALSE,
           check.names = FALSE)
}

# 対数スケール列（6桁）から exp して丸める。
# CSV の RR 列（4桁）を経由すると二重丸めになり、境界値がずれる。
rr_txt <- function(row, digits = 3) {
  if (all(c("mean", "q025", "q975") %in% names(row))) {
    v <- exp(c(row$mean, row$q025, row$q975))
  } else if (all(c("log_RR", "log_RR_lo", "log_RR_hi") %in% names(row))) {
    # 22_同時効果グリッド は log_* 列（6桁）を持つのでそちらを使う。
    #   RR列（4桁）から3桁に落とすと (保健師+1, 橋渡し0) が 0·968 になり表2の 0·967 と食い違う。
    v <- exp(c(row$log_RR, row$log_RR_lo, row$log_RR_hi))
  } else {
    v <- c(row$RR, row$RR_lo, row$RR_hi)
  }
  d <- switch(CI_STYLE,
              paren_dash    = c("(", ENDASH, ")"),
              bracket_comma = c("[", ", ",   "]"),
              paren_to      = c("(", " to ", ")"),
              stop("CI_STYLE が不正: ", CI_STYLE))
  # 端が丸めで 1·000（digits=2 なら 1·00）になるときは、丸め前の区間が1を含むかで
  #   † / ‡ を付ける（表だけでは 1 を含むか読めないため。表2・表3で同じ方式）
  one  <- formatC(1, format = "f", digits = digits)
  inc1 <- v[2] <= 1 && v[3] >= 1
  end_txt <- function(x) {
    s <- rN(x, digits)
    if (s == one && x != 1) paste0(s, if (inc1) MARK_INC else MARK_EXC) else s
  }
  md(sprintf("%s%s%s%s%s%s", rN(v[1], digits), paste0(" ", d[1]), end_txt(v[2]), d[2], end_txt(v[3]), d[3]))
}

# ---- データ読み込み --------------------------------------------------------
coef_main <- read_csv_bom(file.path(OUT, "01_全係数_ロング_eGFR30.csv"))
coef_main <- coef_main[coef_main$model_id == "C4", ]

coef_int_path <- if (SOURCE_C4I == "lincomb")
  file.path(OUT, "単純傾斜CrI", "01_全係数_ロング_eGFR30.csv") else
  file.path(OUT, "01_全係数_ロング_eGFR30.csv")
coef_int <- read_csv_bom(coef_int_path)
coef_int <- coef_int[coef_int$model_id == "C4i", ]
cat("C4i 列の出典:", coef_int_path, "\n")

grid5 <- read_csv_bom(file.path(OUT, "単純傾斜CrI",
                                "22_同時効果グリッド_5x5表_eGFR30.csv"))

pick <- function(df, v) {
  r <- df[df$variable == v, ]
  if (nrow(r) == 0) NULL else r[1, ]
}

# =============================================================================
# Table 1: 係数比較
#   kind, 英ラベル, 和ラベル, variable
# =============================================================================
t1_spec <- list(
 list("H","Health-check uptake","受診行動",NA),
 list("D","Specific health check-up uptake","特定健診受診率","特定健診受診率_z"),
 list("H","Socioeconomic","社会経済",NA),
 list("D","Areal deprivation index (JADI) rank","地域剥奪指標（JADI）順位","JADI_rank_z"),
 list("H","Social capital","ソーシャルキャピタル",NA),
 list("D","Bonding","結束型","Bonding_SC_z"),
 list("D","Bridging","橋渡し型","Bridging_SC_z"),
 list("D","Linking","連結型","Linking_SC_z"),
 list("H","Health-care resources","医療資源",NA),
 list("D","Nephrologists","腎臓内科医師数","nephrologists_multi_per_10k_z"),
 list("D","General hospitals","一般病院数","hospitals_per_10k_z"),
 list("D","Clinics","一般診療所数","clinics_per_10k_z"),
 list("D","Public health nurses","行政保健師数","ph_nurses_per_10k_z"),
 list("H","Clinical indicators","臨床指標",NA),
 list("D","HbA1c ≥8·0%","HbA1c 8·0%以上割合","HbA1c_8.0_pct_z"),
 list("D","Systolic blood pressure ≥140 mm Hg","収縮期血圧 140 mmHg以上割合","SBP_140_pct_z"),
 list("D","Proteinuria ≥2+","尿蛋白 2+以上割合","尿蛋白_2plus_pct_z"),
 list("D","BMI ≥25 kg/m²","BMI 25 kg/m²以上割合","BMI_ge25_pct_z"),
 list("D","Anaemia","貧血（ヘモグロビン低値）割合","ヘモグロビン_貧血_pct_z"),
 list("H","Interaction term","交互作用項",NA),
 list("D","Bridging social capital × public health nurses","橋渡し型SC × 行政保健師数","Bridging_x_phnurse")
)

build_t1 <- function(lang) {
  li <- if (lang == "en") 2 else 3
  do.call(rbind, lapply(t1_spec, function(s) {
    if (s[[1]] == "H") {
      data.frame(lab = s[[li]], main = NA_, int = NA_, kind = "H",
                 stringsAsFactors = FALSE)
    } else {
      a <- pick(coef_main, s[[4]]); b <- pick(coef_int, s[[4]])
      data.frame(lab  = s[[li]],
                 main = if (is.null(a)) NA_ else rr_txt(a),
                 int  = if (is.null(b)) NA_ else rr_txt(b),
                 kind = "D", stringsAsFactors = FALSE)
    }
  }))
}

# =============================================================================
# Table 2: 共通参照点による同時効果グリッド
#   5×5マトリクスは行・列の二重見出し＝セル結合を要求するため、ロング形式にする。
# =============================================================================
nurse_lab <- list(
  en = c("-1" = paste0("Public health nurses, ", MINUS, "1 SD"),
         "0"  = "Public health nurses, 0 SD",
         "1"  = "Public health nurses, +1 SD",
         "2"  = "Public health nurses, +2 SD"),
  ja = c("-1" = paste0("行政保健師数、", MINUS, "1SD"),
         "0"  = "行政保健師数、0SD",
         "1"  = "行政保健師数、+1SD",
         "2"  = "行政保健師数、+2SD"))
sc_lab <- list(
  en = c("-2" = paste0("Bridging social capital, ", MINUS, "2 SD"),
         "-1" = paste0("Bridging social capital, ", MINUS, "1 SD"),
         "0"  = "Bridging social capital, 0 SD",
         "1"  = "Bridging social capital, +1 SD",
         "2"  = "Bridging social capital, +2 SD"),
  ja = c("-2" = paste0("橋渡し型SC、", MINUS, "2SD"),
         "-1" = paste0("橋渡し型SC、", MINUS, "1SD"),
         "0"  = "橋渡し型SC、0SD",
         "1"  = "橋渡し型SC、+1SD",
         "2"  = "橋渡し型SC、+2SD"))
t2_words <- list(
  en = c(ref = "1 (reference)", yes = "Yes",
         nory = paste0("No ", ENDASH, " no region-years"),
         out  = paste0("No ", ENDASH, " outside support")),
  ja = c(ref = "1（参照点）", yes = "はい",
         nory = paste0("いいえ ", ENDASH, " 該当地域年なし"),
         out  = paste0("いいえ ", ENDASH, " 支持域外")))

build_t2 <- function(lang) {
  nl <- nurse_lab[[lang]]; sl <- sc_lab[[lang]]; w <- t2_words[[lang]]
  do.call(rbind, lapply(c("-1", "0", "1", "2"), function(n) {
    hd <- data.frame(lab = nl[[n]], rr = NA_, ry = NA_, sup = NA_,
                     kind = "H", stringsAsFactors = FALSE)
    rows <- do.call(rbind, lapply(c("-2", "-1", "0", "1", "2"), function(s) {
      g  <- grid5[as.character(grid5$行政保健師_z) == n &
                  as.character(grid5$橋渡し型SC_z) == s, ][1, ]
      ry <- as.integer(g$地域年数)
      if (ry == 0) {
        val <- NA_;             sup <- w[["nory"]]
      } else if (g$支持域内 == "いいえ") {
        val <- rr_txt(g, 2);    sup <- w[["out"]]
      } else if (n == "0" && s == "0") {
        val <- w[["ref"]];      sup <- w[["yes"]]
      } else {
        val <- rr_txt(g, 2);    sup <- w[["yes"]]
      }
      data.frame(lab = sl[[s]], rr = val,
                 ry  = md(sprintf("%d (%s%%)", ry, sub("%", "", g$割合))),
                 sup = sup, kind = "D", stringsAsFactors = FALSE)
    }))
    rbind(hd, rows)
  }))
}

# ---- 表3の脚注に入る数（CSV から数える。文面の手書きを避ける）------------------
PLUSMINUS <- "\u00b1"
.ry       <- as.integer(grid5$地域年数)
N_INCELL  <- sum(.ry)
N_OUTSIDE <- 2010L - N_INCELL
N_NORY    <- sum(.ry == 0)
N_OUTSUP  <- sum(.ry > 0 & grid5$支持域内 == "いいえ")
N_OK      <- sum(.ry > 0 & grid5$支持域内 == "はい")
.supp     <- read_csv_bom(file.path(OUT, "単純傾斜CrI", "23_観測支持域診断_eGFR30.csv"))
# 英語の脚注では1〜10を英単語で綴る（Lancet）
num_en <- function(n) if (n >= 1 && n <= 10) c("one","two","three","four","five","six","seven","eight","nine","ten")[n] else as.character(n)
NURSE_MAX <- md(sprintf("%.2f", as.numeric(.supp$値[.supp$項目 == "保健師_z 最大"])))

# =============================================================================
# Table S1: 変数定義・データ源・時間解像度
# =============================================================================
s1_en <- list(
 c("H","Outcome and offset", NA_, NA_, NA_),
 c("D","Participants with eGFR <30 mL/min per 1·73 m²",
       "Count of specific health check-up participants meeting the threshold",
       "NDB Open Data","Annual"),
 c("D","Expected count (offset)",
       "Indirect standardisation applied to all participants with an eGFR value, by sex, age group, and fiscal year",
       "NDB Open Data","Annual"),
 c("H","Health-check uptake", NA_, NA_, NA_),
 c("D","Specific health check-up uptake",
       paste0("Participants divided by the 2020 Census population aged 40", ENDASH, "74 years, the same denominator in every year"),
       "NDB Open Data; Population Census","Annual"),
 c("H","Socioeconomic", NA_, NA_, NA_),
 c("D","Areal deprivation index (JADI) rank",
       "Rank among secondary medical areas, derived by the Nakaya method",
       "Population Census","Two effective time points, interpolated"),
 c("H","Social capital", NA_, NA_, NA_),
 c("D","Bonding", paste0("Mean of seven min", ENDASH, "max scaled indicators, pooled over 6 years"),
       "Population Census and other official statistics", "Mixed, annual to 5-year cycles"),
 c("D","Bridging", paste0("Mean of eight min", ENDASH, "max scaled indicators, pooled over 6 years"),
       "Survey on Time Use and Leisure Activities and other official statistics", "Mixed, annual to 5-year cycles"),
 c("D","Linking", paste0("Mean of six min", ENDASH, "max scaled indicators, pooled over 6 years"),
       "Local Public Service Personnel Survey and other official statistics", "Mixed, annual to 5-year cycles"),
 c("H","Health-care resources", NA_, NA_, NA_),
 c("D","Nephrologists","Registered nephrology speciality, multiple-response basis; per 10 000 population",
       "Survey of Physicians, Dentists and Pharmacists","Biennial, interpolated"),
 c("D","General hospitals","Hospitals with 20 or more beds, excluding psychiatric hospitals; per 10 000 population",
       "Survey of Medical Institutions","Annual to 2022; 2023 carried forward"),
 c("D","Clinics","Facilities with fewer than 20 beds, excluding dental clinics; per 10 000 population",
       "Survey of Medical Institutions","Annual to 2022; 2023 carried forward"),
 c("D","Public health nurses",
       "Regular full-time nurses employed by municipalities, special wards, and public-health-centre cities; per 10 000 population",
       "Survey of Public Health Nurse Activities","Annual"),
 c("H","Clinical indicators", NA_, NA_, NA_),
 c("D","HbA1c ≥8·0%","Proportion of participants tested for the item","NDB Open Data","Annual"),
 c("D","Systolic blood pressure ≥140 mm Hg","Proportion of participants tested for the item","NDB Open Data","Annual"),
 c("D","Proteinuria ≥2+","Proportion of participants tested for the item","NDB Open Data","Annual"),
 c("D","BMI ≥25 kg/m²","Proportion of participants tested for the item","NDB Open Data","Annual"),
 c("D","Anaemia (low haemoglobin)","Proportion of participants tested for the item","NDB Open Data","Annual"),
 c("H","Interaction term", NA_, NA_, NA_),
 c("D","Bridging social capital × public health nurses",
       "Product of the two standardised variables", NA_, NA_)
)
s1_ja <- list(
 c("H","アウトカムとオフセット", NA_, NA_, NA_),
 c("D","推算糸球体濾過量 30 mL/min/1·73 m²未満の受診者数",
       "特定健診受診者のうち当該基準に該当する人数","NDBオープンデータ","各年"),
 c("D","期待値（オフセット）",
       "eGFR値をもつ受診者（クレアチニン検査を受けた者）を対象に、性別・年齢階級・年度で間接標準化","NDBオープンデータ","各年"),
 c("H","受診行動", NA_, NA_, NA_),
 c("D","特定健診受診率","受診者数を2020年国勢調査の40〜74歳人口（全年度共通）で除した値","NDBオープンデータ、国勢調査","各年"),
 c("H","社会経済", NA_, NA_, NA_),
 c("D","地域剥奪指標（JADI）順位","Nakaya法により算出した二次医療圏の順位","国勢調査","実質2時点を補間"),
 c("H","ソーシャルキャピタル", NA_, NA_, NA_),
 c("D","結束型","7指標をMin-Max変換したうえでの単純平均（6年プール）","国勢調査ほかの公的統計","各年〜5年周期の混合"),
 c("D","橋渡し型","8指標をMin-Max変換したうえでの単純平均（6年プール）","社会生活基本調査ほかの公的統計","各年〜5年周期の混合"),
 c("D","連結型","6指標をMin-Max変換したうえでの単純平均（6年プール）","地方公共団体定員管理調査ほかの公的統計","各年〜5年周期の混合"),
 c("H","医療資源", NA_, NA_, NA_),
 c("D","腎臓内科医師数","主たる従事先の届出における腎臓内科（複数回答ベース）、人口1万人当たり",
       "医師・歯科医師・薬剤師統計","隔年実測を補間"),
 c("D","一般病院数","医療法上の一般病院（20床以上、精神科病院を除く）、人口1万人当たり","医療施設調査","2022年まで各年、2023年は前年値を繰越"),
 c("D","一般診療所数","医療法上の診療所（無床または19床以下）のうち歯科診療所を除く、人口1万人当たり","医療施設調査","2022年まで各年、2023年は前年値を繰越"),
 c("D","行政保健師数","市区町村・特別区・保健所設置市が雇用する常勤正規の保健師、人口1万人当たり",
       "保健師活動領域調査","各年"),
 c("H","臨床指標", NA_, NA_, NA_),
 c("D","HbA1c 8·0%以上割合","当該項目の検査を受けた受診者に占める割合","NDBオープンデータ","各年"),
 c("D","収縮期血圧 140 mmHg以上割合","当該項目の検査を受けた受診者に占める割合","NDBオープンデータ","各年"),
 c("D","尿蛋白 2+以上割合","当該項目の検査を受けた受診者に占める割合","NDBオープンデータ","各年"),
 c("D","BMI 25 kg/m²以上割合","当該項目の検査を受けた受診者に占める割合","NDBオープンデータ","各年"),
 c("D","貧血（ヘモグロビン低値）割合","当該項目の検査を受けた受診者に占める割合","NDBオープンデータ","各年"),
 c("H","交互作用項", NA_, NA_, NA_),
 c("D","橋渡し型SC × 行政保健師数","標準化した2変数の積", NA_, NA_)
)

build_s1 <- function(lang) {
  x <- as.data.frame(do.call(rbind, if (lang == "en") s1_en else s1_ja),
                     stringsAsFactors = FALSE)
  names(x) <- c("kind", "lab", "def", "src", "res")
  x[, c("lab", "def", "src", "res", "kind")]
}

# =============================================================================
# flextable 化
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
  bd <- fp_border(color = "black", width = 0.5)   # 罫線をすべて可視化
  ft <- border_outer(ft, part = "all", border = bd)
  ft <- border_inner_h(ft, part = "all", border = bd)
  ft <- border_inner_v(ft, part = "all", border = bd)
  for (i in seq_along(widths)) ft <- width(ft, j = i, width = widths[i])
  ft
}

# ---- 見出し・列幅（インチ）------------------------------------------------
HEADERS <- list(
  en = list(t1 = c("", "Main model, RR (95% CrI)", "Interaction model, RR (95% CrI)"),
            t2 = c("", "Rate ratio (95% CrI)", "Region-years, n (%)", "Within observed support"),
            s1 = c("", "Definition", "Data source",
                   paste0("Temporal resolution, 2018", ENDASH, "23"))),
  ja = list(t1 = c("", "主分析モデル 率比（95%CrI）", "交互作用モデル 率比（95%CrI）"),
            t2 = c("", "率比（95%CrI）", "該当地域年数（%）", "観測支持域内"),
            s1 = c("", "定義", "データ源", "時間解像度（2018〜23年度）")))
WIDTHS <- list(
  en = list(t1 = c(2.85, 1.80, 1.80), t2 = c(2.60, 1.38, 1.18, 1.34),
            s1 = c(1.80, 2.20, 1.42, 1.02)),
  ja = list(t1 = c(2.60, 1.93, 1.93), t2 = c(2.13, 1.42, 1.34, 1.57),
            s1 = c(1.97, 2.20, 1.34, 0.94)))

# =============================================================================
# タイトル・脚注
# =============================================================================
TXT <- list()
# 表番号：係数表＝表2、同時効果表＝表3（表1はベースライン表）。
#   {sup:…} は上付きの文献番号。
TXT$en <- list(
 t1 = paste0("Table 2: Association of social capital, health-care resources, deprivation, and clinical ",
             "indicators with the prevalence of severely reduced kidney function in 335 secondary ",
             "medical areas of Japan, 2018", ENDASH, "23"),
 n1 = paste0(
  "Data are rate ratios (95% CrI) per 1 SD increase in each standardised variable. The outcome is the ",
  "prevalence of a single eGFR below 30 mL/min per 1", MDOT, "73 m² among check-up participants with a ",
  "recorded eGFR. The main model included 14 variables; the interaction model added the product of ",
  "bridging social capital and public health nurses. The three social capital dimension labels are ",
  "those of the source framework;{sup:17} five of the eight bridging indicators and four of the six ",
  "linking indicators are measured for prefectures rather than for areas. Findings are summarised by ",
  "whether the 95% CrI excludes one; no p values are reported and no significance testing was done, ",
  "and the 14 coefficients are not shrunk towards one another. In the interaction model the ",
  "coefficient for public health nurses is the slope at the mean of bridging social capital and is ",
  "not comparable with the main-model coefficient. Every coefficient is conditional on the five ",
  "clinical indicators, so none is a total association and none a direct one. BMI=body-mass index. ",
  "CrI=credible interval. eGFR=estimated glomerular filtration rate. HbA1c=glycated haemoglobin. JADI=Japanese Areal Deprivation ",
  "Index. RR=rate ratio. SD=standard deviation. ", NA_, "=not applicable."),
 t2 = paste0("Table 3: Joint rate ratios for bridging social capital and public health nurse ",
             "density against a common reference point"),
 n2 = paste0(
  "Data are rate ratios (95% CrI) and number of region-years (%) for the outcome defined in table 2. ",
  "Every cell is compared with a common reference point at which both variables take their pooled ",
  "mean (0 SD), so rate ratios are comparable across the table. Region-years shows how many observed ",
  "region-years fall within ", PLUSMINUS, "0", MDOT, "5 SD of each cell on both axes; ", N_OUTSIDE,
  " of the 2010 fall outside every cell so defined, mostly because nurse density reaches +",
  NURSE_MAX, " SD while the cells (", PLUSMINUS, "0", MDOT, "5 SD around each grid point) reach only ", PLUSMINUS, "2", MDOT, "5 SD, so these counts sum to ", N_INCELL,
  " while the percentages are of all 2010. Observed support is the 95% highest density region of ",
  "the joint distribution of the two standardised variables; ", N_OK, " of the 20 cells tabulated ",
  "lie within it and hold observed region-years. Of the remaining ", num_en(20 - N_OK), ", ", num_en(N_OUTSUP),
  " lie outside the support and ", num_en(N_NORY), " hold no observed region-year; all ", num_en(20 - N_OK),
  " rest on extrapolation and are not interpreted, and rate ratios are not reported where no ",
  "region-year is observed. Adjustment variables were selected with respect to nurse density only, ",
  "so these rate ratios are not confounder-controlled with respect to bridging social capital. This ",
  "table is not an allocation rule: it contains no baseline rates and no costs. Cells come from 4000 ",
  "draws of the joint posterior of the three coefficients and are shown to two decimals because the ",
  "third decimal is not reproducible between runs; the same quantity in table 2 is taken from the ",
  "marginal posterior. ",
  "CrI=credible interval. SD=standard deviation. ", NA_, "=not applicable or not reported.")
)
TXT$ja <- list(
 t1 = paste0("表2：日本の335二次医療圏における腎機能高度低下の有病率と、ソーシャルキャピタル・医療資源・",
             "地域剥奪・臨床指標との関連（2018〜23年度）"),
 n1 = paste0(
  "数値は、各標準化変数の1標準偏差増加あたりの率比（95%信用区間）である。アウトカムは、eGFRが記録された",
  "受診者における、単一時点のeGFRが30 mL/min/1", MDOT, "73 m²未満であることの有病率である。主分析モデルは",
  "14変数を同時に投入し、交互作用モデルはこれに橋渡し型ソーシャルキャピタルと行政保健師数の積を加えた。",
  "3つのソーシャルキャピタル次元の名称は元の枠組みに従う[17]。橋渡し型8指標のうち5つ、連結型6指標のうち4つは、",
  "二次医療圏ではなく都道府県単位で測定されている。所見は95%信用区間が1を含むか否かで要約しており、",
  "p値は報告せず有意性検定も行っていない。また14係数は互いに収縮されていない。交互作用モデルの行政保健師数の",
  "係数は、橋渡し型ソーシャルキャピタルの平均における傾きであり、主分析の係数とは直接比較できない。",
  "すべての係数は臨床5指標で調整されており、総関連でも直接関連でもない。BMI＝体格指数。CrI＝信用区間。",
  "eGFR＝推算糸球体濾過量。HbA1c＝ヘモグロビンA1c。JADI＝日本版地域剥奪指標。RR＝率比。SC＝ソーシャルキャピタル。SD＝標準偏差。", NA_, "＝該当なし。"),
 t2 = "表3：共通参照点に対する、橋渡し型ソーシャルキャピタルと行政保健師数の同時効果",
 n2 = paste0(
  "数値は、表2に定義したアウトカムに対する率比（95%信用区間）および該当地域年数（%）である。すべてのセルは、",
  "両変数がともにプール平均（0 SD）をとる共通参照点と比較しているため、率比は表全体で直接比較できる。",
  "該当地域年数は、両軸とも各セルの", PLUSMINUS, "0", MDOT, "5 SD の範囲に入る観測地域年の数である。",
  "2010地域年のうち", N_OUTSIDE, "はどのセルにも入らない（主に行政保健師数が+", NURSE_MAX,
  " SD まで分布する一方で、各セル（格子点の", PLUSMINUS, "0", MDOT, "5 SD）の範囲は", PLUSMINUS, "2", MDOT, "5 SD までにとどまるため）。したがって地域年数の合計は", N_INCELL,
  "であり、割合は2010を分母としている。観測支持域は2変数の同時分布の95%最高密度領域であり、",
  "掲載した20セルのうち", N_OK, "セルがその内側にありかつ観測地域年をもつ。残り", 20 - N_OK, "セルのうち",
  N_OUTSUP, "セルは支持域外、", N_NORY, "セルは観測地域年がない。", 20 - N_OK,
  "セルとも外挿に依存するため解釈せず、観測地域年がないセルには率比を記載していない。調整変数は",
  "行政保健師数に対して選定したため、これらの率比は橋渡し型ソーシャルキャピタルについては交絡調整されて",
  "いない。本表は配置規則ではない。ベースラインの発生率も費用も含んでいない。各セルは3係数の同時事後分布",
  "から4000本の事後サンプルを用いて算出しており、3桁目は再実行で再現しないため小数2桁で示した",
  "（表2の同じ量は周辺事後分布による）。CrI＝信用区間。SC＝ソーシャルキャピタル。SD＝標準偏差。", NA_, "＝該当なしまたは報告なし。")
)

# =============================================================================
# 出力
# =============================================================================
# 出力先は TABLES_OUT_DIR で指定する。
#   ファイル名に実行日を付け、既存の版を上書きしない。
#   表S1 は付録（Appendix_LANWPC_*）で管理しているため、このファイルには出さない。
# PROJ（…/02_R/秘匿セル1埋め/共変量も秘匿１）から3階層上がプロジェクト直下（RQ1,2論文投稿用_eGFR）
DOC_DIR    <- Sys.getenv("TABLES_OUT_DIR")
if (!nzchar(DOC_DIR)) DOC_DIR <- normalizePath(file.path(PROJ, "..", "..", "..", "00_ドキュメント", "投稿一式_仮", "日本語版_確認用", "図表"), winslash = "/", mustWork = FALSE)
dir.create(DOC_DIR, showWarnings = FALSE, recursive = TRUE)
INCLUDE_S1 <- FALSE
RUN_DATE   <- format(Sys.Date(), "%Y-%m-%d")

# 脚注の {sup:17} を上付きの文献番号として出力する（10_Table1 と同じ）
note_fpar <- function(txt, fp, pp) {
  parts  <- regmatches(txt, gregexpr("\\{sup:[^}]*\\}|[^{]+", txt))[[1]]
  fp_sup <- update(fp, vertical.align = "superscript")
  runs <- lapply(parts, function(s) {
    if (startsWith(s, "{sup:")) ftext(sub("^\\{sup:(.*)\\}$", "\\1", s), fp_sup) else ftext(s, fp)
  })
  do.call(fpar, c(runs, list(fp_p = pp)))
}

mark_note <- function(cells, lang, digits) {
  one  <- md(formatC(1, format = "f", digits = digits))
  used <- function(m) any(grepl(m, cells, fixed = TRUE))
  s <- character()
  if (lang == "en") {
    if (used(MARK_INC)) s <- c(s, paste0(MARK_INC, "Rounds to ", one, ", but the 95% CrI includes one."))
    if (used(MARK_EXC)) s <- c(s, paste0(MARK_EXC, "Rounds to ", one, ", but the 95% CrI excludes one."))
    if (length(s)) paste0(" ", paste(s, collapse = " ")) else ""
  } else {
    if (used(MARK_INC)) s <- c(s, paste0(MARK_INC, "丸めると", one, "となるが、95%信用区間は1を含む。"))
    if (used(MARK_EXC)) s <- c(s, paste0(MARK_EXC, "丸めると", one, "となるが、95%信用区間は1を含まない。"))
    paste(s, collapse = "")
  }
}

for (lang in LANGS) {
  fontname <- if (lang == "en") FONT_EN else FONT_JA
  t1 <- build_t1(lang); t2 <- build_t2(lang)
  hh <- HEADERS[[lang]]; ww <- WIDTHS[[lang]]; tt <- TXT[[lang]]
  # † / ‡ を使った表にだけ、その意味の脚注を末尾に加える
  tt$n1 <- paste0(tt$n1, mark_note(c(t1$main, t1$int), lang, 3))
  tt$n2 <- paste0(tt$n2, mark_note(t2$rr, lang, 2))

  ft1 <- mk_ft(t1, hh$t1, ww$t1, fontname)
  ft2 <- mk_ft(t2, hh$t2, ww$t2, fontname)

  fp_title <- fp_text(font.family = fontname, font.size = SZ_HEAD, bold = TRUE)
  fp_note  <- fp_text(font.family = fontname, font.size = SZ_NOTE)
  pp <- fp_par(text.align = "left", padding.top = 0, padding.bottom = 4,
               line_spacing = 1)

  doc <- read_docx()
  doc <- body_add_fpar(doc, fpar(ftext(tt$t1, fp_title), fp_p = pp))
  doc <- body_add_flextable(doc, ft1)
  doc <- body_add_fpar(doc, note_fpar(tt$n1, fp_note, pp))
  doc <- body_add_break(doc)
  doc <- body_add_fpar(doc, fpar(ftext(tt$t2, fp_title), fp_p = pp))
  doc <- body_add_flextable(doc, ft2)
  doc <- body_add_fpar(doc, note_fpar(tt$n2, fp_note, pp))
  if (INCLUDE_S1) stop("表S1 は付録（Appendix_LANWPC_*）側で管理している。旧版の文面は ",
                       "作者側の旧版スクリプト（表番号繰り下げ前）を参照。", call. = FALSE)

  outfile <- file.path(DOC_DIR, if (lang == "en") paste0("Tables_LANWPC_", RUN_DATE, ".docx")
                                else paste0("表_LANWPC_ja_", RUN_DATE, ".docx"))
  print(doc, target = outfile)
  cat("saved:", outfile, "\n")

  # ---- 自己検証 ------------------------------------------------------------
  chk <- function(v) {
    v <- v[!is.na(v)]
    bad <- grep("[0-9]\\.[0-9]", v, value = TRUE)
    if (length(bad)) stop("mid-line 小数点になっていない値: ", paste(bad, collapse = ", "))
  }
  chk(unlist(t1[, c("main", "int")], use.names = FALSE))
  chk(unlist(t2[, c("rr", "ry")],    use.names = FALSE))
  # 該当地域年 0 のセルでは率比を出さない
  stopifnot(all(t2$rr[grepl("^0 \\(", t2$ry)] == NA_))
  # 交互作用項が SOURCE_C4I の出典CSVどおりの値になっているか
  # 特定データセットの値（0·937）をハードコードしていたため、
  #   感度分析パネル（秘匿セル1埋め版など）では必ず落ちていた。
  #   出典CSVから期待値を組み立てて突合する方式に変更し、どのパネルでも
  #   「表の値＝出典CSVの値」を検証できるようにした。
  #   出典: SOURCE_C4I が "main" なら 03_outputs/01_全係数_ロング_eGFR30.csv、
  #         "lincomb" なら 03_outputs/単純傾斜CrI/01_全係数_ロング_eGFR30.csv
  #   ★ rr_txt() は mean/q025/q975（対数スケール）があればそちらを使うため、
  #     RR列から組み立てると二重丸めで境界値がずれうる。出典行に同じ rr_txt() を
  #     当てて突合することで、丸め規則を含めて完全に一致することを確認する。
  .b_int <- coef_int[coef_int$variable == "Bridging_x_phnurse", ]
  stopifnot(nrow(.b_int) == 1)
  expect <- rr_txt(.b_int)
  if (!identical(t1$int[nrow(t1)], expect)) {
    stop(sprintf(paste0("\n[表2の交互作用行が出典CSVと一致しません]\n",
                        "  表の最終行: %s\n  出典CSVの値: %s\n",
                        "  出典: %s\n"),
                 t1$int[nrow(t1)], expect, coef_int_path), call. = FALSE)
  }
  cat(sprintf("self-check (%s): 交互作用項 %s = 出典CSVと一致\n", lang, expect))
  # 記号の付け忘れがないか：1·000（表2）/ 1·00（表3）の端は必ず † か ‡ を伴う
  .one3 <- paste0("(?<![0-9", MDOT, "])1", MDOT, "000(?![0-9\u2020\u2021])")
  .one2 <- paste0("(?<![0-9", MDOT, "])1", MDOT, "00(?![0-9\u2020\u2021])")
  # 点推定（セル先頭の値）は記号の対象外。区間の端（点推定より後ろ）だけを検査する
  .ends <- function(x) sub("^[^ ]+ +", "", x)
  .c2 <- c(t1$main, t1$int)
  .bad <- c(.c2[grepl(.one3, .ends(.c2), perl = TRUE)],
            t2$rr[grepl(.one2, .ends(t2$rr), perl = TRUE)])
  if (length(.bad)) stop("記号のない 1·000 / 1·00 の端: ", paste(.bad, collapse = " | "), call. = FALSE)
  # 表3は小数2桁（参照点・該当なしを除く）
  .t3 <- t2$rr[t2$kind == "D" & !(t2$rr %in% c(NA_, t2_words[[lang]][["ref"]]))]
  if (!all(grepl(paste0("^[0-9]", MDOT, "[0-9]{2}[\u2020\u2021]? \\([0-9]", MDOT, "[0-9]{2}[\u2020\u2021]?", ENDASH, "[0-9]", MDOT, "[0-9]{2}[\u2020\u2021]?\\)$"), .t3)))
    stop("表3に小数2桁でないセルがある: ", paste(.t3, collapse = " | "), call. = FALSE)
  cat(sprintf("self-check (%s): 記号 表2 %s%d %s%d ／ 表3 %s%d %s%d、表3は2桁\n", lang,
              MARK_INC, sum(grepl(MARK_INC, c(t1$main, t1$int), fixed = TRUE)),
              MARK_EXC, sum(grepl(MARK_EXC, c(t1$main, t1$int), fixed = TRUE)),
              MARK_INC, sum(grepl(MARK_INC, t2$rr, fixed = TRUE)),
              MARK_EXC, sum(grepl(MARK_EXC, t2$rr, fixed = TRUE))))
}
