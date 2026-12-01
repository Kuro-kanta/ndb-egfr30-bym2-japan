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
# Fig4（A30版）: 行政保健師 × 橋渡し型SC の同時効果グリッド（共通参照点方式）
# =============================================================================
# 【目的】
#   Knol & VanderWeele (2012, Int J Epidemiol) 推奨①「単一の共通参照群に対する
#   効果指標を提示する」に準拠した提示を行う。
#
#   既存の Fig3（単純傾斜）は「橋渡し型SCの水準別にみた保健師1SD増の *傾き*」を
#   示すが、KVdW が Table 5 を "uninformative" と批判した理由のとおり、傾きだけでは
#   「保健師が低くSCが高い圏域」と「保健師が高くSCが低い圏域」のどちらが
#   リスクが高いか（＝ *水準* の大小関係）が読者にわからない。
#   本スクリプトは共通参照点 (保健師_z = 0, 橋渡し型SC_z = 0)＝両変数とも全国平均
#   に対する率比の2次元曲面を描き、この情報を補う。
#
# 【重要な注意】
#   対数線形モデルなので、この曲面は β_ph・β_br・β_ix の3係数で解析的に決まる
#   鞍型曲面であり、統計的な新情報は含まない。価値は (a) KVdW準拠の提示形式と
#   (b) 観測支持域の可視化（＝どの組み合わせに実際に医療圏が存在するか）にある。
#   (b) は Fig3 の周辺分布ヒストグラムでは答えられない部分であり、
#   「保健師が高くSCが低い」＝有害方向の角がデータ上空でないかを直接示す。
#
# 【モデル】
#   C4i（主分析＋交互作用モデル、15変数）のみを扱う。
#   扱うモデルは主分析と主分析＋交互作用モデルの2つのみで、
#   C5i（感度分析）は描かない。
#
# 【入力】
#   03_outputs/_cache_lincomb/eGFR30_C4i.rds
#       … run_A30_lincomb_C4i_C5i.R が config=TRUE 付きで保存した INLA fit。
#         事後サンプリング（β の *同時* 事後）に config=TRUE が必須。
#   （観測点は上記 fit$.args$data から復元する。失敗時は _setup_A30.R 経由で再構築）
#
# 【出力】
#   03_outputs/Fig4_A30/Fig4_ja.pdf/.png, Fig4_en.pdf/.png
#   03_outputs/単純傾斜CrI/21_同時効果グリッド_連続_eGFR30.csv   … 全格子点
#   03_outputs/単純傾斜CrI/22_同時効果グリッド_5x5表_eGFR30.csv  … KVdW形式の粗グリッド表
#   03_outputs/単純傾斜CrI/23_観測支持域診断_eGFR30.csv          … 相関・範囲・セル別地域年数
#
# 【実行方法】
#   本スクリプトは 00_run.R（--fit --figures）から呼び出される。単独実行は想定しない。
#   ※ 本ファイルは UTF-8。
#
# 【所要時間】
#   キャッシュ再利用のため INLA の再推定は不要。事後サンプリング4000本で1〜3分程度。
#
# 【設計上の注意（診断結果に基づく）】
#     (a) 行政保健師_z の実測範囲が -1.357〜+5.164（右に強く歪む）と判明したため、
#         描画範囲を変数ごとに非対称化（GRID_PH / GRID_BR）し、粗グリッド表の
#         保健師側の水準から -2 を削除した（定義域外のため）。
#     (b) 2変数の相関が r = +0.4845 と実質的な水準であることが判明。観測は対角線上に
#         集中し、表の四隅は構造的に空になる。相関・歪度の診断出力を追加した。
#     (c) 「リスク方向かつ支持域内の格子点数」による警告が甘すぎた（85点=3.3%で
#         警告が出なかったが、実際に解釈可能なセルは2つのみ）。粗グリッド表に対する
#         厳格判定（有意 × 支持域内 × 地域年数>0）を追加し、警告をそちらに移した。
#     (d) 作図: パネルBの縦軸をB自身の左端に追加した（従来はAと共有させ目盛を
#         消していたが、2パネルの間にAの凡例が入るためBの縦位置が読みにくかった）。
#         あわせて両パネルに目盛線を追加し、図の横幅を 11.0 → 11.6 インチに拡張した。
# =============================================================================


# ---- 0. 設定 ----------------------------------------------------------------
# ※ 保存フラグ。既存の run_A30_Fig*.R と同じ作法で TRUE を既定とする。
#    図・CSVを書き出したくない場合はここを FALSE にする。
SAVE_FIG  <- TRUE
SAVE_CSV  <- TRUE

MODEL_ID  <- "C4i"      # 主分析＋交互作用モデル
OUTCOME   <- "eGFR30"

N_POST    <- 4000       # 事後サンプル数（14_符号反転点 と同じ本数に揃える）
SEED      <- 20260816   # 再現性のため固定

# 描画範囲。初回実行の診断結果を踏まえ、変数ごとに非対称に設定する。
#   行政保健師_z : 実測 -1.357 〜 +5.164（右に強く歪む。z < -1.36 は定義域外）
#   橋渡し型SC_z : 実測 -2.322 〜 +3.402
# 対称な [-2.5, +2.5] にすると、保健師側の左1/3が「そもそも存在しない領域」で
# 埋まり、図の面積を無駄にするうえ読者に誤った印象を与える。
GRID_PH   <- c(-1.6, 3.0)   # 行政保健師_z の描画範囲
GRID_BR   <- c(-2.6, 3.0)   # 橋渡し型SC_z の描画範囲
GRID_STEP <- 0.1            # 格子の刻み
HDR_LEVEL <- 0.95           # 観測支持域＝観測の 95% を含む最高密度領域

# 粗グリッド表の水準。保健師は -2 が定義域外（実測最小 -1.357）のため -1 から始める。
TABLE_PH  <- c(-1, 0, 1, 2)
TABLE_BR  <- c(-2, -1, 0, 1, 2)
CELL_HALF <- 0.5        # 粗グリッド表のセル幅の半分（地域年数の集計範囲）

# 参照点（両変数とも平均）
REF_PH <- 0
REF_BR <- 0


# ---- 1. パッケージ ----------------------------------------------------------
.ensure_pkg <- function(pkg) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    cat(sprintf("パッケージ '%s' が見つからないため自動インストールします…\n", pkg))
    stop(paste("Missing preflight dependency:", pkg), call.=FALSE)
  }
  suppressMessages(library(pkg, character.only = TRUE))
}
invisible(lapply(c("ggplot2", "patchwork", "MASS"), .ensure_pkg))

if (!requireNamespace("INLA", quietly = TRUE)) {
  stop(paste0(
    "\n[INLA が見つかりません]\n",
    "  本スクリプトは inla.posterior.sample() を使うため INLA が必須です。\n",
    "  install.packages(\"INLA\", repos = c(getOption(\"repos\"),\n",
    "                   INLA = \"https://inla.r-inla-download.org/R/stable\"), dep = TRUE)\n"),
    call. = FALSE)
}
suppressMessages(library(INLA))


# ---- 2. パス解決 ------------------------------------------------------------
# 兄弟スクリプト（run_A30_Fig3_単純傾斜.R）と同じく BASE_DIR 直書き方式にするが、
# Rscript / source() のどちらでも動くよう、スクリプト位置からの解決も試みる。
.resolve_script_dir <- function() {
  args <- commandArgs(trailingOnly = FALSE)
  m <- grep("^--file=", args)
  if (length(m) > 0) {
    return(dirname(normalizePath(sub("^--file=", "", args[m[1]]),
                                 winslash = "/", mustWork = FALSE)))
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
  normalizePath(getwd(), winslash = "/", mustWork = FALSE)
}

BASE_DIR <- Sys.getenv("SIP_BASE_DIR")
A30_DIR  <- file.path(BASE_DIR, "RQ1,2論文投稿用_eGFR")

# BASE_DIR が存在しない環境（マウントパス等）では、スクリプト位置から遡る
if (!dir.exists(A30_DIR)) {
  .sd <- .resolve_script_dir()                 # …/10_A30オフセット再分析/02_R
  .cand <- normalizePath(file.path(.sd, ".."), winslash = "/", mustWork = FALSE)
  if (dir.exists(file.path(.cand, "03_outputs"))) {
    A30_DIR  <- .cand
    BASE_DIR <- normalizePath(file.path(.cand, "..", ".."), winslash = "/", mustWork = FALSE)
    cat(sprintf("  [パス解決] BASE_DIR を実行位置から推定: %s\n", BASE_DIR))
  } else {
    stop(sprintf("\n[A30_DIR が見つかりません]\n  想定: %s\n  推定: %s\n", A30_DIR, .cand),
         call. = FALSE)
  }
}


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

CACHE_PATH <- file.path(A30_DIR, "03_outputs", "_cache_lincomb",
                        sprintf("%s_%s.rds", OUTCOME, MODEL_ID))
PANEL_PATH <- file.path(A30_DIR, "01_data", "spatiotemporal_bym2_data_6時点_A30.csv")
SLOPE_PATH <- file.path(A30_DIR, "03_outputs", "単純傾斜CrI",
                        sprintf("11_単純傾斜_保健師_CrI付き_%s.csv", OUTCOME))
OUT_FIG    <- file.path(A30_DIR, "03_outputs", "Fig4_A30")
OUT_CSV    <- file.path(A30_DIR, "03_outputs", "単純傾斜CrI")
dir.create(OUT_FIG, showWarnings = FALSE, recursive = TRUE)
dir.create(OUT_CSV, showWarnings = FALSE, recursive = TRUE)

banner <- function(txt) {
  cat("\n", strrep("=", 78), "\n", txt, "\n", strrep("=", 78), "\n", sep = "")
}

# BOM付きUTF-8で保存する（既存CSVと同じ。Excelでの文字化け回避）
# write.table(append = TRUE) はBOMと相性が悪いため、バイト列を組み立てて一括書き出しする。
save_csv_bom <- function(df, path) {
  txt <- utils::capture.output(utils::write.csv(df, row.names = FALSE))
  raw <- c(as.raw(c(0xEF, 0xBB, 0xBF)),
           charToRaw(enc2utf8(paste0(paste(txt, collapse = "\n"), "\n"))))
  con <- file(path, open = "wb"); writeBin(raw, con); close(con)
  cat(sprintf("  保存: %s\n", basename(path)))
}


# ---- 3. キャッシュ読み込み --------------------------------------------------
banner("STEP 1 / 7  キャッシュ済み INLA fit の読み込み")

if (!file.exists(CACHE_PATH)) {
  stop(paste0(
    "\n[キャッシュが見つかりません]\n  ", CACHE_PATH, "\n\n",
    "  対処: 先に 04_単純傾斜CrI_lincomb.R を実行してください\n",
    "  （config = TRUE 付きで推定され、このRDSが生成されます。\n",
    "   本フォルダでは容量の都合上 _cache_lincomb/ を同梱していません）。\n"),
    call. = FALSE)
}

cc  <- readRDS(CACHE_PATH)
fit <- cc$fit
cat(sprintf("  モデル      : %s\n", MODEL_ID))
cat(sprintf("  保存日時    : %s\n", cc$saved_at))
cat(sprintf("  offset種別  : %s (md5 %s)\n", cc$offset_kind, substr(cc$offset_md5, 1, 8)))
cat(sprintf("  共変量数    : %d\n", length(cc$covs)))

# 交互作用項の変数名をキャッシュ側の covs から解決する（ハードコーディングしない）
PH <- "ph_nurses_per_10k_z"
BR <- "Bridging_SC_z"
IX <- grep("^Bridging_x_", cc$covs, value = TRUE)
if (length(IX) != 1L) {
  stop(sprintf("[交互作用項を一意に特定できません] 該当: %s",
               paste(IX, collapse = ", ")), call. = FALSE)
}
stopifnot(all(c(PH, BR, IX) %in% cc$covs))
cat(sprintf("  主効果      : %s / %s\n", PH, BR))
cat(sprintf("  交互作用項  : %s\n", IX))


# ---- 4. 観測データの復元 ----------------------------------------------------
banner("STEP 2 / 7  観測データ（2,010地域年）の復元")

df <- NULL
# 経路A: inla() に渡した data がfitに保存されている（高速・INLAグラフ再構築不要）
if (!is.null(fit$.args$data) && all(c(PH, BR) %in% names(fit$.args$data))) {
  df <- fit$.args$data
  cat("  [経路A] fit$.args$data から復元しました。\n")
} else {
  # 経路B: _setup_A30.R 経由で load_panel() を呼ぶ（遅いが確実）
  cat("  [経路A失敗] _setup_A30.R 経由でパネルを再構築します…\n")
  .setup <- file.path(.resolve_script_dir(), "_setup_A30.R")
  if (!file.exists(.setup)) .setup <- file.path(A30_DIR, "02_R", "_setup_A30.R")
  if (!file.exists(.setup)) {
    stop("\n[_setup_A30.R が見つかりません] 02_R/ を作業ディレクトリにして再実行してください。\n",
         call. = FALSE)
  }
  assign("A30_SETUP_PATH", normalizePath(.setup, winslash = "/"), envir = globalenv())
  source(.setup, encoding = "UTF-8", local = FALSE)
  .gr <- build_graph()
  df  <- load_panel(OUTCOME, .gr$gdf, .gr$N)$df
  cat("  [経路B] load_panel() から復元しました。\n")
}

stopifnot(all(c(PH, BR) %in% names(df)))
x_obs <- as.numeric(df[[PH]])   # 行政保健師（標準化スコア）
z_obs <- as.numeric(df[[BR]])   # 橋渡し型SC（標準化スコア）
ok    <- is.finite(x_obs) & is.finite(z_obs)
x_obs <- x_obs[ok]; z_obs <- z_obs[ok]

N_OBS <- length(x_obs)
R_XZ  <- cor(x_obs, z_obs)
cat(sprintf("  地域年数    : %d\n", N_OBS))
cat(sprintf("  保健師_z    : %.2f 〜 %.2f\n", min(x_obs), max(x_obs)))
cat(sprintf("  橋渡し型SC_z: %.2f 〜 %.2f\n", min(z_obs), max(z_obs)))
cat(sprintf("  2変数の相関 : r = %+.4f\n", R_XZ))
if (abs(R_XZ) >= 0.4) {
  cat("    ★★ 相関が実質的な水準です。観測は対角線上に集中し、\n")
  cat("       格子の四隅（両変数が逆方向に極端な組み合わせ）は構造的に空になります。\n")
  cat("       四隅の推定値は必ず外挿として扱ってください。\n")
} else if (abs(R_XZ) > 0.2) {
  cat("    ★ 相関がやや高く、四隅は観測が疎になります。\n")
}

# 歪みの診断（1SD増という対比の解釈可能性に直結する）
skew_note <- function(v, nm) {
  sk <- mean((v - mean(v))^3) / sd(v)^3
  cat(sprintf("  %s: 歪度 %+.2f（下限 %+.2f SD / 上限 %+.2f SD）", nm, sk, min(v), max(v)))
  if (abs(sk) > 1) {
    cat(" ← ★強い歪み。『1SD増』の実質的な意味が分布の位置により大きく異なります。\n")
  } else cat("\n")
}
skew_note(x_obs, "行政保健師_z  ")
skew_note(z_obs, "橋渡し型SC_z  ")


# ---- 5. 事後サンプリング（βの同時事後）--------------------------------------
banner("STEP 3 / 7  事後サンプリング（β_ph, β_br, β_ix の同時事後）")
cat(sprintf("  inla.posterior.sample(%d) を実行します（1〜3分程度）…\n", N_POST))

set.seed(SEED)
t0  <- Sys.time()
smp <- tryCatch(inla.posterior.sample(N_POST, fit, seed = SEED, num.threads = "1:1"), error = function(e) NULL)
if (is.null(smp)) {
  stop(paste0("\n[事後サンプリングに失敗]\n",
              "  キャッシュが control.compute = list(config = TRUE) で\n",
              "  推定されているか確認してください。\n"), call. = FALSE)
}
cat(sprintf("  完了: %.1f 秒\n", as.numeric(difftime(Sys.time(), t0, units = "secs"))))

nms  <- rownames(smp[[1]]$latent)
i_ph <- grep(sprintf("^%s", PH), nms)[1]
i_br <- grep(sprintf("^%s", BR), nms)[1]
i_ix <- grep(sprintf("^%s", IX), nms)[1]
if (any(is.na(c(i_ph, i_br, i_ix)))) {
  stop("[latent から係数を特定できません] 変数名の綴りを確認してください。", call. = FALSE)
}

B <- rbind(
  b_ph = vapply(smp, function(s) s$latent[i_ph, 1], numeric(1)),
  b_br = vapply(smp, function(s) s$latent[i_br, 1], numeric(1)),
  b_ix = vapply(smp, function(s) s$latent[i_ix, 1], numeric(1))
)   # 3 × N_POST
rm(smp); invisible(gc())
# 2026-10-29: save these draws for steps 10 (sign-reversal point) and 11 (RERI), so that Figure 3, appendix
# Table S5, Figure S1 and the RERI all use the same draws (17 significant digits: the values are read back exactly).
.draws_csv <- file.path(OUT_CSV, sprintf("_事後抽出_%s_seed%d.csv", MODEL_ID, SEED))
writeLines(c("draw,b_ph,b_br,b_ix",
             sprintf("%d,%.17g,%.17g,%.17g", seq_len(ncol(B)), B["b_ph", ], B["b_br", ], B["b_ix", ])),
           .draws_csv, useBytes = TRUE)
cat(sprintf("  [draws] saved for steps 10 and 11: %s\n", .draws_csv))

cat("\n  --- 事後要約（率比スケール, 1SD増あたり）---\n")
for (k in seq_len(3)) {
  q <- quantile(exp(B[k, ]), c(0.025, 0.5, 0.975))
  cat(sprintf("    %-5s  RR = %.4f [%.4f, %.4f]\n",
              rownames(B)[k], q[[2]], q[[1]], q[[3]]))
}


# ---- 6. 同時効果グリッドの計算 ----------------------------------------------
banner("STEP 4 / 7  同時効果グリッドの計算")

# 参照点 (REF_PH, REF_BR) に対する率比:
#   log RR(x, z) = b_ph*(x - x0) + b_br*(z - z0) + b_ix*(x*z - x0*z0)
gx   <- seq(GRID_PH[1], GRID_PH[2], by = GRID_STEP)
gy   <- seq(GRID_BR[1], GRID_BR[2], by = GRID_STEP)
grid <- expand.grid(ph_z = gx, br_z = gy)
cat(sprintf("  格子: 保健師 %d 点 × 橋渡し型SC %d 点 = %d 点 × 事後 %d 本\n",
            length(gx), length(gy), nrow(grid), N_POST))
cat(sprintf("  描画範囲に入る観測: %.1f%%（%d / %d 地域年）\n",
            100 * mean(x_obs >= GRID_PH[1] & x_obs <= GRID_PH[2] &
                       z_obs >= GRID_BR[1] & z_obs <= GRID_BR[2]),
            sum(x_obs >= GRID_PH[1] & x_obs <= GRID_PH[2] &
                z_obs >= GRID_BR[1] & z_obs <= GRID_BR[2]), N_OBS))

# デザイン行列（ncell × 3）× B（3 × N_POST）で一括計算
G <- cbind(grid$ph_z - REF_PH,
           grid$br_z - REF_BR,
           grid$ph_z * grid$br_z - REF_PH * REF_BR)
logRR <- G %*% B                      # ncell × N_POST
qs    <- t(apply(logRR, 1, quantile, probs = c(0.025, 0.5, 0.975)))

grid$RR     <- exp(qs[, 2])
grid$RR_lo  <- exp(qs[, 1])
grid$RR_hi  <- exp(qs[, 3])
grid$P_保護 <- rowMeans(logRR < 0)    # P(RR < 1 | data)
grid$判定   <- ifelse(grid$RR_hi < 1, "protective",
                ifelse(grid$RR_lo > 1, "harmful", "indeterminate"))
rm(logRR); invisible(gc())

cat(sprintf("  RR中央値の範囲: %.3f 〜 %.3f\n", min(grid$RR), max(grid$RR)))
cat(sprintf("  95%%CrIが1を除外する格子点: 保護方向 %.1f%% / リスク方向 %.1f%%\n",
            100 * mean(grid$判定 == "protective"),
            100 * mean(grid$判定 == "harmful")))


# ---- 7. 観測支持域（95% 最高密度領域）--------------------------------------
banner("STEP 5 / 7  観測支持域（HDR）の推定")
# 目的: 「保健師が高くSCが低い」等の角に実際に医療圏が存在するのかを示し、
#       外挿領域を図上でグレーアウトするためのマスクを作る。

.lims <- c(min(GRID_PH[1], min(x_obs)) - 0.2, max(GRID_PH[2], max(x_obs)) + 0.2,
           min(GRID_BR[1], min(z_obs)) - 0.2, max(GRID_BR[2], max(z_obs)) + 0.2)
kd <- MASS::kde2d(x_obs, z_obs, n = 200, lims = .lims)

# kde2d グリッドから任意点の密度を双線形補間する（fields パッケージ不要）
interp_dens <- function(kd, xo, yo) {
  ix <- findInterval(xo, kd$x, all.inside = TRUE)
  iy <- findInterval(yo, kd$y, all.inside = TRUE)
  tx <- (xo - kd$x[ix]) / (kd$x[ix + 1] - kd$x[ix])
  ty <- (yo - kd$y[iy]) / (kd$y[iy + 1] - kd$y[iy])
  tx <- pmin(pmax(tx, 0), 1); ty <- pmin(pmax(ty, 0), 1)
  z  <- kd$z
  (1 - tx) * (1 - ty) * z[cbind(ix,     iy)] +
        tx  * (1 - ty) * z[cbind(ix + 1, iy)] +
  (1 - tx) *       ty  * z[cbind(ix,     iy + 1)] +
        tx  *       ty  * z[cbind(ix + 1, iy + 1)]
}

dens_obs  <- interp_dens(kd, x_obs, z_obs)
DENS_THR  <- as.numeric(quantile(dens_obs, 1 - HDR_LEVEL))   # 観測の95%を含む閾値
grid$dens <- interp_dens(kd, grid$ph_z, grid$br_z)
grid$支持域内 <- grid$dens >= DENS_THR

cat(sprintf("  HDR水準     : %.0f%%（観測の%.0f%%を含む密度閾値 = %.5f）\n",
            100 * HDR_LEVEL, 100 * HDR_LEVEL, DENS_THR))
cat(sprintf("  支持域内の格子点: %.1f%%\n", 100 * mean(grid$支持域内)))

# 「有害方向かつ支持域内」の格子点数。
# ※ 修正: 初回実行でこの指標は 85 点（3.3%）となり警告が出なかったが、
#    実際には粗グリッド表で「有意にリスク方向かつ支持域内かつ地域年数>0」のセルは
#    2つしかなかった。格子点ベースの判定は甘すぎるため、
#    厳格な判定は STEP 6（粗グリッド表）側で行う。ここは参考値として残す。
n_harm_in <- sum(grid$判定 == "harmful" & grid$支持域内)
cat(sprintf("  リスク方向かつ支持域内の格子点: %d 点（全体の %.1f%%、参考値）\n",
            n_harm_in, 100 * n_harm_in / nrow(grid)))
cat("    ※ 厳格な判定は STEP 6 の粗グリッド表（実測地域年数つき）で行います。\n")


# ---- 8. 粗グリッド表（KVdW推奨①の形式）------------------------------------
banner("STEP 6 / 7  粗グリッド表（共通参照点方式）の作成")

tbl_grid <- expand.grid(ph_z = TABLE_PH, br_z = TABLE_BR)
G2 <- cbind(tbl_grid$ph_z - REF_PH,
            tbl_grid$br_z - REF_BR,
            tbl_grid$ph_z * tbl_grid$br_z - REF_PH * REF_BR)
lr2 <- G2 %*% B
q2  <- t(apply(lr2, 1, quantile, probs = c(0.025, 0.5, 0.975)))

# 【数値の正】RR列を4桁で丸めると、Table 2 で3桁に落とすときに二重丸めになり
#   境界セル（例 1.0015）が1単位ずれる。01_全係数_ロング と同じ運用にできるよう、
#   対数スケールの分位点を6桁で併記する。表の生成側はこの log_* 列から
#   exp して floor(|x|*1000+0.5)/1000 で丸めること。
tbl <- data.frame(
  model_id       = MODEL_ID,
  行政保健師_z   = tbl_grid$ph_z,
  橋渡し型SC_z   = tbl_grid$br_z,
  log_RR         = round(q2[, 2], 6),
  log_RR_lo      = round(q2[, 1], 6),
  log_RR_hi      = round(q2[, 3], 6),
  RR             = round(exp(q2[, 2]), 4),
  RR_lo          = round(exp(q2[, 1]), 4),
  RR_hi          = round(exp(q2[, 3]), 4),
  有意           = ifelse(exp(q2[, 3]) < 1 | exp(q2[, 1]) > 1, "*", ""),
  stringsAsFactors = FALSE
)
# 各セル（±0.5の箱）に該当する地域年数
tbl$地域年数 <- vapply(seq_len(nrow(tbl)), function(i) {
  sum(abs(x_obs - tbl$行政保健師_z[i]) <= CELL_HALF &
      abs(z_obs - tbl$橋渡し型SC_z[i]) <= CELL_HALF)
}, integer(1))
tbl$割合 <- sprintf("%.1f%%", 100 * tbl$地域年数 / N_OBS)
tbl$支持域内 <- ifelse(interp_dens(kd, tbl$行政保健師_z, tbl$橋渡し型SC_z) >= DENS_THR,
                       "はい", "いいえ")
# 参照セルは定義上 RR = 1
i_ref <- which(tbl$行政保健師_z == REF_PH & tbl$橋渡し型SC_z == REF_BR)
# 備考: 変数の観測範囲外 > 支持域外 > 参照点 の優先度で付す
tbl$備考 <- ifelse(
  tbl$行政保健師_z < min(x_obs) | tbl$行政保健師_z > max(x_obs) |
  tbl$橋渡し型SC_z < min(z_obs) | tbl$橋渡し型SC_z > max(z_obs),
  "変数の観測範囲外",
  ifelse(tbl$地域年数 == 0, "該当地域年なし",
  ifelse(tbl$支持域内 == "いいえ", "支持域外（外挿）", "")))
tbl$備考[i_ref] <- "参照点"
tbl$RR[i_ref] <- 1; tbl$RR_lo[i_ref] <- 1; tbl$RR_hi[i_ref] <- 1
tbl$有意[i_ref] <- ""

cat("\n  --- 共通参照点 (保健師_z=0, 橋渡し型SC_z=0) に対する率比 ---\n")
print(tbl[, c("行政保健師_z", "橋渡し型SC_z", "RR", "RR_lo", "RR_hi",
              "有意", "地域年数", "支持域内", "備考")], row.names = FALSE)

# --- 厳格な支持判定（論文に書いてよいセルの絞り込み）------------------------
# 「有意 × 支持域内 × 実測地域年数 > 0」を満たすセルのみが解釈可能とする。
is_sig  <- tbl$有意 == "*"
is_supp <- tbl$支持域内 == "はい" & tbl$地域年数 > 0
harm_ok <- tbl[is_sig & is_supp & tbl$RR_lo > 1, ]
prot_ok <- tbl[is_sig & is_supp & tbl$RR_hi < 1, ]

cat(sprintf("\n  --- 厳格判定（有意 かつ 支持域内 かつ 地域年数>0）---\n"))
cat(sprintf("    リスク方向のセル: %d 個 / 保護方向のセル: %d 個\n",
            nrow(harm_ok), nrow(prot_ok)))
if (nrow(harm_ok) == 0) {
  cat("\n  ★★★ 警告: 有意にリスク方向となるセルは、すべて観測支持域の外です。\n")
  cat("       『橋渡し型SCが乏しい地域では保健師配置がリスク方向』という記述は\n")
  cat("       純粋な外挿になります。論文では明記するか、記述を落としてください。\n")
} else {
  cat("    リスク方向で解釈可能なセル:\n")
  for (i in seq_len(nrow(harm_ok))) {
    cat(sprintf("      保健師_z=%+.0f × SC_z=%+.0f  RR=%.3f [%.3f, %.3f]  地域年 %d (%s)\n",
                harm_ok$行政保健師_z[i], harm_ok$橋渡し型SC_z[i], harm_ok$RR[i],
                harm_ok$RR_lo[i], harm_ok$RR_hi[i], harm_ok$地域年数[i], harm_ok$割合[i]))
  }
  if (max(harm_ok$RR) < 1.10) {
    cat("      ※ いずれも RR < 1.10。リスク方向の関連は『存在するが小さい』と\n")
    cat("         書くのが正確です。表の四隅の大きな値（RR 1.2〜1.3）は外挿です。\n")
  }
}

# 最高リスク・最低リスクのセル（支持域内に限定して報告する）
sup <- tbl[is_supp, ]
if (nrow(sup) > 0) {
  i_max <- which.max(sup$RR); i_min <- which.min(sup$RR)
  cat(sprintf("\n  [支持域内] 最高リスク: 保健師_z=%+.0f × SC_z=%+.0f  RR=%.3f [%.3f, %.3f]（地域年 %d）\n",
              sup$行政保健師_z[i_max], sup$橋渡し型SC_z[i_max],
              sup$RR[i_max], sup$RR_lo[i_max], sup$RR_hi[i_max], sup$地域年数[i_max]))
  cat(sprintf("  [支持域内] 最低リスク: 保健師_z=%+.0f × SC_z=%+.0f  RR=%.3f [%.3f, %.3f]（地域年 %d）\n",
              sup$行政保健師_z[i_min], sup$橋渡し型SC_z[i_min],
              sup$RR[i_min], sup$RR_lo[i_min], sup$RR_hi[i_min], sup$地域年数[i_min]))
}
# 参考: 表全体（外挿を含む）の最大・最小
j_max <- which.max(tbl$RR); j_min <- which.min(tbl$RR)
cat(sprintf("  [参考・外挿込み] 最大 RR=%.3f（保健師_z=%+.0f × SC_z=%+.0f, 地域年 %d）／",
            tbl$RR[j_max], tbl$行政保健師_z[j_max], tbl$橋渡し型SC_z[j_max], tbl$地域年数[j_max]))
cat(sprintf("最小 RR=%.3f（地域年 %d）\n", tbl$RR[j_min], tbl$地域年数[j_min]))

# 診断表（観測支持域まわり）
.skew <- function(v) mean((v - mean(v))^3) / sd(v)^3
diag_tbl <- data.frame(
  項目 = c("地域年数", "保健師_z 最小", "保健師_z 最大", "保健師_z 歪度",
           "橋渡し型SC_z 最小", "橋渡し型SC_z 最大", "橋渡し型SC_z 歪度",
           "2変数の相関 r",
           "HDR水準", "HDR密度閾値", "支持域内の格子点割合",
           "リスク方向かつ支持域内の格子点数（参考値）",
           "厳格判定: リスク方向で解釈可能なセル数",
           "厳格判定: 保護方向で解釈可能なセル数"),
  値 = c(sprintf("%d", N_OBS),
         sprintf("%.3f", min(x_obs)), sprintf("%.3f", max(x_obs)),
         sprintf("%+.2f", .skew(x_obs)),
         sprintf("%.3f", min(z_obs)), sprintf("%.3f", max(z_obs)),
         sprintf("%+.2f", .skew(z_obs)),
         sprintf("%+.4f", R_XZ),
         sprintf("%.0f%%", 100 * HDR_LEVEL), sprintf("%.6f", DENS_THR),
         sprintf("%.1f%%", 100 * mean(grid$支持域内)),
         sprintf("%d", n_harm_in),
         sprintf("%d", nrow(harm_ok)),
         sprintf("%d", nrow(prot_ok))),
  stringsAsFactors = FALSE
)


# ---- 9. 自己検証: 既存 lincomb（単純傾斜）との整合 --------------------------
banner("STEP 7 / 7  自己検証（既存の単純傾斜CSVとの突合）")
# グリッドが正しければ、logRR(x=1, z) - logRR(x=0, z) = β_ph + β_ix*z となり、
# これは 11_単純傾斜_保健師_CrI付き_*.csv の値と一致するはずである。

if (file.exists(SLOPE_PATH)) {
  # 既存CSVはBOM付きのため "UTF-8-BOM" で読む（BOMが残ると1列目名が壊れる）
  ref <- read.csv(SLOPE_PATH, fileEncoding = "UTF-8-BOM", check.names = FALSE,
                  stringsAsFactors = FALSE)
  stopifnot("model_id" %in% names(ref))
  names(ref)[names(ref) == "橋渡し型SC_z"] <- "z"
  ref <- ref[ref$model_id == MODEL_ID, ]

  chk_z  <- ref$z
  slope  <- outer(rep(1, length(chk_z)), B["b_ph", ]) +
            outer(chk_z,                 B["b_ix", ])   # β_ph + β_ix*z
  sq     <- t(apply(slope, 1, quantile, probs = c(0.025, 0.5, 0.975)))
  cmp <- data.frame(
    橋渡し型SC_z = chk_z,
    RR_本スクリプト = round(exp(sq[, 2]), 4),
    RR_既存CSV      = ref$RR,
    差              = round(exp(sq[, 2]) - ref$RR, 5),
    stringsAsFactors = FALSE
  )
  print(cmp, row.names = FALSE)
  max_d <- max(abs(cmp$差), na.rm = TRUE)
  cat(sprintf("\n  最大差: %.5f\n", max_d))
  if (max_d > 0.003) {
    warning("既存の単純傾斜CSVと 0.003 を超える差があります。設定の差異を確認してください。")
    cat("  ★注意: 既存CSVはlincomb（解析的）、本スクリプトは事後サンプリング（モンテカルロ）\n")
    cat("     による算出のため微小な差は正常ですが、0.003超の場合は設定を確認してください。\n")
  } else {
    cat("  → OK。グリッドは既存の単純傾斜と整合しています。\n")
  }
} else {
  cat(sprintf("  [スキップ] 照合先が未生成です: %s\n", SLOPE_PATH))
}


# ---- 10. 作図 ---------------------------------------------------------------
banner("作図")

# 【LANWPC体裁】図中の文字サイズは全図8ptに統一する。
FS <- 8
# 【LANWPC体裁】小数点は mid-line（0·85）。数字に挟まれたピリオドのみ置換。
md <- function(s) gsub("(?<=[0-9])\\.(?=[0-9])", "\u00b7", s, perl = TRUE)
# 軸目盛の数値も mid-line 小数点にする（format で桁を揃えてから置換する）。
# 【LANWPC体裁】負号は ASCII ハイフンではなく minus sign（U+2212）にする。
mdnum <- function(x) md(gsub("^-", "\u2212", format(x, trim = TRUE)))

LABELS <- list(
  ja = list(
    title  = "図4　行政保健師と橋渡し型SCの同時効果（両変数とも全国平均を参照点とする率比）",
    x      = "行政保健師数（標準化スコア z）",
    y      = "橋渡し型ソーシャルキャピタル（標準化スコア z）",
    pa     = "率比の事後中央値",
    pb     = "95%信用区間による判定",
    fill_a = "率比\n（参照点 = 両変数とも平均）",
    # Protective / Harmful は因果語のため使わない。点推定ではなく
    #   「区間の位置」の分類であることが分かる書き方にする（"lies entirely below one / above one / includes one" の分類）。
    lv     = c(protective    = "95%CrIが1を完全に下回る",
               indeterminate = "95%CrIが1を含む",
               harmful       = "95%CrIが1を完全に上回る"),
    note   = paste0(
      "参照点は行政保健師・橋渡し型SCとも全国平均（z=0、白丸）。等高線は率比0.05刻み、太線が率比1。",
      "黒点は335二次医療圏×6年＝2,010地域年の実測値。\n",
      "白く薄れた領域は観測の95%%を含む最高密度領域（HDR）の外＝外挿領域であり、この範囲の推定値は解釈しないこと。",
      "両変数は正に相関しており（r = %+.3f）、観測は対角線上に集中する。\n",
      "このため両変数が逆方向に極端な組み合わせ（例：保健師が多く橋渡し型SCが乏しい）には該当地域がほとんど存在しない。",
      "行政保健師の標準化スコアは実測下限が −1.36 であり、それ未満は描画していない。\n",
      "本図は対数線形モデルの3係数（保健師・橋渡し型SC・両者の交互作用）から",
      "解析的に定まる曲面であり、図3の単純傾斜と同一の推定に基づく。"),
    font   = "Yu Gothic"),
  en = list(
    title  = "Figure 4  Joint association of public health nurse staffing and bridging social capital (rate ratios with a common reference)",
    x      = "Public health nurses (standardised score z)",
    y      = "Bridging social capital (standardised score z)",
    pa     = "Posterior median rate ratio",
    pb     = "Classification by 95% credible interval",
    fill_a = "Rate ratio\n(reference = both at mean)",
    lv     = c(protective    = "95% CrI entirely below 1",
               indeterminate = "95% CrI includes 1",
               harmful       = "95% CrI entirely above 1"),
    note   = paste0(
      "Reference is the national mean of both variables (z = 0; open circle). Contours are drawn every 0.05 rate-ratio units; the bold contour marks a rate ratio of 1. ",
      "Black points are the 2010 region-years (335 areas \u00d7 6 years).\n",
      "The whitened area lies outside the 95%% highest-density region of the observed data and represents extrapolation; estimates there should not be interpreted. ",
      "The two variables are positively correlated (r = %+.3f), so observations concentrate along the diagonal.\n",
      "Combinations in which the two variables diverge (e.g. abundant nurses with scarce bridging social capital) are therefore largely unobserved. ",
      "The standardised nurse score has an observed lower bound of \u22121.36; values below this are not plotted.\n",
      "The surface is determined analytically by three coefficients (nurses, bridging social capital, and their interaction) ",
      "and rests on the same estimation as Figure 3."),
    font   = "sans")
)

COL_LOW  <- "#2166AC"   # 保護的
COL_MID  <- "#F7F7F7"
COL_HIGH <- "#B2182B"   # リスク方向
COL_CAT  <- c(protective = "#4393C3", indeterminate = "#E8E8E8", harmful = "#D6604D")

# 外挿領域（HDR外）をハッチで覆うための多角形データ
outside <- grid[!grid$支持域内, c("ph_z", "br_z")]

plot_fig4 <- function(lang) {
  L <- LABELS[[lang]]
  rr_lim <- max(abs(log(range(grid$RR))))

  base_layers <- function(p) {
    p +
      # 観測支持域（HDR）の外を白く覆う＝外挿領域
      geom_tile(data = outside, aes(x = ph_z, y = br_z),
                width = GRID_STEP, height = GRID_STEP,
                fill = "white", alpha = 0.55, inherit.aes = FALSE) +
      # 実測 2,010 地域年
      geom_point(data = data.frame(x = x_obs, y = z_obs), aes(x = x, y = y),
                 inherit.aes = FALSE, size = 0.35, alpha = 0.22, color = "#111111") +
      # 参照点（1点だけ描く。data を明示しないと格子点数だけ重ね描きされる）
      geom_point(data = data.frame(x = REF_PH, y = REF_BR), aes(x = x, y = y),
                 inherit.aes = FALSE,
                 shape = 21, size = 3.0, fill = "white", color = "black", stroke = 1.2) +
      scale_x_continuous(labels = mdnum) +
      scale_y_continuous(labels = mdnum) +
      coord_fixed(xlim = GRID_PH, ylim = GRID_BR, expand = FALSE) +
      theme_minimal(base_family = L$font, base_size = FS) +
      # 【LANWPC体裁】作画内にタイトルは置かない（"Do not use titles in the graph
      #   or artwork"）。パネル記号は小文字（"Use lowercase font (a, b, c...)"）。
      theme(panel.grid = element_blank(),
            plot.tag   = element_text(size = FS, face = "bold", family = L$font),
            axis.text  = element_text(size = FS, family = L$font),
            axis.title = element_text(size = FS, family = L$font),
            # panel.grid を消しているため、両パネルに目盛線を出して水準を読めるようにする
            axis.ticks        = element_line(color = "#666666", linewidth = 0.3),
            axis.ticks.length = grid::unit(2.5, "pt"),
            legend.position = "right",
            legend.title = element_text(size = FS, family = L$font),
            legend.text  = element_text(size = FS, family = L$font))
  }

  pA <- ggplot(grid, aes(x = ph_z, y = br_z)) +
    geom_raster(aes(fill = log(RR)), interpolate = TRUE)
  pA <- base_layers(pA) +
    geom_contour(aes(z = RR), breaks = seq(0.5, 2.0, by = 0.05),
                 color = "#555555", linewidth = 0.22) +
    geom_contour(aes(z = RR), breaks = 1, color = "black", linewidth = 0.8) +
    scale_fill_gradient2(low = COL_LOW, mid = COL_MID, high = COL_HIGH,
                         midpoint = 0, limits = c(-rr_lim, rr_lim),
                         breaks = log(c(0.7, 0.85, 1, 1.2, 1.4)),
                         labels = md(c("0.70", "0.85", "1.00", "1.20", "1.40")),
                         name = L$fill_a) +
    labs(tag = "a", x = L$x, y = L$y)

  # グローバルの grid を書き換えないよう、明示的に別オブジェクトを作る
  gcat <- grid
  gcat$判定f <- factor(gcat$判定, levels = c("protective", "indeterminate", "harmful"))
  pB <- ggplot(gcat, aes(x = ph_z, y = br_z)) +
    geom_raster(aes(fill = 判定f))
  pB <- base_layers(pB) +
    scale_fill_manual(values = COL_CAT, labels = L$lv, name = NULL,
                      drop = FALSE) +
    # 縦軸をパネルBの左端に配置する。
    # 従来は軸目盛を消してパネルAと共有させていたが、2パネルの間にAの凡例が入るため
    # Bの縦位置を読むのにAまで視線を戻す必要があった。Bだけで水準が読めるようにする。
    # 位置は ggplot2 の既定（左）。base_layers 側で目盛線を出しているので追加指定は不要。
    labs(tag = "b", x = L$x, y = L$y) +
    theme(axis.title.y = element_text(size = FS, family = L$font),
          axis.text.y  = element_text(size = FS, family = L$font))

  # 【LANWPC体裁】タイトル・脚注は作画に焼き込まず、本文の figure legend に置く
  #   （"Titles should appear at the beginning of the figure legend"）。
  combined <- (pA | pB) +
    plot_annotation(theme = theme(plot.margin = margin(5.5, 5.5, 5.5, 5.5)))
  combined
}

# 本文へ貼る figure legend（タイトル + パネル説明 + 脚注）をテキストに書き出す。
write_legend4 <- function(lang) {
  L    <- LABELS[[lang]]
  txt  <- paste0(md(L$title), "\n\n",
                 "(a) ", md(L$pa), "  (b) ", md(L$pb), "\n",
                 md(gsub("\n", " ", sprintf(L$note, R_XZ))), "\n")
  fp   <- file.path(OUT_FIG, sprintf("Fig4_legend_%s.txt", lang))
  con  <- file(fp, open = "wt", encoding = "UTF-8"); writeLines(txt, con); close(con)
  cat(sprintf("  Fig4_legend_%s.txt 保存完了\n", lang))
}

# 【LANWPC体裁】刷り上がり幅に合わせる（"width 107 mm" が最小。2パネル図は
#   全幅 223mm = 8.78 inch を想定）。タイトル・脚注を外したぶん高さを詰めている。
FIG4_W <- 8.78
FIG4_H <- 4.60


# ---- 11. 保存 ---------------------------------------------------------------
# PDF（cairo_pdf）がベクター形式で
#   投稿用。PNGはベクターデータを持たないためLancetは正式受理せず、プレビュー用途に限る。
if (SAVE_FIG) {
  for (lang in c("ja", "en")) {
    p <- plot_fig4(lang)
    write_legend4(lang)
    ggsave(file.path(OUT_FIG, sprintf("Fig4_%s.pdf", lang)), p,
           width = FIG4_W, height = FIG4_H, device = grDevices::cairo_pdf)
    ggsave(file.path(OUT_FIG, sprintf("Fig4_%s.png", lang)), p,
           width = FIG4_W, height = FIG4_H, dpi = 400)  # プレビュー専用
    cat(sprintf("  Fig4_%s.pdf / .png 保存完了\n", lang))
  }
} else {
  cat("\n  [SAVE_FIG = FALSE] 図は保存していません。\n")
  # print(plot_fig4("ja"))
}

if (SAVE_CSV) {
  out_grid <- grid
  out_grid$model_id <- MODEL_ID
  out_grid <- out_grid[, c("model_id", "ph_z", "br_z", "RR", "RR_lo", "RR_hi",
                           "P_保護", "判定", "支持域内")]
  names(out_grid)[names(out_grid) == "ph_z"] <- "行政保健師_z"
  names(out_grid)[names(out_grid) == "br_z"] <- "橋渡し型SC_z"
  out_grid$RR     <- round(out_grid$RR, 4)
  out_grid$RR_lo  <- round(out_grid$RR_lo, 4)
  out_grid$RR_hi  <- round(out_grid$RR_hi, 4)
  out_grid$P_保護 <- round(out_grid$P_保護, 4)

  save_csv_bom(out_grid, file.path(OUT_CSV,
    sprintf("21_同時効果グリッド_連続_%s.csv", OUTCOME)))
  save_csv_bom(tbl, file.path(OUT_CSV,
    sprintf("22_同時効果グリッド_5x5表_%s.csv", OUTCOME)))
  save_csv_bom(diag_tbl, file.path(OUT_CSV,
    sprintf("23_観測支持域診断_%s.csv", OUTCOME)))
} else {
  cat("\n  [SAVE_CSV = FALSE] CSVは保存していません。\n")
}


# ---- 12. 解釈上の注意 -------------------------------------------------------
banner("解釈上の注意")
cat("  1. 本図は Knol & VanderWeele (2012) 推奨①「単一の共通参照群」に対応する。\n")
cat("     図3（単純傾斜）が答える『傾き』とは別に、『どの組み合わせが最もリスクが\n")
cat("     高いか』という水準の順序を示すのが本図の役割である。\n")
cat("  2. 曲面は3係数から解析的に定まる鞍型曲面であり、統計的な新情報はない。\n")
cat("     追加される実質的な情報は観測支持域（HDR）の可視化のみ。\n")
cat("  2-1. ★ 観測支持域に関する重要点:\n")
cat("       行政保健師_z と橋渡し型SC_z は r = +0.48 と正に相関しており、\n")
cat("       観測は対角線上に集中する。表の四隅（両変数が逆方向に極端）は\n")
cat("       該当地域年が0であり、そこに現れる大きな率比（1.2〜1.3）は外挿である。\n")
cat("       また行政保健師_z は実測下限が -1.36（右に強く歪む分布）であるため、\n")
cat("       保健師_z = -2 は「観測がない」のではなく「変数の定義域外」である。\n")
cat("       解釈してよいのは STEP 6 の判定で観測支持域内とされたセルに限る。\n")
cat("  3. KVdW推奨③は加法・乗法の両スケールでの交互作用提示を求めているが、\n")
cat("     Poisson-BYM2 は乗法スケールのみである。加法スケール（RERI相当）の\n")
cat("     扱いは本解析の範囲外とする。\n")
cat("  4. 生態学的デザインであり、これらは地域単位の関連であって個人レベルの\n")
cat("     因果効果ではない。\n")

cat("\n完了。\n")
