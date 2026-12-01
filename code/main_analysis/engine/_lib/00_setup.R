# =============================================================================
# 00_setup.R : パス定義・パッケージ読み込み・共通定数・共通ユーティリティ
# =============================================================================
# 【役割】
#   <WORKDIR> の R-INLA / BYM2 分析群で共通に使う
#   「パス・パッケージ・事前分布・保存ユーティリティ」を1か所に集約する。
#
#   従来は Step8b / Step8c / Step9b / 病床機能 など各スクリプトが同じ
#   BASE_DIR・PC_PREC・PC_BYM2・save_csv_excel を個別にコピーして持っていた。
#   本ファイルはそれらを逐語的に引き継いだ共通定義であり、
#   数値（事前分布パラメータ・INLA設定）は既存スクリプトから一切変更していない。
#
# 【読み込み順】
#   00_setup.R → 01_graph.R → 02_data.R → 03_fit.R → 04_extract.R
#   → 05_registry.R → 06_report.R
#   （run_*.R が上記の順に source する）
# =============================================================================

suppressMessages({ library(INLA); library(sf); library(spdep); library(dplyr) })
inla.setOption(inla.mode = "compact")
inla.setOption(smtp = "taucs")
inla.setOption(num.threads = "1:1")

# Strict isolated paths: resolve before creating any output directory.
BASE_DIR <- normalizePath(Sys.getenv("SIP_BASE_DIR"), winslash="/", mustWork=TRUE)
A30_DIR <- normalizePath(Sys.getenv("A30_PROJ_DIR"), winslash="/", mustWork=TRUE)
stopifnot(nzchar(Sys.getenv("SIP_BASE_DIR")), nzchar(Sys.getenv("A30_PROJ_DIR")))
RQ2_DIR <- file.path(BASE_DIR, "RQ2")
NEW_DIR <- A30_DIR
DATA_PATH <- file.path(A30_DIR, "01_data", "spatiotemporal_bym2_data_6時点_A30.csv")
RAW_PANEL_PATH <- file.path(A30_DIR, "01_data", "medical_access_raw_panel_6時点.csv")
BED_PANEL_PATH <- file.path(A30_DIR, "01_data", "bed_function_panel_6時点.csv")
HBA1C_4CAT <- file.path(A30_DIR, "01_data", "HbA1c_8.0以上_割合_6時点.csv")
GEOJSON_PATH <- normalizePath(Sys.getenv("RQ12_GEOJSON"), winslash="/", mustWork=TRUE)
MASTER_PATH <- "UNUSED_EGFR_ONLY"
SSR80_PATH <- "UNUSED_EGFR_ONLY"
OUT_DIR <- file.path(A30_DIR, "03_outputs")
CACHE_DIR <- file.path(OUT_DIR, "_cache")
dir.create(OUT_DIR, recursive=TRUE, showWarnings=FALSE)
dir.create(CACHE_DIR, recursive=TRUE, showWarnings=FALSE)

# ---- 4. 分析期間 -------------------------------------------------------------
YEARS   <- 2018:2023
YEAR_JP <- c("H30", "R1", "R2", "R3", "R4", "R5")   # 2018〜2023 に対応

# ---- 5. 事前分布・INLA設定（既存スクリプトから逐語的に流用）------------------
PC_PREC <- list(prec = list(prior = "pc.prec", param = c(1, 0.01)))
PC_BYM2 <- list(prec = list(prior = "pc.prec", param = c(1, 0.01)),
                phi  = list(prior = "pc",      param = c(0.5, 0.5)))
CTRL_INLA <- list(strategy = "adaptive", int.strategy = "eb")

# ---- 6. 実行制御フラグ -------------------------------------------------------
# FORCE_REFIT: TRUE ならキャッシュ（RDS）を無視して必ず再推定する。
#   run_*.R の冒頭で FORCE_REFIT <- TRUE と書けば上書きできるよう、
#   既に定義済みの場合は上書きしない。
if (!exists("FORCE_REFIT")) FORCE_REFIT <- FALSE
# INLA_VERBOSE: TRUE なら inla() の詳細ログを出す（既存スクリプトは TRUE だったが、
#   本ランナーは多数モデルを連続実行するため既定を FALSE にしている。推定結果には影響しない）。
if (!exists("INLA_VERBOSE")) INLA_VERBOSE <- FALSE

# COMPUTE_DIC: control.compute に dic=TRUE を渡すかどうか。
#   
#   inla.mode = "compact"（本プロジェクトの設定）では DIC の計算が失敗し、
#     inla.core.safe(...) でエラー: The inla result collection failed.
#   となることがある。既存の Step8b / Step9b / 病床機能スクリプトはいずれも
#   control.compute = list(waic = TRUE) のみで DIC を計算していなかった。
#   モデル比較は WAIC で行うため実務上の支障はない。
#   どうしても DIC が必要な場合のみ COMPUTE_DIC <- TRUE を設定する
#   （その際は inla.setOption(inla.mode = "classic") との併用を検討すること）。
if (!exists("COMPUTE_DIC")) COMPUTE_DIC <- FALSE

# -----------------------------------------------------------------------------
# INLA 作業ディレクトリ（非ASCIIパス対策）
# -----------------------------------------------------------------------------
# 
#   症状: inla() が「The inla result collection failed.」で必ず失敗する。
#         切片のみの最小モデル（y ~ 1）でも失敗するため、モデルやデータではなく
#         実行環境の問題だった。
#
#   原因: 本プロジェクトのパスは
#           <PROJECT_ROOT>\...
#         と日本語・空白を含む。INLA は R から C の実行ファイル inla.exe を
#         呼び出す構造で、その際に**カレントディレクトリが文字化けして渡る**。
#         verbose=TRUE のときは C 側の出力が直接コンソールへ流れるため影響が
#         出ないが、verbose=FALSE のときは出力をファイル経由で回収するため、
#         文字化けしたパスが原因で結果の回収に失敗していた。
#         （実際 verbose=TRUE では同じモデルが正常に推定できることを確認済み。
#           C側のログに cwd[<同期クラウドフォルダ>\...] と出ていた）
#
#   対策: inla() を呼ぶ直前だけ、作業ディレクトリをASCIIのみのパスへ移し、
#         終了後に必ず元へ戻す（03_fit.R の with_ascii_wd() を参照）。
#         tempdir() は <TEMP>\... でASCIIのみなので
#         その配下を使う。
INLA_WORK_DIR <- file.path(tempdir(), "inla_work")
dir.create(INLA_WORK_DIR, showWarnings = FALSE, recursive = TRUE)
if (grepl("[^ -~]", INLA_WORK_DIR)) {
  warning(paste0(
    "INLA用の作業フォルダにも非ASCII文字が含まれています:\n  ", INLA_WORK_DIR,
    "\n  R起動前に環境変数 TMP / TEMP を C:\\Rtemp のようなASCIIパスに設定してください。"),
    call. = FALSE)
}

# 指定した expr を、ASCIIのみの作業ディレクトリ上で評価する。
# 例外が出ても on.exit で必ず元のディレクトリへ戻す。
with_ascii_wd <- function(expr) {
  old_wd <- getwd()
  on.exit(setwd(old_wd), add = TRUE)
  setwd(INLA_WORK_DIR)
  force(expr)
}
if (!exists("SAVE_OUTPUTS")) SAVE_OUTPUTS <- TRUE

# ---- 7. 共通ユーティリティ ---------------------------------------------------

# 入力ファイルの存在確認。無い場合は「何を先に実行すべきか」を示して停止する。
require_file <- function(path, hint) {
  if (!file.exists(path)) {
    stop(sprintf(paste0("\n[入力ファイルが見つかりません]\n",
                        "  パス : %s\n",
                        "  対処 : %s\n",
                        "  ※ BASE_DIR は '%s' です。別環境で実行する場合は\n",
                        "     環境変数 SIP_BASE_DIR で上書きしてください。\n"),
                 path, hint, BASE_DIR), call. = FALSE)
  }
  invisible(TRUE)
}

# ExcelでUTF-8として正しく開けるようBOM付きで保存する（既存スクリプトから流用）
save_csv_excel <- function(x, path, row.names = FALSE) {
  con <- file(path, open = "wb")
  writeBin(as.raw(c(0xEF, 0xBB, 0xBF)), con)
  close(con)
  write.table(x, file = path, sep = ",", row.names = row.names, col.names = TRUE,
              qmethod = "double", fileEncoding = "UTF-8", append = TRUE)
}

# Markdown等のテキストをUTF-8(BOM付き)で保存する。
# writeLines はロケール依存でMBCSが化けることがあるため、バイト列で直接書く。
save_text_utf8 <- function(lines, path) {
  con <- file(path, open = "wb")
  writeBin(as.raw(c(0xEF, 0xBB, 0xBF)), con)
  writeBin(charToRaw(enc2utf8(paste(lines, collapse = "\n"))), con)
  close(con)
}

# 見出し表示用
banner <- function(msg) {
  cat("\n")
  cat(strrep("=", 78), "\n", sep = "")
  cat(msg, "\n", sep = "")
  cat(strrep("=", 78), "\n", sep = "")
}

cat(sprintf("[00_setup] BASE_DIR = %s\n", BASE_DIR))
cat(sprintf("[00_setup] 出力先   = %s\n", OUT_DIR))
cat(sprintf("[00_setup] キャッシュ = %s (FORCE_REFIT=%s)\n", CACHE_DIR, FORCE_REFIT))
