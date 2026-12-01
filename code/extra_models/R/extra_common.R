# =============================================================================
# extra_common.R : E1追加モデル（臨床除外・未調整）の共通関数
# =============================================================================
# 00_run_extra.R と R/ 以下の子スクリプトから source する。推定（INLA）はここでは行わない。
# =============================================================================

# Repository version (2026-11-30): this folder is code/extra_models; the main-analysis kit is ../main_analysis.
# 2026-11-10: 尿蛋白2+以上の主分析一式の主分析を参照する版。
EXTRA_KIT_NAME <- "main_analysis"
EXTRA_URINE_VAR <- "尿蛋白_2plus_pct_z"
EXTRA_URINE_RAW <- "urine_protein_ge2plus_rate_pct"
EXTRA_DATASET  <- "02_one_agefloor"
EXTRA_REF_MODELS <- c("C4", "C4i")

ex_assert <- function(ok, msg) {
  if (!isTRUE(ok)) stop(msg, call. = FALSE)
  invisible(TRUE)
}

# このフォルダ（00_run_extra.R がある場所）から E1 キットの main_analysis を求める
ex_kit_root <- function(here) {
  p <- file.path(here, "..", EXTRA_KIT_NAME)
  ex_assert(dir.exists(p), paste0("Main-analysis kit not found: ", p,
                                  "\n  Keep this folder as code/extra_models next to code/main_analysis."))
  normalizePath(p, winslash = "/", mustWork = TRUE)
}

# 参照する実行（E1 キットの主分析 C4/C4i）を選ぶ。
#   ref_arg が空なら、runs/ の中で「主分析が完了・検査済み」かつ実行中でない最新のものを使う。
#   既定（自動選択）では STATUS が COMPLETED の実行だけを使う。図表の一部が失敗した実行
#   （CORE RESULTS COMPLETE; SOME AUXILIARY STEPS FAILED）は --ref で明示したときだけ使える。
ex_ref_ok <- function(run, allow_core = FALSE) {
  st <- file.path(run, "STATUS.txt")
  if (!file.exists(st)) return(FALSE)
  s <- readLines(st, warn = FALSE)[1]
  done <- grepl("^COMPLETED", s) || (allow_core && grepl("^CORE RESULTS COMPLETE", s))
  done && file.exists(file.path(run, EXTRA_DATASET, "DONE_01.txt")) &&
    file.exists(file.path(run, paste0("fitcheck_", EXTRA_DATASET, ".csv")))
}
ex_choose_ref <- function(kit, ref_arg = "") {
  runs_dir <- file.path(kit, "runs")
  if (nzchar(ref_arg)) {
    run <- if (dir.exists(ref_arg)) ref_arg else file.path(runs_dir, ref_arg)
    ex_assert(dir.exists(run), paste("--ref の実行フォルダが見つかりません:", ref_arg))
    run <- normalizePath(run, winslash = "/", mustWork = TRUE)
    ex_assert(ex_ref_ok(run, allow_core = TRUE), paste0("--ref の実行は主分析が完了していないか、まだ実行中です（STATUS.txt を確認）: ", run))
    return(run)
  }
  ex_assert(dir.exists(runs_dir), paste("E1 キットに runs/ がありません。先に E1 キットの主分析を実行してください:", runs_dir))
  cand <- sort(list.dirs(runs_dir, recursive = FALSE), decreasing = TRUE)
  for (r in cand) if (ex_ref_ok(r)) return(normalizePath(r, winslash = "/", mustWork = TRUE))
  running <- Filter(function(r) file.exists(file.path(r, "STATUS.txt")) &&
                      grepl("RUNNING", readLines(file.path(r, "STATUS.txt"), warn = FALSE)[1]), cand)
  core <- Filter(function(r) ex_ref_ok(r, allow_core = TRUE), cand)
  ex_assert(FALSE, paste0("E1 キットに、STATUS が COMPLETED の実行がありません。",
                          if (length(core)) paste0("\n  主分析だけ完了している実行: ", basename(core[1]),
                                                    "（使う場合は --ref=", basename(core[1]), " を指定）") else "",
                          if (length(running)) paste0("\n  実行中: ", basename(running[1]),
                                                       "（終わってから実行してください）") else ""))
}

# 実行時に記録されたマニフェストのパス（別PC・別フォルダでも可）を、いまの E1 キットの場所に読み替える
ex_rebase <- function(paths, kit_pkg_root) {
  # Repository version: the recorded absolute paths are rebased on the repository root (the part from
  # code/main_analysis/ or data/<final_input|panel_inputs|geo>/ onwards is kept).
  p <- gsub("\\\\", "/", paths)
  i <- regexpr("(code/main_analysis/|data/(final_input|panel_inputs|geo)/)", p)
  ex_assert(all(i > 0), paste("マニフェストのパスを読み替えられません:", paste(head(p[i <= 0], 3), collapse = "; ")))
  file.path(kit_pkg_root, substring(p, i))
}

# マニフェスト（path, bytes, md5）を読み替えて、いまのファイルの md5 と一致するか確かめる
#   推定に関わるファイル（データ、engine/_lib、_setup_A30.R、_registry_C.R、R/common.R、config.R、
#   参照実行の検査済み入力）が変わっていたら止める。図表用スクリプトなど推定に関わらないファイルの変更は
#   止めずに m$changed として返す（engine 全体の整合は rq_verify_engine が engine_changes.json で別に確認する）。
EXTRA_CRITICAL <- paste0("(^|/)(data/|code/main_analysis/engine/_lib/|code/main_analysis/engine/_setup_A30\\.R$|",
                         "code/main_analysis/engine/_registry_C\\.R$|code/main_analysis/R/common\\.R$|",
                         "code/main_analysis/config\\.R$|code/main_analysis/runs/)")
ex_verify_manifest_file <- function(manifest_csv, kit_pkg_root, label) {
  m <- read.csv(manifest_csv, fileEncoding = "UTF-8-BOM", check.names = FALSE, stringsAsFactors = FALSE)
  ex_assert(all(c("path", "md5") %in% names(m)) && nrow(m) > 0, paste("マニフェストが読めません:", manifest_csv))
  m$local <- ex_rebase(m$path, kit_pkg_root)
  miss <- m$local[!file.exists(m$local)]
  ex_assert(!length(miss), paste0(label, ": ファイルがありません: ", paste(head(miss, 3), collapse = "; ")))
  now <- unname(tools::md5sum(m$local))
  m$changed <- is.na(now) | now != m$md5
  rel <- substring(m$local, nchar(kit_pkg_root) + 2L)
  m$critical <- grepl(EXTRA_CRITICAL, rel)
  bad <- m$local[m$changed & m$critical]
  ex_assert(!length(bad), paste0(label, ": 参照実行のあとで、推定に関わるファイルの内容が変わっています: ",
                                 paste(head(bad, 3), collapse = "; ")))
  m
}

# モデルの定義（ID・群・説明）。共変量はエンジンの定義から子スクリプトで組み立てる。
EXTRA_MODEL_INFO <- data.frame(
  id = c("C4", "C4i", "C4nu", "C4inu", "C4nc", "C4inc"),
  group = c("参照", "参照", "臨床除外", "臨床除外", "臨床除外", "臨床除外"),
  label = c("C4（主分析の再推定）", "C4i（主分析の再推定）",
            "C4 − 尿蛋白2+以上割合", "C4i − 尿蛋白2+以上割合",
            "C4 − 臨床5指標", "C4i − 臨床5指標"),
  stringsAsFactors = FALSE)

# RR (95%CrI) の文字列。* は95%CrIが1を含まない（対数スケールの区間端から判定）
ex_cell <- function(mean, q025, q975) {
  ifelse(is.na(mean), "—",
         sprintf("%.3f (%.3f–%.3f)%s", exp(mean), exp(q025), exp(q975),
                 ifelse(q025 > 0 | q975 < 0, "*", "")))
}

ex_read <- function(path) {
  ex_assert(file.exists(path), paste("入力がありません:", path))
  read.csv(path, fileEncoding = "UTF-8-BOM", check.names = FALSE, stringsAsFactors = FALSE)
}
ex_write <- function(x, path) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  write.csv(x, path, row.names = FALSE, fileEncoding = "UTF-8", na = "")
}
# Markdown を UTF-8（BOM付き）で書く（Windows のロケールに依存しない）
ex_write_text <- function(lines, path) {
  con <- file(path, open = "wb")
  on.exit(close(con))
  writeBin(as.raw(c(0xEF, 0xBB, 0xBF)), con)
  writeBin(charToRaw(enc2utf8(paste(lines, collapse = "\n"))), con)
}
