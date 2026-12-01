# Isolated setup. No fallback to previous analysis/output directories.
stopifnot(nzchar(Sys.getenv("A30_PROJ_DIR")), nzchar(Sys.getenv("RQ12_GEOJSON")))
A30_SCRIPT_DIR <- if (exists("A30_SETUP_PATH", envir=globalenv())) {
  dirname(normalizePath(get("A30_SETUP_PATH", envir=globalenv()), winslash="/", mustWork=TRUE))
} else {
  a <- grep("^--file=", commandArgs(FALSE), value=TRUE)
  if (length(a) != 1L) stop("Use the isolated 00_run.R launcher")
  dirname(normalizePath(sub("^--file=", "", a), winslash="/", mustWork=TRUE))
}
LIB_DIR <- file.path(A30_SCRIPT_DIR, "_lib")
for (.f in c("00_setup.R", "01_graph.R", "02_data.R", "03_fit.R", "04_extract.R", "05_registry.R", "06_report.R")) {
  source(file.path(LIB_DIR, .f), encoding="UTF-8", local=FALSE)
}
A30_DATA_DIR <- file.path(A30_DIR, "01_data")
if (!exists("ONLY_IDS")) ONLY_IDS <- c("C4", "C4i")
if (!exists("SKIP_IDS")) SKIP_IDS <- NULL
require_file(DATA_PATH, "Run isolated preflight first")
# ---- 4. offset指紋（キャッシュ誤用の防止）-----------------------------------
# 【なぜ必要か】
#   _lib/03_fit.R のキャッシュは「モデルID」だけで判定するため、
#   offset の定義が変わっても同名RDSがあれば黙って再利用してしまう。
#   CACHE_DIR を分けているので通常は事故らないが、
#   ・別の分母定義のRDSを手でコピーした
#   ・A30パネルを作り直した（データ修正・秘匿値の扱い変更など）
#   といった場合に古い推定結果が静かに混入する余地が残る。
#   そこでRDSに offset の md5 を刻み、不一致なら自動で再推定する。
#
# md5 は base R の tools::md5sum で計算する（digest パッケージに依存しない）。
compute_offset_md5 <- function(offset_vec) {
  tf <- tempfile(fileext = ".txt")
  on.exit(unlink(tf), add = TRUE)
  # 桁落ちで指紋がぶれないよう固定桁で書き出す
  writeLines(sprintf("%.12e", as.numeric(offset_vec)), tf, useBytes = TRUE)
  unname(tools::md5sum(tf))
}

# --- 指紋はRDS本体ではなくサイドカーファイルに置く ---------------------------
# RDS は1本13MB前後あり、指紋を確認するためだけに readRDS すると
# 12モデルで160MB超を読むことになって起動が重い。
# 同名の .meta（数十バイト）に指紋と経過秒を書き、そちらだけを読む。
meta_path <- function(outcome, id) {
  file.path(CACHE_DIR, sprintf("%s_%s.meta", outcome, id))
}

read_meta <- function(outcome, id) {
  p <- meta_path(outcome, id)
  if (!file.exists(p)) return(NULL)
  kv <- tryCatch(readLines(p, warn = FALSE), error = function(e) NULL)
  if (is.null(kv) || length(kv) == 0) return(NULL)
  parts <- strsplit(kv, "=", fixed = TRUE)
  vals <- vapply(parts, function(x) if (length(x) >= 2) paste(x[-1], collapse = "=") else NA_character_,
                 character(1))
  names(vals) <- vapply(parts, function(x) x[1], character(1))
  as.list(vals)
}

write_meta <- function(outcome, id, offset_md5, elapsed_sec, waic = NA_real_) {
  writeLines(c(
    sprintf("offset_md5=%s", offset_md5),
    sprintf("offset_kind=%s", "A30"),
    sprintf("elapsed_sec=%s", format(elapsed_sec)),
    sprintf("waic=%s", format(waic)),
    sprintf("data_path=%s", DATA_PATH),
    sprintf("saved_at=%s", format(Sys.time(), "%Y-%m-%d %H:%M:%S"))
  ), meta_path(outcome, id))
}

# キャッシュの状態を「RDSを読まずに」判定する
cache_status <- function(outcome, id, offset_md5) {
  cp <- file.path(CACHE_DIR, sprintf("%s_%s.rds", outcome, id))
  if (!file.exists(cp)) return(list(state = "未推定", elapsed = NA_real_))
  mt <- read_meta(outcome, id)
  if (is.null(mt) || is.null(mt$offset_md5)) {
    return(list(state = "指紋なし(要再推定)", elapsed = NA_real_))
  }
  if (!identical(mt$offset_md5, offset_md5)) {
    return(list(state = "offset不一致(要再推定)", elapsed = NA_real_))
  }
  list(state = "完了", elapsed = suppressWarnings(as.numeric(mt$elapsed_sec)))
}

# ---- 5. 進捗マニフェスト -----------------------------------------------------
progress_path <- function(outcome) {
  file.path(OUT_DIR, sprintf("_progress_%s.csv", outcome))
}

progress_append <- function(outcome, id, status, waic = NA_real_,
                            elapsed_sec = NA_real_, note = "") {
  p <- progress_path(outcome)
  row <- data.frame(
    timestamp   = format(Sys.time(), "%Y-%m-%d %H:%M:%S"),
    outcome     = outcome,
    id          = id,
    status      = status,           # done / cached / failed
    WAIC        = waic,
    elapsed_sec = elapsed_sec,
    note        = note,
    stringsAsFactors = FALSE
  )
  write.table(row, p, sep = ",", row.names = FALSE,
              col.names = !file.exists(p), append = file.exists(p),
              fileEncoding = "UTF-8")
  invisible(row)
}

# ---- 6. 再開サマリ -----------------------------------------------------------
# 起動時に「どこまで終わっているか」「あと何分か」を表示する。
print_resume_summary <- function(registry, outcome, offset_md5) {
  ids <- names(registry)
  cs  <- lapply(ids, function(id) cache_status(outcome, id, offset_md5))
  st  <- vapply(cs, function(x) x$state,   character(1))
  el  <- vapply(cs, function(x) x$elapsed, numeric(1))

  banner(sprintf("再開サマリ（%s）", outcome))
  print(data.frame(id = ids, 状態 = unname(st),
                   前回秒 = round(unname(el), 1), row.names = NULL),
        row.names = FALSE)

  n_done <- sum(st == "完了")
  n_todo <- length(ids) - n_done
  # 済みモデルの中央値を1モデルあたりの見込み時間とする。無ければ既定300秒。
  per <- suppressWarnings(median(el[st == "完了"], na.rm = TRUE))
  if (!is.finite(per) || per <= 0) per <- 300
  cat(sprintf("\n  完了 %d / %d  ・  残り %d モデル  ・  推定残り時間 約 %.0f 分\n",
              n_done, length(ids), n_todo, n_todo * per / 60))
  if (isTRUE(FORCE_REFIT)) {
    cat("  ★ FORCE_REFIT = TRUE のため、キャッシュを無視して全モデルを再推定します。\n")
  }

  # ディスク空き容量の目安（1モデルあたり約13MB）
  cat(sprintf("  必要ディスク見込み: 約 %.0f MB（RDS 約13MB × %dモデル）\n",
              n_todo * 13, n_todo))
  invisible(st)
}

# ---- 7. offset指紋ガード付きのレジストリ一括推定 -----------------------------
# _lib/03_fit.R の fit_model() をそのまま呼ぶ（推定ロジックは複製しない）。
# 指紋が合わないキャッシュは「退避リネーム」してから呼ぶことで、
# _lib 側の file.exists() が FALSE を返し、自然に再推定される。
fit_registry_a30 <- function(registry, panel, g) {
  outcome    <- panel$outcome
  offset_md5 <- compute_offset_md5(panel$df$offset)
  assign("A30_OFFSET_MD5", offset_md5, envir = globalenv())
  cat(sprintf("\noffset指紋(md5): %s\n", offset_md5))

  ids <- names(registry)
  if (!is.null(ONLY_IDS)) {
    unknown <- setdiff(ONLY_IDS, ids)
    if (length(unknown) > 0) {
      stop(sprintf("ONLY_IDS に未知のID: %s（有効: %s）",
                   paste(unknown, collapse = ", "), paste(ids, collapse = ", ")),
           call. = FALSE)
    }
    ids <- intersect(ids, ONLY_IDS)
    cat(sprintf("  ONLY_IDS 指定: %s\n", paste(ids, collapse = ", ")))
  }
  if (!is.null(SKIP_IDS)) {
    ids <- setdiff(ids, SKIP_IDS)
    cat(sprintf("  SKIP_IDS 指定: %s\n", paste(SKIP_IDS, collapse = ", ")))
  }

  print_resume_summary(registry[ids], outcome, offset_md5)

  stamp <- format(Sys.time(), "%Y%m%d%H%M%S")
  results <- list()
  failed  <- character(0)
  n_all   <- length(ids)

  for (k in seq_along(ids)) {
    id <- ids[k]
    cat(sprintf("\n----- 進捗 %d / %d （%s）-----\n", k, n_all, id))

    cp <- file.path(CACHE_DIR, sprintf("%s_%s.rds", outcome, id))

    # --- 指紋チェック：不一致なら退避して再推定させる ---------------------
    # RDS本体は読まず .meta（数十バイト）だけを見るので一瞬で終わる。
    # 退避リネームすると _lib/03_fit.R の file.exists() が FALSE になり、
    # 自然に再推定へ回る（_lib を書き換えずにガードを掛けている）。
    if (!isTRUE(FORCE_REFIT)) {
      cs <- cache_status(outcome, id, offset_md5)
      if (!cs$state %in% c("未推定", "完了")) {
        bak <- sub("\\.rds$", sprintf("_stale_%s.rds", stamp), cp)
        ok <- file.rename(cp, bak)
        cat(sprintf("  [キャッシュ退避] %s（理由: %s）→ %s\n",
                    basename(cp), cs$state, basename(bak)))
        if (!ok) {
          stop(sprintf("キャッシュの退避に失敗しました: %s\n  手動で削除してから再実行してください。",
                       cp), call. = FALSE)
        }
        if (file.exists(meta_path(outcome, id))) unlink(meta_path(outcome, id))
      }
    }

    res <- fit_model(registry[[id]], panel$df, g, panel$A_constr, panel$e_constr)

    if (is.null(res$fit)) {
      failed <- c(failed, id)
      progress_append(outcome, id, "failed", NA_real_, res$elapsed_sec,
                      note = if (is.null(res$error)) "" else substr(res$error, 1, 200))
      cat(sprintf("  [記録] %s は失敗として _progress に記録しました。処理は継続します。\n", id))
      next
    }

    results[[id]] <- res
    w <- tryCatch(get_waic(res$fit), error = function(e) NA_real_)

    # 新規推定時のみ .meta を書く（キャッシュ再利用時は既に正しい .meta がある）
    if (!isTRUE(res$cached)) {
      write_meta(outcome, id, offset_md5, res$elapsed_sec, w)
    }
    progress_append(outcome, id, if (isTRUE(res$cached)) "cached" else "done",
                    w, res$elapsed_sec)
  }

  if (length(failed) > 0) {
    cat(sprintf("\n★ 推定に失敗したモデル: %s\n", paste(failed, collapse = ", ")))
    cat("   INLA_VERBOSE <- TRUE、ONLY_IDS <- c(\"失敗ID\") で個別に再実行できます。\n")
  }
  attr(results, "failed") <- failed
  attr(results, "ids")    <- ids
  results
}

cat("\n_setup_A30.R の読み込みが完了しました。\n")
