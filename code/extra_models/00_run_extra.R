# =============================================================================
# 00_run_extra.R : E1 の追加モデルを1回で推定する
#   ・臨床指標を除いたモデル 4本（C4nu / C4inu / C4nc / C4inc）
#   ・未調整（単変量）モデル 16本（U00 共変量なし、U01〜U14 共変量1つ、UIX 橋渡し型SC＋行政保健師＋積）
#   ・参照として C4 / C4i を同じ実行の中で再推定（2本。E1キットの結果を再現できるかの確認用）
# 【2026-11-10 尿蛋白2+以上版】参照するキットは ../main_analysis（E1期待数＋尿蛋白2+以上）。以下の「E1キット」は code/main_analysis と読み替える。
# Repository version (2026-11-30): see README.md in this folder (English).
# 推定コード（engine/）・データは E1 解析キット（RQ1,2論文投稿用_eGFR/NDB_eGFR30_E1_agesma_kit_20261031）の
# ものを読み取り専用で使い、E1キットの主分析の実行（runs/<日時>）で検査済みの入力をそのまま使う。
# 書き込みはこのフォルダの runs/<日時>/ の中だけ。
#
# 実行（PowerShell）:  .\run_extra.ps1                 （推定・検査・比較表まで）
#                      .\run_extra.ps1 -CheckOnly       （推定せず検査だけ。1分程度）
#   または            Rscript --vanilla 00_run_extra.R [--check-only] [--ref=<E1キットの runs 下のフォルダ名>]
# =============================================================================
local({
  args <- commandArgs(trailingOnly = FALSE)
  f <- sub("^--file=", "", args[grepl("^--file=", args)])
  if (!length(f)) {
    frames <- lapply(sys.frames(), function(x) x$ofile)
    f <- Filter(function(x) is.character(x) && length(x) == 1L, frames)
    f <- if (length(f)) tail(f, 1)[[1]] else ""
  }
  if (!length(f) || !nzchar(f)) stop("Rscript --vanilla 00_run_extra.R で実行してください", call. = FALSE)
  here <- dirname(normalizePath(f, winslash = "/", mustWork = TRUE))
  source(file.path(here, "R", "extra_common.R"), encoding = "UTF-8")

  cli <- commandArgs(trailingOnly = TRUE)
  ok_args <- cli %in% c("--check-only", "--keep-cache") | grepl("^--ref=", cli)
  ex_assert(all(ok_args), paste("使えない引数:", paste(cli[!ok_args], collapse = " "),
                                "（使えるのは --check-only, --keep-cache, --ref=<フォルダ>）"))
  check_only <- "--check-only" %in% cli
  keep_cache <- "--keep-cache" %in% cli
  ref_arg <- sub("^--ref=", "", cli[grepl("^--ref=", cli)])
  ref_arg <- if (length(ref_arg)) ref_arg[1] else ""

  # ---- 1. E1 キットとその検査関数 ----------------------------------------------
  kit <- ex_kit_root(here)
  kit_pkg <- normalizePath(file.path(kit, "..", ".."), winslash = "/", mustWork = TRUE)
  source(file.path(kit, "R", "common.R"), encoding = "UTF-8")
  source(file.path(kit, "config.R"), encoding = "UTF-8")
  rq_env_guard()                 # 別の解析の環境変数が残っていないこと（code/main_analysis の config.R）
  ex_assert(identical(unname(RQ_CLINICAL_MAP[[sub("_z$", "", EXTRA_URINE_VAR)]]), EXTRA_URINE_RAW),
            "code/main_analysis の尿蛋白が2+以上になっていません")
  cfg <- rq_config(kit)
  pkgs <- c("INLA", "sf", "spdep", "dplyr")
  have <- vapply(pkgs, requireNamespace, logical(1), quietly = TRUE)
  ex_assert(all(have), paste("R パッケージがありません:", paste(pkgs[!have], collapse = ", ")))
  rq_verify_engine(kit)          # engine/ が engine_changes.json のハッシュどおり
  sel <- rq_datasets(cfg)        # E1 の解析データの SHA-256 が CSV一覧.csv どおり
  cat("E1 キット: ", kit, "\n", sep = "")

  # ---- 2. 参照する実行（E1 キットの主分析）と、その入力が変わっていないことの確認 ----
  ref <- ex_choose_ref(kit, ref_arg)
  rs_ref <- rq_read(file.path(ref, "run_settings.csv"))
  ex_assert("urine_column" %in% names(rs_ref) && identical(as.character(rs_ref$urine_column), EXTRA_URINE_RAW),
            paste("参照実行が尿蛋白2+以上の主分析ではありません:", ref))
  cat("参照する実行: ", ref, "\n  STATUS: ", readLines(file.path(ref, "STATUS.txt"), warn = FALSE)[1], "\n", sep = "")
  src_m <- ex_verify_manifest_file(file.path(ref, "source_manifest.csv"), kit_pkg, "E1キットのコード・データ")
  prep_m <- ex_verify_manifest_file(file.path(ref, "prepared_manifest.csv"), kit_pkg, "参照実行の検査済み入力")
  fc <- rq_read(file.path(ref, paste0("fitcheck_", EXTRA_DATASET, ".csv")))
  ex_assert(setequal(fc$model_id, EXTRA_REF_MODELS) && all(fc$mode_status == 0),
            "参照実行の推定検査（fitcheck）が C4/C4i の正常終了を示していません")
  ref_ds <- file.path(ref, EXTRA_DATASET)
  for (fn in c("01_全係数_ロング_eGFR30.csv", "00_モデル一覧_eGFR30.csv"))
    ex_assert(file.exists(file.path(ref_ds, "03_outputs", fn)), paste("参照実行に結果がありません:", fn))

  # ---- 3. この実行のフォルダを作り、検査済み入力を複写する ---------------------------
  batch <- rq_new_dir(file.path(here, if (check_only) "checks" else "runs"))
  status_path <- file.path(batch, "STATUS.txt")
  writeLines("PREPARING; NOT COMPLETE", status_path)
  success <- FALSE
  on.exit(if (!success) writeLines("FAILED; logs/ を確認。途中の出力は使わないこと", status_path), add = TRUE)
  dest <- file.path(batch, "fit")
  for (sub in c("01_data", "audit", "logs")) dir.create(file.path(dest, sub), recursive = TRUE)
  copy_rel <- c(file.path("01_data", c("spatiotemporal_bym2_data_6時点_A30.csv", "medical_access_raw_panel_6時点.csv",
                                         "bed_function_panel_6時点.csv", "HbA1c_8.0以上_割合_6時点.csv",
                                         "NDB統一補完_BYM2期待数付_入力保存.csv")),
                file.path("audit", c("model_ready_panel.csv", "preflight_objects.rds")))
  for (rel in copy_rel) {
    from <- file.path(ref_ds, rel)
    ex_assert(normalizePath(from, winslash = "/") %in% normalizePath(prep_m$local, winslash = "/"),
              paste("参照実行のマニフェストにない入力:", rel))
    rq_copy(from, file.path(dest, rel))
  }
  ref_out <- file.path(batch, "reference")
  dir.create(ref_out)
  for (fn in c("01_全係数_ロング_eGFR30.csv", "00_モデル一覧_eGFR30.csv", "04_ハイパーパラメータ_eGFR30.csv"))
    if (file.exists(file.path(ref_ds, "03_outputs", fn))) rq_copy(file.path(ref_ds, "03_outputs", fn), file.path(ref_out, fn))
  writeLines(c(paste0("reference_run=", ref), paste0("kit=", kit)), file.path(batch, "reference_run.txt"))
  chg <- rbind(src_m[src_m$changed, c("local", "md5")], prep_m[prep_m$changed, c("local", "md5")])
  if (nrow(chg)) {
    names(chg) <- c("path", "md5_at_reference_run")
    rq_write(chg, file.path(batch, "reference_changed_noncritical.csv"))
    cat("注意: 参照実行のあとで、推定に関わらないファイルが変更されています（推定には影響しません）:\n",
        paste0("  ", basename(chg$path), collapse = "\n"), "\n", sep = "")
  }

  own_code <- list.files(here, pattern = "\\.(R|ps1)$", recursive = TRUE, full.names = TRUE)
  own_code <- own_code[!grepl("/(runs|checks)/", gsub("\\\\", "/", own_code))]
  locked <- rq_manifest(c(src_m$local, own_code, file.path(dest, copy_rel), list.files(ref_out, full.names = TRUE)))
  rq_write(locked, file.path(batch, "source_manifest.csv"))
  writeLines(capture.output(sessionInfo()), file.path(batch, "sessionInfo.txt"), useBytes = TRUE)
  rq_write(data.frame(package = pkgs, version = vapply(pkgs, function(p) as.character(packageVersion(p)), character(1))),
           file.path(batch, "R_packages.csv"))

  rs <- file.path(R.home("bin"), if (.Platform$OS.type == "windows") "Rscript.exe" else "Rscript")
  env <- c(A30_PROJ_DIR = dest, SIP_BASE_DIR = cfg$sip, RQ12_GEOJSON = cfg$geojson, RQ12_EXECUTION = "fit",
           A30_HBA1C_4CAT_OVERRIDE = file.path(dest, "01_data", "HbA1c_8.0以上_割合_6時点.csv"),
           EXTRA_KIT_ROOT = kit, EXTRA_HERE = here, EXTRA_MODE = if (check_only) "check" else "fit")
  timing <- file.path(batch, "timing.csv")
  step <- function(script, log_name, args = character()) {
    rq_verify_manifest(locked)
    t0 <- Sys.time()
    cat(sprintf("[%s] %s ... ", format(t0, "%H:%M:%S"), log_name))
    ok <- rq_run_child(rs, file.path(here, "R", script), args = args,
                       log = file.path(dest, "logs", paste0(log_name, ".log")), env = env)
    el <- as.numeric(difftime(Sys.time(), t0, units = "mins"))
    cat(sprintf("%s（%.1f分）\n", if (ok) "OK" else "失敗", el))
    rq_append(data.frame(step = log_name, start = format(t0, tz = "Asia/Tokyo", usetz = TRUE),
                         minutes = round(el, 2), ok = ok), timing)
    if (!ok) {
      lg <- file.path(dest, "logs", paste0(log_name, ".log"))
      cat("---- ログ末尾 ----\n"); cat(tail(readLines(lg, warn = FALSE), 30), sep = "\n")
      stop(sprintf("%s が失敗しました。ログ: %s", log_name, lg), call. = FALSE)
    }
  }

  # ---- 4. 推定（または検査だけ）→ 推定結果の検査 → 比較表 ------------------------------
  if (check_only) {
    writeLines("CHECK RUNNING; NO INFERENCE", status_path)
    step("fit_extra.R", "10_check_models")
    rq_verify_manifest(locked)
    writeLines("CHECK_PASS; INFERENCE NOT RUN", status_path)
    success <- TRUE
    cat("\n検査はすべて通りました（推定はしていません）。\n", batch, "\n", sep = "")
    return(invisible(NULL))
  }
  writeLines("FIT RUNNING; INCOMPLETE; do not use partial outputs", status_path)
  step("fit_extra.R", "10_fit_models")
  writeLines("FIT DONE; CHECKING", status_path)
  step("check_extra.R", "20_check_estimates", args = c(batch))
  step("tables_extra.R", "30_tables", args = c(batch))
  rq_verify_manifest(locked)
  if (!keep_cache) {
    rds <- list.files(file.path(dest, "03_outputs", "_cache"), pattern = "\\.(rds|meta)$", full.names = TRUE)
    unlink(rds)
    writeLines("推定オブジェクト（RDS）は検査と表の作成のあとで削除した（--keep-cache で残せる）。係数・WAIC・ハイパーパラメータは 03_outputs の CSV にある。",
               file.path(dest, "03_outputs", "_cache", "README.txt"))
  }
  writeLines("COMPLETED (22 models; estimates checked; tables written)", status_path)
  success <- TRUE
  cat("\n完了しました。結果: ", file.path(batch, "比較まとめ_追加モデル.md"), "\n", sep = "")
})
