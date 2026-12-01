# 感度分析（表S2: 事前分布 P1〜P4 / 表S3: 山梨4圏除外）— 1埋め＋公表年齢下限。既定は検査のみ。推定は --fit を明示したときだけ。
#   --check          入力・コード・モデル行列を検査（推定しない。既定）
#   --fit            検査の後、推定（S2: P0〜P4 x C4/C4i = 10本、S3: 山梨除外 x C4/C4i = 2本）と集計まで行う
#   --resume=<名前>  runs/<名前> の続きから（完了済みの本はスキップ。コードとデータが無変更であることを再検査）
#   --only=S2|S3     片方だけ実行（既定は両方）
#   --no-p0          P0（主分析の再推定）を省略（配線検証が無くなるので非推奨）
local({
  args <- commandArgs(trailingOnly = FALSE)
  f <- sub("^--file=", "", args[grepl("^--file=", args)])
  if (!length(f) || !nzchar(f)) stop("Run this saved file with Rscript --vanilla", call. = FALSE)
  root <- dirname(normalizePath(f, winslash = "/", mustWork = TRUE))
  source(file.path(root, "R", "common.R"), encoding = "UTF-8")
  source(file.path(root, "config.R"), encoding = "UTF-8")
  rq_env_guard(allow = "RQ_REF_RUN_DIR")
  # Repository version (2026-11-30): RQ_REF_RUN_DIR is optional; without it the shipped reference run
  # reference_outputs/main_analysis_run is used (config.R).
  cli <- commandArgs(trailingOnly = TRUE)
  resume <- sub("^--resume=", "", cli[grepl("^--resume=", cli)])
  only <- sub("^--only=", "", cli[grepl("^--only=", cli)])
  rq_assert(length(resume) <= 1L && length(only) <= 1L, "Give --resume / --only at most once")
  rq_assert(all(cli %in% c("--check", "--fit", "--no-p0") | grepl("^--(resume|only)=", cli)),
            "Allowed: --check (default) | --fit, --resume=<run folder>, --only=S2|S3, --no-p0")
  rq_assert(sum(cli %in% c("--check", "--fit")) <= 1L, "Give at most one of --check / --fit")
  rq_assert(!length(only) || only %in% c("S2", "S3"), "--only must be S2 or S3")
  rq_assert(!length(resume) || "--fit" %in% cli, "--resume needs --fit")
  mode <- if ("--fit" %in% cli) "fit" else "check"
  no_p0 <- "--no-p0" %in% cli
  parts <- if (length(only)) only else c("S2", "S3")
  cfg <- rq_config(root)
  pkg <- data.frame(package = cfg$packages, available = vapply(cfg$packages, requireNamespace, logical(1), quietly = TRUE),
                    stringsAsFactors = FALSE)
  rq_assert(all(pkg$available), paste("Missing R packages:", paste(pkg$package[!pkg$available], collapse = ", ")))
  pkg$version <- vapply(pkg$package, function(x) as.character(packageVersion(x)), character(1))
  # The Word tables need these officer functions; fail now, not after the fits.
  rq_assert(all(vapply(c("body_set_default_section", "page_mar", "prop_section", "page_size"),
                       function(fn) exists(fn, envir = asNamespace("officer"), inherits = FALSE), logical(1))),
            "The installed 'officer' package is too old for the landscape Word tables; update it (install.packages('officer'))")
  # (1) upstream audit of dataset 02_one_agefloor and the reference run
  fa <- readLines(cfg$final_audit, encoding = "UTF-8", warn = FALSE)
  rq_assert(any(grepl('"status"\\s*:\\s*"PASS"', fa)) && any(grepl('"models_fitted"\\s*:\\s*false', fa)) &&
            any(grepl('"clinical_covariates_same_method_as_outcome"\\s*:\\s*true', fa)), "final_audit/検証結果.json is not a PASS record")
  fc <- rq_read(cfg$final_csv_check)
  rq_assert(nrow(fc) > 0L && all(tolower(as.character(fc$passed)) %in% c("true", "t")), "final_audit/最終CSV検証.csv contains a failed check")
  ref <- rq_reference(cfg)
  rq_verify_engine(root)
  ds <- rq_dataset(cfg)
  code <- list.files(root, pattern = "\\.(R|py)$", full.names = TRUE, recursive = TRUE)
  rel <- substring(gsub("\\\\", "/", code), nchar(gsub("\\\\", "/", root)) + 2L)
  code <- code[!grepl("^(checks|runs)/", rel)]
  for (p in code[grepl("\\.R$", code)]) parse(p, encoding = "UTF-8")
  source_paths <- c(cfg$base_panel, cfg$medical, cfg$beds, cfg$geojson, cfg$csv_index, cfg$final_audit, cfg$final_csv_check,
                    file.path(root, "engine_changes.json"), ds$path, unlist(ref), code)
  locked <- rq_manifest(source_paths)
  rs <- file.path(R.home("bin"), if (.Platform$OS.type == "windows") "Rscript.exe" else "Rscript")
  dest <- NULL

  if (length(resume)) {
    batch <- normalizePath(file.path(root, "runs", resume), winslash = "/", mustWork = TRUE)
    old <- rq_read(file.path(batch, "source_manifest.csv"))
    # the code and inputs of the resumed run must be exactly those of today
    rq_assert(setequal(old$path, locked$path) && identical(old$md5[order(old$path)], locked$md5[order(locked$path)]),
              "Code or input files differ from the run being resumed; start a new run instead")
    rq_verify_manifest(rq_read(file.path(batch, "prepared_manifest.csv")))
    rq_assert(file.exists(file.path(batch, "PREFLIGHT_OK.txt")), "The run to resume did not finish its validation")
    locked <- old
  } else {
    batch <- rq_new_dir(file.path(root, if (mode == "fit") "runs" else "checks"))
    rq_write(locked, file.path(batch, "source_manifest.csv"))
    rq_write(pkg, file.path(batch, "R_packages.csv"))
    rq_write(data.frame(urine_column = RQ_CLINICAL_MAP[[RQ_URINE_MODEL]], reference_run_dir = cfg$ref_run,
                        mode = mode, parts = paste(parts, collapse = "+"), no_p0 = no_p0, reference_run = RQ_REF_RUN,
                        y_policy = cfg$y_policy, hba1c_cap = cfg$hba1c_cap), file.path(batch, "run_settings.csv"))
    rq_write(ds, file.path(batch, "datasets_selected.csv"))
    writeLines(capture.output(sessionInfo()), file.path(batch, "sessionInfo.txt"), useBytes = TRUE)
  }
  status_path <- file.path(batch, "STATUS.txt")
  if (!length(resume)) writeLines(if (mode == "fit") "FIT PREPARING (validation only so far); NOT COMPLETE" else "PREPARING; NO INFERENCE HAS RUN", status_path)
  success <- FALSE
  on.exit(if (!success) writeLines("FAILED or INTERRUPTED; inspect logs; do not use partial outputs (resume with --resume=<this folder name>)", status_path), add = TRUE)

  if (!length(resume)) {
    cat("Validating the model input (", cfg$dataset_id, ")\n", sep = "")
    rq_verify_manifest(locked)
    ok <- rq_run_child(rs, file.path(root, "R", "preflight.R"), c(root, batch), log = file.path(batch, "preflight.log"))
    rq_assert(ok && file.exists(file.path(batch, paste0("preflight_", cfg$dataset_id, ".csv"))),
              paste("Preflight failed; see", file.path(batch, "preflight.log")))
    rq_verify_manifest(locked)
    prepared <- rq_manifest(list.files(batch, pattern = "\\.(csv|rds)$", recursive = TRUE, full.names = TRUE))
    rq_write(prepared, file.path(batch, "prepared_manifest.csv"))
    writeLines("OK", file.path(batch, "PREFLIGHT_OK.txt"))
  }
  if (mode == "check") {
    writeLines("PREFLIGHT_PASS; INFERENCE NOT RUN", status_path)
    success <- TRUE
    cat("\nPREFLIGHT PASS; inference was not run\n", batch, "\n", sep = "")
    return(invisible(NULL))
  }

  # ---- jobs --------------------------------------------------------------------------------
  jobs <- data.frame(part = character(), setting = character(), model = character(), stringsAsFactors = FALSE)
  if ("S2" %in% parts) for (s in RQ_PRIOR_IDS) for (m in cfg$model_ids) {
    if (s == "P0" && no_p0) next
    jobs[nrow(jobs) + 1L, ] <- c("S2", s, m)
  }
  if ("S3" %in% parts) for (m in cfg$model_ids) jobs[nrow(jobs) + 1L, ] <- c("S3", "YAM", m)
  dir.create(file.path(batch, "jobs"), showWarnings = FALSE)
  dir.create(file.path(batch, "logs"), showWarnings = FALSE)
  dest <- file.path(batch, cfg$dataset_id)
  timing_path <- file.path(batch, "timing.csv")
  env <- c(A30_PROJ_DIR = dest, SIP_BASE_DIR = cfg$sip, RQ12_GEOJSON = cfg$geojson, RQ12_EXECUTION = "sens",
           A30_HBA1C_4CAT_OVERRIDE = file.path(dest, "01_data", "HbA1c_8.0以上_割合_6時点.csv"))
  todo <- jobs[!file.exists(file.path(batch, "jobs", paste0(jobs$setting, "_", jobs$model, ".DONE"))), , drop = FALSE]
  cat(sprintf("Fits to run: %d of %d (already done: %d)\n", nrow(todo), nrow(jobs), nrow(jobs) - nrow(todo)))
  for (k in seq_len(nrow(todo))) {
    s <- todo$setting[k]; m <- todo$model[k]
    writeLines(sprintf("FIT RUNNING; INCOMPLETE; %d of %d fits remaining (now: %s / %s); do not use partial outputs",
                       nrow(todo) - k + 1L, nrow(todo), s, m), status_path)
    rq_verify_manifest(locked); rq_verify_manifest(rq_read(file.path(batch, "prepared_manifest.csv")))
    cat(format(Sys.time(), "%H:%M:%S"), " Fitting ", s, " / ", m, " (", k, "/", nrow(todo), ")\n", sep = "")
    t0 <- Sys.time()
    ok <- rq_run_child(rs, file.path(root, "R", "sens_fit.R"), c(root, batch, s, m),
                       log = file.path(batch, "logs", paste0(s, "_", m, ".log")), env = env)
    t1 <- Sys.time()
    rq_append(data.frame(setting = s, model = m, start = format(t0, tz = "Asia/Tokyo", usetz = TRUE),
                         elapsed_sec = as.numeric(difftime(t1, t0, units = "secs")), ok = ok), timing_path)
    rq_assert(ok, paste("Fit failed:", s, m, "- see", file.path(batch, "logs", paste0(s, "_", m, ".log"))))
    writeLines("OK", file.path(batch, "jobs", paste0(s, "_", m, ".DONE")))
    cat(sprintf("   done in %.1f min\n", as.numeric(difftime(t1, t0, units = "mins"))))
  }
  writeLines("FITS COMPLETE; BUILDING THE TABLES", status_path)
  ok <- rq_run_child(rs, file.path(root, "R", "summarize.R"), c(root, batch), log = file.path(batch, "summarize.log"))
  rq_assert(ok, paste("Summary failed; see", file.path(batch, "summarize.log"), "(fits are kept: rerun with --resume=)"))
  rq_verify_manifest(locked); rq_verify_manifest(rq_read(file.path(batch, "prepared_manifest.csv")))
  writeLines(sprintf("COMPLETED (%s)%s", paste(parts, collapse = "+"), if (no_p0) "; P0 re-fit skipped" else ""), status_path)
  success <- TRUE
  cat("\nAnalysis completed\n", batch, "\n", sep = "")
})
