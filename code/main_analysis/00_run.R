# Main analysis (eGFR<30, BYM2; models C4 and C4i) for the dataset 02_one_agefloor (1-fill + published age floor).
# Default is check-only; estimation runs only with --fit.
#   --check     validate inputs, code and model matrices (no inference; default)
#   --fit       the same checks, then estimate C4 / C4i in a fresh R process (step 01) and sanity-check the fit
#   --figures   together with --fit: also build the figures and tables (steps 02-11; adds about 25 minutes on the authors' PC, about 4 minutes on a current Linux server)
#   --posthoc   together with --fit: also run the post-hoc check of the interaction with squared terms (step 12; about 15-20 minutes on the authors' PC)
# Run with:  Rscript --vanilla 00_run.R --check | --fit [--figures] [--posthoc]    (from any directory)
local({
  args <- commandArgs(trailingOnly = FALSE)
  f <- sub("^--file=", "", args[grepl("^--file=", args)])
  if (!length(f)) {
    frames <- lapply(sys.frames(), function(x) x$ofile)
    f <- Filter(function(x) is.character(x) && length(x) == 1L, frames)
    f <- if (length(f)) tail(f, 1)[[1]] else ""
  }
  if (!length(f) || !nzchar(f)) stop("Run this saved file with Rscript --vanilla", call. = FALSE)
  root <- dirname(normalizePath(f, winslash = "/", mustWork = TRUE))
  source(file.path(root, "R", "common.R"), encoding = "UTF-8")
  source(file.path(root, "config.R"), encoding = "UTF-8")
  rq_env_guard()
  cli <- commandArgs(trailingOnly = TRUE)
  rq_assert(sum(cli %in% c("--check", "--fit")) <= 1L, "Give at most one of --check / --fit")
  mode <- if ("--fit" %in% cli) "fit" else "check"
  figures <- "--figures" %in% cli
  posthoc <- "--posthoc" %in% cli
  rq_assert(all(cli %in% c("--check", "--fit", "--figures", "--posthoc")), "Allowed: --check (default) | --fit, --figures, --posthoc")
  rq_assert(!figures || mode == "fit", "--figures needs --fit")
  rq_assert(!posthoc || mode == "fit", "--posthoc needs --fit")
  cfg <- rq_config(root)
  rq_assert(identical(cfg$model_ids, c("C4", "C4i")), "Unexpected primary models")
  pkg <- data.frame(package = cfg$packages, available = vapply(cfg$packages, requireNamespace,
                    logical(1), quietly = TRUE), stringsAsFactors = FALSE)
  rq_assert(all(pkg$available), paste("Missing R packages:", paste(pkg$package[!pkg$available], collapse = ", ")))
  pkg$version <- vapply(pkg$package, function(x) as.character(packageVersion(x)), character(1))
  # (1) The preprocessing checks of the input dataset must be PASS records (no model was fitted there).
  fa <- readLines(cfg$final_audit, encoding = "UTF-8", warn = FALSE)
  rq_assert(any(grepl('"status"\\s*:\\s*"PASS"', fa)) && any(grepl('"models_fitted"\\s*:\\s*false', fa)) &&
            any(grepl('"clinical_covariates_same_method_as_outcome"\\s*:\\s*true', fa)),
            "final_audit/検証結果.json is not a PASS record")
  fc <- rq_read(cfg$final_csv_check)
  rq_assert(nrow(fc) > 0L && all(tolower(as.character(fc$passed)) %in% c("true", "t")), "final_audit/最終CSV検証.csv contains a failed check")
  rq_verify_engine(root)
  sel <- rq_datasets(cfg)
  code <- list.files(root, pattern = "\\.(R|py)$", full.names = TRUE, recursive = TRUE)
  rel <- substring(gsub("\\\\", "/", code), nchar(gsub("\\\\", "/", root)) + 2L)
  code <- code[!grepl("^(checks|runs)/", rel)]
  for (p in code[grepl("\\.R$", code)]) parse(p, encoding = "UTF-8")
  index_and_audit <- c(cfg$csv_index, cfg$final_audit, cfg$final_csv_check,
                       file.path(root, "engine_changes.json"))
  source_paths <- c(cfg$base_panel, cfg$medical, cfg$beds, cfg$geojson, index_and_audit, sel$path, code)
  locked <- rq_manifest(source_paths)
  batch <- rq_new_dir(file.path(root, if (mode == "fit") "runs" else "checks"))
  rq_write(locked, file.path(batch, "source_manifest.csv"))
  rq_write(pkg, file.path(batch, "R_packages.csv"))
  rq_write(data.frame(urine_column = RQ_CLINICAL_MAP[[RQ_URINE_MODEL]], urine_model_variable = paste0(RQ_URINE_MODEL, "_z"),
                      mode = mode, figures = figures, posthoc = posthoc, datasets = nrow(sel),
                      y_policy = cfg$y_policy, hba1c_cap = cfg$hba1c_cap), file.path(batch, "run_settings.csv"))
  rq_write(sel, file.path(batch, "datasets_selected.csv"))
  writeLines(capture.output(sessionInfo()), file.path(batch, "sessionInfo.txt"), useBytes = TRUE)
  status_path <- file.path(batch, "STATUS.txt")
  writeLines(if (mode == "fit") "FIT PREPARING (validation only so far); NOT COMPLETE" else "PREPARING; NO INFERENCE HAS RUN", status_path)
  success <- FALSE
  on.exit(if (!success) writeLines("FAILED; inspect logs; do not use partial outputs", status_path), add = TRUE)
  rs <- file.path(R.home("bin"), if (.Platform$OS.type == "windows") "Rscript.exe" else "Rscript")
  engine <- file.path(root, "engine")
  # Validate the dataset completely (in its own fresh R process) before any fitting.
  for (i in seq_len(nrow(sel))) {
    id <- sel$id[i]
    rq_verify_manifest(locked)
    cat("Validating ", id, " (", i, "/", nrow(sel), ")\n", sep = "")
    ok <- rq_run_child(rs, file.path(root, "R", "preflight_one.R"), c(root, batch, id),
                       log = file.path(batch, paste0("preflight_", id, ".log")))
    rq_assert(ok && file.exists(file.path(batch, paste0("preflight_", id, ".csv"))),
              paste("Preflight failed:", id, "- see", file.path(batch, paste0("preflight_", id, ".log"))))
  }
  rq_verify_manifest(locked)
  summary <- do.call(rbind, lapply(sel$id, function(id) rq_read(file.path(batch, paste0("preflight_", id, ".csv")))))
  rq_write(summary, file.path(batch, "preflight_summary.csv"))
  prepared <- rq_manifest(list.files(batch, pattern = "\\.(csv|rds)$", recursive = TRUE, full.names = TRUE))
  rq_write(prepared, file.path(batch, "prepared_manifest.csv"))
  if (mode == "check") {
    writeLines("PREFLIGHT_PASS; INFERENCE NOT RUN", status_path)
  } else {
    writeLines("FIT RUNNING; INCOMPLETE; do not use partial outputs", status_path)
    # Step order: 06 saves the posterior draws that steps 10 (sign-reversal point) and 11 (RERI) use; step 05
    # (Figure 3) reads the sign-reversal point written by step 10 (2026-10-29).
    aux_steps <- c("02_Fig1_超過確率地図.R", "03_Fig2_フォレストプロット.R",
                   "04_単純傾斜CrI_lincomb.R", "06_Fig4_同時効果グリッド.R",
                   "10_符号反転点_共通抽出.R", "11_RERI_加法交互作用.R", "05_Fig3_単純傾斜.R",
                   "07_RQ1補助診断_funnel_過剰分散_Moran.R", "08_Tables_LANWPC_docx.R", "09_TableS4_時空間構造選択_WAIC.R")
    post_steps <- "12_2乗項_交互作用確認.R"
    timing_path <- file.path(batch, "timing.csv")
    run_step <- function(id, step) {
      dest <- file.path(batch, id)
      dir.create(file.path(dest, "logs"), showWarnings = FALSE)
      rq_verify_manifest(locked); rq_verify_manifest(prepared)
      log <- file.path(dest, "logs", paste0(sub("\\.R$", "", step), ".log"))
      env <- c(A30_PROJ_DIR = dest, SIP_BASE_DIR = cfg$sip, RQ12_GEOJSON = cfg$geojson,
               RQ12_EXECUTION = "fit", TABLES_OUT_DIR = file.path(dest, "03_outputs", "Tables"),
               A30_HBA1C_4CAT_OVERRIDE = file.path(dest, "01_data", "HbA1c_8.0以上_割合_6時点.csv"))
      cat("Running ", id, ": ", step, "\n", sep = "")
      t0 <- Sys.time()
      ok <- rq_run_child(rs, file.path(engine, step), log = log, env = env)
      t1 <- Sys.time()
      rq_append(data.frame(dataset = id, step = step, start = format(t0, tz = "Asia/Tokyo", usetz = TRUE),
                           elapsed_sec = as.numeric(difftime(t1, t0, units = "secs")), ok = ok), timing_path)
      list(ok = ok, log = log)
    }
    # Phase A: the primary models (step 01), checked right after they finish.
    for (i in seq_len(nrow(sel))) {
      id <- sel$id[i]
      r <- run_step(id, "01_主分析_BYM2_eGFR30.R")
      if (!r$ok) {
        writeLines("FAILED_AT_STEP_01", file.path(batch, id, "FAILED.txt"))
        stop("Primary model failed; stopped: ", r$log, call. = FALSE)
      }
      ck <- rq_run_child(rs, file.path(root, "R", "check_fit.R"), c(root, batch, id),
                         log = file.path(batch, id, "logs", "check_fit.log"))
      if (!ck) {
        writeLines("FAILED_FIT_CHECK", file.path(batch, id, "FAILED.txt"))
        stop("Estimate sanity check failed; see ", file.path(batch, id, "logs", "check_fit.log"), call. = FALSE)
      }
      writeLines("PRIMARY_MODELS_DONE_AND_CHECKED", file.path(batch, id, "DONE_01.txt"))
    }
    if (figures || posthoc) {
      writeLines("CORE RESULTS READY (primary models); AUXILIARY STEPS RUNNING", status_path)
      steps <- c(if (figures) aux_steps, if (posthoc) post_steps)
      aux_failed <- character()
      for (i in seq_len(nrow(sel))) {
        for (step in steps) {
          r <- run_step(sel$id[i], step)
          if (!r$ok) aux_failed <- c(aux_failed, paste(sel$id[i], step, sep = ": "))
        }
      }
      rq_verify_manifest(locked); rq_verify_manifest(prepared)
      if (length(aux_failed)) {
        writeLines(c("CORE RESULTS COMPLETE; SOME AUXILIARY STEPS FAILED (see timing.csv and logs/)", aux_failed), status_path)
      } else {
        writeLines(sprintf("COMPLETED (%s)", paste(c(if (figures) "with figures/tables", if (posthoc) "with post-hoc step 12"),
                                                   collapse = "; ")), status_path)
      }
    } else {
      rq_verify_manifest(locked); rq_verify_manifest(prepared)
      writeLines("COMPLETED (primary models; no figures/tables requested)", status_path)
    }
  }
  success <- TRUE
  cat("\n", if (mode == "check") "PREFLIGHT PASS; inference was not run" else "Analysis completed", "\n", batch, "\n", sep = "")
})
