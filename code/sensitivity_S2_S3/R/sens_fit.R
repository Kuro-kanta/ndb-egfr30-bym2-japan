# Fit ONE model under ONE sensitivity setting, in a fresh R process.
# Arguments: <kit root> <run batch dir> <setting: P0..P4 | YAM> <model: C4 | C4i>
#   P0..P4 : prior sets of Table S2 (data identical to the main analysis; only the priors change)
#   YAM    : Table S3 - the 4 Yamanashi areas (24 area-years) get outcome NA; priors = P0; graph, E and covariates unchanged
# The model formula, INLA options and data preparation are those of the main analysis (engine/_lib).
a <- commandArgs(trailingOnly = TRUE)
if (length(a) != 4L) stop("Usage: sens_fit.R <root> <batch> <setting> <model>", call. = FALSE)
root <- normalizePath(a[1], winslash = "/", mustWork = TRUE)
batch <- normalizePath(a[2], winslash = "/", mustWork = TRUE)
setting <- a[3]; model_id <- a[4]
source(file.path(root, "R", "common.R"), encoding = "UTF-8")
source(file.path(root, "config.R"), encoding = "UTF-8")
cfg <- rq_config(root)
rq_assert(identical(Sys.getenv("RQ12_EXECUTION"), "sens"), "Inference disabled: use 00_run.R --fit")
rq_assert(setting %in% c(RQ_PRIOR_IDS, "YAM") && model_id %in% cfg$model_ids, paste("Unknown setting/model:", setting, model_id))
for (nm in c("source_manifest.csv", "prepared_manifest.csv")) rq_verify_manifest(rq_read(file.path(batch, nm)))
dest <- file.path(batch, cfg$dataset_id)
rq_assert(identical(normalizePath(Sys.getenv("A30_PROJ_DIR"), winslash = "/"), normalizePath(dest, winslash = "/")),
          "A30_PROJ_DIR does not point to the prepared dataset folder")

# ---- engine setup (functions only; nothing is fitted here) -------------------------------------
A30_SETUP_PATH <- file.path(root, "engine", "_setup_A30.R")
FORCE_REFIT <- TRUE
INLA_VERBOSE <- FALSE
ONLY_IDS <- model_id
SKIP_IDS <- NULL
source(A30_SETUP_PATH, encoding = "UTF-8")
source(file.path(A30_SCRIPT_DIR, "_registry_C.R"), encoding = "UTF-8")
OUTCOME <- "eGFR30"
out_dir <- file.path(batch, "sens", setting)
cache_dir <- file.path(out_dir, "_cache")
dir.create(cache_dir, recursive = TRUE, showWarnings = FALSE)

gr <- build_graph(); gdf <- gr$gdf; g <- gr$g; N <- gr$N
panel <- load_panel(OUTCOME, gdf, N)
df <- panel$df; A_constr <- panel$A_constr; e_constr <- panel$e_constr
registry <- build_registry_a30(OUTCOME)[model_id]
check_registry_vars(registry, df)
md <- registry[[model_id]]

# ---- the data must equal the validated model panel (= the main analysis) -----------------------
ready <- rq_read(file.path(dest, "audit", "model_ready_panel.csv"))
kr <- paste(sprintf("%04d", as.integer(ready$sma_code)), ready$year, sep = ":")
kd <- paste(df$sma_code, df$year, sep = ":")
m <- match(kd, kr)
rq_assert(!anyNA(m) && !anyDuplicated(kd) && nrow(df) == 2010L, "Model data keys differ from the validated panel")
for (nm in c("y", "offset", md$covs)) {
  rq_assert(max(abs(as.numeric(df[[nm]]) - as.numeric(ready[[nm]])[m])) <= 1e-9, paste("Model data differ from the validated panel:", nm))
}

# ---- Table S3: Yamanashi outcome -> NA (the data frame passed to inla() below is this `df`) -------
y_total <- sum(df$y); n_obs_total <- nrow(df)
if (identical(setting, "YAM")) {
  mask <- df$sma_code %in% RQ_YAM_CODES
  rq_assert(sum(mask) == RQ_YAM_EXPECT_ROWS && setequal(unique(df$sma_code[mask]), RQ_YAM_CODES), "Yamanashi mask is not 4 areas x 6 years")
  rq_assert(sum(is.na(df$y)) == 0L, "Outcome already has NA before exclusion")
  excluded <- data.frame(sma_code = df$sma_code[mask], year = df$year[mask], y = df$y[mask], E = df$offset[mask])
  rq_write(excluded, file.path(out_dir, paste0(model_id, "_excluded_rows.csv")))
  y_excluded <- sum(df$y[mask])
  df$y[mask] <- NA
  n_na_expected <- RQ_YAM_EXPECT_ROWS
} else {
  y_excluded <- 0
  n_na_expected <- 0L
}
rq_assert(sum(is.na(df$y)) == n_na_expected, "Unexpected number of NA outcomes")

# ---- priors ------------------------------------------------------------------------------------
ps <- RQ_PRIOR_SETS[[if (identical(setting, "YAM")) "P0" else setting]]
fp <- rq_prior_fingerprint(ps)
assign("g", g, envir = globalenv()); assign("A_constr", A_constr, envir = globalenv())
assign("e_constr", e_constr, envir = globalenv())
assign("PC_BYM2", ps$bym2, envir = globalenv()); assign("PC_PREC", ps$prec, envir = globalenv())
cat(sprintf("\n===== [%s / %s] %s : covariates %d, outcome NA = %d =====\n", setting, model_id, ps$label_en, length(md$covs), n_na_expected))

run_inla <- function(vb) {
  with_ascii_wd({
    args <- list(formula = make_formula(md$covs), family = "poisson", data = df, E = df$offset,
                 control.compute = list(waic = TRUE), control.inla = CTRL_INLA, verbose = vb)
    if (!is.null(ps$fixed)) args$control.fixed <- ps$fixed
    do.call(inla, args)
  })
}
t0 <- Sys.time()
fit <- tryCatch(run_inla(FALSE), error = function(e1) {
  cat("verbose=FALSE failed (", conditionMessage(e1), "); retrying with verbose=TRUE\n")
  run_inla(TRUE)
})
elapsed <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
cat(sprintf("finished in %.1f sec\n", elapsed))

# ---- checks on the fitted object ---------------------------------------------------------------
ms <- as.numeric(fit$mode$mode.status)
rq_assert(length(ms) == 1L && is.finite(ms), "INLA mode.status is missing")
if (ms != 0) cat("\n*** WARNING: INLA mode.status =", ms, "(the main analysis requires 0). The fit is saved and flagged in the summary. ***\n")
sf <- fit$summary.fixed
norm <- function(x) gsub("`", "", x, fixed = TRUE)
rq_assert(setequal(norm(rownames(sf)), norm(c("(Intercept)", md$covs))), "Fixed-effect names differ from the registry")
rq_assert(all(is.finite(as.matrix(sf[, c("mean", "sd", "0.025quant", "0.975quant")]))) && all(sf$sd > 0), "Non-finite or zero-SD fixed effect")
dat <- fit$.args$data
data_check <- "data not stored in the INLA object (not comparable)"
if (!is.null(dat) && !is.null(dat$y) && length(dat$y) == nrow(df)) {
  rq_assert(sum(is.na(dat$y)) == n_na_expected, "The data stored in the INLA object have a different number of NA outcomes")
  rq_assert(max(abs(sort(dat$y) - sort(df$y)), na.rm = TRUE) == 0, "The y stored in the INLA object differs")
  data_check <- sprintf("NA outcomes in the fitted data = %d (expected %d)", sum(is.na(dat$y)), n_na_expected)
}
e_arg <- fit$.args$E
if (!is.null(e_arg) && "offset" %in% names(df) && length(e_arg) == nrow(df)) {
  rq_assert(max(abs(sort(as.numeric(e_arg)) - sort(as.numeric(df$offset)))) < 1e-8, "The expected counts E stored in the INLA object differ")
  data_check <- paste0(data_check, "; E matches the validated panel")
}
# Informational only (the stored structure of control.fixed depends on the INLA version): record what the fit holds.
fixed_check <- tryCatch({
  cf <- fit$.args$control.fixed
  if (is.null(cf)) "control.fixed not stored" else
    sprintf("control.fixed: mean=%s prec=%s (expected %s)", paste(unlist(cf$mean), collapse = ","), paste(unlist(cf$prec), collapse = ","),
            if (is.null(ps$fixed)) "INLA default" else sprintf("mean=%s prec=%s", ps$fixed$mean, ps$fixed$prec))
}, error = function(e) "control.fixed not readable")
cat(fixed_check, "\n")
# Evidence of the variance-component priors recorded by INLA (informational: stored names vary by INLA version).
collect <- function(x, acc = character()) {
  if (is.list(x)) {
    if (!is.null(x$prior) && is.character(x$prior)) acc <- c(acc, paste0(x$prior[1], "(", paste(format(x$param), collapse = ","), ")"))
    for (el in x) acc <- collect(el, acc)
  }
  acc
}
ev <- tryCatch(collect(fit$all.hyper), error = function(e) character())
prior_evidence <- if (length(ev)) paste(ev, collapse = " ; ") else "not available"
cat("priors recorded in the fit:", prior_evidence, "\n")

ct <- extract_coefs(fit, md)
hy <- extract_hyper(fit, md)
ct$setting <- setting; hy$setting <- setting
rq_write(ct, file.path(out_dir, paste0(model_id, "_coef.csv")))
rq_write(hy, file.path(out_dir, paste0(model_id, "_hyper.csv")))

# ---- P0 must reproduce the main analysis (wiring check) ----------------------------------------
p0_max <- NA_real_
if (identical(setting, "P0")) {
  ref <- rq_read(rq_reference(cfg)$coef)
  ref <- ref[ref$model_id == model_id, ]
  cmp <- merge(data.frame(variable = norm(ct$variable), mean_kit = ct$mean, stringsAsFactors = FALSE),
               data.frame(variable = norm(ref$variable), mean_ref = ref$mean, stringsAsFactors = FALSE), by = "variable")
  rq_assert(nrow(cmp) == nrow(ct), "P0 vs main analysis: variables do not match")
  cmp$diff_log <- cmp$mean_kit - cmp$mean_ref
  cmp <- cmp[order(-abs(cmp$diff_log)), ]
  rq_write(cmp, file.path(out_dir, paste0(model_id, "_P0_vs_main.csv")))
  p0_max <- max(abs(cmp$diff_log))
  cat(sprintf("P0 vs main analysis: max |diff of log RR| = %.6f (warn > %.3f, stop > %.3f)\n", p0_max, RQ_P0_WARN_LOG, RQ_P0_FAIL_LOG))
  if (p0_max > RQ_P0_WARN_LOG) cat(sprintf("*** WARNING: P0 differs from the main analysis by more than %.3f (estimation fluctuation is usually below 0.0013) ***\n", RQ_P0_WARN_LOG))
  rq_assert(p0_max <= RQ_P0_FAIL_LOG, sprintf("P0 does not reproduce the main analysis (max |diff| = %.5f); stopping", p0_max))
}

saveRDS(list(fit = fit, elapsed_sec = elapsed, id = model_id, setting = setting, covs = md$covs),
        file.path(cache_dir, sprintf("eGFR30_%s.rds", model_id)))
rq_write(data.frame(setting = setting, model_id = model_id, prior_label = ps$label_en, prior_fingerprint = fp,
                    mode_status = ms, waic = get_waic(fit), elapsed_sec = elapsed,
                    n_area_years = n_obs_total, n_outcome_NA = n_na_expected, y_total = y_total, y_excluded = y_excluded,
                    data_check = data_check, fixed_check = fixed_check, prior_evidence = prior_evidence,
                    p0_max_abs_diff_log = p0_max, saved_at = format(Sys.time(), "%Y-%m-%d %H:%M:%S"),
                    stringsAsFactors = FALSE),
         file.path(out_dir, paste0(model_id, "_meta.csv")))
cat("SENS_FIT_DONE", setting, model_id, "\n")
