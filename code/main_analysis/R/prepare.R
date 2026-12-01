rq_indicators <- c("eGFR_lt30", "BMI_ge25", "SBP_ge140", "urine_protein_ge1plus", "anemia", "HbA1c_ge8")

# One dataset (the single row describing dataset 02_one_agefloor) -> one isolated model input folder.
# The 111-column CSV is the single source of the outcome, E, the six clinical rates and the uptake
# rate; the existing panel supplies only the SDOH / SC / identifier columns that the compensation
# methods do not touch.
rq_prepare <- function(cfg, ds, destination) {
  dir.create(destination, recursive = TRUE, showWarnings = FALSE)
  dat <- file.path(destination, "01_data")
  audit <- file.path(destination, "audit")
  dir.create(dat); dir.create(audit)
  e <- rq_read(ds$path)
  b <- rq_read(cfg$base_panel)
  ke <- rq_keys(e); kb <- rq_keys(b)
  rq_assert(setequal(kb, ke), "Input area-year keys differ")
  e <- e[order(ke), , drop = FALSE]; ke <- sort(ke)
  b <- b[match(ke, kb), , drop = FALSE]
  rq_assert(identical(rq_keys(e), ke) && identical(rq_keys(b), ke), "Key alignment failed")
  rq_assert(ncol(e) == RQ_N_COLUMNS, paste("Final input must have", RQ_N_COLUMNS, "columns"))
  rq_assert(all(e$suppression_method == ds$id), "Wrong suppression method / dataset id")
  rq_assert(all(as.integer(e$imputation_id) == ds$imputation_id), "Wrong imputation id")
  rq_assert(all(e$expected_age_reference == RQ_EXPECTED_AGE_REF), "Unexpected expected-age reference")
  sums <- list()
  for (ind in rq_indicators) {
    n <- rq_num(e[[paste0(ind, "_numerator_n")]], paste(ind, "numerator"))
    den <- rq_num(e[[paste0(ind, "_denominator_n")]], paste(ind, "denominator"))
    rate <- rq_num(e[[paste0(ind, "_rate_pct")]], paste(ind, "rate"))
    ex <- rq_num(e[[paste0(ind, "_expected_n")]], paste(ind, "expected"))
    lo <- rq_num(e[[paste0(ind, "_log_offset")]], paste(ind, "log-offset"))
    rq_assert(all(n >= 0 & den > 0 & n <= den & ex > 0), paste("Invalid counts:", ind))
    rq_assert(max(abs(100 * n / den - rate)) < 1e-8, paste("Invalid rate:", ind))
    rq_assert(max(abs(log(ex) - lo)) < 1e-10, paste("E/log(E) mismatch:", ind))
    smr <- rq_num(e[[paste0(ind, "_SMR")]], paste(ind, "SMR"))
    rq_assert(max(abs(smr - n / ex)) < 1e-8 * max(1, max(smr)), paste("SMR != numerator / expected:", ind))
    for (yr in cfg$years) {
      idx <- e$year == yr
      sy <- sum(n[idx]); se <- sum(ex[idx])
      rq_assert(abs(sy - se) < 1e-7 * max(1, sy), paste("Annual sum E != sum y:", ind, yr))
      sums[[length(sums) + 1L]] <- data.frame(indicator = ind, year = yr, sum_y_raw = sy, sum_E = se)
    }
  }
  # ---- 尿蛋白2+以上（共変量）：分子≤分母、率、1+以上との包含・分母の一致 ------------------------
  n2 <- rq_num(e$urine_protein_ge2plus_numerator_n, "urine 2+ numerator")
  d2 <- rq_num(e$urine_protein_ge2plus_denominator_n, "urine 2+ denominator")
  r2 <- rq_num(e[[RQ_URINE_RAW]], "urine 2+ rate")
  n1 <- rq_num(e$urine_protein_ge1plus_numerator_n, "urine 1+ numerator")
  d1 <- rq_num(e$urine_protein_ge1plus_denominator_n, "urine 1+ denominator")
  rq_assert(all(n2 >= 0 & d2 > 0 & n2 <= d2), "Invalid counts: urine_protein_ge2plus")
  rq_assert(max(abs(100 * n2 / d2 - r2)) < 1e-8, "Invalid rate: urine_protein_ge2plus")
  rq_assert(all(n2 <= n1 + 1e-10), "Urine protein: 2+ numerator exceeds 1+ numerator")
  rq_assert(max(abs(d2 - d1)) < 1e-10, "Urine protein: 2+ and 1+ denominators differ")
  rq_assert(identical(unname(RQ_CLINICAL_MAP[[RQ_URINE_MODEL]]), RQ_URINE_RAW) &&
            !any(grepl("1plus", names(RQ_CLINICAL_MAP))), "RQ_CLINICAL_MAP must map 尿蛋白_2plus_pct to the 2+ rate")
  rq_write(data.frame(key = ke, urine_ge1plus_rate_pct = 100 * n1 / d1, urine_ge2plus_rate_pct = r2),
           file.path(audit, "urine_protein_1plus_vs_2plus.csv"))
  rq_assert(max(abs(e$y - e$eGFR_lt30_numerator_n)) < 1e-10 &&
            max(abs(e$offset - e$eGFR_lt30_expected_n)) < 1e-10 &&
            max(abs(e$log_offset - log(e$offset))) < 1e-10, "eGFR aliases disagree")
  # ---- uptake: the CSV column replaces the rounded legacy panel column -----------------------
  up_col <- RQ_UPTAKE; upz_col <- paste0(RQ_UPTAKE, "_z")
  rq_assert(all(c(up_col, upz_col) %in% names(b)) && all(c(up_col, upz_col) %in% names(e)),
            "Uptake columns missing")
  up <- rq_num(e[[up_col]], "uptake")
  rq_assert(max(abs(up - 100 * rq_num(e$kenshin_participants_total_n, "participants") /
                          rq_num(e$kenshin_population_40_74_n, "population"))) < 1e-8,
            "Uptake rate != participants / 2020 population x 100")
  rq_assert(max(abs(rq_z(up) - rq_num(e[[upz_col]], "uptake z"))) < 1e-8,
            "Uptake z differs from the pooled sample-SD z of the CSV rate")
  old_up <- rq_num(b[[up_col]], "legacy uptake")
  rq_assert(max(abs(up - old_up)) <= 0.005 + 1e-6, "Uptake differs from the legacy two-decimal value by more than rounding")
  rq_write(data.frame(key = ke, uptake_csv = up, uptake_legacy_rounded = old_up, difference = up - old_up),
           file.path(audit, "uptake_vs_legacy.csv"))
  # ---- assemble the model panel ---------------------------------------------------------------
  for (nm in c("二次医療圏コード", "二次医療圏名", "都道府県", "year")) b[[nm]] <- e[[nm]]
  # 旧パネルの尿蛋白1+以上（尿蛋白_1plus_pct・_z）も落とし、モデル用パネルに1+以上の値が残らないようにする
  obsolete <- c("y_original", "offset_A30_original", "y_1埋め増分", "offset_1埋め増分", "offset_B30", "HbA1c_8.0_pct_z",
                "尿蛋白_1plus_pct", "尿蛋白_1plus_pct_z")
  b <- b[, setdiff(names(b), obsolete), drop = FALSE]
  rq_assert(identical(cfg$y_policy, "legacy_round_ties_to_even"), "Unsupported response policy")
  # Row-wise audit: the legacy (1埋め) panel's y/offset are NOT used; show how the input differs.
  legacy_cols <- intersect(c("y", "offset"), names(b))
  rq_write(data.frame(key = ke, 二次医療圏名 = e[["二次医療圏名"]], year = e$year,
                      y_legacy_panel = if ("y" %in% legacy_cols) b$y else NA_real_, y_input = e$y,
                      offset_legacy_panel = if ("offset" %in% legacy_cols) b$offset else NA_real_, offset_input = e$offset),
           file.path(audit, "legacy_panel_vs_input.csv"))
  b$y_imputed_raw <- e$y
  b$y <- as.integer(round(e$y))
  for (yr in cfg$years) {
    ii <- b$year == yr
    rq_assert(abs(sum(b$y[ii]) - sum(e$eGFR_lt30_expected_n[ii])) <= 1e-3 * sum(e$eGFR_lt30_expected_n[ii]),
              paste("After rounding, annual sum y differs from sum E by more than 0.1%:", yr))
  }
  b$y_rounding_delta <- b$y - b$y_imputed_raw
  b$offset <- e$offset; b$log_offset <- e$log_offset
  b$suppression_method <- ds$id
  b$imputation_id <- ds$imputation_id
  b[[up_col]] <- up
  b[[upz_col]] <- rq_z(up)
  scaling <- list()
  for (nm in names(RQ_CLINICAL_MAP)) {
    v <- rq_num(e[[RQ_CLINICAL_MAP[[nm]]]], nm)
    if (nm != "HbA1c_8.0_pct") {          # HbA1c z is built by the engine from the companion file
      b[[nm]] <- v
      b[[paste0(nm, "_z")]] <- rq_z(v)
    }
    scaling[[nm]] <- data.frame(z_column = paste0(nm, "_z"), raw_column = RQ_CLINICAL_MAP[[nm]],
                                mean_pct = mean(v), sd_pct = sd(v), min_pct = min(v), max_pct = max(v))
  }
  scaling[["uptake"]] <- data.frame(z_column = upz_col, raw_column = up_col,
                                    mean_pct = mean(up), sd_pct = sd(up), min_pct = min(up), max_pct = max(up))
  scaling <- do.call(rbind, scaling); rownames(scaling) <- NULL
  rq_write(scaling, file.path(audit, "clinical_scaling.csv"))
  for (nm in grep("source_quality_flag$|time_interpolated$", names(e), value = TRUE)) b[[nm]] <- e[[nm]]
  rq_assert(!any(grepl("尿蛋白_1plus", names(b))), "A 1+ urine-protein covariate column is left in the model panel")
  # Wide HbA1c companion file consumed by the engine's load_panel(); no cap is applied anywhere.
  codes <- sort(unique(e[["二次医療圏コード"]]))
  hba <- data.frame(二次医療圏番号 = codes, check.names = FALSE)
  for (i in seq_along(cfg$years)) {
    d <- e[e$year == cfg$years[i], ]
    hba[[paste0("HbA1c_8.0以上_割合_", c("H30", "R1", "R2", "R3", "R4", "R5")[i])]] <-
      d$HbA1c_ge8_rate_pct[match(codes, d[["二次医療圏コード"]])]
  }
  hv <- rq_num(e$HbA1c_ge8_rate_pct, "HbA1c rate")
  hz <- (hv - mean(hv)) / sd(hv)
  hi <- hv > 4
  rq_write(data.frame(key = ke[hi], 二次医療圏名 = e[["二次医療圏名"]][hi], year = e$year[hi],
                      HbA1c_ge8_rate_pct = hv[hi], z_in_this_dataset = hz[hi],
                      eGFR_numerator = e$y[hi], offset = e$offset[hi]), file.path(audit, "hba1c_cells_gt4pct.csv"))
  rq_write(data.frame(dataset = ds$id, n = length(hv), min_pct = min(hv), max_pct = max(hv),
                      n_gt_5pct = sum(hv > 5), cap_applied = FALSE), file.path(audit, "hba1c_input_range.csv"))
  rq_write(b, file.path(dat, "spatiotemporal_bym2_data_6時点_A30.csv"))
  rq_write(hba, file.path(dat, "HbA1c_8.0以上_割合_6時点.csv"))
  rq_copy(cfg$medical, file.path(dat, "medical_access_raw_panel_6時点.csv"))
  rq_copy(cfg$beds, file.path(dat, "bed_function_panel_6時点.csv"))
  rq_copy(ds$path, file.path(dat, "NDB統一補完_BYM2期待数付_入力保存.csv"))
  rq_write(do.call(rbind, sums), file.path(audit, "annual_expected_totals.csv"))
  rounding <- b[, c("二次医療圏コード", "year", "y_imputed_raw", "y", "y_rounding_delta", "offset")]
  rq_write(rounding, file.path(audit, "response_rounding.csv"))
  rq_write(aggregate(rounding[, c("y_imputed_raw", "y", "y_rounding_delta", "offset")],
                     list(year = rounding$year), sum), file.path(audit, "response_rounding_yearly.csv"))
  flags <- grep("source_quality_flag$", names(e), value = TRUE)
  flagged <- Reduce(`|`, lapply(e[flags], function(x) !is.na(x) & nzchar(x)))
  rq_write(e[flagged, c("二次医療圏コード", "year", flags)], file.path(audit, "source_quality_flags.csv"))
  for (f in c("medical_access_raw_panel_6時点.csv", "bed_function_panel_6時点.csv")) {
    rq_assert(setequal(rq_keys(rq_read(file.path(dat, f))), ke), paste("Auxiliary keys differ:", f))
  }
  list(rows = nrow(b), fractional_rows = sum(abs(b$y_rounding_delta) > 1e-10),
       rounding_total = sum(b$y_rounding_delta), flagged_rows = sum(flagged),
       hba1c_max_pct = max(hv), hba1c_n_gt_5pct = sum(hv > 5), input_sha256 = ds$sha256)
}

rq_validate_model <- function(cfg, method_dir, engine) {
  # source only functions/setup, never top-level fitting scripts.
  Sys.setenv(A30_PROJ_DIR = method_dir, SIP_BASE_DIR = cfg$sip, RQ12_GEOJSON = cfg$geojson)
  assign("A30_SETUP_PATH", file.path(engine, "_setup_A30.R"), envir = globalenv())
  source(file.path(engine, "_setup_A30.R"), encoding = "UTF-8", local = globalenv())
  source(file.path(engine, "_registry_C.R"), encoding = "UTF-8", local = globalenv())
  # Any unexpected inference call in preflight must fail before it reaches INLA.
  assign("inla", function(...) stop("Inference is forbidden during preflight"), envir = globalenv())
  # The legacy HbA1c cap must be disabled in the isolated engine copy.
  rq_assert(any(grepl("RQ_HBA1C_CAP_DISABLED", readLines(file.path(engine, "_lib", "02_data.R"), encoding = "UTF-8"), fixed = TRUE)),
            "Engine still contains the legacy HbA1c Winsorization")
  gr <- build_graph()
  rq_assert(gr$N == 335L && !anyDuplicated(gr$gdf$sma_code) && gr$g$cc$n == 1L, "Invalid spatial nodes/connectivity")
  panel <- load_panel("eGFR30", gr$gdf, gr$N)
  d <- panel$df
  rq_keys(d)
  rq_assert(setequal(rq_code(d[["二次医療圏コード"]]), gr$gdf$sma_code), "Graph/panel area mismatch")
  registry <- build_registry_a30("eGFR30")[cfg$model_ids]
  check_registry_vars(registry, d)
  covs <- unique(unlist(lapply(registry, `[[`, "covs")))
  for (nm in c("y", "offset", covs)) rq_num(d[[nm]], nm)
  rq_assert(all(d$y >= 0 & d$y == floor(d$y) & d$offset > 0), "Invalid Poisson input")
  rq_assert(setequal(d$id_st, 1:2010) && !anyDuplicated(d$id_st), "Invalid space-time indices")
  rq_assert(identical(dim(panel$A_constr), c(340L, 2010L)) && all(panel$e_constr == 0), "Invalid constraints")
  # The values reaching the model must equal the saved dataset, whatever the row order.
  e <- rq_read(file.path(method_dir, "01_data", "NDB統一補完_BYM2期待数付_入力保存.csv"))
  m <- match(paste(d$sma_code, d$year, sep = ":"), rq_keys(e))
  rq_assert(!anyNA(m), "Model panel keys are not in the saved dataset")
  rq_assert(max(abs(d$y - as.integer(round(e$y))[m])) == 0 && max(abs(d$offset - e$offset[m])) < 1e-10,
            "Model y/E differ from the saved dataset")
  rq_assert(max(abs(d[["特定健診受診率_z"]] - rq_z(e[["特定健診受診率"]])[m])) < 1e-9 &&
            max(abs(d[["特定健診受診率"]] - e[["特定健診受診率"]][m])) < 1e-9, "Model uptake differs from the saved dataset")
  for (nm in names(RQ_CLINICAL_MAP)) {
    z <- rq_z(e[[RQ_CLINICAL_MAP[[nm]]]])[m]
    rq_assert(max(abs(d[[paste0(nm, "_z")]] - z)) < 1e-9, paste("Model clinical z differs from the saved dataset (no cap allowed):", nm))
  }
  rq_assert(paste0(RQ_URINE_MODEL, "_z") %in% covs && !any(grepl("1plus", covs)) && !any(grepl("^尿蛋白_1plus", names(d))),
            "Registry / model panel must use 尿蛋白_2plus_pct_z and contain no 1+ urine-protein column")
  rq_assert(max(abs(d[[paste0(RQ_URINE_MODEL, "_z")]] - rq_z(e[[RQ_URINE_RAW]])[m])) < 1e-9,
            "Model urine-protein z is not the z of the 2+ rate")
  for (id in names(registry)) {
    x <- cbind(intercept = 1, as.matrix(d[registry[[id]]$covs]))
    rq_assert(qr(x)$rank == ncol(x), paste("Rank-deficient design:", id))
  }
  vifs <- vif_registry(registry, d, verbose = TRUE)
  rq_write(d, file.path(method_dir, "audit", "model_ready_panel.csv"))
  clin_z <- paste0(names(RQ_CLINICAL_MAP), "_z")
  fixed_vars <- setdiff(covs, clin_z)
  fp <- rq_fingerprint(d, fixed_vars)
  rq_write(data.frame(variable = names(fp), md5 = unname(fp)), file.path(method_dir, "audit", "fixed_covariate_fingerprint.csv"))
  baseline <- do.call(rbind, lapply(c("y", "offset", covs), function(nm) {
    x <- d[[nm]]
    data.frame(variable = nm, n = length(x), mean = mean(x), sd = sd(x),
               min = min(x), q25 = unname(quantile(x, .25)), median = median(x),
               q75 = unname(quantile(x, .75)), max = max(x))
  }))
  rq_write(baseline, file.path(method_dir, "audit", "baseline_model_variables.csv"))
  saveRDS(list(registry = registry, vifs = vifs, constraints = dim(panel$A_constr),
               graph_codes = gr$gdf$sma_code), file.path(method_dir, "audit", "preflight_objects.rds"))
  # No estimation cache may appear during validation.
  caches <- list.files(file.path(method_dir, "03_outputs"), pattern = "\\.rds$", recursive = TRUE)
  rq_assert(length(caches) == 0L, "An estimation cache was unexpectedly created")
  invisible(TRUE)
}
