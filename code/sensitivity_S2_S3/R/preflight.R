# Build and validate the isolated model input of dataset 02_one_agefloor in a fresh R process (no inference).
# Arguments: <kit root> <run/check batch dir>
# 1) rq_prepare() / rq_validate_model() are the same functions as in the main-analysis kit.
# 2) The resulting model panel must be IDENTICAL to the panel of the main-analysis run (the source of Table 2).
# 3) The 4 Yamanashi areas (24 area-years) must be present exactly as expected.
a <- commandArgs(trailingOnly = TRUE)
if (length(a) != 2L) stop("Usage: preflight.R <root> <batch>", call. = FALSE)
root <- normalizePath(a[1], winslash = "/", mustWork = TRUE)
batch <- normalizePath(a[2], winslash = "/", mustWork = TRUE)
source(file.path(root, "R", "common.R"), encoding = "UTF-8")
source(file.path(root, "config.R"), encoding = "UTF-8")
source(file.path(root, "R", "prepare.R"), encoding = "UTF-8")
cfg <- rq_config(root)
ref <- rq_reference(cfg)
ds <- rq_dataset(cfg)
dest <- file.path(batch, cfg$dataset_id)
rq_assert(!file.exists(dest), paste("Refusing to reuse an existing folder:", dest))
info <- rq_prepare(cfg, ds, dest)
rq_validate_model(cfg, dest, file.path(root, "engine"))

# ---- (2) identical to the main-analysis panel ------------------------------------------------
mine <- rq_read(file.path(dest, "audit", "model_ready_panel.csv"))
theirs <- rq_read(ref$ready)
rq_assert(identical(names(mine), names(theirs)) && nrow(mine) == nrow(theirs),
          "Model panel layout differs from the main-analysis run")
bad <- character()
for (nm in names(theirs)) {
  x <- mine[[nm]]; y <- theirs[[nm]]
  same <- if (is.numeric(x) && is.numeric(y)) {
    isTRUE(all(is.na(x) == is.na(y))) && (all(is.na(x)) || max(abs(x - y), na.rm = TRUE) <= 1e-9)
  } else identical(as.character(x), as.character(y))
  if (!same) bad <- c(bad, nm)
}
rq_assert(length(bad) == 0L, paste("Model panel differs from the main-analysis run in:", paste(bad, collapse = ", ")))
md5 <- function(p) unname(tools::md5sum(p))
same_bytes <- c(panel = identical(md5(file.path(dest, "01_data", "spatiotemporal_bym2_data_6時点_A30.csv")), md5(ref$panel)),
                hba1c = identical(md5(file.path(dest, "01_data", "HbA1c_8.0以上_割合_6時点.csv")), md5(ref$hba)),
                ready = identical(md5(file.path(dest, "audit", "model_ready_panel.csv")), md5(ref$ready)))
rq_write(data.frame(item = names(same_bytes), identical_bytes = unname(same_bytes), values_identical = TRUE),
         file.path(dest, "audit", "identical_to_main_analysis.csv"))

# ---- (3) the Yamanashi rows ------------------------------------------------------------------
code <- sprintf("%04d", as.integer(mine[["sma_code"]]))
rows <- code %in% RQ_YAM_CODES
rq_assert(sum(rows) == RQ_YAM_EXPECT_ROWS && setequal(unique(code[rows]), RQ_YAM_CODES) &&
          all(table(code[rows]) == 6L), "Yamanashi rows are not 4 areas x 6 years")
nm_col <- grep("二次医療圏名", names(mine), value = TRUE)[1]
yam <- data.frame(sma_code = code[rows], area = mine[[nm_col]][rows], year = mine$year[rows],
                  y = mine$y[rows], offset_E = mine$offset[rows], stringsAsFactors = FALSE)
rq_write(yam, file.path(dest, "audit", "yamanashi_rows.csv"))
rq_write(data.frame(n_area_years = nrow(mine), n_excluded = sum(rows),
                    y_total = sum(mine$y), y_excluded = sum(mine$y[rows]),
                    pct_excluded = 100 * sum(mine$y[rows]) / sum(mine$y)),
         file.path(dest, "audit", "yamanashi_summary.csv"))
rq_write(data.frame(dataset = cfg$dataset_id, kind = ds$kind, imputation_id = ds$imputation_id,
                    as.data.frame(info), status = "PREFLIGHT_PASS"),
         file.path(batch, paste0("preflight_", cfg$dataset_id, ".csv")))
cat("PREFLIGHT_PASS", cfg$dataset_id, "\n")
