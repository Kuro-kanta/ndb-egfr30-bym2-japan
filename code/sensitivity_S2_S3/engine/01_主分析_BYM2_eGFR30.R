# This copy is intentionally callable only from the isolated launcher.
if (!identical(Sys.getenv("RQ12_EXECUTION"), "fit")) stop("Inference disabled: use 00_run.R --fit", call.=FALSE)
if (!nzchar(Sys.getenv("A30_PROJ_DIR"))) stop("Missing isolated run directory")
.rq_batch <- dirname(normalizePath(Sys.getenv("A30_PROJ_DIR"), winslash="/", mustWork=TRUE))
for (.rq_name in c("source_manifest.csv", "prepared_manifest.csv")) {
  .rq_m <- read.csv(file.path(.rq_batch, .rq_name), check.names=FALSE, fileEncoding="UTF-8-BOM")
  stopifnot(all(file.exists(.rq_m$path)), identical(unname(tools::md5sum(.rq_m$path)), as.character(.rq_m$md5)))
}
rm(.rq_batch, .rq_m, .rq_name)
# C4 and C4i, identical registry and INLA fit functions to the established analysis.
A30_SETUP_PATH <- file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value=TRUE))), "_setup_A30.R")
FORCE_REFIT <- TRUE
INLA_VERBOSE <- FALSE
ONLY_IDS <- c("C4", "C4i")
SKIP_IDS <- NULL
source(A30_SETUP_PATH, encoding="UTF-8")
source(file.path(A30_SCRIPT_DIR, "_registry_C.R"), encoding="UTF-8")
OUTCOME <- "eGFR30"
gr <- build_graph(); gdf <- gr$gdf; g <- gr$g; N <- gr$N
panel <- load_panel(OUTCOME, gdf, N); df <- panel$df
registry <- build_registry_a30(OUTCOME)[ONLY_IDS]
check_registry_vars(registry, df)
vifs <- vif_registry(registry, df, verbose=TRUE)
results <- fit_registry_a30(registry, panel, g)
if (length(attr(results, "failed")) || !identical(names(results), names(registry))) {
  stop("C4/C4i inference incomplete; no partial success report", call.=FALSE)
}
out_rep <- write_reports(OUTCOME, registry, results, vifs, df, out_dir=OUT_DIR)
print(out_rep$model_tbl)
