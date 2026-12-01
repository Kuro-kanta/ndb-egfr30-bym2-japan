# Sanity-check the estimates written by step 01 of ONE dataset (fresh process, no INLA call).
# Arguments: <kit root> <run batch dir> <dataset id>
# Fails (non-zero exit) if a model did not converge to a mode, has unexpected fixed-effect names, or if
# the data stored in the INLA object are not the validated model panel of this dataset.
a <- commandArgs(trailingOnly = TRUE)
if (length(a) != 3L) stop("Usage: check_fit.R <root> <batch> <dataset id>", call. = FALSE)
root <- normalizePath(a[1], winslash = "/", mustWork = TRUE)
batch <- normalizePath(a[2], winslash = "/", mustWork = TRUE)
id <- a[3]
source(file.path(root, "R", "common.R"), encoding = "UTF-8")
source(file.path(root, "config.R"), encoding = "UTF-8")
cfg <- rq_config(root)
dest <- file.path(batch, id)
pre <- readRDS(file.path(dest, "audit", "preflight_objects.rds"))
ready <- rq_read(file.path(dest, "audit", "model_ready_panel.csv"))
norm <- function(x) gsub("`", "", x, fixed = TRUE)
rows <- list()
for (mdl in cfg$model_ids) {
  p <- file.path(dest, "03_outputs", "_cache", sprintf("eGFR30_%s.rds", mdl))
  rq_assert(file.exists(p), paste("Missing estimate:", p))
  obj <- readRDS(p)
  rq_assert(identical(obj$id, mdl) && !is.null(obj$fit$summary.fixed), paste("Unexpected estimate object:", p))
  ms <- as.numeric(obj$fit$mode$mode.status)
  rq_assert(length(ms) == 1L && ms == 0, paste("INLA mode.status != 0 (", ms, "):", p))
  sf <- as.data.frame(obj$fit$summary.fixed, check.names = FALSE)
  expect <- c("(Intercept)", pre$registry[[mdl]]$covs)
  rq_assert(setequal(norm(rownames(sf)), norm(expect)),
            paste0("Fixed-effect names differ from the registry (", mdl, "): got ",
                   paste(rownames(sf), collapse = ", ")))
  rq_assert(all(is.finite(as.matrix(sf[, c("mean", "sd", "0.025quant", "0.975quant")]))) && all(sf$sd > 0),
            paste("Non-finite or zero-SD fixed effect:", p))
  dat <- obj$fit$.args$data
  status <- "skipped (no data stored in the INLA object)"
  if (!is.null(dat) && !is.null(dat$y)) {
    ys <- sort(as.numeric(dat$y)); ref <- sort(as.numeric(ready$y))
    rq_assert(length(ys) == length(ref) && max(abs(ys - ref)) == 0,
              paste("y stored in the estimate differs from this dataset's validated panel:", p))
    status <- "y matches validated panel"
    e_arg <- obj$fit$.args$E
    if (is.null(e_arg)) e_arg <- dat$E
    if (!is.null(e_arg)) {
      es <- sort(as.numeric(e_arg)); er <- sort(as.numeric(ready$offset))
      rq_assert(length(es) == length(er) && max(abs(es - er)) < 1e-8, paste("E stored in the estimate differs:", p))
      status <- "y and E match validated panel"
    }
  }
  rows[[length(rows) + 1L]] <- data.frame(dataset = id, model_id = mdl, mode_status = ms,
    n_fixed = nrow(sf), waic = if (!is.null(obj$fit$waic$waic)) as.numeric(obj$fit$waic$waic) else NA_real_,
    elapsed_sec = obj$elapsed_sec, stored_data_check = status, stringsAsFactors = FALSE)
}
rq_write(do.call(rbind, rows), file.path(batch, paste0("fitcheck_", id, ".csv")))
cat("FIT_CHECK_PASS", id, "\n")
