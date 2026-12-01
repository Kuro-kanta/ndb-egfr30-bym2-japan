# Validate ONE dataset in a fresh R process (nothing is shared between datasets).
# Arguments: <kit root> <run/check batch dir> <dataset id>
a <- commandArgs(trailingOnly = TRUE)
if (length(a) != 3L) stop("Usage: preflight_one.R <root> <batch> <dataset id>", call. = FALSE)
root <- normalizePath(a[1], winslash = "/", mustWork = TRUE)
batch <- normalizePath(a[2], winslash = "/", mustWork = TRUE)
id <- a[3]
source(file.path(root, "R", "common.R"), encoding = "UTF-8")
source(file.path(root, "config.R"), encoding = "UTF-8")
source(file.path(root, "R", "prepare.R"), encoding = "UTF-8")
cfg <- rq_config(root)
sel <- read.csv(file.path(batch, "datasets_selected.csv"), fileEncoding = "UTF-8-BOM",
                check.names = FALSE, stringsAsFactors = FALSE)
rq_assert(sum(sel$id == id) == 1L, paste("Dataset not selected for this batch:", id))
row <- sel[sel$id == id, , drop = FALSE]
dest <- file.path(batch, id)
rq_assert(!file.exists(dest), paste("Refusing to reuse an existing folder:", dest))
info <- rq_prepare(cfg, row, dest)
rq_validate_model(cfg, dest, file.path(root, "engine"))
rq_write(data.frame(dataset = id, kind = row$kind, imputation_id = row$imputation_id,
                    as.data.frame(info), status = "PREFLIGHT_PASS"),
         file.path(batch, paste0("preflight_", id, ".csv")))
cat("PREFLIGHT_PASS", id, "\n")
