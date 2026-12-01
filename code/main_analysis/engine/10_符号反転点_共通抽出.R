# This copy is intentionally callable only from the isolated launcher.
if (!identical(Sys.getenv("RQ12_EXECUTION"), "fit")) stop("Inference disabled: use 00_run.R --fit", call.=FALSE)
if (!nzchar(Sys.getenv("A30_PROJ_DIR"))) stop("Missing isolated run directory")
.rq_batch <- dirname(normalizePath(Sys.getenv("A30_PROJ_DIR"), winslash="/", mustWork=TRUE))
for (.rq_name in c("source_manifest.csv", "prepared_manifest.csv")) {
  .rq_m <- read.csv(file.path(.rq_batch, .rq_name), check.names=FALSE, fileEncoding="UTF-8-BOM")
  stopifnot(all(file.exists(.rq_m$path)), identical(unname(tools::md5sum(.rq_m$path)), as.character(.rq_m$md5)))
}
rm(.rq_batch, .rq_m, .rq_name)
# =============================================================================
# 10_符号反転点_共通抽出.R  (step added on 2026-10-29)
#   Sign-reversal point of the nurse rate ratio: the level of bridging social capital (z) at which the
#   rate ratio per 1 SD of public health nurses crosses 1, i.e. -b_ph / b_ix.
#   It is computed from the posterior draws that step 06 saved (C4i, 4,000 draws, seed 20260816), so that
#   the sign-reversal point (Figure 3), the joint rate ratios (appendix Table S5, Figure S1) and the RERI
#   (step 11) all come from the same draws. Step 04 no longer samples for this (its section 6-3 is off).
#   No model is fitted and no new draw is taken here.
#
# Input  (this run): 03_outputs/単純傾斜CrI/_事後抽出_C4i_seed20260816.csv   (written by step 06)
#                    01_data/spatiotemporal_bym2_data_6時点_A30.csv           (Bridging_SC_z)
# Output (this run): 03_outputs/単純傾斜CrI/14_符号反転点_eGFR30.csv          (read by step 05, Figure 3)
#   Columns as before: model_id, 中央値 (median), CrI下限 / CrI上限 (2.5% / 97.5% quantiles),
#   区間が0をまたぐ (interval contains 0), 中央値未満の地域年 (area-years below the median), 割合 (their share).
# =============================================================================

MODEL_ID <- "C4i"
OUTCOME  <- "eGFR30"
N_POST   <- 4000
SEED     <- 20260816

banner <- function(txt) cat("\n", strrep("=", 78), "\n", txt, "\n", strrep("=", 78), "\n", sep = "")

A30_DIR    <- normalizePath(Sys.getenv("A30_PROJ_DIR"), winslash = "/", mustWork = TRUE)
CSV_DIR    <- file.path(A30_DIR, "03_outputs", "単純傾斜CrI")
DRAWS_CSV  <- file.path(CSV_DIR, sprintf("_事後抽出_%s_seed%d.csv", MODEL_ID, SEED))
PANEL_PATH <- file.path(A30_DIR, "01_data", "spatiotemporal_bym2_data_6時点_A30.csv")
OUT_PATH   <- file.path(CSV_DIR, sprintf("14_符号反転点_%s.csv", OUTCOME))
for (p in c(DRAWS_CSV, PANEL_PATH)) {
  if (!file.exists(p)) stop(sprintf("[input not found] %s (run step 06 first)", p), call. = FALSE)
}
if (file.exists(OUT_PATH)) stop(sprintf("[output exists; not overwritten] %s", OUT_PATH), call. = FALSE)

# Same file format as step 04 (UTF-8 with BOM, write.table)
save_csv_excel <- function(x, path) {
  con <- file(path, open = "wb"); writeBin(as.raw(c(0xEF, 0xBB, 0xBF)), con); close(con)
  suppressWarnings(write.table(x, file = path, sep = ",", row.names = FALSE, col.names = TRUE,
                               qmethod = "double", fileEncoding = "UTF-8", append = TRUE))
}
read_draws <- function(path, n) {
  d <- read.csv(path, colClasses = c("integer", "numeric", "numeric", "numeric"))
  if (!identical(names(d), c("draw", "b_ph", "b_br", "b_ix")) || nrow(d) != n || anyNA(d)) {
    stop(sprintf("[unexpected draws file] %s", path), call. = FALSE)
  }
  t(as.matrix(d[, c("b_ph", "b_br", "b_ix")]))   # 3 x n, row names b_ph, b_br, b_ix
}

banner("STEP 1 / 2  posterior draws of step 06")
B <- read_draws(DRAWS_CSV, N_POST)
cat(sprintf("  draws: %s (%d draws)\n", basename(DRAWS_CSV), ncol(B)))

banner("STEP 2 / 2  sign-reversal point (-b_ph / b_ix)")
panel <- read.csv(PANEL_PATH, fileEncoding = "UTF-8", check.names = FALSE, stringsAsFactors = FALSE)
if (!"Bridging_SC_z" %in% names(panel)) stop("[column Bridging_SC_z missing in the panel]", call. = FALSE)
bz <- as.numeric(panel$Bridging_SC_z)
cross <- -B["b_ph", ] / B["b_ix", ]
q <- quantile(cross, c(0.025, 0.5, 0.975), na.rm = TRUE)
n_below <- sum(bz < q[[2]], na.rm = TRUE)
out <- data.frame(
  model_id = MODEL_ID, 中央値 = round(q[[2]], 3),
  CrI下限 = round(q[[1]], 3), CrI上限 = round(q[[3]], 3),
  区間が0をまたぐ = if (q[[1]] < 0 && q[[3]] > 0) "はい" else "いいえ",
  中央値未満の地域年 = n_below,
  割合 = sprintf("%.1f%%", 100 * n_below / nrow(panel)),
  stringsAsFactors = FALSE)
print(out, row.names = FALSE)
cat(sprintf("  draws with b_ix > 0: %d / %d\n", sum(B["b_ix", ] > 0), ncol(B)))
save_csv_excel(out, OUT_PATH)
cat(sprintf("  saved: %s\n", OUT_PATH))
cat("\nDONE_10\n")
