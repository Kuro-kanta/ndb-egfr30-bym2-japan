# Reproduce the draw-based values of the article from the shipped posterior draws (base R only; no INLA, no model fit).
#
#   Rscript --vanilla verification/reproduce_draw_based_values.R            (from the package root or from anywhere)
#
# The authors saved one set of posterior draws of the three coefficients of model C4i that define the joint
# effect of public health nurses (b_ph), bridging social capital (b_br) and their product (b_ix): 4,000 draws,
# seed 20260816, drawn by step 06 of the authors' main-analysis run and shipped as
# reference_outputs/main_analysis_run/02_one_agefloor/03_outputs/単純傾斜CrI/_事後抽出_C4i_seed20260816.csv.
# All draw-based values of the article come from these draws:
#   * the joint rate ratios of appendix Table S5 (upper block) and Figure S1   -> 22_同時効果グリッド_5x5表_eGFR30.csv
#   * the sign-reversal point of Figure 3 (-b_ph / b_ix)                         -> 14_符号反転点_eGFR30.csv
#   * the rate ratios of the four combinations and the RERI of Table S5          -> RERI/02_…csv, RERI/01_…csv
# This script recomputes them from the draws and compares them with the shipped tables (exact after the
# rounding used in the tables). A new run of the kit (00_run.R --fit --figures) draws anew from its own fit,
# so its values differ slightly from these (README, section 5).
local({
  if (!isTRUE(l10n_info()[["UTF-8"]])) stop("Run R in a UTF-8 locale (on Windows, R 4.2 or later)", call. = FALSE)
  args <- commandArgs(trailingOnly = FALSE)
  f <- sub("^--file=", "", args[grepl("^--file=", args)])
  if (!length(f)) stop("Run this file with Rscript", call. = FALSE)
  root <- dirname(dirname(normalizePath(f[1], winslash = "/", mustWork = TRUE)))
  ref  <- file.path(root, "reference_outputs", "main_analysis_run", "02_one_agefloor", "03_outputs", "単純傾斜CrI")
  reri_dir <- file.path(root, "reference_outputs", "main_analysis_run", "02_one_agefloor", "03_outputs", "RERI")
  rd   <- function(p) read.csv(p, fileEncoding = "UTF-8-BOM", check.names = FALSE, stringsAsFactors = FALSE)
  d <- read.csv(file.path(ref, "_事後抽出_C4i_seed20260816.csv"),
                colClasses = c("integer", "numeric", "numeric", "numeric"))
  stopifnot(identical(names(d), c("draw", "b_ph", "b_br", "b_ix")), nrow(d) == 4000L, !anyNA(d))
  q <- function(v) quantile(v, c(0.025, 0.5, 0.975), names = FALSE)
  results <- list()
  check <- function(what, got, want, tol = 0) {
    ok <- length(got) == length(want) && all(abs(got - want) <= tol + 1e-12)
    results[[length(results) + 1L]] <<- data.frame(check = what, n = length(want), passed = ok)
    cat(sprintf("%-4s %s\n", if (ok) "PASS" else "FAIL", what))
  }
  # (1) joint rate ratios on the 5 x 5 grid (log scale, 6 decimals; reference point: both variables at 0 SD)
  g <- rd(file.path(ref, "22_同時効果グリッド_5x5表_eGFR30.csv"))
  x <- g[["行政保健師_z"]]; z <- g[["橋渡し型SC_z"]]
  G <- cbind(x, z, x * z)
  Q <- t(apply(G %*% rbind(d$b_ph, d$b_br, d$b_ix), 1, q))
  check("Table S5 (upper block) / Figure S1: log rate ratio, median",  round(Q[, 2], 6), g$log_RR)
  check("Table S5 (upper block) / Figure S1: log rate ratio, 2.5%",    round(Q[, 1], 6), g$log_RR_lo)
  check("Table S5 (upper block) / Figure S1: log rate ratio, 97.5%",   round(Q[, 3], 6), g$log_RR_hi)
  # (2) sign-reversal point (-b_ph / b_ix), 3 decimals, and the area-years below its median
  s <- rd(file.path(ref, "14_符号反転点_eGFR30.csv"))
  cr <- q(-d$b_ph / d$b_ix)
  check("Figure 3: sign-reversal point (median, 2.5%, 97.5%)", round(c(cr[2], cr[1], cr[3]), 3),
        c(s[["中央値"]], s[["CrI下限"]], s[["CrI上限"]]))
  panel <- rd(file.path(root, "reference_outputs", "main_analysis_run", "02_one_agefloor", "01_data",
                        "spatiotemporal_bym2_data_6時点_A30.csv"))
  check("Figure 3: area-years below the median sign-reversal point", sum(panel$Bridging_SC_z < cr[2], na.rm = TRUE),
        s[["中央値未満の地域年"]])
  # (3) the four combinations (reference: nurses +1 SD, bridging +1 SD) and the RERI
  fx  <- function(a, b) d$b_ph * a + d$b_br * b + d$b_ix * a * b
  l10 <- fx(0, 1) - fx(1, 1); l01 <- fx(1, 0) - fx(1, 1); l11 <- fx(0, 0) - fx(1, 1)
  r2 <- rd(file.path(reri_dir, "02_4区分率比と層内効果_eGFR30.csv"))
  want <- r2[match(c("保健師だけ少ない（RR10）", "SCだけ少ない（RR01）", "両方少ない（RR11）"), r2[["区分"]]), ]
  got  <- rbind(q(l10), q(l01), q(l11))
  check("Table S5 (lower block): log rate ratios RR10, RR01, RR11 (median, 2.5%, 97.5%)",
        round(c(got[, 2], got[, 1], got[, 3]), 6), c(want$log_RR, want$log_RR_lo, want$log_RR_hi))
  reri <- q(exp(l11) - exp(l10) - exp(l01) + 1)
  r1 <- rd(file.path(reri_dir, "01_RERI_AP_S_乗法_eGFR30.csv"))
  w1 <- r1[r1[["指標"]] == "RERI", ]
  check("Table S5 (lower block): RERI (median, 2.5%, 97.5%)", round(c(reri[2], reri[1], reri[3]), 6),
        c(w1[["中央値"]], w1[["CrI_下限"]], w1[["CrI_上限"]]))
  res <- do.call(rbind, results)
  cat(if (all(res$passed)) "\nALL PASSED: the shipped draws reproduce the draw-based values of the article\n"
      else "\nSOME CHECKS FAILED\n")
  if (!all(res$passed)) quit(status = 1)
})
