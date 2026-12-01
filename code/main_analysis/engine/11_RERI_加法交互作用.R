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
# 11_RERI_加法交互作用.R  (step added on 2026-10-29)
#   Interaction between public health nurses (N) and bridging social capital (B) on the additive scale:
#   relative excess risk due to interaction (RERI), computed draw by draw from the posterior draws of step 06
#   (C4i, 4,000 draws, seed 20260816; the same draws as appendix Table S5, Figure S1 and step 10).
#
#   Levels: each variable at 0 SD (mean) and +1 SD. Both variables are associated with a lower rate, so the
#   reference is the combination with the lowest rate of the four, N +1 SD and B +1 SD, and "exposure" means
#   being at the mean (0 SD) instead of +1 SD. With f(x, z) = b_ph*x + b_br*z + b_ix*x*z:
#     RR10 = exp{f(0, 1) - f(1, 1)}   nurses at the mean only
#     RR01 = exp{f(1, 0) - f(1, 1)}   bridging social capital at the mean only
#     RR11 = exp{f(0, 0) - f(1, 1)}   both at the mean
#     RERI = RR11 - RR10 - RR01 + 1;  AP = RERI / RR11;  S = (RR11 - 1) / {(RR10 - 1) + (RR01 - 1)}
#     multiplicative = RR11 / (RR10 * RR01), identical to exp(b_ix) in every draw (used as a check)
#   The article reports RERI and the rate ratios RR10, RR01 and RR11 (appendix Table S5); AP and S are
#   written for completeness only. The RERI is the median of the draw-wise values, so it differs from the
#   value computed from the medians of the rate ratios.
#
# Input  (this run): 03_outputs/単純傾斜CrI/_事後抽出_C4i_seed20260816.csv (written by step 06)
# Output (this run): 03_outputs/RERI/01_RERI_AP_S_乗法_eGFR30.csv, 02_4区分率比と層内効果_eGFR30.csv
# =============================================================================

MODEL_ID <- "C4i"
OUTCOME  <- "eGFR30"
N_POST   <- 4000
SEED     <- 20260816
LV_HI    <- 1   # +1 SD (reference side)
LV_LO    <- 0   #  0 SD ("fewer" side)

banner <- function(txt) cat("\n", strrep("=", 78), "\n", txt, "\n", strrep("=", 78), "\n", sep = "")

A30_DIR   <- normalizePath(Sys.getenv("A30_PROJ_DIR"), winslash = "/", mustWork = TRUE)
DRAWS_CSV <- file.path(A30_DIR, "03_outputs", "単純傾斜CrI", sprintf("_事後抽出_%s_seed%d.csv", MODEL_ID, SEED))
OUT_DIR   <- file.path(A30_DIR, "03_outputs", "RERI")
OUT_FILES <- file.path(OUT_DIR, c(sprintf("01_RERI_AP_S_乗法_%s.csv", OUTCOME),
                                  sprintf("02_4区分率比と層内効果_%s.csv", OUTCOME)))
if (!file.exists(DRAWS_CSV)) stop(sprintf("[input not found] %s (run step 06 first)", DRAWS_CSV), call. = FALSE)
if (any(file.exists(OUT_FILES))) stop(sprintf("[output exists; not overwritten] %s", OUT_DIR), call. = FALSE)
dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)

save_csv_bom <- function(df, path) {   # UTF-8 with BOM, as step 06
  txt <- utils::capture.output(utils::write.csv(df, row.names = FALSE))
  raw <- c(as.raw(c(0xEF, 0xBB, 0xBF)), charToRaw(enc2utf8(paste0(paste(txt, collapse = "\n"), "\n"))))
  con <- file(path, open = "wb"); writeBin(raw, con); close(con)
  cat(sprintf("  saved: %s\n", basename(path)))
}
read_draws <- function(path, n) {
  d <- read.csv(path, colClasses = c("integer", "numeric", "numeric", "numeric"))
  if (!identical(names(d), c("draw", "b_ph", "b_br", "b_ix")) || nrow(d) != n || anyNA(d)) {
    stop(sprintf("[unexpected draws file] %s", path), call. = FALSE)
  }
  t(as.matrix(d[, c("b_ph", "b_br", "b_ix")]))
}
summ <- function(v, null) {   # median, 95% interval, posterior probability below the null value
  q <- quantile(v, c(0.025, 0.5, 0.975), names = FALSE)
  c(中央値 = q[2], CrI_下限 = q[1], CrI_上限 = q[3], P_下回る = mean(v < null))
}

banner("STEP 1 / 3  posterior draws of step 06")
B <- read_draws(DRAWS_CSV, N_POST)
cat(sprintf("  draws: %s (%d draws)\n", basename(DRAWS_CSV), ncol(B)))

banner("STEP 2 / 3  rate ratios of the four combinations (reference: nurses +1 SD, bridging +1 SD)")
f   <- function(x, z) B["b_ph", ] * x + B["b_br", ] * z + B["b_ix", ] * x * z
l10 <- f(LV_LO, LV_HI) - f(LV_HI, LV_HI)
l01 <- f(LV_HI, LV_LO) - f(LV_HI, LV_HI)
l11 <- f(LV_LO, LV_LO) - f(LV_HI, LV_HI)
RR10 <- exp(l10); RR01 <- exp(l01); RR11 <- exp(l11)
med <- c(median(l10), median(l01), median(l11))
if (any(med <= 0)) stop("[the reference is not the lowest-rate combination]", call. = FALSE)
cat(sprintf("  posterior probability that the reference is the lowest of the four: %.4f\n",
            mean(l10 > 0 & l01 > 0 & l11 > 0)))
mk <- function(区分, 保健師, SC, lv) {
  s <- summ(lv, 0)
  data.frame(区分 = 区分, 保健師_z = 保健師, 橋渡し型SC_z = SC,
             log_RR = round(s[["中央値"]], 6), log_RR_lo = round(s[["CrI_下限"]], 6),
             log_RR_hi = round(s[["CrI_上限"]], 6),
             RR = round(exp(s[["中央値"]]), 4), RR_lo = round(exp(s[["CrI_下限"]]), 4),
             RR_hi = round(exp(s[["CrI_上限"]]), 4),
             P_RR超1 = round(mean(lv > 0), 4))
}
tab2 <- rbind(
  data.frame(区分 = "参照（両方多い）", 保健師_z = LV_HI, 橋渡し型SC_z = LV_HI,
             log_RR = 0, log_RR_lo = 0, log_RR_hi = 0, RR = 1, RR_lo = 1, RR_hi = 1, P_RR超1 = NA),
  mk("保健師だけ少ない（RR10）", LV_LO, LV_HI, l10),
  mk("SCだけ少ない（RR01）",     LV_HI, LV_LO, l01),
  mk("両方少ない（RR11）",       LV_LO, LV_LO, l11),
  mk("層内効果：SC+1で保健師が少ない", NA, LV_HI, l10),
  mk("層内効果：SC 0で保健師が少ない", NA, LV_LO, f(LV_LO, LV_LO) - f(LV_HI, LV_LO)),
  mk("層内効果：保健師+1でSCが少ない", LV_HI, NA, l01),
  mk("層内効果：保健師 0でSCが少ない", LV_LO, NA, f(LV_LO, LV_LO) - f(LV_LO, LV_HI))
)
print(tab2[, c("区分", "RR", "RR_lo", "RR_hi")], row.names = FALSE)
save_csv_bom(tab2, OUT_FILES[2])

banner("STEP 3 / 3  additive (RERI, AP, S) and multiplicative scales")
RERI <- RR11 - RR10 - RR01 + 1
AP   <- RERI / RR11
den  <- (RR10 - 1) + (RR01 - 1)
S    <- (RR11 - 1) / den
MULT <- RR11 / (RR10 * RR01)
err <- max(abs(log(MULT) - B["b_ix", ]))
cat(sprintf("  check |log(multiplicative) - b_ix|, maximum: %.2e\n", err))
if (err > 1e-10) stop("[check failed: multiplicative scale differs from exp(b_ix)]", call. = FALSE)
bm <- apply(B, 1, median)
fm <- function(x, z) bm[["b_ph"]] * x + bm[["b_br"]] * z + bm[["b_ix"]] * x * z
pr10 <- exp(fm(LV_LO, LV_HI) - fm(LV_HI, LV_HI)); pr01 <- exp(fm(LV_HI, LV_LO) - fm(LV_HI, LV_HI))
pr11 <- exp(fm(LV_LO, LV_LO) - fm(LV_HI, LV_HI))
res <- rbind(
  c(指標 = "RERI", null = 0, summ(RERI, 0), 係数中央値の代入 = pr11 - pr10 - pr01 + 1),
  c(指標 = "AP",   null = 0, summ(AP, 0),   係数中央値の代入 = (pr11 - pr10 - pr01 + 1) / pr11),
  c(指標 = "S",    null = 1, summ(S, 1),    係数中央値の代入 = (pr11 - 1) / (pr10 + pr01 - 2)),
  c(指標 = "乗法（RR11/(RR10*RR01)）", null = 1, summ(MULT, 1), 係数中央値の代入 = pr11 / (pr10 * pr01))
)
res <- as.data.frame(res, stringsAsFactors = FALSE)
for (k in 2:ncol(res)) res[[k]] <- round(as.numeric(res[[k]]), 6)
res$参照 <- sprintf("保健師%+d SD・SC%+d SD（4区分で最低リスク）", LV_HI, LV_HI)
res$曝露 <- sprintf("各変数 %+d SD → %d SD（少ない）", LV_HI, LV_LO)
res$抽出 <- sprintf("%d本, seed %d（step 06 の抽出）", N_POST, SEED)
print(res[, c("指標", "中央値", "CrI_下限", "CrI_上限", "P_下回る")], row.names = FALSE)
save_csv_bom(res, OUT_FILES[1])
cat("\nDONE_11\n")
