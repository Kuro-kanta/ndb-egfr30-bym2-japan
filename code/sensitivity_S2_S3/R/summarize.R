# Tables S2 (priors) and S3 (Yamanashi exclusion) from the fits of ONE run. No inference here.
# Arguments: <kit root> <run batch dir>
# Baseline = the main analysis (Table 2 source: 01_全係数_ロング_eGFR30.csv of the reference run).
# Rounding follows the manuscript: RR from the 6-decimal log columns, half-up to 3 decimals, mid-line decimal point.
a <- commandArgs(trailingOnly = TRUE)
if (length(a) != 2L) stop("Usage: summarize.R <root> <batch>", call. = FALSE)
root <- normalizePath(a[1], winslash = "/", mustWork = TRUE)
batch <- normalizePath(a[2], winslash = "/", mustWork = TRUE)
source(file.path(root, "R", "common.R"), encoding = "UTF-8")
source(file.path(root, "config.R"), encoding = "UTF-8")
cfg <- rq_config(root)
suppressMessages({ library(officer); library(flextable) })

out <- file.path(batch, "results")
if (dir.exists(out)) unlink(out, recursive = TRUE)
dir.create(out)
MDOT <- "·"; ENDASH <- "–"; MINUS <- "−"; NA_ <- paste0(MDOT, MDOT)
norm <- function(x) gsub("`", "", x, fixed = TRUE)
r3 <- function(x) formatC(floor(abs(x) * 1000 + 0.5) / 1000 * sign(x), format = "f", digits = 3)
md <- function(s) gsub("(?<=[0-9])\\.(?=[0-9])", MDOT, s, perl = TRUE)
rr_txt <- function(mean, lo, hi) md(sprintf("%s (%s%s%s)", r3(exp(mean)), r3(exp(lo)), ENDASH, r3(exp(hi))))
fnum <- function(x, d = 3) md(formatC(floor(abs(x) * 10^d + 0.5) / 10^d * sign(x), format = "f", digits = d))
sup_digits <- c("0" = "⁰", "1" = "¹", "2" = "²", "3" = "³", "4" = "⁴", "5" = "⁵",
                "6" = "⁶", "7" = "⁷", "8" = "⁸", "9" = "⁹", "-" = "⁻")
sci <- function(v) {                       # smallest 1-significant-digit upper bound, e.g. 0.00027 -> 3x10^-4
  if (!is.finite(v) || v <= 0) return("0")
  e <- floor(log10(v)); m <- ceiling(v / 10^e - 1e-9)
  if (m >= 10) { m <- 1; e <- e + 1 }
  paste0(m, "×10", paste(sup_digits[strsplit(as.character(e), "")[[1]]], collapse = ""))
}
fint <- function(n) format(n, big.mark = ",", trim = TRUE)

# ---- labels (appendix wording) and order ------------------------------------------------------
LAB <- list(
  c("特定健診受診率_z", "特定健診受診率", "Specific health check-up uptake"),
  c("JADI_rank_z", "地域剥奪指標（JADI）順位", "Areal deprivation index (JADI) rank"),
  c("Bonding_SC_z", "結束型ソーシャルキャピタル", "Bonding social capital"),
  c("Bridging_SC_z", "橋渡し型ソーシャルキャピタル", "Bridging social capital"),
  c("Linking_SC_z", "連結型ソーシャルキャピタル", "Linking social capital"),
  c("nephrologists_multi_per_10k_z", "腎臓内科医師数", "Nephrologists"),
  c("hospitals_per_10k_z", "一般病院数", "General hospitals"),
  c("clinics_per_10k_z", "一般診療所数", "Clinics"),
  c("ph_nurses_per_10k_z", "行政保健師数", "Public health nurses"),
  c("HbA1c_8.0_pct_z", "HbA1c 8·0%以上割合", "HbA1c ≥8·0%"),
  c("SBP_140_pct_z", "収縮期血圧140 mmHg以上割合", "Systolic blood pressure ≥140 mm Hg"),
  c("尿蛋白_2plus_pct_z", "尿蛋白2+以上割合", "Proteinuria ≥2+"),
  c("BMI_ge25_pct_z", "BMI 25 kg/m²以上割合", "BMI ≥25 kg/m²"),
  c("ヘモグロビン_貧血_pct_z", "貧血割合", "Anaemia"),
  c("Bridging_x_phnurse", "橋渡し型SC × 行政保健師数", "Bridging social capital × public health nurses"))
VAR_ORDER <- vapply(LAB, `[`, "", 1L)
lab_ja <- setNames(vapply(LAB, `[`, "", 2L), VAR_ORDER)
lab_en <- setNames(vapply(LAB, `[`, "", 3L), VAR_ORDER)

# ---- inputs -----------------------------------------------------------------------------------
ref_all <- rq_read(rq_reference(cfg)$coef)
ref_all$variable <- norm(ref_all$variable)
tidy <- function(d, model, setting) {
  d <- d[norm(d$variable) != "(Intercept)", , drop = FALSE]
  v <- norm(d$variable)
  rq_assert(all(v %in% VAR_ORDER), paste("Unlabelled variable:", paste(setdiff(v, VAR_ORDER), collapse = ", ")))
  o <- order(match(v, VAR_ORDER))
  data.frame(model = model, setting = setting, variable = v[o], mean = d$mean[o], sd = d$sd[o], q025 = d$q025[o], q975 = d$q975[o],
             stringsAsFactors = FALSE)
}
base <- do.call(rbind, lapply(RQ_MODELS, function(m) tidy(ref_all[ref_all$model_id == m, ], m, "MAIN")))
fits_path <- function(s, m, what) file.path(batch, "sens", s, paste0(m, "_", what, ".csv"))
have <- function(s, m) file.exists(fits_path(s, m, "coef")) && file.exists(fits_path(s, m, "meta"))
load_fit <- function(s, m) tidy(rq_read(fits_path(s, m, "coef")), m, s)
meta_all <- do.call(rbind, lapply(c(RQ_PRIOR_IDS, "YAM"), function(s) do.call(rbind, lapply(RQ_MODELS, function(m)
  if (have(s, m)) rq_read(fits_path(s, m, "meta")) else NULL))))
hyper_all <- do.call(rbind, lapply(c(RQ_PRIOR_IDS, "YAM"), function(s) do.call(rbind, lapply(RQ_MODELS, function(m)
  if (file.exists(fits_path(s, m, "hyper"))) { h <- rq_read(fits_path(s, m, "hyper")); h$setting <- s; h } else NULL))))
if (!is.null(meta_all)) rq_write(meta_all, file.path(out, "fit_meta.csv"))

enrich <- function(d) {
  d$RR <- exp(d$mean); d$RR_lo <- exp(d$q025); d$RR_hi <- exp(d$q975)
  d$interval_excludes_1 <- d$q025 > 0 | d$q975 < 0
  d$text <- rr_txt(d$mean, d$q025, d$q975)
  d$label_ja <- unname(lab_ja[d$variable]); d$label_en <- unname(lab_en[d$variable])
  d
}
base <- enrich(base)
compare <- function(b, n) {
  keep <- c("model", "variable", "RR", "RR_lo", "RR_hi", "mean", "interval_excludes_1", "text")
  x <- merge(b[, keep], n[, keep],
             by = c("model", "variable"), suffixes = c("_main", "_new"))
  rq_assert(nrow(x) == nrow(b) && nrow(x) == nrow(n), "Variables differ between the main analysis and a sensitivity fit")
  x$dRR <- x$RR_new - x$RR_main
  x$sign_same <- sign(x$mean_new) == sign(x$mean_main)
  x$interval_status_same <- x$interval_excludes_1_new == x$interval_excludes_1_main
  x[order(x$model, match(x$variable, VAR_ORDER)), ]
}
agree_row <- function(cmp, model, setting) {
  c <- cmp[cmp$model == model, ]
  i <- which.max(abs(c$dRR))
  data.frame(model = model, setting = setting, n_coef = nrow(c),
             n_sign_changed = sum(!c$sign_same), n_interval_status_changed = sum(!c$interval_status_same),
             max_abs_dRR = max(abs(c$dRR)), variable_at_max = c$variable[i],
             sign_changed_vars = paste(c$variable[!c$sign_same], collapse = "; "),
             interval_status_changed_vars = paste(c$variable[!c$interval_status_same], collapse = "; "),
             stringsAsFactors = FALSE)
}
md_lines <- character()
add <- function(...) md_lines <<- c(md_lines, paste0(...))

# =================================================================================================
# Table S2
# =================================================================================================
s2_sets <- intersect(RQ_PRIOR_IDS[-1], RQ_PRIOR_IDS[vapply(RQ_PRIOR_IDS, function(s) all(vapply(RQ_MODELS, function(m) have(s, m), logical(1))), logical(1))])
s2_ok <- length(s2_sets) == length(RQ_PRIOR_IDS) - 1L
s2 <- NULL; agree2 <- NULL; s2_txt <- list(); p0_ok <- all(vapply(RQ_MODELS, function(m) have("P0", m), logical(1)))
if (length(s2_sets)) {
  long <- list(); cmps <- list(); ag <- list()
  for (m in RQ_MODELS) for (s in c("P0", s2_sets)) {
    if (!have(s, m)) next
    f <- enrich(load_fit(s, m)); long[[length(long) + 1L]] <- f
    cp <- compare(base[base$model == m, ], f); cp$setting <- s; cmps[[length(cmps) + 1L]] <- cp
    ag[[length(ag) + 1L]] <- agree_row(cp, m, s)
  }
  s2 <- rbind(base, do.call(rbind, long))
  rq_write(s2[, c("model", "setting", "variable", "label_ja", "mean", "sd", "q025", "q975", "RR", "RR_lo", "RR_hi", "interval_excludes_1", "text")],
           file.path(out, "S2_全係数_ロング.csv"))
  agree2 <- do.call(rbind, ag); cmp2 <- do.call(rbind, cmps)
  rq_write(agree2, file.path(out, "S2_一致判定.csv"))
  cmp2$label_ja <- lab_ja[cmp2$variable]
  rq_write(cmp2[, c("setting", "model", "variable", "label_ja", "RR_main", "RR_new", "dRR", "sign_same", "interval_status_same",
                    "text_main", "text_new", "RR_lo_main", "RR_hi_main", "RR_lo_new", "RR_hi_new")],
           file.path(out, "S2_主分析との差_全係数.csv"))
  chg2 <- cmp2[!cmp2$sign_same | !cmp2$interval_status_same, c("setting", "model", "variable", "label_ja", "text_main", "text_new")]
  rq_write(chg2, file.path(out, "S2_判定が変わった係数.csv"))
  # wide display tables (column P0 = Table 2 re-printed)
  for (m in RQ_MODELS) {
    w <- data.frame(variable = intersect(VAR_ORDER, base$variable[base$model == m]), stringsAsFactors = FALSE)
    w$label_ja <- lab_ja[w$variable]
    w$`P0(表2)` <- base$text[base$model == m][match(w$variable, base$variable[base$model == m])]
    for (s in s2_sets) { f <- s2[s2$model == m & s2$setting == s, ]; w[[s]] <- f$text[match(w$variable, f$variable)] }
    if (have("P0", m)) { f <- s2[s2$model == m & s2$setting == "P0", ]; w$`P0再推定(検証用)` <- f$text[match(w$variable, f$variable)] }
    rq_write(w, file.path(out, sprintf("S2_表_%s.csv", m)))
  }
  # wiring evidence: hyper-parameter posteriors must move when the variance priors move
  wire <- NULL
  if (!is.null(hyper_all) && p0_ok) {
    wire <- do.call(rbind, lapply(RQ_MODELS, function(m) {
      hp <- hyper_all[hyper_all$model_id == m, ]
      p <- grep("Precision for idarea", unique(hp$parameter), value = TRUE)[1]
      v0 <- hp$mean[hp$setting == "P0" & hp$parameter == p]
      do.call(rbind, lapply(s2_sets, function(s) {
        v <- hp$mean[hp$setting == s & hp$parameter == p]
        rel <- if (length(v) == 1L && length(v0) == 1L) abs(v - v0) / abs(v0) else NA_real_
        need_move <- s %in% c("P1", "P2", "P3")
        data.frame(model = m, setting = s, parameter = p, mean_P0 = v0, mean_setting = v, rel_diff = rel,
                   expected = if (need_move) "must differ from P0" else "may stay close to P0",
                   status = if (!need_move) "info" else if (is.finite(rel) && rel > 1e-4) "OK" else "CHECK: prior may not have been applied",
                   stringsAsFactors = FALSE)
      }))
    }))
    rq_write(wire, file.path(out, "S2_配線チェック_ハイパーパラメータ.csv"))
  }
  if (!is.null(hyper_all)) {
    hh <- hyper_all[hyper_all$setting %in% c("P0", s2_sets), c("model_id", "setting", "parameter", "mean", "q025", "q975")]
    rq_write(hh, file.path(out, "S2_ハイパーパラメータ.csv"))
  }
  # numbers for the note
  n_coef <- sum(agree2$n_coef[agree2$setting == s2_sets[1]])
  vs <- agree2[agree2$setting %in% s2_sets, ]
  n_sign <- sum(vs$n_sign_changed); n_int <- sum(vs$n_interval_status_changed)
  i <- which.max(vs$max_abs_dRR)
  max_dRR <- vs$max_abs_dRR[i]
  p0r <- agree2[agree2$setting == "P0", ]
  p0_dRR <- if (nrow(p0r)) max(p0r$max_abs_dRR) else NA_real_
  s2_txt$n_coef <- n_coef; s2_txt$n_sign <- n_sign; s2_txt$n_int <- n_int
  s2_txt$max_dRR <- max_dRR; s2_txt$max_where <- sprintf("%s・%s・%s", vs$model[i], vs$setting[i], lab_ja[vs$variable_at_max[i]])
  s2_txt$p0_dRR <- p0_dRR
  s2_txt$ok_all <- s2_ok
}

# =================================================================================================
# Table S3
# =================================================================================================
s3_ok <- all(vapply(RQ_MODELS, function(m) have("YAM", m), logical(1)))
s3_txt <- list()
if (s3_ok) {
  y3 <- do.call(rbind, lapply(RQ_MODELS, function(m) enrich(load_fit("YAM", m))))
  cmp3 <- do.call(rbind, lapply(RQ_MODELS, function(m) compare(base[base$model == m, ], y3[y3$model == m, ])))
  cmp3$crosses_1 <- !cmp3$sign_same
  cmp3$both_intervals_include_1 <- !cmp3$interval_excludes_1_main & !cmp3$interval_excludes_1_new
  rq_write(rbind(base, y3), file.path(out, "S3_全係数_ロング.csv"))
  cmp3$label_ja <- lab_ja[cmp3$variable]
  rq_write(cmp3[, c("model", "variable", "label_ja", "RR_main", "RR_new", "dRR", "sign_same", "crosses_1", "interval_status_same",
                    "both_intervals_include_1", "text_main", "text_new", "RR_lo_main", "RR_hi_main", "RR_lo_new", "RR_hi_new")],
           file.path(out, "S3_主分析との差_全係数.csv"))
  rq_write(cmp3[!cmp3$interval_status_same | cmp3$crosses_1, c("model", "variable", "label_ja", "text_main", "text_new", "crosses_1", "interval_status_same")],
           file.path(out, "S3_判定が変わった・1をまたいだ係数.csv"))
  pn <- c(C4 = "主分析モデル", C4i = "交互作用モデル")
  lab_of <- function(d) sprintf("%s・%s", pn[d$model], lab_ja[d$variable])
  for (m in RQ_MODELS) {
    w <- cmp3[cmp3$model == m, c("variable", "text_main", "text_new", "dRR")]
    w$label_ja <- lab_ja[w$variable]
    names(w) <- c("variable", "335圏(表2)", "山梨除外", "RR差(除外−335圏)", "label_ja")
    rq_write(w[, c("variable", "label_ja", "335圏(表2)", "山梨除外", "RR差(除外−335圏)")], file.path(out, sprintf("S3_表_%s.csv", m)))
  }
  i <- which.max(abs(cmp3$dRR))
  cr <- cmp3[cmp3$crosses_1, ]
  s3_txt <- list(n_coef = nrow(cmp3), n_status = sum(!cmp3$interval_status_same), max_dRR = abs(cmp3$dRR[i]),
                 max_model = cmp3$model[i], max_var = cmp3$variable[i], n_cross = nrow(cr),
                 cross_all_include1 = all(cr$both_intervals_include_1), cross_vars = paste(lab_of(cr), collapse = "、"),
                 status_vars = paste(lab_of(cmp3[!cmp3$interval_status_same, ]), collapse = "、"))
  m1 <- meta_all[meta_all$setting == "YAM", ][1, ]
  s3_txt$n_obs <- m1$n_area_years; s3_txt$n_excl <- m1$n_outcome_NA; s3_txt$y_total <- m1$y_total; s3_txt$y_excl <- m1$y_excluded
  s3_txt$pct <- 100 * m1$y_excluded / m1$y_total
  agree3 <- do.call(rbind, lapply(RQ_MODELS, function(m) agree_row(cmp3, m, "YAM")))
  agree3$n_point_estimate_crosses_1 <- vapply(RQ_MODELS, function(m) sum(cmp3$crosses_1[cmp3$model == m]), numeric(1))
  rq_write(agree3, file.path(out, "S3_一致判定.csv"))
}

# =================================================================================================
# Note texts (auto-generated)
# =================================================================================================
n2_ja <- n2_en <- n3_ja <- n3_en <- NULL
if (length(s2_txt)) {
  ok_sign <- s2_txt$n_sign == 0L; ok_int <- s2_txt$n_int == 0L
  res_ja <- if (ok_sign && ok_int) sprintf("両モデルの共変量係数%d個すべてで、符号は変わらず、信用区間が1を含むか否かも変わらなかった。", s2_txt$n_coef) else
    sprintf("符号が変わった係数は%d個、信用区間が1を含むか否かが変わった係数は%d個であった（P1〜P4・両モデルの延べ数。一覧は S2_一致判定.csv）。", s2_txt$n_sign, s2_txt$n_int)
  res_en <- if (ok_sign && ok_int) sprintf("Across the %d covariate coefficients of the two models, no sign changed and no credible interval changed in whether it included 1.", s2_txt$n_coef) else
    sprintf("%d sign change(s) and %d change(s) in whether the credible interval included 1 occurred (counted over P1-P4 and both models; see S2_一致判定.csv).", s2_txt$n_sign, s2_txt$n_int)
  rep_ja <- if (is.finite(s2_txt$p0_dRR)) sprintf("手続きの検証としてP0で再推定したところ、率比スケールで%s以内で主分析を再現した。", sci(s2_txt$p0_dRR)) else ""
  rep_en <- if (is.finite(s2_txt$p0_dRR)) sprintf("As a check of the procedure, re-estimating P0 reproduced the main analysis to within %s on the rate-ratio scale.", sci(s2_txt$p0_dRR)) else ""
  n2_ja <- paste0("各共変量1標準偏差増加あたりの率比（95%信用区間）。P0は主分析で用いた設定であり、P0列は表2を再掲している。すなわち全分散成分にペナルティ複雑度事前分布 P(σ>1)=0·01、BYM2の混合パラメータに pc(0·5, 0·5) を置いた設定である。P1・P2は分散成分の事前分布をより弱い／より強い設定（P(σ>1)=0·5、P(σ>0·5)=0·01）に置き換えたもの、P3はペナルティ複雑度族に代えて精度に対数ガンマ(1, 5×10", sup_digits[["-"]], sup_digits[["5"]], ")を置いたもの、P4は既定の事前分布に代えて標準化共変量の係数に弱情報事前分布 N(0, 1) を置いたものである。BYM2の混合パラメータはペナルティ複雑度事前分布しか受け付けないため、全設定で pc(0·5, 0·5) に固定した。",
                  res_ja, sprintf("設定間の率比の最大差は%sであった。", fnum(s2_txt$max_dRR)), rep_ja,
                  "BMI＝体格指数。BYM2＝Besag–York–Mollié。HbA1c＝ヘモグロビンA1c。JADI＝日本版地域剥奪指標。··＝該当なし。")
  n2_en <- paste0("Data are rate ratios (95% CrI) per 1 SD increase in each covariate. P0 is the setting of the main analysis and its column reproduces Table 2: penalised-complexity (PC) priors with P(sigma > 1) = 0·01 on all variance components and pc(0·5, 0·5) on the BYM2 mixing parameter. P1 and P2 replace the variance priors by a weaker (P(sigma > 1) = 0·5) and a stronger (P(sigma > 0·5) = 0·01) PC prior; P3 places a log-gamma(1, 5×10", sup_digits[["-"]], sup_digits[["5"]], ") prior on the precisions instead of the PC family; P4 places a weakly informative N(0, 1) prior on the coefficients of the standardised covariates instead of the default. The BYM2 mixing parameter accepts only a PC prior and was therefore fixed at pc(0·5, 0·5) in every setting. ",
                  gsub("0\\.", "0·", res_en), " ", sprintf("The largest difference in rate ratio between settings was %s. ", fnum(s2_txt$max_dRR)), gsub("0\\.", "0·", rep_en),
                  " BMI=body-mass index. BYM2=Besag-York-Mollié. HbA1c=glycated haemoglobin. JADI=Japan Areal Deprivation Index. ··=not applicable.")
}
if (length(s3_txt)) {
  s3_stat_ja <- if (s3_txt$n_status == 0L) "いずれの係数も信用区間が1を含むか否かは変化しなかった。" else
    sprintf("信用区間が1を含むか否かが変化した係数は%d個であった（%s）。", s3_txt$n_status, s3_txt$status_vars)
  s3_cross_ja <- if (s3_txt$n_cross == 0L) "点推定が1をまたいだ係数はなかった。" else if (s3_txt$cross_all_include1)
    sprintf("比較した%d係数のうち%dつは点推定が1をまたいだが、いずれも除外の前後とも区間は1を含む。", s3_txt$n_coef, s3_txt$n_cross) else
    sprintf("比較した%d係数のうち%dつは点推定が1をまたいだ（%s）。区間が除外の前後とも1を含むとは限らない。", s3_txt$n_coef, s3_txt$n_cross, s3_txt$cross_vars)
  s3_stat_en <- if (s3_txt$n_status == 0L) "No coefficient changed in whether its credible interval included 1." else
    sprintf("%d coefficient(s) changed in whether the credible interval included 1 (%s).", s3_txt$n_status, s3_txt$status_vars)
  s3_cross_en <- if (s3_txt$n_cross == 0L) "No point estimate crossed 1." else if (s3_txt$cross_all_include1)
    sprintf("Of the %d coefficients compared, %d point estimates crossed 1, but all of these intervals included 1 both before and after the exclusion.", s3_txt$n_coef, s3_txt$n_cross) else
    sprintf("Of the %d coefficients compared, %d point estimates crossed 1 (%s); not all intervals included 1 both before and after.", s3_txt$n_coef, s3_txt$n_cross, s3_txt$cross_vars)
  n3_ja <- paste0("各共変量1標準偏差増加あたりの率比（95%信用区間）。閾値未満と記録された数が2020年度から2021年度にかけて4·8〜12·5倍に増えた山梨県の4二次医療圏について、24地域年のアウトカムのみを欠測として扱った。空間隣接グラフ・オフセット・共変量は335圏のまま変更していないため、尤度から除かれるのは",
                  s3_txt$n_obs, "地域年のうち24地域年、", fint(s3_txt$y_total), "件のうち", fint(s3_txt$y_excl), "件（", fnum(s3_txt$pct, 1), "%）のみである。", s3_stat_ja,
                  sprintf("率比の最大差は、丸め前の値で%sで、%sの%sであった。", fnum(s3_txt$max_dRR), c(C4 = "主分析モデル", C4i = "交互作用モデル")[[s3_txt$max_model]], lab_ja[[s3_txt$max_var]]),
                  s3_cross_ja, "BMI＝体格指数。HbA1c＝ヘモグロビンA1c。JADI＝日本版地域剥奪指標。··＝該当なし（モデルに含まれない項）。")
  n3_en <- paste0("Data are rate ratios (95% CrI) per 1 SD increase in each covariate. For the four secondary medical areas of Yamanashi Prefecture, where the number recorded as below the reporting threshold rose 4·8- to 12·5-fold between fiscal 2020 and 2021, only the outcome of 24 area-years was treated as missing. The spatial adjacency graph, offsets, and covariates were left unchanged for all 335 areas, so only 24 of ",
                  s3_txt$n_obs, " area-years and ", fint(s3_txt$y_excl), " of ", fint(s3_txt$y_total), " cases (", fnum(s3_txt$pct, 1), "%) were removed from the likelihood. ", gsub("0\\.", "0·", s3_stat_en),
                  sprintf(" The largest difference in rate ratio, before rounding, was %s (%s model, %s). ", fnum(s3_txt$max_dRR), c(C4 = "main", C4i = "interaction")[[s3_txt$max_model]], lab_en[[s3_txt$max_var]]),
                  s3_cross_en, " BMI=body-mass index. HbA1c=glycated haemoglobin. JADI=Japan Areal Deprivation Index. ··=not applicable (term not in the model).")
  n3_en <- gsub("(?<=[0-9])\\.(?=[0-9])", "·", n3_en, perl = TRUE)
}
n2_en <- if (!is.null(n2_en)) gsub("(?<=[0-9])\\.(?=[0-9])", "·", n2_en, perl = TRUE)

# =================================================================================================
# Word tables (A4 landscape, 8 pt, every grid line visible, no merged cells)
# =================================================================================================
mk_ft <- function(dat, kind, headers, widths, fontname) {
  names(dat) <- paste0("c", seq_along(dat))
  ft <- flextable(dat)
  ft <- set_header_labels(ft, values = setNames(as.list(headers), names(dat)))
  ft <- font(ft, fontname = fontname, part = "all"); ft <- fontsize(ft, size = 8, part = "all")
  ft <- bold(ft, bold = TRUE, part = "header"); ft <- bold(ft, i = which(kind == "H"), j = 1, bold = TRUE, part = "body")
  ft <- align(ft, align = "left", part = "all")
  ft <- padding(ft, padding.top = 1, padding.bottom = 1, padding.left = 3, padding.right = 3, part = "all")
  ft <- line_spacing(ft, space = 1, part = "all")
  bd <- fp_border(color = "black", width = 0.5)
  ft <- border_outer(ft, part = "all", border = bd); ft <- border_inner_h(ft, part = "all", border = bd); ft <- border_inner_v(ft, part = "all", border = bd)
  for (i in seq_along(widths)) ft <- width(ft, j = i, width = widths[i])
  ft
}
cell <- function(d, m, s, v) {
  x <- d$text[d$model == m & d$setting == s & d$variable == v]
  if (length(x) == 1L) x else NA_
}
vars_m <- function(m) intersect(VAR_ORDER, base$variable[base$model == m])
panel_names <- list(ja = c(C4 = "主分析モデル", C4i = "交互作用モデル"), en = c(C4 = "Main model", C4i = "Interaction model"))
write_docx <- function(lang) {
  fontname <- if (lang == "ja") "游明朝" else "Times New Roman"
  lab <- if (lang == "ja") lab_ja else lab_en
  fp_title <- fp_text(font.family = fontname, font.size = 10, bold = TRUE)
  fp_note <- fp_text(font.family = fontname, font.size = 10)
  pp <- fp_par(text.align = "left", padding.top = 0, padding.bottom = 4, line_spacing = 1)
  doc <- read_docx()
  doc <- body_set_default_section(doc, prop_section(page_size = page_size(orient = "landscape", width = 11.69, height = 8.27),
                                                    page_margins = page_mar(top = 0.59, bottom = 0.59, left = 0.59, right = 0.59, header = 0.4, footer = 0.4)))
  first <- TRUE
  if (!is.null(s2) && s2_ok) {
    rows <- list(); kind <- character()
    for (m in RQ_MODELS) {
      rows[[length(rows) + 1L]] <- c(panel_names[[lang]][[m]], rep(NA_, 5)); kind <- c(kind, "H")
      for (v in vars_m(m)) {
        rows[[length(rows) + 1L]] <- c(unname(lab[v]), cell(s2, m, "MAIN", v), vapply(s2_sets, function(s) cell(s2, m, s, v), ""))
        kind <- c(kind, "D")
      }
    }
    dat <- as.data.frame(do.call(rbind, rows), stringsAsFactors = FALSE)
    ft <- mk_ft(dat, kind, c("", RQ_PRIOR_IDS), c(2.5, rep(1.6, 5)), fontname)
    ttl <- if (lang == "ja") "表S2：事前分布の設定を変えた場合の率比" else "Table S2: Rate ratios under alternative prior distributions"
    doc <- body_add_fpar(doc, fpar(ftext(ttl, fp_title), fp_p = pp)); doc <- body_add_flextable(doc, ft)
    doc <- body_add_fpar(doc, fpar(ftext(if (lang == "ja") n2_ja else n2_en, fp_note), fp_p = pp)); first <- FALSE
  }
  if (s3_ok) {
    if (!first) doc <- body_add_break(doc)
    vs_all <- intersect(VAR_ORDER, unique(base$variable))
    dat <- data.frame(lab = unname(lab[vs_all]), stringsAsFactors = FALSE)
    for (m in RQ_MODELS) {
      b <- base[base$model == m, ]; y <- y3[y3$model == m, ]
      dat[[paste0(m, "_a")]] <- b$text[match(vs_all, b$variable)]; dat[[paste0(m, "_b")]] <- y$text[match(vs_all, y$variable)]
    }
    dat[is.na(dat)] <- NA_
    hdr <- if (lang == "ja") c("", "主分析モデル・335圏", "主分析モデル・山梨除外", "交互作用モデル・335圏", "交互作用モデル・山梨除外") else
      c("", "Main model, all 335 areas", "Main model, Yamanashi excluded", "Interaction model, all 335 areas", "Interaction model, Yamanashi excluded")
    ft <- mk_ft(dat, rep("D", nrow(dat)), hdr, c(2.5, rep(2.0, 4)), fontname)
    ttl <- if (lang == "ja") "表S3：山梨県の4二次医療圏を除外した場合の率比" else "Table S3: Rate ratios after excluding the four secondary medical areas of Yamanashi Prefecture"
    doc <- body_add_fpar(doc, fpar(ftext(ttl, fp_title), fp_p = pp)); doc <- body_add_flextable(doc, ft)
    doc <- body_add_fpar(doc, fpar(ftext(if (lang == "ja") n3_ja else n3_en, fp_note), fp_p = pp))
  }
  f <- file.path(out, sprintf("表S2_S3_%s_%s.docx", lang, format(Sys.Date(), "%Y-%m-%d")))
  print(doc, target = f); f
}
docs <- character()
if ((!is.null(s2) && s2_ok) || s3_ok) for (lg in c("ja", "en")) docs <- c(docs, write_docx(lg))

# self-check: every displayed value has the mid-line decimal point
for (f in list.files(out, pattern = "^S[23]_表_.*\\.csv$", full.names = TRUE)) {
  d <- rq_read(f)
  bad <- grep("[0-9]\\.[0-9]", unlist(d[, grep("^P[0-4]|^335|^山梨", names(d), value = TRUE), drop = FALSE], use.names = FALSE), value = TRUE)
  rq_assert(length(bad) == 0L, paste("A displayed value lacks the mid-line decimal point in", basename(f)))
}

# =================================================================================================
# Summary for the manuscript
# =================================================================================================
add("# 感度分析（表S2・表S3）— 1埋め＋公表年齢下限 — 結果のまとめ"); add("")
if (!is.null(meta_all) && any(meta_all$mode_status != 0)) {
  bad_ms <- meta_all[meta_all$mode_status != 0, ]
  add("> ★警告: INLA の mode.status が 0 でない設定があります（結果の信頼性を確認すること）: ", paste(sprintf("%s/%s", bad_ms$setting, bad_ms$model_id), collapse = ", ")); add("")
  cat("WARNING: mode.status != 0 in:", paste(sprintf("%s/%s", bad_ms$setting, bad_ms$model_id), collapse = ", "), "\n")
}
add("- 実行フォルダ: ", basename(batch)); add("- 基準（表2）: 主分析の本実行 ", RQ_REF_RUN, "（01_全係数_ロング_eGFR30.csv の対数列から3桁・half-up）"); add("")
if (length(s2_txt)) {
  add("## 表S2（事前分布 P1〜P4）"); add("")
  add("- 比較した係数: ", s2_txt$n_coef, "個（C4 14個＋C4i 15個）× 設定"); add("- 符号が変わった係数（延べ）: ", s2_txt$n_sign)
  add("- 信用区間が1を含むか否かが変わった係数（延べ）: ", s2_txt$n_int)
  add("- 表2との率比の最大差（P1〜P4）: ", fnum(s2_txt$max_dRR), "（", s2_txt$max_where, "）")
  if (is.finite(s2_txt$p0_dRR)) add("- P0再推定が表2を再現した範囲（率比の最大差）: ", format(s2_txt$p0_dRR, digits = 3), "（", sci(s2_txt$p0_dRR), " 以内）")
  if (!s2_ok) add("- この実行ではP1〜P4の一部が完了していません（--resume で続行できます）。表S2は完全ではありません。")
  add(""); add("```"); add(paste(capture.output(print(agree2[, c("model", "setting", "n_coef", "n_sign_changed", "n_interval_status_changed", "max_abs_dRR", "variable_at_max")], row.names = FALSE)), collapse = "\n")); add("```"); add("")
  if (!is.null(wire)) { add("配線チェック（P1〜P3は分散成分の事前分布が違うので、空間精度の事後平均がP0と違うはず）:"); add(""); add("```")
    add(paste(capture.output(print(wire[, c("model", "setting", "mean_P0", "mean_setting", "rel_diff", "status")], row.names = FALSE)), collapse = "\n")); add("```"); add("") }
  if (nrow(chg2)) { add("判定が変わった係数（P0=表2 と比べて、符号または『区間が1を含むか否か』が変わったもの。境界上の可能性が高い）:"); add(""); add("```")
    add(paste(capture.output(print(chg2, row.names = FALSE)), collapse = "\n")); add("```"); add("") }
  add("脚注（日本語）:"); add(""); add("> ", n2_ja); add("")
}
if (length(s3_txt)) {
  add("## 表S3（山梨4圏除外）"); add("")
  add("- 尤度から除いたもの: ", s3_txt$n_excl, "地域年／", s3_txt$n_obs, "地域年、", fint(s3_txt$y_excl), "件／", fint(s3_txt$y_total), "件（", fnum(s3_txt$pct, 1), "%）")
  add("- 区間が1を含むか否かが変わった係数: ", s3_txt$n_status, if (nzchar(s3_txt$status_vars)) paste0("（", s3_txt$status_vars, "）") else "")
  add("- 率比の最大差（丸め前）: ", fnum(s3_txt$max_dRR), "（", s3_txt$max_model, "・", lab_ja[[s3_txt$max_var]], "）")
  add("- 点推定が1をまたいだ係数: ", s3_txt$n_cross, "／", s3_txt$n_coef, "（", s3_txt$cross_vars, "）；", if (isTRUE(s3_txt$cross_all_include1)) "いずれも除外の前後とも区間が1を含む" else "除外の前後で区間が1を含まない係数がある")
  add(""); add("脚注（日本語）:"); add(""); add("> ", n3_ja); add("")
}
add("## 注意"); add("")
add("- 区間は int.strategy=\"eb\"（ハイパーパラメータの事後モードを条件）の95%信用区間であり、主分析と同じ。")
add("- 推定は完全には再現されない（実行ごとに対数係数で最大約0·0013動く）。P0再推定の差はこの揺らぎの目安になる。")
add("- 区間の端が1.000に近い係数は、わずかな揺らぎで『1を含むか否か』が変わりうる。変化した係数が出た場合は S2_主分析との差_全係数.csv で端の値を確認すること。")
writeLines(md_lines, file.path(out, "原稿用まとめ.md"), useBytes = TRUE)
cat("SUMMARY_DONE\n", paste(docs, collapse = "\n"), "\n")
