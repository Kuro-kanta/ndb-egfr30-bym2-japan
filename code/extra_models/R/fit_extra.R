# =============================================================================
# fit_extra.R : 追加モデル22本の定義・検査・推定（00_run_extra.R から別プロセスで呼ばれる）
# =============================================================================
# EXTRA_MODE=check : モデルの定義と入力の検査だけ（INLA は呼ばない）
# EXTRA_MODE=fit   : 検査のあと22本を推定し、03_outputs/ に CSV を書く
# 推定は E1 キットの engine（_setup_A30.R の fit_registry_a30 → _lib/03_fit.R の fit_model）をそのまま使う。
# モデル構造（BYM2＋RW1＋地域年iid）・事前分布・期待数・z化は主分析と同一で、共変量の組み合わせだけが違う。
# =============================================================================
if (!identical(Sys.getenv("RQ12_EXECUTION"), "fit")) stop("00_run_extra.R から実行してください", call. = FALSE)
kit  <- Sys.getenv("EXTRA_KIT_ROOT")
here <- Sys.getenv("EXTRA_HERE")
mode <- Sys.getenv("EXTRA_MODE")
stopifnot(nzchar(kit), nzchar(here), mode %in% c("check", "fit"))
source(file.path(here, "R", "extra_common.R"), encoding = "UTF-8")
source(file.path(kit, "R", "common.R"), encoding = "UTF-8")
source(file.path(kit, "config.R"), encoding = "UTF-8")

A30_SETUP_PATH <- file.path(kit, "engine", "_setup_A30.R")
FORCE_REFIT  <- TRUE
INLA_VERBOSE <- FALSE
ONLY_IDS <- NULL
SKIP_IDS <- NULL
source(A30_SETUP_PATH, encoding = "UTF-8", local = globalenv())
source(file.path(kit, "engine", "_registry_C.R"), encoding = "UTF-8", local = globalenv())
if (mode == "check") assign("inla", function(...) stop("検査モードでは推定しません"), envir = globalenv())
OUTCOME <- "eGFR30"
dest <- normalizePath(Sys.getenv("A30_PROJ_DIR"), winslash = "/", mustWork = TRUE)

# ---- 1. グラフとパネル（主分析と同じ関数）--------------------------------------
gr <- build_graph()
ex_assert(gr$N == 335L && gr$g$cc$n == 1L, "空間グラフが想定（335地域・連結1）と異なります")
panel <- load_panel(OUTCOME, gr$gdf, gr$N)
df <- panel$df
ex_assert(nrow(df) == 2010L && identical(dim(panel$A_constr), c(340L, 2010L)), "パネルまたは制約が想定と異なります")

# ---- 2. モデルの定義 ------------------------------------------------------------
base <- build_registry_a30(OUTCOME)[EXTRA_REF_MODELS]
pre <- readRDS(file.path(dest, "audit", "preflight_objects.rds"))
for (m in EXTRA_REF_MODELS)
  ex_assert(identical(base[[m]]$covs, pre$registry[[m]]$covs), paste("参照実行と共変量の定義が違います:", m))
covs_C4 <- base$C4$covs
ex_assert(length(covs_C4) == 14L && identical(base$C4i$covs, c(covs_C4, IX)), "C4/C4i の定義が想定と異なります")
CLIN <- CLIN_EGFR
UP <- EXTRA_URINE_VAR   # 2026-11-10: 尿蛋白2+以上
ex_assert(length(CLIN) == 5L && all(CLIN %in% covs_C4) && UP %in% CLIN, "臨床5指標の定義が想定と異なります")
BR <- "Bridging_SC_z"; PH <- "ph_nurses_per_10k_z"
ex_assert(all(c(BR, PH) %in% covs_C4) && IX == "Bridging_x_phnurse", "交互作用の変数が想定と異なります")

mk <- function(id, group, label, covs) {
  list(id = id, role = group, label = label, covs = covs, outcome = OUTCOME, family = "poisson")
}
reg <- list(
  mk("C4",    "参照",     "C4（主分析の再推定）",       covs_C4),
  mk("C4i",   "参照",     "C4i（主分析の再推定）",      c(covs_C4, IX)),
  mk("C4nu",  "臨床除外", "C4 − 尿蛋白2+以上割合",      setdiff(covs_C4, UP)),
  mk("C4inu", "臨床除外", "C4i − 尿蛋白2+以上割合",     c(setdiff(covs_C4, UP), IX)),
  mk("C4nc",  "臨床除外", "C4 − 臨床5指標",             setdiff(covs_C4, CLIN)),
  mk("C4inc", "臨床除外", "C4i − 臨床5指標",            c(setdiff(covs_C4, CLIN), IX)),
  mk("U00",   "未調整",   "共変量なし（ヌルモデル）",   character(0)))
for (k in seq_along(covs_C4)) {
  v <- covs_C4[k]
  reg[[length(reg) + 1L]] <- mk(sprintf("U%02d", k), "未調整", paste0("単変量: ", var_label(v)), v)
}
reg[[length(reg) + 1L]] <- mk("UIX", "未調整", "橋渡し型SC＋行政保健師数＋積のみ", c(BR, PH, IX))
names(reg) <- vapply(reg, `[[`, character(1), "id")
ex_assert(length(reg) == 22L && !anyDuplicated(names(reg)), "モデル数が22本ではありません")
n_cov <- vapply(reg, function(d) length(d$covs), integer(1))
ex_assert(identical(unname(n_cov), c(14L, 15L, 13L, 14L, 9L, 10L, 0L, rep(1L, 14), 3L)), "モデルごとの共変量の数が想定と異なります")
check_registry_vars(reg, df)

# ---- 3. 入力の検査：参照実行がモデルに渡した値と完全に同じか ----------------------
ready <- rq_read(file.path(dest, "audit", "model_ready_panel.csv"))
ex_assert(nrow(ready) == 2010L && setequal(ready$id_st, df$id_st), "参照実行のパネルと行が対応しません")
m <- match(df$id_st, ready$id_st)
all_covs <- unique(unlist(lapply(reg, `[[`, "covs")))
for (nm in c("y", "offset", "idarea", "idtime", all_covs)) {
  ex_assert(nm %in% names(ready), paste("参照実行のパネルに列がありません:", nm))
  a <- as.numeric(df[[nm]]); b <- as.numeric(ready[[nm]][m])
  ex_assert(all(is.finite(a)) && max(abs(a - b)) < 1e-9, paste("参照実行がモデルに渡した値と違います:", nm))
}
for (id in names(reg)) {
  x <- cbind(intercept = 1, as.matrix(df[reg[[id]]$covs]))
  ex_assert(qr(x)$rank == ncol(x), paste("計画行列がランク落ち:", id))
}
vifs <- lapply(reg, function(d) if (length(d$covs) >= 2L) vif_check(d$covs, df) else NULL)
defs <- data.frame(id = names(reg), group = vapply(reg, `[[`, character(1), "role"),
                   label = vapply(reg, `[[`, character(1), "label"), n_covs = unname(n_cov),
                   covariates = vapply(reg, function(d) paste(d$covs, collapse = "; "), character(1)),
                   max_VIF = vapply(vifs, function(v) if (is.null(v)) NA_real_ else round(v$max_vif, 3), numeric(1)),
                   BKW_kappa = vapply(vifs, function(v) if (is.null(v)) NA_real_ else round(v$kappa, 3), numeric(1)),
                   stringsAsFactors = FALSE)
save_csv_excel(defs, file.path(OUT_DIR, "00_モデル定義.csv"))
print(defs[, c("id", "group", "n_covs", "max_VIF")], row.names = FALSE)
caches <- list.files(CACHE_DIR, pattern = "\\.rds$")
ex_assert(!length(caches), "推定前なのに推定キャッシュがあります")
if (mode == "check") {
  cat("\nCHECK_PASS: 22モデルの定義・入力・計画行列の検査を通過（推定なし）\n")
  quit(save = "no", status = 0)
}

# ---- 4. 推定 ----------------------------------------------------------------------
results <- fit_registry_a30(reg, panel, gr$g)
failed <- attr(results, "failed")
ex_assert(!length(failed) && identical(names(results), names(reg)),
          paste("推定に失敗したモデル:", paste(failed, collapse = ", ")))

coef_long <- do.call(rbind, lapply(names(reg), function(id) extract_coefs(results[[id]]$fit, reg[[id]])))
hyper_long <- do.call(rbind, lapply(names(reg), function(id) extract_hyper(results[[id]]$fit, reg[[id]])))
mt <- data.frame(id = names(reg), group = defs$group, label = defs$label, n_covs = defs$n_covs,
                 WAIC = vapply(results, function(r) get_waic(r$fit), numeric(1)),
                 p_eff = vapply(results, function(r) as.numeric(r$fit$waic$p.eff), numeric(1)),
                 mode_status = vapply(results, function(r) as.numeric(r$fit$mode$mode.status), numeric(1)),
                 elapsed_sec = round(vapply(results, function(r) r$elapsed_sec, numeric(1)), 1),
                 max_VIF = defs$max_VIF, stringsAsFactors = FALSE)
save_csv_excel(mt, file.path(OUT_DIR, "01_モデル一覧_WAIC.csv"))
save_csv_excel(coef_long, file.path(OUT_DIR, "02_全係数_ロング.csv"))
save_csv_excel(hyper_long, file.path(OUT_DIR, "03_ハイパーパラメータ.csv"))
print(mt[, c("id", "WAIC", "mode_status", "elapsed_sec")], row.names = FALSE)
cat("\nFIT_DONE: 22モデル\n")
