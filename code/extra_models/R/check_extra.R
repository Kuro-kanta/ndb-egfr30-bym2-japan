# =============================================================================
# check_extra.R : 推定結果の検査（INLA を呼ばない。00_run_extra.R から別プロセスで呼ばれる）
# =============================================================================
# 1) 22本すべて：mode.status == 0、固定効果の名前がモデル定義どおり、値が有限で sd > 0、
#    推定に使われた y と E が参照実行の検査済みパネルと一致、WAIC が有限
# 2) 参照の再推定（C4・C4i）が E1 キット（2026-11-10 版では code/main_analysis＝尿蛋白2+以上）の参照実行の結果を再現しているか
#    （対数スケールで平均・区間端の差 > 0.005、または WAIC の差 > 2 なら失敗。0.001 を超えたら注意として記録）
# 3) CSV（02_全係数_ロング.csv）が推定オブジェクトと一致
# 結果: <batch>/fit/03_outputs/90_推定検査.csv と 91_参照再現.csv
# =============================================================================
a <- commandArgs(trailingOnly = TRUE)
if (length(a) != 1L) stop("Usage: check_extra.R <batch>", call. = FALSE)
batch <- normalizePath(a[1], winslash = "/", mustWork = TRUE)
here <- Sys.getenv("EXTRA_HERE"); kit <- Sys.getenv("EXTRA_KIT_ROOT")
source(file.path(here, "R", "extra_common.R"), encoding = "UTF-8")
dest <- file.path(batch, "fit")
out <- file.path(dest, "03_outputs")
norm <- function(x) gsub("`", "", x, fixed = TRUE)

defs <- ex_read(file.path(out, "00_モデル定義.csv"))
coef <- ex_read(file.path(out, "02_全係数_ロング.csv"))
ready <- ex_read(file.path(dest, "audit", "model_ready_panel.csv"))
ex_assert(nrow(defs) == 22L, "モデル定義が22本ではありません")

rows <- list()
for (i in seq_len(nrow(defs))) {
  id <- defs$id[i]
  p <- file.path(out, "_cache", sprintf("eGFR30_%s.rds", id))
  ex_assert(file.exists(p), paste("推定結果がありません:", p))
  obj <- readRDS(p)
  ex_assert(identical(obj$id, id) && !is.null(obj$fit$summary.fixed), paste("推定オブジェクトが想定と違います:", id))
  ms <- as.numeric(obj$fit$mode$mode.status)
  ex_assert(length(ms) == 1L && ms == 0, paste0("INLA の mode.status が 0 ではありません（", ms, "）: ", id))
  sf <- as.data.frame(obj$fit$summary.fixed, check.names = FALSE)
  covs <- if (!is.na(defs$covariates[i]) && nzchar(defs$covariates[i])) strsplit(defs$covariates[i], "; ", fixed = TRUE)[[1]] else character(0)
  ex_assert(setequal(norm(rownames(sf)), c("(Intercept)", covs)), paste("固定効果の名前がモデル定義と違います:", id))
  ex_assert(identical(norm(obj$covs), covs), paste("推定オブジェクトの共変量がモデル定義と違います:", id))
  ex_assert(all(is.finite(as.matrix(sf[, c("mean", "sd", "0.025quant", "0.975quant")]))) && all(sf$sd > 0),
            paste("固定効果に非有限値または sd=0:", id))
  dat <- obj$fit$.args$data
  ex_assert(!is.null(dat) && !is.null(dat$y), paste("推定オブジェクトにデータが保存されていません:", id))
  ex_assert(max(abs(sort(as.numeric(dat$y)) - sort(as.numeric(ready$y)))) == 0, paste("y が検査済みパネルと違います:", id))
  e_arg <- obj$fit$.args$E
  ex_assert(!is.null(e_arg) && max(abs(sort(as.numeric(e_arg)) - sort(as.numeric(ready$offset)))) < 1e-8,
            paste("E が検査済みパネルと違います:", id))
  w <- as.numeric(obj$fit$waic$waic)
  ex_assert(length(w) == 1L && is.finite(w), paste("WAIC が得られていません:", id))
  cc <- coef[coef$model_id == id, ]
  mm <- match(norm(rownames(sf)), norm(cc$variable))
  ex_assert(!anyNA(mm) && max(abs(cc$mean[mm] - sf$mean)) < 1e-5, paste("CSV と推定オブジェクトの係数が一致しません:", id))
  rows[[i]] <- data.frame(id = id, mode_status = ms, n_fixed = nrow(sf), WAIC = w,
                          check = "PASS: 名前・有限値・y/E・CSV一致", stringsAsFactors = FALSE)
}
ex_write(do.call(rbind, rows), file.path(out, "90_推定検査.csv"))

# ---- 参照（E1キットの主分析）の再現 ----------------------------------------------------
ref <- ex_read(file.path(batch, "reference", "01_全係数_ロング_eGFR30.csv"))
ref_mt <- ex_read(file.path(batch, "reference", "00_モデル一覧_eGFR30.csv"))
mt <- ex_read(file.path(out, "01_モデル一覧_WAIC.csv"))
rep <- do.call(rbind, lapply(EXTRA_REF_MODELS, function(mid) {
  s <- coef[coef$model_id == mid, ]; r <- ref[ref$model_id == mid, ]
  ex_assert(setequal(s$variable, r$variable), paste("参照実行と変数の集合が違います:", mid))
  k <- match(s$variable, r$variable)
  data.frame(model_id = mid, variable = s$variable, mean_extra = s$mean, mean_ref = r$mean[k],
             d_mean = s$mean - r$mean[k], d_q025 = s$q025 - r$q025[k], d_q975 = s$q975 - r$q975[k],
             excludes_1_extra = s$q025 > 0 | s$q975 < 0, excludes_1_ref = r$q025[k] > 0 | r$q975[k] < 0,
             stringsAsFactors = FALSE)
}))
dw <- vapply(EXTRA_REF_MODELS, function(mid) mt$WAIC[mt$id == mid] - ref_mt$WAIC[ref_mt$id == mid], numeric(1))
ex_write(rep, file.path(out, "91_参照再現.csv"))
mx <- max(abs(c(rep$d_mean, rep$d_q025, rep$d_q975)))
cat(sprintf("参照再現: 対数スケールの最大差 %.6f、WAIC 差 %s\n", mx, paste(sprintf("%s %+.2f", names(dw), dw), collapse = ", ")))
ex_assert(mx <= 0.005 && all(abs(dw) <= 2),
          sprintf("C4/C4i の再推定が参照実行を再現しません（最大差 %.4f、WAIC 差 %s）。入力か環境が違う可能性があります",
                  mx, paste(round(dw, 2), collapse = ", ")))
if (mx > 0.001) cat("注意: 参照との差が 0.001 を超えました（許容範囲内）。91_参照再現.csv を確認してください。\n")
if (any(rep$excludes_1_extra != rep$excludes_1_ref))
  cat("注意: 「95%CrIが1を含まない」の判定が参照と違う係数があります:",
      paste(rep$model_id, rep$variable)[rep$excludes_1_extra != rep$excludes_1_ref], "\n")
cat("ESTIMATE_CHECK_PASS\n")
