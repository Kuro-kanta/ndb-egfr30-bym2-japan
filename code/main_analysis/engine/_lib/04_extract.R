# =============================================================================
# 04_extract.R : 推定結果の抽出（固定効果・ハイパーパラメータ・共線性診断）
# =============================================================================
# 【流用元】
#   - 係数抽出 / RR 変換 / 有意フラグ : Step8b・Step9b・病床機能 の coef_table()
#   - VIF / BKW条件数                 : 病床機能/BYM2_病床機能分解_eGFR_6時点版.R の check_vif()
#   計算内容は既存と同一。列の持ち方（ロング形式化・日本語ラベル付与）のみ拡張した。
# =============================================================================

# ---- 0. 変数名 → 日本語ラベル（対応表は 05_registry.R の VAR_LABELS）--------
var_label <- function(v) {
  lab <- rep(NA_character_, length(v))
  if (exists("VAR_LABELS")) {
    hit <- match(v, names(VAR_LABELS))
    lab[!is.na(hit)] <- unname(VAR_LABELS[hit[!is.na(hit)]])
  }
  lab[is.na(lab)] <- v[is.na(lab)]
  lab
}

# ---- 1. 情報量規準の取り出し（NULL安全）-------------------------------------
get_waic <- function(fit) {
  if (!is.null(fit$waic) && !is.null(fit$waic$waic)) as.numeric(fit$waic$waic) else NA_real_
}
get_dic <- function(fit) {
  if (!is.null(fit$dic) && !is.null(fit$dic$dic)) as.numeric(fit$dic$dic) else NA_real_
}

# ---- 2. 固定効果の抽出 -------------------------------------------------------
# extract_coefs(fit, model_def)
#   Poisson の場合は RR = exp(係数) と その95%信用区間も列に加える。
#   Gaussian の場合は係数（log-SMRスケール）のまま。
#   significant は 95%CrI が 0（Poissonでは RR=1）をまたがないかで判定する。
extract_coefs <- function(fit, model_def) {
  sf <- fit$summary.fixed
  vars <- rownames(sf)
  out <- data.frame(
    model_id    = model_def$id,
    role        = model_def$role,
    model_label = model_def$label,
    variable    = vars,
    label_ja    = var_label(vars),
    mean = round(as.numeric(sf[, "mean"]),        6),
    sd   = round(as.numeric(sf[, "sd"]),          6),
    q025 = round(as.numeric(sf[, "0.025quant"]),  6),
    q50  = round(as.numeric(sf[, "0.5quant"]),    6),
    q975 = round(as.numeric(sf[, "0.975quant"]),  6),
    stringsAsFactors = FALSE, row.names = NULL, check.names = FALSE)

  if (identical(model_def$family, "poisson")) {
    out$RR     <- round(exp(out$mean), 4)
    out$RR_lo  <- round(exp(out$q025), 4)
    out$RR_med <- round(exp(out$q50),  4)
    out$RR_hi  <- round(exp(out$q975), 4)
  }
  # 95%CrI が 0 をまたがない（＝RRの区間が1をまたがない）なら "*"
  out$significant <- ifelse(out$q025 > 0 | out$q975 < 0, "*", "")
  out
}

# ---- 3. ハイパーパラメータの抽出 ---------------------------------------------
# BYM2 の precision / phi、RW1 の precision、iid の precision、
# Gaussian の観測精度などをまとめて取り出す。
extract_hyper <- function(fit, model_def = NULL) {
  hy <- fit$summary.hyperpar
  if (is.null(hy) || nrow(hy) == 0) return(NULL)
  data.frame(
    model_id  = if (is.null(model_def)) NA_character_ else model_def$id,
    role      = if (is.null(model_def)) NA_character_ else model_def$role,
    parameter = rownames(hy),
    mean = round(as.numeric(hy[, "mean"]),       6),
    sd   = round(as.numeric(hy[, "sd"]),         6),
    q025 = round(as.numeric(hy[, "0.025quant"]), 6),
    q50  = round(as.numeric(hy[, "0.5quant"]),   6),
    q975 = round(as.numeric(hy[, "0.975quant"]), 6),
    stringsAsFactors = FALSE, row.names = NULL, check.names = FALSE)
}

# ---- 4. 共線性診断（VIF・BKW条件数）-----------------------------------------
# 病床機能スクリプトの check_vif() をそのまま流用。
#   戻り値: list(tbl = VIF表(降順), kappa = BKW条件数,
#                max_vif = 最大VIF, max_vif_var = 最大VIFの変数名)
vif_check <- function(covs, df, label = "", verbose = FALSE) {
  X <- df[, covs, drop = FALSE]
  Rmat <- cor(X, use = "pairwise.complete.obs")
  vif_vals <- diag(solve(Rmat))
  vif_tbl <- data.frame(variable = covs, VIF = round(vif_vals, 3),
                        stringsAsFactors = FALSE, row.names = NULL)
  vif_tbl <- vif_tbl[order(-vif_tbl$VIF), ]
  eig <- eigen(Rmat, only.values = TRUE)$values
  kappa_bkw <- sqrt(max(eig) / min(eig))
  if (verbose) {
    cat(sprintf("\n=== VIF・条件数: %s ===\n", label))
    cat(sprintf("  最大VIF = %.3f [%s] / BKW条件数 = %.3f [%s]\n",
                max(vif_tbl$VIF), ifelse(max(vif_tbl$VIF) < 5, "OK", "★VIF>=5"),
                kappa_bkw,        ifelse(kappa_bkw < 10, "OK", "★条件数>=10")))
    print(utils::head(vif_tbl, 6), row.names = FALSE)
  }
  list(tbl = vif_tbl, kappa = kappa_bkw,
       max_vif = max(vif_tbl$VIF), max_vif_var = vif_tbl$variable[1])
}

# ---- 5. レジストリ一括診断 ---------------------------------------------------
vif_registry <- function(registry, df, verbose = FALSE) {
  res <- list()
  for (id in names(registry)) {
    res[[id]] <- vif_check(registry[[id]]$covs, df, registry[[id]]$label, verbose = verbose)
  }
  res
}
