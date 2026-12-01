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
# 12_2乗項_交互作用確認.R  (post-hoc step added on 2026-10-29; run only with 00_run.R --fit --posthoc)
#   Post-hoc check of the functional form of the interaction model C4i. Because public health nurses (N) and
#   bridging social capital (B) are correlated (r = 0.48), a curved association of either variable could be
#   absorbed by the product term N x B. C4i is therefore re-estimated with squared terms:
#     Q0 = C4i                     wiring check: must reproduce the coefficients of step 01
#                                   (stop if the largest difference of a log coefficient > 0.005, warn if > 0.002)
#     Q1 = C4i + N^2
#     Q2 = C4i + N^2 + B^2         the model used for the verdict
#   Data, priors (P0), INLA settings and random-effect part are those of the main analysis; the squared terms
#   are the squared z values. Verdict fixed before the results were seen: the interaction "remains" if the
#   95% credible interval of N x B in Q2 excludes 1. Also reported: attenuation on the log scale
#   1 - b_NB(Q) / b_NB(main); WAIC for reference only (it was unstable in the main analysis); VIF and
#   condition number of every design.
#
# Input  (this run): audit/model_ready_panel.csv, 03_outputs/01_全係数_ロング_eGFR30.csv,
#                    engine/_lib/01_graph.R (spatial graph, as in the main analysis), RQ12_GEOJSON
# Output (this run): 03_outputs/2乗項/ 00_結果まとめ.md, 01_係数_全モデル.csv, 02_交互作用の比較.csv,
#                    03_モデル診断.csv, 04_VIF.csv, 05_Q0再現照合.csv, 06_ハイパーパラメータ.csv,
#                    07_要約_Q0_Q1_Q2.rds, sessionInfo.txt
#   Runtime: about 15-20 minutes on the authors' PC (three INLA fits).
# =============================================================================

# ---- 0. 設定 ----------------------------------------------------------------
.this <- sub("^--file=", "", grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE))
ENGINE_DIR <- dirname(normalizePath(.this[1], winslash = "/", mustWork = TRUE))
PROJ_DIR <- normalizePath(Sys.getenv("A30_PROJ_DIR"), winslash = "/", mustWork = TRUE)
OUT_DIR  <- file.path(PROJ_DIR, "03_outputs", "2乗項")

PANEL_PATH   <- file.path(PROJ_DIR, "audit", "model_ready_panel.csv")
COEF_PATH    <- file.path(PROJ_DIR, "03_outputs", "01_全係数_ロング_eGFR30.csv")
GRAPH_LIB    <- file.path(ENGINE_DIR, "_lib", "01_graph.R")
GEOJSON_PATH <- Sys.getenv("RQ12_GEOJSON")

YEARS     <- 2018:2023
N_AREA_EX <- 335L
VAR_N  <- "ph_nurses_per_10k_z"
VAR_B  <- "Bridging_SC_z"
VAR_NB <- "Bridging_x_phnurse"
VAR_N2 <- "ph_nurses_sq"       # N^2（本スクリプトで作成）
VAR_B2 <- "Bridging_SC_sq"     # B^2（本スクリプトで作成）
Q0_FAIL_LOG <- 0.005
Q0_WARN_LOG <- 0.002

# 主分析と同一（engine/_lib/00_setup.R から逐語的に転記）
PC_PREC <- list(prec = list(prior = "pc.prec", param = c(1, 0.01)))
PC_BYM2 <- list(prec = list(prior = "pc.prec", param = c(1, 0.01)),
                phi  = list(prior = "pc",      param = c(0.5, 0.5)))
CTRL_INLA <- list(strategy = "adaptive", int.strategy = "eb")
# 主分析と同一（engine/_lib/03_fit.R から逐語的に転記）
BASE_RHS <- paste(
  "f(idarea, model='bym2', graph=g, scale.model=TRUE, hyper=PC_BYM2)",
  "f(idtime, model='rw1', scale.model=TRUE, hyper=PC_PREC)",
  "f(id_st,  model='iid', hyper=PC_PREC, extraconstr=list(A=A_constr, e=e_constr))",
  sep = " + ")
make_formula <- function(covs, base = BASE_RHS) {
  rhs <- base
  if (length(covs) > 0) rhs <- paste(rhs, "+", paste(sprintf("`%s`", covs), collapse = " + "))
  as.formula(paste("y ~ 1 +", rhs), env = globalenv())
}

stopf <- function(...) stop(sprintf(...), call. = FALSE)
rd    <- function(p) read.csv(p, fileEncoding = "UTF-8-BOM", check.names = FALSE, stringsAsFactors = FALSE)
wr    <- function(x, f) write.csv(x, file.path(OUT_DIR, f), row.names = FALSE, fileEncoding = "UTF-8")
norm  <- function(x) gsub("`", "", x, fixed = TRUE)
banner <- function(msg) cat(sprintf("\n==== %s  [%s] ====\n", msg, format(Sys.time(), "%H:%M:%S")))

# ---- 1. 入力・出力先の確認 ----------------------------------------------------
for (p in c(PANEL_PATH, COEF_PATH, GRAPH_LIB, GEOJSON_PATH)) {
  if (!file.exists(p)) stopf("[入力が見つかりません] %s", p)
}
dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)
if (file.exists(file.path(OUT_DIR, "01_係数_全モデル.csv"))) {
  stopf("[停止] 結果が既にあります。上書きしないため停止します: %s", OUT_DIR)
}
suppressMessages({ library(INLA); library(sf); library(spdep) })
inla.setOption(inla.mode = "compact")   # 主分析と同一（00_setup.R）
cat(sprintf("INLA %s / R %s\n", as.character(packageVersion("INLA")), getRversion()))

# INLA は日本語パスの作業ディレクトリで結果回収に失敗することがあるため、ASCII の一時フォルダで呼ぶ（00_setup.R と同じ）
INLA_WORK_DIR <- file.path(tempdir(), "inla_work")
dir.create(INLA_WORK_DIR, showWarnings = FALSE, recursive = TRUE)
if (grepl("[^ -~]", INLA_WORK_DIR)) warning("INLA の作業フォルダに非ASCII文字が含まれています: ", INLA_WORK_DIR)
with_ascii_wd <- function(expr) {
  old_wd <- getwd(); on.exit(setwd(old_wd), add = TRUE)
  setwd(INLA_WORK_DIR); force(expr)
}

# ---- 2. データ（主分析に入ったパネルをそのまま使う）---------------------------
banner("データの読み込みと照合")
df <- rd(PANEL_PATH)
df$sma_code <- sprintf("%04d", as.integer(df$sma_code))
df$year     <- as.integer(df$year)

ref <- rd(COEF_PATH)
ref <- ref[ref$model_id == "C4i", , drop = FALSE]
ref$variable <- norm(ref$variable)
COVS_C4I <- setdiff(ref$variable, "(Intercept)")
if (length(COVS_C4I) != 15L || !all(c(VAR_N, VAR_B, VAR_NB) %in% COVS_C4I)) {
  stopf("主分析の C4i の変数が想定（15変数・N/B/NxB を含む）と違います: %s", paste(COVS_C4I, collapse = ", "))
}
need <- c("sma_code", "year", "y", "offset", "idarea", "idtime", "id_st", COVS_C4I)
miss <- setdiff(need, names(df))
if (length(miss)) stopf("パネルに列がありません: %s", paste(miss, collapse = ", "))
if (nrow(df) != N_AREA_EX * length(YEARS)) stopf("パネルの行数が %d です（想定 2010）", nrow(df))
na_n <- vapply(need, function(v) sum(is.na(df[[v]])), integer(1))
if (any(na_n > 0)) stopf("欠測があります: %s", paste(names(na_n)[na_n > 0], collapse = ", "))
if (anyDuplicated(paste(df$sma_code, df$year))) stop("地域×年が重複しています", call. = FALSE)
if (max(abs(df[[VAR_NB]] - df[[VAR_B]] * df[[VAR_N]])) > 1e-9) stop("交互作用列が B×N と一致しません", call. = FALSE)

df[[VAR_N2]] <- df[[VAR_N]]^2
df[[VAR_B2]] <- df[[VAR_B]]^2
cat(sprintf("行数 %d / y 合計 %s / N: 範囲 [%.2f, %.2f] / B: 範囲 [%.2f, %.2f]\n",
            nrow(df), format(sum(df$y), big.mark = ","),
            min(df[[VAR_N]]), max(df[[VAR_N]]), min(df[[VAR_B]]), max(df[[VAR_B]])))
cat(sprintf("相関 r(N,B)=%.3f  r(N^2,NxB)=%.3f  r(B^2,NxB)=%.3f\n",
            cor(df[[VAR_N]], df[[VAR_B]]), cor(df[[VAR_N2]], df[[VAR_NB]]), cor(df[[VAR_B2]], df[[VAR_NB]])))

# ---- 3. 空間グラフと制約（主分析と同じ関数・同じ定義）-------------------------
banner("空間グラフと制約行列")
require_file <- function(path, hint) if (!file.exists(path)) stopf("[ファイルなし] %s\n  %s", path, hint)
source(GRAPH_LIB, encoding = "UTF-8")
gr <- build_graph(GEOJSON_PATH)
N_AREA <- gr$N
if (N_AREA != N_AREA_EX) stopf("地域数が %d です（想定 335）", N_AREA)
idarea <- match(df$sma_code, gr$gdf$sma_code)
idtime <- match(df$year, YEARS)
id_st  <- (idtime - 1L) * N_AREA + idarea
if (anyNA(idarea) || anyNA(idtime)) stop("地域コードまたは年が対応しません", call. = FALSE)
if (any(idarea != df$idarea) || any(idtime != df$idtime) || any(id_st != df$id_st)) {
  stop("再計算した idarea / idtime / id_st がパネルの値と一致しません", call. = FALSE)
}
T_N <- length(YEARS); NT <- N_AREA * T_N
A_year <- matrix(0, T_N, NT)
for (t in 1:T_N) A_year[t, ((t - 1) * N_AREA + 1):(t * N_AREA)] <- 1
A_region <- matrix(0, N_AREA, NT)
for (i in 1:N_AREA) A_region[i, ((1:T_N) - 1) * N_AREA + i] <- 1
A_region <- A_region[-N_AREA, , drop = FALSE]
A_constr <- rbind(A_year, A_region)
e_constr <- rep(0, nrow(A_constr))
g <- gr$g
cat(sprintf("制約 %d 本（年 %d + 地域 %d）\n", nrow(A_constr), T_N, N_AREA - 1))

# ---- 4. 共線性診断（主分析の vif_check と同じ計算）----------------------------
vif_of <- function(covs) {
  R <- cor(df[, covs, drop = FALSE])
  v <- diag(solve(R)); ev <- eigen(R, only.values = TRUE)$values
  list(tbl = data.frame(variable = covs, VIF = round(v, 3), row.names = NULL),
       max = max(v), max_var = covs[which.max(v)], kappa = sqrt(max(ev) / min(ev)))
}

# ---- 5. 推定 -----------------------------------------------------------------
MODELS <- list(
  Q0 = list(label = "C4i（主分析の再推定）",  covs = COVS_C4I),
  Q1 = list(label = "C4i + 保健師数の2乗",    covs = c(COVS_C4I, VAR_N2)),
  Q2 = list(label = "C4i + 保健師数の2乗 + 橋渡し型SCの2乗", covs = c(COVS_C4I, VAR_N2, VAR_B2))
)
KEY <- c(VAR_N, VAR_B, VAR_NB, VAR_N2, VAR_B2)

fit_one <- function(id) {
  m <- MODELS[[id]]
  banner(sprintf("%s: %s（共変量 %d）推定中", id, m$label, length(m$covs)))
  run <- function(vb) with_ascii_wd(
    inla(make_formula(m$covs), family = "poisson", data = df, E = df$offset,
         control.compute = list(waic = TRUE), control.inla = CTRL_INLA, verbose = vb))
  t0 <- Sys.time()
  fit <- tryCatch(run(FALSE), error = function(e) {
    cat(sprintf("verbose=FALSE で失敗（%s）。verbose=TRUE で再試行します\n", conditionMessage(e)))
    run(TRUE)
  })
  el <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
  ms <- as.numeric(fit$mode$mode.status)
  sf <- fit$summary.fixed; rownames(sf) <- norm(rownames(sf))
  if (!setequal(rownames(sf), c("(Intercept)", m$covs))) stopf("[%s] 固定効果の名前が想定と違います", id)
  if (!all(is.finite(as.matrix(sf[, c("mean", "sd", "0.025quant", "0.975quant")])))) stopf("[%s] 係数に非有限値があります", id)
  cat(sprintf("完了 %.1f 分 / mode.status = %s%s\n", el / 60, ms, if (ms != 0) "  ★0 ではありません（結果に注記）" else ""))
  coef <- data.frame(model = id, model_label = m$label, variable = rownames(sf),
                     mean = sf$mean, sd = sf$sd, q025 = sf[, "0.025quant"], q50 = sf[, "0.5quant"], q975 = sf[, "0.975quant"],
                     RR = exp(sf$mean), RR_lo = exp(sf[, "0.025quant"]), RR_hi = exp(sf[, "0.975quant"]),
                     CrI_excludes_1 = sf[, "0.025quant"] > 0 | sf[, "0.975quant"] < 0,
                     row.names = NULL, stringsAsFactors = FALSE)
  hy <- fit$summary.hyperpar
  hyper <- data.frame(model = id, parameter = rownames(hy), mean = hy$mean, sd = hy$sd,
                      q025 = hy[, "0.025quant"], q50 = hy[, "0.5quant"], q975 = hy[, "0.975quant"], row.names = NULL)
  mf <- fit$marginals.fixed; names(mf) <- norm(names(mf))
  vf <- vif_of(m$covs)
  waic <- if (!is.null(fit$waic$waic)) fit$waic$waic else NA_real_
  pw   <- if (!is.null(fit$waic$p.eff)) fit$waic$p.eff else NA_real_
  list(coef = coef, hyper = hyper, vif = vf,
       diag = data.frame(model = id, model_label = m$label, n_covariates = length(m$covs), mode_status = ms,
                         WAIC = waic, p_eff_WAIC = pw, elapsed_min = round(el / 60, 2),
                         max_VIF = round(vf$max, 3), max_VIF_variable = vf$max_var, BKW_kappa = round(vf$kappa, 3)),
       keep = list(summary.fixed = sf, summary.hyperpar = hy,
                   marginals.fixed = mf[intersect(KEY, names(mf))], waic = waic, mode.status = ms, covs = m$covs))
}

res <- list()
res$Q0 <- fit_one("Q0")

# ---- 6. Q0 が主分析を再現するか（ここで配線ミスを止める）-----------------------
cmp <- merge(data.frame(variable = res$Q0$coef$variable, mean_Q0 = res$Q0$coef$mean),
             data.frame(variable = ref$variable, mean_main = ref$mean), by = "variable")
if (nrow(cmp) != nrow(res$Q0$coef)) stop("Q0 と主分析で変数が一致しません", call. = FALSE)
cmp$diff_log <- cmp$mean_Q0 - cmp$mean_main
cmp <- cmp[order(-abs(cmp$diff_log)), ]
wr(cmp, "05_Q0再現照合.csv")
q0_max <- max(abs(cmp$diff_log))
cat(sprintf("Q0 と主分析: 対数係数の差の最大 = %.6f（警告 > %.3f, 停止 > %.3f）\n", q0_max, Q0_WARN_LOG, Q0_FAIL_LOG))
if (q0_max > Q0_FAIL_LOG) stopf("Q0 が主分析を再現しません（%.5f）。Q1・Q2 は推定せずに停止します", q0_max)
if (q0_max > Q0_WARN_LOG) cat("★警告: 差が通常の揺らぎ（約0.0013）より大きい\n")

res$Q1 <- fit_one("Q1")
res$Q2 <- fit_one("Q2")

# ---- 7. 出力 -----------------------------------------------------------------
banner("出力")
coef_all <- do.call(rbind, lapply(res, `[[`, "coef"))
wr(coef_all, "01_係数_全モデル.csv")
diag_all <- do.call(rbind, lapply(res, `[[`, "diag"))
diag_all$dWAIC_vs_Q0 <- diag_all$WAIC - diag_all$WAIC[diag_all$model == "Q0"]
wr(diag_all, "03_モデル診断.csv")
wr(do.call(rbind, lapply(names(res), function(k) cbind(model = k, res[[k]]$vif$tbl))), "04_VIF.csv")
wr(do.call(rbind, lapply(res, `[[`, "hyper")), "06_ハイパーパラメータ.csv")
saveRDS(lapply(res, `[[`, "keep"), file.path(OUT_DIR, "07_要約_Q0_Q1_Q2.rds"))
writeLines(capture.output(sessionInfo()), file.path(OUT_DIR, "sessionInfo.txt"), useBytes = TRUE)

b_main <- ref$mean[ref$variable == VAR_NB]
pick <- function(id, v) { x <- coef_all[coef_all$model == id & coef_all$variable == v, ]; if (nrow(x)) x else NULL }
rows <- list(data.frame(model = "主分析（表2の出所）", b_NB = b_main,
                        RR_NB = exp(b_main), RR_NB_lo = exp(ref$q025[ref$variable == VAR_NB]),
                        RR_NB_hi = exp(ref$q975[ref$variable == VAR_NB]),
                        NB_CrI_excludes_1 = ref$q975[ref$variable == VAR_NB] < 0 | ref$q025[ref$variable == VAR_NB] > 0,
                        attenuation_vs_main_pct = 0, RR_N2 = NA, RR_N2_lo = NA, RR_N2_hi = NA,
                        RR_B2 = NA, RR_B2_lo = NA, RR_B2_hi = NA))
for (id in names(res)) {
  nb <- pick(id, VAR_NB); n2 <- pick(id, VAR_N2); b2 <- pick(id, VAR_B2)
  rows[[id]] <- data.frame(model = id, b_NB = nb$mean, RR_NB = nb$RR, RR_NB_lo = nb$RR_lo, RR_NB_hi = nb$RR_hi,
                           NB_CrI_excludes_1 = nb$CrI_excludes_1,
                           attenuation_vs_main_pct = round(100 * (1 - nb$mean / b_main), 1),
                           RR_N2 = if (is.null(n2)) NA else n2$RR, RR_N2_lo = if (is.null(n2)) NA else n2$RR_lo,
                           RR_N2_hi = if (is.null(n2)) NA else n2$RR_hi,
                           RR_B2 = if (is.null(b2)) NA else b2$RR, RR_B2_lo = if (is.null(b2)) NA else b2$RR_lo,
                           RR_B2_hi = if (is.null(b2)) NA else b2$RR_hi)
}
ix <- do.call(rbind, rows); rownames(ix) <- NULL
wr(ix, "02_交互作用の比較.csv")

# ---- 8. まとめ（判定は冒頭で固定した基準のみ）----------------------------------
f3  <- function(x) ifelse(is.na(x), "—", sprintf("%.3f", x))
ci  <- function(a, lo, hi) ifelse(is.na(a), "—", sprintf("%.3f（%.3f–%.3f）", a, lo, hi))
q2 <- ix[ix$model == "Q2", ]
verdict <- if (isTRUE(q2$NB_CrI_excludes_1)) "2乗項（保健師数・橋渡し型SC）を加えても交互作用は残った" else "曲線的な関連と区別できない（Q2 で交互作用の95%CrIが1を含む）"
md <- c(
  "# 2乗項を加えた交互作用の確認（C4i）",
  "",
  sprintf("実行: %s / INLA %s", format(Sys.time(), "%Y-%m-%d %H:%M"), as.character(packageVersion("INLA"))),
  "入力: この run の audit/model_ready_panel.csv（主分析に入ったデータ）",
  "",
  "## 判定（事前に固定した基準: Q2 の 保健師×橋渡し型 の95%CrIが1を含まないか）",
  "",
  sprintf("**%s**", verdict),
  "",
  "## 保健師×橋渡し型SC の率比",
  "",
  "| モデル | 保健師×橋渡し型 RR（95%CrI） | 主分析からの弱まり（対数, %） | 保健師数^2 RR（95%CrI） | 橋渡し型^2 RR（95%CrI） |",
  "|---|---|---|---|---|",
  sprintf("| %s | %s | %s | %s | %s |", ix$model, ci(ix$RR_NB, ix$RR_NB_lo, ix$RR_NB_hi),
          ifelse(ix$model == "主分析（表2の出所）", "—", sprintf("%.1f", ix$attenuation_vs_main_pct)),
          ci(ix$RR_N2, ix$RR_N2_lo, ix$RR_N2_hi), ci(ix$RR_B2, ix$RR_B2_lo, ix$RR_B2_hi)),
  "",
  "## 診断",
  "",
  "| モデル | mode.status | 最大VIF（変数） | 条件数 | WAIC（参考） | ΔWAIC vs Q0 | 所要（分） |",
  "|---|---|---|---|---|---|---|",
  sprintf("| %s | %s | %.3f（%s） | %.2f | %.1f | %+.1f | %.1f |", diag_all$model, diag_all$mode_status,
          diag_all$max_VIF, diag_all$max_VIF_variable, diag_all$BKW_kappa, diag_all$WAIC, diag_all$dWAIC_vs_Q0, diag_all$elapsed_min),
  "",
  sprintf("Q0 と主分析の対数係数の差の最大: %.6f（停止基準 %.3f）", q0_max, Q0_FAIL_LOG),
  "",
  "## 読み方の注意",
  "",
  "- 2乗項は z 値をそのまま2乗した。保健師数単体の係数は「保健師数=平均での傾き」に意味が変わるため解釈しない。",
  "- 保健師×橋渡し型の係数は、2乗項を中心化しても変わらない。",
  "- WAIC は主分析でも不安定だったため、モデル選択には使わない。",
  "- 区間は主分析と同じ int.strategy = \"eb\" の95%信用区間。推定は完全には再現されず、対数係数で約0.0013動く。"
)
writeLines(enc2utf8(md), file.path(OUT_DIR, "00_結果まとめ.md"), useBytes = TRUE)
cat(paste(md, collapse = "\n"), "\n")
cat("\nDONE_12\n")
