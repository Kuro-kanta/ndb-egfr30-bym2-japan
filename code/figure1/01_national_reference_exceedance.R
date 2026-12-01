# =============================================================================
# 01_全国平均基準の超過確率.R   (2026-11-04)
#   図1（E1主分析、共変量なしS4: BYM2 + RW1 + Type I交互作用）の超過確率を
#   「全国平均」を基準に計算し直す。
#
#   現行:   RR_i = exp(u_i)        … u_i は335圏の単純平均0の制約 → 基準は「平均的な1圏」
#   本計算: RR_i = exp(alpha + u_i) … 期待数は年ごとに ΣE = Σy（全国の率で内部標準化）
#                                      なので alpha + u_i = 0 が全国平均。
#           時間項(RW1)と交互作用は年方向の和ゼロ制約があるため、
#           alpha + u_i は「6年平均の圏の対数相対リスク」に一致する。
#   方法:   S4 を同じデータ・同じ設定で再推定し、INLA の線形結合(lincomb)で
#           alpha + u_i の事後周辺分布を直接得る（近似なし）。
#   検証:   再推定の u_i が保存済みS4（キャッシュ）と一致し、現行分類199/37/99を再現すること。
#   既存の run フォルダ・原稿・図表は一切書き換えない。出力はこのフォルダの 02_出力/ のみ。
# -----------------------------------------------------------------------------
# Repository version (2026-12-02). Figure 1 of the article (national-average reference).
#   Rscript --vanilla code/figure1/01_national_reference_exceedance.R [<main run folder>] [<output folder>]
#   <main run folder>: a COMPLETED run of code/main_analysis (code/main_analysis/runs/<timestamp>);
#                      default reference_outputs/main_analysis_run (the authors' run)
#   <output folder>:   default code/figure1/outputs (must not contain results yet)
# Re-fits the covariate-free model S4 (the structure of Figure 1) on the model panel of that run and obtains
# alpha + u_i with INLA linear combinations. Check: the area-average classification ("現行") must reproduce
# the step-02 output of the same run (03_outputs/Fig1_A30/01_超過確率_RR中央値_eGFR30_A30.csv).
# The comparison with the cached S4 fit is done only if the cache (.rds) exists (it is not shipped).
# =============================================================================
suppressMessages({ library(INLA); library(sf); library(spdep) })

HERE <- local({
  a <- commandArgs(trailingOnly = FALSE); f <- sub("^--file=", "", a[grep("^--file=", a)])
  if (length(f)) dirname(normalizePath(f, winslash = "/")) else getwd()
})
ROOT <- normalizePath(file.path(HERE, "..", ".."), winslash = "/", mustWork = TRUE)
ARGS <- commandArgs(trailingOnly = TRUE)
RUN_ROOT <- normalizePath(if (length(ARGS) >= 1L) ARGS[1] else file.path(ROOT, "reference_outputs", "main_analysis_run"),
                          winslash = "/", mustWork = TRUE)
st <- readLines(file.path(RUN_ROOT, "STATUS.txt"), warn = FALSE, encoding = "UTF-8")[1]
if (!grepl("^COMPLETED", sub("^\ufeff", "", st))) stop("STATUS が COMPLETED の実行だけを使えます: ", st)
OUT <- if (length(ARGS) >= 2L) ARGS[2] else file.path(HERE, "outputs")
if (file.exists(file.path(OUT, "01_全国平均基準_335圏.csv")))
  stop("結果が既にあります。上書きしないため停止します: ", OUT)
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)

KIT  <- ROOT   # repository root (engine: code/main_analysis/engine)
RUN  <- file.path(RUN_ROOT, "02_one_agefloor")
DATA_PATH    <- file.path(RUN, "01_data", "spatiotemporal_bym2_data_6時点_A30.csv")
GEOJSON_PATH <- file.path(ROOT, "data", "geo", "sma_boundaries.geojson")
S4_CACHE     <- file.path(RUN, "03_outputs", "Fig1_A30", "_cache", "eGFR30_S4_bym2_rw1_int.rds")
CUR_CSV      <- file.path(RUN, "03_outputs", "Fig1_A30", "01_超過確率_RR中央値_eGFR30_A30.csv")
for (p in c(DATA_PATH, GEOJSON_PATH, CUR_CSV)) stopifnot(file.exists(p))
cat("入力:\n ", DATA_PATH, "\n ", GEOJSON_PATH, "\n ", S4_CACHE, "\n")

# ---- 主分析と同一の設定（engine/_lib/00_setup.R から逐語）-------------------
PC_PREC <- list(prec = list(prior = "pc.prec", param = c(1, 0.01)))
PC_BYM2 <- list(prec = list(prior = "pc.prec", param = c(1, 0.01)),
                phi  = list(prior = "pc",      param = c(0.5, 0.5)))
CTRL_INLA <- list(strategy = "adaptive", int.strategy = "eb")
require_file <- function(path, hint) stopifnot(file.exists(path))
source(file.path(KIT, "code", "main_analysis", "engine", "_lib", "01_graph.R"), encoding = "UTF-8")

gr <- build_graph(GEOJSON_PATH); gdf <- gr$gdf; N <- gr$N; g <- gr$g
YEARS <- 2018:2023; T <- length(YEARS); NT <- N * T
A_year <- matrix(0, T, NT)
for (t in 1:T) A_year[t, ((t - 1) * N + 1):(t * N)] <- 1
A_region <- matrix(0, N, NT)
for (i in 1:N) A_region[i, ((1:T) - 1) * N + i] <- 1
A_region <- A_region[-N, , drop = FALSE]
A_constr <- rbind(A_year, A_region); e_constr <- rep(0, nrow(A_constr))

df1 <- read.csv(DATA_PATH, fileEncoding = "UTF-8", check.names = FALSE)
code_col <- grep("二次医療圏コード", names(df1), value = TRUE)[1]
df1$sma_code <- sprintf("%04d", as.integer(df1[[code_col]]))
df1$idarea <- match(df1$sma_code, gdf$sma_code)
df1$idtime <- match(df1$year, YEARS)
df1$id_st  <- (df1$idtime - 1L) * N + df1$idarea
df1$y <- as.integer(round(df1$y))
stopifnot(nrow(df1) == NT, all(!is.na(df1$idarea)), all(df1$offset > 0))
chk <- aggregate(cbind(y, offset) ~ year, data = df1, FUN = sum)
cat("年ごとの Σy / ΣE（1なら全国平均＝基準1）:\n"); print(transform(chk, ratio = round(y / offset, 6)))

# ---- S4 再推定 + 線形結合 alpha + u_i ----------------------------------------
lc <- inla.make.lincombs(`(Intercept)` = rep(1, N), idarea = diag(N))
names(lc) <- sprintf("nat_%03d", 1:N)
form <- y ~ 1 + f(idarea, model = 'bym2', graph = g, scale.model = TRUE, hyper = PC_BYM2) +
  f(idtime, model = 'rw1', scale.model = TRUE, hyper = PC_PREC) +
  f(id_st, model = 'iid', hyper = PC_PREC, extraconstr = list(A = A_constr, e = e_constr))
wd <- file.path(tempdir(), "inla_work"); dir.create(wd, showWarnings = FALSE)
old <- setwd(wd)
t0 <- Sys.time()
cat("\nS4 を再推定中（4〜6分）...\n")
fit <- inla(form, family = "poisson", data = df1, E = df1$offset, lincomb = lc,
            control.compute = list(waic = TRUE), control.inla = CTRL_INLA, verbose = FALSE)
setwd(old)
cat(sprintf("完了（%.0f秒）WAIC=%.1f\n", as.numeric(difftime(Sys.time(), t0, units = "secs")), fit$waic$waic))

# ---- 検証: 保存済みS4との一致 -------------------------------------------------
if (file.exists(S4_CACHE)) {
  cached <- readRDS(S4_CACHE)$fit
  d_u   <- max(abs(fit$summary.random$idarea$mean[1:N] - cached$summary.random$idarea$mean[1:N]))
  d_int <- abs(fit$summary.fixed["(Intercept)", "mean"] - cached$summary.fixed["(Intercept)", "mean"])
  d_waic <- abs(fit$waic$waic - cached$waic$waic)
} else {
  d_u <- d_int <- d_waic <- NA_real_   # the cached fit is not shipped with the repository
}
cat(sprintf("保存済みS4との差: u_i事後平均 最大%.2e / 切片 %.2e / WAIC %.3f\n", d_u, d_int, d_waic))

# ---- 超過確率 -----------------------------------------------------------------
cls <- function(p) ifelse(p > 0.8, "上回る", ifelse(p < 0.2, "下回る", "中間"))
mu  <- fit$marginals.random$idarea[1:N]
mn  <- fit$marginals.lincomb.derived[names(lc)]
q   <- function(m, p) vapply(m, function(mm) exp(inla.qmarginal(p, mm)), numeric(1))
ex  <- function(m) vapply(m, function(mm) 1 - inla.pmarginal(0, mm), numeric(1))

cur <- read.csv(CUR_CSV, colClasses = c(sma_code = "character"), fileEncoding = "UTF-8-BOM")
agg <- aggregate(cbind(y, offset) ~ sma_code, data = df1, FUN = sum)
info <- unique(df1[, c("sma_code", "二次医療圏名", "都道府県")])
res <- data.frame(sma_code = gdf$sma_code, stringsAsFactors = FALSE)
res <- merge(res, info, by = "sma_code", sort = FALSE)
res <- res[match(gdf$sma_code, res$sma_code), ]
res$y_6年計 <- agg$y[match(res$sma_code, agg$sma_code)]
res$E_6年計 <- round(agg$offset[match(res$sma_code, agg$sma_code)], 2)
res$粗SMR   <- round(res$y_6年計 / res$E_6年計, 4)
res$現行_超過確率 <- round(ex(mu), 4)
res$現行_RR中央値 <- round(q(mu, .5), 4)
res$現行_分類     <- cls(res$現行_超過確率)
res$全国_超過確率 <- round(ex(mn), 4)
res$全国_RR中央値 <- round(q(mn, .5), 4)
res$全国_RR下限95 <- round(q(mn, .025), 4)
res$全国_RR上限95 <- round(q(mn, .975), 4)
res$全国_分類     <- cls(res$全国_超過確率)

# 現行CSVの再現確認
m <- match(res$sma_code, sprintf("%04d", as.integer(cur$sma_code)))
rep_class <- mean(res$現行_分類 == c(hot = "上回る", mid = "中間", cold = "下回る")[cur$class[m]])
rep_exc   <- max(abs(res$現行_超過確率 - cur$exc_prob[m]))
cat(sprintf("現行CSVとの一致: 分類一致率 %.4f / 超過確率の最大差 %.4f\n", rep_class, rep_exc))
if (rep_class < 1 || rep_exc > 0.01)
  stop("The area-average classification does not reproduce the step-02 output of the run (check failed)")

write.csv(res, file.path(OUT, "01_全国平均基準_335圏.csv"), row.names = FALSE, fileEncoding = "UTF-8")

# ---- 要約 ---------------------------------------------------------------------
lv <- c("上回る", "中間", "下回る")
cnt <- data.frame(分類 = lv,
                  現行 = as.integer(table(factor(res$現行_分類, lv))),
                  全国平均基準 = as.integer(table(factor(res$全国_分類, lv))))
cnt$現行_pct <- round(100 * cnt$現行 / N, 1); cnt$全国_pct <- round(100 * cnt$全国平均基準 / N, 1)
sumrr <- function(x) c(中央値 = median(x), Q1 = unname(quantile(x, .25)), Q3 = unname(quantile(x, .75)), 最小 = min(x), 最大 = max(x))
rr <- rbind(現行 = sumrr(res$現行_RR中央値), 全国平均基準 = sumrr(res$全国_RR中央値))
ct <- table(現行 = factor(res$現行_分類, lv), 全国平均基準 = factor(res$全国_分類, lv))
Eq <- cut(res$E_6年計, quantile(res$E_6年計, 0:4 / 4), include.lowest = TRUE, labels = c("Q1小", "Q2", "Q3", "Q4大"))
bysize <- table(期待数四分位 = Eq, 全国平均基準 = factor(res$全国_分類, lv))
fx <- fit$summary.fixed["(Intercept)", c("mean", "0.025quant", "0.975quant")]

sink(file.path(OUT, "00_要約.txt"))
cat("図1 全国平均基準の超過確率（E1主分析・共変量なしS4）", format(Sys.time(), "%Y-%m-%d %H:%M"), "\n\n")
cat(sprintf("検証: 保存済みS4との差 u_i最大%.2e・切片%.2e・WAIC%.3f／現行CSVとの分類一致率%.4f・超過確率最大差%.4f\n\n",
            d_u, d_int, d_waic, rep_class, rep_exc))
cat(sprintf("切片 alpha: 事後平均 %.4f（95%%CrI %.4f–%.4f）→ exp = %.3f\n\n", fx[1], fx[2], fx[3], exp(fx[[1]])))
cat("■ 分類の件数（閾値 P(RR>1) > 0.8 / < 0.2）\n"); print(cnt, row.names = FALSE)
cat("\n■ RR中央値の分布\n"); print(round(rr, 3))
cat("\n■ 現行 × 全国平均基準\n"); print(ct)
cat("\n■ 規模（期待数6年計の四分位）× 全国平均基準\n"); print(bysize)
sink()
cat(readLines(file.path(OUT, "00_要約.txt"), encoding = "UTF-8"), sep = "\n")
writeLines(capture.output(sessionInfo()), file.path(OUT, "sessionInfo.txt"))
