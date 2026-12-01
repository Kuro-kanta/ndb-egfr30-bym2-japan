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
# 07_RQ1補助診断_funnel_過剰分散_Moran.R
#   RQ1補助診断（A30版）: funnel plot・過剰分散検定（Pearson/Dean PB）・
#                          空間自己相関（Global/Local Moran's I・Getis-Ord Gi*）
# =============================================================================
#
# 【位置づけ】
#   RQ1の主たる根拠は 02_Fig1_超過確率地図.R のWAIC構造比較（S0〜S4）＋超過確率
#   地図であり、これは Hamroun et al. (2025, Clin Kidney J 18:sfaf266) の本文
#   Methodsと同じ最小構成である（実行済み。03_outputs/Fig1_A30/ 参照）。
#
#   本スクリプトはfrequentist側の補助診断（旧B30版 結果まとめ_H1_地域差の記述_
#   6時点版.md で使っていたもの）を、A30版として算出するものである。
#   論文本文の必須要素ではなく、査読対応・補足資料用の位置づけ（実行は任意）。
#
#   計算式は <WORKDIR>/utils/rq1_共通関数.py の該当関数（Python版・検証済み）
#   を1対1で移植している:
#     - marshall_global_eb            : Marshall(1991) 全体経験ベイズ平滑化
#     - compute_poisson_funnel_limits : Poisson仮定のWald型管理限界
#     - estimate_tau2_spiegelhalter   : Spiegelhalter(2005) 加法的τ²推定
#     - compute_re_adjusted_funnel_limits : RE調整済み管理限界（SE²=θ/E+τ²）
#     - pearson_dispersion_test       : Pearson χ²/df 過剰分散検定
#     - dean_pb_test                  : Dean(1992) PBスコア検定
#   空間自己相関はPython版（esda: Moran/Moran_Local/G_Local, permutations=999）
#   と同じ置換検定方式で spdep::moran.mc / localmoran_perm / localG_perm を使う。
#
# 入力: RQ1,2論文投稿用_eGFR/01_data/spatiotemporal_bym2_data_6時点_A30.csv
#       <SIP_BASE_DIR>/sma_boundaries.geojson（元解像度。簡略版は使わない）
# 出力: RQ1,2論文投稿用_eGFR/03_outputs/RQ1補助診断_A30/ 以下
#       10_SMR_年度別_プール_eGFR30_A30.csv
#       11_過剰分散検定_プール_年度別_eGFR30_A30.csv
#       12_MoransI_global_プール_年度別_eGFR30_A30.csv
#       13_LISA_local_eGFR30_A30.csv
#       14_GetisOrdGistar_eGFR30_A30.csv
#       Funnel_ja.png / Funnel_en.png
#
# 【実行方法】
#   本スクリプトは 00_run.R（--fit --figures）から呼び出される。単独実行は想定しない。
#   本スクリプトは _setup_A30.R / _lib を使わない自己完結型（INLA非依存）。
#   作業ディレクトリに関わらず、スクリプト自身の位置から相対的にパスを解決する。
# =============================================================================

# 未導入パッケージがあれば自動インストールする（CRANのミラーはcloud.r-project.org）
.ensure_pkg <- function(pkg) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    cat(sprintf("パッケージ '%s' が見つからないため自動インストールします…\n", pkg))
    stop(paste("Missing preflight dependency:", pkg), call.=FALSE)
  }
  suppressMessages(library(pkg, character.only = TRUE))
}
invisible(lapply(c("sf", "spdep", "dplyr", "ggplot2"), .ensure_pkg))

SAVE_OUTPUTS <- TRUE
SAVE_FIG     <- TRUE

# ---- スクリプト自身の位置を解決（Rscript / source() / RStudio のいずれでも動く）----
# 既存 run_*.R / _setup_A30.R と同一の方式。
.get_script_dir <- function() {
  args <- commandArgs(trailingOnly = FALSE)
  m <- grep("^--file=", args)
  if (length(m) > 0) {
    p <- sub("^--file=", "", args[m[1]])
    return(dirname(normalizePath(p, winslash = "/", mustWork = FALSE)))
  }
  n <- sys.nframe()
  if (n > 0) {
    for (i in seq_len(n)) {
      fr <- sys.frame(i)
      of <- tryCatch(get("ofile", envir = fr, inherits = FALSE), error = function(e) NULL)
      if (!is.null(of) && is.character(of) && nzchar(of[1])) {
        return(dirname(normalizePath(of[1], winslash = "/", mustWork = FALSE)))
      }
    }
  }
  if (requireNamespace("rstudioapi", quietly = TRUE)) {
    p <- tryCatch(rstudioapi::getSourceEditorContext()$path, error = function(e) "")
    if (!is.null(p) && nzchar(p)) {
      return(dirname(normalizePath(p, winslash = "/", mustWork = FALSE)))
    }
  }
  normalizePath(getwd(), winslash = "/", mustWork = FALSE)
}

SCRIPT_DIR  <- .get_script_dir()                                              # …/RQ1,2論文投稿用_eGFR/02_R
PROJECT_DIR <- normalizePath(file.path(SCRIPT_DIR, ".."), winslash = "/", mustWork = TRUE)   # …/RQ1,2論文投稿用_eGFR
BASE_DIR    <- normalizePath(file.path(PROJECT_DIR, ".."), winslash = "/", mustWork = TRUE)  # …/<SIP_BASE_DIR>


# ---- 主分析は「秘匿セル1埋め（④）」に一本化 -------------------
# ①（全年0埋め）の 01_data / 03_outputs、②人口按分済み、③山梨県除外は
# これらの旧パターンの結果は本パッケージには含まれない。
# A30_PROJ_DIR が未設定のときは ④ のフォルダを既定として使う。
if (!nzchar(Sys.getenv("A30_PROJ_DIR"))) {
  .one_fill <- file.path(SCRIPT_DIR, "秘匿セル1埋め")
  if (dir.exists(.one_fill)) {
    Sys.setenv(A30_PROJ_DIR = normalizePath(.one_fill, winslash = "/", mustWork = TRUE))
    cat(sprintf("  [既定] 主分析フォルダ（秘匿セル1埋め）を使用: %s\n", Sys.getenv("A30_PROJ_DIR")))
  }
}

# ---- 感度分析フォルダ用の上書き口（後方互換。未設定なら挙動は一切変わらない）----
# 環境変数 A30_PROJ_DIR に「01_data と 03_outputs を持つフォルダ」を指定すると、
# 入力パネル・出力先・キャッシュをそのフォルダ配下へ切り替える。
# 例: 秘匿セル1埋め版を主分析として図表まで作り直す場合
#     Sys.setenv(A30_PROJ_DIR = "<...>/02_R/秘匿セル1埋め")
if (nzchar(Sys.getenv("A30_PROJ_DIR"))) {
  PROJECT_DIR <- normalizePath(Sys.getenv("A30_PROJ_DIR"), winslash = "/", mustWork = TRUE)
  cat(sprintf("  [A30_PROJ_DIR] PROJECT_DIR を切り替えました: %s\n", PROJECT_DIR))
}

DATA_PATH    <- file.path(PROJECT_DIR, "01_data", "spatiotemporal_bym2_data_6時点_A30.csv")
GEOJSON_PATH <- Sys.getenv("RQ12_GEOJSON")
OUT_DIR      <- file.path(PROJECT_DIR, "03_outputs", "RQ1補助診断_A30")
dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)

if (!file.exists(DATA_PATH)) {
  stop(paste0(
    "\n[入力パネルが見つかりません]\n  ", DATA_PATH, "\n\n",
    "  対処: RQ1,2論文投稿用_eGFR/01_data/ に\n",
    "    spatiotemporal_bym2_data_6時点_A30.csv があるか確認してください。\n"),
    call. = FALSE)
}

cat("\n--- パス設定 ---\n")
cat(sprintf("  入力パネル: %s\n", DATA_PATH))
cat(sprintf("  GeoJSON   : %s\n", GEOJSON_PATH))
cat(sprintf("  出力先    : %s\n", OUT_DIR))

YEARS <- 2018:2023
ALPHAS <- c(0.05, 0.002)   # 95% / 99.8%

save_csv_excel <- function(x, path) {
  con <- file(path, open = "wb"); writeBin(as.raw(c(0xEF, 0xBB, 0xBF)), con); close(con)
  write.table(x, file = path, sep = ",", row.names = FALSE, col.names = TRUE,
              qmethod = "double", fileEncoding = "UTF-8", append = TRUE)
}

# =============================================================================
# 1. データ読み込み・地域名の付与
# =============================================================================
gdf <- st_read(GEOJSON_PATH, quiet = TRUE)
gdf$sma_code <- sprintf("%04d", as.integer(gdf$sma_code))
gdf <- gdf[order(gdf$sma_code), ]
N <- nrow(gdf)

df1 <- read.csv(DATA_PATH, fileEncoding = "UTF-8", check.names = FALSE)
code_col <- grep("二次医療圏コード", names(df1), value = TRUE)[1]
name_col <- grep("二次医療圏名", names(df1), value = TRUE)[1]
stopifnot(!is.na(code_col), all(c("y", "offset", "year") %in% names(df1)))
df1$sma_code <- sprintf("%04d", as.integer(df1[[code_col]]))
df1$sma_name <- df1[[name_col]]
df1$y <- as.integer(round(df1$y))
stopifnot(nrow(df1) == N * length(YEARS))

# 6年プール（地域ごとにy・offsetを合算）
pool <- df1 %>%
  group_by(sma_code, sma_name) %>%
  summarise(observed = sum(y), expected = sum(offset), .groups = "drop") %>%
  mutate(SMR = observed / expected) %>%
  arrange(sma_code)
stopifnot(nrow(pool) == N, identical(pool$sma_code, gdf$sma_code))

cat(sprintf("6年プールSMR: 範囲 %.3f〜%.3f（最大/最小 %.2f倍）\n",
            min(pool$SMR), max(pool$SMR), max(pool$SMR) / min(pool$SMR)))

if (SAVE_OUTPUTS) save_csv_excel(pool, file.path(OUT_DIR, "10_SMR_年度別_プール_eGFR30_A30.csv"))

# =============================================================================
# 2. Marshall (1991) 全体経験ベイズ平滑化
# =============================================================================
marshall_global_eb <- function(observed, expected) {
  O <- as.numeric(observed); E <- as.numeric(expected)
  valid <- is.finite(O) & is.finite(E) & (E > 0)
  out <- rep(NA_real_, length(O))
  if (sum(valid) < 2) return(out)

  O_v <- O[valid]; E_v <- E[valid]
  smr <- O_v / E_v
  m <- sum(O_v) / sum(E_v)
  mean_E <- mean(E_v)

  s2 <- sum(E_v * (smr - m)^2) / sum(E_v) - m / mean_E
  s2 <- max(s2, 0)

  w <- s2 / (s2 + m / E_v)
  eb <- w * smr + (1 - w) * m
  out[valid] <- eb
  out
}
pool$SMR_EB <- marshall_global_eb(pool$observed, pool$expected)
cat(sprintf("EB平滑化SMR: 範囲 %.3f〜%.3f\n", min(pool$SMR_EB), max(pool$SMR_EB)))

# =============================================================================
# 3. Funnel plot（Poisson管理限界 + Spiegelhalter RE調整版）
# =============================================================================
compute_poisson_funnel_limits <- function(expected_grid, target = 1, alphas = ALPHAS) {
  E <- expected_grid
  out <- list()
  for (a in alphas) {
    z <- qnorm(1 - a / 2)
    se <- sqrt(target / E)
    out[[as.character(a)]] <- list(lower = target - z * se, upper = target + z * se)
  }
  out
}

estimate_tau2_spiegelhalter <- function(observed, expected, target = 1,
                                         winsorize_q = c(0.10, 0.90)) {
  O <- as.numeric(observed); E <- as.numeric(expected)
  valid <- is.finite(O) & is.finite(E) & (E > 0)
  if (sum(valid) < 5) return(0)
  O_v <- O[valid]; E_v <- E[valid]
  z <- (O_v - E_v * target) / sqrt(E_v * target)
  q <- quantile(z, winsorize_q)
  z_w <- pmin(pmax(z, q[1]), q[2])
  phi <- mean(z_w^2)
  max(0, (phi - 1) / mean(E_v))
}

compute_re_adjusted_funnel_limits <- function(observed, expected, expected_grid,
                                               target = 1, alphas = ALPHAS, tau2 = NULL) {
  if (is.null(tau2)) tau2 <- estimate_tau2_spiegelhalter(observed, expected, target)
  E_g <- expected_grid
  out <- list()
  for (a in alphas) {
    z <- qnorm(1 - a / 2)
    se <- sqrt(target / E_g + tau2)
    out[[as.character(a)]] <- list(lower = target - z * se, upper = target + z * se)
  }
  list(limits = out, tau2 = tau2)
}

make_funnel_df <- function(observed, expected) {
  e_min <- max(min(expected) * 0.8, 1e-6)
  e_max <- max(expected) * 1.05
  grid <- seq(e_min, e_max, length.out = 400)
  lim_p  <- compute_poisson_funnel_limits(grid)
  re_out <- compute_re_adjusted_funnel_limits(observed, expected, grid)
  list(grid = grid, lim_p = lim_p, lim_re = re_out$limits, tau2 = re_out$tau2)
}

fn <- make_funnel_df(pool$observed, pool$expected)
cat(sprintf("Spiegelhalter τ²（プール） = %.5f\n", fn$tau2))

# 99.8%上限/下限を超える外れ値（プール、生SMR基準）
z998 <- qnorm(1 - 0.002 / 2)
pool$funnel_upper_998 <- 1 + z998 * sqrt(1 / pool$expected)
pool$funnel_lower_998 <- 1 - z998 * sqrt(1 / pool$expected)
pool$funnel_outlier <- ifelse(pool$SMR > pool$funnel_upper_998, "high",
                        ifelse(pool$SMR < pool$funnel_lower_998, "low", "no"))
cat("Funnel外れ値（99.8%管理限界、プールSMR基準）:\n"); print(table(pool$funnel_outlier))

if (SAVE_FIG) {
  grid_df <- data.frame(
    E = fn$grid,
    p95_lo = fn$lim_p[["0.05"]]$lower, p95_hi = fn$lim_p[["0.05"]]$upper,
    p998_lo = fn$lim_p[["0.002"]]$lower, p998_hi = fn$lim_p[["0.002"]]$upper,
    re95_lo = fn$lim_re[["0.05"]]$lower, re95_hi = fn$lim_re[["0.05"]]$upper,
    re998_lo = fn$lim_re[["0.002"]]$lower, re998_hi = fn$lim_re[["0.002"]]$upper
  )

  make_funnel_plot <- function(lang) {
    L <- if (lang == "ja") list(x = "期待値 E（expected count）", y = "SMR = O / E",
                                 title = "Funnel plot（6年プール、eGFR<30、A30）",
                                 p95 = "Poisson 95%", p998 = "Poisson 99.8%",
                                 re95 = sprintf("RE調整 95%% (τ²=%.4f)", fn$tau2),
                                 re998 = sprintf("RE調整 99.8%% (τ²=%.4f)", fn$tau2),
                                 font = "Yu Gothic")
    else list(x = "Expected count (E)", y = "SMR = O / E",
              title = "Funnel plot (6-year pooled, eGFR<30, A30)",
              p95 = "Poisson 95%", p998 = "Poisson 99.8%",
              re95 = sprintf("RE-adjusted 95%% (τ²=%.4f)", fn$tau2),
              re998 = sprintf("RE-adjusted 99.8%% (τ²=%.4f)", fn$tau2),
              font = "sans")

    ggplot() +
      geom_point(data = pool, aes(x = expected, y = SMR), color = "steelblue",
                 alpha = 0.55, size = 1.6) +
      geom_line(data = grid_df, aes(x = E, y = p95_lo), color = "darkorange", linetype = "dashed") +
      geom_line(data = grid_df, aes(x = E, y = p95_hi), color = "darkorange", linetype = "dashed") +
      geom_line(data = grid_df, aes(x = E, y = p998_lo), color = "darkorange", linetype = "solid") +
      geom_line(data = grid_df, aes(x = E, y = p998_hi), color = "darkorange", linetype = "solid") +
      geom_line(data = grid_df, aes(x = E, y = re95_lo), color = "purple", linetype = "dashed", alpha = 0.7) +
      geom_line(data = grid_df, aes(x = E, y = re95_hi), color = "purple", linetype = "dashed", alpha = 0.7) +
      geom_line(data = grid_df, aes(x = E, y = re998_lo), color = "purple", linetype = "solid", alpha = 0.7) +
      geom_line(data = grid_df, aes(x = E, y = re998_hi), color = "purple", linetype = "solid", alpha = 0.7) +
      geom_hline(yintercept = 1, color = "grey40", linewidth = 0.4) +
      labs(title = L$title, x = L$x, y = L$y) +
      theme_minimal(base_family = L$font) +
      theme(plot.title = element_text(size = 11, family = L$font))
  }

  for (lang in c("ja", "en")) {
    p <- make_funnel_plot(lang)
    ggsave(file.path(OUT_DIR, sprintf("Funnel_%s.png", lang)), p, width = 8, height = 5.5, dpi = 300)
  }
  cat("Funnel plot 保存完了（ja / en, PNG）\n")
}

# =============================================================================
# 4. 過剰分散検定（Pearson χ²/df・Dean PB）: プール ＋ 年度別
# =============================================================================
pearson_dispersion_test <- function(observed, expected) {
  O <- as.numeric(observed); E <- as.numeric(expected)
  valid <- is.finite(O) & is.finite(E) & (E > 0)
  O <- O[valid]; E <- E[valid]
  if (length(O) < 2) return(list(chi2 = NA, df = 0, phi = NA, p_value = NA))
  x2 <- sum((O - E)^2 / E)
  dof <- length(O) - 1
  phi <- x2 / dof
  p <- 1 - pchisq(x2, df = dof)
  list(chi2 = x2, df = dof, phi = phi, p_value = p)
}

dean_pb_test <- function(observed, expected) {
  O <- as.numeric(observed); E <- as.numeric(expected)
  valid <- is.finite(O) & is.finite(E) & (E > 0)
  O <- O[valid]; E <- E[valid]
  denom <- sqrt(2 * sum(E^2))
  if (denom <= 0) return(list(PB = NA, p_value = NA))
  pb <- sum((O - E)^2 - O) / denom
  p <- 1 - pnorm(pb)
  list(PB = pb, p_value = p)
}

disp_pool <- pearson_dispersion_test(pool$observed, pool$expected)
dean_pool  <- dean_pb_test(pool$observed, pool$expected)
cat(sprintf("\n[プール] Pearson φ=χ²/df = %.2f（χ²=%.1f, df=%d, p%s）, Dean PB = %.2f（p%s）\n",
            disp_pool$phi, disp_pool$chi2, disp_pool$df,
            ifelse(disp_pool$p_value < 0.001, "<0.001", sprintf("=%.4f", disp_pool$p_value)),
            dean_pool$PB,
            ifelse(dean_pool$p_value < 0.001, "<0.001", sprintf("=%.4f", dean_pool$p_value))))

disp_rows <- list(data.frame(scope = "pool", n = nrow(pool),
                              chi2 = disp_pool$chi2, df = disp_pool$df, phi = disp_pool$phi,
                              p_pearson = disp_pool$p_value,
                              Dean_PB = dean_pool$PB, p_dean = dean_pool$p_value))
for (yr in YEARS) {
  sub <- df1[df1$year == yr, ]
  d <- pearson_dispersion_test(sub$y, sub$offset)
  dp <- dean_pb_test(sub$y, sub$offset)
  disp_rows[[length(disp_rows) + 1]] <- data.frame(
    scope = as.character(yr), n = nrow(sub),
    chi2 = d$chi2, df = d$df, phi = d$phi, p_pearson = d$p_value,
    Dean_PB = dp$PB, p_dean = dp$p_value)
}
disp_tbl <- do.call(rbind, disp_rows)
cat("\n===== 過剰分散検定（プール＋年度別） =====\n"); print(disp_tbl, row.names = FALSE)

if (SAVE_OUTPUTS) save_csv_excel(disp_tbl, file.path(OUT_DIR, "11_過剰分散検定_プール_年度別_eGFR30_A30.csv"))

# =============================================================================
# 5. 空間自己相関（Queen+KNN補完の重み行列。Step5・Fig1スクリプトと同一ロジック）
# =============================================================================
cat("\n=== 空間重み行列構築 ===\n")
nb <- poly2nb(gdf, queen = TRUE)
coords <- suppressWarnings(st_coordinates(st_centroid(st_geometry(gdf))))
add_edge <- function(nb, i, j) {
  if (length(nb[[i]]) == 1 && nb[[i]][1] == 0L) nb[[i]] <- integer(0)
  if (length(nb[[j]]) == 1 && nb[[j]][1] == 0L) nb[[j]] <- integer(0)
  nb[[i]] <- sort(unique(c(nb[[i]], as.integer(j))))
  nb[[j]] <- sort(unique(c(nb[[j]], as.integer(i)))); nb
}
repeat {
  comp <- n.comp.nb(nb); if (comp$nc <= 1) break
  cid <- comp$comp.id; main <- which(cid == 1L); other <- which(cid != 1L)
  best <- list(d = Inf, i = NA_integer_, j = NA_integer_)
  for (a in main) {
    d2 <- (coords[other, 1] - coords[a, 1])^2 + (coords[other, 2] - coords[a, 2])^2
    k <- which.min(d2); if (d2[k] < best$d) best <- list(d = d2[k], i = a, j = other[k])
  }
  nb <- add_edge(nb, best$i, best$j)
}
listw_w   <- nb2listw(nb, style = "W")                       # 行標準化（Global/Local Moran's I用）
nb_star   <- include.self(nb)
listw_star <- nb2listw(nb_star, style = "B")                  # 二値・自己隣接あり（Getis-Ord Gi*用）

set.seed(42)   # Python版（esda, seed=42）と同一シードで再現性を揃える

# ---- 5-1. Global Moran's I（プール、EB平滑化SMR） ----
mc_pool <- moran.mc(pool$SMR_EB, listw_w, nsim = 999)
cat(sprintf("\n[プール] Global Moran's I（EB平滑化SMR） = %.4f, p(置換検定) = %.4f\n",
            mc_pool$statistic, mc_pool$p.value))

# ---- 5-2. 年次別 Global Moran's I（トレンド） ----
moran_year_rows <- list(data.frame(scope = "pool_EB", n = N,
                                    MoranI = as.numeric(mc_pool$statistic),
                                    p_value = mc_pool$p.value))
for (yr in YEARS) {
  sub <- df1[df1$year == yr, ]
  sub <- sub[match(gdf$sma_code, sub$sma_code), ]
  smr_yr <- sub$y / sub$offset
  smr_yr_eb <- marshall_global_eb(sub$y, sub$offset)
  mc_yr <- moran.mc(smr_yr_eb, listw_w, nsim = 999)
  moran_year_rows[[length(moran_year_rows) + 1]] <- data.frame(
    scope = as.character(yr), n = N,
    MoranI = as.numeric(mc_yr$statistic), p_value = mc_yr$p.value)
}
moran_tbl <- do.call(rbind, moran_year_rows)
cat("\n===== Global Moran's I（プール＋年次別、EB平滑化SMR） =====\n")
print(moran_tbl, row.names = FALSE)
if (SAVE_OUTPUTS) save_csv_excel(moran_tbl, file.path(OUT_DIR, "12_MoransI_global_プール_年度別_eGFR30_A30.csv"))

# ---- 5-3. Local Moran's I（LISA、プールEB平滑化SMR、置換検定+BH-FDR） ----
lisa <- localmoran_perm(pool$SMR_EB, listw_w, nsim = 999, iseed = 42)
lisa_df <- as.data.frame(lisa)
p_col <- grep("^Pr\\(", names(lisa_df), value = TRUE)[1]
lisa_df$p_sim <- lisa_df[[p_col]]
lisa_df$p_fdr <- p.adjust(lisa_df$p_sim, method = "BH")
lisa_df$sig <- lisa_df$p_fdr < 0.05

# 象限（esdaのq: 1=HH,2=LH,3=LL,4=HL に対応させる。spdepのquadr列を利用）
qd <- attr(lisa, "quadr")
lisa_df$quadrant <- qd$mean   # "High-High" / "Low-Low" / "High-Low" / "Low-High"
lisa_df$lisa_label <- ifelse(!lisa_df$sig, "NS",
                       ifelse(lisa_df$quadrant == "High-High", "HH",
                       ifelse(lisa_df$quadrant == "Low-Low", "LL",
                       ifelse(lisa_df$quadrant == "High-Low", "HL", "LH"))))
lisa_df$sma_code <- pool$sma_code
lisa_df$sma_name <- pool$sma_name
cat("\nLISA分類（プールEB平滑化SMR、BH-FDR q<0.05）:\n"); print(table(lisa_df$lisa_label))
if (SAVE_OUTPUTS) save_csv_excel(
  lisa_df[, c("sma_code", "sma_name", "Ii", "p_sim", "p_fdr", "sig", "lisa_label")],
  file.path(OUT_DIR, "13_LISA_local_eGFR30_A30.csv"))

# ---- 5-4. Getis-Ord Gi*（プールEB平滑化SMR、置換検定+BH-FDR） ----
# 実機（spdep 1.3.1）で attr(gistar, "internals") の列名を確認し、
#   固定の列名指定に変更した（"^Z" / "^Pr" の前方一致は誤ヒットしていた）。
#   確認済みの列構成:
#     "Gi" "E.Gi" "Var.Gi" "StdDev.Gi" "Pr(z != E(Gi))"
#     "Pr(z != E(Gi)) Sim" "Pr(folded) Sim" "Skewness" "Kurtosis"
#   - Z統計量は "StdDev.Gi"（名前に反しSDではなくZ値。"^Z"にマッチせずNAになっていた）。
#     Pr(z != E(Gi)) = 2*(1-pnorm(|StdDev.Gi|)) と一致することで確認済み。
#   - 置換検定のP値は "Pr(folded) Sim"（両側・folded）を使う。旧コードの
#     grep("^Pr", ...)[1] は列順で最初にヒットする理論値 "Pr(z != E(Gi))"（置換
#     検定ではない）を誤って拾っていたため、Python版esda G_Local の p_sim
#     （置換検定・両側）と揃える目的に対して不整合だった。
#   もし今後 spdep のバージョンが変わり列名がまた変化した場合は、
#   str(attr(gistar, "internals")) / colnames(attr(gistar, "internals")) で
#   実際の列名を確認してから下記2行を直すこと。
gistar <- localG_perm(pool$SMR_EB, listw_star, nsim = 999, iseed = 42)
gistar_internals <- attr(gistar, "internals")
p_gi_col <- "Pr(folded) Sim"
z_gi_col <- "StdDev.Gi"
stopifnot(p_gi_col %in% colnames(gistar_internals), z_gi_col %in% colnames(gistar_internals))
gistar_df <- data.frame(
  sma_code = pool$sma_code, sma_name = pool$sma_name,
  Gs = as.numeric(gistar),
  Zs = gistar_internals[, z_gi_col],
  p_sim = gistar_internals[, p_gi_col]
)
gistar_df$p_fdr <- p.adjust(gistar_df$p_sim, method = "BH")
gistar_df$sig <- gistar_df$p_fdr < 0.05
gistar_df$gi_label <- ifelse(!gistar_df$sig, "NS", ifelse(gistar_df$Zs > 0, "Hot", "Cold"))
cat("\nGetis-Ord Gi* 分類（プールEB平滑化SMR、BH-FDR q<0.05）:\n"); print(table(gistar_df$gi_label))
if (SAVE_OUTPUTS) save_csv_excel(gistar_df, file.path(OUT_DIR, "14_GetisOrdGistar_eGFR30_A30.csv"))

cat("\n完了。\n")
