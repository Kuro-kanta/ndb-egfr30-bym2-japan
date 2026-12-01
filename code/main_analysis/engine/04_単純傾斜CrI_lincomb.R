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
# 04_単純傾斜CrI_lincomb.R
#   A30オフセット版：単純傾斜（simple slope）の95%信用区間を lincomb で得る
# =============================================================================
# 【対象】交互作用モデル C4i のみを対象とする（STEP 3 の registry は C4i 単独）。
#
# 【何をするか】
#   交互作用モデル C4i / C5i を **inla.make.lincomb 付きで再推定** し、
#     (1) 橋渡し型SCの水準別にみた「行政保健師 1SD 増加あたりの率比」
#     (2) 行政保健師の水準別にみた「橋渡し型SC 1SD 増加あたりの率比」
#   を95%信用区間つきで算出する。論文 Figure 3 の作画データになる。
#
#   lincomb は推定時に渡す必要があるため、run_A30_コア12.R とは別の推定になる。
#   モデル式・事前分布・control は _lib と完全に同一であり、固定効果の点推定は
#   コア12版と一致するはずである（STEP 5 で自動照合する）。
#
# 【出典】
#   <WORKDIR>/栄養士除外_病院数版/単純傾斜CrI_lincomb_C4i_C5i_eGFR_6時点版.R
#   のロジックを逐語的に踏襲し、入力パネルと出力先だけ A30版に向けている。
#
# 【キャッシュ】
#   03_outputs/_cache_lincomb/eGFR30_{ID}.rds に保存する。
#   コア12版の _cache とは別ディレクトリに置く（lincomb と config=TRUE を
#   付けた別物の推定結果なので、混ぜてはいけない）。
#   途中で止まっても再実行すれば済んだモデルは読み込んで続きから進む。
#
# 【実行方法】
#   本スクリプトは 00_run.R（--fit --figures）から呼び出される。単独実行は想定しない。
#
# 【想定実行時間】
#   lincomb 21本 ＋ config=TRUE を付けるためコア12版より遅い。本パッケージの Linux 実行では C4i の 2 モデル（C4 と C4i の lincomb）で約 1 分。
# =============================================================================

FORCE_REFIT  <- FALSE
INLA_VERBOSE <- FALSE

# 事後サンプリングによる符号反転点の算出を行うか（時間がかかる）
# 2026-10-29: FALSE. The sign-reversal point is now computed by step 10 from the posterior draws saved by
# step 06 (the same draws as appendix Table S5, Figure S1 and the RERI of step 11).
DO_CROSSOVER <- FALSE
N_POST       <- 4000   # inla.posterior.sample のサンプル数

# ---- セットアップ ------------------------------------------------------------
# スクリプト自身の位置を Rscript / source() / RStudioのSourceボタン のいずれでも解決する。
source(local({
  .resolve <- function() {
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
  .d <- .resolve()
  .cands <- c(
    file.path(.d, "_setup_A30.R"),
    file.path(getwd(), "_setup_A30.R"),
    file.path(getwd(), "02_R", "_setup_A30.R"),
    file.path(getwd(), "RQ1,2論文投稿用_eGFR", "02_R", "_setup_A30.R"),
    file.path(getwd(), "10_A30オフセット再分析", "02_R", "_setup_A30.R"),
    file.path(getwd(), "RQ2", "10_A30オフセット再分析", "02_R", "_setup_A30.R")
  )
  .hit <- .cands[file.exists(.cands)]
  if (length(.hit) == 0L) {
    stop(paste0(
      "\n[_setup_A30.R が見つかりません]\n",
      "  探索したパス:\n    ", paste(.cands, collapse = "\n    "), "\n\n",
      "  対処: 作業ディレクトリを 02_R/ に移してから実行してください。\n",
      "    setwd(\"<プロジェクトルート>/RQ1,2論文投稿用_eGFR/02_R\")\n",
      "    source(\"04_単純傾斜CrI_lincomb.R\", encoding = \"UTF-8\")\n"),
      call. = FALSE)
  }
  # 見つかった実パスを共有する（_setup_A30.R 側はこれを最優先で使う）
  assign("A30_SETUP_PATH", normalizePath(.hit[1], winslash = "/"), envir = globalenv())
  .hit[1]
}), encoding = "UTF-8", local = FALSE)

source(file.path(A30_SCRIPT_DIR, "_registry_C.R"), encoding = "UTF-8", local = FALSE)

# ★lincomb 専用のキャッシュ・出力先に切り替える（コア12版と混ぜない）
LINCOMB_OUT   <- file.path(A30_DIR, "03_outputs", "単純傾斜CrI")
CACHE_DIR     <- file.path(A30_DIR, "03_outputs", "_cache_lincomb")
dir.create(LINCOMB_OUT, showWarnings = FALSE, recursive = TRUE)
dir.create(CACHE_DIR,   showWarnings = FALSE, recursive = TRUE)
cat(sprintf("\n  lincomb出力先    : %s\n", LINCOMB_OUT))
cat(sprintf("  lincombキャッシュ: %s\n", CACHE_DIR))

# =============================================================================
OUTCOME <- "eGFR30"

banner("STEP 0 / 6  A30版 単純傾斜CrI（lincomb）")
cat("  C4i / C5i を lincomb 付きで再推定し、単純傾斜の95%信用区間を得る。\n")

# ---- 1. 空間グラフ -----------------------------------------------------------
banner("STEP 1 / 6  空間隣接グラフの構築")
gr <- build_graph(); gdf <- gr$gdf; N <- gr$N; g <- gr$g

# ---- 2. パネル ---------------------------------------------------------------
banner("STEP 2 / 6  A30版パネルの読み込み")
panel    <- load_panel(OUTCOME, gdf, N)
df       <- panel$df
A_constr <- panel$A_constr
e_constr <- panel$e_constr

stopifnot(all(is.finite(df$offset)), all(df$offset > 0),
          max(abs(df$log_offset - log(df$offset))) < 1e-10)

# ---- 3. レジストリ（C4iのみ）--------------------------------------------------
# 交互作用モデル C4i のみに限定する。
banner("STEP 3 / 6  レジストリの構築（C4i）")
PH <- "ph_nurses_per_10k_z"
BR <- "Bridging_SC_z"

registry_all <- build_registry_a30(OUTCOME)
registry <- registry_all["C4i"]
check_registry_vars(registry, df)
stopifnot(all(c(PH, BR, IX) %in% registry$C4i$covs))
print_registry(registry)
vifs <- vif_registry(registry, df, verbose = TRUE)

# ---- 4. lincomb 付きで推定 ---------------------------------------------------
banner("STEP 4 / 6  R-INLA 推定（lincomb 付き）")

SLOPE_GRID <- seq(-2, 2, by = 0.25)   # 図3の作画用（17点）
KEY_LEVELS <- c("低い(-1SD)" = -1, "平均(0)" = 0, "高い(+1SD)" = 1, "非常に高い(+2SD)" = 2)
PH_LEVELS  <- c("低い(-1SD)" = -1, "平均(0)" = 0, "高い(+1SD)" = 1, "非常に高い(+2SD)" = 2)

# lincomb名は英数字とアンダースコアのみ。符号を m/p で明示する
# （記号を一律 "_" に置換すると -1 と +1 が衝突するため）。
sign_tag   <- function(x) sprintf("%s%s", if (x < 0) "m" else "p",
                                  gsub("[^0-9]", "", sprintf("%.2f", abs(x))))
lc_name_ph <- function(c_val) sprintf("ph_%s", sign_tag(c_val))
lc_name_br <- function(p_val) sprintf("br_%s", sign_tag(p_val))
stopifnot(!anyDuplicated(vapply(SLOPE_GRID, lc_name_ph, character(1))),
          !anyDuplicated(vapply(unname(PH_LEVELS), lc_name_br, character(1))))

make_lincombs <- function() {
  lcs <- list()
  for (c_val in SLOPE_GRID) {                 # 1×β_ph + c×β_ix
    a <- list(1, c_val); names(a) <- c(PH, IX)
    lc <- do.call(inla.make.lincomb, a); names(lc) <- lc_name_ph(c_val)
    lcs <- c(lcs, lc)
  }
  for (p_val in PH_LEVELS) {                  # 1×β_br + p×β_ix
    a <- list(1, p_val); names(a) <- c(BR, IX)
    lc <- do.call(inla.make.lincomb, a); names(lc) <- lc_name_br(p_val)
    lcs <- c(lcs, lc)
  }
  lcs
}
LINCOMBS <- make_lincombs()
cat(sprintf("  lincomb を %d 本作成（保健師 %d 点 ＋ 橋渡し型SC %d 点）\n",
            length(LINCOMBS), length(SLOPE_GRID), length(PH_LEVELS)))

assign("g", g, envir = globalenv())
assign("A_constr", A_constr, envir = globalenv())
assign("e_constr", e_constr, envir = globalenv())
assign("PC_BYM2", PC_BYM2, envir = globalenv())
assign("PC_PREC", PC_PREC, envir = globalenv())

OFFSET_MD5 <- compute_offset_md5(df$offset)
cat(sprintf("  offset指紋(md5): %s\n", OFFSET_MD5))

t_all   <- Sys.time()
results <- list()
stamp   <- format(Sys.time(), "%Y%m%d%H%M%S")

for (id in names(registry)) {
  d  <- registry[[id]]
  cp <- file.path(CACHE_DIR, sprintf("%s_%s.rds", OUTCOME, id))

  # --- offset指紋ガード（古いoffsetのキャッシュを黙って使わない）-----------
  # RDS本体は読まず .meta だけを見る（_setup_A30.R の cache_status を利用）。
  if (!isTRUE(FORCE_REFIT)) {
    cs <- cache_status(OUTCOME, id, OFFSET_MD5)
    if (!cs$state %in% c("未推定", "完了")) {
      bak <- sub("\\.rds$", sprintf("_stale_%s.rds", stamp), cp)
      file.rename(cp, bak)
      if (file.exists(meta_path(OUTCOME, id))) unlink(meta_path(OUTCOME, id))
      cat(sprintf("  [キャッシュ退避] %s → %s（理由: %s）\n",
                  basename(cp), basename(bak), cs$state))
    }
  }

  if (!isTRUE(FORCE_REFIT) && file.exists(cp)) {
    cc <- readRDS(cp)
    cat(sprintf("\n===== [%s] %s : キャッシュを再利用 =====\n", id, d$label))
    results[[id]] <- list(fit = cc$fit, elapsed_sec = cc$elapsed_sec, cached = TRUE)
    progress_append(OUTCOME, paste0(id, "_lincomb"), "cached",
                    tryCatch(get_waic(cc$fit), error = function(e) NA_real_), cc$elapsed_sec)
    next
  }

  cat(sprintf("\n===== [%s] %s : 共変量%d 推定中（lincomb %d 本 ＋ config）=====\n",
              id, d$label, length(d$covs), length(LINCOMBS)))
  t0 <- Sys.time()
  fit <- tryCatch(
    with_ascii_wd(
      inla(make_formula(d$covs), family = "poisson", data = df, E = df$offset,
           lincomb = LINCOMBS,
           control.compute = list(waic = TRUE, config = TRUE),  # config は事後サンプリングに必須
           control.inla = CTRL_INLA, verbose = INLA_VERBOSE)
    ),
    error = function(e) structure(list(error = conditionMessage(e)), class = "sip_fit_error")
  )
  el <- as.numeric(difftime(Sys.time(), t0, units = "secs"))

  if (inherits(fit, "sip_fit_error")) {
    stop(paste("lincomb inference failed:", fit$error), call.=FALSE)
    cat(sprintf("  !!! [%s] 推定に失敗: %s\n", id, fit$error))
    progress_append(OUTCOME, paste0(id, "_lincomb"), "failed", NA_real_, el,
                    note = substr(fit$error, 1, 200))
    next
  }

  cat(sprintf("      完了: %.1f 秒\n", el))
  saveRDS(list(fit = fit, elapsed_sec = el, id = id, outcome = OUTCOME,
               family = "poisson", covs = d$covs,
               offset_md5 = OFFSET_MD5, offset_kind = "A30",
               saved_at = format(Sys.time(), "%Y-%m-%d %H:%M:%S")), file = cp)
  .w <- tryCatch(get_waic(fit), error = function(e) NA_real_)
  write_meta(OUTCOME, id, OFFSET_MD5, el, .w)   # 指紋のサイドカー
  results[[id]] <- list(fit = fit, elapsed_sec = el, cached = FALSE)
  progress_append(OUTCOME, paste0(id, "_lincomb"), "done", .w, el)
}

cat(sprintf("\n推定完了（総経過 %.1f 分）\n",
            as.numeric(difftime(Sys.time(), t_all, units = "mins"))))

ok_ids <- names(results)
if (length(ok_ids) == 0L) {
  stop("推定に成功したモデルがありません。INLA_VERBOSE <- TRUE で原因を確認してください。",
       call. = FALSE)
}

# ---- 5. 標準レポート ＋ コア12版との一致検証 ---------------------------------
banner("STEP 5 / 6  標準レポート出力とコア12版との照合")
out_rep <- write_reports(OUTCOME, registry[ok_ids], results, vifs[ok_ids], df,
                         out_dir = LINCOMB_OUT)
cl <- out_rep$coef_long

# lincomb を足しても固定効果は変わらないはず。コア12版の出力と突き合わせる。
ref_path <- file.path(OUT_DIR, sprintf("01_全係数_ロング_%s.csv", OUTCOME))
if (file.exists(ref_path)) {
  ref <- tryCatch(read.csv(ref_path, fileEncoding = "UTF-8-BOM", check.names = FALSE),
                  error = function(e) read.csv(ref_path, fileEncoding = "UTF-8", check.names = FALSE))
  chk <- merge(cl[, c("model_id", "variable", "RR")],
               ref[, c("model_id", "variable", "RR")],
               by = c("model_id", "variable"), suffixes = c("_lincomb", "_コア12"))
  if (nrow(chk) > 0) {
    chk$差 <- round(chk$RR_lincomb - chk$"RR_コア12", 5)
    md <- max(abs(chk$差), na.rm = TRUE)
    cat(sprintf("\n  照合 %d 係数。最大絶対差 = %.5f\n", nrow(chk), md))
    if (md > 0.002) {
      cat("  ★注意: コア12版と 0.002 を超える差があります。設定の差異を確認してください。\n")
    } else {
      cat("  → OK。lincomb の追加は固定効果に影響していません。\n")
    }
    save_csv_excel(chk, file.path(LINCOMB_OUT, sprintf("12_コア12版との照合_%s.csv", OUTCOME)))
  }
} else {
  cat(sprintf("\n  [スキップ] 照合先が未生成です: %s\n", ref_path))
  cat("  先に 01_主分析_BYM2_eGFR30.R を実行すると自動照合されます。\n")
}

# ---- 6. 単純傾斜テーブルの構築 -----------------------------------------------
banner("STEP 6 / 6  単純傾斜（RR と95%CrI）の抽出")

extract_lincomb <- function(fit, nm) {
  s <- fit$summary.lincomb.derived
  if (is.null(s) || !(nm %in% rownames(s))) return(NULL)
  r <- s[nm, ]
  c(mean = as.numeric(r[["mean"]]), sd = as.numeric(r[["sd"]]),
    q025 = as.numeric(r[["0.025quant"]]), q50 = as.numeric(r[["0.5quant"]]),
    q975 = as.numeric(r[["0.975quant"]]))
}

# --- 6-1. 保健師の単純傾斜（橋渡し型SCの水準別）------------------------------
rows <- list()
for (id in ok_ids) {
  fit <- results[[id]]$fit
  for (c_val in SLOPE_GRID) {
    v <- extract_lincomb(fit, lc_name_ph(c_val))
    if (is.null(v)) stop("Missing required lincomb summary", call.=FALSE)
    rows[[length(rows) + 1]] <- data.frame(
      model_id = id, 橋渡し型SC_z = c_val,
      RR = exp(v[["mean"]]), RR_lo = exp(v[["q025"]]), RR_hi = exp(v[["q975"]]),
      有意 = if (v[["q025"]] > 0 || v[["q975"]] < 0) "*" else "",
      # 保護的（RR<1）である事後確率。log(RR)~正規近似で算出。
      P_保護的 = round(pnorm(0, mean = v[["mean"]], sd = v[["sd"]], lower.tail = TRUE), 3),
      stringsAsFactors = FALSE)
  }
}
slope_ph <- do.call(rbind, rows)
slope_ph[, c("RR", "RR_lo", "RR_hi")] <- round(slope_ph[, c("RR", "RR_lo", "RR_hi")], 4)
cat("\n--- 行政保健師 1SD 増加あたりの率比（橋渡し型SCの水準別）---\n")
print(slope_ph, row.names = FALSE)
save_csv_excel(slope_ph,
               file.path(LINCOMB_OUT, sprintf("11_単純傾斜_保健師_CrI付き_%s.csv", OUTCOME)))

# --- 6-2. 逆向き：橋渡し型SCの単純傾斜（保健師の水準別）----------------------
rows <- list()
for (id in ok_ids) {
  fit <- results[[id]]$fit
  for (i in seq_along(PH_LEVELS)) {
    v <- extract_lincomb(fit, lc_name_br(unname(PH_LEVELS)[i]))
    if (is.null(v)) stop("Missing required lincomb summary", call.=FALSE)
    rows[[length(rows) + 1]] <- data.frame(
      model_id = id, 行政保健師_水準 = names(PH_LEVELS)[i],
      行政保健師_z = unname(PH_LEVELS)[i],
      RR = round(exp(v[["mean"]]), 4), RR_lo = round(exp(v[["q025"]]), 4),
      RR_hi = round(exp(v[["q975"]]), 4),
      有意 = if (v[["q025"]] > 0 || v[["q975"]] < 0) "*" else "",
      stringsAsFactors = FALSE)
  }
}
slope_br <- do.call(rbind, rows)
cat("\n--- 橋渡し型SC 1SD 増加あたりの率比（行政保健師の水準別）---\n")
print(slope_br, row.names = FALSE)
save_csv_excel(slope_br,
               file.path(LINCOMB_OUT, sprintf("13_単純傾斜_橋渡し型SC_CrI付き_%s.csv", OUTCOME)))

# --- 6-3. 符号反転点（事後サンプリング）--------------------------------------
# 保健師の効果が RR=1 を横切る橋渡し型SCの水準 = -β_ph / β_ix
if (isTRUE(DO_CROSSOVER)) {
  cat("\n--- 符号反転点（-β_ph / β_ix）の事後分布 ---\n")
  rows <- list()
  for (id in ok_ids) {
    fit <- results[[id]]$fit
    smp <- tryCatch(inla.posterior.sample(N_POST, fit, seed = 20261015L, num.threads = "1:1"), error = function(e) NULL)
    if (is.null(smp)) {
      stop("Required posterior sampling failed", call.=FALSE)
      cat(sprintf("  [%s] 事後サンプリングに失敗しました（config=TRUE か確認）。\n", id))
      next
    }
    nms <- rownames(smp[[1]]$latent)
    i_ph <- grep(sprintf("^%s", PH), nms)[1]
    i_ix <- grep(sprintf("^%s", IX), nms)[1]
    if (is.na(i_ph) || is.na(i_ix)) {
      stop("Required latent coefficients missing", call.=FALSE)
      cat(sprintf("  [%s] latent から係数を特定できませんでした。\n", id)); next
    }
    b_ph <- vapply(smp, function(s) s$latent[i_ph, 1], numeric(1))
    b_ix <- vapply(smp, function(s) s$latent[i_ix, 1], numeric(1))
    cross <- -b_ph / b_ix
    q <- quantile(cross, c(0.025, 0.5, 0.975), na.rm = TRUE)
    n_below <- sum(df$Bridging_SC_z < q[[2]], na.rm = TRUE)
    rows[[length(rows) + 1]] <- data.frame(
      model_id = id, 中央値 = round(q[[2]], 3),
      CrI下限 = round(q[[1]], 3), CrI上限 = round(q[[3]], 3),
      区間が0をまたぐ = if (q[[1]] < 0 && q[[3]] > 0) "はい" else "いいえ",
      中央値未満の地域年 = n_below,
      割合 = sprintf("%.1f%%", 100 * n_below / nrow(df)),
      stringsAsFactors = FALSE)
  }
  if (length(rows) > 0) {
    cross_tbl <- do.call(rbind, rows)
    print(cross_tbl, row.names = FALSE)
    save_csv_excel(cross_tbl,
                   file.path(LINCOMB_OUT, sprintf("14_符号反転点_%s.csv", OUTCOME)))
  }
}

cat("\n--- 解釈の注意 ---\n")
cat("  A30 は分母が広く過剰分散が大きいため、B30版より単純傾斜の区間が\n")
cat("  広くなる（＝有意になる水準の範囲が狭まる）可能性がある。\n")
cat("  別の分母定義による版との比較は本パッケージの対象外である。\n")
cat("  （比較スクリプトは本パッケージに含めていない。）\n")
cat(sprintf("\n出力先: %s\n", LINCOMB_OUT))
