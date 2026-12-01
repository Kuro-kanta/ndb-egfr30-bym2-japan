# =============================================================================
# 03_fit.R : モデル式の生成と R-INLA 推定（RDSキャッシュ付き）
# =============================================================================
# 【モデル構造 M2】既存の Step8b / Step8c / Step9b / 病床機能スクリプトと同一。
#   BYM2（空間, scale.model=TRUE, PC事前分布）
#   + RW1（時間, scale.model=TRUE, PC事前分布）
#   + iid（Type I 時空間交互作用, 二重和ゼロ制約 extraconstr）
#
# 【アウトカム別の尤度】
#   eGFR30  : family = "poisson",  E     = df$offset
#   HbA1c80 : family = "gaussian", scale = df$prec_wt
#
# 【キャッシュ】
#   03_outputs/_cache/{outcome}_{id}.rds に
#   list(fit, elapsed_sec, ...) を保存し、2回目以降は readRDS で再利用する。
#   FORCE_REFIT <- TRUE を設定すると常に再推定する。
# =============================================================================

# ---- 1. ベースとなるランダム効果部（既存スクリプトから逐語的に流用）---------
BASE_RHS <- paste(
  "f(idarea, model='bym2', graph=g, scale.model=TRUE, hyper=PC_BYM2)",
  "f(idtime, model='rw1', scale.model=TRUE, hyper=PC_PREC)",
  "f(id_st,  model='iid', hyper=PC_PREC, extraconstr=list(A=A_constr, e=e_constr))",
  sep = " + ")

# ---- 2. モデル式の生成 -------------------------------------------------------
# 日本語を含む変数名（特定健診受診率_z 等）はバッククォートで囲む必要があるため、
# 既存スクリプトと同じ sprintf("`%s`", covs) の流儀を踏襲する。
make_formula <- function(covs, base = BASE_RHS) {
  rhs <- base
  if (length(covs) > 0) rhs <- paste(rhs, "+", paste(sprintf("`%s`", covs), collapse = " + "))
  as.formula(paste("y ~ 1 +", rhs), env = globalenv())
}

# ---- 3. 推定 -----------------------------------------------------------------
# fit_model(model_def, df, g, A_constr, e_constr)
#   model_def : 05_registry.R の build_registry() が返す要素
#               （id / role / label / covs / outcome / family）
#   戻り値    : list(fit, elapsed_sec, cached)
fit_model <- function(model_def, df, g, A_constr, e_constr) {

  id      <- model_def$id
  outcome <- model_def$outcome
  family  <- model_def$family
  covs    <- model_def$covs

  cache_path <- file.path(CACHE_DIR, sprintf("%s_%s.rds", outcome, id))

  if (!isTRUE(FORCE_REFIT) && file.exists(cache_path)) {
    cached <- readRDS(cache_path)
    cat(sprintf("\n===== [%s] %s : キャッシュを再利用（%s）=====\n",
                id, model_def$label, basename(cache_path)))
    return(list(fit = cached$fit, elapsed_sec = cached$elapsed_sec, cached = TRUE))
  }

  # inla() に渡す formula は globalenv() で評価されるため、f() の引数
  # （g / PC_BYM2 / PC_PREC / A_constr / e_constr）はグローバルに存在している
  # 必要がある。関数引数として受け取った値を確実に見えるようにするため、
  # 推定直前に globalenv() へ配置する（既存スクリプトはトップレベル変数だった）。
  assign("g",        g,        envir = globalenv())
  assign("A_constr", A_constr, envir = globalenv())
  assign("e_constr", e_constr, envir = globalenv())
  assign("PC_BYM2",  PC_BYM2,  envir = globalenv())
  assign("PC_PREC",  PC_PREC,  envir = globalenv())

  # control.compute は既存スクリプト（Step8b / Step9b / 病床機能）と同じく
  # waic のみを既定とする。dic は inla.mode="compact" で計算が失敗し
  # 「The inla result collection failed.」を引き起こすことがあるため、
  # COMPUTE_DIC <- TRUE を明示したときだけ有効にする（00_setup.R 参照）。
  ctrl_compute <- if (isTRUE(COMPUTE_DIC)) list(waic = TRUE, dic = TRUE) else list(waic = TRUE)

  cat(sprintf("\n===== [%s] %s : 共変量%d 推定中 =====\n", id, model_def$label, length(covs)))
  t0 <- Sys.time()

  # 実際に inla() を呼ぶ内部関数。
  # with_ascii_wd() で作業ディレクトリをASCIIパスへ退避してから呼ぶ
  # （プロジェクトパスの日本語が inla.exe へ文字化けして渡り、
  #   verbose=FALSE のときに結果回収が失敗する問題への対策。00_setup.R 参照）。
  run_inla <- function(vb) {
    with_ascii_wd({
      if (identical(family, "poisson")) {
        inla(make_formula(covs), family = "poisson", data = df, E = df$offset,
             control.compute = ctrl_compute,
             control.inla = CTRL_INLA, verbose = vb)
      } else {
        inla(make_formula(covs), family = "gaussian", data = df, scale = df$prec_wt,
             control.compute = ctrl_compute,
             control.inla = CTRL_INLA, verbose = vb)
      }
    })
  }

  # 1本のモデルが落ちてもバッチ全体を止めないよう tryCatch で包む。
  # 失敗したモデルはキャッシュに保存せず、fit = NULL と error を返す。
  # なお verbose=FALSE で失敗した場合は、既存スクリプトで実績のある
  # verbose=TRUE で1回だけ自動リトライする（環境依存の回収失敗への保険）。
  fit <- tryCatch(run_inla(INLA_VERBOSE), error = function(e1) {
    if (!isTRUE(INLA_VERBOSE)) {
      cat(sprintf("\n  [%s] verbose=FALSE で失敗（%s）。verbose=TRUE で再試行します…\n",
                  id, conditionMessage(e1)))
      return(tryCatch(run_inla(TRUE), error = function(e2) {
        cat(sprintf("\n  !!! [%s] 再試行も失敗しました: %s\n", id, conditionMessage(e2)))
        structure(list(error = conditionMessage(e2)), class = "sip_fit_error")
      }))
    }
    structure(list(error = conditionMessage(e1)), class = "sip_fit_error")
  })
  elapsed <- as.numeric(difftime(Sys.time(), t0, units = "secs"))

  if (inherits(fit, "sip_fit_error")) {
    cat(sprintf("\n  !!! [%s] 推定に失敗しました: %s\n", id, fit$error))
    cat("      対処のヒント:\n")
    cat("        - 「The inla result collection failed.」が続く場合は、作業ディレクトリの\n")
    cat("          パスに日本語が含まれることが原因の可能性があります。\n")
    cat("          TMP / TEMP を ASCII のみのフォルダに設定して再実行してください（README §3）。\n")
    cat("        - 冒頭で INLA_VERBOSE <- TRUE を設定すると詳細ログが出ます。\n")
    cat("        - メモリ不足が疑われる場合は他のRセッションを終了してください。\n")
    return(list(fit = NULL, elapsed_sec = elapsed, cached = FALSE, error = fit$error))
  }

  cat(sprintf("      完了: %.1f 秒\n", elapsed))
  saveRDS(list(fit = fit, elapsed_sec = elapsed,
               id = id, outcome = outcome, family = family, covs = covs),
          file = cache_path)

  list(fit = fit, elapsed_sec = elapsed, cached = FALSE, error = NA_character_)
}

# ---- 4. レジストリ一括実行 ---------------------------------------------------
# fit_registry(registry, panel, g) : registry の全モデルを順に推定する
fit_registry <- function(registry, panel, g) {
  results <- list()
  failed  <- character(0)
  n_all <- length(registry)
  k <- 0
  for (id in names(registry)) {
    k <- k + 1
    cat(sprintf("\n----- 進捗 %d / %d -----\n", k, n_all))
    res <- fit_model(registry[[id]], panel$df, g,
                     panel$A_constr, panel$e_constr)
    if (is.null(res$fit)) {
      # 失敗したモデルは結果に含めない（下流のレポート生成が落ちないようにする）
      failed <- c(failed, sprintf("%s: %s", id, res$error))
    } else {
      results[[id]] <- res
    }
  }
  if (length(failed) > 0) {
    cat("\n########## 推定に失敗したモデル ##########\n")
    for (f in failed) cat(sprintf("  - %s\n", f))
    cat(sprintf("  （成功 %d / %d モデル。以下のレポートは成功分のみで作成されます）\n",
                length(results), n_all))
  }
  attr(results, "failed") <- failed
  results
}
