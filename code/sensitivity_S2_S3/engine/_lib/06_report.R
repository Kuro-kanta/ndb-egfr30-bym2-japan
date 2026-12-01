# =============================================================================
# 06_report.R : 全モデル結果の集計と出力（CSV × 4〜5 ＋ Markdownレポート）
# =============================================================================
# 出力先 : 03_outputs/
# 文字コード : UTF-8（BOM付き。Excelでそのまま開ける）
#
#   00_モデル一覧_{outcome}.csv       … id/role/label/変数数/WAIC/DIC/最大VIF/BKW/実行時間
#   01_全係数_ロング_{outcome}.csv    … 全モデル×全変数の係数（Poissonは RR 系列付き）
#   02_主要変数_横断比較_{outcome}.csv… 注目変数を行・モデルIDを列にしたワイド表
#   03_診断_VIF相関_{outcome}.csv     … VIF / BKW条件数 / 高相関ペア
#   04_ハイパーパラメータ_{outcome}.csv … BYM2 precision・phi、RW1・iid precision 等
#   実行レポート_{outcome}.md         … 人が読むための要約（Markdown表）
# =============================================================================

# ---- 0. Markdown表の生成 -----------------------------------------------------
md_table <- function(x) {
  if (is.null(x) || nrow(x) == 0) return("（該当データなし）")
  cx <- x
  for (j in seq_along(cx)) {
    col <- cx[[j]]
    if (is.numeric(col)) {
      cx[[j]] <- format(col, trim = TRUE, scientific = FALSE)
    } else {
      cx[[j]] <- as.character(col)
    }
    cx[[j]][is.na(x[[j]])] <- "NA"
    cx[[j]][cx[[j]] == ""] <- "-"
  }
  hdr <- paste0("| ", paste(names(cx), collapse = " | "), " |")
  sep <- paste0("|", paste(rep(" --- ", ncol(cx)), collapse = "|"), "|")
  body <- character(nrow(cx))
  for (i in seq_len(nrow(cx))) {
    body[i] <- paste0("| ", paste(vapply(cx, function(cc) cc[i], character(1)), collapse = " | "), " |")
  }
  c(hdr, sep, body)
}

# ---- 1. モデル一覧 -----------------------------------------------------------
build_model_table <- function(registry, results, vifs) {
  ids <- names(registry)
  tb <- data.frame(
    id     = ids,
    role   = vapply(ids, function(k) registry[[k]]$role,  character(1)),
    label  = vapply(ids, function(k) registry[[k]]$label, character(1)),
    n_covs = vapply(ids, function(k) length(registry[[k]]$covs), integer(1)),
    WAIC   = round(vapply(ids, function(k) get_waic(results[[k]]$fit), numeric(1)), 1),
    DIC    = round(vapply(ids, function(k) get_dic(results[[k]]$fit),  numeric(1)), 1),
    max_VIF = round(vapply(ids, function(k) vifs[[k]]$max_vif, numeric(1)), 3),
    BKW_kappa = round(vapply(ids, function(k) vifs[[k]]$kappa, numeric(1)), 3),
    elapsed_sec = round(vapply(ids, function(k) results[[k]]$elapsed_sec, numeric(1)), 1),
    stringsAsFactors = FALSE, row.names = NULL, check.names = FALSE)
  if (all(is.na(tb$WAIC))) {
    tb$dWAIC_vs_best <- NA_real_
  } else {
    tb$dWAIC_vs_best <- round(tb$WAIC - min(tb$WAIC, na.rm = TRUE), 1)
  }
  tb
}

# ---- 2. 全係数（ロング形式）--------------------------------------------------
build_coef_long <- function(registry, results) {
  parts <- lapply(names(registry), function(k) {
    extract_coefs(results[[k]]$fit, registry[[k]])
  })
  do.call(rbind, parts)
}

# ---- 3. ハイパーパラメータ（ロング形式）--------------------------------------
build_hyper_long <- function(registry, results) {
  parts <- lapply(names(registry), function(k) {
    extract_hyper(results[[k]]$fit, registry[[k]])
  })
  parts <- parts[!vapply(parts, is.null, logical(1))]
  if (length(parts) == 0) return(NULL)
  do.call(rbind, parts)
}

# ---- 4. 主要変数の横断比較（ワイド表）----------------------------------------
# 行 = WATCH_VARS、列 = モデルID。セルは「推定値 [95%CI下限, 上限]（有意なら*）」。
# Poisson は RR、Gaussian は係数（log-SMRスケール）を表示する。
build_watch_wide <- function(coef_long, registry, family) {
  ids <- names(registry)
  fmt_cell <- function(sub) {
    if (nrow(sub) == 0) return("")
    if (identical(family, "poisson")) {
      sprintf("%.3f [%.3f, %.3f]%s", sub$RR[1], sub$RR_lo[1], sub$RR_hi[1], sub$significant[1])
    } else {
      sprintf("%.4f [%.4f, %.4f]%s", sub$mean[1], sub$q025[1], sub$q975[1], sub$significant[1])
    }
  }
  rows <- list()
  for (v in WATCH_VARS) {
    rec <- list(variable = v, label_ja = var_label(v))
    for (id in ids) {
      sub <- coef_long[coef_long$model_id == id & coef_long$variable == v, , drop = FALSE]
      rec[[id]] <- fmt_cell(sub)
    }
    rows[[length(rows) + 1]] <- as.data.frame(rec, stringsAsFactors = FALSE, check.names = FALSE)
  }
  out <- do.call(rbind, rows)
  attr(out, "metric") <- if (identical(family, "poisson")) "RR" else "beta"
  out
}

# ---- 5. 共線性診断テーブル ---------------------------------------------------
# type = "VIF"（変数ごと）/ "BKW条件数"（モデル全体）/ "相関"（|r|>=0.5 のペア）
build_diag_table <- function(registry, vifs, df, r_threshold = 0.5) {
  rows <- list()
  for (id in names(registry)) {
    md <- registry[[id]]; v <- vifs[[id]]
    tb <- v$tbl
    for (i in seq_len(nrow(tb))) {
      rows[[length(rows) + 1]] <- data.frame(
        model_id = id, type = "VIF",
        item1 = tb$variable[i], item1_ja = var_label(tb$variable[i]),
        item2 = "", item2_ja = "",
        value = round(tb$VIF[i], 3),
        judge = ifelse(tb$VIF[i] < 5, "OK", "★VIF>=5"),
        stringsAsFactors = FALSE, row.names = NULL, check.names = FALSE)
    }
    rows[[length(rows) + 1]] <- data.frame(
      model_id = id, type = "BKW条件数",
      item1 = "(モデル全体)", item1_ja = "(モデル全体)",
      item2 = "", item2_ja = "",
      value = round(v$kappa, 3),
      judge = ifelse(v$kappa < 10, "OK", "★条件数>=10"),
      stringsAsFactors = FALSE, row.names = NULL, check.names = FALSE)

    X <- df[, md$covs, drop = FALSE]
    Rm <- cor(X, use = "pairwise.complete.obs")
    cb <- utils::combn(md$covs, 2)
    for (j in seq_len(ncol(cb))) {
      rr <- Rm[cb[1, j], cb[2, j]]
      if (!is.na(rr) && abs(rr) >= r_threshold) {
        rows[[length(rows) + 1]] <- data.frame(
          model_id = id, type = "相関",
          item1 = cb[1, j], item1_ja = var_label(cb[1, j]),
          item2 = cb[2, j], item2_ja = var_label(cb[2, j]),
          value = round(rr, 3),
          judge = ifelse(abs(rr) < 0.7, "OK", "★|r|>=0.7"),
          stringsAsFactors = FALSE, row.names = NULL, check.names = FALSE)
      }
    }
  }
  do.call(rbind, rows)
}

# ---- 6. Markdownレポート -----------------------------------------------------
build_report_md <- function(outcome, model_tbl, watch_wide, diag_tbl, hyper_long, registry) {
  metric_name <- if (identical(registry[[1]]$family, "poisson")) {
    "RR（率比 = exp(係数)）"
  } else {
    "β（log(SMR)スケールの係数）"
  }
  outcome_desc <- if (outcome == "eGFR30") {
    "eGFR<30（CKD重症度）人数 / Poisson-BYM2 / E = offset"
  } else {
    "HbA1c≥8.0% の log(SMR) / Gaussian-BYM2 / scale = 観測件数（精度重み）"
  }

  L <- character(0)
  L <- c(L, sprintf("# 実行レポート: %s（6時点 BYM2 モデルレジストリ）", outcome))
  L <- c(L, "")
  L <- c(L, sprintf("- 生成日時: %s", format(Sys.time(), "%Y-%m-%d %H:%M:%S")))
  L <- c(L, sprintf("- アウトカム: %s", outcome_desc))
  L <- c(L, sprintf("- 分析単位: 二次医療圏 × 6時点（2018〜2023年, N*T = %d）", 335 * 6))
  L <- c(L, "- モデル構造: BYM2（空間）+ RW1（時間）+ iid Type I 時空間交互作用（二重和ゼロ制約）")
  L <- c(L, sprintf("- 係数の表示指標: %s", metric_name))
  L <- c(L, "")

  L <- c(L, "## 1. モデル一覧")
  L <- c(L, "")
  mt <- model_tbl
  names(mt) <- c("id", "role", "label", "変数数", "WAIC", "DIC",
                 "最大VIF", "BKW条件数", "実行時間(秒)", "WAIC差(最良比)")
  L <- c(L, md_table(mt))
  L <- c(L, "")
  L <- c(L, "**役割の位置づけ**")
  L <- c(L, "")
  L <- c(L, "- 主分析 A1 / A2 / A4: 医療アクセスの表現を「PCA集約」「分解（医師数）」「分解（腎臓内科）」の3通りで並置する。")
  L <- c(L, "- 感度分析 A5 / A6 / A7: A4 の一般病院数を病床に差し替えた構成を、病床のまとめ方3通り（3区分 / 4区分 / 総病床）で並置する。新規曝露の探索ではなく、**入院医療の供給量を統制しても行政保健師数の効果が頑健か（識別）** を確認するための感度分析。")
  L <- c(L, "- 交互作用 A2i / A4i / A5i / A6i / A7i: 橋渡し型SC × 行政保健師数の積項を追加した構成。")
  L <- c(L, "- 病床はすべて **計版（病院＋有床診療所）**。病院のみ版との比較では全変数のRRが小数第3位まで一致したため、定義がより網羅的な計版を既定とした。")
  L <- c(L, "- 病床版の供給側指標は腎臓内科医師数（複数回答）に統一した。医師数版の病床モデル（旧 A3 / A3i）は、4区分版で 医師数 × 高度急性期病床 r = 0.764 により最大VIFが 6.03 と基準5を超えるため廃止した。")
  L <- c(L, "- 医師数と腎臓内科医師数は r = 0.726 と強相関のため、必ず別モデルに分離している（同一モデルに同時投入しない）。")
  L <- c(L, "- 看護師数は全構成で除外し、管理栄養士数を残している。")
  L <- c(L, "- **A6 の高度急性期病床は、0 の二次医療圏が毎年 69〜74（約21%）存在する**ため点推定を過度に読まないこと。急性期系を合算した A5 を既定とするのは、病床機能報告が病棟単位の自主的な報告であり、厚労省「新たな地域医療構想に関するとりまとめ」（2024-12-18）自身が「高度急性期と急性期、急性期と回復期の違いがわかりづらい」と課題を挙げているため。")
  L <- c(L, "- **A7 / A7i では 管理栄養士数 × 総病床 r = 0.778 が同居する**ため、この2モデルの管理栄養士数の係数は解釈を保留すること。")
  L <- c(L, "")

  L <- c(L, "## 2. WAIC比較（小さいほど予測良好）")
  L <- c(L, "")
  wt <- model_tbl[order(model_tbl$WAIC), c("id", "role", "label", "WAIC", "DIC", "dWAIC_vs_best")]
  names(wt) <- c("id", "role", "label", "WAIC", "DIC", "WAIC差(最良比)")
  L <- c(L, md_table(wt))
  L <- c(L, "")
  L <- c(L, "※ 共変量セットが異なるモデル間のWAIC比較は「どの表現が予測的に優れるか」の目安であり、")
  L <- c(L, "   係数解釈の優先順位を直接決めるものではない。主分析の位置づけは §1 の役割欄に従うこと。")
  L <- c(L, "")

  L <- c(L, "## 3. 主要変数の横断比較")
  L <- c(L, "")
  L <- c(L, sprintf("セルは `%s [95%%信用区間下限, 上限]`。末尾の `*` は95%%CrIが%sをまたがないことを示す。空欄（-）はそのモデルに当該変数が入っていないことを示す。",
                    if (identical(registry[[1]]$family, "poisson")) "RR" else "β",
                    if (identical(registry[[1]]$family, "poisson")) "1" else "0"))
  L <- c(L, "")
  ww <- watch_wide
  names(ww)[1:2] <- c("変数", "日本語ラベル")
  L <- c(L, md_table(ww))
  L <- c(L, "")

  L <- c(L, "## 4. 共線性診断サマリ")
  L <- c(L, "")
  dg <- model_tbl[, c("id", "label", "max_VIF", "BKW_kappa")]
  dg$VIF判定 <- ifelse(dg$max_VIF < 5, "OK", "★要検討")
  dg$条件数判定 <- ifelse(dg$BKW_kappa < 10, "OK", "★要検討")
  names(dg) <- c("id", "label", "最大VIF", "BKW条件数", "VIF判定", "条件数判定")
  L <- c(L, md_table(dg))
  L <- c(L, "")
  hi_cor <- diag_tbl[diag_tbl$type == "相関" & abs(diag_tbl$value) >= 0.7, , drop = FALSE]
  L <- c(L, sprintf("同一モデル内で |r| >= 0.7 のペア: **%d件**", nrow(hi_cor)))
  L <- c(L, "")
  if (nrow(hi_cor) > 0) {
    hc <- hi_cor[, c("model_id", "item1_ja", "item2_ja", "value")]
    names(hc) <- c("model_id", "変数1", "変数2", "r")
    L <- c(L, md_table(hc))
    L <- c(L, "")
  }

  if (!is.null(hyper_long)) {
    L <- c(L, "## 5. ハイパーパラメータ（空間・時間・交互作用の分散成分）")
    L <- c(L, "")
    L <- c(L, "BYM2 の `Phi for idarea` が構造化（空間相関）成分の割合を表す。詳細は `04_ハイパーパラメータ_*.csv` を参照。")
    L <- c(L, "")
    phi <- hyper_long[grepl("^Phi", hyper_long$parameter), c("model_id", "parameter", "mean", "q025", "q975")]
    if (nrow(phi) > 0) {
      names(phi) <- c("model_id", "parameter", "平均", "2.5%", "97.5%")
      L <- c(L, md_table(phi))
      L <- c(L, "")
    }
  }

  L <- c(L, "## 6. 確認手順")
  L <- c(L, "")
  L <- c(L, "1. §3 で `行政保健師数` が A2 / A4（主分析）と A5 / A6 / A7（病床版）を通じて同方向・同程度に保たれているか（作業時の構成では RR 0.92〜0.93。本パッケージの値は `01_全係数_ロング_eGFR30.csv` を参照）を確認する。これが病床の見せ方を変えても結論が動かないことの合否判定。")
  L <- c(L, "2. `管理栄養士数` の係数を併せて確認する。ただし A7 / A7i は総病床と r = 0.778 で同居するため解釈保留。")
  L <- c(L, "3. A2 と A4 で `医師数` / `腎臓内科医師数` を読み比べ、供給側指標の選択で結論が変わらないかを確認する。")
  L <- c(L, "4. 交互作用モデル（*i）で `橋渡し型SC × 行政保健師数` の符号と有意性が5構成で一貫しているかを確認する。")
  L <- c(L, "5. §4 で最大VIF<5・BKW条件数<10 が全モデルで満たされていることを確認する。")
  L <- c(L, "6. A5（3区分）と A6（4区分）で結論が変わらないかを確認する。急性期系の効果が `急性期病床` と `高度急性期病床` のどちらに由来するかは A6 で読めるが、高度急性期は 0 の圏が約21%あるため点推定を過度に読まない。")
  L <- c(L, "7. 病床変数が有意な場合は、逆因果（重症者が多い地域に病床が配置される）と交絡（高齢化率・介護施設定員等）を疑い、解釈は慎重に留める。")
  L <- c(L, "")
  L
}

# ---- 7. 一括出力 -------------------------------------------------------------
# write_reports(outcome, registry, results, vifs, df)
write_reports <- function(outcome, registry, results, vifs, df, out_dir = OUT_DIR) {
  family <- registry[[1]]$family

  # 推定に失敗したモデルは results に含まれない（03_fit.R の
  # fit_registry が除外する）。以降の集計は registry 全体を走査するため、
  # ここで「推定に成功したモデルだけ」に registry を絞り込んでおかないと
  # results[[k]] が NULL となって vapply が落ちる。
  ok_ids <- names(registry)[vapply(names(registry),
                                   function(k) !is.null(results[[k]]) && !is.null(results[[k]]$fit),
                                   logical(1))]
  if (length(ok_ids) == 0L) {
    stop("推定に成功したモデルが1つもありません。レポートを作成できません。")
  }
  if (length(ok_ids) < length(registry)) {
    dropped <- setdiff(names(registry), ok_ids)
    cat(sprintf("\n[レポート] 推定に失敗した %d モデルを除外します: %s\n",
                length(dropped), paste(dropped, collapse = ", ")))
    registry <- registry[ok_ids]
    vifs     <- vifs[ok_ids]
  }

  model_tbl  <- build_model_table(registry, results, vifs)
  coef_long  <- build_coef_long(registry, results)
  hyper_long <- build_hyper_long(registry, results)
  watch_wide <- build_watch_wide(coef_long, registry, family)
  diag_tbl   <- build_diag_table(registry, vifs, df)

  # --- CSV 保存（列名を日本語に整えてから）---
  mt <- model_tbl
  names(mt) <- c("id", "role", "label", "変数数", "WAIC", "DIC",
                 "最大VIF", "BKW条件数", "実行時間(秒)", "WAIC差(最良比)")
  save_csv_excel(mt, file.path(out_dir, sprintf("00_モデル一覧_%s.csv", outcome)))

  cl <- coef_long
  nm <- names(cl)
  nm[nm == "model_label"] <- "モデル名"
  nm[nm == "label_ja"]    <- "日本語ラベル"
  names(cl) <- nm
  save_csv_excel(cl, file.path(out_dir, sprintf("01_全係数_ロング_%s.csv", outcome)))

  ww <- watch_wide
  names(ww)[1:2] <- c("変数", "日本語ラベル")
  save_csv_excel(ww, file.path(out_dir, sprintf("02_主要変数_横断比較_%s.csv", outcome)))

  dt <- diag_tbl
  names(dt) <- c("model_id", "診断種別", "変数1", "変数1_日本語", "変数2", "変数2_日本語", "値", "判定")
  save_csv_excel(dt, file.path(out_dir, sprintf("03_診断_VIF相関_%s.csv", outcome)))

  if (!is.null(hyper_long)) {
    save_csv_excel(hyper_long, file.path(out_dir, sprintf("04_ハイパーパラメータ_%s.csv", outcome)))
  }

  # --- Markdownレポート ---
  md <- build_report_md(outcome, model_tbl, watch_wide, diag_tbl, hyper_long, registry)
  save_text_utf8(md, file.path(out_dir, sprintf("実行レポート_%s.md", outcome)))

  cat(sprintf("\n出力完了: %s\n", out_dir))
  cat(sprintf("  00_モデル一覧_%s.csv\n", outcome))
  cat(sprintf("  01_全係数_ロング_%s.csv\n", outcome))
  cat(sprintf("  02_主要変数_横断比較_%s.csv\n", outcome))
  cat(sprintf("  03_診断_VIF相関_%s.csv\n", outcome))
  if (!is.null(hyper_long)) cat(sprintf("  04_ハイパーパラメータ_%s.csv\n", outcome))
  cat(sprintf("  実行レポート_%s.md\n", outcome))

  invisible(list(model_tbl = model_tbl, coef_long = coef_long,
                 watch_wide = watch_wide, diag_tbl = diag_tbl,
                 hyper_long = hyper_long))
}
