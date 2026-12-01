# =============================================================================
# tables_extra.R : 比較表とまとめ（00_run_extra.R から別プロセスで呼ばれる。INLA は呼ばない）
# =============================================================================
# 出力（<batch>/）:
#   01_RR表_臨床除外.csv     変数 × C4・C4nu・C4nc・C4i・C4inu・C4inc
#   02_RR表_未調整.csv       変数 × 未調整（単変量）・調整（C4）・調整（C4i）
#   03_RR表_交互作用_未調整.csv  UIX（橋渡し型SC＋行政保健師数＋積のみ）と C4i
#   04_WAIC.csv              22本の WAIC（期待数Eが共通なので本数の間で比較できる）
#   05_判定の変化.csv         「95%CrIが1を含まない」の判定が主分析（C4/C4i）から変わった係数
#   比較まとめ_追加モデル.md
# C4・C4i の列は E1 キットの参照実行（論文の数値の出どころ）の値を使う。
# この実行での再推定値との差は fit/03_outputs/91_参照再現.csv。
# =============================================================================
a <- commandArgs(trailingOnly = TRUE)
if (length(a) != 1L) stop("Usage: tables_extra.R <batch>", call. = FALSE)
batch <- normalizePath(a[1], winslash = "/", mustWork = TRUE)
here <- Sys.getenv("EXTRA_HERE")
source(file.path(here, "R", "extra_common.R"), encoding = "UTF-8")
out <- file.path(batch, "fit", "03_outputs")

co <- ex_read(file.path(out, "02_全係数_ロング.csv"))
co <- co[co$model_id != "C4" & co$model_id != "C4i", c("model_id", "variable", "label_ja", "mean", "q025", "q975")]
ref <- ex_read(file.path(batch, "reference", "01_全係数_ロング_eGFR30.csv"))
ref <- data.frame(model_id = ref$model_id, variable = ref$variable, label_ja = ref[["日本語ラベル"]],
                  mean = ref$mean, q025 = ref$q025, q975 = ref$q975, stringsAsFactors = FALSE)
co <- rbind(ref[ref$model_id %in% EXTRA_REF_MODELS, ], co)
co$excl1 <- co$q025 > 0 | co$q975 < 0
co$cell <- ex_cell(co$mean, co$q025, co$q975)
defs <- ex_read(file.path(out, "00_モデル定義.csv"))
mt <- ex_read(file.path(out, "01_モデル一覧_WAIC.csv"))
ref_run <- sub("^reference_run=", "", readLines(file.path(batch, "reference_run.txt"), warn = FALSE)[1])

getc <- function(mid, v, what = "cell") {
  s <- co[co$model_id == mid & co$variable == v, ]
  if (!nrow(s)) return(if (what == "cell") "—" else NA)
  s[[what]][1]
}
vars_C4i <- ref$variable[ref$model_id == "C4i"]          # 切片＋14変数＋積（主分析の並び）
lab <- setNames(ref$label_ja[ref$model_id == "C4i"], vars_C4i)
key <- c("ph_nurses_per_10k_z", "Bridging_SC_z", "Bonding_SC_z", "JADI_rank_z", "Bridging_x_phnurse")

# ---- A. 臨床除外 ---------------------------------------------------------------
colsA <- c("C4", "C4nu", "C4nc", "C4i", "C4inu", "C4inc")
tabA <- data.frame(variable = vars_C4i, label = unname(lab[vars_C4i]), stringsAsFactors = FALSE)
for (m in colsA) tabA[[m]] <- vapply(vars_C4i, function(v) getc(m, v), character(1))
ex_write(tabA, file.path(batch, "01_RR表_臨床除外.csv"))

# ---- B. 未調整（単変量） ----------------------------------------------------------
covs14 <- setdiff(vars_C4i, c("(Intercept)", "Bridging_x_phnurse"))
uid <- vapply(covs14, function(v) defs$id[which(defs$group == "未調整" & !is.na(defs$covariates) & defs$covariates == v)], character(1))
ex_assert(length(uid) == 14L && !anyDuplicated(uid), "単変量モデルと変数の対応が取れません")
tabB <- data.frame(variable = covs14, label = unname(lab[covs14]), model_unadj = unname(uid),
                   unadjusted = vapply(seq_along(covs14), function(k) getc(uid[k], covs14[k]), character(1)),
                   adjusted_C4 = vapply(covs14, function(v) getc("C4", v), character(1)),
                   adjusted_C4i = vapply(covs14, function(v) getc("C4i", v), character(1)),
                   stringsAsFactors = FALSE)
ex_write(tabB, file.path(batch, "02_RR表_未調整.csv"))
ixv <- c("Bridging_SC_z", "ph_nurses_per_10k_z", "Bridging_x_phnurse")
tabC <- data.frame(variable = ixv, label = unname(lab[ixv]),
                   UIX = vapply(ixv, function(v) getc("UIX", v), character(1)),
                   C4i = vapply(ixv, function(v) getc("C4i", v), character(1)), stringsAsFactors = FALSE)
ex_write(tabC, file.path(batch, "03_RR表_交互作用_未調整.csv"))

# ---- C. WAIC --------------------------------------------------------------------
wa <- mt[, c("id", "group", "label", "n_covs", "WAIC", "p_eff")]
wa$dWAIC_vs_C4 <- round(wa$WAIC - wa$WAIC[wa$id == "C4"], 1)
wa$dWAIC_vs_C4i <- round(wa$WAIC - wa$WAIC[wa$id == "C4i"], 1)
ex_write(wa, file.path(batch, "04_WAIC.csv"))

# ---- D. 判定の変化 ----------------------------------------------------------------
cmp <- list()
for (p in list(c("C4nu", "C4"), c("C4nc", "C4"), c("C4inu", "C4i"), c("C4inc", "C4i"))) {
  s <- co[co$model_id == p[1] & co$variable != "(Intercept)", ]
  for (k in seq_len(nrow(s))) {
    b <- co[co$model_id == p[2] & co$variable == s$variable[k], ]
    cmp[[length(cmp) + 1L]] <- data.frame(comparison = paste(p[1], "vs", p[2]), variable = s$variable[k],
      label = s$label_ja[k], diff_logRR = round(s$mean[k] - b$mean, 4), excl1_main = b$excl1, excl1_alt = s$excl1[k],
      changed = b$excl1 != s$excl1[k], stringsAsFactors = FALSE)
  }
}
for (k in seq_along(covs14)) {
  s <- co[co$model_id == uid[k] & co$variable == covs14[k], ]; b <- co[co$model_id == "C4" & co$variable == covs14[k], ]
  cmp[[length(cmp) + 1L]] <- data.frame(comparison = paste(uid[k], "vs C4"), variable = covs14[k], label = s$label_ja,
    diff_logRR = round(s$mean - b$mean, 4), excl1_main = b$excl1, excl1_alt = s$excl1, changed = b$excl1 != s$excl1,
    stringsAsFactors = FALSE)
}
for (v in ixv) {
  s <- co[co$model_id == "UIX" & co$variable == v, ]; b <- co[co$model_id == "C4i" & co$variable == v, ]
  cmp[[length(cmp) + 1L]] <- data.frame(comparison = "UIX vs C4i", variable = v, label = s$label_ja,
    diff_logRR = round(s$mean - b$mean, 4), excl1_main = b$excl1, excl1_alt = s$excl1, changed = b$excl1 != s$excl1,
    stringsAsFactors = FALSE)
}
cmp <- do.call(rbind, cmp)
ex_write(cmp, file.path(batch, "05_判定の変化.csv"))

# ---- Markdown -------------------------------------------------------------------
bold <- function(v, s) ifelse(v %in% key, paste0("**", s, "**"), s)
md <- c("# 尿蛋白2+以上版 追加モデル（臨床指標を除いたモデル・未調整モデル）結果まとめ", "",
        sprintf("作成: %s JST", format(Sys.time(), "%Y-%m-%d %H:%M", tz = "Asia/Tokyo")), "",
        sprintf("- 参照（C4・C4i の列）: code/main_analysis（E1期待数＋尿蛋白2+以上）の主分析 `%s`", basename(ref_run)),
        "- ほかの列: この実行での推定。モデル構造（BYM2＋RW1＋地域年iid）・事前分布・期待数E・z化は主分析と同一で、共変量だけが違う",
        "- RR (95%CrI)。* は95%CrIが1を含まない。期待数Eはすべて同じなので、WAIC は22本の間で比較できる", "",
        "## A. 臨床指標を除いたモデル", "",
        "| 変数 | C4（主分析） | C4 − 尿蛋白 | C4 − 臨床5指標 | C4i（主分析） | C4i − 尿蛋白 | C4i − 臨床5指標 |",
        "|---|---|---|---|---|---|---|",
        sprintf("| %s | %s |", bold(tabA$variable, tabA$label), apply(tabA[colsA], 1, paste, collapse = " | ")), "",
        "## B. 未調整（単変量）モデルと主分析", "",
        "未調整＝共変量を1つだけ入れたモデル（期待数Eによる性・年齢の間接標準化と、空間・時間のランダム効果は主分析と同じ）。", "",
        "| 変数 | 未調整 | 調整（C4） | 調整（C4i） |", "|---|---|---|---|",
        sprintf("| %s | %s | %s | %s |", bold(tabB$variable, tabB$label), tabB$unadjusted, tabB$adjusted_C4, tabB$adjusted_C4i), "",
        "### 交互作用（UIX＝橋渡し型SC＋行政保健師数＋積のみ）", "",
        "| 変数 | 未調整（UIX） | 調整（C4i） |", "|---|---|---|",
        sprintf("| %s | %s | %s |", tabC$label, tabC$UIX, tabC$C4i), "",
        "## C. WAIC", "",
        "| ID | 群 | モデル | 共変量の数 | WAIC | C4との差 | C4iとの差 |", "|---|---|---|---|---|---|---|",
        sprintf("| %s | %s | %s | %d | %.1f | %+.1f | %+.1f |", wa$id, wa$group, wa$label, wa$n_covs, wa$WAIC,
                wa$dWAIC_vs_C4, wa$dWAIC_vs_C4i), "",
        "## D. 主分析から「95%CrIが1を含まない」の判定が変わった係数", "")
ch <- cmp[cmp$changed, ]
md <- c(md, if (nrow(ch)) sprintf("- %s：%s　主分析 %s → %s（log RR 差 %+.4f）", ch$comparison, ch$label,
                                    ifelse(ch$excl1_main, "含まない", "含む"), ifelse(ch$excl1_alt, "含まない", "含む"), ch$diff_logRR)
        else "- なし")
rp <- ex_read(file.path(out, "91_参照再現.csv"))
md <- c(md, "", "## 確認", "",
        sprintf("- 22本すべて mode.status = 0、y・E は主分析の検査済みパネルと一致（fit/03_outputs/90_推定検査.csv）"),
        sprintf("- C4・C4i の再推定と参照実行の差：対数スケールで最大 %.4f（fit/03_outputs/91_参照再現.csv）",
                max(abs(c(rp$d_mean, rp$d_q025, rp$d_q975)))))
ex_write_text(md, file.path(batch, "比較まとめ_追加モデル.md"))
cat(md, sep = "\n")
cat("\nTABLES_DONE\n")
