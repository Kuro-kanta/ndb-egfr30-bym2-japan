# =============================================================================
# _registry_C.R : A30版で推定する12モデルのレジストリ
# =============================================================================
# 【出典】ブロック定義（SOCIAL_BASE / MED_C / MED_D / BED3 / CLIN_EGFR / IX）は
#   _lib/05_registry.R を使う。
#
# 【モデル一覧（12本）】
#   ★新主分析   C4   腎内 ＋ 一般病院数 − 管理栄養士                （14変数）
#                C4i  C4 ＋ 橋渡し型SC×行政保健師                    （15変数）
#   ★新感度     C5   腎内 ＋ 病床3区分 − 管理栄養士                  （16変数）
#                C5i  C5 ＋ 橋渡し型SC×行政保健師                    （17変数）
#    看護師感度  C4n / C4ni / C5n / C5ni  … 上記＋看護師数
#    参考(旧)    A4 / A4i   腎内 ＋ 一般病院数 ＋ 管理栄養士          （15/16変数）
#    参考(旧主)  B4 / B4i   腎内 − 一般病院数 ＋ 管理栄養士           （14/15変数）
#
#   ※ C4 = 「一般病院数を入れて管理栄養士を外した」構成。
#      新主分析。
#
# 【注意】本パッケージで推定するのは C4 / C4i のみ（00_run.R の設定）。他のモデルは
#   レジストリに定義が残るが、ここでは推定しない。
# =============================================================================

build_registry_a30 <- function(outcome = "eGFR30") {
  stopifnot(outcome == "eGFR30")

  # _lib/05_registry.R で定義済みのブロックが読み込まれていることを確認
  for (nm in c("SOCIAL_BASE", "MED_C", "MED_D", "BED3", "CLIN_EGFR", "IX")) {
    if (!exists(nm)) {
      stop(sprintf("_lib/05_registry.R のブロック '%s' が見つかりません。_setup_A30.R を先に source してください。", nm),
           call. = FALSE)
    }
  }

  DIET <- "dietitians_per_10k_z"
  HOSP <- "hospitals_per_10k_z"
  NUR  <- "nurses_per_10k_z"
  PH   <- "ph_nurses_per_10k_z"
  BR   <- "Bridging_SC_z"

  MED_C2 <- setdiff(MED_C, HOSP)   # B系列: 病院なし・栄養士あり（4変数）
  MED_C4 <- setdiff(MED_C, DIET)   # C系列: 病院あり・栄養士なし（4変数）★新主分析
  MED_C5 <- setdiff(MED_D, DIET)   # C系列: 病床3区分・栄養士なし（6変数）★新感度

  # 既存スクリプトと同一の検証（変数の入れ忘れ・入れ違いをここで落とす）
  stopifnot(
    length(MED_C2) == 4L,
    length(MED_C4) == 4L,
    length(MED_C5) == 6L,
    !(DIET %in% MED_C4), HOSP %in% MED_C4,          # C4 は栄養士なし・病院あり
    !(DIET %in% MED_C5), !(HOSP %in% MED_C5),       # C5 は栄養士なし・病院なし（病床で代替）
    all(BED3 %in% MED_C5)
  )

  CLIN <- CLIN_EGFR

  covs_A4  <- c(SOCIAL_BASE, MED_C,       CLIN)          # 15
  covs_B4  <- c(SOCIAL_BASE, MED_C2,      CLIN)          # 14
  covs_C4  <- c(SOCIAL_BASE, MED_C4,      CLIN)          # 14 ★新主分析
  covs_C4n <- c(SOCIAL_BASE, MED_C4, NUR, CLIN)          # 15
  covs_C5  <- c(SOCIAL_BASE, MED_C5,      CLIN)          # 16 ★新感度
  covs_C5n <- c(SOCIAL_BASE, MED_C5, NUR, CLIN)          # 17

  stopifnot(
    identical(sort(covs_C4),  sort(setdiff(c(SOCIAL_BASE, MED_C,  CLIN), DIET))),
    identical(sort(covs_C4n), sort(c(covs_C4, NUR))),
    identical(sort(covs_C5n), sort(c(covs_C5, NUR))),
    length(covs_A4) == 15L, length(covs_B4) == 14L, length(covs_C4) == 14L,
    length(covs_C4n) == 15L, length(covs_C5) == 16L, length(covs_C5n) == 17L,
    PH %in% covs_C4, BR %in% covs_C4
  )
  cat("  [検証OK] C4 = A4 − 管理栄養士数 / C4n = C4 ＋ 看護師数\n")

  mk <- function(id, role, label, covs) {
    list(id = id, role = role, label = label, covs = covs,
         outcome = outcome, family = "poisson")
  }

  # 対比しやすい順に並べる（主分析 → 交互作用 → 看護師感度 → 病床 → 参考）
  registry <- list(
    mk("C4",   "★新主分析",   "腎内＋一般病院数−管理栄養士",                    covs_C4),
    mk("C4i",  "★新主分析",   "C4 ＋橋渡し型SC×行政保健師",                     c(covs_C4,  IX)),
    mk("C5",   "★新感度",     "腎内＋病床3区分−管理栄養士",                     covs_C5),
    mk("C5i",  "★新感度",     "C5 ＋橋渡し型SC×行政保健師",                     c(covs_C5,  IX)),
    mk("C4n",  "感度(看護師)", "C4 ＋看護師数",                                  covs_C4n),
    mk("C4ni", "感度(看護師)", "C4n ＋橋渡し型SC×行政保健師",                    c(covs_C4n, IX)),
    mk("C5n",  "感度(看護師)", "C5 ＋看護師数（B30版ではVIF基準超過）",           covs_C5n),
    mk("C5ni", "感度(看護師)", "C5n ＋橋渡し型SC×行政保健師（同上）",            c(covs_C5n, IX)),
    mk("A4",   "参考(旧)",     "腎内＋一般病院数＋管理栄養士（従来の分解版）",     covs_A4),
    mk("A4i",  "参考(旧)",     "A4 ＋橋渡し型SC×行政保健師",                     c(covs_A4,  IX)),
    mk("B4",   "参考(旧主)",   "腎内−一般病院数＋管理栄養士（旧主分析）", covs_B4),
    mk("B4i",  "参考(旧主)",   "B4 ＋橋渡し型SC×行政保健師",                     c(covs_B4,  IX))
  )
  names(registry) <- vapply(registry, function(d) d$id, character(1))

  # 交互作用項が「橋渡し型SC×行政保健師」1本だけであることの検証
  for (k in names(registry)) {
    ix_terms <- grep("^Bridging_x_", registry[[k]]$covs, value = TRUE)
    if (length(ix_terms) > 1L || any(ix_terms != IX)) {
      stop(sprintf("[%s] 想定外の交互作用項: %s", k, paste(ix_terms, collapse = ", ")),
           call. = FALSE)
    }
  }
  cat("  [検証OK] 交互作用項は Bridging_x_phnurse の1本のみ\n")

  registry
}


# -----------------------------------------------------------------------------
# check_registry_vars(registry, df)
#   投入する変数がすべてパネルに存在するかを検証する。
# -----------------------------------------------------------------------------
check_registry_vars <- function(registry, df) {
  for (k in names(registry)) {
    miss <- setdiff(registry[[k]]$covs, names(df))
    if (length(miss) > 0) {
      stop(sprintf("[%s] パネルに存在しない変数: %s", k, paste(miss, collapse = ", ")),
           call. = FALSE)
    }
  }
  cat(sprintf("  [検証OK] 全%dモデルの共変量がパネルに存在します\n", length(registry)))
  invisible(TRUE)
}
