# =============================================================================
# 05_registry.R : ★中核★ 共変量ブロック定義とモデルレジストリ
# =============================================================================
# 散在していた7本の分析スクリプト（Step8b / Step8c / Step9a / Step9b /
# SC×保健師の交互作用系 / 病床機能）が個別に持っていた共変量セットを、
# 「ブロックの組み合わせ」として1か所に集約したもの。
# ここを見れば、どのモデルにどの変数が入っているかが一望できる。
#
# =============================================================================
# 【モデルの役割の位置づけ（解釈時に必ず参照すること）】
#
# ■ 主分析（A1 / A2 / A4）
#   A1 PCA版      : 医療アクセスを単一のPCA合成指標に集約した最も倹約的な構成。
#                   社会経済・SC・臨床の各係数を読む際の基準となる。
#   A2 分解版     : PCAを医師数・一般病院数・一般診療所数・行政保健師数・
#                   管理栄養士数の5つに分解した構成。行政保健師数の効果を
#                   直接読むための主分析。
#   A4 腎臓内科版 : A2 の「医師数（医療施設従事）」を「腎臓内科医師数（複数回答）」
#                   に差し替えた構成。CKDに特異的な供給側指標で見た場合の主分析。
#
# ■ 感度分析（A5 / A6 / A7）— 病床版・腎臓内科版
#   A4 の「一般病院数」を病床機能に差し替えた構成を、病床のまとめ方3通りで並置する。
#   A5 3区分版  : 急性期系（高度急性期+急性期）・回復期・慢性期
#   A6 4区分版  : 高度急性期・急性期のみ・回復期・慢性期（急性期系を分割）
#   A7 総病床版 : 総病床の1変数に集約（最も倹約的）
#   病床はすべて **計版（病院＋有床診療所）** を用いる（理由は 02_data.R の
#   BED_PANEL_VARS のコメントを参照）。
#
#   ★ 病床版は「病床機能という新規曝露の探索」ではない。
#      入院医療の供給量を統制してもなお **行政保健師数の効果が頑健か**（識別の確認）を
#      見るための感度分析である。したがって主要な関心は病床変数の係数ではなく、
#      ph_nurses_per_10k_z と Bridging_x_phnurse の安定性にある。
#      病床変数が有意に出た場合も、逆因果（重症者が多い地域に病床が配置される）と
#      交絡（高齢化率・介護施設定員等）を疑い、解釈は慎重に留めること。
#
#   ★ 医師数版の病床モデル（旧 A3 / A3i）は廃止した。
#      理由は2つ。(1) 病床の見せ方を変えても結論が変わらないことの確認が目的である以上、
#      供給側指標を2系統走らせる必要がない。(2) 4区分版では
#      医師数 × 高度急性期病床 r = 0.764 となり最大VIFが 6.03 と基準5を超える
#      （実測 6.034）。腎臓内科版なら同相関は 0.598、最大VIF 3.22 に収まる。
#
#   ★ A6（4区分版）の解釈上の注意: **高度急性期病床が 0 の二次医療圏が毎年 69〜74 存在する**
#      （計版。335圏の約21%）。z化した線形項では「0か否か」の段差を表現できないため、
#      高度急性期の係数は点推定を過度に読まないこと。
#      そもそも高度急性期と急性期を合算した3区分（A5）を既定としているのは、
#      病床機能報告が病棟単位の自主的な報告であり、厚労省「新たな地域医療構想に関する
#      とりまとめ」（2024-12-18）自身が現行制度の課題として
#      「高度急性期と急性期、急性期と回復期の違いがわかりづらい」と指摘しているため。
#      A6 はその区分の曖昧さが結論に影響しないことを示すための感度分析であって、
#      高度急性期・急性期それぞれの固有効果を主張するためのものではない。
#
#   ★ A7（総病床版）の解釈上の注意: **管理栄養士数 × 総病床 r = 0.778** で同居する。
#      最大VIFは 3.23 と基準内だが、この2変数の係数は互いに分離しきれていないため、
#      A7 における管理栄養士数の係数は解釈を保留すること（A7 の目的は保健師の頑健性確認）。
#
# ■ 交互作用（A2i / A4i / A5i / A6i / A7i）
#   対応する主分析・感度分析に Bridging_SC_z × ph_nurses_per_10k_z の積項を
#   1つ追加した構成。橋渡し型SCが行政保健師の効果を増幅するという
#   moderation 仮説の検証。PCA版（A1）は保健師数がPCA合成指標に吸収されて
#   交互作用の対象にできないため、交互作用版を用意していない。
#
# ■ 変数選択に関する2つの原則（絶対に破らないこと）
#   (1) 医師数（医療施設従事）と 腎臓内科医師数（複数回答）は r = 0.726 と
#       強く相関するため、必ず別モデルに分離し同一モデルに同時投入しない。
#       （A2 は医師数、A4〜A7 は腎臓内科。PCA版 A1 はどちらも入れない）
#   (2) 看護師数は全構成で除外する。管理栄養士数は全構成で保持する。
#       （従来は看護師数と管理栄養士数が r=0.836 で競合していたが、
#         看護師数を外したことで管理栄養士数を独立した係数として読める）
#
# =============================================================================
# 【共線性診断の要約（作業時の全構成での結果。本パッケージの C4 / C4i の値は 03_診断_VIF相関_eGFR30.csv を参照）】
#   作業時の全構成で
#     最大VIF 2.55〜3.95（すべて < 4.0） / BKW条件数 3.67〜5.86
#   といずれも基準（VIF<5・条件数<10）を十分に満たす。
#   |r| > 0.7 のペアは次の3系統のみで、いずれも「危険な同居」にはならない。
#     - 医師数 × 腎臓内科医師数 r = 0.726 → 別モデルに分離（原則(1)。A2/A3 と A4/A5）
#     - PCA合成指標 × その構成変数
#         （× 管理栄養士数 r = 0.890 / × 一般病院数 r = 0.720）
#       → A1 と A2〜A5 は排他なので同居しない
#     - 看護師数 × 急性期系病床 r = 0.747 → 看護師数は全モデルで除外（原則(2)）
#   唯一 一般病院数 × 管理栄養士数 r = 0.718 が A2 / A4 / A2i / A4i で同居するが、
#   その構成の最大VIFは 3.53〜3.60 であり実害はない。
#
#   
#     構成            最大VIF   |r|>=0.7 の同居ペア
#     A5 3区分×腎内     2.96     なし
#     A6 4区分×腎内     3.22     なし
#     A7 総病床×腎内    3.23     管理栄養士 × 総病床 r = 0.778 ★注記して残す
#     （参考）3区分×医師数 3.65  なし
#     （参考）4区分×医師数 6.03  医師数 × 高度急性期 r = 0.764 ← このため医師数版は廃止
#   医療資源 × 病床（計版）の相関:
#     腎内(複) : 高度急性期 0.598 / 急性期のみ -0.058 / 急性期系 0.271 / 回復期 -0.023 /
#                慢性期 -0.062 / 総病床 0.083
#     行政保健師: 高度急性期 -0.425 / 急性期のみ 0.325 / 急性期系 0.084 / 回復期 0.256 /
#                慢性期 0.269 / 総病床 0.281  ← いずれも弱く、保健師の推定は安定と見込まれる
#     管理栄養士: 高度急性期 0.056 / 急性期のみ 0.542 / 急性期系 0.559 / 回復期 0.549 /
#                慢性期 0.574 / 総病床 0.778
#   ※ 上記は既存の診断結果の記録であり、実行時には 04_extract.R の vif_check() が
#      毎回再計算して 03_診断_VIF相関_{outcome}.csv に出力する。
# =============================================================================


# ---- 1. 共変量ブロック -------------------------------------------------------

# 社会経済・ソーシャルキャピタルブロック（全モデル共通）
SOCIAL_BASE <- c("特定健診受診率_z", "JADI_rank_z", "Bonding_SC_z", "Bridging_SC_z", "Linking_SC_z")

# アウトカム別の臨床調整ブロック
#   eGFR30  : HbA1c8.0%以上割合を共変量として投入する
#   HbA1c80 : HbA1c8.0%以上はアウトカム側なので投入せず、代謝系（TG/LDL/γGTP）を用いる
CLIN_EGFR <- c("HbA1c_8.0_pct_z", "SBP_140_pct_z", "尿蛋白_2plus_pct_z",
               "BMI_ge25_pct_z", "ヘモグロビン_貧血_pct_z")
CLIN_HBA  <- c("BMI_ge25_pct_z", "SBP_140_pct_z", "TG_150_pct_z",
               "LDL_140_pct_z", "GGT_101_pct_z")

# ---- 病床ブロック（すべて計版＝病院＋有床診療所）----
# BED3 : 急性期系（高度急性期+急性期）・回復期・慢性期  … 既定の3区分
# BED4 : 高度急性期・急性期のみ・回復期・慢性期          … 急性期系を分割した版
# BEDT : 総病床のみ                                      … 最も倹約的な単一指標版
BED3 <- c("beds_acute_all_per_10k_z", "beds_recovery_all_per_10k_z",
          "beds_chronic_all_per_10k_z")
BED4 <- c("beds_high_acute_all_per_10k_z", "beds_acute_only_all_per_10k_z",
          "beds_recovery_all_per_10k_z", "beds_chronic_all_per_10k_z")
BEDT <- c("beds_total_all_per_10k_z")

# 医療資源ブロック（看護師数は全構成で除外、管理栄養士数は全構成で保持）
MED_A <- c("doctors_per_10k_z", "hospitals_per_10k_z", "clinics_per_10k_z",
           "ph_nurses_per_10k_z", "dietitians_per_10k_z")
MED_C <- c("nephrologists_multi_per_10k_z", "hospitals_per_10k_z", "clinics_per_10k_z",
           "ph_nurses_per_10k_z", "dietitians_per_10k_z")
# 病床版の共通土台（一般病院数を病床に差し替える。腎臓内科版で統一）
MED_NEP_BASE <- c("nephrologists_multi_per_10k_z", "clinics_per_10k_z",
                  "ph_nurses_per_10k_z", "dietitians_per_10k_z")
MED_D <- c(MED_NEP_BASE, BED3)   # A5  腎内 × 3区分
MED_E <- c(MED_NEP_BASE, BED4)   # A6  腎内 × 4区分
MED_F <- c(MED_NEP_BASE, BEDT)   # A7  腎内 × 総病床

# 交互作用項（02_data.R で df$Bridging_x_phnurse として作成済み）
IX <- "Bridging_x_phnurse"


# ---- 2. 変数の日本語ラベル対応表（出力の可読性のため）-----------------------
VAR_LABELS <- c(
  # 切片
  "(Intercept)"                   = "切片",
  # 社会経済・ソーシャルキャピタル
  "特定健診受診率_z"              = "特定健診受診率",
  "JADI_rank_z"                   = "地域剥奪指標(JADI)順位",
  "Bonding_SC_z"                  = "結束型SC",
  "Bridging_SC_z"                 = "橋渡し型SC",
  "Linking_SC_z"                  = "連結型SC",
  "Overall_SC_z"                  = "総合SC",
  # 医療アクセス（PCA・分解）
  "Medical_Access_PCA_z"          = "医療アクセスPCA合成指標",
  "doctors_per_10k_z"             = "医師数(医療施設従事)",
  "doctors_notified_per_10k_z"    = "医師数(届出)",
  "hospitals_per_10k_z"           = "一般病院数",
  "clinics_per_10k_z"             = "一般診療所数",
  "ph_nurses_per_10k_z"           = "行政保健師数",
  "nurses_per_10k_z"              = "看護師数",
  "dietitians_per_10k_z"          = "管理栄養士数",
  "nephrologists_multi_per_10k_z" = "腎臓内科医師数(複数回答)",
  "nephrologists_main_per_10k_z"  = "腎臓内科医師数(主たる診療科)",
  # 病床機能（計版＝病院＋有床診療所。現行モデルはすべてこちら）
  "beds_acute_all_per_10k_z"      = "急性期系病床(高度急性期+急性期)",
  "beds_recovery_all_per_10k_z"   = "回復期病床",
  "beds_chronic_all_per_10k_z"    = "慢性期病床",
  "beds_high_acute_all_per_10k_z" = "高度急性期病床",
  "beds_acute_only_all_per_10k_z" = "急性期病床",
  "beds_total_all_per_10k_z"      = "総病床",
  # 病床機能（病院のみ版。従来版の再現用。現行モデルでは未使用）
  "beds_acute_per_10k_z"          = "急性期系病床(病院のみ)",
  "beds_recovery_per_10k_z"       = "回復期病床(病院のみ)",
  "beds_chronic_per_10k_z"        = "慢性期病床(病院のみ)",
  "beds_high_acute_per_10k_z"     = "高度急性期病床(病院のみ)",
  "beds_acute_only_per_10k_z"     = "急性期病床(病院のみ)",
  # 臨床（eGFR30用）
  "HbA1c_8.0_pct_z"               = "HbA1c8.0%以上割合",
  "HbA1c_6.5_pct_z"               = "HbA1c6.5%以上割合",
  "SBP_140_pct_z"                 = "収縮期血圧140以上割合",
  "尿蛋白_2plus_pct_z"            = "尿蛋白2+以上割合",
  "BMI_ge25_pct_z"                = "BMI25以上割合",
  "ヘモグロビン_貧血_pct_z"       = "貧血(ヘモグロビン低値)割合",
  # 代謝系（HbA1c80用）
  "TG_150_pct_z"                  = "中性脂肪150以上割合",
  "LDL_140_pct_z"                 = "LDL140以上割合",
  "GGT_101_pct_z"                 = "γGTP101以上割合",
  # 交互作用
  "Bridging_x_phnurse"            = "橋渡し型SC × 行政保健師数"
)


# ---- 3. 横断比較で注目する変数 ----------------------------------------------
# 06_report.R の「02_主要変数_横断比較」で行に並べる変数。
WATCH_VARS <- c("ph_nurses_per_10k_z",           # 行政保健師数（本研究の主役）
                "dietitians_per_10k_z",          # 管理栄養士数
                "doctors_per_10k_z",             # 医師数（A2 / A2i のみ）
                "nephrologists_multi_per_10k_z", # 腎臓内科医師数（A4〜A7 系）
                "hospitals_per_10k_z",           # 一般病院数（A2 / A4 系のみ）
                "beds_acute_all_per_10k_z",      # 急性期系病床（A5 系のみ）
                "beds_high_acute_all_per_10k_z", # 高度急性期病床（A6 系のみ）
                "beds_acute_only_all_per_10k_z", # 急性期病床（A6 系のみ）
                "beds_recovery_all_per_10k_z",   # 回復期病床（A5 / A6 系）
                "beds_chronic_all_per_10k_z",    # 慢性期病床（A5 / A6 系）
                "beds_total_all_per_10k_z",      # 総病床（A7 系のみ）
                "Bridging_SC_z",                 # 橋渡し型SC（主効果）
                "Bridging_x_phnurse")            # 交互作用項（*i モデルのみ）


# ---- 4. モデルレジストリ -----------------------------------------------------
# build_registry(outcome)
#   outcome = "eGFR30"  → family = "poisson"  / 臨床ブロック = CLIN_EGFR
#   outcome = "HbA1c80" → family = "gaussian" / 臨床ブロック = CLIN_HBA
#   戻り値: 名前付きlist（要素は id / role / label / covs / outcome / family）
build_registry <- function(outcome) {
  stopifnot(outcome %in% c("eGFR30", "HbA1c80"))
  CLIN   <- if (outcome == "eGFR30") CLIN_EGFR else CLIN_HBA
  family <- if (outcome == "eGFR30") "poisson" else "gaussian"

  covs_A1 <- c(SOCIAL_BASE, "Medical_Access_PCA_z", CLIN)
  covs_A2 <- c(SOCIAL_BASE, MED_A, CLIN)
  covs_A4 <- c(SOCIAL_BASE, MED_C, CLIN)
  covs_A5 <- c(SOCIAL_BASE, MED_D, CLIN)   # 腎内 × 病床3区分（計）
  covs_A6 <- c(SOCIAL_BASE, MED_E, CLIN)   # 腎内 × 病床4区分（計）
  covs_A7 <- c(SOCIAL_BASE, MED_F, CLIN)   # 腎内 × 総病床（計）

  defs <- list(
    list(id = "A1",  role = "主分析",   label = "PCA版（医療アクセスを単一指標に集約）",
         covs = covs_A1),
    list(id = "A2",  role = "主分析",   label = "分解版（医師数・看護師除く）",
         covs = covs_A2),
    list(id = "A4",  role = "主分析",   label = "腎臓内科版（医師数→腎臓内科・複数回答）",
         covs = covs_A4),
    list(id = "A5",  role = "感度分析", label = "腎内×病床3区分版（急性期系・回復期・慢性期／計）",
         covs = covs_A5),
    list(id = "A6",  role = "感度分析", label = "腎内×病床4区分版（高度急性期と急性期を分離／計）",
         covs = covs_A6),
    list(id = "A7",  role = "感度分析", label = "腎内×総病床版（病床を単一指標に集約／計）",
         covs = covs_A7),
    list(id = "A2i", role = "交互作用", label = "分解版＋橋渡し型SC×行政保健師",
         covs = c(covs_A2, IX)),
    list(id = "A4i", role = "交互作用", label = "腎内版＋橋渡し型SC×行政保健師",
         covs = c(covs_A4, IX)),
    list(id = "A5i", role = "交互作用", label = "腎内×病床3区分版＋橋渡し型SC×行政保健師",
         covs = c(covs_A5, IX)),
    list(id = "A6i", role = "交互作用", label = "腎内×病床4区分版＋橋渡し型SC×行政保健師",
         covs = c(covs_A6, IX)),
    list(id = "A7i", role = "交互作用", label = "腎内×総病床版＋橋渡し型SC×行政保健師",
         covs = c(covs_A7, IX))
  )

  for (i in seq_along(defs)) {
    defs[[i]]$outcome <- outcome
    defs[[i]]$family  <- family
  }
  names(defs) <- vapply(defs, function(d) d$id, character(1))
  defs
}

# レジストリの内容を標準出力に一覧表示する
print_registry <- function(registry) {
  cat("\n=== モデルレジストリ ===\n")
  for (id in names(registry)) {
    d <- registry[[id]]
    cat(sprintf("  %-4s [%-6s] %2d変数  %s\n", d$id, d$role, length(d$covs), d$label))
  }
}
