# Extra models: unadjusted models and models without the clinical covariates (appendix Table S6)

The same input, model structure (BYM2 + RW1 + Type I space–time interaction), priors and expected counts as the main analysis, with different sets of covariates; 22 models are fitted in one run.

| Group | IDs | Covariates | Models |
|---|---|---|---|
| Reference | C4 / C4i | as in the main analysis (re-fitted to check that the main run is reproduced) | 2 |
| Without urine protein | C4nu / C4inu | C4 / C4i without the proportion with urine protein ≥ 2+ | 2 |
| Without the five clinical covariates | C4nc / C4inc | C4 / C4i without HbA1c, systolic blood pressure, urine protein, BMI and anaemia | 2 |
| Unadjusted (STROBE item 16a) | U00, U01–U14, UIX | no covariate; one covariate of C4 at a time; bridging social capital + public health nurses + their product | 16 |

"Unadjusted" keeps the indirect standardisation by sex and age (expected counts) and the random effects, but no other covariates. The article reports C4nc, C4inc and the unadjusted models (Table S6); C4nu and C4inu are computed but not reported.

## Run (from the repository root)

```
Rscript --vanilla code/extra_models/00_run_extra.R --check-only     # checks only (about 1 minute)
Rscript --vanilla code/extra_models/00_run_extra.R                  # fit, checks and tables (about 1 hour)
```

On Windows: `.\run_extra.ps1 [-CheckOnly] [-KeepCache] [-Ref <folder>]` in this folder.

* Needs a run of `code/main_analysis` whose `STATUS.txt` starts with `COMPLETED` (by default the latest one in `code/main_analysis/runs/`; another one with `--ref=<folder name>`). The checked model input of that run is copied and compared value by value before fitting.
* After fitting: all 22 models must have `mode.status` = 0, finite estimates and WAIC; the re-fitted C4 / C4i must agree with the referenced main run (log scale ≤ 0.005, WAIC ≤ 2), otherwise the run stops.
* Outputs: `runs/<timestamp>/` — `01_RR表_臨床除外.csv` (models without clinical covariates), `02_RR表_未調整.csv` and `03_RR表_交互作用_未調整.csv` (unadjusted), `04_WAIC.csv`, `05_判定の変化.csv`, `比較まとめ_追加モデル.md` (summary in Japanese), `fit/03_outputs/02_全係数_ロング.csv` (all coefficients; the article rounds the log-scale columns). In the RR tables `*` marks a 95% CrI that excludes 1. Use the results only if `STATUS.txt` starts with `COMPLETED`.
* The model objects (`.rds`, about 13 MB each) are deleted after the tables are written unless `--keep-cache` is given.

The authors' results are in `reference_outputs/extra_models_run/`.
