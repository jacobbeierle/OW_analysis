# OW Preprint Analysis — `src/` Directory

Analysis scripts for the opioid withdrawal (OW) preprint. The pipeline runs from the
curated Nextflow dataset through imputation, dimensionality reduction, dose-response
modelling, and figure generation. All scripts set `setwd()` to the project root and source
`src/utils.R` for shared functions.

---

## Main Analysis Scripts

### `OW_imputation_sPCA_LDA.R`

Main imputation and dimensionality-reduction pipeline.

**Workflow:**
1. Imports `OW_final_nextflow_dataset.csv` and filters to study observations
2. Summarises mouse counts by strain, sex, and condition
3. Applies NA filtering thresholds, performs median imputation within strain/treatment
   groups, synthesises missing timepoints (`complete_and_impute`), and computes
   withdrawal-minus-baseline delta values
4. Runs sparse PCA (sPCA) and sparse PLS-DA (sPLS-DA) across:
   - All mice combined
   - Each of the 9 inbred strains individually
   - Pre-defined locomotor activity groups (Low / High baseline locomotion)
   - A cross-group model-performance matrix (how well does each strain's model
     generalise to the other strains?)

**Outputs to `results/`:** per-strain imputed CSVs, delta CSV, sPCA / sPLS-DA scatter
plots, variance-explained plots, feature loading tables, LOO-CV confusion matrices.

---

### `OW_dose_response.R`

Dose-response sPCA / sPLS-DA analysis and ordinal regression modelling.

**Workflow:**
1. Imports the Nextflow dataset and labels baseline sessions as "Naive"
2. Runs sPCA / sPLS-DA on the 3-dose / 4-strain subset (Naive, Low-chronic, High-chronic)
3. Runs an extended 4-dose B6J design (Naive, Acute, Low-chronic, High-chronic)
4. For each strain and dose design, fits a regularized cumulative link model (CLM) with
   lasso penalty (`ordinalNet`) via `run_or_pipeline()`:
   - Z-score normalisation and lambda selection by AIC
   - Leave-one-out cross-validation (LOO-CV) with per-fold rescaling to prevent data leakage
   - Ranked Probability Score (RPS) skill score with paired bootstrap 95% CI
   - Negated linear predictor (eta') as a continuous withdrawal severity score per mouse
   - Latent variable threshold diagrams showing CLM dose boundaries

**Outputs to `results/`:** dose-response imputed CSVs, sPCA / sPLS-DA figures, feature
weight tables, confusion matrices, RPS summary tables, CLM latent variable diagrams.

**Saved environment:** `OR_CLM_environtment.RData` — serialised R environment containing
the CLM results list from the last full run of `run_or_pipeline()`. Allows figures to be
rebuilt from `build_or_figures()` without re-running the slow model fit.

---

### `OW_strain_delta_figs.R`

Generates strain-level withdrawal delta figures for the paper.

**Workflow:**
1. Reads `results/all_mouse_imputed_completed_deltas.csv`
2. Uses `select_consistent_features()` to identify the top 100 features with the greatest
   directional consistency and signal-to-noise ratio across strains (survey PDFs for manual
   feature selection)
3. Generates fixed-panel publication figures for the 6 features selected for the paper
4. Runs Kruskal-Wallis tests confirming strain effects on each selected feature

**Outputs to `results/preprint_figures/`:** survey PDFs, publication-ready bar/jitter PDFs,
statistical summary tables.

---

## Shared Utility Library

### `utils.R`

Sourced by all three analysis scripts above. Organised into nine sections:

| Section | Contents |
|---|---|
| 1. Color Palettes & Shapes | Named colour vectors and point-shape vectors for treatment groups, dose levels, and strains |
| 2. Theme Functions | `theme_strain_deltas`, `theme_sPCA`, `theme_sPLSDA` — ggplot2 themes for each figure type |
| 3. Plot Export | `print_fixed_panel_size()` — exports ggplots as PDFs with fixed panel dimensions |
| 4. Data Quality & Imputation | `make_na_summary`, `filter_na_summary`, `median_imputation_by_strain_and_tx`, `complete_and_impute` |
| 5. Feature Selection | `select_consistent_features` — directional consistency filter + signal-to-noise ranking |
| 6. Dimensionality Reduction | `sPCA_sPLSDA_by_group` — full sPCA + sPLS-DA wrapper returning figures and data frames |
| 7. Cross-Validation | `loocv`, `loocv_multiclass` — LOO-CV for binary and multi-class sPLS-DA models |
| 8. Statistical Utilities | `bootstrap_rps_skill` — paired bootstrap CI for the RPS skill score |
| 9. Visualization Utilities | `plot_or_latent_diagram` — CLM latent variable threshold diagram |

---

## Nextflow Postprocessing Pipeline

`nextflow_postprocess_src/` contains the upstream pipeline that converts raw Nextflow
output into the analysis-ready dataset consumed by the scripts above. These scripts are
run once, before any analysis. See `nextflow_postprocess_src/README.md` for full details.
