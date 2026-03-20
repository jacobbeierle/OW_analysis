# OW Preprint Analysis — `scr/` Directory

Scripts for the opioid withdrawal (OW) preprint analysis. The general workflow runs from raw Nextflow output through postprocessing, imputation, dimensionality reduction, and figure generation.

---

## Main Analysis Scripts

### `OW_imputation_sPCA_LDA.R`
Core analysis script. Imports the final Nextflow dataset, applies NA filtering thresholds, performs missing-observation completion and median imputation (per strain/tx), then runs sparse PCA (sPCA) and sparse PLS-DA (sPLSDA) across all strains and individual strains. Outputs per-strain imputed CSVs, sPCA/sPLSDA scatter plots, variance-explained plots, feature loading tables, and confusion matrices to `results/`.

### `OW_dose_response.R`
Extends the main analysis to a three-dose, four-strain dose-response design (Naive, low-chronic, high-chronic). Runs the same sPCA/sPLSDA pipeline on the dose-response subset and generates corresponding figures and feature tables.

### `OW_strain_delta_figs.R`
Reads the imputed delta (withdrawal minus baseline) dataset and identifies the top 100 features with the greatest between-strain variation (using Z-scored range). Plots those features as faceted bar/jitter plots for figure selection.

### `OW_dose_effect_exploration.R`
Early exploratory script that visualizes raw behavioral features (jumping, locomotion, etc.) across all dose groups and strains before formal analysis. Outputs a summary PDF.

### `OW_upstep_plot.R`
Generates upset plots summarizing overlap of top LD1-driving features across strains, using feature importance CSVs produced by the LDA step.

### `OW_sandbox_and_extras.R`
Sandbox script containing additional sPCA/sPLSDA runs used to support supplemental analyses (e.g., baseline-only sPCA, no-imputation sensitivity checks). Not part of the primary figure pipeline.

---

## Function Libraries

### `OW_preprint_functions.R`
Project-specific helper functions: color palettes, ggplot themes (`theme_strain_deltas`, `theme_sPCA`, `theme_sPLSDA`), and a utility for exporting ggplots with fixed panel dimensions (`print_fixed_panel_size`).

### `OW_package_functions.R`
Core analytical functions used across scripts: NA summary generation, missing-observation completion, median imputation by group, and the `sPCA_sPLSDA_by_group` wrapper that runs the full sPCA + sPLSDA pipeline and returns figures and data frames.

---

## Utility Scripts

### `feature_extraction_for_documentation.R`
Parses raw Nextflow feature column names (JABS behaviors, morphometrics, gait) and writes a structured Excel reference table of feature prefixes and suffixes for documentation purposes.

---

## `nextflow_postprocess_src/` — Nextflow Output Postprocessing Pipeline

These scripts are run sequentially to go from raw Nextflow output to the final merged dataset used by the analysis scripts above.

| Script | Purpose |
|---|---|
| `NextFlow_Output_QC_Postprocess_1.R` | Applies QC thresholds to raw Nextflow output (clip length, tracklet count, missing pose/segmentation) and flags or removes failing recordings. |
| `merge_all_dataframes_2.R` | Merges QC-passed feature dataframes (JABS behaviors, morphometrics, gait) across all recordings into a single wide-format dataset. |
| `final_dataframe_QC_3.R` | Final curation of the merged dataset: removes unreliable features (e.g., high-false-positive seizure behaviors), applies project-specific filters, and writes the analysis-ready CSV. |
| `corr_heatmaps_4.R` | Computes pairwise and partial correlations (controlling for sex, test date, genotype) among features and renders `ComplexHeatmap` correlation heatmaps. |
