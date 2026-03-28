# Nextflow Output Postprocessing Pipeline

R scripts that take raw per-video Nextflow outputs from the JABS pipeline through QC
screening, merging, and final curation to produce an analysis-ready dataset. Run the four
scripts in order (denoted by the number in each filename) before running any analysis
scripts in `src/`.

---

## Prerequisites

Before running any script:

- A `metadata.csv` file in the project root with a `MouseID` column whose values match a
  substring in the `NetworkFilename` column of your Nextflow feature files.
- A `Nextflow_Output/` directory in the project root containing raw Nextflow output. Files
  can be nested in subdirectories; they are found recursively. Files must contain one of
  these strings in their name: `qc_batch_`, `gait`, `fecal_boli`, `feature`.

---

## Scripts

### `NextFlow_Output_QC_Postprocess_1.R`

Reads all raw Nextflow output files, checks QC reports are present for every video, applies
QC thresholds, screens for duplicates and missing data, post-processes gait features, and
produces intermediate CSVs and fecal boli QC figures for manual review.

**Before running:**
1. Set QC thresholds and working directory in the `Set QC and other Values` section.

**Outputs:**
- `qc/nextflow_qc_logs/qc_all.csv` — per-video QC metrics for every recording
- `qc/nextflow_qc_logs/qc_failed.csv` — subset that failed one or more QC thresholds
- `qc/missing_or_dup_data/missing_data.csv` — videos present in QC reports but absent from a feature file
- `qc/missing_or_dup_data/videos_not_in_qc_report.csv` — videos in feature files but absent from QC reports
- `qc/missing_or_dup_data/duplicated_data.xlsx` — rows with identical data across feature files
- `qc/qc_figs/fecal_boli_qc_figs.pdf` — fecal boli trend figures for manual review
- `Nextflow_Output/final_nextflow_feature_data/gait_final.csv` — widened gait features; variances set to NA for bins with < 3 strides; stride count padded with 0 for missing speed bins
- `Nextflow_Output/final_nextflow_feature_data/morphometrics_final.csv`
- `Nextflow_Output/final_nextflow_feature_data/JABS_features_final.csv`
- `Nextflow_Output/final_nextflow_feature_data/fecal_boli_raw.csv` — review QC figures before promoting to `fecal_boli_final.csv` (see below)

**Assumptions:**
- Missing gait bins reflect no predicted gait for that speed bin, not a pipeline failure.

**Before moving to script 2:**
1. Review `qc/nextflow_qc_logs/qc_failed.csv`; manually overlay pose on borderline videos
   and decide which to include or exclude.
2. Create `videos_to_exclude.txt` in the project root listing one `NetworkFilename` per line
   for every video to exclude.
3. Review `qc/qc_figs/fecal_boli_qc_figs.pdf`, manually correct any erroneous counts in
   `qc/missing_or_dup_data/fecal_boli_raw.csv`, then save the corrected file as
   `Nextflow_Output/final_nextflow_feature_data/fecal_boli_final.csv`.

---

### `merge_all_dataframes_2.R`

Merges all QC-passed feature files (JABS features, gait, morphometrics, fecal boli) with
metadata into a single wide-format dataset. Validates that every video is represented in
every file and that every mouse in the data appears in the metadata.

**Before running:**
1. Complete all manual steps after script 1 (see above).
2. Set working directory in the `Set QC and other Values` section.

**Outputs:**
- `qc/missing_or_dup_data/NetworkFilenames_missing_in_data.csv` — NetworkFilenames present
  in one feature file but absent in another
- `qc/missing_or_dup_data/mice_missing_in_metadata.csv` — MouseIDs in data but not in
  metadata, or vice versa
- `Nextflow_Output/final_nextflow_feature_data/merged_nextflow_dataset.csv` — one row per
  video; all feature types and metadata merged

**Note:** Metadata / data mismatches are reported but do not stop merging, as mice can
appear in metadata before being enrolled in a study.

**Before moving to script 3:**
1. Review the discrepancy tables and any console errors to confirm the merged dataset is
   complete and correct.

---

### `final_dataframe_QC_3.R`

Final curation of the merged dataset for analysis. Removes zero-variance and manually
excluded features, generates z-score outlier figures for a final round of manual review,
and writes the analysis-ready CSV. This script is intended to be edited for each project —
use it as a robust template.

**Before running:**
1. In the `Set QC and other Values` section:
   - Set working directory and project name prefix for the output CSV.
   - Define `features.removed.manually`: strings or substrings of feature names to exclude
     (e.g., high false-positive behaviors, redundant locomotion features).
   - Set the z-score threshold for outlier detection and the number of top outlier features
     and mice to plot.
2. In the `Adjust your data frame` section, add any project-specific transformations
   (e.g., deriving a day-of-testing column from the `NetworkFilename` string, subsetting
   doses).
3. In the `Summary information reporting` section, add any bespoke data summaries needed
   for the project.
4. In the `Preliminary QC figures` section, adjust the two-phenotype scatter plot
   comparisons to match the features most relevant to your experiment.

**Outputs:**
- `OW_final_nextflow_dataset.csv` — analysis-ready dataset in the project root
- `features_removed_from_curated_dataset.csv` — audit log of every removed feature and reason
- `qc/qc_figs/scatter_plot_lm_figs.pdf` — scatter plots of phenotype pairs with the 5
  most extreme orthogonal outliers labelled
- `qc/qc_figs/zscore_boxplots/gait_boxplot_outlier_figs.pdf`
- `qc/qc_figs/zscore_boxplots/JABS_boxplot_outlier_figs.pdf`
- `qc/qc_figs/zscore_boxplots/morpho_boxplot_outlier_figs.pdf`
- `qc/qc_figs/zscore_boxplots/highest_z_boxplot_outlier_figs.pdf`
- `qc/qc_figs/zscore_boxplots/most_freq_outliers_boxplot_outlier_figs.pdf`
- `qc/qc_figs/zscore_boxplots/outlier_videos_summary.csv`

**Before moving to script 4 or to the analysis scripts:**
1. Review all QC figures. If additional videos or mice need to be excluded, re-run script 2
   or script 3 as appropriate — do not edit the merged dataset manually.

---

### `corr_heatmaps_4.R`

Computes pairwise and partial correlations among features (controlling for sex, test date,
and strain) and renders correlation heatmaps using `ComplexHeatmap`. Intended to
characterise feature redundancy and multicollinearity before dimensionality reduction.

**Inputs:** `OW_final_nextflow_dataset.csv` (output of script 3).

**Outputs:** Correlation heatmap PDFs.

---

## Expected File Structure

Files marked with `*` are created by script 1, `**` by script 2, `***` by script 3.
Files marked `&&` must be created manually.

```
OW_preprint_analysis/              ← project root / working directory
│
├── metadata.csv                  &&
├── videos_to_exclude.txt         &&   (created after reviewing qc_failed.csv)
├── OW_final_nextflow_dataset.csv ***
├── features_removed_from_curated_dataset.csv ***
│
├── src/
│   └── nextflow_postprocess_src/
│       ├── NextFlow_Output_QC_Postprocess_1.R
│       ├── merge_all_dataframes_2.R
│       ├── final_dataframe_QC_3.R
│       └── corr_heatmaps_4.R
│
├── Nextflow_Output/
│   ├── <cohort_folders>/         (raw Nextflow output; files found recursively)
│   └── final_nextflow_feature_data/
│       ├── gait_final.csv        *
│       ├── morphometrics_final.csv *
│       ├── JABS_features_final.csv *
│       ├── fecal_boli_raw.csv    *
│       ├── fecal_boli_final.csv  &&  (manually corrected from fecal_boli_raw.csv)
│       └── merged_nextflow_dataset.csv **
│
└── qc/
    ├── nextflow_qc_logs/
    │   ├── qc_all.csv            *
    │   └── qc_failed.csv         *
    ├── missing_or_dup_data/
    │   ├── missing_data.csv                    *
    │   ├── videos_not_in_qc_report.csv         *
    │   ├── duplicated_data.xlsx                *
    │   ├── NetworkFilenames_missing_in_data.csv **
    │   └── mice_missing_in_metadata.csv         **
    └── qc_figs/
        ├── fecal_boli_qc_figs.pdf              *
        ├── scatter_plot_lm_figs.pdf            ***
        └── zscore_boxplots/
            ├── gait_boxplot_outlier_figs.pdf   ***
            ├── JABS_boxplot_outlier_figs.pdf   ***
            ├── morpho_boxplot_outlier_figs.pdf ***
            ├── highest_z_boxplot_outlier_figs.pdf ***
            ├── most_freq_outliers_boxplot_outlier_figs.pdf ***
            └── outlier_videos_summary.csv      ***
```
