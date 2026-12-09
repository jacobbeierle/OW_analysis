# OW Preprint Analysis

Analysis code and data for the opioid withdrawal (OW) preprint. Morphine withdrawal is
characterised across inbred mouse strains and dose levels using automated home-cage
behavioural phenotyping (JABS pose-based behaviours, gait, morphometrics and fecal boli,
exported through a Nextflow pipeline).

## Pipeline

The Nextflow postprocessing (`src/nextflow_postprocess_src/`) has already been run.
Its output, `OW_final_nextflow_dataset.csv`, is committed to the repository, so you don't
need to rerun it. The scripts are kept for provenance: they handle QC screening, the merge
with `metadata.csv`, removal of the videos in `videos_to_exclude.txt`, and final feature
curation.

Run the analysis scripts from the project root, in this order:

| Step | Script | Does |
|---|---|---|
| 1 | `src/OW_imputation_sPCA_LDA.R` | NA filtering, median imputation and deltas; sPCA / sPLS-DA (8 strains, activity groups, pooled); 11 × 11 cross-group performance matrix |
| 2 | `src/OW_dose_response.R` | Lasso ordinal regression (CLM) of dose for 3 doses × 4 strains, with RPS skill |
| 3 | `src/OW_strain_delta_figs.R` | Strain-comparison figures, strain-effect tests and heritability for the six selected phenotypes |
| 4 | `src/create_summary_table.R` | Builds the manuscript tables (CSV + LaTeX) from the outputs of steps 1–3 |

`src/verify_cross_model.R` is an optional check that takes a few seconds. Run it after any
change to the cross-group matrix.

The expensive tuning and cross-validation steps in step 1 are controlled by gate flags
(`run_spca_tuning`, `run_splsda_tuning`, `run_cross_model_validation`). Leave them at
`FALSE` to rebuild models and figures from the saved tuning tables. The analysis code is
documented in [`src/README.md`](src/README.md) and the postprocessing in
[`src/nextflow_postprocess_src/README.md`](src/nextflow_postprocess_src/README.md).

## Directory structure

```
OW_preprint_analysis/
├── metadata.csv                               per-mouse metadata (strain, sex, dose, cohort)
├── videos_to_exclude.txt                      videos excluded after QC review
├── video_exclusion_rationale.csv              reason for each exclusion
├── OW_final_nextflow_dataset.csv              analysis-ready dataset (postprocessing output)
├── features_removed_from_curated_dataset.csv  features dropped during curation, with reasons
├── CROSS_MODEL_MAP.csv                        specification of the cross-group matrix comparison groups
├── qc_dashboard_OW_project.html               pose QC dashboard
├── Nextflow_Output/                           raw Nextflow output and merged intermediate files
├── src/                                       analysis scripts
├── results/                                   imputed and delta CSVs
│   └── figures/                               figures and manuscript tables (gitignored)
└── qc/                                        postprocessing QC logs and figures
```

## Key inputs

| File | Role |
|---|---|
| `OW_final_nextflow_dataset.csv` | One row per mouse per session. The input to every analysis script |
| `metadata.csv` | Joined to the features during postprocessing |
| `videos_to_exclude.txt` / `video_exclusion_rationale.csv` | Manual exclusions, already applied during postprocessing |
| `CROSS_MODEL_MAP.csv` | Ground truth for the cross-group comparison groups. `verify_cross_model.R` asserts the code reproduces it |

## Outputs

- `results/*.csv` (committed): median-imputed data per strain and pooled
  (`*_imputed.csv`, plus `*_imputed_completed.csv` with both sessions filled in),
  withdrawal − baseline deltas, and the dose-response subsets.
- `results/figures/` (gitignored): every figure, tuning table and model output, plus
  `tables/` holding the manuscript tables from `create_summary_table.R`.
- `qc/`: postprocessing QC logs (`nextflow_qc_logs/`), missing and duplicate recording
  reports, and QC figures. Used only for manual review; no analysis script reads it.
