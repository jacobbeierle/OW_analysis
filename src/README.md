# `src/` — Analysis Scripts

Analysis code for the opioid withdrawal (OW) preprint. Every script `setwd()`s to the
project root and sources `src/utils.R`. Outputs are written under `results/` (imputed
CSVs) and `results/figures/` (figures and tables).

## Run order

| # | Script | Does |
|---|---|---|
| 1 | `OW_imputation_sPCA_LDA.R` | Imputation, deltas, every sPCA / sPLS-DA model, cross-group performance matrix |
| 2 | `OW_dose_response.R` | Ordinal regression (lasso CLM) of dose: 3 doses × 4 strains |
| 3 | `OW_strain_delta_figs.R` | Per-phenotype strain figures, strain-effect tests, heritability. Reads step 1's CSVs |
| 4 | `create_summary_table.R` | Manuscript tables (CSV + LaTeX) from the outputs of steps 1–3. Fits nothing |

`verify_cross_model.R` is an optional check that takes a few seconds. Source
`OW_imputation_sPCA_LDA.R` up to and including the cross-model helper definitions, then
source this script. It asserts that `comparison_group()` reproduces `CROSS_MODEL_MAP.csv`
(121/121), that no cell shares mice between train and test, that every training frame is
tunable, and that group-4 test frames are row-subsets of their training frames. Run it
after any change to the cross-group section.

## Gates and key parameters

The expensive steps are gated, and each one hands its results to the next step through a
CSV. With every gate set to `FALSE`, the models are fitted and the figures re-rendered from
the saved tables in minutes.

| Object | Default | Controls |
|---|---|---|
| `run_spca_tuning` | `FALSE` | sPCA keepX/ncomp search over 13 models (~1.5–2.5 h) → `spca_tuning_compiled.csv` |
| `run_splsda_tuning` | `FALSE` | sPLS-DA tuning over 11 models (< 2 min) → `splsda_tuning_compiled.csv` |
| `run_cross_model_validation` | `FALSE` | 11 × 11 cross-group matrix: 254 `tune.splsda()` runs (~1 h) |
| `na.max.pct.missing` / `na.min.observations` | `25` / `3` | NA filter. Set once in `utils.R` §0 and shared by every script |
| `sPCA_var_goal` | `0.775` | Cumulative-variance target that sets K_max for the sPCA search |
| `spca_tune_alpha` | `0.10` | Significance level for keeping an sPCA component. Applied when the models are fitted, so no re-tune is needed |
| `spca_tune_keepX_prop` / `splsda_tune_keepX_prop` | `0.025 … 0.8` | keepX grid as a proportion of each model's feature count |
| `splsda_tune_K_max` / `splsda_min_ncomp` | `5` / `2` | Most sPLS-DA components searched / minimum number fitted (for the scatter) |

The calls in each tuning pass are written out one per model. To re-tune a single model, run
its call and then the `write_*_tuning()` line; `update = TRUE` replaces only that model's
rows.

## Data and preprocessing

- **Cohort.** `OW_final_nextflow_dataset.csv`. Sessions whose filename contains "aseline"
  are relabelled `Naive`. Kept: `Naive` recorded at the 30-min interval and `10-50_1/day`
  (withdrawal) recorded at 120 min. C3H/HeJ and SWR/J are dropped, which leaves **8
  strains**. Features start at column 6.
- **Activity groups**, assigned a priori from published locomotor phenotypes: Low =
  129S1/SvImJ, A/J, AKR/J, BALB/cJ; High = C57BL/6J, CAST/EiJ, DBA/2J, NOD/ShiLtJ.
- **NA filter** (`filter_na_summary()`), checked on every strain × `tx` cell:
  1. more than 25% of the cell missing → drop the feature;
  2. otherwise, something is missing and fewer than 3 values were measured → drop it;
  3. otherwise keep the feature and impute its missing values.

  Both limits are inclusive. A fully measured cell is never penalised for being small. A
  single failing cell drops the feature for the whole analysis group, so pooled groups keep
  fewer features than single strains. Per-strain models re-run the filter on their own
  subset.
- **Imputation.** Missing values are filled with the median of their strain × `tx` group.
  `complete_and_impute()` builds a mouse × session skeleton so that every mouse has both
  sessions. Delta = withdrawal − baseline, one row per mouse. The skeleton is used **only**
  to compute deltas; every model is fitted on observed rows.
- `na_filter_report.csv` / `na_filter_reasons.csv` record which features each group drops,
  and why. The cross-group section reads the report.

## `OW_imputation_sPCA_LDA.R`

**Models.** sPCA: all-mice baseline (strain contrast), all-mice, 8 per-strain, deltas, and
the high- and low-activity groups (13 tuned). sPLS-DA: Naive vs withdrawal for all-mice,
the 8 strains, and the high- and low-activity groups (11 tuned). The two families are
independent. Both z-score the features through `prep_model_matrix()`, and the sPLS-DA is
**not** fitted on sPCA scores.

**Sparsity is never left to the default.** If mixOmics is not given `keepX`, it keeps every
feature and silently fits ordinary PCA/PLS-DA. Every fit therefore takes `keepX` from its
tuning table. A fit may keep one more feature than `keepX`, so don't assert equality.

**Choosing the number of sPCA components.** `tune.spca()` cannot choose a component count,
so `tune_spca_model()` records the cross-validated reproducibility (`cor_mean`) of every
component up to K_max. `spca_spec()` then keeps components while each one is significantly
above its model's **own chance floor**: a one-sided one-sample t-test on the 5 repeat
means, at `spca_tune_alpha`. It stops at the first component that fails and always keeps
at least 2.
- The floor (`spca_null_cor()`) is E|r| at the model's exact test-fold sizes. It ranges
  from 0.15 (all-mice) to 0.61 (DBA/2J). That range is why a single flat threshold (the old
  0.50) cannot work.
- The repeats re-partition the same mice, so the test is anti-conservative. A significant
  component means "reproducible across re-partitions of these mice", not "would replicate
  in new mice".
- PC1…PCk do not change with `ncomp` (mixOmics deflates one component at a time), so
  changing the count changes only the cumulative variance and the width of the tables.

**sPLS-DA.** Tuned on BER with `centroids.dist`. `kfold_splsda()` scores each model:
- folds are subject-grouped (a mouse's two sessions always stay together) and
  class-stratified (`assign_folds_stratified_by_group()`). `k` is capped at the number of
  mice in the rarer class;
- each fold computes the centering and scaling from its own training rows. Pass the whole
  `sPLSDA_by_group()` result, not `$model_sPLSDA`;
- the model is scored at the component count that cross-validation chose
  (`splsda_choice_ncomp`), not the floored count used for the scatter plot.

Loading panels colour each feature by **which class has the higher mean**, never by the
sign of its loading: the direction of each component is arbitrary and differs between
components.

**Cross-group matrix (11 × 11).** Rows are model groups, columns are test groups: All,
High, Low, and the 8 strains. Each cell fits a sparse model tuned for that cell, using the
features that pass the NA filter in **both** groups. The comparison group only decides how
the test set is kept free of leakage:

| Group | Cells | Relation | Handling |
|---|---|---|---|
| 1 | 11 | diagonal | Reuses the k-fold result from `kfold_splsda()` |
| 2 | 74 | disjoint | Train on the model group, project the test group |
| 3 | 18 | model ⊂ test | The model's own mice are removed from the test set first, so `High × All` is really High tested on Low |
| 4 | 18 | test ⊂ model | k-fold that holds out only test-group mice. Each fold is re-tuned and refit, and predictions are pooled |

Caveats:
- The diagonal uses each group's full feature set, while off-diagonal cells use the
  intersection. Part of the difference between them is due to which features are
  available.
- A cell whose rarest training class has fewer than 3 mice reports `NA`. No cell does this
  on the current data, but the DBA/2J, NOD/ShiLtJ and BALB/cJ model groups are close to
  that limit.
- Metrics come from `binary_metrics()`, the same function the diagonal uses.

The projection figures (`plot_cross_model_projection()`) are QC for spotting extreme
animals, not evidence. Each panel is its own latent space, so don't compare points across
panels. Group-4 panels are in-sample and are drawn from the reference fit.

## `OW_dose_response.R`

Dose is treated as **ordered**: Baseline (`Naive`) < Withdrawal (`10-50_1/day`) < High
(`20-100_2/day`). The data are 129S1/SvImJ, BALB/cJ, C57BL/6J and DBA/2J. One pooled model
plus one model per strain, each fitted with `run_or_pipeline()`:

- **Model.** Proportional-odds cumulative logit with a lasso penalty (`ordinalNet`,
  `alpha = 1`) on z-scored features. λ is chosen by AIC.
- **CV.** 10-fold, subject-grouped (`assign_folds_by_group()`). Inside each fold, scaling
  is recomputed and **λ is re-selected**.
- **Metric.** Ranked Probability Score skill compared with a null built from each fold's
  training-class proportions. The 95% CI comes from a paired percentile bootstrap
  (`bootstrap_rps_skill()`, B = 10,000). The script warns if the bootstrap skewness exceeds
  0.5, or if the CI moves by more than 0.01 at B = 50,000.
- **Score.** eta′ = −Xβ gives each mouse a continuous withdrawal score (higher = more
  withdrawal-like). The fitted thresholds cut this axis into dose classes
  (`plot_or_latent_diagram()`).

Fitting, building figures and saving are separate steps (`run_or_pipeline()` →
`build_or_figures()` → `save_or_outputs()`), so figures can be restyled without refitting.

## `OW_strain_delta_figs.R`

- **Screens** (for choosing features by eye only, not automated): the 100 features with the
  largest spread between strain means after z-scoring, and the 100 features with
  directional consistency > 0.7 (`select_consistent_features()`), ranked by
  signal-to-noise.
- **Six selected Δ phenotypes**: freezing, jumping, locomotion, stretch-attend, supported
  rearing and wall facing (30-min bins). They are hard-coded, so the script fails if the
  NA filter removes one of them.
- **Strain effect.** `delta_stats()` runs a one-way ANOVA if the residuals pass
  Shapiro-Wilk, and Kruskal-Wallis otherwise. All six phenotypes use Kruskal-Wallis, and
  the table-building code assumes this.
- **Heritability (H²).** Only 34 of 115 mice have both sessions. Two estimators are
  reported:
  - **A** (primary): an LMM on observed sessions (`fit_h2_delta_mixed()`), with
    parametric-bootstrap CIs and a boundary-corrected LRT;
  - **B**: an ICC on the completed deltas (`fit_h2_icc()`), which is biased upward by
    median imputation.

  Rows are flagged "Unreliable" when more than half of the paired deltas are exactly 0.

## `create_summary_table.R`

This script only reads CSVs that earlier scripts wrote, so its tables always match the
figures from the same run. It builds:
- sample-size tables by strain, activity group and sex;
- an OR performance table (RPS skill + CI, F1, accuracy);
- sPCA and sPLS-DA parameter tables;
- non-zero-loading tables for sPCA, sPLS-DA and OR.

Every value is looked up by name and asserted to match exactly once. In the loading tables,
`NA` (feature not in that model's feature set) and `0` (feature present but not selected)
are kept distinct.

## `utils.R`

| § | Contents |
|---|---|
| 0 | Shared NA thresholds (`na.max.pct.missing`, `na.min.observations`) |
| 1–3 | Palettes, ggplot themes, fixed-panel PDF export (`print_fixed_panel_size*`) |
| 4 | `make_na_summary`, `filter_na_summary`, `median_imputation_by_strain_and_tx`, `complete_and_impute` |
| 5 | `select_consistent_features` |
| 6 | sPCA / sPLS-DA tuning, specification, fitting and figures (`tune_*_model`, `spca_spec`, `splsda_spec`, `sPCA_by_group`, `sPLSDA_by_group`, the component-rule primitives, `plot_cross_model_projection`) |
| 7 | `binary_metrics`, `assign_folds_by_group`, `assign_folds_stratified_by_group`, `kfold_splsda` |
| 8–9 | `bootstrap_rps_skill`, `plot_or_latent_diagram` |
| 10 | LaTeX table export (`write_latex_table` and helpers) |
| 11 | Heritability (`fit_h2_icc`, `fit_h2_delta_mixed`) |

Traps:
- `filter_na_summary()` defaults to 50/3, not 25/3. Always pass `perc_missing` and
  `min_n_not_na` by name, as scalars.
- `make_na_summary()` hard-codes the feature range as
  `distance_traveled_150m:median_rearpaw_60m`. Features outside that range are never
  filtered.
- `print_fixed_panel_size()` fails **silently** on faceted or patchwork plots. Use
  `pdf()` or `print_fixed_panel_size_grid()` for those.

## Nextflow postprocessing

`nextflow_postprocess_src/` turns raw Nextflow output into `OW_final_nextflow_dataset.csv`.
It is run once, before any analysis. See its own `README.md`.
