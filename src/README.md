# OW Preprint Analysis — `src/` Directory

Analysis scripts for the opioid withdrawal (OW) preprint. The pipeline runs from the
curated Nextflow dataset through imputation, dimensionality reduction, dose-response
modelling, and figure generation. All scripts set `setwd()` to the project root and source
`src/utils.R` for shared functions.

---

## Main Analysis Scripts

### `OW_imputation_sPCA_LDA.R`

Main imputation and dimensionality-reduction pipeline. Builds the analysis-ready
imputed and delta datasets, fits every sparse PCA (sPCA) / sparse PLS-DA (sPLS-DA)
model used in the preprint, and computes the cross-group model-generalisation matrix.
Compares two conditions throughout: `Naive` (baseline) vs. `10-50_1/day` (low chronic
dose, i.e. withdrawal).

#### User-selected parameters

All set in the Setup block at the top of the script:

| Object | Value | What it controls |
|---|---|---|
| `na.max.pct.missing` | `25` | Passed by name to `filter_na_summary(perc_missing = )`. Branch 1 of the retention cascade below. (`OW_dose_response.R` uses a looser `50`.) |
| `na.min.observations` | `3` | Passed by name to `filter_na_summary(min_n_not_na = )`. Branch 2 of the cascade. |
| `sPCA_var_goal` | `0.90` | Cumulative-variance target handed to `sPCA_sPLSDA_by_group(var_threshold = )`; determines how many sparse PCs are retained. |
| `sPCA.width` / `sPCA.height` | `2` / `2` in | Panel (not page) dimensions for exported sPCA PDFs. |
| `sPLSDA.width` / `sPLSDA.height` | `2` / `2` in | Panel dimensions for sPLS-DA scatter and cross-model projection PDFs. |
| `dose_order` | `c("Naive", "10-50_1/day")` | Axis order for confusion matrices; also drives the relabel to "Baseline" / "Withdrawal". |
| `set.seed(42)` | `42` | Global seed. Fold assignment additionally re-seeds internally (`assign_folds_by_group(seed = 42)`), so CV is reproducible independent of call order. |

Thresholds and choices that are **hard-coded inline** rather than exposed at the top:

- **Activity groups** — assigned by strain name in a `case_when()` (twice: once on the
  delta frame, once on the imputed frame). Low = 129S1/SvImJ, A/J, AKR/J, BALB/cJ;
  High = C57BL/6J, CAST/EiJ, DBA/2J, NOD/ShiLtJ, SWR/J. These are *a priori* labels
  from published locomotor phenotypes, not data-derived clusters.
- **Cross-validation** — `kfold_splsda(k_folds = 10, seed = 42, ncomp = 2, beta = 1)`
  by default, always with `reference_group = "10-50_1/day"` (withdrawal is the positive
  class). Exception-1 cells of the cross-group matrix likewise use `k_folds = 10L`.
- **Figure sizes** — confusion matrices print at 3 × 3 in, loading bar plots at
  `width = 20` in, heatmaps at 5.9 × 5 in page size / 8 mm cells.
- **PC2 loading plot** — top 20 features by `abs(PC2)` on the delta sPCA.
- **Locomotion colour scale** — legend breaks at 400 / 200 / 25 cm.

#### 1. Data import and filtering

`read.csv("OW_final_nextflow_dataset.csv")` → `janitor::clean_names()`, then:

1. Any row whose `network_filename` contains `"aseline"` has `tx` overwritten to `"Naive"`.
2. `filter(tx == "Naive" | tx == "10-50_1/day")` — drops the acute and high-chronic arms.
3. `filter((inter_inj == 30 & tx == "Naive") | inter_inj == 120)` — keeps Naive
   recordings at the 30-min inter-injection interval and all 120-min recordings.
4. `filter(strain != "C3H/HeJ")` — leaves the 9 strains carried through the paper.
5. Drops the per-bin columns `x0:x149` and the columns `ll`, `inter_inj`, `file_name`,
   `pen_id`, `cohort`.

The result (`data.nextflow.raw`) has 5 metadata columns —
`mouse_id`, `sex`, `tx`, `strain`, `network_filename` — followed by the behavioral
features, which is why every downstream call passes `first_pheno_col = 6`.

#### 2. Cohort summary tables

`strain_category_summary` and `strain_sex_category_summary` classify each mouse as
*Naive only* / *Both* / *Withdrawal only* based on which `tx` levels it appears in, then
pivot to strain × category counts with a Total row. Only the first is written out
(`results/preprint_figures/treatment_summary.csv`).

#### 3. Imputation and delta computation (all mice)

Four utility functions run in a fixed order:

| Function (`utils.R` §4) | Role here |
|---|---|
| `make_na_summary(df, by_strain = TRUE)` | Per-feature NA count / non-NA count / percent missing for every strain × `tx` cell. Feature range is hard-coded in the function as `distance_traveled_150m:median_rearpaw_60m`. |
| `filter_na_summary(., perc_missing = na.max.pct.missing, min_n_not_na = na.min.observations)` | Returns the features to drop, how many cells triggered the drop, and which cascade branch fired. Thresholds are passed **by name as scalars** — handing it the pair as one vector recycles it across rows and applies alternating thresholds. |
| `median_imputation_by_strain_and_tx(df)` | Replaces every remaining `NA` in a numeric column with the median of that column *within* its strain × `tx` group, so imputed values inherit group-level central tendency rather than the cohort mean. |
| `complete_and_impute(df, id_col, time_col, group_cols, value_cols)` | Builds a mouse × timepoint skeleton (`tidyr::crossing`) so every mouse has both a Naive and a withdrawal row, left-joins the observed values back, then median-imputes the synthesised rows within `group_cols`. Called with `group_cols = c("strain", "tx")`, `value_cols = 6:ncol(...)`. Note it retains only `id_col`, `time_col`, `group_cols`, and `value_cols` — `sex` and `network_filename` do not survive this step. |

> **How the NA filter works.** A feature is imputed only where it is observed robustly
> enough for a median to mean anything. `filter_na_summary()` walks a cascade over every
> strain × `tx` cell and returns the features to remove:
>
> 1. **More than 25% of the cell missing** → discard the feature (`exceeds_pct_missing`).
> 2. Otherwise, **something is missing but fewer than 3 measured values remain** →
>    discard the feature (`too_few_observations`).
> 3. Otherwise → keep it and impute the missing values.
>
> One cell reaching branch 1 or 2 removes the feature from that entire analysis group.
>
> | Example cell | Branch | Feature |
> |---|---|---|
> | 20 mice, 12 missing (60% NA, 8 measured) | 1 | **Discarded** — mostly absent, median is not meaningful |
> | 12 mice, 3 missing (25% NA, 9 measured) | 3 | Kept, imputed |
> | 4 mice, 1 missing (25% NA, 3 measured) | 3 | Kept, imputed — sits at both limits, still acceptable |
> | 3 mice, 1 missing (33% NA, 2 measured) | 1 | **Discarded** — over the percentage bar |
> | 2 mice, 0 missing (0% NA, 2 measured) | 3 | Kept — nothing to impute |
>
> Two properties are deliberate. **Both thresholds are inclusive** — exactly 25% missing,
> or exactly 3 measured, is acceptable. And **branch 2 fires only when something is
> actually missing**: the 3-observation floor exists to keep the imputation median
> trustworthy, so a fully-measured cell is never penalised for being small (the gate reads
> `n_na > 0` rather than `pct_na > 0`, since `make_na_summary()` rounds `pct_na` to one
> decimal place). Branch order matters — a cell over the percentage bar is labelled
> `exceeds_pct_missing` even if it also holds fewer than 3 values.
>
> Because one bad cell condemns the feature cohort-wide, the all-mice group retains far
> fewer features than any individual strain.

**Deltas.** The completed/imputed frame is split on `tx`, both halves are
`arrange(mouse_id)`-sorted, and the delta is a positional `cbind` of the withdrawal
metadata (columns 1–3: `mouse_id`, `strain`, `tx`) with `withdrawal[-1:3] - baseline[-1:3]`.
Delta = withdrawal − baseline, one row per mouse.

Two imputed products are produced and used differently: `data.nextflow.all_imputed`
(observed rows only) feeds every sPCA / sPLS-DA model, while
`data.nextflow.all_completed_imputed` (skeleton-completed) exists only to produce the
deltas.

#### 4. sPCA / sPLS-DA models

Every model is one call to `sPCA_sPLSDA_by_group()` (`utils.R` §6), which internally
drops zero-variance features, z-scores each remaining feature (`scale()`), auto-selects
the sPC count, fits `mixOmics::spca()` and `mixOmics::splsda()`, and returns scores,
loadings, figures, and both model objects. Method details are documented under
`utils.R` §6 below.

| Model object | Input | `contrast_col` | Colour / shape | `first_pheno_col` |
|---|---|---|---|---|
| `sPCA_all_mice_baseline` | `all_imputed` filtered to `tx == "Naive"` | `strain` | strain | 6 |
| `sPCA_all_mice` | `all_imputed` | `tx` | tx | 6 |
| `sPCA_strain_specific` (loop, ×9) | per-strain re-filtered + re-imputed | `tx` | tx | 6 |
| `sPCA_strain_deltas` | delta frame + activity | `activity` | strain | 6 |
| `sPCA_strain_deltas_activity` | delta frame + activity | `activity` | continuous `locomotion` (sPCA) / activity (sPLS-DA) | 6 |
| `sPCA_high_activity_mice` / `sPCA_low_activity_mice` | `all_imputed` split by activity | `tx` | tx | 7 (`activity` is relocated to column 1) |
| `sPCA_all_mice.tx_shape_strain_color_sPLSDA` | `all_imputed` | `tx` | strain colour + `tx_shapes` | 6 |

Each `tx`-contrast model is scored by `kfold_splsda(model_sPLSDA, reference_group = "10-50_1/day", group = <mouse_id>)`; the delta model is scored with
`reference_group = "Low"`. Passing `group = mouse_id` is what makes the folds
subject-grouped — a mouse's baseline and withdrawal rows always land in the same fold.

**Strain loop specifics.** The NA filter and median imputation are re-run *on the strain
subset in isolation*, so each strain keeps its own feature set — strains with cleaner
data retain more features than the all-mice model. Strain names are sanitised for
filenames with `gsub("/", "", strain_name)`. `complete_and_impute()` is called with
`group_cols = c("tx")` here, since strain is constant inside the loop; the resulting
`<STRAIN>_imputed_completed.csv` therefore carries `mouse_id` and `tx` but no `strain`
column. Those completed files are written for reference only — the strain models are fit
on the non-completed `..._strain_specific_imputed` frame.

**Delta / activity specifics.** A continuous `locomotion` covariate is joined in from the
baseline rows as `bin_sum_60_locomotion_distance_cm_threshold / 100`, and is used only as
a colour aesthetic. A separate top-20 `abs(PC2)` loading bar plot is built inline (the
function only returns a comp-1 loading figure).

#### 5. NA-filtering retention report

Recomputes, for each analysis group (All, High, Low, and each of the 9 strains), which
features the NA filter would remove when that group is examined alone, via a local
`na_removed()` helper wrapping `make_na_summary()` + `filter_na_summary()`. The `All`
group is the most restrictive, since a failure in any single strain × `tx` cell removes
the feature cohort-wide. Two files are written:

- `na_filter_report.csv` — binary matrix, `0` = retained, `1` = removed. Consumed
  downstream by the cross-group section (`na_filter_report[[g]] == 0` builds
  `na_pass_per_group`), so its cells must stay numeric.
- `na_filter_reasons.csv` — long format (`group`, `phenotype`, `n_cells`, `reason`),
  recording *which* cascade branch removed each feature (`exceeds_pct_missing` or
  `too_few_observations`) and how many cells triggered it. Reference only; nothing
  reads it back.

#### 6. Cross-group model performance matrix

A 12 × 12 matrix (All, High, Low + 9 strains) of "how well does the model trained on
group A classify group B". Built by a set of **script-local helper functions** defined in
this file, not in `utils.R`:

| Helper | Role |
|---|---|
| `get_group_data()` / `model_strains()` | Resolve a group name to its rows / its constituent strains. |
| `fit_group_model()` | Wraps `sPCA_sPLSDA_by_group()` with the same arguments as every other model and returns just `model_sPLSDA`. |
| `predict_into()` | Z-scores the test features using the **training** set's means and SDs, then classifies with `predict(...)$class$centroids.dist[, 2]` (2-component centroid distance). |
| `train_score_df()` / `score_df()` / `centroid_df()` | Extract coordinates from `model$variates$X` and `predict()$variates` — deliberately *not* `X %*% loadings`, because only the variate space is the space `centroids.dist` classifies in. Component 1 is identical under both conventions; component 2 is not, because mixOmics deflates X between components. |
| `align_signs()` / `apply_signs()` | PLS component signs are arbitrary, so each fold's loadings are dot-producted against a reference fit and flipped ±1 per component before scores are pooled. |
| `cell_metrics()` | `caret::confusionMatrix()` with `positive = "10-50_1/day"` → accuracy, sensitivity, specificity, F1. |
| `is_exception1()` | Flags cells where the model group strictly contains the test group. |
| `fit_pair_model()` / `fit_pair_model_kfold()` | The two off-diagonal fitting routes (below). |

**Feature set per cell.** The most generous set possible: features passing the NA filter
in the model group **∩** passing it in the test group, further reduced by the
zero-variance drop inside `sPCA_sPLSDA_by_group()`.

**Leakage routing** — three cases:

- **Diagonal** — reuses the pre-computed k-fold metrics from
  `compiled_conf_matrix_summary.csv` (built in the preceding section by globbing every
  `*_sPLS-DA_kfold_summary.csv`). No refit, no projection figure.
- **Exception 1** (model group ⊃ test group; e.g. All × BALB/cJ, High × DBA/2J) —
  `fit_pair_model_kfold()` runs 10-fold CV that withholds *only the test-group mice*, so
  all other mice always stay in training and the model remains representative of the
  aggregate. Predictions are pooled across folds.
- **Exception 2 and disjoint pairs** — `fit_pair_model()` trains on the full model group
  and predicts the test group **with the model's own training strains removed**. This is
  a no-op for disjoint pairs and drops the overlap otherwise (High model × All test is
  therefore scored on Low mice only — and its projection figure plots fewer points than
  the "All" label implies).

Each off-diagonal cell also writes a projection figure via `plot_cross_model_projection()`
(`utils.R` §6): the test group as solid circles, the model group behind it as translucent
triangles (`alpha = 0.25`), and the classifying centroids as X marks. For Exception-1
cells each test mouse is plotted at the score from the fold model that actually
classified it, sign-aligned to a reference fit whose own test mice are removed from the
background layer.

#### 7. Heatmaps

`plot_cross_group_heatmap()` (defined in this script) renders the matrix with
`ComplexHeatmap::Heatmap`, row- and column-split into Aggregate / Low / High blocks via a
hard-coded `c(rep("Aggregate", 3), rep("Low", 4), rep("High", 5))` — this assumes the
alphabetical strain order produced by `sort(unique(strain))`. Colour scale `col_fun` is a
9-stop `colorRamp2` from white (0) to `#08306B` (1), deliberately non-linear so that
values below ~0.5 stay pale. Each of accuracy, sensitivity, specificity, and F1 is
printed twice — with and without in-cell numbers (`numbers = TRUE`, text switching from
black to white above 0.6).

**Outputs**

- `results/` — `all_mice_imputed.csv`, `all_mice_imputed_completed.csv`,
  `all_mouse_imputed_completed_deltas.csv`, and per-strain `<STRAIN>_imputed.csv` /
  `<STRAIN>_imputed_completed.csv`
- `results/preprint_figures/` — `treatment_summary.csv`
- `results/preprint_figures/sPCA_plots/` (+ `strain_specific/`, `deltas/`) — PC1×PC2
  scatters, variance-explained bar plots, PC score tables, feature loading tables
- `results/preprint_figures/sPLS-DA_plots/` (+ `strain_specific/`, `deltas/`) — comp1×comp2
  scatters, comp-1 loading bar plots, score and loading tables, `na_filter_report.csv`,
  `na_filter_reasons.csv`
- `results/preprint_figures/sPLS-DA_plots/conf_matrix/` — per-model confusion matrix PDFs
  and k-fold summary CSVs, `compiled_conf_matrix_summary.csv`,
  `cross_group_model_performance.csv`, and the four metric heatmaps (×2 variants)
- `results/preprint_figures/sPLS-DA_plots/cross_model_projections/<MODEL>/` —
  `<TEST>_projected_to_<MODEL>.pdf`, one per off-diagonal cell

---

### `OW_dose_response.R`

Ordinal regression modelling of opioid dose as an *ordered* outcome. Treats dose as a
ranked variable (Baseline < Low < High) rather than unordered classes, fits a regularized
cumulative link model (CLM) per strain, measures cross-strain generalisation, and projects
two held-out cohorts through the fitted models.

This script contains **no sPCA or sPLS-DA** — `sPCA_sPLSDA_by_group()` is never called
here. All dimensionality-reduction models live in `OW_imputation_sPCA_LDA.R`.

#### User-selected parameters

| Object | Value | What it controls |
|---|---|---|
| `na.max.pct.missing` | `50` | Branch 1 of the NA cascade. Deliberately looser than the `25` used in `OW_imputation_sPCA_LDA.R`: the dose designs split the same mice across 3 dose levels, so cells are smaller and a 25% bar would strip most of the feature universe. |
| `na.min.observations` | `3` | Branch 2 of the cascade. |
| `dose_levels_or_3dose` | `c("Naive", "10-50_1/day", "20-100_2/day")` | The ordinal scale. Order **is** the model — `factor(..., ordered = TRUE)` makes this the rank sequence the CLM fits against. |
| `dose_labels_or_3dose` | Baseline / Low / High | Display labels on every axis and legend. |
| `first_pheno_col_or` | `6` | Columns 1–5 are metadata; features start at 6. |
| `or_base_path` | `results/preprint_figures/dose_response/OR_modelling/` | Output root; every model writes to a subdirectory of this. |

Hard-coded inside `run_or_pipeline()` and its helpers rather than exposed at the top:

- **Model form** — `ordinalNet(family = "cumulative", link = "logit", alpha = 1, standardize = FALSE)`. `alpha = 1` is pure lasso; `standardize = FALSE` because features are pre-z-scored. `maxiterOut = 500` on the full fit, `1000` inside CV folds.
- **Lambda selection** — `which.min(fit$aic)` along the full regularization path, recomputed independently inside every fold.
- **Cross-validation** — `k_folds = 10L`, `seed = 42L`.
- **Bootstrap** — `B = 10000` for the reported CI, plus a second `B = 50000` run purely as a stability diagnostic.
- **Diagnostic trip points** — warn if `|skewness| > 0.5`, or if the CI endpoints shift more than `0.01` between B=10 000 and B=50 000.
- **Latent diagram** — `n_pts = 400`, `x_pad = 1.5`, logistic densities at `scale = 1`.
- **Cohort filters** — Acute is `inter_inj == 120`; NAL is `inter_inj == 30`. Using 120 for NAL returns zero rows.

#### 1. Data import and the 3-dose / 4-strain subset

Same import as the other scripts (`read.csv` → `clean_names()` → relabel `"aseline"`
filenames as `Naive`), then narrowed to the dose-response design:

1. `filter(tx %in% c("Naive", "10-50_1/day", "20-100_2/day"))` — three dose levels.
2. `filter((inter_inj == 30 & tx == "Naive") | inter_inj == 120)`.
3. `filter(strain %in% c("129S1/SvImJ", "BALB/cJ", "C57BL/6J", "DBA/2J"))` — four strains,
   not the nine used elsewhere.
4. Drops `x0:x149` and `ll`, `inter_inj`, `file_name`, `pen_id`, `cohort`.

NA filtering and imputation then reuse `make_na_summary()` → `filter_na_summary()` →
`median_imputation_by_strain_and_tx()` exactly as documented above, at the looser `50` / `3`
thresholds. Writes `results/dose_response_all_mice_imputed.csv`.

#### 2. The CLM pipeline: three functions, deliberately split

Model fitting is slow (a full regularization path per fold, ×10 folds, ×5 models, plus
60 000 bootstrap resamples), so the work is split so figure styling can be re-run without
re-fitting:

| Function | Role |
|---|---|
| `run_or_pipeline(X_raw, y_ord, ...)` | Fits the model, runs CV, computes RPS. Returns a results list. Writes nothing. |
| `build_or_figures(res)` | Builds every ggplot from a results list. Writes nothing. |
| `save_or_outputs(res, figs)` | Writes the PDFs and CSVs. |

Results live in `or_results`; re-running only the `build_or_figures()` + `save_or_outputs()`
loop regenerates all figures from stored fits.

**Inside `run_or_pipeline()`:**

**Step 1 — full-data fit.** Zero-variance columns are dropped *once* here so every CV fold
sees an identical predictor set. Features are z-scored, then a proportional-odds cumulative
logit model is fit with a lasso penalty; lambda is the AIC minimum. This fit supplies the
reported coefficients and latent scores — but none of the performance metrics.

**Step 2 — subject-grouped k-fold CV.** Two fold-assignment modes exist:

- `group` supplied → `assign_folds_by_group()` keeps every row of a mouse in one fold, so a
  mouse's baseline and withdrawal observations never straddle train/test. `k` is capped at
  the number of unique mice.
- `group = NULL` → class-stratified round-robin folds, capped at the smallest class size.
  **All three call sites pass `mouse_id`, so this branch is never exercised** by the script
  as written.

Each fold recomputes its own center/SD from *training rows only* and scales both train and
test with them (a zero-SD column gets SD 1, so centered values become 0 and the lasso zeroes
the coefficient). The model is refit and **lambda re-selected per fold**, so the full-data
AIC choice never leaks into held-out predictions. Predicted class = argmax of `P(Y = k)`.

**Step 3 — Ranked Probability Score.** RPS is the proper scoring rule for ordinal outcomes:
unlike accuracy it penalises being wrong by two ranks more than by one.

```
F_pred(k) = P(Y <= k)        predicted CDF
O(k)      = 1{Y <= k}        step CDF of the truth
RPS_i     = mean_k (F_pred(k) - O(k))^2      over k = 1..K-1
skill     = 1 - mean(RPS_model) / mean(RPS_null)
```

Skill of `1.0` is perfect, `0.0` is no better than the base rate, negative is worse. The
null CDF is built **per fold from the training rows' marginal class proportions**, so even
the benchmark carries no test-fold information. `bootstrap_rps_skill()` (`utils.R` §8) then
gives a paired percentile 95% CI over 10 000 resamples — paired so each resample keeps the
model/null RPS pair for an observation together.

**Step 3d-i — bootstrap self-checks.** Two diagnostics guard the percentile CI's
assumptions and are written to `OR_rps_boot_diagnostics.csv`: bootstrap skewness (percentile
intervals assume rough symmetry; `|skew| > 0.5` warns and suggests BCa), and CI stability
across B=10 000 vs B=50 000 (a shift > 0.01 warns that B is too low).

**Step 4 — the latent withdrawal score.** `ordinalNet` parameterises the model as
`logit P(Y <= k) = theta_k + eta`, where `eta = X %*% beta`. Under that sign convention a
*higher* eta pushes mass toward the *lowest* class, so the script negates it —
**eta' = -(X %*% beta)** — giving a continuous per-mouse severity score where higher means
more withdrawal-like. The coefficient vector's first `K-1` entries are the threshold
intercepts (`theta_k`) that cut the latent axis into dose classes; the rest are the feature
betas.

**Step 5–6 — outputs.** Non-zero lasso coefficients become the feature-weight table; the
pooled CV predictions become a confusion matrix with per-class recall / specificity /
precision / F1 plus an overall row (macro-averaged, with accuracy and balanced error rate).

The returned list also carries **projection internals** — `X_center`, `X_scale`,
`feature_names`, `beta_vec`, `fit_or`, `best_lambda_idx` — which is what makes the held-out
cohort projections in section 4 possible without refitting.

#### 3. Models fitted

| Key in `or_results` | Training data | Output directory |
|---|---|---|
| `all_strains` | All 4 strains pooled, 3 doses | `OR_modelling/all_strains/` |
| `129S1SvImJ`, `BALBcJ`, `DBA2J` | One strain each | `OR_modelling/<STRAIN>/` |
| `C57BL6J` | C57BL/6J only | `OR_modelling/C57BL6J/3dose/` — routed to a subdirectory, unlike the others |

`build_or_figures()` produces five figures per model: the eta' score strip, feature-weight
bars (**`NULL` when the lasso zeroes every coefficient**, in which case `save_or_outputs()`
silently skips that PDF), the confusion matrix, the latent threshold diagram
(`plot_or_latent_diagram()`, `utils.R` §9), and a stacked latent+score composite whose two
panels share an x-axis via `print_fixed_panel_size_multi()`.

#### 4. Cross-strain generalisation matrix (4 × 4)

How well does a CLM trained on one strain predict dose in another? Built by four
script-local helpers:

| Helper | Role |
|---|---|
| `na_pass_or(strain)` | Features surviving the NA cascade for one strain. |
| `get_or_strain_imputed(strain, feat_set)` | Strain subset restricted to a feature set and median-imputed. |
| `fit_or_cross(model, test)` | Fits a fresh CLM on the model strain and predicts the test strain. |
| `or_cross_metrics(probs, y_true, levels)` | RPS skill, accuracy, macro-F1 from a probability matrix. |

- **Off-diagonal** — feature set is the intersection of both strains' NA-passing features,
  further reduced by dropping zero-variance and residual-NA columns (an all-NA strain × `tx`
  cell survives median imputation as `NaN`). Test features are z-scored **into the model
  strain's training space**, mirroring `fit_pair_model()` in `OW_imputation_sPCA_LDA.R`.
  Train and test mice are wholly disjoint, so no leakage routing is needed here.
- **Diagonal** — reuses the stored k-fold self-performance from `or_results`.

One methodological subtlety worth knowing when reading the matrix: the **RPS null differs
between diagonal and off-diagonal cells**. Diagonal skill is measured against per-fold
training marginals; off-diagonal skill is measured against the *test* strain's own marginal
dose proportions. Both are the correct no-skill benchmark for their context, but the two are
not the same denominator.

Rendered by `plot_or_cross_heatmap()` with a **diverging** palette
(`-0.3` red → `0` white → `1` dark blue) because RPS skill can go negative — a model that
generalises worse than the test strain's base rate. Contrast this with the sequential
white→blue scale used for the accuracy-style metrics in `OW_imputation_sPCA_LDA.R`.

#### 5. Held-out cohort projections: Acute and NAL

Two C57BL/6J cohorts were never used to train anything. Each is pushed through the
already-fitted `all_strains` and `C57BL6J` models — **no refit, so no leakage** — to place
it on the latent withdrawal axis.

`project_onto_or(res, newdata_imputed)` scales the new cohort using the *model's* stored
`X_center` / `X_scale`, applies the same negation to get eta', and returns class
probabilities. It hard-fails with an explicit list of offending columns if any model feature
is absent from the cohort or is still `NA` after imputation, rather than silently returning
a score built on partial data.

| Cohort | Filter | Hypothesis |
|---|---|---|
| Acute | `tx == "Acute", inter_inj == 120, strain == "C57BL/6J"` | Falls between Baseline and Low |
| NAL | `tx == "NAL", inter_inj == 30, strain == "C57BL/6J"` | Compared against the training groups |

Each writes a per-mouse table (eta', per-class probabilities, predicted class, and which
threshold interval eta' lands in via `findInterval()`) and a cohort summary contrasting the
cohort's mean eta' against each training group's mean — the quantitative form of the
hypothesis. Three figures per cohort: a score strip with the CLM thresholds as dashed lines,
a latent density plot extended with a fourth curve, and per-mouse stacked probability bars
ordered by eta'.

The NAL section reuses `project_onto_or()` and `make_acute_table()` verbatim; only the
summary builder and figure builders are duplicated for relabelling, with NAL added to the
palette locally as grey `#7A7A7A` so `utils.R` stays untouched.

**Outputs**

- `results/` — `dose_response_all_mice_imputed.csv`
- `OR_modelling/<MODEL>/` — `OR_linear_predictor_scores.pdf`, `OR_feature_weights.pdf`/`.csv`,
  `OR_conf_matrix.pdf`, `OR_latent_diagram.pdf`, `OR_latent_score_combined.pdf`,
  `OR_kfold_cv_summary.csv`, `OR_rps_summary.csv`, `OR_rps_per_obs.csv`,
  `OR_rps_boot_diagnostics.csv`
- `OR_modelling/cross_strain/` — `cross_strain_model_performance.csv`,
  `OR_RPS_skill_heatmap.pdf` (±`_vals`)
- `OR_modelling/acute_projection/<MODEL>/` and `nal_projection/<MODEL>/` —
  `*_projection_scores.csv`, `*_projection_summary.csv`, `*_scores_strip.pdf`,
  `*_latent_diagram.pdf`, `*_pred_probabilities.pdf`

---

### `OW_strain_delta_figs.R`

Per-feature strain-comparison figures and the accompanying statistics table. Unlike the
other two scripts this one fits no models — it screens features for manual selection,
renders the six chosen phenotypes at publication size, and tests each for a strain effect.

**Runs third.** It consumes CSVs written by `OW_imputation_sPCA_LDA.R` and will fail on a
missing column if the NA filter has removed one of the six hard-coded phenotypes:

| Input | Used for |
|---|---|
| `results/all_mouse_imputed_completed_deltas.csv` | Everything except the last section. One row per mouse, withdrawal − baseline. Columns 1–3 are `mouse_id`, `strain`, `tx`. |
| `results/all_mice_imputed.csv` | The final baseline-behaviour panel only (absolute values, not deltas). |

#### User-selected parameters

There is no parameter block at the top of this script — every threshold is inline:

| Value | Where | What it controls |
|---|---|---|
| `n = 100` | both surveys | How many features reach each survey PDF. |
| `> 0.7` | Survey 2 | Minimum directional consistency: a feature must move the same way in >70% of mice. |
| `0.05` | `select_consistent_features()` default | `zero_tolerance` — the dead zone treated as "no change". **In each feature's native units**, so it means something different for a count than for centimetres. |
| `0.05` | `delta_stats()` | Shapiro-Wilk alpha deciding ANOVA vs Kruskal-Wallis. |
| `1.25` × `2.5` in | `plot_delta()` / `plot_delta_nojitter()` | Publication panel size, fixed so panels align in the manuscript layout. |
| `20` × `70` in | survey PDFs | Page size for the 100-panel facet grids (`nrow = 20`, free y scales). |

#### 1. Two independent feature screens

The script produces **two** survey PDFs from different criteria. They are large facet grids
meant to be eyeballed — neither feeds the publication figures automatically.

| Survey | Ranks by | Finds |
|---|---|---|
| **1 — cross-strain variance** | Each feature is z-scored across all mice (`scale()`), averaged within strain, then ranked by `max − min` of those 9 strain means | Features whose withdrawal response *differs most between strains*. Z-scoring first prevents units from driving the ranking. |
| **2 — directional consistency** | `select_consistent_features()` (`utils.R` §5), filtered to `directional_consistency > 0.7`, then ranked by `signal_to_noise` (mean absolute change ÷ SD) | Features reliably altered *in the same direction* across mice, even where the magnitude varies by strain. |

`select_consistent_features()` treats every numeric column as a feature, so `mouse_id` is
explicitly filtered out of the result.

#### 2. Publication figures

Three near-identical plot builders, differing only in layer and filename:

| Function | Layers | Output suffix |
|---|---|---|
| `plot_delta()` | bar (mean) + jittered points + error bar | `<feature>.pdf` |
| `plot_delta_nojitter()` | bar + error bar | `<feature>_nojitter.pdf` |
| `plot_baseline()` | bar + jitter + error bar, on absolute values | `<feature>_baseline_behavior.pdf` |

All three fill by strain from `strain_delta.colors`, apply `theme_strain_deltas()`, and
export through `print_fixed_panel_size()` so the panel — not the page — is a fixed size.
The delta builders wrap the y-axis label in `bquote(bold(Delta ~ .(lab)))` to prefix it
with Δ; `plot_baseline()` omits the Δ since it plots absolute values.

The six phenotypes selected for the paper, each rendered twice (jitter and no-jitter):

| Feature | Axis label |
|---|---|
| `bin_sum_30_freezing_time_secs` | Freezing time (min) |
| `bin_sum_30_jumping_bout_behavior` | Jumping bouts |
| `bin_sum_30_locomotion_distance_cm_threshold` | Locomotion (m) |
| `bin_sum_30_sap_bout_behavior` | Stretch attend bouts |
| `bin_sum_30_rearing_supported_bout_behavior` | Supported rearing bouts |
| `bin_sum_30_wall_facing_time_secs` | Wall facing (sec) |

Locomotion is divided by 100 (cm → m) into a separate `.loco` frame before plotting, so the
axis label matches the units. A seventh feature, `speed_variance_30m`, is commented out in
both blocks. The final section plots baseline locomotion for `tx == "Naive"` rows only.

#### 3. Statistics

`delta_stats(outcome, factor)` is an adaptive test, not a fixed Kruskal-Wallis:

1. Fit `lm(outcome ~ factor)`.
2. Shapiro-Wilk on the residuals.
3. `p > 0.05` (residuals plausibly normal) → return one-way **ANOVA**.
   Otherwise → return **Kruskal-Wallis**.

All six phenotypes fail the normality check, so Kruskal-Wallis applies throughout — which
is what the summary table reports. Note this makes the branch load-bearing: the extraction
below pulls Kruskal-specific fields (`statistic[["Kruskal-Wallis chi-squared"]]`,
`parameter[["df"]]`), so a phenotype that *did* pass Shapiro-Wilk would return an `aov`
object and break the table build rather than fall back gracefully.

Each phenotype's label is paired with its own test object in a named list, so a row label
cannot drift away from the statistics on that row (an in-script comment records that this
previously happened, swapping the wall-facing and rearing labels).

The table is written twice: as `delta_phenotype_stats.csv`, and as a copy-paste-ready
booktabs LaTeX table via `write_latex_table()` (`utils.R` §10) with a header map and
per-column formatters — `latex_sci` for p-values, `latex_round` for χ² and df, and a `sub()`
that trims `"Kruskal-Wallis rank sum test"` down to `"Kruskal-Wallis"`. `resizebox = TRUE`
because the phenotype names make the table wider than the text block.

**Outputs**

- `results/preprint_figures/strain_deltas/` — the two 20 × 70 in survey facet PDFs, plus
  `<feature>.pdf`, `<feature>_nojitter.pdf` for each of the six phenotypes, and
  `<feature>_baseline_behavior.pdf` for baseline locomotion
- `results/preprint_figures/tables/` — `delta_phenotype_stats.csv` and
  `delta_phenotype_stats.txt` (LaTeX)

---

## Shared Utility Library

### `utils.R`

The shared library sourced at the top of **all four** scripts (the three analysis scripts
above plus `create_summary_table.R`). Nearly every methodological choice in the pipeline —
how missingness is handled, how components are chosen, what "cross-validated" means, how
figures are sized — is a default inside one of these functions rather than a parameter in
the calling script. This section documents those defaults.

Organised into **ten** numbered sections:

| § | Contents | Actually used by |
|---|---|---|
| 1 | Colour palettes & point shapes | all three analysis scripts |
| 2 | `theme_strain_deltas`, `theme_sPCA`, `theme_sPLSDA` | delta figs + dose response; the two sPCA/sPLS-DA themes are applied only from inside §6 |
| 3 | `print_fixed_panel_size`, `print_fixed_panel_size_multi` | all three |
| 4 | `make_na_summary`, `filter_na_summary`, `median_imputation_by_strain_and_tx`, `complete_and_impute` | imputation + dose response |
| 5 | `select_consistent_features` | delta figs |
| 6 | `sPCA_sPLSDA_by_group`, `plot_cross_model_projection` | imputation only |
| 7 | `assign_folds_by_group`, `kfold_splsda`, `loocv`, `loocv_multiclass` | imputation (`kfold_splsda`) + dose response (`assign_folds_by_group`) |
| 8 | `bootstrap_rps_skill` | dose response |
| 9 | `plot_or_latent_diagram` | dose response |
| 10 | `escape_latex`, `latex_sci`, `latex_round`, `df_to_latex`, `write_latex_table` | delta figs + `create_summary_table.R` |

> **What "sparse" means here.** `sPCA_sPLSDA_by_group()` calls `mixOmics::spca()` and
> `mixOmics::splsda()` **without a `keepX` argument**.
>
> mixOmics *does* implement sparsity as a lasso — it documents `spca()` as "sparse
> principal component analysis for variable selection using singular value decomposition
> and lasso penalisation on the loading vectors". But the penalty's strength is set
> entirely by `keepX`, which defaults to `rep(ncol(X), ncomp)`: "By default all variables
> are kept in the model." The docs define the degree of sparsity as the difference between
> `ncol(X)` and `keepX` — zero here.
>
> The source shows the penalty is not merely zero-valued but **skipped outright**:
>
> ```r
> nx = p - keepX[h]
> if (nx != 0) {
>     # rank |loadings|, zero the smallest nx, soft-threshold the remainder
> }
> ```
>
> With `keepX = p`, `nx = 0` and the block never executes; the loadings are the plain SVD
> loadings. Confirmed by fitting against mixOmics' explicitly non-sparse functions on
> identical data (40 × 30 matrix, sign-aligned comparison):
>
> | Comparison | Max abs. loading difference |
> |---|---|
> | `splsda()` no `keepX` vs `plsda()` | **0** — bit-identical, variates too |
> | `spca()` no `keepX` vs `pca(scale = TRUE)` | **~3e-16** — identical to machine precision |
> | `splsda(keepX = c(5, 5))` vs `plsda()` | 0.49 — what a real penalty looks like |
>
> The middle row needs care: `pca()` defaults to `scale = FALSE` while `spca()` defaults to
> `scale = TRUE`, which alone produces a 0.18 discrepancy that can be mistaken for
> shrinkage. Matching the preprocessing collapses it to zero. Zero loadings are zeroed in
> either fit.
>
> So the prefix is nominal: these are ordinary PCA and PLS-DA. The only genuine variable
> selection in the project is the `ordinalNet` lasso (`OW_dose_response.R`) and the NA
> filter in §4. The `abs(comp1) > 0.05` cutoff in the loading bar plots is a **display**
> filter applied after fitting, not model sparsity.
>
> Setting `keepX` would be a one-line change to the two `mixOmics` calls, but it is a
> modelling decision with real consequences. The soft-threshold subtracts a constant from
> the surviving loadings and the vector is then renormalised inside the iteration; the net
> effect measured in the third row is that survivors end up *larger* than in the
> unpenalised fit (e.g. 0.497 vs 0.379). Loading magnitudes are therefore not comparable
> between sparse and non-sparse fits, so every loading table and bar plot would need
> regenerating alongside the scores.

#### §1 — Colour palettes & shapes

| Object | Values | Used for |
|---|---|---|
| `withdrawal_colors` | Naive `#2C5F8D`, 10-50_1/day `#C84630` | Every two-group Baseline/Withdrawal figure |
| `withdrawal_dose_response_colors` | + Acute `#C47A2B`, 20-100_2/day `#32093B` | Dose-response scores, latent diagrams, Acute projection |
| `strain_delta.colors` | `RColorBrewer::brewer.pal(8, "Dark2")` + `#9E9E9E` + `#545454` | The 9 strains (Dark2 caps at 8, so two greys extend it) |
| `strain_delta_loco.colors` | `brewer.pal(9, "Greens")[4:9]` | Continuous baseline-locomotion gradient; the light end is dropped so pale points stay visible |
| `strain_delta_loco_sPLSDA.colors` | Low `#74C476`, High `#00441B` | Two-level activity group |
| `tx_shapes` | 10-50_1/day = `4` (×), Naive = `21` (filled circle) | The one figure encoding treatment by shape and strain by colour |

`B6J_withdrawal_dose_response_colors` and `dose_response_strain_shapes` are defined but
**never referenced** by any script — leftovers from the 4-dose B6J design the old
documentation described.

#### §2 — Themes

All three build on `theme_minimal()`, blank the grid, add a black panel border, and remove
axis ticks. They differ only in emphasis:

| Theme | Axis title | Axis text | Distinctive |
|---|---|---|---|
| `theme_strain_deltas()` | `rel(1.3)` bold | y only, rotated 90° | Legend removed; x tick labels blanked (strain identity comes from fill colour) |
| `theme_sPCA()` | `rel(1.5)` bold | `rel(1.1)` | Both axes labelled |
| `theme_sPLSDA()` | `rel(1.8)` bold | `rel(1.2)` | Largest titles, for the wider sPLS-DA panels |

#### §3 — Plot export

`print_fixed_panel_size(plot, filename, width = 3, height = 2.5)` is what makes panels
align across the manuscript. Rather than sizing the *page*, it converts the plot to a grob,
locates the `"panel"` cell in the gtable layout, overwrites that cell's width and height
with absolute inches, then derives the page size by summing all gtable widths/heights. The
plotting region is therefore identical across figures regardless of how long the axis
labels or legends are. Exported with `bg = "transparent"`.

`print_fixed_panel_size_multi(plots, filename, panel_width, panel_heights)` does the same
for a vertical stack, binding the grobs with `rbind(..., size = "first")` so the panels
share a column width and their x-axes line up. It bypasses patchwork's layout entirely for
sizing reliability — used for the combined latent + score figure in the dose-response
script.

#### §4 — Data quality & imputation

The four functions are designed to be called in order; see the retention-cascade callout
under `OW_imputation_sPCA_LDA.R` above for the filter semantics.

- **`make_na_summary(df, by_strain = FALSE)`** — per-feature NA count, non-NA count, and
  percent missing for every `tx` group, or every `strain` × `tx` cell when
  `by_strain = TRUE`. The feature range is **hard-coded in the function body** as
  `distance_traveled_150m:median_rearpaw_60m`; adding features outside that span silently
  excludes them from the filter. `pct_na` is rounded to one decimal place.
- **`filter_na_summary(df, perc_missing = 50, min_n_not_na = 3)`** — the three-branch
  removal cascade, returning `feature`, `n` (cells that triggered removal) and `reason`.
  Note the **defaults are 50/3**, looser than the 25/3 the imputation script passes; pass
  thresholds by name as scalars.
- **`median_imputation_by_strain_and_tx(df)`** — replaces `NA` in every numeric column with
  that column's median *within its strain × tx group*, so imputed values inherit
  group-level central tendency rather than a cohort-wide mean. A group that is entirely `NA`
  yields `NaN` and survives to be caught downstream.
- **`complete_and_impute(df, id_col, time_col, group_cols, value_cols)`** — builds a
  complete subject × timepoint skeleton with `tidyr::crossing()`, left-joins observed
  values back, then median-imputes the synthesised rows within `group_cols`. Two behaviours
  worth knowing: it **keeps only** `id_col`, `time_col`, `group_cols` and `value_cols`
  (so `sex` and `network_filename` are dropped), and it accepts `value_cols` as either
  names or column indices.

#### §5 — Feature selection

`select_consistent_features(df, zero_tolerance = 0.05)` scores every numeric column of a
delta frame and returns one row per feature with `mean_change`, `sd_change`, `cv`,
`prop_positive`, `prop_negative`, `prop_zero`, `directional_consistency` and
`signal_to_noise`.

- **Directional consistency** = `max(prop_positive, prop_negative)`, so it ranges from 0.5
  (no consistent direction) to 1.0 (every mouse moves the same way). It is computed **across
  mice**, not across strains.
- **`zero_tolerance`** is a dead zone: values with `|delta| <= 0.05` count as zero rather
  than positive or negative, which stops noise near zero from inflating consistency. It is
  applied in each feature's **native units**, so the same 0.05 is a different stringency for
  a bout count than for centimetres.
- **Signal-to-noise** = `mean(|delta|) / sd(delta)`.

The function returns metrics only — it applies no threshold and does no filtering; callers
supply the cutoffs.

#### §6 — Dimensionality reduction

**`sPCA_sPLSDA_by_group()`** is the workhorse behind every scatter plot in the paper. One
call performs the whole sequence:

1. **Preprocessing** — drops zero-variance features, then z-scores each remaining feature
   with `scale()`. (mixOmics is then called with its own `center`/`scale` defaults still
   `TRUE`, which is a no-op on already-standardised data.)
2. **Component selection** — when `spca_ncomp` is `NULL` (always, in this project) it runs a
   *standard* `prcomp()` first, takes the cumulative variance curve, and picks the smallest
   rank reaching `var_threshold` (default `0.90`). That rank is capped at
   `min(n_obs, n_features) - 1`, and if the threshold is never reached it falls back to the
   cap with a warning. The chosen count is reported via `message()`.
3. **sPCA** — `mixOmics::spca(ncomp = <selected>, max.iter = 1000)`.
4. **sPLS-DA** — `mixOmics::splsda(ncomp = 2)` against `contrast_col`.
5. **Figures** — PC1×PC2 and comp1×comp2 scatters (point size 2, legend suppressed unless
   `include_legend = TRUE`), a variance-explained bar plot, and a comp-1 loading bar plot
   filtered to `abs(comp1) > 0.05`. With `splsda_ncomp = 1` the scatter degrades gracefully
   to a jitter plot on LD1.

Colour and shape are fully parameterised (`spca_color_var`, `sPLSDA_shape_var`, …). An
internal `apply_color_scale()` detects whether the mapped column is numeric and switches
between `scale_*_manual` and `scale_*_gradientn` accordingly, which is how the same function
renders both the discrete strain palette and the continuous locomotion gradient. When shape
and colour are both mapped, `fill` is mapped too so the fillable shapes 21–25 colour
correctly.

> **Score-space caveat.** The returned score tables are computed as `X %*% loadings`, not
> from `model$variates`. For component 1 these are identical; for component 2 they diverge,
> because mixOmics deflates `X` between components. The distinction matters because
> `centroids.dist` classification happens in **variate** space — so the cross-model
> projection figures deliberately use `model$variates$X` and `predict()$variates` instead.
> Scatter plots and classification results are therefore not drawn in quite the same
> comp-2 space.

**`plot_cross_model_projection(model_scores, test_scores, centroids, ...)`** renders one
model's latent space with another group projected into it: model group as translucent
triangles behind (`alpha = 0.25`, shape 17), test group as solid circles in front
(shape 19, matching the standard scatters exactly), and the classifying centroids as X
marks (shape 4, `size = 4`, `stroke = 1.4`).

#### §7 — Cross-validation

- **`assign_folds_by_group(group_vec, k_folds = 10, seed = 42)`** — the primitive that makes
  every CV in the project subject-level. Shuffles the *unique* group ids and deals them
  round-robin into folds, then maps each observation to its group's fold, so a mouse's
  baseline and withdrawal rows can never straddle train and test. `k` is capped at the
  number of unique groups. Used by both `kfold_splsda()` and `run_or_pipeline()`.
- **`kfold_splsda(model, reference_group, group = NULL, k_folds = 10, seed = 42, ncomp = 2, beta = 1)`**
  — subject-grouped k-fold CV for two-group sPLS-DA. `mixOmics::perf()` accepts only an
  integer fold count and cannot take custom folds, so the refit/predict loop is written out
  manually: refit on each training fold, classify the held-out fold by `centroids.dist` at
  component `ncomp`, pool predictions across folds, then build the confusion matrix and
  accuracy / specificity / recall / precision / F-beta. Returns
  `performance_summary` + `fig_conf_matrix`, matching `loocv()`'s shape for drop-in use.
- **`loocv()` / `loocv_multiclass()`** — leave-one-out equivalents built on
  `mixOmics::perf(validation = "loo")`, for 2-group and 3+-group models respectively.
  `loocv_multiclass()` adds per-class one-vs-rest metrics plus macro-averaged overall
  metrics and balanced error rate. **Neither is called by any current script** — both were
  superseded by `kfold_splsda()` and by the CV written inline in `run_or_pipeline()`. They
  remain as reference implementations.

#### §8 — Statistical utilities

`bootstrap_rps_skill(rps_obs, null_rps_obs, B = 10000, seed = 42, conf_level = 0.95)`
returns a percentile confidence interval for the RPS skill score. The resampling is
**paired**: one index set is drawn per replicate and applied to *both* the model and null
RPS vectors, so the interval reflects variability in the skill *difference* rather than in
each vector independently. Returns the point estimate, both CI bounds, the confidence level,
and the full `boot_skills` vector — which is what lets `run_or_pipeline()` compute the
skewness and stability diagnostics described above.

#### §9 — Visualization utilities

`plot_or_latent_diagram(res, n_pts = 400, x_pad = 1.5)` draws the CLM's latent axis: one
density curve per dose group, dashed vertical lines at the estimated thresholds, and a rug
of individual eta' values.

The curves are **`dlogis(x, location = group_mean, scale = 1)`** — the latent distribution
the proportional-odds logit model *assumes*, recentred on each group's observed mean. They
are not kernel density estimates of the data, so curve width is fixed by the model's logit
link rather than by the observed spread. The rug shows where the real observations fall.

#### §10 — LaTeX table export

Turns a finished data frame into a booktabs table written to a `.txt` for pasting into the
manuscript. The output requires `\usepackage{booktabs}` and `\usepackage[table]{xcolor}`,
plus `graphicx` when `resizebox = TRUE`.

| Function | Role |
|---|---|
| `escape_latex(x)` | Escapes `& % $ # _ { } ~ ^` and backslashes. Essential here because feature names like `bin_sum_30_freezing_time_secs` would otherwise turn every underscore into a subscript and abort the build. Backslashes are parked on a placeholder first so the braces introduced by `\textbackslash{}` are not re-escaped. |
| `latex_sci(x, digits = 1)` | Compact scientific notation with an unpadded exponent (`3.4e-13`, not `4.1e-03`); exponents of zero collapse to the mantissa. For p-values. |
| `latex_round(x, digits = 1, trim_zeros = TRUE)` | Fixed decimals with trailing zeros dropped — 91.0 → "91", 0.70 → "0.7". Only zeros *after* a decimal point are removed, so `digits = 0` leaves integers intact. |
| `df_to_latex(df, caption, label, ...)` | Builds the table. Column count and order come from `df`, so the same call serves the sample-size and statistics tables. `header_labels` values are inserted as **literal LaTeX** (how `$\chi^2$` survives unescaped); `col_format` maps a column to a formatter whose output is also inserted verbatim. Unformatted numeric columns print as integers, unformatted text is escaped. `row_labels` marks a trailing summary block and inserts a second `\midrule` above it. Alternating row shading via `\rowcolors{2}{gray!15}{white}`. |
| `write_latex_table(df, file, ...)` | Thin wrapper — creates the output directory, writes the lines, returns them invisibly. |

---

## Nextflow Postprocessing Pipeline

`nextflow_postprocess_src/` contains the upstream pipeline that converts raw Nextflow
output into the analysis-ready dataset consumed by the scripts above. These scripts are
run once, before any analysis. See `nextflow_postprocess_src/README.md` for full details.
