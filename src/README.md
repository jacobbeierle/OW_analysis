# OW Preprint Analysis — `src/` Directory

Analysis scripts for the opioid withdrawal (OW) preprint. The pipeline runs from the
curated Nextflow dataset through imputation, dimensionality reduction, dose-response
modelling, and figure generation. All scripts set `setwd()` to the project root and source
`src/utils.R` for shared functions.

`src/verify_cross_model.R` is not part of the pipeline: it is a standalone check for the
cross-model validation section that fits and tunes nothing, so it runs in seconds. Source
`OW_imputation_sPCA_LDA.R` through the cross-model helper definitions, then source it. It
asserts that `comparison_group()` reproduces `CROSS_MODEL_MAP.csv` exactly, that no cell
shares mice between its train and test frames, and that every training frame is large
enough to tune. Run it after touching anything in that section.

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
| `na.max.pct.missing` | `25` | Passed by name to `filter_na_summary(perc_missing = )`. Branch 1 of the retention cascade below. Set once in `utils.R` and shared by every script that sources it, including `OW_dose_response.R` — neither script overrides it locally. |
| `na.min.observations` | `3` | Passed by name to `filter_na_summary(min_n_not_na = )`. Branch 2 of the cascade. |
| `sPCA_var_goal` | `0.90` | Cumulative-variance target handed to `tune_spca_model(var_threshold = )`; sets **K_max**, the deepest component the tuning search goes to. |
| `run_spca_tuning` | `FALSE` | `TRUE` re-runs the multi-hour sPCA tuning pass. Leave `FALSE` to fit and plot from the saved table. |
| `spca_tune_alpha` | `0.10` | Significance level for the sPCA component rule. A component is kept while its reproducibility is *significantly above that model's own chance floor*, stopping at the first that is not; minimum 2. Applied **at fit time**, so changing it costs nothing. Matches the alpha mixOmics uses in its own `t.test.process` keepX selection. |
| `sPCA.width` / `sPCA.height` | `2` / `2` in | Panel (not page) dimensions for exported sPCA PDFs. |
| `sPLSDA.width` / `sPLSDA.height` | `2` / `2` in | Panel dimensions for sPLS-DA scatter and cross-model projection PDFs. |
| `dose_order` | `c("Naive", "10-50_1/day")` | Axis order for confusion matrices; also drives the relabel to "Baseline" / "Withdrawal". |
| `set.seed(42)` | `42` | Global seed. Fold assignment additionally re-seeds internally (`assign_folds_by_group(seed = 42)`), so CV is reproducible independent of call order. |

Thresholds and choices that are **hard-coded inline** rather than exposed at the top:

- **Activity groups** — assigned by strain name in a `case_when()` (twice: once on the
  delta frame, once on the imputed frame). Low = 129S1/SvImJ, A/J, AKR/J, BALB/cJ;
  High = C57BL/6J, CAST/EiJ, DBA/2J, NOD/ShiLtJ. These are *a priori* labels
  from published locomotor phenotypes, not data-derived clusters.
- **Cross-validation** — `kfold_splsda(k_folds = 10, seed = 42, ncomp = NULL, beta = 1)`
  by default, always with `reference_group = "10-50_1/day"` (withdrawal is the positive
  class). `k_folds = 10` is a *request*: the effective `k` is capped at the number of
  mice carrying the rarer treatment group, which bites on four models (BALB/cJ 5,
  CAST/EiJ 9, DBA/2J 4, NOD/ShiLtJ 4). `ncomp = NULL` means "score at the
  tuned `choice_ncomp`", which is 1 for 9 of the eleven models. Exception-1 cells of
  the cross-group matrix use `assign_folds_by_group()` and `k_folds = 10L` unchanged.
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
4. `filter(strain != "C3H/HeJ")` — leaves the 8 strains carried through the paper (SWR/J
   is dropped by the next line).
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

The sPCA and sPLS-DA analyses live in **separate sections** of the script, and no loop
spans both. Both drop zero-variance features and z-score each remaining feature
(`scale()`) via the shared `prep_model_matrix()`, then diverge: the sPLS-DA half fits
`mixOmics::splsda()` against `contrast_col`, and the sPCA half is itself split in two.

**The sPCA runs as two passes**, because tuning is expensive and figures are not:

1. **`sPCA Tuning Pass`** — gated by `run_spca_tuning` (default `FALSE`). Calls
   `tune_spca_model()` once per model, searching `keepX` for *every* component up to
   K_max and recording each component's cross-validated reproducibility. Results go to
   `spca_tuning_compiled.csv`. Cost scales as roughly `ncomp^1.9` — on the all-mice model
   `ncomp = 2/4/8/16` takes 15.5/47.6/155/587 s — so a cold run over all 13 models is a
   1.5–2.5 hour job. The 13 calls are written out explicitly, not looped, so any one
   model can be re-tuned in isolation and merged back with `update = TRUE`.
2. **`sPCA Models and Figures`** — reads that CSV, tests each component against its
   model's chance floor at `spca_tune_alpha`, fits and plots. Seconds, and re-runnable in
   a fresh session without re-tuning.
3. **`sPCA Component-Reproducibility Diagnostics`** — **ungated**, like the cross-model
   projection figures. Reads only the tuning table and refits nothing, so it changes no
   figure or CSV produced by step 2. Renders the evidence for every component count in
   three forms (per model, faceted, overlaid), each panel carrying that model's own chance
   floor and its per-component significance boundary. Asserts that the components it marks
   as retained are the components step 2 actually fitted — a check only possible after
   step 2, since it compares against `sPCA_final_model_parameters.csv`.

**Changing `alpha` does not require re-tuning.** The table stores every searched
component, so `sPCA_by_group(alpha = )` re-selects components from the saved results. The
sPLS-DA half has no equivalent pass; it still tunes inline.

**The component rule was a flat threshold and is not any more.** `spca_tune_cor_min = 0.50`
sat *below* the noise floor for four of the eight strain models, which inverted the counts:
DBA/2J kept 11 of 11 components from 16 mice while all_mice kept 5 of 33 from 160. The rule
is now a per-model significance test (see the `cor_mean` callout in §6), which moved the
counts to:

| model | flat 0.50 | test @ α=0.10 | | model | flat 0.50 | test @ α=0.10 |
|---|---|---|---|---|---|---|
| all_mice | 5 | **20** of 33 | | CAST/EiJ | 2 | **2** of 13 |
| deltas | 9 | **15** of 31 | | DBA/2J | 11 | **2** of 11 |
| all_mice_baseline | 8 | **13** of 25 | | BALB/cJ | 7 | **2** of 7 |
| high_activity | 8 | **12** of 24 | | NOD/ShiLtJ | 6 | **2** of 6 |
| low_activity | 4 | **6** of 29 | | 129S1/SvImJ | 7 | **7** of 13 |
| C57BL/6J | 4 | **6** of 17 | | A/J | 6 | **5** of 15 |
| AKR/J | 4 | **4** of 17 | | | | |

Two consequences worth knowing. **PC1…PCk are bit-identical regardless of `ncomp`** —
mixOmics deflates sequentially — so *no PC1×PC2 scatter changed*; what moved is
`cum_var_explained` (all_mice 0.58→0.82, DBA/2J 0.91→0.47) and the width of the score and
loading tables. And **the `min_ncomp = 2` floor fires for no model**: the four smallest land
on 2 because their leading significant run genuinely *is* 2, so PC2 clears its chance floor
for all 13 tuned models and every PC1×PC2 scatter is now cross-validated.

**Three counts are one component from moving**, and the provenance says which: read
`p_at_next` in `sPCA_final_model_parameters.csv`. all_mice_baseline's own cut is marginal
(p = 0.093), NOD/ShiLtJ's is 0.081 — at α = 0.05 its run collapses to 1 and the floor
*would* fire — and low_activity's next component sits at p = 0.111.

The two analyses are independent — the sPLS-DA is fitted on the z-scored features
directly, **not** on sPCA scores. Method details are under `utils.R` §6 below.

Model objects follow the naming convention `sPCA_<name>` and `sPLSDA_<name>`; the table
below names the sPCA object, with the sPLS-DA sibling in the sPLS-DA section.

| Model object | Input | `contrast_col` | Colour / shape | `first_pheno_col` |
|---|---|---|---|---|
| `sPCA_all_mice_baseline` | `all_imputed` filtered to `tx == "Naive"` | `strain` | strain | 6 |
| `sPCA_all_mice` | `all_imputed` | `tx` | tx | 6 |
| `sPCA_strain_specific` (loop, ×9) | per-strain re-filtered + re-imputed | `tx` | tx | 6 |
| `sPCA_strain_deltas` | delta frame + activity | `activity` | strain | 6 |
| `sPCA_deltas_loco` (legend) / `sPCA_deltas_activity` (no legend) | delta frame + activity | `activity` | continuous `locomotion` (sPCA) / activity (sPLS-DA) | 6 |
| `sPCA_high_activity_mice` / `sPCA_low_activity_mice` | `all_imputed` split by activity | `tx` | tx | 7 (`activity` is relocated to column 1) |
| `sPCA_all_mice.tx_shape_strain_color_sPLSDA` | `all_imputed` | `tx` | strain colour + `tx_shapes` | 6 |

Each `tx`-contrast model is scored by `kfold_splsda(<the whole sPLSDA_by_group result>, reference_group = "10-50_1/day", group = <mouse_id>)`; the delta model is
scored with `reference_group = "Low"`. Note the first argument is the **fit object, not
`$model_sPLSDA`** — the CV needs `X_raw` to re-scale inside each fold and
`splsda_choice_ncomp` to score the tuned component, and passing a bare model errors out
saying so. Passing `group = mouse_id` is what makes the folds subject-grouped — a
mouse's baseline and withdrawal rows always land in the same fold.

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

Recomputes, for each analysis group (All, High, Low, and each of the 8 strains), which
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

An 11 × 11 matrix (All, High, Low + 8 strains) of "how well does the model trained on
group A classify group B". Built by a set of **script-local helper functions** defined in
this file, not in `utils.R`:

| Helper | Role |
|---|---|
| `get_group_data()` / `model_strains()` | Resolve a group name to its rows / its constituent strains. |
| `comparison_group()` | Classifies a cell as group 1/2/3/4 by strain-set containment. Reproduces `CROSS_MODEL_MAP.csv` 121/121 (asserted by `verify_cross_model.R`). Replaced `is_exception1()`. |
| `cell_frames()` | Builds one cell's train/test frames on the model ∩ test feature set. `drop_model_mice = TRUE` is the group-3 de-overlap; a no-op for group 2. |
| `cell_key()` / `tune_cell()` | Per-cell tuning. `cell_key()` makes a composite key (`High__C57BL6J`, `All__High__f03`) that goes in the `model` column of `tune_splsda_model()$df_summary`, which `splsda_spec()` then consumes unchanged. `tune_cell()` returns `NULL` when the rarest class is < 3, which is how a cell becomes `NA`. |
| `fit_group_model()` | Fits the cell's **sparse** sPLS-DA from its own tuning rows and returns the **whole fit object** — callers need `splsda_choice_ncomp` to know which component to score at. |
| `predict_into()` | Z-scores the test features using the **training** set's means and SDs, then classifies with `predict(...)$class$centroids.dist[, ncomp]` at the cell's own tuned component count. |
| `cell_provenance()` / `na_cell()` | Per-cell provenance columns, and the all-NA row for an untunable cell. |
| `train_score_df()` / `score_df()` / `centroid_df()` | Extract coordinates from `model$variates$X` and `predict()$variates` — deliberately *not* `X %*% loadings`, because only the variate space is the space `centroids.dist` classifies in. Component 1 is identical under both conventions; component 2 is not, because mixOmics deflates X between components. |
| `projection_rows()` | Flattens one cell's figure payload (model layer / test layer / centroids) into the tidy rows written to `cross_model_projection_scores.csv`. |
| `cell_metrics()` | Thin wrapper over `binary_metrics()` (utils.R §7) — the **same** definition the diagonal's `kfold_splsda()` uses, so the two halves of the matrix are comparable by construction rather than by inspection. Renames `recall`→`sensitivity`, `f_beta`→`f1`. This replaced a `caret::confusionMatrix()` call and dropped that dependency. |
| `fit_pair_model()` / `fit_pair_model_kfold()` | The two off-diagonal fitting routes (below). |

**Feature set per cell.** The most generous set possible: features passing the NA filter
in the model group **∩** passing it in the test group, further reduced by the
zero-variance drop inside `prep_model_matrix()`.

**Four comparison groups.** `CROSS_MODEL_MAP.csv` in the repo root is the specification;
`comparison_group()` reproduces it exactly and `src/verify_cross_model.R` asserts that
(121/121, census 11/74/18/18). Groups 3 and 4 are exact transposes, hence equal counts.
Every group fits a **sparse, per-cell-tuned** model; the group determines only how the
test set is made leakage-free.

- **Group 1 — diagonal** (12 cells). Reuses the pre-computed subject-grouped k-fold
  metrics from `compiled_conf_matrix_summary.csv` (built in the preceding section by
  globbing every `*_sPLS-DA_kfold_summary.csv`). No refit, no projection figure. Uses the
  model group's **own full feature set**, so its stored tuning row is directly valid.
- **Group 2 — disjoint** (74 cells). No shared mice; train on the model group, project
  the test group.
- **Group 3 — model ⊂ test** (18 cells). The model's own mice sit inside the test set, so
  `cell_frames(drop_model_mice = TRUE)` removes them before projecting — without that,
  the model would be scored on its own training animals. Consequence when reading a tile:
  it tests on fewer mice than its column label implies, so `High × All` is really *High
  tested on Low mice* and returns the identical number to `High × Low`.
- **Group 4 — test ⊂ model** (18 cells). `fit_pair_model_kfold()` withholds *only the
  test-group mice*, so all other mice always stay in training and the model remains
  representative of the aggregate. Each fold is **re-tuned as well as refit**, and
  predictions are pooled across folds into one confusion matrix so every test observation
  is classified exactly once. Folds come from `assign_folds_stratified_by_group()` with
  `k` capped at the rarest class's mouse count — stratification matters more here than it
  used to, because a single-class training fold would now break `tune.splsda()`, not just
  the fit. **The group-4 projection figure is not drawn from the folds** — see §7.

**Comparability caveat for the methods.** Group 1 uses the model group's full feature set
while groups 2–4 use the model ∩ test intersection, so diagonal-vs-off-diagonal
differences partly reflect feature availability, not only generalization. Unavoidable — a
model cannot be tested on features the test group lacks.

**Cost and gating.** The matrix now runs 200 `tune.splsda()` calls (74 group-2 + 18 group-3 +
90 group-4 fold tunes + 18 group-4 reference-fit tunes; each group-4 cell caps at 5 folds
here), previously measured at 55 minutes against the larger 12-group census (144 cells,
282 calls) — not yet re-timed against the current 11-group one, but expect a
roughly proportional drop. It is gated behind `run_cross_model_validation` (default `FALSE`) like the tuning passes. The gated pass writes **two** CSVs — the metrics
(`cross_group_model_performance.csv`) and every plotted coordinate
(`cross_model_projection_scores.csv`). Both the heatmap section and the projection section
read from disk, so every figure re-renders without rebuilding the matrix. Only a change to
the *models* needs the gate.

**Untunable cells.** `tune_cell()` returns `NULL` when a training frame's rarest class is
< 3, and the cell reports `NA` rather than being silently fitted non-sparse; for a group-4
cell, one untunable fold makes the whole cell `NA`, because dropping a fold would leave
test observations unclassified. On the current data **no cell is untunable**, but several
small strain model groups sit close to the boundary (rarest class = 3), so a single lost
animal could blank a strain's cells. Treat a blank tile as a signal that upstream
filtering moved. The bigger practical caveat is fragility rather than failure:
30 of 121 cells are tuned on a rarest class of ≤ 5 (all 10 cells of each of the DBA/2J,
NOD/ShiLtJ and BALB/cJ model groups), which is why `train_min_class_n` and `folds_used`
are recorded per cell.

#### 7. Cross-model projection figures

A separate, **ungated** section renders every off-diagonal cell from
`cross_model_projection_scores.csv`. Restyling, re-thresholding and re-laying-out therefore
cost seconds rather than the full matrix. Two outputs per model, both from the *same*
`plot_cross_model_projection()` call so a panel cannot look one way alone and another way
in the grid:

- `<MODEL>/<TEST>_projected_to_<MODEL>.pdf` — one cell. Panel size depends on the cell's
  dimensionality (see below): 3.5 × 3.5 in for a 2-D scatter, 5 × 1.5 in for a 1-D strip
  (`projection_cell_width_2d`/`_height_2d`/`_width_1d`/`_height_1d`, kept separate from the
  `sPLSDA.width`/`sPLSDA.height` that size the other sPLS-DA scatters in this script, which
  must not move because of this section).
- `<MODEL>/_grid_<MODEL>.pdf` — that model's 11 test sets at once, assembled by
  `print_fixed_panel_size_grid()` (`utils.R` §3) into a 4-wide gtable. Panel *width* is one
  uniform value (`projection_grid.width`, 2.2 in) for every panel in the grid, necessarily so:
  `gtable::rbind()` reconciles column widths across every row it stacks (one shared width per
  column position for the whole table), so a column that ever holds a wider panel stretches
  that same column in every other row too — there is no way to keep a 2-D panel's width from
  being pulled to match a 1-D panel's if they ever land in the same column position. Panel
  *height* has no such constraint (`rbind()` keeps each row's own height), so a mixed model
  (`Low`, `CAST/EiJ`) gets two heights: 2-D cells at `projection_grid.height` (1.9 in), 1-D
  cells at the shorter `projection_grid.height_1d` (1.0 in). `render_projection_model()`
  reorders panels 2-D-first/1-D-last before handing them to
  `print_fixed_panel_size_grid()`, which pads each such run to a full row on its own — so the
  1-D strips land in short rows of their own underneath the 2-D scatters, rather than a mixed
  row being forced to the taller height. This is what actually brings the 1-D panels close
  enough together to compare at a glance.

Point size itself (`point_size = 2` etc.) is unchanged from the previous, smaller panels —
only the canvas grew, specifically so that overlapping points pull apart visually rather
than points being drawn larger.

**These are quality-control figures, not evidence.** They exist to scan score distributions
for extreme animals. The heatmap is the assessment.

**Dimensionality.** A panel is drawn in as many components as its cell was *scored* at,
capped at two. Most cells score on comp 1 alone — 104 of 132 — and so appear as a strip
with class on y and jitter for legibility, because the classifier never consulted a second
axis. Nothing is lost by reading comp 1 off the 2-component fit: mixOmics fits components
sequentially, so comp-1 variates, loadings and class centroids are bit-identical to what a
1-component fit produces. `comp2` is written to the CSV for every cell regardless, so a
panel can be forced to 2-D at render time (`force_ncomp = 2`) without refitting. The two
geometries are also sized differently in the standalone PDFs: a 1-D strip is drawn shorter
than a 2-D scatter (its two classes sit close together, which is what makes them easier to
compare) and wider (spreading points along comp 1 is a strip's only way to pull an overlap
apart).

**Group 4 is in-sample, by design.** Its k fold models each re-tune and re-fit on their own
rows, so their latent spaces differ in scale and rotation, not merely in the arbitrary sign
of a PLS component — one cell spans `keepX` `10/10/10/10` to `25/50/50/10/400`. Overlaying
them draws a picture of no single model, against centroids averaged over ten different
fits. The figure therefore uses the reference fit alone: one space, its own real centroids.
A group-4 test set is a strict row-subset of the model group (asserted in
`verify_cross_model.R` §4 — same `network_filename`, identical imputed values), so its mice
are read straight off that fit's training variates and the panel partitions the model group
rather than re-projecting anything. Panel titles carry `(in-sample)`. This replaced the
fold-pooling and sign-alignment path; `align_signs()` / `apply_signs()` are gone.

**Centroid color.** The X mark is drawn a darker shade of the same class color as the point
cloud it belongs to (`darken_hex()`, `utils.R` §6), not a value pulled from a second palette
— ggplot allows only one scale per aesthetic, and the model/test layers already claim
"colour" for the discrete class scale, so the centroid's per-row hex is passed as a plain
(non-`aes`) `colour =` vector, which bypasses the scale system rather than competing with it.
`centroid_darken` (default 0.35) sets how much darker.

**Outlier labels.** Only TEST-set points are ever labelled (the model/background layer never
carries the flag column `plot_cross_model_projection()` looks for). A test point is labelled
when it sits more than `projection_outlier_units` (default 20, in comp-score units) from the
centroid of its **own metadata class** — ground truth, not the predicted label — on *either*
plotted component. This is a flat distance, not a statistical one, and deliberately blind to
which side of the decision boundary a point lands on: a label means "far from where this
mouse's own treatment group actually is," never "misclassified" (the confusion-matrix metrics
already answer that separate question). A mouse can be labelled while sitting on the *correct*
side of the boundary, e.g. several DBA/2J Naive mice project correctly into `CAST/EiJ`'s Naive
half-space on comp 1 while still landing 30–95 units out on comp 2 — extreme, not wrong.

**Each panel is its own latent space.** A cell is fitted on the features both its groups
support, so the eleven panels in one grid have eleven different feature sets and their axes
are not comparable across panels. Compare a point to the cloud it sits in, never to a point
in the panel beside it.

#### 8. Heatmaps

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
- `results/preprint_figures/sPCA_plots/spca_tuning/` — `spca_tuning_compiled.csv`,
  `spca_tuning_curves.csv`, `<model>_tuning.pdf` keepX curves, and the two tables every
  component count is argued from, at different grains:
  `sPCA_final_model_parameters.csv` (one row per fit — selection evidence *and* fit
  provenance, consolidated) and `spca_component_selection.csv` (one row per model ×
  component — the per-component test results behind each count)
- `results/preprint_figures/sPCA_plots/spca_tuning/component_reproducibility/` —
  `<model>_component_repro.pdf` ×13 and two cross-model views:
  `_facet_component_repro.pdf`, `_overlay_component_repro.pdf`
- `results/preprint_figures/sPLS-DA_plots/` (+ `strain_specific/`) — comp1×comp2
  scatters, `<model>_tx_sPLS-DA_<comp>_loadings.pdf` loading panels (one per
  cross-validated component, 14 in total across the 11 models), score and loading
  tables, `na_filter_report.csv`, `na_filter_reasons.csv`
- `results/preprint_figures/sPLS-DA_plots/conf_matrix/` — per-model confusion matrix PDFs
  and k-fold summary CSVs, `compiled_conf_matrix_summary.csv`,
  `cross_group_model_performance.csv`, and the four metric heatmaps (×2 variants)
- `results/preprint_figures/sPLS-DA_plots/cross_model_projections/` —
  `cross_model_projection_scores.csv` (every plotted coordinate; the handoff between the
  gated pass and the ungated render section)
- `results/preprint_figures/sPLS-DA_plots/cross_model_projections/<MODEL>/` —
  `<TEST>_projected_to_<MODEL>.pdf`, one per off-diagonal cell, plus
  `_grid_<MODEL>.pdf`, that model's 11 test sets in one 4 × 3 figure

---

### `OW_dose_response.R`

Ordinal regression modelling of opioid dose as an *ordered* outcome. Treats dose as a
ranked variable (Baseline < Withdrawal < High) rather than unordered classes, fits a regularized
cumulative link model (CLM) per strain, measures cross-strain generalisation, and projects
two held-out cohorts through the fitted models.

This script contains **no sPCA or sPLS-DA** — neither `sPCA_by_group()` nor `sPLSDA_by_group()` is ever called
here. All dimensionality-reduction models live in `OW_imputation_sPCA_LDA.R`.

#### User-selected parameters

| Object | Value | What it controls |
|---|---|---|
| `na.max.pct.missing` | `25` | Branch 1 of the NA cascade. Same global default from `utils.R` as `OW_imputation_sPCA_LDA.R` — `OW_dose_response.R` never reassigns it, even though the dose designs split the same mice across 3 dose levels and so have smaller per-cell counts. |
| `na.min.observations` | `3` | Branch 2 of the cascade. |
| `dose_levels_or_3dose` | `c("Naive", "10-50_1/day", "20-100_2/day")` | The ordinal scale. Order **is** the model — `factor(..., ordered = TRUE)` makes this the rank sequence the CLM fits against. |
| `dose_labels_or_3dose` | Baseline / Withdrawal / High | Display labels on every axis and legend. |
| `first_pheno_col_or` | `6` | Columns 1–5 are metadata; features start at 6. |
| `or_base_path` | `results/preprint_figures/dose_response/OR_modelling/` | Output root; every model writes to a subdirectory of this. |

Hard-coded inside `run_or_pipeline()` and its helpers rather than exposed at the top:

- **Model form** — `ordinalNet(family = "cumulative", link = "logit", alpha = 1, standardize = FALSE)`. `alpha = 1` is pure lasso; `standardize = FALSE` because features are pre-z-scored. `maxiterOut = 500` on the full fit, `1000` inside CV folds.
- **Lambda selection** — `which.min(fit$aic)` along the full regularization path, recomputed independently inside every fold.
- **Cross-validation** — `k_folds = 10L`, `seed = 42L`.
- **Bootstrap** — `B = 10000` for the reported CI, plus a second `B = 50000` run purely as a stability diagnostic.
- **Diagnostic trip points** — warn if `|skewness| > 0.5`, or if the CI endpoints shift more than `0.01` between B=10 000 and B=50 000.
- **Latent diagram** — `n_pts = 400`, `x_pad = 1.5`, kernel density curves (`stats::density()`) at a fixed bandwidth `bw = 1`, not a parametric logistic density (see `utils.R` §9).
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
`median_imputation_by_strain_and_tx()` exactly as documented above, at the same `25` / `3`
thresholds used everywhere else. Writes `results/dose_response_all_mice_imputed.csv`.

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
  **Both call sites pass `mouse_id`, so this branch is never exercised** by the script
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
| Acute | `tx == "Acute", inter_inj == 120, strain == "C57BL/6J"` | Falls between Baseline and Withdrawal |
| NAL | `tx == "NAL", inter_inj == 30, strain == "C57BL/6J"` | Compared against the training groups |

Each writes a per-mouse table (eta', per-class probabilities, predicted class, and which
threshold interval eta' lands in via `findInterval()`) and a cohort summary contrasting the
cohort's mean eta' against each training group's mean — the quantitative form of the
hypothesis. Four figures per cohort: a score strip with the CLM thresholds as dashed lines,
a latent density plot extended with a fourth curve, per-mouse stacked probability bars
ordered by eta', and a stacked latent+score composite mirroring `OR_latent_score_combined.pdf`.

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
  `*_latent_diagram.pdf`, `*_pred_probabilities.pdf`, `*_latent_score_combined.pdf`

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
| **1 — cross-strain variance** | Each feature is z-scored across all mice (`scale()`), averaged within strain, then ranked by `max − min` of those 8 strain means | Features whose withdrawal response *differs most between strains*. Z-scoring first prevents units from driving the ranking. |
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

#### 4. Heritability of Δ phenotypes

Broad-sense heritability (H² = V_G / (V_G + V_E)) of the same six phenotypes, in all 8
strains, using the `utils.R` §11 helpers. Only 34 of 115 mice were recorded in both sessions,
and AKR/J, BALB/cJ and C57BL/6J have no paired mice. The completed deltas fill each missing
session with a strain × tx median, which shrinks within-strain variance, so an ICC on them is
biased upward. Two estimators are therefore reported per phenotype:

| Estimator | Data | Notes |
|---|---|---|
| A. Linear mixed model, LMM (primary) | `all_mice_imputed.csv`, observed sessions only | `y ~ wd + sex + (1 + wd \| strain) + (1 \| mouse_id)`; H² = σ²_slope / (σ²_slope + 2σ²_resid). Falls back to `\|\|` when the correlated fit is singular |
| B. ICC, completed deltas | the plotted values | Upward-biased |

A simulation on this exact design (true H² = 0.20 / 0.50) gave median estimates of
A = 0.18 / 0.48 and B = 0.25 / 0.50. Each row also reports a 95% parametric-bootstrap
CI (`h2_boot_nsim`, default 1000; set to 0 to skip), and a boundary-corrected LRT p for
V_G > 0. Estimator A takes its residual variance only from within-mouse differences in
paired mice. When more than half of the paired deltas are exactly 0 (a floor effect, e.g.
jumping), that variance is not identified, and the row is flagged "Unreliable" instead of
being reported at face value.

**Outputs**

- `results/preprint_figures/strain_deltas/` — the two 20 × 70 in survey facet PDFs, plus
  `<feature>.pdf`, `<feature>_nojitter.pdf` for each of the six phenotypes,
  `<feature>_baseline_behavior.pdf` for baseline locomotion, and `delta_heritability.pdf`
  (H² ± 95% CI for estimators A and B; jumping appears only in the table; styled
  by `theme_heritability()`)
- `results/preprint_figures/tables/` — `delta_phenotype_stats.csv` / `.txt` (LaTeX) and
  `delta_phenotype_heritability.csv` / `.txt` (LaTeX)

---

### `create_summary_table.R`

**Runs last**, after all three analysis scripts above. Fits and tunes nothing — every table
it produces is re-derived from CSVs those scripts already wrote, so this script can never
disagree with the figures built from the same run. Its job is to assemble the manuscript's
sample-size and supplemental tables, in both CSV and copy-paste-ready LaTeX (`.txt`) form via
`write_latex_table()` (`utils.R` §10).

#### 1. Sample-size tables

Re-imports and re-filters `OW_final_nextflow_dataset.csv` the same way
`OW_imputation_sPCA_LDA.R` does (drop `C3H/HeJ` and `SWR/J`, relabel `"aseline"` filenames as
`Naive`, keep the 30-min Naive / 120-min withdrawal design), then classifies every mouse by
which treatment levels it contributes (`Naive only` / `Withdrawal only` / `Withdrawal and
Naive` / plus the two `High Withdrawal` variants for the 20-100_2/day dose-response arm).
Four tables come out of one classifier, pivoted differently: by strain
(`treatment_summary.csv`), by strain × sex (`treatment_by_sex_summary.csv`), by activity
group (`activity_summary.csv`), and by activity group × sex (`activity_by_sex_summary.csv`).
The strain and activity tables are then row-bound into two combined LaTeX tables
(`n_sex_collapsed.txt`, `n_by_sex.txt`) with the pooled activity-group rows relabelled "Low
Activity" / "High Activity" / "All mice".

#### 2. Ordinal-regression performance table

Reads `OR_rps_summary.csv` and `OR_kfold_cv_summary.csv` from each of the five
`OW_dose_response.R` output directories (pooled + 3 single-strain 3-dose models + the
C57BL/6J 3-dose model, which is routed under a `3dose/` subdirectory to distinguish it from
the excluded 4-dose/Acute design) and assembles one row per model: RPS skill score with its
bootstrap CI, overall F1-beta and accuracy. Every lookup is by name and asserts it matched
exactly one record, so an upstream column rename or row reorder fails loudly here rather than
silently shifting a value. Writes `OR_model_metrics.csv` / `.txt`.

#### 3. sPCA / sPLS-DA parameter and non-zero-loading tables

Reads `sPCA_final_model_parameters.csv` and `sPLSDA_final_model_parameters.csv`, drops the
duplicate-fit rows (`sPCA_deltas_loco`, `sPLSDA_all_mice.tx_shape_strain_color` — the same
fits as `sPCA_strain_deltas` / `sPLSDA_all_mice` under a second label for a differently
coloured figure), and writes the trimmed parameter tables (`sPCA_model_parameters.csv` /
`.txt`, `sPLSDA_model_parameters.csv` / `.txt`).

`compile_loading_table()` then builds the companion non-zero-loading tables — one row per
feature, one column per model × component — by reading the per-model
`*_PC_feature_loadings.csv` / `*_sPLS-DA_feature_loadings.csv` files those scripts wrote, and
asserting each model's `colSums(loadings != 0)` matches the non-zero counts already recorded
in its parameter row. A feature absent from a model's own feature set lands as `NA`; a
feature present but not selected lands as `0` — the two are kept distinct all the way to the
output, since collapsing them would hide a real distinction. Writes
`sPCA_nonzero_loadings.csv` (no LaTeX companion — 13 models × components is ~90 numeric
columns, a spreadsheet artifact rather than a typesettable table) and
`sPLSDA_nonzero_loadings.csv` / `.txt` (the LaTeX version renders landscape, `longtable`,
`scriptsize`, since it spans pages at 15 columns).

An OR-side companion (`OR_nonzero_loadings.csv`, CSV only) is built separately from
`OR_feature_weights.csv` per model, since an OR fit's coefficients have no per-component axis
and no zero-filled "full" matrix to select non-zeros from.

#### 4. Modelling feature-definitions glossary

One row per phenotype × measure combination that reaches any of the three model families
(sPCA, sPLS-DA, OR), built from the union of features in the loading/weight tables above,
parsed back into pipeline / phenotype / measure via four naming-grammar regexes (JABS bin
features, the rearpaw morphometrics prefix-measure exception, the remaining morphometrics
features, and gait). Phenotype and measure definitions and units are joined in from a
hand-curated guide workbook (`Nextflow_features_measures.xlsx`) — the single source of truth
for this table; a value this script cannot fill from the guide is left blank, marked
`**`-prefixed where inferred from the data instead, and listed on a companion "unresolved"
sheet rather than silently omitted. Writes both sheets to
`modelling_feature_definitions.xlsx` via `writexl` (styling per cell is not available without
`openxlsx`, hence the `**` marker convention instead of cell shading).

**Outputs** (all under `results/preprint_figures/tables/`)

- `treatment_summary.csv`, `treatment_by_sex_summary.csv`, `activity_summary.csv`,
  `activity_by_sex_summary.csv`, `n_sex_collapsed.txt`, `n_by_sex.txt`
- `OR_model_metrics.csv` / `.txt`, `OR_nonzero_loadings.csv`
- `sPCA_model_parameters.csv` / `.txt`, `sPCA_nonzero_loadings.csv`
- `sPLSDA_model_parameters.csv` / `.txt`, `sPLSDA_nonzero_loadings.csv` / `.txt`
- `modelling_feature_definitions.xlsx` (`definitions` + `unresolved` sheets)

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
| 3 | `print_fixed_panel_size`, `print_fixed_panel_size_multi`, `print_fixed_panel_size_grid` | all three (`_grid` imputation only) |
| 4 | `make_na_summary`, `filter_na_summary`, `median_imputation_by_strain_and_tx`, `complete_and_impute` | imputation + dose response |
| 5 | `select_consistent_features` | delta figs |
| 6 | `tune_spca_model`, `write_spca_tuning`, `read_spca_tuning`, `spca_spec`, `sPCA_by_group`, `sPLSDA_by_group`, `plot_cross_model_projection`, `darken_hex`; the component rule `spca_component_tests`, `spca_leading_run`, `.spca_resolve_ncomp`, `spca_null_cor`; diagnostics `spca_reproducibility_table`, `spca_reproducibility_summary` and the three `plot_spca_component_repro*` builders | imputation only |
| 7 | `binary_metrics`, `assign_folds_by_group`, `assign_folds_stratified_by_group`, `kfold_splsda`, `loocv`, `loocv_multiclass` | imputation (`binary_metrics`, `kfold_splsda`, `assign_folds_stratified_by_group`) + dose response (`assign_folds_by_group`) |
| 8 | `bootstrap_rps_skill` | dose response |
| 9 | `plot_or_latent_diagram` | dose response |
| 10 | `escape_latex`, `latex_sci`, `latex_round`, `df_to_latex`, `write_latex_table` | delta figs + `create_summary_table.R` |

> **What "sparse" means here.** `mixOmics` applies its lasso soft-threshold only
> when `keepX` is supplied; omitting it retains every variable, so an "sPCA"
> without `keepX` is just ordinary PCA. Because that failure is silent, sparsity
> is never left to a default.
>
> **sPCA:** `sPCA_by_group()` cannot tune at all — it *requires* a tuning table
> and takes `keepX` from it. A non-sparse fit only happens for a model that
> literally could not be cross-validated (`status = "skipped_small_n"`, n < 9),
> and that is recorded per model in `spca_tuning_compiled.csv`.
>
> **sPLS-DA:** `sPLSDA_by_group(tune_splsda = )` defaults to `TRUE`, but the
> pipeline overrides it with the script-level `tune_splsda_models` (default
> `FALSE`), because that flag also switches on tuning inside `fit_group_model()`,
> which runs a few hundred times across the cross-group matrix.
>
> Read `status` in the sPCA tuning table, or `splsda_tune_status` on any sPLS-DA
> result, to see which path a model took.
>
> **`tune.spca()` cannot choose a component count.** It returns only
> `choice.keepX` and `cor.comp` — there is no `choice.ncomp`, unlike
> `tune.splsda()`. So `tune_spca_model()` searches components 1..K_max and
> records each one's reproducibility, and `spca_spec()` applies the
> leading-contiguous-run rule at fit time.
>
> **K_max is capped twice.** First by the `sPCA_var_goal` cumulative-variance
> rule, then by cross-validation feasibility: `tune.spca()` fits each fold on
> `n × (folds−1)/folds` rows, and no PCA can extract more components than its
> input has rows. Measured on BALB/cJ (n = 11, 3 folds, 7 rows per training
> fold), `ncomp = 7` succeeds and `ncomp = 8` errors — while the variance rule
> asks for 8. Both `k_max_var` and `k_cv_max` are recorded, so a capped model is
> never mistaken for one whose reproducibility simply ran out.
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
> **SUPERSEDED from here on.** The three paragraphs below describe the pipeline as it
> was *before* the tuning passes existed, when no `keepX` was supplied. Both fits now
> take a cross-validated `keepX` from their tuning table (see `keepX_fitted` in
> `sPLSDA_final_model_parameters.csv`, which is well below `n_feat` for all 11 models),
> so the loadings genuinely are sparse and the loading panels select on `!= 0` rather
> than on a magnitude cutoff. The measurement below is retained because its point about
> magnitudes not being comparable between sparse and non-sparse fits still holds.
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
| `strain_delta.colors` | `RColorBrewer::brewer.pal(8, "Dark2")` + `#9E9E9E` + `#545454` | The 8 strains — Dark2 alone now covers all 8, so both appended greys are unused since SWR/J was dropped from the model set (they were a 9th/10th spare) |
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

`print_fixed_panel_size_grid(plots, filename, panel_width, panel_height, ncol = 4)`
generalises that to two dimensions, for the cross-model projection grids. `panel_width` is a
single scalar shared by every panel — necessarily, since `gtable::rbind()` reconciles column
widths across every row it stacks (one shared width per column position for the whole table),
so a column that ever holds a wider panel stretches that same column in every other row.
`panel_height`, by contrast, may be a vector, one value per plot: `rbind()` has no such
cross-row coupling for height, each row keeps its own. Plots sharing a *row* still get one
height (`gtable::cbind()` reconciles row heights the same way `rbind()` reconciles column
widths), so `panel_height` is padded to a full row per **contiguous run** of equal height, not
just once at the end — callers must pre-sort `plots` so same-height panels are contiguous
(the cross-model projection grid sorts 2-D panels before 1-D so the shorter 1-D strips land in
short rows of their own). Both `cbind` and `rbind` use `size = "max"` rather than `"first"`,
because a grid mixes panels with different axis furniture (class-name break labels on a 1-D
panel, numeric labels on a 2-D one) and `"first"` would clip whichever is wider/taller than the
reference panel; and each contiguous run is padded with an empty `gtable` so `cbind` stays
conformable when its panel count is not a multiple of `ncol`.

> **Trap.** `print_fixed_panel_size()` accepts a faceted or patchwork plot and **fails
> silently**: facet panels are named `panel-1-1`, `panel-2-1`, … so `g$layout$name == "panel"`
> matches nothing, the size assignments write into `integer(0)`, and the PDF comes out at
> whatever size the grob happened to be — no error, no warning. `print_fixed_panel_size_grid()`
> asserts `nrow(panel_idx) == 1L` on each input for exactly this reason. `OW_strain_delta_figs.R`
> sidesteps it by exporting its faceted survey figures through a raw `pdf()` call.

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

**`sPCA_by_group()`** and **`sPLSDA_by_group()`** are the workhorses behind every scatter
plot in the paper. They are two independent models over the same feature block — the
sPLS-DA is fitted on the z-scored features directly, **not** on sPCA scores — so each can
be tuned, refitted or restyled without disturbing the other.

**Shared** — `prep_model_matrix()` drops zero-variance features, then z-scores each
remaining feature with `scale()`. (mixOmics is then called with its own `center`/`scale`
defaults still `TRUE`, which is a no-op on already-standardised data.) It also resolves the
metadata columns carried into the score tables, and the feature count the `keepX` grids
are clipped to.

**`tune_spca_model(df, model_name, ...)`** is the expensive half:

1. **K_max** — a *standard* `prcomp()` cumulative-variance curve gives the smallest rank
   reaching `var_threshold` (default `0.90`), capped at `min(n_obs, n_features) - 1` and
   again by cross-validation feasibility (see the "sparse" note above).
2. **Search** — `mixOmics::tune.spca(ncomp = K_max, ...)`, wrapped in a retry that steps
   K_max down if mixOmics cannot fit the requested rank, so a long pass degrades rather
   than aborting.
3. **Record** — per component, the selected `keepX`, its cross-validated reproducibility
   (`cor_mean`/`cor_sd`), and whether that `keepX` came from mixOmics' parsimony rule or a
   fallback to the curve's peak. It applies **no** threshold and chooses **no** component
   count.

   It deliberately takes no `contrast_col` or `other_metadata`: `prep_model_matrix()`
   derives the feature matrix from `first_pheno_col` alone, so `df` plus `first_pheno_col`
   reproduce exactly the matrix the fitter will later use. That is the invariant binding
   the two stages together.

**`spca_spec()`** then cuts the saved table and **`sPCA_by_group()`** fits it. The rule is a
per-model significance test, in three primitives that everything else consumes:

- **`spca_component_tests(rows, alpha)`** — the test, in one place. A one-sided, one-sample
  **Student's t-test** (one sample against a fixed constant, so not Welch). The sample is the
  `nrepeat` = 5 repeat-level mean reproducibilities; the reference constant is `null_cor`
  from `spca_null_cor()`; H₀ `mean = null_cor` against H₁ `mean > null_cor`, one-sided because
  a component *below* its chance floor is not evidence of anything.
  `t = (cor_mean − null_cor) / (cor_sd / √nrepeat)` on `nrepeat − 1 = 4` df,
  `p = pt(t, 4, lower.tail = FALSE)`, significant iff `p < alpha`.
- **`spca_leading_run()`** — the prefix rule: the length of the leading run of significant
  components. The first non-significant component and every component after it is dropped,
  even if a later one would have passed. That is mechanical, not stylistic — component *k* is
  scored on a test matrix deflated by components 1…k−1, so a value following a
  non-reproducible component is not a measurement of anything.
- **`.spca_resolve_ncomp()`** — the `min_ncomp = 2` floor (every model draws a PC1×PC2
  scatter) and the `skipped_small_n` short-circuit.

`spca_spec()` *returns* its `tests` frame, and `spca_reproducibility_table()` calls the same
primitives, so the fits, the provenance log and the figures cannot disagree — the driver
asserts they don't.

> **What the p-value is not.** The 5 repeats are re-partitions of the *same* animals at the
> same fold count, so `cor_sd` measures sensitivity to fold assignment, not sampling
> variability of the phenotype. The repeats are positively correlated, the denominator is
> therefore understated, and the test is **anti-conservative** relative to a population
> claim. Read a significant component as "reproducible across re-partitions of these mice",
> never "would replicate in new mice". A 40,000-draw Monte Carlo null validated the
> *location* of `null_cor` to three decimals on all 13 tuned models and reproduced the
> retained count for 12 of 13 — but it sampled *independent* per-fold `|r|`, which is exactly
> the assumption that fails in the denominator. The floor is validated; the SE's calibration
> is not.
>
> **Multiple testing is documented, not corrected.** The rule stops at the first failure, so
> a false positive buys `α/(1−α) ≈ 0.11` expected extra components — one model in nine gains
> one. Only `k+1` of up to 33 tests is consumed and *which* ones depends on the outcomes, so
> this is a sequential stopping rule, not a multiple-comparison family. A Bonferroni over 33
> would also be wrong on its own terms: the tests are strongly dependent (deflation, shared
> repeats) and it would drive α to 0.003.

> **`cor_mean` does not start at zero, and its floor differs per model.** It is
> `abs(cor(cross-validated component, full-data component))`, and the `abs()` puts the value
> under *no* reproducibility at `E|r| = 2/((m−2)·B(½,(m−2)/2))` for a test fold of `m` rows —
> 0.64 at m = 3, 0.42 at m = 5, 0.14 at m = 32. `spca_null_cor(n_obs, folds)` computes it from
> the model's **exact** fold sizes: mixOmics splits with
> `split(sample(seq_len(n)), seq_len(folds))`, so fold *i* holds `seq(i, n, by = folds)` and
> the sizes are unequal integers. Interpolating a fractional `n/folds` is materially wrong —
> E|r| is steeply convex near m = 3, and DBA/2J gives 0.609 from its real 4/3/3/3/3 split
> versus 0.64 evaluated at m = 3.2.
>
> Fold sizes on this project run from 3 to 32, so **any single flat threshold is a different
> stringency for every model** — which is why there isn't one. Under the retired
> `spca_tune_cor_min = 0.50` the threshold sat *inside* the noise floor for DBA/2J (0.61),
> NOD/ShiLtJ (0.59), BALB/cJ (0.55) and CAST/EiJ (0.53), and the counts came out inverted:
> **DBA/2J retained 11 components from 16 mice while all_mice retained 5 from 160.** Testing
> each component against its own model's floor inverts exactly that; the before/after table is
> in the driver's §4 notes above.

**`spca_reproducibility_table()`** is pure assembly around those primitives: it adds
`null_cor`, `t_stat`, `p_value`, `cor_sig_min` (the `cor_mean` a component would have needed
at its own `cor_sd` to be significant — what the figures draw), `cor_ci_lo`, `significant`,
`k_significant` and `k_retained`. `spca_reproducibility_summary()` collapses it to one row per
model — held in memory, not written, because `spca_param_row()` persists the same facts from
the *fit* side and keeping the two derivations separate is what makes the driver's assertion
meaningful.

Two column subtleties worth knowing. **`retained` means *fitted*, not *significant***: it is
`component <= k_retained`, and `k_retained` is the resolved count after the floor and the
short-circuit — so the two can disagree in both directions, and the figures mark both
(`significant & !retained` is 41 of 241 here; `retained & !significant` is 0 at α = 0.10 and
appears at 0.05). And **`significant` is logical `NA`, never `FALSE`, where the test is
undefined** — `FALSE` asserts "tested and failed", `NA` says "not testable", which is the
`skipped_small_n` case. Note `cor_sd` collapses to ~1e-6 on component 1, which rules out any
`cor_mean / cor_sd` standardisation.

Three figure builders consume that table, all from one call so they cannot disagree:
`plot_spca_component_repro()` (one model, single panel — chance band, per-component
significance dashes, a cut line labelled `k = <retained> / <searched>`, filled/open points for
the prefix rule, an × on significant components the prefix rule excluded anyway, and a red
ring on any component fitted *despite* not being significant),
`plot_spca_component_repro_facet()` and `plot_spca_component_repro_overlay()`. The overlay
carries no reference level at all — there is no flat line to draw, and 14 chance floors on one
panel is unreadable; its caption says the curves are not comparable across models.

> **Trap.** `plot_spca_component_repro_facet()` returns a *faceted* plot and must never be
> passed to `print_fixed_panel_size()` — see the trap note in §3. Export it with a raw `pdf()`
> call, or build the same grid from `plot_spca_component_repro()` panels and
> `print_fixed_panel_size_grid()`, which asserts single-panel input.

Back to fitting:

1. **sPCA** — `mixOmics::spca(ncomp = <from the table>, keepX = <from the table>, max.iter = 1000)`.
2. **Figures** — a PC1×PC2 scatter (point size 2, legend suppressed unless
   `include_legend = TRUE`) and a variance-explained bar plot. Loadings are returned as a
   matrix (`df_spca_feature_loadings`); there is no PC loadings bar plot.

`sPLSDA_by_group()` then:

1. **sPLS-DA** — `mixOmics::splsda()` against `contrast_col`, at the `ncomp` and `keepX`
   read from the tuning table.
2. **Figures** — a comp1×comp2 scatter, plus one horizontal loading panel per component
   cross-validation selected (`splsda_choice_ncomp`, *not* the `min_ncomp`-floored
   `splsda_ncomp`), returned as the named list `figs_splsda_loadings`. Each panel shows
   the features the sparse fit kept on that component (`loading != 0`, exact — mixOmics
   soft-thresholds to true zeros), sorted by signed loading and filled from
   `withdrawal_colors` by **which class has the higher group mean for that feature** —
   `mixOmics::plotLoadings(contrib = "max")`'s rule, computed here from `prep$X_raw`.
   Do not fill by `sign(loading)`: a component's orientation is arbitrary and differs
   between components (withdrawal is on the positive side of comp1 but the negative
   side of comp2 and comp3 in the all-mouse fit), so sign-based fill mislabelled 28 of
   that model's 48 selected features. Bar length and fill can legitimately disagree.
   The matching export heights are returned alongside in
   `splsda_loading_panel_heights`, bar-count driven and capped at 10 in so a
   261-feature component does not size a 57-inch page. A non-sparse fit has no zeros to
   select on and falls back to the old `abs(loading) > 0.05` display filter. With
   `splsda_ncomp = 1` the scatter degrades gracefully to a jitter plot on LD1.
3. **Loadings tables** — `df_splsda_loadings` is the full fitted matrix (kept whole so
   `splsda_param_row()` can cross-check `n_nonzero_loadings` against `keepX_fitted`
   element-for-element); `df_splsda_loadings_selected` is that matrix trimmed to the
   cross-validated components, and is what gets written to CSV.

`contrast_col` is required by `sPLSDA_by_group()` (it is the response) but optional on
`sPCA_by_group()`, where it is carried into `df_spca_scores` as metadata only — the sPCA
fit itself is unsupervised and ignores it.

Colour and shape are fully parameterised (`spca_color_var`, `sPLSDA_shape_var`, …). A
shared `apply_color_scale()` detects whether the mapped column is numeric and switches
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

**`plot_cross_model_projection(model_scores, test_scores, centroids, ncomp = 2L, ...)`**
renders one model's latent space with another group placed in it: model group as
translucent triangles behind (`alpha = 0.25`, shape 17), test group as solid circles in
front (shape 19, matching the standard scatters exactly), and the classifying centroids as
X marks (shape 4, `size = 4`, `stroke = 1.4`) in a darker shade of the same class color
(`centroid_darken`, default 0.35 — see `darken_hex()` below).

`ncomp` picks the geometry and should be the count the cell was *scored* at, capped at 2.
At 2 it is the comp1 × comp2 scatter; at 1 it is a horizontal strip with comp 1 on x and
class on y — comp 1 stays on x in both so the two can share an axis in a grid. In the 1-D
branch the class jitter is written into a `.y` column **before** any layer is added, and the
label layer subsets that frame. This is not incidental: `position_jitter` draws its offsets
per layer as a function of row count, so a label layer over the flagged *subset* would land
where no point sits, even with a fixed `seed`.

Points are labelled when `outlier_col` (default `.flag`) is a logical column on the score
frame; the caller decides what is extreme, which is what keeps the rule a render-time
decision this function has no opinion on (`OW_imputation_sPCA_LDA.R`'s
`build_projection_panel()` sets it only on `test_scores` — see §6 above).

**`darken_hex(hex, amount = 0.35)`** reduces each color's HSV "value" (brightness) by a
fixed fraction, hue and saturation untouched, so a darkened color reads as a deeper shade of
the same hue rather than an unrelated color. `grDevices::col2rgb()` / `rgb2hsv()` / `hsv()`
only — no new dependency. Used exactly once: to derive the centroid color from the class
color it marks, rather than pick a second, disconnected palette. Passed to `geom_point()` as
a plain (non-`aes`) per-row vector rather than through a second `scale_colour_*`, since
ggplot2 permits only one scale per aesthetic and the model/test layers already claim
"colour" for the discrete class scale — a plain parameter bypasses the scale system
entirely instead of competing with it.

#### §7 — Cross-validation

There are **two** fold assigners, deliberately not merged. The stratified one is used by
`kfold_splsda()` (the diagonal) and by `fit_pair_model_kfold()` (group-4 cells);
`run_or_pipeline()` in the dose-response script is now the plain one's only caller.

- **`binary_metrics(predicted, actual, reference_group, levels = NULL, beta = 1)`** — the
  single definition of accuracy / specificity / recall / precision / F-beta / BER in this
  project. Indexes the confusion matrix **by name**, never position, so a
  `reference_group` that is not the first factor level cannot silently invert every
  metric; returns `NA` rather than `NaN` for a rate whose denominator is zero. Called by
  both `kfold_splsda()` (pooled and per-fold) and `cell_metrics()`, which is what makes
  the diagonal and off-diagonal of the cross-group matrix comparable by construction.
- **`assign_folds_by_group(group_vec, k_folds = 10, seed = 127)`** — the original primitive.
  (The function's own default seed is 127; `run_or_pipeline()` always passes its own `seed`
  argument, default 42, so 127 is never exercised in practice.)
  Shuffles the *unique* group ids and deals them round-robin into folds, then maps each
  observation to its group's fold, so a mouse's baseline and withdrawal rows can never
  straddle train and test. `k` is capped at the number of unique groups. Now used only by
  `run_or_pipeline()`.
- **`assign_folds_stratified_by_group(group_vec, class_vec, k_folds = 10, seed = 42, max_attempts = 100)`**
  — subject-grouped *and* class-stratified, with `k` capped at the number of subjects
  carrying the rarest class rather than the total subject count. Used only by
  `kfold_splsda()`. **Why it exists:** only 34 of 115 mice
  contribute both a baseline and a withdrawal observation, and 3 strains (AKR/J,
  BALB/cJ, C57BL/6J) have none, so once `k` is capped at the smallest treatment group (as low as 3) the
  plain assigner can put every minority-class mouse in one fold and leave that fold's
  *training* set single-class — unfittable. For a strain with a small, lopsided
  Naive/withdrawal split (e.g. 3 Naive-only, 5 withdrawal-only mice, `k = 3`), that
  happens with probability `2/choose(8,3)` ≈ 3.6%, which under a fixed seed is a coin
  already flipped.
  Subjects are grouped into strata by the *set* of classes they contribute (Naive-only,
  withdrawal-only, both), strata are visited in sorted-label order, and each stratum's
  shuffled subjects are dealt onto a cursor **shared across strata** — dealing each
  stratum from fold 1 independently would leave high-numbered folds empty. Because the
  cursor fixes how many subjects each stratum sends to each fold, per-fold class
  composition is seed-independent; verified across all 12 models × seeds 1–200, every
  fold has both classes in train *and* test, so `max_attempts` never fires. Returns
  `fold_ids`, `k`, `n_groups_smallest_class`, `n_groups` and a per-fold `fold_table`.
- **`kfold_splsda(splsda_fit, reference_group, group = NULL, k_folds = 10, seed = 42, ncomp = NULL, beta = 1)`**
  — leakage-controlled k-fold CV for two-group sPLS-DA. `mixOmics::perf()` accepts only an
  integer fold count and cannot take custom folds, so the refit/predict loop is written
  out manually. Three things each fold inherits, and one it pointedly does not:
  - **`keepX`** from `model$keepX`, so a sparse model is not cross-validated by dense
    refits. A non-sparse model stores `rep(ncol(X), ncomp)`, making this a no-op.
  - **`ncomp`** defaults to `splsda_choice_ncomp` — what CV *chose* — not `splsda_ncomp`,
    which `splsda_spec()` floors at 2 so the comp1 × comp2 scatter can be drawn. Those
    differ for 9 of the eleven models, and scoring at the floored count would report a
    component the tuning rejected. Pass `ncomp` explicitly to override.
  - **Scaling is *not* inherited.** `model$X` is z-scored on the full data, so refitting
    from it lets every fold's centering see its own held-out mice. Each fold re-derives
    center/SD from its training rows instead, as `run_or_pipeline()` does. This is why the
    first argument is the whole `sPLSDA_by_group()` result (it needs `X_raw`), not
    `$model_sPLSDA`; a bare model object is rejected with a message saying so.

  Features constant *within* a training fold get `sd = 1`, so they centre to all-zero and
  earn a near-zero loading. mixOmics tolerates this but emits `the standard deviation is
  zero` from `cor()` — benign, and expected on the smaller strain models.

  Returns `performance_summary` (pooled accuracy / specificity / recall / precision /
  F-beta **first and unrenamed**, then `ber`, the across-fold accuracy/BER mean ± SD, and
  provenance: `k_folds_used`, `k_folds_requested`, `n_obs`, `n_groups`,
  `n_groups_smallest_class`, `ncomp_scored`, `ncomp_fitted`, `keepX_scored`,
  `tune_status`, `seed`), plus `fig_conf_matrix`, `fold_metrics` and `fold_assignment`.
  Read the fold spread against the fold sizes: at `k = 3` a fold holds 2–3 observations,
  so per-fold accuracy takes only a few discrete values.
- **`loocv()` / `loocv_multiclass()`** — leave-one-out equivalents built on
  `mixOmics::perf(validation = "loo")`, for 2-group and 3+-group models respectively.
  `loocv_multiclass()` adds per-class one-vs-rest metrics plus macro-averaged overall
  metrics and balanced error rate. **Neither is called by any current script** — both were
  superseded by `kfold_splsda()` and by the CV written inline in `run_or_pipeline()`. They
  remain as reference implementations.

#### §8 — Statistical utilities

`bootstrap_rps_skill(rps_obs, null_rps_obs, B = 10000, seed = 127, conf_level = 0.95)`
returns a percentile confidence interval for the RPS skill score. The function's own default
seed is `127`; `run_or_pipeline()` always calls it with `seed = seed`, which defaults to `42`
there, so `127` is never actually used in this pipeline. The resampling is
**paired**: one index set is drawn per replicate and applied to *both* the model and null
RPS vectors, so the interval reflects variability in the skill *difference* rather than in
each vector independently. Returns the point estimate, both CI bounds, the confidence level,
and the full `boot_skills` vector — which is what lets `run_or_pipeline()` compute the
skewness and stability diagnostics described above.

#### §9 — Visualization utilities

`plot_or_latent_diagram(res, n_pts = 400, x_pad = 1.5, bw = 1)` draws the CLM's latent
axis: one density curve per dose group, dashed vertical lines at the estimated thresholds,
and a rug of individual eta' values.

The curves are **kernel density estimates of the observed eta' values** —
`density(eta_grp, bw = 1, from = min(eta') - x_pad, to = max(eta') + x_pad, n = n_pts)`,
one per dose group, taken from the same vector the rug draws. Every group is evaluated on
that one shared grid, not on `density()`'s default `min(x) - 3*bw` window, so each curve
spans the whole panel and matches the `x_lims` the composite's score strip uses. Each
curve integrates to 1 **over the real line, not over the visible window**, so the areas
you can see are close to but not exactly equal.

Peak height is therefore informative — a taller curve means a more concentrated group —
where before every curve peaked at exactly 0.25 by construction. That is also why the
y-axis top now varies between models.

**The bandwidth is fixed at 1, not data-driven, and this is load-bearing.** The smallest
dose groups are tiny and tightly clustered, which breaks Silverman's rule: DBA2J
`10-50_1/day` (n = 4, SD 0.17) gets `bw.nrd0 = 0.054` and a peak of **3.50**, fourteen
times the y range of the other two curves in its own panel — and at that width the curve
is drawn narrower than its own 0.9 stroke, so it renders as a bare vertical line. Sharing
one bandwidth averaged across groups fails the same way (BALBcJ would get 0.168 and *all
three* curves become needles), and pooling every observation fails in the other direction
(the pooled IQR straddles the ~30-unit between-group separation, giving `bw ≈ 3.2` and
three indistinguishable humps). A fixed `bw = 1` keeps every peak in the 0.12-0.40 band
across all five models, so only the curve's *shape* is data-driven. It also sidesteps
`bw.nrd0()`'s silent fallback chain, which returns a bandwidth proportional to the group's
*location* for a zero-variance group, and its hard error on n < 2.

Note the consequence for the small strain models: the KDE's width is `sqrt(var + bw^2)`,
so for a group with SD well below 1 the kernel dominates and the curve is a single bump
whose position and scale are right but whose shape is the kernel's, not the data's. The
rug stays the only per-observation record in those panels. `bw = 1` mirrors the `scale = 1`
of the logistic curves this replaced but is not width-matched to them — a logistic with
`scale = 1` has SD `pi/sqrt(3) = 1.81`, so the new curves are narrower and taller. Passing
`bw = pi/sqrt(3)` would restore the old width exactly.

`build_acute_latent()` and `build_nal_latent()` in `OW_dose_response.R` duplicate this
bandwidth for their 4-group variants; change all three together.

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
