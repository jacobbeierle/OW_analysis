# OW_imputation_sPCA_LDA.R
# Main imputation and dimensionality-reduction pipeline for the opioid withdrawal paper
#
# Workflow:
#   1. Setup          — libraries, working directory, analysis parameters
#   2. Data import    — raw Nextflow output; filter to study observations
#   3. Mouse summary  — counts by strain/sex/condition
#   4. Imputation     — NA filtering, median imputation, complete-and-impute,
#                       delta computation (all mice + strain-specific)
#   5. Models         — sPCA / sPLS-DA for all mice, by strain, by activity group,
#                       and a cross-group model-performance matrix


# =============================================================================
# Setup: Libraries, working directory, parameters
# =============================================================================

library(tidyverse)
library(grid)
library(janitor)
library(mixOmics)
library(RColorBrewer)
library(ComplexHeatmap)
library(circlize)

setwd("C:/Users/beierj/OneDrive - The Jackson Laboratory/Desktop/OW_preprint_analysis")

source("src/utils.R")

# Tuning sPCA keepX and ncomp is computationally expensive. If this has been conducted
# and logged before, it does not need to be re-run. 
run_spca_tuning <- F

# Same two-stage split as the sPCA half, and for the same reason: omitting keepX
# silently gives an ordinary, non-sparse PLS-DA. Tuning is a separate up-front
# pass whose results are persisted to CSV and read back
run_splsda_tuning <- F

# The cross-group matrix tunes EVERY cell: 282 tune.splsda() runs (92 group-2 +
# 20 group-3 + 150 group-4 fold tunes + 20 group-4 reference-fit tunes), measured
# at 55 minutes. Gated for the same reason the tuning passes are -- the heatmap
# and projection sections both read their CSVs from disk, so figures re-render
# without rebuilding the matrix.
run_cross_model_validation <- F


# --- sPCA sparsity: ncomp and keepX ---------------------------------------------

# Minimum cumulative variance explained required before stopping sPCA component selection.
# Used as max ncomp for sPCA tuning
sPCA_var_goal <- .775

# Significance level for the sPCA component-selection rule. Changing it does NOT
# require re-tuning.
#
# A component is retained iff its cross-validated reproducibility is
# STATISTICALLY GREATER than that model's own chance floor -- a one-sided
# one-sample t-test of the nrepeat repeat means against spca_null_cor(), on
# nrepeat - 1 df. The first non-significant component and every component after
# it is dropped; minimum 2 components (the PC1/PC2 scatter needs two).
#
# There is deliberately no flat reproducibility threshold. cor_mean is
# abs(cor(...)), so its value under NO reproducibility is not 0 but E|r|, which
# depends on test-fold size: 0.14 for all_mice (n = 160) up to 0.61 for DBA/2J
# (n = 16). One number is therefore a different stringency for every model -- at
# 0.50 it sat BELOW the noise floor for four of the nine strains, and DBA/2J kept
# 11 of 11 components from 16 mice while all_mice kept 5 of 33 from 160.
#
# 0.10 matches the alpha mixOmics itself uses in t.test.process for its keepX
# selection, so both selection steps in this pipeline share one convention.
spca_tune_alpha <- 0.10

spca_tune_nrepeat    <- 5L      # mixOmics requires >= 3
spca_tune_folds      <- 5L      # auto-capped at floor(n/3); needs n >= 9 to tune
spca_tune_seed       <- 127L
spca_tune_test_keepX <- NULL    # NULL -> derive the grid from spca_tune_keepX_prop
# keepX search grid, as proportions of each model's own feature count rather than
# absolute counts, so the same sparsity is searched whether a model has 544
# features or 962. The top entry stays below 1 on purpose: keepX = n_feat is the
# non-sparse endpoint, and it is the candidate that makes tune.spca() die with
# "error code 1 from Lapack routine 'dgesdd'" -- see keepX_grid_from_prop().
spca_tune_keepX_prop <- c(0.025, 0.05, 0.1, 0.2, 0.4, 0.6, 0.8)

# Directory for the tuning diagnostics (curve PDF, chosen keepX, full tuning table).
spca_tune_dir   <- "results/preprint_figures/sPCA_plots/spca_tuning/"
splsda_tune_dir <- "results/preprint_figures/sPLS-DA_plots/splsda_tuning/"

# Compiled sPCA tuning table: written by §5, read by §6. This is the handoff that
# lets figure work run without re-tuning.
spca_tuning_csv <- paste0(spca_tune_dir, "spca_tuning_compiled.csv")
spca_curves_csv <- paste0(spca_tune_dir, "spca_tuning_curves.csv")

# Every model that gets its own sPCA tuning row.
spca_model_names <- c("all_mice_baseline", "all_mice",
                      "129S1SvImJ", "AJ", "AKRJ", "BALBcJ", "C57BL6J",
                      "CASTEiJ", "DBA2J", "NODShiLtJ",
                      "deltas", "high_activity", "low_activity")



# --- sPLS-DA sparsity: ncomp and keepX -----------------------------------------
# Components searched per model, before the mixOmics caps (ncol(X) - 1 and the
# CV fold-rank cap). 
splsda_tune_K_max <- 5L

# Component floor applied to mixOmics' choice.
splsda_min_ncomp <- 2L

splsda_tune_nrepeat    <- 5L      # mixOmics needs >= 3 to return a component count
splsda_tune_folds      <- 5L      # auto-capped at the smallest class size
splsda_tune_seed       <- 127L
splsda_tune_dist       <- "centroids.dist"   # must match kfold_splsda()/predict_into()
splsda_tune_measure    <- "BER"
# keepX search grid, stated explicitly rather than left to the function default so it
# cannot silently drift away from the tuning table it produced. Proportions of each
# model's own feature count, not absolute counts, so the same sparsity is searched
# whether a model has 549 features or 962. The bottom entry is a scientific floor, not
# a search boundary: error falls monotonically as features are removed on this data, so
# a lower floor just runs to the grid's edge (a floor of 1 selected keepX = 1 on several
# models, making all_mice a two-feature model). At 0.025 the floor lands at 14-24 across
# these models. The top entry stays below 1: keepX = n_feat is the non-sparse endpoint,
# and it is the numerically fragile one -- see keepX_grid_from_prop().
splsda_tune_test_keepX <- NULL   # NULL -> derive the grid from splsda_tune_keepX_prop
splsda_tune_keepX_prop <- c(0.025, 0.05, 0.1, 0.2, 0.4, 0.6, 0.8)


# --- Cross-model validation ---------------------------------------------------
# The same handoff for the sPLS-DA half (§7 -> §8).
splsda_tuning_csv <- paste0(splsda_tune_dir, "splsda_tuning_compiled.csv")
splsda_curves_csv <- paste0(splsda_tune_dir, "splsda_tuning_curves.csv")
splsda_values_csv <- paste0(splsda_tune_dir, "splsda_tuning_ncomp_values.csv")


# Every model that gets its own sPLS-DA tuning
splsda_model_names <- c("all_mice",
                        "129S1SvImJ", "AJ", "AKRJ", "BALBcJ", "C57BL6J",
                        "CASTEiJ", "DBA2J", "NODShiLtJ",
                        "high_activity", "low_activity")

# --- Figure and misc variables -----------------------------------------
# Fixed panel dimensions (inches) for exported PDFs.
sPCA.width <- 2
sPCA.height <- 2

sPLSDA.width <- 2
sPLSDA.height <- 2

# Factor level order used when re-labelling confusion-matrix axes.
dose_order <- c("Naive", "10-50_1/day")

set.seed(42)


# =============================================================================
# Data Import and Filtering
# =============================================================================

# Import raw Nextflow behavioral output and standardise column names.
data.nextflow.raw <- read.csv("OW_final_nextflow_dataset.csv") %>%
  clean_names()

# Label baseline sessions as "Naive" (identified by filename keyword).
data.nextflow.raw$tx[grep("aseline", data.nextflow.raw$network_filename)] <- "Naive"

# Retain only Naive and low-chronic-dose mice; drop C3H/HeJ, SWR/J, and unused columns.
data.nextflow.raw <- data.nextflow.raw %>%
  filter(tx == "Naive" | tx == "10-50_1/day") %>%
  filter( (inter_inj == 30 & tx == "Naive") | inter_inj == 120 ) %>%
  filter(strain != "C3H/HeJ") %>%
  filter(strain != "SWR/J") %>%
  dplyr::select(!x0:x149) %>%
  dplyr::select(!c(ll, inter_inj, file_name, pen_id, cohort))


# =============================================================================
# Mouse-Count Summary
# =============================================================================

# Summary of mice by strain and observation type (Naive only / Both / Withdrawal only).
# Does not break groups down by sex.
strain_category_summary <- data.nextflow.raw %>%
  dplyr::select(mouse_id, strain, tx) %>%
  distinct() %>%
  group_by(mouse_id, strain) %>%
  summarise(
    has_naive = any(tx == "Naive"),
    has_withdrawal = any(tx == "10-50_1/day"),
    .groups = 'drop'
  ) %>%
  mutate(
    category = case_when(
      has_naive & has_withdrawal ~ "Both",
      has_naive & !has_withdrawal ~ "Naive only",
      !has_naive & has_withdrawal ~ "Withdrawal only",
      TRUE ~ "Other"
    )
  ) %>%
  group_by(strain, category) %>%
  summarise(n_mice = n(), .groups = 'drop') %>%
  pivot_wider(names_from = category,
              values_from = n_mice,
              values_fill = 0) %>%
  dplyr::select(strain, `Naive only`, Both, `Withdrawal only`, everything()) %>%
  arrange(strain) %>%
  mutate(Total = rowSums(dplyr::select(., -strain))) %>%
  bind_rows(
    summarise(., across(where(is.numeric), sum),
              strain = "Total")
  )

# Same summary broken down by sex.
strain_sex_category_summary <- data.nextflow.raw %>%
  dplyr::select(mouse_id, strain, tx, sex) %>%
  distinct() %>%
  group_by(mouse_id, strain, sex) %>%
  summarise(
    has_naive = any(tx == "Naive"),
    has_withdrawal = any(tx == "10-50_1/day"),
    .groups = 'drop'
  ) %>%
  mutate(
    category = case_when(
      has_naive & has_withdrawal ~ "Both",
      has_naive & !has_withdrawal ~ "Naive only",
      !has_naive & has_withdrawal ~ "Withdrawal only",
      TRUE ~ "Other"
    )
  ) %>%
  group_by(strain, category, sex) %>%
  summarise(n_mice = n(), .groups = 'drop') %>%
  pivot_wider(names_from = category,
              values_from = n_mice,
              values_fill = 0) %>%
  dplyr::select(strain, `Naive only`, Both, `Withdrawal only`, everything()) %>%
  arrange(strain) %>%
  mutate(Total = rowSums(dplyr::select(., -c(strain, sex)))) %>%
  bind_rows(
    summarise(., across(where(is.numeric), sum),
              strain = "Total")
  ) |>
  relocate(strain, sex)

write_csv(strain_category_summary, "results/preprint_figures/treatment_summary.csv")


# =============================================================================
# All Mice: Imputation and Delta Computation
# =============================================================================

# --- NA filtering ---
# Flag features that exceed the missing-data thresholds in any strain, then
# remove them from the full dataset before imputation.
na_summary.all_strains <- make_na_summary(data.nextflow.raw, by_strain = TRUE) %>%
  filter_na_summary(perc_missing = na.max.pct.missing,
                    min_n_not_na = na.min.observations)

data.nextflow.all <- data.nextflow.raw %>%
  dplyr::select(-c(na_summary.all_strains$feature))

# --- Median imputation ---
# Fill remaining NAs with the within-strain, within-treatment median so that
# imputed values respect group-level variation.
data.nextflow.all_imputed <- median_imputation_by_strain_and_tx(data.nextflow.all)
write.csv(data.nextflow.all_imputed, "results/all_mice_imputed.csv", row.names = FALSE)

# --- Complete and impute ---
# Synthesise a missing baseline or withdrawal observation for mice that were
# recorded in only one condition, then re-impute the completed dataset.
data.nextflow.all_completed_imputed <- complete_and_impute(data.nextflow.all, "mouse_id", "tx",
                                                           group_cols = c("strain", "tx"),
                                                           value_cols = c(6:ncol(data.nextflow.all) ) )
write.csv(data.nextflow.all_completed_imputed, "results/all_mice_imputed_completed.csv", row.names = FALSE)

# --- Delta computation ---
# Delta = withdrawal value − baseline value, computed per mouse per feature.
# Metadata columns (mouse_id, strain, tx) are carried from the withdrawal rows.
baseline <- data.nextflow.all_completed_imputed %>%
  filter(tx == "Naive") %>%
  arrange(mouse_id)

withdrawal <- data.nextflow.all_completed_imputed %>%
  filter(tx != "Naive") %>%
  arrange(mouse_id)

data.nextflow.all_mouse_imputed_completed_deltas <- cbind(withdrawal[c(1:3)], (withdrawal[-c(1:3)] - baseline[-c(1:3)]))
write.csv(data.nextflow.all_mouse_imputed_completed_deltas, "results/all_mouse_imputed_completed_deltas.csv", row.names = FALSE)
# =============================================================================
# Derived Analysis Frames
# =============================================================================

# Everything that BUILDS a modelling data frame lives here, before any model is
# fitted. Hoisting the per-strain NA re-filter and imputation out of the old
# combined loop is what lets the sPCA and sPLS-DA analyses become separate
# sections: both halves consume these frames, so neither can own them.
#
# Nothing in this section fits or plots.

# --- Baseline-only sessions --------------------------------------------------
data.nextflow.baseline_only <- data.nextflow.all_imputed |> filter(tx == "Naive")

# --- Per-strain frames -------------------------------------------------------
# For each strain the NA filter and imputation are re-run on the strain subset
# independently, so that the feature set and imputed values reflect that strain's
# own missing-data pattern rather than the full cohort's. Each strain therefore
# ends up with a DIFFERENT feature set, which is why a tuning row is only valid
# for the strain it was computed on.
#
# This is the one loop that spans both analyses, and it is data preparation only.
strains <- data.frame(
  strains = unique(data.nextflow.raw$strain)
)

strain_imputed           <- list()
strain_completed_imputed <- list()
clean_strains            <- setNames(gsub("/", "", strains$strains), strains$strains)

for(i in 1:length(unique(strains$strains))){
  strain_name <- strains$strains[i]
  clean_strain <- gsub("/", "", strain_name)

  # Summarize NA count and percent by strain for each column
  na_summary.strain_specific <- data.nextflow.raw %>%
    filter(strain == strain_name) %>%
    make_na_summary() %>%
    filter_na_summary(perc_missing = na.max.pct.missing,
                      min_n_not_na = na.min.observations)

  #Remove features that did not pass NA thresholds for appropriate imputation
  data.nextflow.strain_specific <- data.nextflow.raw %>%
    filter(strain == strain_name) %>%
    dplyr::select(-c(na_summary.strain_specific$feature))

  #Median impute by strain and tx
  strain_imputed[[strain_name]] <- median_imputation_by_strain_and_tx(data.nextflow.strain_specific)
  write.csv(strain_imputed[[strain_name]], paste0("results/", clean_strain, "_imputed.csv"), row.names = FALSE)

  #Complete missing BL data, then median impute by strain and tx
  # (written to disk for reference; no model in this script consumes it)
  strain_completed_imputed[[strain_name]] <- complete_and_impute(data.nextflow.strain_specific, "mouse_id", "tx",
                                                             group_cols = c("tx"),
                                                             value_cols = c(6:ncol(data.nextflow.strain_specific) ) )
  write.csv(strain_completed_imputed[[strain_name]], paste0("results/", clean_strain, "_imputed_completed.csv"), row.names = FALSE)
}

# --- Delta frame with activity labels ----------------------------------------
# Activity group (High / Low) is a pre-defined strain-level label based on
# published locomotor phenotypes, not derived from the observed data.
data.nextflow.all_mouse_imputed_completed_deltas.with_activity <- left_join(data.nextflow.all_mouse_imputed_completed_deltas,
          data.frame(mouse_id = baseline$mouse_id,
                     locomotion = baseline$bin_sum_60_locomotion_distance_cm_threshold/100)) %>%
  mutate(activity = case_when(
    strain == "129S1/SvImJ" ~ "Low",
    strain == "A/J" ~ "Low",
    strain == "AKR/J" ~ "Low",
    strain == "BALB/cJ" ~ "Low",
    strain == "C57BL/6J" ~ "High",
    strain == "CAST/EiJ" ~ "High",
    strain == "DBA/2J" ~ "High",
    strain == "NOD/ShiLtJ" ~ "High"
  )) %>%
  relocate(locomotion, activity)

# --- Activity subgroups ------------------------------------------------------
# Add activity label to the imputed (non-delta) dataset for subgroup modelling.
# NOTE: relocate() puts `activity` first, so these frames use first_pheno_col = 7.
data.nextflow.all_imputed.with_activity <- data.nextflow.all_imputed |>   mutate(activity = case_when(
    strain == "129S1/SvImJ" ~ "Low",
    strain == "A/J" ~ "Low",
    strain == "AKR/J" ~ "Low",
    strain == "BALB/cJ" ~ "Low",
    strain == "C57BL/6J" ~ "High",
    strain == "CAST/EiJ" ~ "High",
    strain == "DBA/2J" ~ "High",
    strain == "NOD/ShiLtJ" ~ "High"
  )) %>%
  relocate(activity)

high_activity_df <- data.nextflow.all_imputed.with_activity |> filter(activity == "High")
low_activity_df  <- data.nextflow.all_imputed.with_activity |> filter(activity == "Low")


# =============================================================================
# sPCA Tuning Pass  (EXPENSIVE -- gated by run_spca_tuning)
# =============================================================================

# Searches keepX for every component up to K_max on each of the 14 models and
# writes the per-component results to spca_tuning_csv. §6 reads that file and
# never tunes.
#
# Budget 1.5-2.5 hours for a cold run. Leave run_spca_tuning <- FALSE once the
# table exists; changing spca_tune_alpha does NOT require re-running this.
#
# The 14 calls are written out explicitly rather than looped ON PURPOSE: to
# re-tune one model, select its call plus the write_spca_tuning() line at the
# bottom and run just that selection. update = TRUE replaces only that model's
# rows and leaves the other 13 alone.

if (isTRUE(run_spca_tuning)) {

  dir.create(spca_tune_dir, recursive = TRUE, showWarnings = FALSE)
  
  tune_all_mice <- tune_spca_model(
    data.nextflow.all_imputed, "all_mice", first_pheno_col = 6,
    obs_id_col = "network_filename", var_threshold = sPCA_var_goal,
    test_keepX = spca_tune_test_keepX, keepX_prop = spca_tune_keepX_prop,
    nrepeat = spca_tune_nrepeat,
    folds = spca_tune_folds, seed = spca_tune_seed)
  
  tune_all_mice_baseline <- tune_spca_model(
    data.nextflow.baseline_only, "all_mice_baseline", first_pheno_col = 6,
    obs_id_col = "network_filename", var_threshold = sPCA_var_goal,
    test_keepX = spca_tune_test_keepX, keepX_prop = spca_tune_keepX_prop,
    nrepeat = spca_tune_nrepeat,
    folds = spca_tune_folds, seed = spca_tune_seed)

  # --- the eight strains, one call each --------------------------------------
  tune_129S1SvImJ <- tune_spca_model(
    strain_imputed[["129S1/SvImJ"]], "129S1SvImJ", first_pheno_col = 6,
    obs_id_col = "network_filename", var_threshold = sPCA_var_goal,
    test_keepX = spca_tune_test_keepX, keepX_prop = spca_tune_keepX_prop,
    nrepeat = spca_tune_nrepeat,
    folds = spca_tune_folds, seed = spca_tune_seed)

  tune_AJ <- tune_spca_model(
    strain_imputed[["A/J"]], "AJ", first_pheno_col = 6,
    obs_id_col = "network_filename", var_threshold = sPCA_var_goal,
    test_keepX = spca_tune_test_keepX, keepX_prop = spca_tune_keepX_prop,
    nrepeat = spca_tune_nrepeat,
    folds = spca_tune_folds, seed = spca_tune_seed)

  tune_AKRJ <- tune_spca_model(
    strain_imputed[["AKR/J"]], "AKRJ", first_pheno_col = 6,
    obs_id_col = "network_filename", var_threshold = sPCA_var_goal,
    test_keepX = spca_tune_test_keepX, keepX_prop = spca_tune_keepX_prop,
    nrepeat = spca_tune_nrepeat,
    folds = spca_tune_folds, seed = spca_tune_seed)

  tune_BALBcJ <- tune_spca_model(
    strain_imputed[["BALB/cJ"]], "BALBcJ", first_pheno_col = 6,
    obs_id_col = "network_filename", var_threshold = sPCA_var_goal,
    test_keepX = spca_tune_test_keepX, keepX_prop = spca_tune_keepX_prop,
    nrepeat = spca_tune_nrepeat,
    folds = spca_tune_folds, seed = spca_tune_seed)

  tune_C57BL6J <- tune_spca_model(
    strain_imputed[["C57BL/6J"]], "C57BL6J", first_pheno_col = 6,
    obs_id_col = "network_filename", var_threshold = sPCA_var_goal,
    test_keepX = spca_tune_test_keepX, keepX_prop = spca_tune_keepX_prop,
    nrepeat = spca_tune_nrepeat,
    folds = spca_tune_folds, seed = spca_tune_seed)

  tune_CASTEiJ <- tune_spca_model(
    strain_imputed[["CAST/EiJ"]], "CASTEiJ", first_pheno_col = 6,
    obs_id_col = "network_filename", var_threshold = sPCA_var_goal,
    test_keepX = spca_tune_test_keepX, keepX_prop = spca_tune_keepX_prop,
    nrepeat = spca_tune_nrepeat,
    folds = spca_tune_folds, seed = spca_tune_seed)

  tune_DBA2J <- tune_spca_model(
    strain_imputed[["DBA/2J"]], "DBA2J", first_pheno_col = 6,
    obs_id_col = "network_filename", var_threshold = sPCA_var_goal,
    test_keepX = spca_tune_test_keepX, keepX_prop = spca_tune_keepX_prop,
    nrepeat = spca_tune_nrepeat,
    folds = spca_tune_folds, seed = spca_tune_seed)

  tune_NODShiLtJ <- tune_spca_model(
    strain_imputed[["NOD/ShiLtJ"]], "NODShiLtJ", first_pheno_col = 6,
    obs_id_col = "network_filename", var_threshold = sPCA_var_goal,
    test_keepX = spca_tune_test_keepX, keepX_prop = spca_tune_keepX_prop,
    nrepeat = spca_tune_nrepeat,
    folds = spca_tune_folds, seed = spca_tune_seed)

  # --- delta and activity models --------------------------------------------
  tune_deltas <- tune_spca_model(
    data.nextflow.all_mouse_imputed_completed_deltas.with_activity, "deltas",
    first_pheno_col = 6, obs_id_col = "mouse_id", var_threshold = sPCA_var_goal,
    test_keepX = spca_tune_test_keepX, keepX_prop = spca_tune_keepX_prop,
    nrepeat = spca_tune_nrepeat,
    folds = spca_tune_folds, seed = spca_tune_seed)

  tune_high_activity <- tune_spca_model(
    high_activity_df, "high_activity", first_pheno_col = 7,
    obs_id_col = "network_filename", var_threshold = sPCA_var_goal,
    test_keepX = spca_tune_test_keepX, keepX_prop = spca_tune_keepX_prop,
    nrepeat = spca_tune_nrepeat,
    folds = spca_tune_folds, seed = spca_tune_seed)

  tune_low_activity <- tune_spca_model(
    low_activity_df, "low_activity", first_pheno_col = 7,
    obs_id_col = "network_filename", var_threshold = sPCA_var_goal,
    test_keepX = spca_tune_test_keepX, keepX_prop = spca_tune_keepX_prop,
    nrepeat = spca_tune_nrepeat,
    folds = spca_tune_folds, seed = spca_tune_seed)

  write_spca_tuning(
    list(tune_all_mice_baseline, tune_all_mice,
         tune_129S1SvImJ, tune_AJ, tune_AKRJ, tune_BALBcJ, tune_C57BL6J,
         tune_CASTEiJ, tune_DBA2J, tune_NODShiLtJ,
         tune_deltas, tune_high_activity, tune_low_activity),
    compiled_path = spca_tuning_csv,
    curves_path   = spca_curves_csv,
    fig_dir       = spca_tune_dir,
    update        = TRUE)
}


# =============================================================================
# sPCA Models and Figures
# =============================================================================

# Cheap: every fit reads its component count and per-component keepX from the
# table written by §5. Re-run this section as often as you like.
#
# Unlike §5, the nine strains ARE looped here -- fitting is cheap and the
# per-strain body is identical apart from the name. The sPLS-DA section keeps
# its own separate loop; no loop spans both analyses.

spca_tuning <- read_spca_tuning(spca_tuning_csv)
stopifnot(all(spca_model_names %in% spca_tuning$model))

# Every sPCA model writes the same four outputs under a <dir><prefix>_* pattern.
# Note the row.names asymmetry: scores are row-anonymous, loadings are named by
# feature.
save_spca_outputs <- function(res, dir, prefix) {
  print_fixed_panel_size(res$fig_spca_scatter,
                         paste0(dir, prefix, "_sPCA.pdf"), sPCA.width, sPCA.height)
  print_fixed_panel_size(res$fig_spca_explained_var,
                         paste0(dir, prefix, "_PC_var_explained.pdf"))
  write.csv(res$df_spca_scores,
            paste0(dir, prefix, "_PC_values.csv"), row.names = FALSE)
  write.csv(res$df_spca_feature_loadings,
            paste0(dir, prefix, "_PC_feature_loadings.csv"))
}

# --- Fitted-parameter log ----------------------------------------------------
# One row per fit below, compiled into sPCA_final_model_parameters.csv at the end
# of this section. This is the CONSOLIDATED model-level record: the selection
# evidence (which components cleared their chance floor, and how narrowly) and
# the fit provenance (what mixOmics was actually given) in one table, so there is
# one file to read rather than two that overlap.
#
# Records what was FITTED, not just what was requested: sPCA_by_group() clamps
# ncomp to min(n_obs, n_feat) - 1 AFTER reading the tuning table, so the returned
# fit is the authoritative record. The decided count therefore appears three
# times, and the distinction matters --
#   k_significant   what the test alone chose
#   ncomp_requested after the min_ncomp floor and the untuned short-circuit
#   ncomp_fitted    after the clamp; what mixOmics received
# with ncomp_floored / ncomp_clamped saying which step moved it.
#
# spca_spec() is re-called for the fields the fit does not return, and it now
# RETURNS its per-component tests, so nothing here re-derives the rule -- the
# p-values logged are the ones the fit was selected on. Its messages are
# suppressed because the fit itself already surfaced them; expect_n_obs is
# omitted so the stale-table warning cannot fire twice.
#
# Keyed by fit label, not by model name: the strain loop below overwrites
# sPCA_strain_specific every iteration, and two fits re-fit an existing model to
# recolour it. One row per fit, so a re-styled figure can be traced to its fit.
# Every selection column is a pure function of (model_name, alpha, min_ncomp,
# spca_tuning), which is what keeps the deltas pair-identity assertion below
# true -- do not add anything session-derived, and do not round the p-values at a
# call site.
spca_param_rows <- list()

spca_param_row <- function(res, model_name,
                           alpha     = spca_tune_alpha,
                           min_ncomp = 2L) {
  spec  <- suppressWarnings(suppressMessages(
    spca_spec(spca_tuning, model_name, alpha = alpha, min_ncomp = min_ncomp)))
  tst   <- spec$tests
  k     <- spec$k_significant
  keepX <- res$spca_keepX                            # NULL -> non-sparse fit
  loads <- as.matrix(res$df_spca_feature_loadings)   # n_feat x ncomp
  rows  <- spca_tuning[spca_tuning$model == model_name, , drop = FALSE]
  folds <- rows$folds_used[1]

  data.frame(
    model_name         = model_name,
    tune_status        = spec$status,
    n_obs              = nrow(res$df_spca_scores),
    n_feat             = nrow(loads),
    folds_used         = folds,
    fold_sizes         = if (is.na(folds) || folds < 3) NA_character_ else
                           paste(vapply(seq_len(folds),
                                        function(i) length(seq(i, rows$n_obs[1],
                                                               by = folds)),
                                        integer(1)), collapse = "/"),
    nrepeat            = as.integer(tst$nrepeat[1]),
    alpha              = alpha,
    min_ncomp          = spec$min_ncomp,
    null_cor           = tst$null_cor[1],
    k_searched         = nrow(tst),
    k_significant      = as.integer(k),
    ncomp_requested    = as.integer(spec$spca_ncomp),
    ncomp_fitted       = as.integer(res$spca_ncomp),
    ncomp_clamped      = as.integer(spec$spca_ncomp) > as.integer(res$spca_ncomp),
    ncomp_floored      = isTRUE(spec$ncomp_floored),
    cor_comp1          = tst$cor_mean[1],
    # Indexed by k_significant, NOT by ncomp: if the floor ever fires, the
    # p-value at the fitted count belongs to a component that FAILED the test and
    # would read as evidence for it.
    t_at_cut           = if (k >= 1L) tst$t_stat[k]  else NA_real_,
    p_at_cut           = if (k >= 1L) tst$p_value[k] else NA_real_,
    # The p-value of the component that STOPPED the run -- the sensitivity
    # number. 0.11 means this count is one component from moving, 0.85 means it
    # is settled. NA when the run was censored by K_max. Unrounded on purpose.
    p_at_next          = if (k < nrow(tst)) tst$p_value[k + 1L] else NA_real_,
    # keepX as a PROPORTION of this model's feature universe, per component --
    # not the raw count, which n_nonzero_loadings below already carries. "442"
    # says nothing without n_feat in hand; 0.7661 says 77% of the features.
    # RENAMED with the units, because keepX is a mixOmics term of art for a
    # COUNT and the sPLS-DA table's keepX_fitted still holds one.
    #
    # NA, not "", for a non-sparse fit: paste(NULL, collapse = "/") gives "",
    # which reads as missing data rather than "every feature retained".
    #
    # 4 dp is not cosmetic. It is enough to recover the integer exactly for any
    # n_feat this project reaches (max error 0.00005 * n_feat, well under half a
    # feature at n_feat = 962), which is what keeps the check below doable.
    keepX_prop_fitted  = if (is.null(keepX)) NA_character_
                         else paste(round(keepX / nrow(loads), 4), collapse = "/"),
    # round(keepX_prop_fitted * n_feat) should equal this element-for-element --
    # mixOmics zeroes all but keepX loadings per component. A mismatch means the
    # sparsity being reported is not the sparsity that was fitted. That used to
    # be two identical strings you could eyeball; now it is one multiplication.
    n_nonzero_loadings = paste(colSums(loads != 0), collapse = "/"),
    cum_var_explained  = round(res$spca_cumulative_var, 4),
    stringsAsFactors   = FALSE
  )
}

# --- All mice, baseline sessions only ----------------------------------------
sPCA_all_mice_baseline <- sPCA_by_group(data.nextflow.baseline_only,
                                        obs_id_col = "network_filename", contrast_col = "strain",
                                        first_pheno_col = 6,
                                        spca_tuning = spca_tuning, model_name = "all_mice_baseline",
                                        alpha = spca_tune_alpha,
                                        spca_color_var = "strain", spca_color_palette = strain_delta.colors)
save_spca_outputs(sPCA_all_mice_baseline, "results/preprint_figures/sPCA_plots/", "all_mice_baseline")
spca_param_rows[["sPCA_all_mice_baseline"]] <- spca_param_row(sPCA_all_mice_baseline, "all_mice_baseline")

# --- All mice ----------------------------------------------------------------
sPCA_all_mice <- sPCA_by_group(data.nextflow.all_imputed,
                               obs_id_col = "network_filename", contrast_col = "tx", other_metadata = "strain",
                               first_pheno_col = 6,
                               spca_tuning = spca_tuning, model_name = "all_mice",
                               alpha = spca_tune_alpha,
                               spca_color_var = "tx", spca_color_palette = withdrawal_colors)
save_spca_outputs(sPCA_all_mice, "results/preprint_figures/sPCA_plots/", "all_mice")
spca_param_rows[["sPCA_all_mice"]] <- spca_param_row(sPCA_all_mice, "all_mice")

# --- Per strain --------------------------------------------------------------
for (strain_name in names(strain_imputed)) {
  clean_strain <- clean_strains[[strain_name]]
  sPCA_strain_specific <- sPCA_by_group(strain_imputed[[strain_name]],
                                        obs_id_col = "network_filename", contrast_col = "tx", other_metadata = "strain",
                                        first_pheno_col = 6,
                                        spca_tuning = spca_tuning, model_name = clean_strain,
                                        alpha = spca_tune_alpha,
                                        spca_color_var = "tx", spca_color_palette = withdrawal_colors)
  save_spca_outputs(sPCA_strain_specific,
                    "results/preprint_figures/sPCA_plots/strain_specific/", clean_strain)
  spca_param_rows[[paste0("sPCA_strain_specific:", clean_strain)]] <-
    spca_param_row(sPCA_strain_specific, clean_strain)
}

# --- Delta values, coloured by strain ----------------------------------------
sPCA_strain_deltas <- sPCA_by_group(data.nextflow.all_mouse_imputed_completed_deltas.with_activity,
                                    obs_id_col = "mouse_id", contrast_col = "activity", other_metadata = "strain",
                                    include_legend = FALSE, first_pheno_col = 6,
                                    spca_tuning = spca_tuning, model_name = "deltas",
                                    alpha = spca_tune_alpha,
                                    spca_color_var = "strain", spca_color_palette = strain_delta.colors)
save_spca_outputs(sPCA_strain_deltas, "results/preprint_figures/sPCA_plots/deltas/", "all_mice")
spca_param_rows[["sPCA_strain_deltas"]] <- spca_param_row(sPCA_strain_deltas, "deltas")

# PC2 loadings, plotted as signed loading. Every feature the sparse fit KEPT on
# PC2 and no others -- the bar count is the model's, not a display choice, so it
# tracks keepX if the tuning moves rather than silently truncating (n = 20 hid
# features when keepX exceeded 20 and padded with zeros when it did not).
#
# `!= 0` is an exact test on purpose: mixOmics soft-thresholds the non-selected
# loadings to true zeros, it does not shrink them to something small, so there is
# no tolerance to pick. Do NOT re-derive this count from keepX -- the fit can
# retain one MORE feature than keepX asked for.
#
# Vertical bars, unlike the horizontal sPLS-DA loading panels in
# sPLSDA_by_group(): this one is the sPCA half and keeps its own style.
df_spca_pc2_nonzero <- sPCA_strain_deltas$df_spca_feature_loadings |>
  as.data.frame() |>
  tibble::rownames_to_column(var = "Feature") |>
  dplyr::filter(PC2 != 0) |>
  dplyr::arrange(dplyr::desc(PC2)) |>
  dplyr::mutate(Feature = factor(Feature, levels = Feature))

#
# Feature-name text is sized for the printed figure, not the PDF canvas: the
# panel is locked to 20 in wide by print_fixed_panel_size() and then scaled down
# to fit a page, so the default rel(0.8) axis text lands near-illegible. Sizes
# match the OR feature-weight bars in OW_dose_response.R so the two read alike.
fig_spca_pc2_loadings <- df_spca_pc2_nonzero |>
  ggplot2::ggplot(ggplot2::aes(x = Feature, y = PC2)) +
  ggplot2::geom_bar(stat = "identity", color = "black") +
  ggplot2::theme_classic(base_size = 12) +
  ggplot2::labs(x = "Feature", y = "Loading") +
  ggplot2::theme(axis.text.x  = ggplot2::element_text(angle = 90, hjust = 1, vjust = 0.5,
                                                      size = 16, color = "black"),
                 axis.text.y  = ggplot2::element_text(size = 14, color = "black"),
                 axis.title.x = ggplot2::element_text(size = 18),
                 axis.title.y = ggplot2::element_text(size = 18),
                 plot.background = ggplot2::element_rect(fill = NA, color = NA))
print_fixed_panel_size(fig_spca_pc2_loadings, "results/preprint_figures/sPCA_plots/deltas/all_mice_PC2_nonzero_loadings.pdf", width = 20)
# The plotted features, in plotted order -- the figure's source table.
write.csv(df_spca_pc2_nonzero[, c("Feature", "PC2")],
          "results/preprint_figures/sPCA_plots/deltas/all_mice_PC2_nonzero_loadings.csv",
          row.names = FALSE)

# --- Delta values, recoloured by continuous locomotion score (with legend) ----
# Same model as sPCA_strain_deltas, re-fitted only to recolour. Passing the same
# model_name guarantees an identical ncomp and keepX, so the two figures describe
# one model by construction rather than by convention.
sPCA_deltas_loco <- sPCA_by_group(data.nextflow.all_mouse_imputed_completed_deltas.with_activity,
                                  obs_id_col = "mouse_id", contrast_col = "activity", other_metadata = "strain",
                                  include_legend = TRUE, first_pheno_col = 6,
                                  spca_tuning = spca_tuning, model_name = "deltas",
                                  alpha = spca_tune_alpha,
                                  spca_color_var = "locomotion", spca_color_palette = strain_delta_loco.colors)
spca_param_rows[["sPCA_deltas_loco"]] <- spca_param_row(sPCA_deltas_loco, "deltas")

# Change legend title AND value labels
p <- sPCA_deltas_loco$fig_spca_scatter +
  ggplot2::scale_color_gradientn(
    name   = "Baseline \nLocomotion",
    colors = strain_delta_loco.colors,
    breaks = c(400, 200, 25),
    labels = c("400","200", "25")
  ) +
  theme(legend.title = element_text(size = rel(.95)))

print_fixed_panel_size(p, "results/preprint_figures/sPCA_plots/deltas/all_mice_sPCA_loco_color.pdf", sPCA.width, sPCA.height)

# --- High activity strains ---------------------------------------------------
sPCA_high_activity_mice <- sPCA_by_group(high_activity_df,
                                         obs_id_col = "network_filename", contrast_col = "tx", other_metadata = "strain",
                                         first_pheno_col = 7,
                                         spca_tuning = spca_tuning, model_name = "high_activity",
                                         alpha = spca_tune_alpha,
                                         spca_color_var = "tx", spca_color_palette = withdrawal_colors)
save_spca_outputs(sPCA_high_activity_mice, "results/preprint_figures/sPCA_plots/", "high_activity_mice")
spca_param_rows[["sPCA_high_activity_mice"]] <- spca_param_row(sPCA_high_activity_mice, "high_activity")

# --- Low activity strains ----------------------------------------------------
sPCA_low_activity_mice <- sPCA_by_group(low_activity_df,
                                        obs_id_col = "network_filename", contrast_col = "tx", other_metadata = "strain",
                                        first_pheno_col = 7,
                                        spca_tuning = spca_tuning, model_name = "low_activity",
                                        alpha = spca_tune_alpha,
                                        spca_color_var = "tx", spca_color_palette = withdrawal_colors)
save_spca_outputs(sPCA_low_activity_mice, "results/preprint_figures/sPCA_plots/", "low_activity_mice")
spca_param_rows[["sPCA_low_activity_mice"]] <- spca_param_row(sPCA_low_activity_mice, "low_activity")


# --- Final fitted parameters for every sPCA model above ----------------------
# The ncomp and keepX actually fitted by each model in this section, in one table.
# Rows follow script order, so each re-fit sits next to the model it re-fits.
spca_final_model_parameters <- dplyr::bind_rows(spca_param_rows, .id = "fit_label")

# Every tuned model appears, and the locomotion re-fit above really is the same
# model as sPCA_strain_deltas -- the claim its comment makes. Checked, not assumed.
# [, -1] drops fit_label, the one column the pair is supposed to differ on.
stopifnot(
  setequal(spca_final_model_parameters$model_name, spca_model_names),
  identical(spca_param_rows[["sPCA_deltas_loco"]][, -1],
            spca_param_rows[["sPCA_strain_deltas"]][, -1])
)

# No dir.create: read_spca_tuning() above reads a file from inside spca_tune_dir
# and hard-errors if it is missing, so reaching here proves the directory exists.
write.csv(spca_final_model_parameters,
          paste0(spca_tune_dir, "sPCA_final_model_parameters.csv"), row.names = FALSE)


# =============================================================================
# sPCA Component-Reproducibility Diagnostics
# =============================================================================

# The evidence behind every component count above. Reads only the tuning table
# and refits nothing -- no figure or CSV produced above changes. Ungated, for the
# same reason the projection figures are: re-styling must not cost a tuning pass.
#
# WHY EVERY PANEL CARRIES A PER-MODEL CHANCE BAND RATHER THAN ONE FLAT LINE.
# cor_mean is abs(cor(cross-validated component, full-data component)). Because of
# the abs(), its value under NO reproducibility is not 0: for a test fold of m
# rows it is E|r| = 2/((m-2)*B(0.5,(m-2)/2)) -- 0.64 at m = 3, 0.42 at m = 5,
# 0.14 at m = 32. Fold sizes here run from 3 to 32, so a single threshold is a
# different stringency for every model. spca_null_cor() computes each model's
# floor from its exact fold sizes: 0.14 (all_mice) to 0.61 (DBA/2J).
#
# THIS SECTION USED TO SAY THE RULE WAS NOT CHANGING. It has now changed, and
# these figures are what it was changed on the basis of. Under the retired flat
# 0.50 threshold the floor sat INSIDE the noise for DBA/2J (0.61), NOD/ShiLtJ
# (0.59), BALB/cJ (0.55) and CAST/EiJ (0.53), and the counts came out inverted --
# DBA/2J kept 11 of 11 components from 16 mice while all_mice kept 5 of 33 from
# 160. spca_spec() now tests each component against its own model's floor at
# spca_tune_alpha, which moved the counts to:
#
# Two results worth keeping: the min_ncomp = 2 floor fires for NO model -- the
# four smallest land on 2 because their leading significant run genuinely IS 2 --
# so PC2 clears its chance floor for all 13 tuned models and every PC1/PC2
# scatter is cross-validated. And PC1..PCk are bit-identical regardless of ncomp
# (mixOmics deflates sequentially), so none of the scatters above changed; what
# moved is cum_var_explained and the width of the score and loading tables.
#
# Three figure forms, all from one spca_reproducibility_table() call, which
# shares spca_component_tests() with spca_spec() -- so a figure cannot mark a
# component set the fits did not use, and the assertion below proves it:
#   <model>_component_repro.pdf      one model: chance band, per-component
#                                    significance dashes, labelled cut
#   _facet_component_repro.pdf       all 13 as facet panels (raw pdf(), see below)
#   _overlay_component_repro.pdf     every model on one panel, no reference level

# --- Render-time knobs -------------------------------------------------------
# Nothing here refits; change a number, re-run this section, done.
spca_repro_dir <- paste0(spca_tune_dir, "component_reproducibility/")

# Overlay only. NULL draws every component, which lets all_mice's 33 compress the
# decision region into the left fifth of the panel.
spca_repro_overlay_max_comp <- 15

spca_repro.width          <- 2.2   # standalone per-model panel, inches
spca_repro.height         <- 1.5
spca_repro_facet.width    <- 1.5   # 13 panels have to fit
spca_repro_facet.height   <- 1.1
spca_repro_facet.ncol     <- 4
spca_repro_facet.furniture <- 0.55 # per-row axis + TWO-LINE strip allowance
spca_repro_overlay.width  <- 4.0
spca_repro_overlay.height <- 2.5

dir.create(spca_repro_dir, recursive = TRUE, showWarnings = FALSE)

spca_repro <- spca_reproducibility_table(spca_tuning,
                                         alpha = spca_tune_alpha)

# write_spca_tuning() writes the compiled table alphabetically, so reorder to
# this script's model order (aggregates first, then strains) before anything
# derives panel, legend or row order from it.
spca_repro <- spca_repro[order(match(spca_repro$model, spca_model_names),
                               spca_repro$component), , drop = FALSE]

spca_repro_summary <- spca_reproducibility_summary(spca_repro)

# The components these figures mark as retained ARE the components the models
# above were fitted with. Only checkable here, because spca_final_model_parameters
# does not exist any earlier.
#
# This is now a PLAIN EQUALITY. k_retained is the resolved count -- the floor and
# the skipped_small_n short-circuit are both applied inside .spca_resolve_ncomp(),
# which spca_spec() also calls -- so the rule is not re-implemented here, and the
# per-component evidence can be compared directly rather than just the totals.
local({
  chk <- merge(spca_repro_summary,
               unique(spca_final_model_parameters[
                 , c("model_name", "ncomp_requested", "k_significant",
                     "null_cor", "p_at_cut", "p_at_next", "alpha")]),
               by.x = "model", by.y = "model_name", suffixes = c("", ".fit"))
  stopifnot(
    nrow(chk) == length(spca_model_names),
    identical(as.integer(chk$k_retained),    as.integer(chk$ncomp_requested)),
    identical(as.integer(chk$k_significant), as.integer(chk$k_significant.fit)),
    isTRUE(all.equal(chk$null_cor,  chk$null_cor.fit)),
    isTRUE(all.equal(chk$p_at_cut,  chk$p_at_cut.fit)),
    isTRUE(all.equal(chk$p_at_next, chk$p_at_next.fit)),
    # Both halves provably cut at the same alpha.
    all(chk$alpha == spca_tune_alpha),
    all(chk$alpha.fit == spca_tune_alpha),
    isTRUE(all.equal(unique(spca_repro$alpha), spca_tune_alpha)))
})

# --- Per model ----------------------------------------------------------------
spca_repro_panels <- lapply(spca_model_names, function(m) {
  message("[repro] ", m)
  plot_spca_component_repro(spca_repro, m)
})
names(spca_repro_panels) <- spca_model_names

for (m in spca_model_names) {
  print_fixed_panel_size(spca_repro_panels[[m]],
                         paste0(spca_repro_dir, m, "_component_repro.pdf"),
                         spca_repro.width, spca_repro.height)
}

# --- Faceted -----------------------------------------------------------------
# Leading underscore so the cross-model figures sort above the 13 per-model ones.
# print_fixed_panel_size() would SILENTLY mis-size this: facet panels are named
# "panel-1-1", "panel-2-1", ... so its layout$name == "panel" lookup matches
# nothing and the size assignments become no-ops. Raw pdf(), as
# OW_strain_delta_figs.R does for its survey facets. Page size is panel geometry
# plus furniture; measure the output and adjust the knobs above if it looks
# tight. .furniture is the per-row slack: each strip is TWO lines (model, then
# n and chance), so a row needs more than the panel height alone.
fig_spca_repro_facet <- plot_spca_component_repro_facet(
  spca_repro, models = spca_model_names, ncol = spca_repro_facet.ncol)

pdf(paste0(spca_repro_dir, "_facet_component_repro.pdf"),
    width  = spca_repro_facet.ncol * spca_repro_facet.width + 1.4,
    height = ceiling(length(spca_model_names) / spca_repro_facet.ncol) *
             (spca_repro_facet.height + spca_repro_facet.furniture) + 1.0,
    bg = "transparent")
print(fig_spca_repro_facet)
dev.off()

# --- Overlay -----------------------------------------------------------------
fig_spca_repro_overlay <- plot_spca_component_repro_overlay(
  spca_repro, models = spca_model_names,
  max_comp = spca_repro_overlay_max_comp)
print_fixed_panel_size(fig_spca_repro_overlay,
                       paste0(spca_repro_dir, "_overlay_component_repro.pdf"),
                       spca_repro_overlay.width, spca_repro_overlay.height)

# --- Per-component evidence --------------------------------------------------
# The test result behind every fitted ncomp above, one row per (model, component).
# Diagnostics only, NEVER read back: spca_component_tests() is pure vectorised
# arithmetic with no simulation and no seed, so recomputing it is free and a
# persisted copy could only go stale relative to the tuning table it came from.
# Same argument as spca_tuning_curves.csv.
#
# The model-level companion is sPCA_final_model_parameters.csv, written by the
# fit section above -- selection evidence and fit provenance consolidated into
# one table rather than two that overlap.
write.csv(spca_repro[, c("model", "component", "keepX", "status",
                         "n_obs", "folds_used", "fold_sizes", "nrepeat",
                         "null_cor", "cor_mean", "cor_sd", "cor_sig_min",
                         "cor_ci_lo", "t_stat", "p_value", "significant",
                         "retained", "k_significant", "k_retained",
                         "k_searched", "ncomp_floored", "alpha", "min_ncomp")],
          paste0(spca_tune_dir, "spca_component_selection.csv"), row.names = FALSE)

message("[repro] retained: ",
        paste0(spca_repro_summary$model, "=", spca_repro_summary$k_retained,
               collapse = ", "))
# The counts a reviewer should be told are one component from moving. This is
# what replaced the threshold sweep: per model and exact, rather than a curve.
local({
  marg <- spca_repro_summary$model[
    (!is.na(spca_repro_summary$p_at_cut) &
       abs(spca_repro_summary$p_at_cut  - spca_tune_alpha) < 0.05) |
    (!is.na(spca_repro_summary$p_at_next) &
       abs(spca_repro_summary$p_at_next - spca_tune_alpha) < 0.05)]
  message("[repro] marginal calls (p within 0.05 of alpha = ", spca_tune_alpha,
          "): ", if (length(marg)) paste(marg, collapse = ", ") else "none")
})
message("[repro] significant but dropped by the prefix rule: ",
        sum(!spca_repro$retained & .true_only(spca_repro$significant)), " of ",
        sum(is.finite(spca_repro$cor_mean)), " tested components")


# =============================================================================
# sPLS-DA Tuning Pass  (gated by run_splsda_tuning)
# =============================================================================

# Searches keepX per component up to K_max on each of the 12 models and writes
# the results to splsda_tuning_csv. §8 reads that file and never tunes.
#
# Cheap by sPCA standards -- well under two minutes for all 12 -- but gated all
# the same, so the tuning table only changes when you ask it to.
#
# The 12 calls are written out explicitly ON PURPOSE: to re-tune one model,
# select its call plus the write_splsda_tuning() line at the bottom and run just
# that selection. update = TRUE replaces only that model's rows.
#
# NOTE ON LEAKAGE: tune.splsda() has no subject/group argument, so its folds are
# assigned per observation. A mouse contributes a baseline AND a withdrawal row,
# in opposite classes, so those rows can be split across train and test. keepX
# and the component count are therefore selected on optimistic error estimates.
# Reported performance still comes from the subject-grouped kfold_splsda().

if (isTRUE(run_splsda_tuning)) {

  dir.create(splsda_tune_dir, recursive = TRUE, showWarnings = FALSE)

  splsda_tune_all_mice <- tune_splsda_model(
    data.nextflow.all_imputed, "all_mice", contrast_col = "tx",
    first_pheno_col = 6, obs_id_col = "network_filename",
    max_ncomp = splsda_tune_K_max, test_keepX = splsda_tune_test_keepX,
    keepX_prop = splsda_tune_keepX_prop,
    nrepeat = splsda_tune_nrepeat, folds = splsda_tune_folds,
    dist = splsda_tune_dist, measure = splsda_tune_measure, seed = splsda_tune_seed)

  # --- the nine strains, one call each ---------------------------------------
  splsda_tune_129S1SvImJ <- tune_splsda_model(
    strain_imputed[["129S1/SvImJ"]], "129S1SvImJ", contrast_col = "tx",
    first_pheno_col = 6, obs_id_col = "network_filename",
    max_ncomp = splsda_tune_K_max, test_keepX = splsda_tune_test_keepX,
    keepX_prop = splsda_tune_keepX_prop,
    nrepeat = splsda_tune_nrepeat, folds = splsda_tune_folds,
    dist = splsda_tune_dist, measure = splsda_tune_measure, seed = splsda_tune_seed)

  splsda_tune_AJ <- tune_splsda_model(
    strain_imputed[["A/J"]], "AJ", contrast_col = "tx",
    first_pheno_col = 6, obs_id_col = "network_filename",
    max_ncomp = splsda_tune_K_max, test_keepX = splsda_tune_test_keepX,
    keepX_prop = splsda_tune_keepX_prop,
    nrepeat = splsda_tune_nrepeat, folds = splsda_tune_folds,
    dist = splsda_tune_dist, measure = splsda_tune_measure, seed = splsda_tune_seed)

  splsda_tune_AKRJ <- tune_splsda_model(
    strain_imputed[["AKR/J"]], "AKRJ", contrast_col = "tx",
    first_pheno_col = 6, obs_id_col = "network_filename",
    max_ncomp = splsda_tune_K_max, test_keepX = splsda_tune_test_keepX,
    keepX_prop = splsda_tune_keepX_prop,
    nrepeat = splsda_tune_nrepeat, folds = splsda_tune_folds,
    dist = splsda_tune_dist, measure = splsda_tune_measure, seed = splsda_tune_seed)

  splsda_tune_BALBcJ <- tune_splsda_model(
    strain_imputed[["BALB/cJ"]], "BALBcJ", contrast_col = "tx",
    first_pheno_col = 6, obs_id_col = "network_filename",
    max_ncomp = splsda_tune_K_max, test_keepX = splsda_tune_test_keepX,
    keepX_prop = splsda_tune_keepX_prop,
    nrepeat = splsda_tune_nrepeat, folds = splsda_tune_folds,
    dist = splsda_tune_dist, measure = splsda_tune_measure, seed = splsda_tune_seed)

  splsda_tune_C57BL6J <- tune_splsda_model(
    strain_imputed[["C57BL/6J"]], "C57BL6J", contrast_col = "tx",
    first_pheno_col = 6, obs_id_col = "network_filename",
    max_ncomp = splsda_tune_K_max, test_keepX = splsda_tune_test_keepX,
    keepX_prop = splsda_tune_keepX_prop,
    nrepeat = splsda_tune_nrepeat, folds = splsda_tune_folds,
    dist = splsda_tune_dist, measure = splsda_tune_measure, seed = splsda_tune_seed)

  splsda_tune_CASTEiJ <- tune_splsda_model(
    strain_imputed[["CAST/EiJ"]], "CASTEiJ", contrast_col = "tx",
    first_pheno_col = 6, obs_id_col = "network_filename",
    max_ncomp = splsda_tune_K_max, test_keepX = splsda_tune_test_keepX,
    keepX_prop = splsda_tune_keepX_prop,
    nrepeat = splsda_tune_nrepeat, folds = splsda_tune_folds,
    dist = splsda_tune_dist, measure = splsda_tune_measure, seed = splsda_tune_seed)

  # minority class n = 4 -> folds capped at 4
  splsda_tune_DBA2J <- tune_splsda_model(
    strain_imputed[["DBA/2J"]], "DBA2J", contrast_col = "tx",
    first_pheno_col = 6, obs_id_col = "network_filename",
    max_ncomp = splsda_tune_K_max, test_keepX = splsda_tune_test_keepX,
    keepX_prop = splsda_tune_keepX_prop,
    nrepeat = splsda_tune_nrepeat, folds = splsda_tune_folds,
    dist = splsda_tune_dist, measure = splsda_tune_measure, seed = splsda_tune_seed)

  # minority class n = 4 -> folds capped at 4
  splsda_tune_NODShiLtJ <- tune_splsda_model(
    strain_imputed[["NOD/ShiLtJ"]], "NODShiLtJ", contrast_col = "tx",
    first_pheno_col = 6, obs_id_col = "network_filename",
    max_ncomp = splsda_tune_K_max, test_keepX = splsda_tune_test_keepX,
    keepX_prop = splsda_tune_keepX_prop,
    nrepeat = splsda_tune_nrepeat, folds = splsda_tune_folds,
    dist = splsda_tune_dist, measure = splsda_tune_measure, seed = splsda_tune_seed)

  # --- activity subgroups (first_pheno_col = 7) ------------------------------
  splsda_tune_high_activity <- tune_splsda_model(
    high_activity_df, "high_activity", contrast_col = "tx",
    first_pheno_col = 7, obs_id_col = "network_filename",
    max_ncomp = splsda_tune_K_max, test_keepX = splsda_tune_test_keepX,
    keepX_prop = splsda_tune_keepX_prop,
    nrepeat = splsda_tune_nrepeat, folds = splsda_tune_folds,
    dist = splsda_tune_dist, measure = splsda_tune_measure, seed = splsda_tune_seed)

  splsda_tune_low_activity <- tune_splsda_model(
    low_activity_df, "low_activity", contrast_col = "tx",
    first_pheno_col = 7, obs_id_col = "network_filename",
    max_ncomp = splsda_tune_K_max, test_keepX = splsda_tune_test_keepX,
    keepX_prop = splsda_tune_keepX_prop,
    nrepeat = splsda_tune_nrepeat, folds = splsda_tune_folds,
    dist = splsda_tune_dist, measure = splsda_tune_measure, seed = splsda_tune_seed)

  write_splsda_tuning(
    list(splsda_tune_all_mice,
         splsda_tune_129S1SvImJ, splsda_tune_AJ, splsda_tune_AKRJ,
         splsda_tune_BALBcJ, splsda_tune_C57BL6J, splsda_tune_CASTEiJ,
         splsda_tune_DBA2J, splsda_tune_NODShiLtJ,
         splsda_tune_high_activity, splsda_tune_low_activity),
    compiled_path = splsda_tuning_csv,
    values_path   = splsda_values_csv,
    curves_path   = splsda_curves_csv,
    fig_dir       = splsda_tune_dir,
    update        = TRUE)
}


# =============================================================================
# sPLS-DA Models and Figures
# =============================================================================

# Cheap: every fit reads its component count and per-component keepX from the
# table written by §7. Re-run this section as often as you like.
#
# This section keeps its own strain loop, deliberately separate from the sPCA
# loop above. Do not merge them: the two analyses are meant to be runnable
# independently.
#
# The baseline (contrast = strain) and delta (contrast = activity) models have
# been removed from the supervised analysis; their sPCA counterparts remain.

splsda_tuning <- read_splsda_tuning(splsda_tuning_csv)
stopifnot(all(splsda_model_names %in% splsda_tuning$model))

# --- Fitted-parameter log ----------------------------------------------------
# The sPLS-DA counterpart of the sPCA log above, compiled into
# sPLSDA_final_model_parameters.csv at the end of this section. Unlike the sPCA
# half there is no second lookup against the tuning table: sPLSDA_by_group()
# already returns its own provenance (splsda_tune_status, splsda_ncomp_source,
# splsda_choice_ncomp).
#
# ncomp_fitted is what got fitted and plotted; ncomp_cv_selected is the count
# cross-validation chose BEFORE the splsda_min_ncomp floor, and is what
# kfold_splsda() scores. They differ for most strain models, so a parameters
# table reporting only one of the two would be misleading.
splsda_param_rows <- list()

# ncomp varies by model, so the per-component columns are one cell each rather
# than a ragged set of comp1/comp2/... columns. They are joined with "|", NOT
# "/": a slash-joined pair or triple of small integers matches a date on
# spreadsheet import, so "8/8" opens as 8-Aug and "8/8/32" as 08/08/2032 -- and
# only for the values that happen to parse, so "13/13" and "261/130" stay text
# and the corruption reads as a formatting quirk instead of an error. Nothing
# downstream splits these strings back apart (they are labels), so the separator
# is free to be one no locale claims as a date part.
join_per_component <- function(x) paste(x, collapse = "|")

splsda_param_row <- function(res, model_name, min_ncomp = splsda_min_ncomp) {
  keepX <- res$splsda_keepX                    # NULL -> non-sparse fit
  loads <- as.matrix(res$df_splsda_loadings)   # full matrix, n_feat x ncomp

  data.frame(
    model_name         = model_name,
    n_obs              = nrow(res$df_splsda_scores),
    n_feat             = nrow(loads),
    ncomp_fitted       = as.integer(res$splsda_ncomp),
    ncomp_cv_selected  = as.integer(res$splsda_choice_ncomp),
    ncomp_floored      = identical(res$splsda_ncomp_source, "mixomics_floored"),
    ncomp_source       = res$splsda_ncomp_source,
    # Deliberately NOT named keepX_scored: kfold_splsda() refits each fold with
    # keepX[seq_len(ncomp_cv_selected)], so its keepX_scored is a TRUNCATED
    # vector. For a floored model the two differ in length, legitimately.
    keepX_fitted       = if (is.null(keepX)) NA_character_
                         else join_per_component(keepX),
    n_nonzero_loadings = join_per_component(colSums(loads != 0)),
    tune_status        = res$splsda_tune_status,
    min_ncomp          = as.integer(min_ncomp),
    stringsAsFactors   = FALSE
  )
}

# --- All mice ----------------------------------------------------------------
sPLSDA_all_mice <- sPLSDA_by_group(data.nextflow.all_imputed, obs_id_col = "network_filename", contrast_col = "tx", other_metadata = "strain",
                                      first_pheno_col = 6,
                                      splsda_tuning = splsda_tuning, model_name = "all_mice",
                                      min_ncomp = splsda_min_ncomp,
                                      sPLSDA_color_var = "tx", sPLSDA_color_palette = withdrawal_colors)
splsda_param_rows[["sPLSDA_all_mice"]] <- splsda_param_row(sPLSDA_all_mice, "all_mice")

all_mice_kfold <- kfold_splsda(sPLSDA_all_mice, reference_group = "10-50_1/day",
                               group = data.nextflow.all_imputed$mouse_id)
all_mice_kfold$fig_conf_matrix <- all_mice_kfold$fig_conf_matrix +
  ggplot2::scale_x_discrete(limits = dose_order, labels = c("Naive" = "Baseline", "10-50_1/day" = "Withdrawal")) +
  ggplot2::scale_y_discrete(limits = rev(dose_order), labels = c("Naive" = "Baseline", "10-50_1/day" = "Withdrawal"))

#sPLS-DA figures
print_fixed_panel_size(sPLSDA_all_mice$fig_splsda_scatter, "results/preprint_figures/sPLS-DA_plots/all_mice_tx_sPLS-DA.pdf", sPLSDA.width, sPLSDA.height)
for (comp in names(sPLSDA_all_mice$figs_splsda_loadings)) {
  print_fixed_panel_size(sPLSDA_all_mice$figs_splsda_loadings[[comp]],
                         paste0("results/preprint_figures/sPLS-DA_plots/all_mice_tx_sPLS-DA_", comp, "_loadings.pdf"),
                         width = 3, height = sPLSDA_all_mice$splsda_loading_panel_heights[[comp]])
}
#sPLS-DA tables
write.csv(sPLSDA_all_mice$df_splsda_scores, "results/preprint_figures/sPLS-DA_plots/all_mice_sPLS-DA_values.csv")
write.csv(sPLSDA_all_mice$df_splsda_loadings_selected, "results/preprint_figures/sPLS-DA_plots/all_mice_sPLS-DA_feature_loadings.csv")

#Kfold confusion matrix
print_fixed_panel_size(all_mice_kfold$fig_conf_matrix, "results/preprint_figures/sPLS-DA_plots/conf_matrix/all_mice_sPLS-DA_conf_matrix.pdf", 3, 3)
write.csv(all_mice_kfold$performance_summary, "results/preprint_figures/sPLS-DA_plots/conf_matrix/all_mice_sPLS-DA_kfold_summary.csv", row.names = FALSE)


# --- Per strain --------------------------------------------------------------
for(i in 1:length(unique(strains$strains))){
  strain_name <- strains$strains[i]
  clean_strain <- gsub("/", "", strain_name)
  data.nextflow.strain_specific_imputed <- strain_imputed[[strain_name]]

  sPLSDA_strain_specific <- sPLSDA_by_group(data.nextflow.strain_specific_imputed, obs_id_col = "network_filename", contrast_col = "tx", other_metadata = "strain",
                                                          first_pheno_col = 6,
                                                          splsda_tuning = splsda_tuning, model_name = clean_strain,
                                                          min_ncomp = splsda_min_ncomp,
                                                          sPLSDA_color_var = "tx", sPLSDA_color_palette = withdrawal_colors)
  splsda_param_rows[[paste0("sPLSDA_strain_specific:", clean_strain)]] <-
    splsda_param_row(sPLSDA_strain_specific, clean_strain)

  strain_specific_kfold <- kfold_splsda(sPLSDA_strain_specific, reference_group = "10-50_1/day",
                                        group = data.nextflow.strain_specific_imputed$mouse_id)
  strain_specific_kfold$fig_conf_matrix <- strain_specific_kfold$fig_conf_matrix +
    ggplot2::scale_x_discrete(limits = dose_order, labels = c("Naive" = "Baseline", "10-50_1/day" = "Withdrawal")) +
    ggplot2::scale_y_discrete(limits = rev(dose_order), labels = c("Naive" = "Baseline", "10-50_1/day" = "Withdrawal"))

  #sPLS-DA figures
  print_fixed_panel_size(sPLSDA_strain_specific$fig_splsda_scatter, paste0("results/preprint_figures/sPLS-DA_plots/strain_specific/", clean_strain, "_tx_sPLS-DA.pdf"), sPLSDA.width, sPLSDA.height)
  for (comp in names(sPLSDA_strain_specific$figs_splsda_loadings)) {
    print_fixed_panel_size(sPLSDA_strain_specific$figs_splsda_loadings[[comp]],
                           paste0("results/preprint_figures/sPLS-DA_plots/strain_specific/", clean_strain, "_tx_sPLS-DA_", comp, "_loadings.pdf"),
                           width = 3, height = sPLSDA_strain_specific$splsda_loading_panel_heights[[comp]])
  }
  #sPLS-DA tables
  write.csv(sPLSDA_strain_specific$df_splsda_scores, paste0("results/preprint_figures/sPLS-DA_plots/strain_specific/", clean_strain, "_sPLS-DA_values.csv"))
  write.csv(sPLSDA_strain_specific$df_splsda_loadings_selected,  paste0("results/preprint_figures/sPLS-DA_plots/strain_specific/", clean_strain, "_sPLS-DA_feature_loadings.csv"))
  #Kfold confusion matrix
  print_fixed_panel_size(strain_specific_kfold$fig_conf_matrix, paste0("results/preprint_figures/sPLS-DA_plots/conf_matrix/", clean_strain,"_sPLS-DA_conf_matrix.pdf"), 3, 3)
  write.csv(strain_specific_kfold$performance_summary, paste0("results/preprint_figures/sPLS-DA_plots/conf_matrix/", clean_strain,"_sPLS-DA_kfold_summary.csv"), row.names = FALSE)

}


# --- High activity strains ---------------------------------------------------
sPLSDA_high_activity_mice <- sPLSDA_by_group(high_activity_df,
                                                 obs_id_col = "network_filename", contrast_col = "tx", other_metadata = "strain",
                                                 first_pheno_col = 7,
                                                 splsda_tuning = splsda_tuning, model_name = "high_activity",
                                                 min_ncomp = splsda_min_ncomp,
                                                 sPLSDA_color_var = "tx", sPLSDA_color_palette = withdrawal_colors)
splsda_param_rows[["sPLSDA_high_activity_mice"]] <- splsda_param_row(sPLSDA_high_activity_mice, "high_activity")

high_activity_kfold <- kfold_splsda(sPLSDA_high_activity_mice, reference_group = "10-50_1/day",
                                    group = high_activity_df$mouse_id)
high_activity_kfold$fig_conf_matrix <- high_activity_kfold$fig_conf_matrix +
  ggplot2::scale_x_discrete(limits = dose_order, labels = c("Naive" = "Baseline", "10-50_1/day" = "Withdrawal")) +
  ggplot2::scale_y_discrete(limits = rev(dose_order), labels = c("Naive" = "Baseline", "10-50_1/day" = "Withdrawal"))

#sPLS-DA figures
print_fixed_panel_size(sPLSDA_high_activity_mice$fig_splsda_scatter, "results/preprint_figures/sPLS-DA_plots/high_activity_mice_tx_sPLS-DA.pdf", sPLSDA.width, sPLSDA.height)
for (comp in names(sPLSDA_high_activity_mice$figs_splsda_loadings)) {
  print_fixed_panel_size(sPLSDA_high_activity_mice$figs_splsda_loadings[[comp]],
                         paste0("results/preprint_figures/sPLS-DA_plots/high_activity_mice_tx_sPLS-DA_", comp, "_loadings.pdf"),
                         width = 3, height = sPLSDA_high_activity_mice$splsda_loading_panel_heights[[comp]])
}
#sPLS-DA tables
write.csv(sPLSDA_high_activity_mice$df_splsda_scores, "results/preprint_figures/sPLS-DA_plots/high_activity_mice_LD_values.csv")
write.csv(sPLSDA_high_activity_mice$df_splsda_loadings_selected, "results/preprint_figures/sPLS-DA_plots/high_activity_mice_LD_feature_loadings.csv")
#Kfold confusion matrix
print_fixed_panel_size(high_activity_kfold$fig_conf_matrix, "results/preprint_figures/sPLS-DA_plots/conf_matrix/high_activity_sPLS-DA_conf_matrix.pdf", 3, 3)
write.csv(high_activity_kfold$performance_summary, "results/preprint_figures/sPLS-DA_plots/conf_matrix/high_activity_sPLS-DA_kfold_summary.csv", row.names = FALSE)


# --- Low activity strains ----------------------------------------------------
sPLSDA_low_activity_mice <- sPLSDA_by_group(low_activity_df,
                                             obs_id_col = "network_filename", contrast_col = "tx", other_metadata = "strain",
                                             first_pheno_col = 7,
                                             splsda_tuning = splsda_tuning, model_name = "low_activity",
                                             min_ncomp = splsda_min_ncomp,
                                             sPLSDA_color_var = "tx", sPLSDA_color_palette = withdrawal_colors)
splsda_param_rows[["sPLSDA_low_activity_mice"]] <- splsda_param_row(sPLSDA_low_activity_mice, "low_activity")

low_activity_kfold <- kfold_splsda(sPLSDA_low_activity_mice, reference_group = "10-50_1/day",
                                   group = low_activity_df$mouse_id)
low_activity_kfold$fig_conf_matrix <- low_activity_kfold$fig_conf_matrix +
  ggplot2::scale_x_discrete(limits = dose_order, labels = c("Naive" = "Baseline", "10-50_1/day" = "Withdrawal")) +
  ggplot2::scale_y_discrete(limits = rev(dose_order), labels = c("Naive" = "Baseline", "10-50_1/day" = "Withdrawal"))

#sPLSDA figures
print_fixed_panel_size(sPLSDA_low_activity_mice$fig_splsda_scatter, "results/preprint_figures/sPLS-DA_plots/low_activity_mice_tx_sPLS-DA.pdf", sPLSDA.width, sPLSDA.height)
for (comp in names(sPLSDA_low_activity_mice$figs_splsda_loadings)) {
  print_fixed_panel_size(sPLSDA_low_activity_mice$figs_splsda_loadings[[comp]],
                         paste0("results/preprint_figures/sPLS-DA_plots/low_activity_mice_tx_sPLS-DA_", comp, "_loadings.pdf"),
                         width = 3, height = sPLSDA_low_activity_mice$splsda_loading_panel_heights[[comp]])
}
#sPLSDA tables
write.csv(sPLSDA_low_activity_mice$df_splsda_scores, "results/preprint_figures/sPLS-DA_plots/low_activity_mice_LD_values.csv")
write.csv(sPLSDA_low_activity_mice$df_splsda_loadings_selected, "results/preprint_figures/sPLS-DA_plots/low_activity_mice_LD_feature_loadings.csv")
#Kfold confusion matrix
print_fixed_panel_size(low_activity_kfold$fig_conf_matrix, "results/preprint_figures/sPLS-DA_plots/conf_matrix/low_activity_sPLS-DA_conf_matrix.pdf", 3, 3)
write.csv(low_activity_kfold$performance_summary, "results/preprint_figures/sPLS-DA_plots/conf_matrix/low_activity_sPLS-DA_kfold_summary.csv", row.names = FALSE)


# --- All-mouse sPLS-DA: treatment as shape, strain as colour ------------------
# Re-fit of the all-mice model purely to restyle the scatter. Passing the same
# model_name guarantees an identical ncomp and keepX, so the two figures describe
# one model by construction rather than by convention.
sPLSDA_all_mice.tx_shape_strain_color <- sPLSDA_by_group(data.nextflow.all_imputed, obs_id_col = "network_filename", contrast_col = "tx", other_metadata = "strain",
                                   first_pheno_col = 6,
                                   splsda_tuning = splsda_tuning, model_name = "all_mice",
                                   min_ncomp = splsda_min_ncomp,
                                   sPLSDA_color_var = "strain", sPLSDA_color_palette = strain_delta.colors,
                                   sPLSDA_shape_var = "tx", sPLSDA_shape_values = tx_shapes)
splsda_param_rows[["sPLSDA_all_mice.tx_shape_strain_color"]] <-
  splsda_param_row(sPLSDA_all_mice.tx_shape_strain_color, "all_mice")

#sPLSDA figures
print_fixed_panel_size(sPLSDA_all_mice.tx_shape_strain_color$fig_splsda_scatter,
                       "results/preprint_figures/sPLS-DA_plots/all_mice_tx_sPLS-DA_strain_color_tx_shape.pdf", sPLSDA.width, sPLSDA.height)


# --- Final fitted parameters for every sPLS-DA model above -------------------
# The ncomp and keepX actually fitted by each model in this section, in one table.
splsda_final_model_parameters <- dplyr::bind_rows(splsda_param_rows, .id = "fit_label")

# Every tuned model appears, and the restyled re-fit above really is the same
# model as sPLSDA_all_mice -- the claim its comment makes. Checked, not assumed.
stopifnot(
  setequal(splsda_final_model_parameters$model_name, splsda_model_names),
  identical(splsda_param_rows[["sPLSDA_all_mice.tx_shape_strain_color"]][, -1],
            splsda_param_rows[["sPLSDA_all_mice"]][, -1])
)

write.csv(splsda_final_model_parameters,
          paste0(splsda_tune_dir, "sPLSDA_final_model_parameters.csv"), row.names = FALSE)

# =============================================================================
# NA-Filtering Feature Retention Report
# =============================================================================

# For each analysis group, compute which behavioral phenotypes fail the NA
# threshold when that group's data are examined in isolation.
# 0 = feature survives NA filtering (retained); 1 = feature removed.
#
# The "All" group is most restrictive: a feature is dropped if any strain×tx
# cell fails the threshold. Individual strain groups only check that strain's
# two tx cells, so they remove fewer features.

# Full behavioral feature universe (all features present in cleaned raw data)
all_raw_feats <- colnames(data.nextflow.raw)[-(1:5)]

# Derive activity group strain membership from already-labelled imputed data
high_strains <- data.nextflow.all_imputed.with_activity |>
  dplyr::filter(activity == "High") |>
  dplyr::pull(strain) |>
  unique()
low_strains <- data.nextflow.all_imputed.with_activity |>
  dplyr::filter(activity == "Low") |>
  dplyr::pull(strain) |>
  unique()

# Helper: returns the filter_na_summary() removal table for a data subset,
# i.e. one row per removed feature with the cell count and the branch that fired.
na_removed <- function(df) {
  make_na_summary(df, by_strain = TRUE) |>
    filter_na_summary(perc_missing = na.max.pct.missing,
                      min_n_not_na = na.min.observations)
}

# Compute removal tables per group
removed_per_group <- list(
  All  = na_summary.all_strains,   # already computed, reuse
  High = na_removed(data.nextflow.raw |> dplyr::filter(strain %in% high_strains)),
  Low  = na_removed(data.nextflow.raw |> dplyr::filter(strain %in% low_strains))
)

for (s in unique(data.nextflow.raw$strain)) {
  removed_per_group[[s]] <- na_removed(
    data.nextflow.raw |> dplyr::filter(strain == s)
  )
}

# Build the binary matrix
na_filter_report <- data.frame(phenotype = all_raw_feats, stringsAsFactors = FALSE)

for (grp in names(removed_per_group)) {
  na_filter_report[[grp]] <- as.integer(all_raw_feats %in% removed_per_group[[grp]]$feature)
}

write.csv(na_filter_report,
          "results/preprint_figures/sPLS-DA_plots/na_filter_report.csv",
          row.names = FALSE)

# Companion long-format report: WHY each feature was removed, and in how many
# strain x tx cells. Written separately rather than folded into the matrix above,
# which the cross-group section reads with `na_filter_report[[g]] == 0` and must
# stay numeric.
na_filter_reasons <- do.call(rbind, lapply(names(removed_per_group), function(grp) {
  tbl <- removed_per_group[[grp]]
  if (nrow(tbl) == 0) return(NULL)
  data.frame(group     = grp,
             phenotype = tbl$feature,
             n_cells   = tbl$n,
             reason    = tbl$reason,
             stringsAsFactors = FALSE)
})) |>
  dplyr::arrange(group, dplyr::desc(n_cells), phenotype)

write.csv(na_filter_reasons,
          "results/preprint_figures/sPLS-DA_plots/na_filter_reasons.csv",
          row.names = FALSE)


# =============================================================================
# Compile Kfold Summaries Across All Models
# =============================================================================

list.files(
  path = "results/preprint_figures/sPLS-DA_plots/conf_matrix",
  pattern = ".+_sPLS-DA_kfold_summary\\.csv",
  full.names = TRUE
) %>%
  read_csv(id = "strain") %>%
  mutate(strain = str_remove(strain, "_sPLS-DA_kfold_summary.csv"),
         strain = str_remove(strain, "results/preprint_figures/sPLS-DA_plots/conf_matrix/")) |>
  mutate(strain = factor(strain, levels = c(
    "all_mice", "high_activity", "low_activity",
    sort(setdiff(unique(strain), c("all_mice", "high_activity", "low_activity")))
  ))) %>%
  arrange(strain) |>
  write.csv("results/preprint_figures/sPLS-DA_plots/conf_matrix/compiled_conf_matrix_summary.csv", row.names = FALSE)


# =============================================================================
# Cross-Group Model Performance: Build Performance Matrix
# =============================================================================

# A 12 x 12 matrix: how well does the model trained on group X classify
# withdrawal vs baseline in group Y? Every off-diagonal cell TUNES AND FITS its
# own sparse sPLS-DA on the model group's observations, using the most generous
# feature set possible:
#   - passes the NA threshold in the model group
#   - passes the NA threshold in the test group
#   - non-zero variance in the model group (enforced by prep_model_matrix)
#
# Cells fall into four comparison types, specified in CROSS_MODEL_MAP.csv and
# reproduced exactly by comparison_group() (strain-set containment; asserted
# 144/144 by src/verify_cross_model.R). The type determines only how the test
# set is made leakage-free -- all four fit sparse tuned models:
#
#   1  diagonal (model == test), 12 cells
#      Pre-computed subject-grouped k-fold CV from kfold_splsda(), read from
#      compiled_conf_matrix_summary.csv. Uses the model group's OWN full feature
#      set, so the stored tuning row is directly valid.
#   2  disjoint, 92 cells
#      No shared mice; train on the model group, project the test group.
#   3  model subset test, 20 cells
#      The model's own mice sit inside the test set, so they are REMOVED from
#      the test set before projecting. Consequence for reading the heatmap: such
#      a tile tests on fewer mice than its column label implies (High x All is
#      really High tested on Low mice).
#   4  test subset model, 20 cells
#      The test mice sit inside the model group, so k-fold: re-tune and refit
#      without the held-out test mice, then pool predictions across folds into
#      one confusion matrix (each observation classified exactly once).
#
# Groups 3 and 4 are exact transposes of one another, which is why they have the
# same cell count.
#
# COMPARABILITY CAVEAT worth stating in the methods: group 1 uses the model
# group's full feature set while groups 2-4 use the model-test intersection, so
# diagonal-vs-off-diagonal differences partly reflect feature availability, not
# only generalisation. This is unavoidable -- a model cannot be tested on
# features the test group lacks.
#
# Each off-diagonal cell also writes a projection figure showing the test group
# placed in the model's 2-component sPLS-DA space, so every heatmap tile in the
# section below has a matching panel:
#   results/preprint_figures/sPLS-DA_plots/cross_model_projections/
#     <MODEL>/<TEST>_projected_to_<MODEL>.pdf

# Build a lookup of k-fold CV self-performance metrics, keyed by model name.
# The compiled CSV is written at the section above, immediately before this section.
loocv_compiled <- read.csv(
  "results/preprint_figures/sPLS-DA_plots/conf_matrix/compiled_conf_matrix_summary.csv",
  stringsAsFactors = FALSE
)

loocv_self_lookup <- stats::setNames(
  lapply(seq_len(nrow(loocv_compiled)), function(k) loocv_compiled[k, ]),
  loocv_compiled$strain
)

# Helper: translate model list name -> compiled CSV strain key
loocv_key <- function(model_name) {
  switch(model_name,
    "All"  = "all_mice",
    "High" = "high_activity",
    "Low"  = "low_activity",
    gsub("/", "", model_name)   # strain names: remove "/" (e.g. "129S1/SvImJ" -> "129S1SvImJ")
  )
}

# Group order kept consistent with na_filter_report column names.
all_groups <- c("All", "High", "Low",
                sort(unique(as.character(data.nextflow.raw$strain))))

# Per-group NA-pass feature lists (precomputed once, reused across the loop).
na_pass_per_group <- lapply(
  setNames(all_groups, all_groups),
  function(g) na_filter_report$phenotype[na_filter_report[[g]] == 0]
)

# Helper: subset data.nextflow.raw to the mice belonging to a named group.
get_group_data <- function(group_name) {
  if (group_name == "All") {
    data.nextflow.raw
  } else if (group_name == "High") {
    data.nextflow.raw |> dplyr::filter(strain %in% high_strains)
  } else if (group_name == "Low") {
    data.nextflow.raw |> dplyr::filter(strain %in% low_strains)
  } else {
    data.nextflow.raw |> dplyr::filter(strain == group_name)
  }
}

# Metadata columns expected by sPCA_by_group() / sPLSDA_by_group(). The feature columns must
# come after metadata in the data frame so that first_pheno_col is correct.
meta_cols <- c("mouse_id", "sex", "tx", "strain", "network_filename")

# -----------------------------------------------------------------------------
# Model fitting / projection helpers
#
# Every off-diagonal cell tunes and fits its OWN sparse sPLS-DA on the model
# group's observations, using the feature set both groups can support, then
# projects the test group into that model to classify it. The four comparison
# types are specified in CROSS_MODEL_MAP.csv and are reproduced exactly by
# comparison_group() below (asserted in the verification script).
#
# Coordinates come from the model's latent variates -- fit_model$variates$X for
# training rows, predict()$variates for test rows -- NOT from X %*% loadings,
# which is how sPLSDA_by_group builds its own score tables. Only the
# variate space is the space centroids.dist classifies in. Component 1 is
# identical under both conventions; component 2 differs because mixOmics
# deflates X between components.
#
# FITTED vs SCORED components: a cell is FITTED at max(2, choice_ncomp) -- the
# same min_ncomp floor kfold_splsda() uses on the diagonal, see splsda_spec() --
# and SCORED at its own tuned choice_ncomp, which is 1 for most cells here.
#
# The projection figures follow the SCORED count, not the fitted one: a cell
# scored on comp 1 gets a 1-D strip, not a comp1 x comp2 scatter whose y axis the
# classifier never consulted. Nothing is lost by reading comp 1 off the
# 2-component fit -- mixOmics fits components sequentially, so the comp-1
# variates, loadings and class centroids are bit-identical to what a 1-component
# fit would produce. comp2 is still written to the projection CSV for every cell,
# so a reviewer can override a panel to 2-D at render time without refitting.
# -----------------------------------------------------------------------------

# Strains whose mice constitute a named group. Also used to exclude those mice
# from a test set so a model is never scored on a mouse it trained on.
model_strains <- function(model_name) {
  switch(model_name,
    "All"  = unique(as.character(data.nextflow.raw$strain)),
    "High" = high_strains,
    "Low"  = low_strains,
    model_name
  )
}

# Which of the four comparison types is this cell? Set containment on strain
# membership, which reproduces CROSS_MODEL_MAP.csv cell-for-cell (144/144) and
# replaces the old is_exception1() name-matching switch.
#
#   1 = diagonal            model == test
#   2 = disjoint            no shared mice
#   3 = model subset test   the model's own mice are inside the test set
#   4 = test subset model   the test mice are inside the model group
comparison_group <- function(model_name, test_name) {
  if (identical(model_name, test_name)) return(1L)
  ms <- model_strains(model_name)
  ts <- model_strains(test_name)
  if (all(ts %in% ms)) return(4L)
  if (all(ms %in% ts)) return(3L)
  2L
}

# Directory-safe group name ("129S1/SvImJ" -> "129S1SvImJ"); matches clean_strain
# used by the strain-specific figure section above.
clean_group <- function(group_name) gsub("/", "", group_name)

# Stable key for a cell's tuning row. Group 4 tunes inside every fold, so the
# fold index is part of the key.
cell_key <- function(model_name, test_name, fold = NA_integer_) {
  base <- paste0(clean_group(model_name), "__", clean_group(test_name))
  if (is.na(fold)) base else sprintf("%s__f%02d", base, fold)
}

# Smallest class size in a frame -- what decides whether tune.splsda() can run.
min_class_n <- function(df) {
  if (!nrow(df)) return(0L)
  as.integer(min(table(factor(df$tx, levels = dose_order))))
}

# Train and test frames for one cell, on the most generous feature set possible:
# passes the NA threshold in the model group, passes it in the test group, and
# (enforced later by prep_model_matrix) has non-zero variance in the model group.
#
# drop_model_mice = TRUE is the group-3 case: the model's own mice sit inside the
# test set, so projecting the whole test set would score the model on its own
# training animals. Removing them is what makes group 3 leakage-free, and it is a
# no-op for group 2, where the groups are already disjoint.
cell_frames <- function(model_name, test_name, drop_model_mice) {
  feat_set <- intersect(na_pass_per_group[[model_name]],
                        na_pass_per_group[[test_name]])

  train_imputed <- get_group_data(model_name) |>
    dplyr::select(dplyr::any_of(meta_cols), dplyr::all_of(feat_set)) |>
    median_imputation_by_strain_and_tx()

  test_raw <- get_group_data(test_name)
  n_before <- length(unique(test_raw$mouse_id))
  if (drop_model_mice)
    test_raw <- test_raw |> dplyr::filter(!strain %in% model_strains(model_name))

  # Imputation is per strain x tx median, so the test subgroup's imputed values
  # match what they are inside the full model group (same strains, same medians).
  test_imputed <- test_raw |>
    dplyr::select(dplyr::any_of(meta_cols), dplyr::all_of(feat_set)) |>
    median_imputation_by_strain_and_tx()

  list(train = train_imputed, test = test_imputed, feat_set = feat_set,
       n_mice_dropped = n_before - length(unique(test_imputed$mouse_id)))
}

# Tune one cell. Returns the df_summary rows that splsda_spec() consumes -- a
# composite cell_key() in the `model` column means no change to splsda_spec() is
# needed. Returns NULL when the rarest class has < 3 observations, which
# tune.splsda() cannot cross-validate: such a cell is reported as NA rather than
# silently fitted non-sparse. Computed over all cells, no cell currently hits
# this, but the rule stays in place since a single lost animal in a small model
# group could still trip it.
tune_cell <- function(df, key) {
  fpc <- length(intersect(meta_cols, colnames(df))) + 1

  tuned <- tune_splsda_model(
    df, key, contrast_col = "tx",
    first_pheno_col = fpc, obs_id_col = "network_filename",
    max_ncomp = splsda_tune_K_max, test_keepX = splsda_tune_test_keepX,
    keepX_prop = splsda_tune_keepX_prop,
    nrepeat = splsda_tune_nrepeat, folds = splsda_tune_folds,
    dist = splsda_tune_dist, measure = splsda_tune_measure,
    seed = splsda_tune_seed)

  if (identical(tuned$status, "skipped_small_n")) return(NULL)
  tuned$df_summary
}

# Fit the cell's sPLS-DA from its own tuning rows. Returns the WHOLE fit object,
# not just $model_sPLSDA: callers need splsda_choice_ncomp to know which
# component to score at, and X_raw is carried along for consistency with
# kfold_splsda().
fit_group_model <- function(train_imputed, key, tuning_rows) {
  fpc <- length(intersect(meta_cols, colnames(train_imputed))) + 1

  sPLSDA_by_group(
    train_imputed,
    obs_id_col       = "network_filename",
    contrast_col     = "tx",
    other_metadata   = "strain",
    first_pheno_col  = fpc,
    splsda_tuning    = tuning_rows,
    model_name       = key,
    min_ncomp        = splsda_min_ncomp,
    sPLSDA_color_var = "tx", sPLSDA_color_palette = withdrawal_colors
  )
}

# Attach mouse metadata to a comp1 / comp2 score matrix. `meta_df` supplies the
# rows, in the same order the scores were computed in.
#
# Both components are always read, which is safe only because splsda_min_ncomp
# floors every cell's fit at 2. Lowering that constant breaks this function,
# centroid_df() below, and the projection CSV's comp2 column together -- hence
# the assertion rather than a silent subscript error.
score_df <- function(score_mat, meta_df) {
  stopifnot(ncol(score_mat) >= 2L)
  data.frame(
    comp1            = as.numeric(score_mat[, 1]),
    comp2            = as.numeric(score_mat[, 2]),
    mouse_id         = meta_df$mouse_id,
    # Observation-level key. Group-4 figures match test rows against the
    # reference fit's training rows on this, and it makes the projection CSV
    # joinable back to the imputed frames.
    network_filename = as.character(meta_df$network_filename),
    strain           = as.character(meta_df$strain),
    tx               = as.character(meta_df$tx),
    stringsAsFactors = FALSE
  )
}

# The model group's own position in its latent space. sPLSDA_by_group drops
# columns but never rows, so variates rows align with train_imputed rows.
train_score_df <- function(fit_model, train_imputed) {
  score_df(fit_model$variates$X, train_imputed)
}

# Class centroids in the model's variate space -- the X marks the test group is
# classified against. This reproduces mixOmics' own definition (centroids.dist
# uses the class-wise column means of the training variates). Two components,
# for the figure; classification may use fewer (see the header note).
centroid_df <- function(fit_model) {
  train_var <- fit_model$variates$X
  y         <- as.character(fit_model$Y)
  lvls      <- levels(as.factor(y))

  cent <- t(vapply(lvls,
                   function(l) colMeans(train_var[y == l, 1:2, drop = FALSE]),
                   numeric(2)))

  data.frame(
    tx    = lvls,
    comp1 = as.numeric(cent[, 1]),
    comp2 = as.numeric(cent[, 2]),
    stringsAsFactors = FALSE
  )
}

# Project test_imputed into fit_model's space and classify it at component
# `ncomp`. `train_imputed` supplies the raw feature means / SDs defining that
# space, so no test-set information leaks into the scaling.
predict_into <- function(fit_model, train_imputed, test_imputed, ncomp) {
  # Features that survived NA + zero-var filters (what the model was fit on)
  feats_in_model <- colnames(fit_model$X)

  # Training-set scaling parameters
  train_feat_mat <- train_imputed[, feats_in_model, drop = FALSE]
  tr_center <- vapply(train_feat_mat, function(x) mean(x,    na.rm = TRUE), numeric(1))
  tr_sd     <- vapply(train_feat_mat, function(x) stats::sd(x, na.rm = TRUE), numeric(1))
  tr_sd[tr_sd == 0 | is.na(tr_sd)] <- 1

  # Z-score test features in the training space
  test_feat_mat <- test_imputed[, feats_in_model, drop = FALSE]
  test_scaled <- as.data.frame(
    mapply(function(x, m, s) (x - m) / s,
           test_feat_mat, tr_center, tr_sd, SIMPLIFY = FALSE)
  )

  pred <- predict(fit_model, newdata = test_scaled)

  # Score at the cell's own tuned component count, clamped to what was fitted.
  h            <- max(1L, min(as.integer(ncomp), ncol(pred$class$centroids.dist)))
  pred_classes <- pred$class$centroids.dist[, h]

  # The model was fit on already-z-scored features, so its stored means.X / sd.X
  # are 0 / 1 and predict()'s internal rescaling of test_scaled is a no-op:
  # pred$variates is directly comparable to fit_model$variates$X.
  if (is.null(pred$variates)) {
    stop("predict() returned no $variates; cannot place the test group in the ",
         "model's component space.")
  }

  list(
    preds = data.frame(
      actual    = as.character(test_imputed$tx),
      predicted = as.character(pred_classes),
      stringsAsFactors = FALSE
    ),
    scores     = score_df(pred$variates, test_imputed),
    ncomp_used = h
  )
}

# One cell's metrics, from binary_metrics() in utils.R -- the same definition the
# diagonal's kfold_splsda() uses, so the two halves of the matrix are comparable
# by construction. Renames to the column names the heatmap expects. (This
# replaced a caret::confusionMatrix() call, dropping that dependency.)
cell_metrics <- function(model_name, test_name, actual, predicted) {
  m <- binary_metrics(predicted, actual, reference_group = "10-50_1/day",
                      levels = dose_order)$metrics
  data.frame(
    model       = model_name,
    strain      = test_name,
    accuracy    = m$accuracy,
    sensitivity = m$recall,
    specificity = m$specificity,
    f1          = m$f_beta
  )
}

# An all-NA metrics row, for a cell whose rarest class is too small to tune.
na_cell <- function(model_name, test_name) {
  data.frame(model = model_name, strain = test_name, accuracy = NA_real_,
             sensitivity = NA_real_, specificity = NA_real_, f1 = NA_real_)
}

# Provenance for one cell, appended to the metrics row so a fragile cell is
# visible in the table rather than indistinguishable from a well-supported one.
cell_provenance <- function(group, frames, fit = NULL, ncomp_used = NA_integer_,
                            k_folds_used = NA_integer_, tune_status = NA_character_,
                            train_min_class_n = NA_integer_,
                            folds_used = NA_integer_) {
  keepX <- if (is.null(fit) || is.null(fit$splsda_keepX)) {
    NA_character_
  } else {
    paste(fit$splsda_keepX[seq_len(max(1L, ncomp_used))], collapse = "/")
  }

  data.frame(
    comparison_group     = group,
    n_feat_cell          = length(frames$feat_set),
    n_test_obs           = nrow(frames$test),
    n_test_mice          = length(unique(frames$test$mouse_id)),
    n_model_mice_dropped = frames$n_mice_dropped,
    ncomp_scored         = as.integer(ncomp_used),
    keepX_scored         = keepX,
    tune_status          = tune_status,
    k_folds_used         = as.integer(k_folds_used),
    train_min_class_n    = as.integer(train_min_class_n),
    folds_used           = as.integer(folds_used),
    stringsAsFactors     = FALSE
  )
}

# Groups 2 and 3: train on the model group, project the test group. The only
# difference between them is drop_model_mice, which removes the overlap that
# would otherwise let group 3 score the model on its own training animals.
fit_pair_model <- function(model_name, test_name, group) {
  frames <- cell_frames(model_name, test_name, drop_model_mice = (group == 3L))
  key    <- cell_key(model_name, test_name)

  tuning_rows <- tune_cell(frames$train, key)
  if (is.null(tuning_rows)) {
    return(list(metrics = na_cell(model_name, test_name),
                provenance = cell_provenance(group, frames,
                    tune_status = "skipped_small_n",
                    train_min_class_n = min_class_n(frames$train)),
                figure = NULL))
  }

  fit       <- fit_group_model(frames$train, key, tuning_rows)
  projected <- predict_into(fit$model_sPLSDA, frames$train, frames$test,
                            ncomp = fit$splsda_choice_ncomp)

  list(
    metrics = cell_metrics(model_name, test_name,
                           projected$preds$actual, projected$preds$predicted),
    provenance = cell_provenance(group, frames, fit, projected$ncomp_used,
                    tune_status = tuning_rows$status[1],
                    train_min_class_n = min_class_n(frames$train),
                    folds_used = tuning_rows$folds_used[1]),
    # One fit, one space: the test group is genuinely projected out of sample,
    # so ncomp_plot is just the count this cell was scored at, capped for display.
    figure = list(model_scores = train_score_df(fit$model_sPLSDA, frames$train),
                  test_scores  = projected$scores,
                  centroids    = centroid_df(fit$model_sPLSDA),
                  ncomp_plot   = max(1L, min(2L, projected$ncomp_used)),
                  in_sample    = FALSE)
  )
}

# Group 4: the test mice sit inside the model group. Run k-fold CV that withholds
# only the test-group mice from training, so each test mouse is classified by a
# model retrained AND re-tuned on the rest of the aggregate -- all non-test mice
# are always retained, keeping the model representative of the aggregate.
# Predictions are POOLED across folds into one confusion matrix, so every test
# observation is classified exactly once.
#
# Folds come from assign_folds_stratified_by_group(): subject-grouped so a mouse's
# baseline and withdrawal rows never straddle train/test, and class-stratified with
# k capped at the rarest class's mouse count. Stratification matters more here than
# it used to: tuning now runs inside each fold, and a single-class training fold
# would break tune.splsda(), not just the fit.
#
# THE FIGURE IS NOT DRAWN FROM THE FOLDS. Each fold re-tunes and re-fits on its
# own training rows, so the k fold models differ in z-scoring, feature selection
# and keepX (one cell here spans keepX 10/10/10/10 to 25/50/50/10/400) -- their
# latent spaces differ by scale and rotation, not merely by the arbitrary sign of
# a PLS component. Overlaying them in one panel, however carefully sign-aligned,
# draws a picture of no single model, against centroids that are an average of
# ten different fits' centroids.
#
# So the figure uses the reference fit alone: one space, its own real centroids.
# A group-4 test set is a strict row-subset of the model group -- verified across
# all 20 group-4 cells, matched on network_filename with identical imputed values
# -- so its mice already sit in the reference fit's training variates and are
# read off directly rather than re-projected.
#
# The trade is that these panels are IN-SAMPLE, and they are labelled as such.
# They exist to scan for extreme scores, not to evidence generalisation; the
# k-fold assessment below is untouched and remains the leakage-free half.
fit_pair_model_kfold <- function(model_name, test_name, group,
                                 k_folds = 10L, seed = 127L) {
  frames <- cell_frames(model_name, test_name, drop_model_mice = FALSE)

  folds <- assign_folds_stratified_by_group(frames$test$mouse_id, frames$test$tx,
                                            k_folds = k_folds, seed = seed)

  # Tune every fold FIRST. If any fold is untunable the whole cell is NA:
  # dropping a fold would leave some test observations unclassified, breaking
  # "each observation classified exactly once".
  fold_specs <- vector("list", folds$k)
  worst_min  <- NA_integer_
  for (f in seq_len(folds$k)) {
    hold       <- unique(frames$test$mouse_id[folds$fold_ids == f])
    train_fold <- frames$train |> dplyr::filter(!mouse_id %in% hold)
    worst_min  <- min(c(worst_min, min_class_n(train_fold)), na.rm = TRUE)

    rows <- tune_cell(train_fold, cell_key(model_name, test_name, f))
    if (is.null(rows)) {
      return(list(metrics = na_cell(model_name, test_name),
                  provenance = cell_provenance(group, frames,
                      tune_status = "skipped_small_n", k_folds_used = folds$k,
                      train_min_class_n = worst_min),
                  figure = NULL))
    }
    fold_specs[[f]] <- list(hold = hold, train = train_fold, rows = rows)
  }

  # Reference fit on the whole model group. It classifies nothing -- it is the
  # figure's entire coordinate system -- but it does supply keepX provenance.
  # Guarded like every fold: with NULL tuning rows fit_group_model() would
  # silently fit a NON-SPARSE model, and the figure now takes both its background
  # and its test points from this fit. Unreachable on current data (the full
  # training frame is a superset of every fold's), but not free to get wrong.
  ref_key  <- cell_key(model_name, test_name)
  ref_rows <- tune_cell(frames$train, ref_key)
  if (is.null(ref_rows)) {
    return(list(metrics = na_cell(model_name, test_name),
                provenance = cell_provenance(group, frames,
                    tune_status = "skipped_small_n", k_folds_used = folds$k,
                    train_min_class_n = worst_min),
                figure = NULL))
  }
  ref_fit <- fit_group_model(frames$train, ref_key, ref_rows)

  # Split the reference fit's own training scores into the test group and the
  # rest. A partition, not a filter-and-reproject: every mouse is drawn once.
  ref_all   <- train_score_df(ref_fit$model_sPLSDA, frames$train)
  is_test   <- ref_all$network_filename %in% frames$test$network_filename
  stopifnot(sum(is_test) == nrow(frames$test))

  pooled     <- NULL
  ncomp_seen <- integer(0); keepX_seen <- character(0)

  for (f in seq_len(folds$k)) {
    fs        <- fold_specs[[f]]
    test_fold <- frames$test |> dplyr::filter(mouse_id %in% fs$hold)

    fold_fit  <- fit_group_model(fs$train, cell_key(model_name, test_name, f), fs$rows)
    fold_pred <- predict_into(fold_fit$model_sPLSDA, fs$train, test_fold,
                              ncomp = fold_fit$splsda_choice_ncomp)

    pooled     <- rbind(pooled, fold_pred$preds)
    ncomp_seen <- c(ncomp_seen, fold_pred$ncomp_used)
    keepX_seen <- c(keepX_seen,
                    paste(fold_fit$splsda_keepX[seq_len(fold_pred$ncomp_used)],
                          collapse = "/"))
  }

  prov <- cell_provenance(group, frames, ref_fit,
              ncomp_used        = round(mean(ncomp_seen)),
              k_folds_used      = folds$k,
              tune_status       = "tuned_per_fold",
              train_min_class_n = worst_min,
              folds_used        = fold_specs[[1]]$rows$folds_used[1])
  # keepX varies across folds because each fold tunes on its own training set;
  # record the distinct values rather than pretending there is one.
  prov$keepX_scored <- paste(unique(keepX_seen), collapse = ";")

  list(
    metrics    = cell_metrics(model_name, test_name, pooled$actual, pooled$predicted),
    provenance = prov,
    # ncomp_plot comes from the REFERENCE fit, which is what the panel shows --
    # deliberately not from prov$ncomp_scored, which is round(mean(ncomp_seen))
    # over the fold ensemble and describes the metric, not this figure.
    figure     = list(model_scores  = ref_all[!is_test, , drop = FALSE],
                      test_scores   = ref_all[ is_test, , drop = FALSE],
                      centroids     = centroid_df(ref_fit$model_sPLSDA),
                      ncomp_plot    = max(1L, min(2L, as.integer(ref_fit$splsda_choice_ncomp))),
                      in_sample     = TRUE)
  )
}

# Root for the cross-model projection figures, one subdirectory per model group.
projection_dir <- "results/preprint_figures/sPLS-DA_plots/cross_model_projections"

cross_model_performance_csv <-
  "results/preprint_figures/sPLS-DA_plots/conf_matrix/cross_group_model_performance.csv"

# Every plotted coordinate, written by the gated pass and read back by the render
# section below. Same reason the performance CSV exists: the figures must be
# re-renderable -- restyled, re-thresholded, re-laid-out -- without paying for the
# matrix again. Only a change to the MODELS needs the gate.
cross_model_projection_csv <-
  file.path(projection_dir, "cross_model_projection_scores.csv")

# Flatten one cell's figure payload into tidy rows for cross_model_projection_csv.
# The three layers share a schema so the renderer can filter rather than reshape.
#
# comp2 is written even for a cell that will be drawn in 1-D: it costs nothing,
# every cell is fitted at >= 2 components anyway, and it lets a reviewer force a
# panel to 2-D at render time without re-running the gate.
projection_rows <- function(model_name, test_name, group, fig, n_feat) {
  layer_rows <- function(df, layer) {
    if (is.null(df) || !nrow(df)) return(NULL)
    data.frame(
      model            = model_name,
      test             = test_name,
      comparison_group = as.integer(group),
      layer            = layer,
      mouse_id         = if (layer == "centroid") NA else df$mouse_id,
      network_filename = if (layer == "centroid") NA_character_ else df$network_filename,
      strain           = if (layer == "centroid") NA_character_ else df$strain,
      tx               = as.character(df$tx),
      comp1            = as.numeric(df$comp1),
      comp2            = as.numeric(df$comp2),
      ncomp_plot       = as.integer(fig$ncomp_plot),
      in_sample        = isTRUE(fig$in_sample),
      n_feat_cell      = as.integer(n_feat),
      stringsAsFactors = FALSE
    )
  }

  rbind(layer_rows(fig$model_scores, "model"),
        layer_rows(fig$test_scores,  "test"),
        layer_rows(fig$centroids,    "centroid"))
}

# The matrix is gated because it now tunes every cell: 282 tune.splsda() runs
# (92 group-2 + 20 group-3 + 150 group-4 fold tunes + 20 group-4 reference-fit
# tunes), measured at 55 minutes. Set TRUE to rebuild it; the heatmap and
# projection sections below both read their CSVs from disk either way, so all
# figures re-render without re-running this.
if (isTRUE(run_cross_model_validation)) {

cross_group_model_performance <- NULL
cross_model_projection_scores <- list()

for (model_name in all_groups) {
  model.loop <- NULL

  for (test_name in all_groups) {

    group <- comparison_group(model_name, test_name)
    message("[cell] ", model_name, " x ", test_name, "  (group ", group, ")")

    if (group == 1L) {
      # Group 1 -- diagonal. Pre-computed subject-grouped k-fold CV from
      # kfold_splsda(), read from the compiled summary. No refit here, and no
      # projection figure: the diagonal's own sPLS-DA scatter already exists
      # under sPLS-DA_plots/ (all_mice, high/low_activity, strain_specific/).
      self_row <- loocv_self_lookup[[ loocv_key(model_name) ]]
      model.acc <- data.frame(
        model       = model_name,
        strain      = test_name,
        accuracy    = self_row$accuracy,
        sensitivity = self_row$recall,
        specificity = self_row$specificity,
        f1          = self_row$f_beta,
        comparison_group     = 1L,
        n_feat_cell          = NA_integer_,
        n_test_obs           = self_row$n_obs,
        n_test_mice          = self_row$n_groups,
        n_model_mice_dropped = 0L,
        ncomp_scored         = self_row$ncomp_scored,
        keepX_scored         = as.character(self_row$keepX_scored),
        tune_status          = as.character(self_row$tune_status),
        k_folds_used         = self_row$k_folds_used,
        train_min_class_n    = NA_integer_,
        folds_used           = NA_integer_,
        stringsAsFactors     = FALSE
      )

    } else {
      # Groups 2, 3 and 4 all tune and fit a fresh sparse model on the model
      # group's observations using the feature set both groups support. They
      # differ only in how the test set is made leakage-free:
      #   2 -- nothing to do, the groups are disjoint
      #   3 -- the model's own mice are removed from the test set
      #   4 -- k-fold: the model is re-tuned and refit without the held-out
      #        test mice, and predictions are pooled across folds
      res <- if (group == 4L) {
        fit_pair_model_kfold(model_name, test_name, group)
      } else {
        fit_pair_model(model_name, test_name, group)
      }

      model.acc <- cbind(res$metrics, res$provenance)

      # Bank this cell's coordinates rather than drawing them. Rendering is a
      # separate, ungated section below -- see cross_model_projection_csv.
      # Skipped for an untunable cell, which has no model to project into.
      if (!is.null(res$figure)) {
        cross_model_projection_scores[[cell_key(model_name, test_name)]] <-
          projection_rows(model_name, test_name, group, res$figure,
                          res$provenance$n_feat_cell)
      }
    }

    model.loop <- if (is.null(model.loop)) model.acc else rbind(model.loop, model.acc)
  }

  cross_group_model_performance <- if (is.null(cross_group_model_performance)) {
    model.loop
  } else {
    rbind(cross_group_model_performance, model.loop)
  }
}

write.csv(cross_group_model_performance, cross_model_performance_csv,
          row.names = FALSE)

dir.create(projection_dir, recursive = TRUE, showWarnings = FALSE)
write.csv(do.call(rbind, cross_model_projection_scores),
          cross_model_projection_csv, row.names = FALSE)

}  # end run_cross_model_validation gate


# =============================================================================
# Cross-Model Projection Figures
# =============================================================================

# Renders every off-diagonal cell's projection panel from the CSV the gated pass
# wrote, so restyling, re-thresholding or re-laying-out costs seconds instead of
# the ~55-minute matrix. Two outputs per model:
#
#   <MODEL>/<TEST>_projected_to_<MODEL>.pdf   one cell, panel locked to 2 x 2 in
#   <MODEL>/_grid_<MODEL>.pdf                 that model's 11 test sets at once
#
# Both come from the SAME plot_cross_model_projection() call, so a panel cannot
# look one way alone and another way in the grid.
#
# WHAT THESE ARE FOR: scanning score distributions for extreme observations. They
# are not evidence of generalisation, and the group-4 panels (every panel in the
# All grid) are in-sample by construction -- their titles say so. The heatmap
# below is the assessment; this section is quality control.
#
# HOW TO READ A PANEL. Translucent triangles are the model group, solid circles
# the test group, both colored by treatment class; X marks are the class
# centroids centroids.dist measures against, drawn a darker shade of the same
# class color (plot_cross_model_projection()'s centroid_darken) rather than the
# class color outright, so a centroid reads as a distinct mark even inside a
# dense same-colored cluster. A panel is drawn in as many components as its
# cell was SCORED at, capped at two: most cells score on comp 1 alone and so
# appear as a short, wide strip with class on y and jitter for legibility --
# there is no second axis because the classifier never used one. A 2-component
# panel instead gets a larger, roughly square canvas. Both shapes are sized for
# pulling overlapping points apart visually; point size itself does not change.
#
# Only TEST-set points are ever labelled, and only for sitting far from their
# OWN metadata class's centroid -- ground truth, not the predicted label, so a
# label never means "misclassified", only "an extreme distance from where this
# mouse's own treatment group actually is". The rule is a flat distance, not a
# statistical one: more than projection_outlier_units away from that centroid on
# EITHER plotted component.
#
# Each panel is its own latent space: a cell is fitted on the features BOTH its
# groups support, so the eleven panels in one grid have eleven different feature
# sets and their axes are not comparable across panels. Compare a point to the
# cloud it sits in, never to a point in the panel beside it.

# Flat distance (comp-score units, not SDs) from a test point's own metadata
# class's centroid past which it is labelled with its mouse_id. Render-time
# knob: change it, re-run this section, nothing refits. Deliberately blind to
# the predicted class -- this flags "far from where this mouse's own treatment
# group sits", never "misclassified"; those are different questions and the
# accuracy metrics already answer the second one.
projection_outlier_units <- 20

# Standalone per-cell PDF sizes. Kept separate from sPLSDA.width/height, which
# size the OTHER sPLS-DA scatters throughout this script and must not change
# because of this section. Two geometries, two shapes: a 2-D scatter gets a
# bigger, roughly square canvas so overlapping points pull apart; a 1-D strip
# gets SHORTER instead (its two classes sit closer together, which is what
# makes them easier to compare) and WIDER, since spreading points along comp 1
# is a strip's only way to separate an overlap. Point size is unchanged either
# way -- only the canvas grows.
projection_cell_width_2d  <- 3.5
projection_cell_height_2d <- 3.5
projection_cell_width_1d  <- 5
projection_cell_height_1d <- 1.5

# Grid panel WIDTH is necessarily UNIFORM across a model's 11 test sets --
# print_fixed_panel_size_grid() binds every panel into one shared row/column
# structure, and gtable's cross-row column reconciliation means a column that
# ever holds a wider panel stretches that column in every row, so a mixed
# model (e.g. Low, CAST/EiJ) cannot give its 1-D and 2-D cells the standalone
# PDFs' separate widths. One compromise width, bumped up from 1.6 for the
# same overlap reason as the standalone sizes above.
#
# Grid panel HEIGHT does not have that constraint -- a row's height is its
# own, so the 1-D group can be genuinely shorter than the 2-D group as long as
# it is grouped into rows of its own (done in render_projection_model(), which
# sorts panels 2-D-first/1-D-last before calling print_fixed_panel_size_grid()).
projection_grid.width     <- 2.2
projection_grid.height    <- 1.9
projection_grid.height_1d <- 1.0
projection_grid.ncol      <- 4

# Read from disk rather than the in-memory object, so the figures re-render even
# when run_cross_model_validation is FALSE.
if (!file.exists(cross_model_projection_csv)) {
  stop("Projection scores not found at ", cross_model_projection_csv,
       ".\nRun the cross-model section (set run_cross_model_validation <- TRUE). ",
       "It is expensive and only needs to be run once.", call. = FALSE)
}
cross_model_projection_scores <- read.csv(cross_model_projection_csv,
                                          stringsAsFactors = FALSE)

# One cell -> one ggplot. Outliers are flagged HERE, not at write time, which is
# what makes projection_outlier_units a render-time knob. The returned plot
# carries its ncomp as an attribute so render_projection_model() can pick the
# right standalone canvas size without re-deriving it from tbl.
build_projection_panel <- function(tbl, model_name, test_name,
                                   outlier_units = projection_outlier_units,
                                   force_ncomp   = NULL) {
  cell <- tbl[tbl$model == model_name & tbl$test == test_name, , drop = FALSE]
  stopifnot(nrow(cell) > 0)

  nc <- if (is.null(force_ncomp)) cell$ncomp_plot[1] else as.integer(force_ncomp)
  ms <- cell[cell$layer == "model",    , drop = FALSE]
  ts <- cell[cell$layer == "test",     , drop = FALSE]
  cn <- cell[cell$layer == "centroid", , drop = FALSE]

  # Flat distance from a test point to its OWN metadata class's centroid --
  # ground truth (cn is indexed by that same true class), not the predicted
  # label, so this never flags a misclassification, only a point sitting far
  # from where its own treatment group actually is. No reference to the model
  # group at all: only test-set points are ever labelled (see below).
  cen1    <- stats::setNames(cn$comp1, cn$tx)[as.character(ts$tx)]
  flagged <- abs(ts$comp1 - cen1) > outlier_units
  if (nc >= 2L) {
    cen2    <- stats::setNames(cn$comp2, cn$tx)[as.character(ts$tx)]
    flagged <- flagged | (abs(ts$comp2 - cen2) > outlier_units)
  }
  ts$.flag <- flagged
  # ms gets no .flag column -- plot_cross_model_projection() only labels a
  # frame that carries one, so the model (background) layer is never labelled.

  p <- plot_cross_model_projection(
    ms, ts, cn, ncomp = nc,
    panel_title = paste0(test_name,
                         if (isTRUE(cell$in_sample[1])) "  (in-sample)" else ""))
  attr(p, "ncomp_plot") <- nc
  p
}

# Every panel for one model, ordered as the heatmap columns are: All / High / Low
# first, then strains alphabetically, minus the model's own diagonal.
render_projection_model <- function(tbl, model_name,
                                    outlier_units = projection_outlier_units,
                                    cells = TRUE, grid = TRUE) {
  tests <- intersect(all_groups, unique(tbl$test[tbl$model == model_name]))
  if (!length(tests)) return(invisible(NULL))

  out_dir <- file.path(projection_dir, clean_group(model_name))
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

  panels <- lapply(tests, function(tn)
    build_projection_panel(tbl, model_name, tn, outlier_units = outlier_units))

  if (isTRUE(cells)) {
    for (i in seq_along(tests)) {
      nc_i <- attr(panels[[i]], "ncomp_plot")
      wh <- if (nc_i >= 2L) c(projection_cell_width_2d,  projection_cell_height_2d)
            else            c(projection_cell_width_1d,  projection_cell_height_1d)
      print_fixed_panel_size(
        panels[[i]],
        file.path(out_dir, paste0(clean_group(tests[i]), "_projected_to_",
                                  clean_group(model_name), ".pdf")),
        wh[1], wh[2])
    }
  }

  # Leading underscore so the grid sorts above the 11 cells in the same folder.
  # Panel width is uniform (see the constants above), but height can and does
  # differ by geometry -- reorder 2-D panels first, 1-D panels last, so each
  # geometry lands in rows of its own instead of a mixed row being forced to
  # the taller (2-D) height. print_fixed_panel_size_grid() pads each such run
  # to a full row independently.
  if (isTRUE(grid)) {
    ncomp_plot <- vapply(panels, attr, integer(1), which = "ncomp_plot")
    ord        <- order(ncomp_plot < 2L)
    heights    <- ifelse(ncomp_plot[ord] >= 2L,
                        projection_grid.height, projection_grid.height_1d)
    print_fixed_panel_size_grid(
      panels[ord],
      file.path(out_dir, paste0("_grid_", clean_group(model_name), ".pdf")),
      projection_grid.width, heights,
      ncol = projection_grid.ncol)
  }

  invisible(panels)
}

for (model_name in all_groups) {
  message("[projection] ", model_name)
  render_projection_model(cross_model_projection_scores, model_name)
}


# =============================================================================
# Cross-Group Model Performance: Heatmap
# =============================================================================

# plot_cross_group_heatmap() renders the cross-group performance matrix as a
# ComplexHeatmap tile plot, split by aggregate / High / Low activity group.
#
# Arguments:
#   df        — data frame with columns: model, strain, and the measure column
#   measure   — character; column name of the performance metric to display
#               (one of "accuracy", "sensitivity", "specificity", "f1")
#   cell_size — cell size in mm (default 8)
#   numbers   — logical; if TRUE, print rounded metric values inside each cell
#
# Returns a Heatmap object (draw() to render).
plot_cross_group_heatmap <- function(df, measure, cell_size = 8, numbers = FALSE) {
  # Pivot to wide format
  wide_df <- df |>
    dplyr::select(dplyr::all_of(c("model", "strain", measure))) |>
    tidyr::pivot_wider(
      names_from = strain,
      values_from = dplyr::all_of(measure)
    )

  # Convert to matrix
  mat <- as.matrix(wide_df[, -1])
  rownames(mat) <- wide_df$model

  ncol_mat <- ncol(mat)
  nrow_mat <- nrow(mat)
  cell_size <- unit(cell_size, "mm")

  # Format measure name for display
  measure_label <- gsub("_", " ", measure) |> tools::toTitleCase()

  # Conditionally define cell_fun
  if (numbers) {
    cell_fun <- function(j, i, x, y, width, height, fill) {
      # Skip NA cells: a cell whose rarest class was too small to tune has no
      # metric to print, and ifelse(NA < 0.6, ...) would hand grid.text() an NA
      # colour. The na_col fill already marks it.
      if (is.na(mat[i, j])) return(invisible(NULL))
      grid.text(sprintf("%.2f", mat[i, j]), x, y,
                gp = gpar(fontsize = 8,
                          col = ifelse(mat[i, j] < 0.6, "black", "white")))
    }
  } else {
    cell_fun <- NULL
  }

  # Make the heatmap
  Heatmap(
    mat,
    name = measure_label,
    col = col_fun,
    # An untunable cell must not read as a pale low score. ComplexHeatmap
    # defaults na_col to grey; white plus the tile border makes it unambiguous.
    na_col = "white",
    cluster_rows = FALSE,
    cluster_columns = FALSE,
    row_title = "Model",
    column_title = "Test Group",
    column_title_side = "bottom",
    row_names_side = "left",
    width = ncol_mat * cell_size,
    height = nrow_mat * cell_size,
    cell_fun = cell_fun,
    row_names_gp = gpar(fontsize = 12),
    column_names_gp = gpar(fontsize = 12),
    row_title_gp = gpar(fontsize = 18),
    column_title_gp = gpar(fontsize = 18),
    column_names_rot = 45,
    heatmap_legend_param = list(
      title_gp = gpar(fontsize = 12),
      labels_gp = gpar(fontsize = 12)
    ),
    row_split = factor(
      c(rep("Aggregate", 3), rep("Low", 4), rep("High", 4)),
      levels = c("Aggregate", "Low", "High")
    ),
    column_split = factor(
      c(rep("Aggregate", 3), rep("Low", 4), rep("High", 4)),
      levels = c("Aggregate", "Low", "High")
    )
  )
}

# Color scale: white (0) → steel blue (1)
col_fun <- colorRamp2(
  c(0, 0.1, 0.2, 0.3, 0.4, 0.5,
    0.8, 0.9, 1.0),
  c("#FFFFFF", "#F5FAFD", "#EEF6FB", "#D6EDF7", "#B8DEF0", "#89C4E1",
    "#1F6FAE", "#123F7A", "#08306B")
)

# Read the matrix from disk rather than relying on the in-memory object, so the
# figures re-render even when run_cross_model_validation is FALSE.
cross_group_model_performance <- read.csv(cross_model_performance_csv,
                                          stringsAsFactors = FALSE)

#Plot the figures
ht_opt(TITLE_PADDING = unit(-1.5, "mm"))

plot.acc      <- plot_cross_group_heatmap(cross_group_model_performance, "accuracy")
plot.sens     <- plot_cross_group_heatmap(cross_group_model_performance, "sensitivity")
plot.spec     <- plot_cross_group_heatmap(cross_group_model_performance, "specificity")
plot.f1       <- plot_cross_group_heatmap(cross_group_model_performance, "f1")

plot.acc_vals  <- plot_cross_group_heatmap(cross_group_model_performance, "accuracy", numbers = TRUE)
plot.sens_vals <- plot_cross_group_heatmap(cross_group_model_performance, "sensitivity", numbers = TRUE)
plot.spec_vals <- plot_cross_group_heatmap(cross_group_model_performance, "specificity", numbers = TRUE)
plot.f1_vals   <- plot_cross_group_heatmap(cross_group_model_performance, "f1", numbers = TRUE)

#Print the figures
heatmap.width <- 5.9
heatmap.height <- 5
#F1
pdf("results/preprint_figures/sPLS-DA_plots/conf_matrix/model_F1_heatmap.pdf", width = heatmap.width, height = heatmap.height, bg = "transparent")
draw(plot.f1, heatmap_legend_side = "right", padding = unit(c(2, 2, 2, 2), "mm"),
     background = "transparent")
dev.off()
pdf("results/preprint_figures/sPLS-DA_plots/conf_matrix/model_F1_heatmap_vals.pdf", width = heatmap.width, height = heatmap.height, bg = "transparent")
draw(plot.f1_vals, heatmap_legend_side = "right", padding = unit(c(2, 2, 2, 2), "mm"),
     background = "transparent")
dev.off()

#Accuracy
pdf("results/preprint_figures/sPLS-DA_plots/conf_matrix/model_acc_heatmap.pdf", width = heatmap.width, height = heatmap.height, bg = "transparent")
draw(plot.acc, heatmap_legend_side = "right", padding = unit(c(2, 2, 2, 2), "mm"),
     background = "transparent")
dev.off()
pdf("results/preprint_figures/sPLS-DA_plots/conf_matrix/model_acc_heatmap_vals.pdf", width = heatmap.width, height = heatmap.height, bg = "transparent")
draw(plot.acc_vals, heatmap_legend_side = "right", padding = unit(c(2, 2, 2, 2), "mm"),
     background = "transparent")
dev.off()

#Sensitivity
pdf("results/preprint_figures/sPLS-DA_plots/conf_matrix/model_sens_heatmap.pdf", width = heatmap.width, height = heatmap.height, bg = "transparent")
draw(plot.sens, heatmap_legend_side = "right", padding = unit(c(2, 2, 2, 2), "mm"),
     background = "transparent")
dev.off()
pdf("results/preprint_figures/sPLS-DA_plots/conf_matrix/model_sens_heatmap_vals.pdf", width = heatmap.width, height = heatmap.height, bg = "transparent")
draw(plot.sens_vals, heatmap_legend_side = "right", padding = unit(c(2, 2, 2, 2), "mm"),
     background = "transparent")
dev.off()

#Specificity
pdf("results/preprint_figures/sPLS-DA_plots/conf_matrix/model_speficificity_heatmap.pdf", width = heatmap.width, height = heatmap.height, bg = "transparent")
draw(plot.spec, heatmap_legend_side = "right", padding = unit(c(2, 2, 2, 2), "mm"),
     background = "transparent")
dev.off()
pdf("results/preprint_figures/sPLS-DA_plots/conf_matrix/model_speficificity_heatmap_vals.pdf", width = heatmap.width, height = heatmap.height, bg = "transparent")
draw(plot.spec_vals, heatmap_legend_side = "right", padding = unit(c(2, 2, 2, 2), "mm"),
     background = "transparent")
dev.off()

ht_opt(RESET = TRUE)


#END OF SCRIPT
