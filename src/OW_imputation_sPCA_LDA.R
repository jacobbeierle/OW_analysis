# OW_imputation_sPCA_LDA.R
# Main imputation and dimensionality-reduction pipeline for the opioid withdrawal paper
#
# Workflow:
#   1. Setup          — libraries, working directory, analysis parameters
#   2. Data import    — raw Nextflow output; filter to study observations
#   3. Mouse summary  — counts by strain/sex/condition; Venn diagram of overlap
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
library(VennDiagram)
library(RColorBrewer)
library(ComplexHeatmap)
library(circlize)

setwd("C:/Users/beierj/OneDrive - The Jackson Laboratory/Desktop/OW_preprint_analysis")

source("src/utils.R")

# NA-filtering QC thresholds. Retune the filter by editing these two values here;
# every call site reads them by name.
#
# A feature is imputed only where it is observed robustly enough for a median to
# mean anything. filter_na_summary() walks a cascade over every strain x tx cell:
#
#   1. more than 25% of the cell missing            -> discard the feature
#   2. else, something missing but < 3 measured     -> discard the feature
#   3. else                                         -> keep it, impute the NAs
#
# One cell hitting branch 1 or 2 removes the feature from this whole analysis
# group. Both thresholds are inclusive: exactly 25% missing, or exactly 3
# measured, is acceptable. Branch 2 only fires when something is actually
# missing -- the 3-observation floor protects the imputation median, so a cell
# with nothing to impute is never penalised for being small.
#
#   cell                                       branch -> feature
#   20 mice, 12 missing (60% NA, 8 measured)   1      -> DISCARDED (over 25%)
#   12 mice,  3 missing (25% NA, 9 measured)   3      -> kept, imputed
#    4 mice,  1 missing (25% NA, 3 measured)   3      -> kept, imputed (at both limits)
#    3 mice,  1 missing (33% NA, 2 measured)   1      -> DISCARDED (over 25%)
#    2 mice,  0 missing ( 0% NA, 2 measured)   3      -> kept, nothing to impute
na.max.pct.missing  <- 25   # branch 1 bar -> filter_na_summary(perc_missing = )
na.min.observations <- 3    # branch 2 bar -> filter_na_summary(min_n_not_na = )

# Minimum cumulative variance explained required before stopping sPCA component selection.
sPCA_var_goal <- .90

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

# Retain only Naive and low-chronic-dose mice; drop C3H/HeJ and unused columns.
data.nextflow.raw <- data.nextflow.raw %>%
  filter(tx == "Naive" | tx == "10-50_1/day") %>%
  filter( (inter_inj == 30 & tx == "Naive") | inter_inj == 120 ) %>%
  filter(strain != "C3H/HeJ") %>%
  dplyr::select(!x0:x149) %>%
  dplyr::select(!c(ll, inter_inj, file_name, pen_id, cohort))


# =============================================================================
# Mouse-Count Summary and Venn Diagram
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
# All Mice Baseline: sPCA 
# =============================================================================

# sPCA_sPLSDA_by_group() handles feature scaling, sPCA component selection,
# sPLS-DA fitting, scatter plots, and loading plots internally.
sPCA_all_mice_baseline <- sPCA_sPLSDA_by_group(data.nextflow.all_imputed |> filter(tx == "Naive"), obs_id_col = "network_filename", contrast_col = "strain",
                                      var_threshold = sPCA_var_goal , first_pheno_col = 6,
                                      sPLSDA_color_var = "strain", sPLSDA_color_palette = strain_delta.colors,
                                      spca_color_var = "strain", spca_color_palette = strain_delta.colors)

#sPCA figures
print_fixed_panel_size(sPCA_all_mice_baseline$fig_spca_scatter, "results/preprint_figures/sPCA_plots/all_mice_baseline_sPCA.pdf", sPCA.width, sPCA.height)
print_fixed_panel_size(sPCA_all_mice_baseline$fig_spca_explained_var, "results/preprint_figures/sPCA_plots/all_mice_baseline_PC_var_explained.pdf")
#sPCA tables
write.csv(sPCA_all_mice_baseline$df_spca_scores, "results/preprint_figures/sPCA_plots/all_mice_baseline_PC_values.csv", row.names = FALSE)
write.csv(sPCA_all_mice_baseline$df_spca_feature_loadings, "results/preprint_figures/sPCA_plots/all_mice_baseline_PC_feature_loadings.csv")


# =============================================================================
# All Mice: sPCA / sPLS-DA Models
# =============================================================================

# sPCA_sPLSDA_by_group() handles feature scaling, sPCA component selection,
# sPLS-DA fitting, scatter plots, and loading plots internally.
sPCA_all_mice <- sPCA_sPLSDA_by_group(data.nextflow.all_imputed, obs_id_col = "network_filename", contrast_col = "tx", other_metadata = "strain",
                                      var_threshold = sPCA_var_goal , first_pheno_col = 6,
                                      sPLSDA_color_var = "tx", sPLSDA_color_palette = withdrawal_colors,
                                      spca_color_var = "tx", spca_color_palette = withdrawal_colors)

all_mice_kfold <- kfold_splsda(sPCA_all_mice$model_sPLSDA, reference_group = "10-50_1/day",
                               group = data.nextflow.all_imputed$mouse_id)
all_mice_kfold$fig_conf_matrix <- all_mice_kfold$fig_conf_matrix +
  ggplot2::scale_x_discrete(limits = dose_order, labels = c("Naive" = "Baseline", "10-50_1/day" = "Withdrawal")) +
  ggplot2::scale_y_discrete(limits = rev(dose_order), labels = c("Naive" = "Baseline", "10-50_1/day" = "Withdrawal"))

#sPCA figures
print_fixed_panel_size(sPCA_all_mice$fig_spca_scatter, "results/preprint_figures/sPCA_plots/all_mice_sPCA.pdf", sPCA.width, sPCA.height)
print_fixed_panel_size(sPCA_all_mice$fig_spca_explained_var, "results/preprint_figures/sPCA_plots/all_mice_PC_var_explained.pdf")

#sPCA tables
write.csv(sPCA_all_mice$df_spca_scores, "results/preprint_figures/sPCA_plots/all_mice_PC_values.csv", row.names = FALSE)
write.csv(sPCA_all_mice$df_spca_feature_loadings, "results/preprint_figures/sPCA_plots/all_mice_PC_feature_loadings.csv")

#sPLS-DA figures
print_fixed_panel_size(sPCA_all_mice$fig_splsda_scatter, "results/preprint_figures/sPLS-DA_plots/all_mice_tx_sPLS-DA.pdf", sPLSDA.width, sPLSDA.height)
print_fixed_panel_size(sPCA_all_mice$fig_splsda_ld1_loadings, "results/preprint_figures/sPLS-DA_plots/all_mice_tx_sPLS-DA_comp1_loadings.pdf", width = 20)
#sPLS-DA tables
write.csv(sPCA_all_mice$df_splsda_scores, "results/preprint_figures/sPLS-DA_plots/all_mice_sPLS-DA_values.csv")
write.csv(sPCA_all_mice$df_splsda_loadings, "results/preprint_figures/sPLS-DA_plots/all_mice_sPLS-DA_feature_loadings.csv")
#Kfold confusion matrix
print_fixed_panel_size(all_mice_kfold$fig_conf_matrix, "results/preprint_figures/sPLS-DA_plots/conf_matrix/all_mice_sPLS-DA_conf_matrix.pdf", 3, 3)
write.csv(all_mice_kfold$performance_summary, "results/preprint_figures/sPLS-DA_plots/conf_matrix/all_mice_sPLS-DA_kfold_summary.csv", row.names = FALSE)


# =============================================================================
# Strain-Specific: Imputation and sPCA / sPLS-DA Models
# =============================================================================

# For each strain the NA filter and imputation are re-run on the strain subset
# independently, so that the feature set and imputed values reflect that strain's
# own missing-data pattern rather than the full cohort's.

strains<- data.frame(
  strains = unique(data.nextflow.raw$strain)
)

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
  data.nextflow.strain_specific_imputed <- median_imputation_by_strain_and_tx(data.nextflow.strain_specific)
  write.csv(data.nextflow.strain_specific_imputed, paste0("results/", clean_strain, "_imputed.csv"), row.names = FALSE)

  #Complete missing BL data, then median impute by strain and tx
  data.nextflow.strain_specific_completed_imputed <- complete_and_impute(data.nextflow.strain_specific, "mouse_id", "tx",
                                                             group_cols = c("tx"),
                                                             value_cols = c(6:ncol(data.nextflow.strain_specific) ) )
  write.csv(data.nextflow.strain_specific_completed_imputed, paste0("results/", clean_strain, "_imputed_completed.csv"), row.names = FALSE)

  # Run sPCA / sPLS-DA for this strain
  sPCA_strain_specific <- sPCA_sPLSDA_by_group(data.nextflow.strain_specific_imputed, obs_id_col = "network_filename", contrast_col = "tx", other_metadata = "strain",
                                                          var_threshold = sPCA_var_goal , first_pheno_col = 6,
                                                          spca_color_var = "tx", spca_color_palette = withdrawal_colors,
                                                          sPLSDA_color_var = "tx", sPLSDA_color_palette = withdrawal_colors)


  strain_specific_kfold <- kfold_splsda(sPCA_strain_specific$model_sPLSDA, reference_group = "10-50_1/day",
                                        group = data.nextflow.strain_specific_imputed$mouse_id)
  strain_specific_kfold$fig_conf_matrix <- strain_specific_kfold$fig_conf_matrix +
    ggplot2::scale_x_discrete(limits = dose_order, labels = c("Naive" = "Baseline", "10-50_1/day" = "Withdrawal")) +
    ggplot2::scale_y_discrete(limits = rev(dose_order), labels = c("Naive" = "Baseline", "10-50_1/day" = "Withdrawal"))

  #sPCA figures
  print_fixed_panel_size(sPCA_strain_specific$fig_spca_scatter, paste0("results/preprint_figures/sPCA_plots/strain_specific/", clean_strain, "_sPCA.pdf"), sPCA.width, sPCA.height)
  print_fixed_panel_size(sPCA_strain_specific$fig_spca_explained_var, paste0("results/preprint_figures/sPCA_plots/strain_specific/", clean_strain, "_PC_var_explained.pdf"))
  #sPCA tables
  write.csv(sPCA_strain_specific$df_spca_scores, paste0("results/preprint_figures/sPCA_plots/strain_specific/", clean_strain, "_PC_values.csv"), row.names = FALSE)
  write.csv(sPCA_strain_specific$df_spca_feature_loadings, paste0("results/preprint_figures/sPCA_plots/strain_specific/", clean_strain, "_PC_feature_loadings.csv"))

  #sPLS-DA figures
  print_fixed_panel_size(sPCA_strain_specific$fig_splsda_scatter, paste0("results/preprint_figures/sPLS-DA_plots/strain_specific/", clean_strain, "_tx_sPLS-DA.pdf"), sPLSDA.width, sPLSDA.height)
  print_fixed_panel_size(sPCA_strain_specific$fig_splsda_ld1_loadings, paste0("results/preprint_figures/sPLS-DA_plots/strain_specific/", clean_strain, "_tx_sPLS-DA_comp1_loadings.pdf"), width = 20)
  #sPLS-DA tables
  write.csv(sPCA_strain_specific$df_splsda_scores, paste0("results/preprint_figures/sPLS-DA_plots/strain_specific/", clean_strain, "_sPLS-DA_values.csv"))
  write.csv(sPCA_strain_specific$df_splsda_loadings,  paste0("results/preprint_figures/sPLS-DA_plots/strain_specific/", clean_strain, "_sPLS-DA_feature_loadings.csv"))
  #Kfold confusion matrix
  print_fixed_panel_size(strain_specific_kfold$fig_conf_matrix, paste0("results/preprint_figures/sPLS-DA_plots/conf_matrix/", clean_strain,"_sPLS-DA_conf_matrix.pdf"), 3, 3)
  write.csv(strain_specific_kfold$performance_summary, paste0("results/preprint_figures/sPLS-DA_plots/conf_matrix/", clean_strain,"_sPLS-DA_kfold_summary.csv"), row.names = FALSE)

}


# =============================================================================
# Delta Values: sPCA / sPLS-DA Models
# =============================================================================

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
    strain == "NOD/ShiLtJ" ~ "High",
    strain == "SWR/J" ~ "High"
  )) %>%
  relocate(locomotion, activity)

#sPCA and sPLSDAs for delta values, colored by strain
sPCA_strain_deltas <- sPCA_sPLSDA_by_group(data.nextflow.all_mouse_imputed_completed_deltas.with_activity,
                                           obs_id_col = "mouse_id", contrast_col = "activity", other_metadata = "strain", include_legend = FALSE,
                                           var_threshold = sPCA_var_goal , first_pheno_col = 6,
                                           spca_color_var = "strain", spca_color_palette = strain_delta.colors,
                                           sPLSDA_color_var = "strain", sPLSDA_color_palette = strain_delta.colors,
                                           )
delta_high_low_kfold <- kfold_splsda(sPCA_strain_deltas$model_sPLSDA, reference_group = "Low",
                                     group = data.nextflow.all_mouse_imputed_completed_deltas.with_activity$mouse_id)

#sPCA figures
print_fixed_panel_size(sPCA_strain_deltas$fig_spca_scatter, "results/preprint_figures/sPCA_plots/deltas/all_mice_sPCA.pdf", sPCA.width, sPCA.height)
print_fixed_panel_size(sPCA_strain_deltas$fig_spca_explained_var, "results/preprint_figures/sPCA_plots/deltas/all_mice_PC_var_explained.pdf")
print_fixed_panel_size(sPCA_strain_deltas$fig_splsda_ld1_loadings, "results/preprint_figures/sPCA_plots/deltas/all_mice_PC1_loadings.pdf", width = 20)
# Top 20 PC2 loadings (selected by |loading|, plotted as signed loading).
# Styled to match fig_splsda_ld1_loadings.
fig_spca_pc2_loadings <- sPCA_strain_deltas$df_spca_feature_loadings |>
  as.data.frame() |>
  tibble::rownames_to_column(var = "Feature") |>
  dplyr::slice_max(order_by = abs(PC2), n = 20) |>
  dplyr::arrange(dplyr::desc(PC2)) |>
  dplyr::mutate(Feature = factor(Feature, levels = Feature)) |>
  ggplot2::ggplot(ggplot2::aes(x = Feature, y = PC2)) +
  ggplot2::geom_bar(stat = "identity", color = "black") +
  ggplot2::theme_classic(base_size = 12) +
  ggplot2::labs(x = "Feature", y = "Loading") +
  ggplot2::theme(axis.text.x  = ggplot2::element_text(angle = 90, hjust = 1, vjust = 0.5),
                 axis.title.x = ggplot2::element_text(size = 14),
                 axis.title.y = ggplot2::element_text(size = 14))
print_fixed_panel_size(fig_spca_pc2_loadings, "results/preprint_figures/sPCA_plots/deltas/all_mice_PC2_top20_loadings.pdf", width = 20)
#sPCA tables
write.csv(sPCA_strain_deltas$df_spca_scores, "results/preprint_figures/sPCA_plots/deltas/all_mice_PC_values.csv", row.names = FALSE)
write.csv(sPCA_strain_deltas$df_spca_feature_loadings, "results/preprint_figures/sPCA_plots/deltas/all_mice_PC_feature_loadings.csv")

#sPLS-DA figures
print_fixed_panel_size(sPCA_strain_deltas$fig_splsda_scatter, "results/preprint_figures/sPLS-DA_plots/deltas/all_mice_activity_sPLS-DA.pdf", sPLSDA.width, sPLSDA.height)
print_fixed_panel_size(sPCA_strain_deltas$fig_splsda_ld1_loadings, "results/preprint_figures/sPLS-DA_plots/deltas/all_mice_activity_sPLS-DA_LD1_loadings.pdf", width = 20)
#sPLS-DA tables
write.csv(sPCA_strain_deltas$df_splsda_scores, "results/preprint_figures/sPLS-DA_plots/deltas/all_mice_LD_values.csv")
write.csv(sPCA_strain_deltas$df_splsda_loadings, "results/preprint_figures/sPLS-DA_plots/deltas/all_mice_LD_feature_loadings.csv")
#Kfold confusion matrix
print_fixed_panel_size(delta_high_low_kfold$fig_conf_matrix, "results/preprint_figures/sPLS-DA_plots/conf_matrix/delta_high_low_sPLS-DA_conf_matrix.pdf", 3, 3)
write.csv(delta_high_low_kfold$performance_summary, "results/preprint_figures/sPLS-DA_plots/conf_matrix/delta_high_low_kfold_summary.csv", row.names = FALSE)

# sPCA and sPLS-DA for delta values, colored by continuous locomotion score (with legend)
sPCA_strain_deltas_activity <- sPCA_sPLSDA_by_group(data.nextflow.all_mouse_imputed_completed_deltas.with_activity,
                                                    obs_id_col = "mouse_id", contrast_col = "activity", other_metadata = "strain", include_legend = TRUE,
                                                    var_threshold = sPCA_var_goal , first_pheno_col = 6,
                                                    spca_color_var = "locomotion", spca_color_palette = strain_delta_loco.colors,
                                                    sPLSDA_color_var = "activity", sPLSDA_color_palette = strain_delta_loco_sPLSDA.colors,
                                                    )
# Change legend title AND value labels
p <- sPCA_strain_deltas_activity$fig_spca_scatter +
  ggplot2::scale_color_gradientn(
    name   = "Baseline \nLocomotion",
    colors = strain_delta_loco.colors,
    breaks = c(400, 200, 25),
    labels = c("400","200", "25")
  ) +
  theme(legend.title = element_text(size = rel(.95)))

#sPCA figures
print_fixed_panel_size(p, "results/preprint_figures/sPCA_plots/deltas/all_mice_sPCA_loco_color.pdf", sPCA.width, sPCA.height)

# sPCA and sPLS-DA for delta values, colored by activity group (no legend)
sPCA_strain_deltas_activity <- sPCA_sPLSDA_by_group(data.nextflow.all_mouse_imputed_completed_deltas.with_activity,
                                                     obs_id_col = "mouse_id", contrast_col = "activity", other_metadata = "strain",
                                                     var_threshold = sPCA_var_goal , first_pheno_col = 6,
                                                     spca_color_var = "locomotion", spca_color_palette = strain_delta_loco.colors,
                                                     sPLSDA_color_var = "activity", sPLSDA_color_palette = strain_delta_loco_sPLSDA.colors
                                                    )
#sPLSDA figures
print_fixed_panel_size(sPCA_strain_deltas_activity$fig_splsda_scatter, "results/preprint_figures/sPLS-DA_plots/deltas/all_mice_activity_sPLSDA_loco_color.pdf", sPLSDA.width, sPLSDA.height)


# =============================================================================
# Activity-Group Models: High and Low Activity Strains
# =============================================================================

# Add activity label to the imputed (non-delta) dataset for subgroup modelling.
data.nextflow.all_imputed.with_activity <- data.nextflow.all_imputed |>   mutate(activity = case_when(
    strain == "129S1/SvImJ" ~ "Low",
    strain == "A/J" ~ "Low",
    strain == "AKR/J" ~ "Low",
    strain == "BALB/cJ" ~ "Low",
    strain == "C57BL/6J" ~ "High",
    strain == "CAST/EiJ" ~ "High",
    strain == "DBA/2J" ~ "High",
    strain == "NOD/ShiLtJ" ~ "High",
    strain == "SWR/J" ~ "High"
  )) %>%
  relocate(activity)

# --- High activity strains ---
high_activity_df <- data.nextflow.all_imputed.with_activity |> filter(activity == "High")
sPCA_high_activity_mice <- sPCA_sPLSDA_by_group(high_activity_df,
                                                 obs_id_col = "network_filename", contrast_col = "tx", other_metadata = "strain",
                                                 var_threshold = sPCA_var_goal , first_pheno_col = 7,
                                                 spca_color_var = "tx", spca_color_palette = withdrawal_colors,
                                                 sPLSDA_color_var = "tx", sPLSDA_color_palette = withdrawal_colors)
high_activity_kfold <- kfold_splsda(sPCA_high_activity_mice$model_sPLSDA, reference_group = "10-50_1/day",
                                    group = high_activity_df$mouse_id)
high_activity_kfold$fig_conf_matrix <- high_activity_kfold$fig_conf_matrix +
  ggplot2::scale_x_discrete(limits = dose_order, labels = c("Naive" = "Baseline", "10-50_1/day" = "Withdrawal")) +
  ggplot2::scale_y_discrete(limits = rev(dose_order), labels = c("Naive" = "Baseline", "10-50_1/day" = "Withdrawal"))

#sPCA figures
print_fixed_panel_size(sPCA_high_activity_mice$fig_spca_scatter, "results/preprint_figures/sPCA_plots/high_activity_mice_sPCA.pdf", sPCA.width, sPCA.height)
print_fixed_panel_size(sPCA_high_activity_mice$fig_spca_explained_var, "results/preprint_figures/sPCA_plots/high_activity_mice_PC_var_explained.pdf")
#sPCA tables
write.csv(sPCA_high_activity_mice$df_spca_scores, "results/preprint_figures/sPCA_plots/high_activity_mice_PC_values.csv", row.names = FALSE)
write.csv(sPCA_high_activity_mice$df_spca_feature_loadings, "results/preprint_figures/sPCA_plots/high_activity_mice_PC_feature_loadings.csv")

#sPLS-DA figures
print_fixed_panel_size(sPCA_high_activity_mice$fig_splsda_scatter, "results/preprint_figures/sPLS-DA_plots/high_activity_mice_tx_sPLS-DA.pdf", sPLSDA.width, sPLSDA.height)
print_fixed_panel_size(sPCA_high_activity_mice$fig_splsda_ld1_loadings, "results/preprint_figures/sPLS-DA_plots/high_activity_mice_tx_sPLS-DA_LD1_loadings.pdf", width = 20)
#sPLS-DA tables
write.csv(sPCA_high_activity_mice$df_splsda_scores, "results/preprint_figures/sPLS-DA_plots/high_activity_mice_LD_values.csv")
write.csv(sPCA_high_activity_mice$df_splsda_loadings, "results/preprint_figures/sPLS-DA_plots/high_activity_mice_LD_feature_loadings.csv")
#Kfold confusion matrix
print_fixed_panel_size(high_activity_kfold$fig_conf_matrix, "results/preprint_figures/sPLS-DA_plots/conf_matrix/high_activity_sPLS-DA_conf_matrix.pdf", 3, 3)
write.csv(high_activity_kfold$performance_summary, "results/preprint_figures/sPLS-DA_plots/conf_matrix/high_activity_sPLS-DA_kfold_summary.csv", row.names = FALSE)

# --- Low activity strains ---
low_activity_df <- data.nextflow.all_imputed.with_activity |> filter(activity == "Low")
sPCA_low_activity_mice <- sPCA_sPLSDA_by_group(low_activity_df,
                                             obs_id_col = "network_filename", contrast_col = "tx", other_metadata = "strain",
                                             var_threshold = sPCA_var_goal , first_pheno_col = 7,
                                             spca_color_var = "tx", spca_color_palette = withdrawal_colors,
                                             sPLSDA_color_var = "tx", sPLSDA_color_palette = withdrawal_colors)

low_activity_kfold <- kfold_splsda(sPCA_low_activity_mice$model_sPLSDA, reference_group = "10-50_1/day",
                                   group = low_activity_df$mouse_id)
low_activity_kfold$fig_conf_matrix <- low_activity_kfold$fig_conf_matrix +
  ggplot2::scale_x_discrete(limits = dose_order, labels = c("Naive" = "Baseline", "10-50_1/day" = "Withdrawal")) +
  ggplot2::scale_y_discrete(limits = rev(dose_order), labels = c("Naive" = "Baseline", "10-50_1/day" = "Withdrawal"))

#sPCA figures
print_fixed_panel_size(sPCA_low_activity_mice$fig_spca_scatter, "results/preprint_figures/sPCA_plots/low_activity_mice_sPCA.pdf", sPCA.width, sPCA.height)
print_fixed_panel_size(sPCA_low_activity_mice$fig_spca_explained_var, "results/preprint_figures/sPCA_plots/low_activity_mice_PC_var_explained.pdf")
#sPCA tables
write.csv(sPCA_low_activity_mice$df_spca_scores, "results/preprint_figures/sPCA_plots/low_activity_mice_PC_values.csv", row.names = FALSE)
write.csv(sPCA_low_activity_mice$df_spca_feature_loadings, "results/preprint_figures/sPCA_plots/low_activity_mice_PC_feature_loadings.csv")

#sPLSDA figures
print_fixed_panel_size(sPCA_low_activity_mice$fig_splsda_scatter, "results/preprint_figures/sPLS-DA_plots/low_activity_mice_tx_sPLS-DA.pdf", sPLSDA.width, sPLSDA.height)
print_fixed_panel_size(sPCA_low_activity_mice$fig_splsda_ld1_loadings, "results/preprint_figures/sPLS-DA_plots/low_activity_mice_tx_sPLS-DA_LD1_loadings.pdf", width = 20)
#sPLSDA tables
write.csv(sPCA_low_activity_mice$df_splsda_scores, "results/preprint_figures/sPLS-DA_plots/low_activity_mice_LD_values.csv")
write.csv(sPCA_low_activity_mice$df_splsda_loadings, "results/preprint_figures/sPLS-DA_plots/low_activity_mice_LD_feature_loadings.csv")
#Kfold confusion matrix
print_fixed_panel_size(low_activity_kfold$fig_conf_matrix, "results/preprint_figures/sPLS-DA_plots/conf_matrix/low_activity_sPLS-DA_conf_matrix.pdf", 3, 3)
write.csv(low_activity_kfold$performance_summary, "results/preprint_figures/sPLS-DA_plots/conf_matrix/low_activity_sPLS-DA_kfold_summary.csv", row.names = FALSE)


# =============================================================================
# All-Mouse sPLS-DA: Treatment as Shape, Strain as Colour
# =============================================================================

sPCA_all_mice.tx_shape_strain_color_sPLSDA <- sPCA_sPLSDA_by_group(data.nextflow.all_imputed, obs_id_col = "network_filename", contrast_col = "tx", other_metadata = "strain",
                                   var_threshold = sPCA_var_goal , first_pheno_col = 6,
                                   spca_color_var = "tx", spca_color_palette = withdrawal_colors,
                                   sPLSDA_color_var = "strain", sPLSDA_color_palette = strain_delta.colors,
                                   sPLSDA_shape_var = "tx", sPLSDA_shape_values = tx_shapes)

#sPLSDA figures
print_fixed_panel_size(sPCA_all_mice.tx_shape_strain_color_sPLSDA$fig_splsda_scatter,
                       "results/preprint_figures/sPLS-DA_plots/all_mice_tx_sPLS-DA_strain_color_tx_shape.pdf", sPLSDA.width, sPLSDA.height)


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

# Off-diagonal cells fit a fresh sPLS-DA per (model_group, test_group) pair
# using the most generous feature set possible:
#   - passes the NA threshold in the model group
#   - passes the NA threshold in the test group
#   - non-zero variance in the model group (enforced by sPCA_sPLSDA_by_group)
# Diagonal cells use pre-computed k-fold CV metrics from the compiled CSV.
#
# Off-diagonal cells are routed to avoid data leakage where model and test
# groups share mice (see fit_and_predict / is_exception1 below):
#   - Exception 1 (model group contains the test group): k-fold CV that
#     withholds only the test mice from training (fit_pair_model_kfold).
#   - Exception 2 (test group contains the model's training mice) and disjoint
#     pairs: train on the full model group, predict the test group with the
#     model's own training mice excluded (fit_pair_model).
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

# Metadata columns expected by sPCA_sPLSDA_by_group(). The feature columns must
# come after metadata in the data frame so that first_pheno_col is correct.
meta_cols <- c("mouse_id", "sex", "tx", "strain", "network_filename")

# -----------------------------------------------------------------------------
# Model fitting / projection helpers
#
# Every off-diagonal path (Exception 1, Exception 2, and disjoint) fits an
# sPLS-DA on train_imputed and predicts test_imputed in the training z-score
# space. Alongside the actual vs predicted tx labels, these helpers return the
# component coordinates needed to draw the cross-model projection figures.
#
# Coordinates come from the model's latent variates -- fit_model$variates$X for
# training rows, predict()$variates for test rows -- NOT from X %*% loadings,
# which is how sPCA_sPLSDA_by_group builds its own score tables. Only the
# variate space is the space centroids.dist classifies in. Component 1 is
# identical under both conventions; component 2 differs because mixOmics
# deflates X between components.
# -----------------------------------------------------------------------------

# Fit the pair's sPLS-DA. Argument list matches every other model in this script.
fit_group_model <- function(train_imputed) {
  first_pheno_col <- length(intersect(meta_cols, colnames(train_imputed))) + 1

  sPCA_fit <- sPCA_sPLSDA_by_group(
    train_imputed,
    obs_id_col       = "network_filename",
    contrast_col     = "tx",
    other_metadata   = "strain",
    var_threshold    = sPCA_var_goal,
    first_pheno_col  = first_pheno_col,
    sPLSDA_color_var = "tx", sPLSDA_color_palette = withdrawal_colors,
    spca_color_var   = "tx", spca_color_palette   = withdrawal_colors
  )

  sPCA_fit$model_sPLSDA
}

# Attach mouse metadata to a comp1 / comp2 score matrix. `meta_df` supplies the
# rows, in the same order the scores were computed in.
score_df <- function(score_mat, meta_df) {
  data.frame(
    comp1    = as.numeric(score_mat[, 1]),
    comp2    = as.numeric(score_mat[, 2]),
    mouse_id = meta_df$mouse_id,
    strain   = as.character(meta_df$strain),
    tx       = as.character(meta_df$tx),
    stringsAsFactors = FALSE
  )
}

# The model group's own position in its latent space. sPCA_sPLSDA_by_group drops
# columns but never rows, so variates rows align with train_imputed rows.
train_score_df <- function(fit_model, train_imputed) {
  score_df(fit_model$variates$X, train_imputed)
}

# Class centroids in the model's variate space -- the X marks the test group is
# classified against. This reproduces mixOmics' own definition (centroids.dist
# uses the class-wise column means of the training variates).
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

# Project test_imputed into fit_model's space and classify it. `train_imputed`
# supplies the raw feature means / SDs defining that space.
predict_into <- function(fit_model, train_imputed, test_imputed) {
  # Features that survived NA + zero-var filters (what the model was fit on)
  feats_in_model <- colnames(fit_model$X)

  # Training-set scaling parameters
  train_feat_mat <- train_imputed[, feats_in_model, drop = FALSE]
  tr_center <- vapply(train_feat_mat, function(x) mean(x,    na.rm = TRUE), numeric(1))
  tr_sd     <- vapply(train_feat_mat, function(x) stats::sd(x, na.rm = TRUE), numeric(1))

  # Z-score test features in the training space
  test_feat_mat <- test_imputed[, feats_in_model, drop = FALSE]
  test_scaled <- as.data.frame(
    mapply(function(x, m, s) (x - m) / s,
           test_feat_mat, tr_center, tr_sd, SIMPLIFY = FALSE)
  )

  pred         <- predict(fit_model, newdata = test_scaled)
  pred_classes <- pred$class$centroids.dist[, 2]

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
    scores = score_df(pred$variates, test_imputed)
  )
}

# Fit on train_imputed, predict test_imputed, and return both the labels and the
# three layers of the projection figure (model group, test group, centroids).
fit_and_predict <- function(train_imputed, test_imputed) {
  fit_model <- fit_group_model(train_imputed)
  projected <- predict_into(fit_model, train_imputed, test_imputed)

  list(
    preds        = projected$preds,
    model_scores = train_score_df(fit_model, train_imputed),
    test_scores  = projected$scores,
    centroids    = centroid_df(fit_model)
  )
}

# PLS component signs are arbitrary, so two fits of nearly the same data can
# differ by a reflection. Compare each fold's loading vector to the reference
# fit's over their shared features and return +1 / -1 per component. A dot
# product, not a correlation: sparse loadings are not mean-centred.
align_signs <- function(fold_loadings, ref_loadings, ncomp = 2L) {
  common <- intersect(rownames(fold_loadings), rownames(ref_loadings))

  vapply(seq_len(ncomp), function(h) {
    if (sum(fold_loadings[common, h] * ref_loadings[common, h]) < 0) -1 else 1
  }, numeric(1))
}

# Multiply a comp1 / comp2 data frame by a per-component sign vector.
apply_signs <- function(df, flip) {
  df$comp1 <- df$comp1 * flip[1]
  df$comp2 <- df$comp2 * flip[2]
  df
}

# Compute the cell's accuracy / sensitivity / specificity / F1 from pooled
# actual vs predicted tx labels, with "10-50_1/day" (withdrawal) as positive.
cell_metrics <- function(model_name, test_name, actual, predicted) {
  tx_levels <- levels(as.factor(actual))
  cm <- caret::confusionMatrix(
    positive = "10-50_1/day",
    factor(predicted, levels = tx_levels),
    factor(actual,    levels = tx_levels)
  )
  data.frame(
    model       = model_name,
    strain      = test_name,
    accuracy    = cm[["overall"]][["Accuracy"]],
    sensitivity = cm$byClass["Sensitivity"],
    specificity = cm$byClass["Specificity"],
    f1          = cm$byClass["F1"]
  )
}

# Strains whose mice trained a given model. Used to exclude those mice from an
# aggregate test set so a model is never scored on a mouse it trained on.
model_strains <- function(model_name) {
  switch(model_name,
    "All"  = unique(as.character(data.nextflow.raw$strain)),
    "High" = high_strains,
    "Low"  = low_strains,
    model_name
  )
}

# TRUE for off-diagonal cells where the model group is a strict superset of the
# test group (the model would otherwise train on the mice it is scored on):
#   All  model x any other group
#   High model x an individual high-activity strain
#   Low  model x an individual low-activity strain
is_exception1 <- function(model_name, test_name) {
  (model_name == "All") ||
  (model_name == "High" && test_name %in% high_strains) ||
  (model_name == "Low"  && test_name %in% low_strains)
}

# Off-diagonal (non-Exception-1) cell: train on the full model group, predict
# the test group with the model's own training mice removed. The removal is a
# no-op for genuinely disjoint groups and drops the overlap for Exception-2
# cells (e.g. High model x All test set -> tested only on Low mice).
#
# Note for the projection figures: because of that removal, an Exception-2 cell
# plots fewer test mice than the test group's name implies (High model x All
# test shows only the Low mice).
fit_pair_model <- function(model_name, test_name) {
  feat_set <- intersect(na_pass_per_group[[model_name]],
                        na_pass_per_group[[test_name]])

  train_imputed <- get_group_data(model_name) |>
    dplyr::select(dplyr::any_of(meta_cols), dplyr::all_of(feat_set)) |>
    median_imputation_by_strain_and_tx()

  test_imputed <- get_group_data(test_name) |>
    dplyr::filter(!strain %in% model_strains(model_name)) |>
    dplyr::select(dplyr::any_of(meta_cols), dplyr::all_of(feat_set)) |>
    median_imputation_by_strain_and_tx()

  fit_and_predict(train_imputed, test_imputed)
}

# Exception-1 cell: the test group is contained in the model group. Run k-fold
# CV that withholds only the test-group mice from training, so each test mouse
# is classified by a model retrained on the rest of the aggregate (all non-test
# mice are always retained, keeping the model representative of the aggregate).
# Predictions are pooled across folds, then scored like any off-diagonal cell.
#
# For the projection figure the k folds pose a problem: each fold has its own
# component space. Every test mouse is therefore plotted at the score from the
# fold model that actually classified it, sign-aligned to a reference fit on the
# full model group (see align_signs). The reference fit also supplies the
# background layer and never classifies anything, so it adds no leakage.
fit_pair_model_kfold <- function(model_name, test_name, k_folds = 10L, seed = 42L) {
  feat_set <- intersect(na_pass_per_group[[model_name]],
                        na_pass_per_group[[test_name]])

  model_imputed <- get_group_data(model_name) |>
    dplyr::select(dplyr::any_of(meta_cols), dplyr::all_of(feat_set)) |>
    median_imputation_by_strain_and_tx()

  # Imputation is per strain x tx median, so the test subgroup's imputed values
  # match what they are inside the full model group (same strains, same medians).
  test_imputed <- get_group_data(test_name) |>
    dplyr::select(dplyr::any_of(meta_cols), dplyr::all_of(feat_set)) |>
    median_imputation_by_strain_and_tx()

  # Reference fit: sets the sign convention every fold is aligned to, and its
  # training scores are the figure's background. The test group's own mice are
  # dropped from that background so no mouse is drawn twice (once as a faint
  # model-group triangle, once as a test-group circle).
  ref_model  <- fit_group_model(model_imputed)
  ref_scores <- train_score_df(ref_model, model_imputed) |>
    dplyr::filter(!mouse_id %in% unique(test_imputed$mouse_id))

  # Subject-grouped folds over the held-out test mice (keyed by mouse_id), so a
  # mouse's baseline and withdrawal rows always fall in the same fold.
  fold_ids <- assign_folds_by_group(test_imputed$mouse_id, k_folds = k_folds, seed = seed)

  pooled           <- NULL
  pooled_test      <- NULL
  pooled_centroids <- NULL
  for (f in sort(unique(fold_ids))) {
    hold_mice <- unique(test_imputed$mouse_id[fold_ids == f])

    train_fold <- model_imputed |>
      dplyr::filter(!mouse_id %in% hold_mice)
    test_fold <- test_imputed |>
      dplyr::filter(mouse_id %in% hold_mice)

    fold_model <- fit_group_model(train_fold)
    fold_pred  <- predict_into(fold_model, train_fold, test_fold)

    flip <- align_signs(fold_model$loadings$X, ref_model$loadings$X)

    pooled           <- rbind(pooled, fold_pred$preds)
    pooled_test      <- rbind(pooled_test, apply_signs(fold_pred$scores, flip))
    pooled_centroids <- rbind(pooled_centroids,
                              apply_signs(centroid_df(fold_model), flip))
  }

  # Each fold classifies against its own centroids; the figure shows their mean.
  centroids <- pooled_centroids |>
    dplyr::group_by(tx) |>
    dplyr::summarise(comp1 = mean(comp1), comp2 = mean(comp2), .groups = "drop") |>
    as.data.frame()

  list(
    preds        = pooled,
    model_scores = ref_scores,
    test_scores  = pooled_test,
    centroids    = centroids
  )
}


# Directory-safe group name ("129S1/SvImJ" -> "129S1SvImJ"); matches clean_strain
# used by the strain-specific figure section above.
clean_group <- function(group_name) gsub("/", "", group_name)

# Root for the cross-model projection figures, one subdirectory per model group.
projection_dir <- "results/preprint_figures/sPLS-DA_plots/cross_model_projections"


cross_group_model_performance <- NULL

for (model_name in all_groups) {
  model.loop <- NULL

  for (test_name in all_groups) {

    if (test_name == model_name) {
      # Diagonal: pre-computed k-fold CV (no data leakage)
      self_row <- loocv_self_lookup[[ loocv_key(model_name) ]]
      model.acc <- data.frame(
        model       = model_name,
        strain      = test_name,
        accuracy    = self_row$accuracy,
        sensitivity = self_row$recall,
        specificity = self_row$specificity,
        f1          = self_row$f_beta
      )

      # No projection figure: the diagonal's sPLS-DA scatter already exists
      # under sPLS-DA_plots/ (all_mice, high/low_activity, strain_specific/).
    } else {
      if (is_exception1(model_name, test_name)) {
        # Exception 1: model group contains the test group. Withhold the test
        # mice via k-fold so the model never trains on the mice it is scored on.
        res <- fit_pair_model_kfold(model_name, test_name)
      } else {
        # Off-diagonal (Exception 2 + disjoint): train on the full model group,
        # predict the test group with the model's own training mice excluded.
        res <- fit_pair_model(model_name, test_name)
      }

      model.acc <- cell_metrics(model_name, test_name,
                                res$preds$actual, res$preds$predicted)

      # Projection figure for this cell: the test group (solid circles) placed in
      # the model's 2-component space, the model's own mice behind it (translucent
      # triangles), and X marks on the centroids that assigned the labels above.
      out_dir <- file.path(projection_dir, clean_group(model_name))
      dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

      print_fixed_panel_size(
        plot_cross_model_projection(res$model_scores, res$test_scores, res$centroids),
        file.path(out_dir, paste0(clean_group(test_name), "_projected_to_",
                                  clean_group(model_name), ".pdf")),
        sPLSDA.width, sPLSDA.height
      )
    }

    model.loop <- if (is.null(model.loop)) model.acc else rbind(model.loop, model.acc)
  }

  cross_group_model_performance <- if (is.null(cross_group_model_performance)) {
    model.loop
  } else {
    rbind(cross_group_model_performance, model.loop)
  }
}

write.csv(cross_group_model_performance,
          "results/preprint_figures/sPLS-DA_plots/conf_matrix/cross_group_model_performance.csv",
          row.names = FALSE)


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
      c(rep("Aggregate", 3), rep("Low", 4), rep("High", 5)),
      levels = c("Aggregate", "Low", "High")
    ),
    column_split = factor(
      c(rep("Aggregate", 3), rep("Low", 4), rep("High", 5)),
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
draw(plot.f1, heatmap_legend_side = "right", padding = unit(c(2, 2, 2, 2), "mm"))
dev.off()
pdf("results/preprint_figures/sPLS-DA_plots/conf_matrix/model_F1_heatmap_vals.pdf", width = heatmap.width, height = heatmap.height, bg = "transparent")
draw(plot.f1_vals, heatmap_legend_side = "right", padding = unit(c(2, 2, 2, 2), "mm"))
dev.off()

#Accuracy
pdf("results/preprint_figures/sPLS-DA_plots/conf_matrix/model_acc_heatmap.pdf", width = heatmap.width, height = heatmap.height, bg = "transparent")
draw(plot.acc, heatmap_legend_side = "right", padding = unit(c(2, 2, 2, 2), "mm"))
dev.off()
pdf("results/preprint_figures/sPLS-DA_plots/conf_matrix/model_acc_heatmap_vals.pdf", width = heatmap.width, height = heatmap.height, bg = "transparent")
draw(plot.acc_vals, heatmap_legend_side = "right", padding = unit(c(2, 2, 2, 2), "mm"))
dev.off()

#Sensitivity
pdf("results/preprint_figures/sPLS-DA_plots/conf_matrix/model_sens_heatmap.pdf", width = heatmap.width, height = heatmap.height, bg = "transparent")
draw(plot.sens, heatmap_legend_side = "right", padding = unit(c(2, 2, 2, 2), "mm"))
dev.off()
pdf("results/preprint_figures/sPLS-DA_plots/conf_matrix/model_sens_heatmap_vals.pdf", width = heatmap.width, height = heatmap.height, bg = "transparent")
draw(plot.sens_vals, heatmap_legend_side = "right", padding = unit(c(2, 2, 2, 2), "mm"))
dev.off()

#Specificity
pdf("results/preprint_figures/sPLS-DA_plots/conf_matrix/model_speficificity_heatmap.pdf", width = heatmap.width, height = heatmap.height, bg = "transparent")
draw(plot.spec, heatmap_legend_side = "right", padding = unit(c(2, 2, 2, 2), "mm"))
dev.off()
pdf("results/preprint_figures/sPLS-DA_plots/conf_matrix/model_speficificity_heatmap_vals.pdf", width = heatmap.width, height = heatmap.height, bg = "transparent")
draw(plot.spec_vals, heatmap_legend_side = "right", padding = unit(c(2, 2, 2, 2), "mm"))
dev.off()

ht_opt(RESET = TRUE)


#END OF SCRIPT
