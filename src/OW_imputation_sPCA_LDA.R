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

# NA-filtering thresholds: c(max % missing per strain, min non-NA observations per strain).
# Features that exceed either threshold in any strain are excluded before imputation.
na.filtering.thresholds <- c(50, 3)

# Minimum cumulative variance explained required before stopping sPCA component selection.
sPCA_var_goal <- .925

# Fixed panel dimensions (inches) for exported PDFs.
sPCA.width <- 2
sPCA.height <- 2

sPLSDA.width <- 2
sPLSDA.height <- 2

# Factor level order used when re-labelling confusion-matrix axes.
dose_order <- c("Naive", "10-50_1/day")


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

# Venn diagram showing the overlap of mice with Naive vs. withdrawal observations.
naive_mice <- data.nextflow.raw %>%
  filter(tx == "Naive") %>%
  pull(mouse_id) %>%
  unique()

low_dose_mice <- data.nextflow.raw %>%
  filter(tx == "10-50_1/day") %>%
  pull(mouse_id) %>%
  unique()

futile.logger::flog.threshold(futile.logger::ERROR, name = "VennDiagramLogger")

venn.plot <- venn.diagram(
  x = list(
    Naive = naive_mice,
    "10-50_1/day" = low_dose_mice
  ),
  filename = NULL,
  fill = c("lightblue", "pink"),
  alpha = 0.5,
  cex = 1.5,
  cat.cex = 1.5,
  cat.pos = c(-20, 20),
  cat.dist = c(0.05, 0.05)
)

pdf("results/preprint_figures/tx_venn.pdf")
grid.draw(venn.plot)
dev.off()


# =============================================================================
# All Mice: Imputation and Delta Computation
# =============================================================================

# --- NA filtering ---
# Flag features that exceed the missing-data thresholds in any strain, then
# remove them from the full dataset before imputation.
na_summary.all_strains <- make_na_summary(data.nextflow.raw, by_strain = TRUE) %>%
  filter_na_summary(na.filtering.thresholds)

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
# All Mice: sPCA / sPLS-DA Models
# =============================================================================

# sPCA_sPLSDA_by_group() handles feature scaling, sPCA component selection,
# sPLS-DA fitting, scatter plots, and loading plots internally.
sPCA_all_mice <- sPCA_sPLSDA_by_group(data.nextflow.all_imputed, obs_id_col = "network_filename", contrast_col = "tx", other_metadata = "strain",
                                      var_threshold = sPCA_var_goal , first_pheno_col = 6,
                                      sPLSDA_color_var = "tx", sPLSDA_color_palette = withdrawal_colors,
                                      spca_color_var = "tx", spca_color_palette = withdrawal_colors)

all_mice_loocv <- loocv(sPCA_all_mice$model_sPLSDA, reference_group = "10-50_1/day")
all_mice_loocv$fig_conf_matrix <- all_mice_loocv$fig_conf_matrix +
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
#LOOCV confusion matrix
print_fixed_panel_size(all_mice_loocv$fig_conf_matrix, "results/preprint_figures/sPLS-DA_plots/conf_matrix/all_mice_sPLS-DA_conf_matrix.pdf", 3, 3)
write.csv(all_mice_loocv$performance_summary, "results/preprint_figures/sPLS-DA_plots/conf_matrix/all_mice_sPLS-DA_loocv_summary.csv", row.names = FALSE)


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
    filter_na_summary(na.filtering.thresholds)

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
                                                             value_cols = c(6:ncol(data.nextflow.all) ) )
  write.csv(data.nextflow.all_completed_imputed, paste0("results/", clean_strain, "_imputed_completed.csv"), row.names = FALSE)

  # Run sPCA / sPLS-DA for this strain
  sPCA_strain_specific <- sPCA_sPLSDA_by_group(data.nextflow.strain_specific_imputed, obs_id_col = "network_filename", contrast_col = "tx", other_metadata = "strain",
                                                          var_threshold = sPCA_var_goal , first_pheno_col = 6,
                                                          spca_color_var = "tx", spca_color_palette = withdrawal_colors,
                                                          sPLSDA_color_var = "tx", sPLSDA_color_palette = withdrawal_colors)


  strain_specific_loocv <- loocv(sPCA_strain_specific$model_sPLSDA, reference_group = "10-50_1/day")
  strain_specific_loocv$fig_conf_matrix <- strain_specific_loocv$fig_conf_matrix +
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
  #LOOCV confusion matrix
  print_fixed_panel_size(strain_specific_loocv$fig_conf_matrix, paste0("results/preprint_figures/sPLS-DA_plots/conf_matrix/", clean_strain,"_sPLS-DA_conf_matrix.pdf"), 3, 3)
  write.csv(strain_specific_loocv$performance_summary, paste0("results/preprint_figures/sPLS-DA_plots/conf_matrix/", clean_strain,"_sPLS-DA_loocv_summary.csv"), row.names = FALSE)

}


# =============================================================================
# Delta Values: sPCA / sPLS-DA Models
# =============================================================================

# Activity group (High / Low) is a pre-defined strain-level label based on
# published locomotor phenotypes, not derived from the observed data.
data.nextflow.all_mouse_imputed_completed_deltas.with_activity <- left_join(data.nextflow.all_mouse_imputed_completed_deltas,
          data.frame(mouse_id = baseline$mouse_id,
                     locomotion = baseline$bin_sum_150_locomotion_distance_cm_threshold/100)) %>%
  mutate(activity = case_when(
    strain == "129S1/SvlmJ" ~ "Low",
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
delta_high_low_loocv <- loocv(sPCA_strain_deltas$model_sPLSDA, reference_group = "Low")

#sPCA figures
print_fixed_panel_size(sPCA_strain_deltas$fig_spca_scatter, "results/preprint_figures/sPCA_plots/deltas/all_mice_sPCA.pdf", sPCA.width, sPCA.height)
print_fixed_panel_size(sPCA_strain_deltas$fig_spca_explained_var, "results/preprint_figures/sPCA_plots/deltas/all_mice_PC_var_explained.pdf")
#sPCA tables
write.csv(sPCA_strain_deltas$df_spca_scores, "results/preprint_figures/sPCA_plots/deltas/all_mice_PC_values.csv", row.names = FALSE)
write.csv(sPCA_strain_deltas$df_spca_feature_loadings, "results/preprint_figures/sPCA_plots/deltas/all_mice_PC_feature_loadings.csv")

#sPLS-DA figures
print_fixed_panel_size(sPCA_strain_deltas$fig_splsda_scatter, "results/preprint_figures/sPLS-DA_plots/deltas/all_mice_activity_sPLS-DA.pdf", sPLSDA.width, sPLSDA.height)
print_fixed_panel_size(sPCA_strain_deltas$fig_splsda_ld1_loadings, "results/preprint_figures/sPLS-DA_plots/deltas/all_mice_activity_sPLS-DA_LD1_loadings.pdf", width = 20)
#sPLS-DA tables
write.csv(sPCA_strain_deltas$df_splsda_scores, "results/preprint_figures/sPLS-DA_plots/deltas/all_mice_LD_values.csv")
write.csv(sPCA_strain_deltas$df_splsda_loadings, "results/preprint_figures/sPLS-DA_plots/deltas/all_mice_LD_feature_loadings.csv")
#LOOCV confusion matrix
print_fixed_panel_size(delta_high_low_loocv$fig_conf_matrix, "results/preprint_figures/sPLS-DA_plots/conf_matrix/delta_high_low_sPLS-DA_conf_matrix.pdf", 3, 3)
write.csv(delta_high_low_loocv$performance_summary, "results/preprint_figures/sPLS-DA_plots/conf_matrix/delta_high_low_loocv_summary.csv", row.names = FALSE)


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
    strain == "129S1/SvlmJ" ~ "Low",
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
sPCA_high_activity_mice <- sPCA_sPLSDA_by_group(data.nextflow.all_imputed.with_activity |> filter(activity == "High"),
                                                 obs_id_col = "network_filename", contrast_col = "tx", other_metadata = "strain",
                                                 var_threshold = sPCA_var_goal , first_pheno_col = 7,
                                                 spca_color_var = "tx", spca_color_palette = withdrawal_colors,
                                                 sPLSDA_color_var = "tx", sPLSDA_color_palette = withdrawal_colors)
high_activity_loocv <- loocv(sPCA_high_activity_mice$model_sPLSDA, reference_group = "10-50_1/day")
high_activity_loocv$fig_conf_matrix <- high_activity_loocv$fig_conf_matrix +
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
#LOOCV confusion matrix
print_fixed_panel_size(high_activity_loocv$fig_conf_matrix, "results/preprint_figures/sPLS-DA_plots/conf_matrix/high_activity_sPLS-DA_conf_matrix.pdf", 3, 3)
write.csv(high_activity_loocv$performance_summary, "results/preprint_figures/sPLS-DA_plots/conf_matrix/high_activity_sPLS-DA_loocv_summary.csv", row.names = FALSE)


# --- Low activity strains ---
sPCA_low_activity_mice <- sPCA_sPLSDA_by_group(data.nextflow.all_imputed.with_activity |> filter(activity == "Low"),
                                             obs_id_col = "network_filename", contrast_col = "tx", other_metadata = "strain",
                                             var_threshold = sPCA_var_goal , first_pheno_col = 7,
                                             spca_color_var = "tx", spca_color_palette = withdrawal_colors,
                                             sPLSDA_color_var = "tx", sPLSDA_color_palette = withdrawal_colors)

low_activity_loocv <- loocv(sPCA_low_activity_mice$model_sPLSDA, reference_group = "10-50_1/day")
low_activity_loocv$fig_conf_matrix <- low_activity_loocv$fig_conf_matrix +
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
#LOOCV confusion matrix
print_fixed_panel_size(low_activity_loocv$fig_conf_matrix, "results/preprint_figures/sPLS-DA_plots/conf_matrix/low_activity_sPLS-DA_conf_matrix.pdf", 3, 3)
write.csv(low_activity_loocv$performance_summary, "results/preprint_figures/sPLS-DA_plots/conf_matrix/low_activity_sPLS-DA_loocv_summary.csv", row.names = FALSE)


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
# Compile LOOCV Summaries Across All Models
# =============================================================================

list.files(
  path = "results/preprint_figures/sPLS-DA_plots/conf_matrix",
  pattern = ".+_sPLS-DA_loocv_summary\\.csv",
  full.names = TRUE
) %>%
  read_csv(id = "strain") %>%
  mutate(strain = str_remove(strain, "_sPLS-DA_loocv_summary.csv"),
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

# The all-mice feature set has the most features removed (most restrictive NA
# filter), ensuring that every model in the comparison matrix operates on
# exactly the same feature space — no model has access to a feature that is
# absent from another.
models <- list(All = sPCA_all_mice$model_sPLSDA,
     High = sPCA_high_activity_mice$model_sPLSDA,
     Low = sPCA_low_activity_mice$model_sPLSDA)


strains <- data.frame(strains = unique(data.nextflow.all_imputed$strain)) |>
  arrange(strains)


for(i in 1:nrow(strains)){
  strain_name <- strains$strains[i]
  clean_strain <- gsub("/", "", strain_name)

  df <- data.nextflow.all_imputed.with_activity |>
    filter(strain == strain_name)

  sPCA_loop <- sPCA_sPLSDA_by_group(df, obs_id_col = "network_filename",
                                     contrast_col = "tx", other_metadata = "strain",
                                     var_threshold = sPCA_var_goal , first_pheno_col = 7,
                                     sPLSDA_color_var = "tx", sPLSDA_color_palette = withdrawal_colors,
                                     spca_color_var = "tx", spca_color_palette = withdrawal_colors)
  temp.model <- list(sPCA_loop$model_sPLSDA)
  names(temp.model) <- paste(strain_name)
  models <- c(models, temp.model)
}

# Build a lookup of LOO-CV self-performance metrics, keyed by model name.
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
    gsub("/", "", model_name)   # strain names: remove "/" (e.g. "129S1/SvlmJ" -> "129S1SvlmJ")
  )
}

# Performance matrix: rows = models (trained on one group), columns = test groups
# (data the model has never seen). Off-diagonal cells apply each model to every
# other group; diagonal cells use the pre-computed LOO-CV metrics to avoid
# data leakage from testing a model on its own training data.
cross_group_model_performance <- NULL

for(i in 1:length(models)){
  model <- models[[i]]
  model.loop <- NULL

  for(j in 1:length(models)){

    #Subset the data
    if(names(models[j]) == "All"){
      df <- data.nextflow.all_imputed.with_activity
    }else if(names(models[j]) == "High"){
      df <- data.nextflow.all_imputed.with_activity |>
        filter(activity == "High")
    }else if(names(models[j]) == "Low"){
      df <- data.nextflow.all_imputed.with_activity |>
        filter(activity == "Low")
    }else{
      df <- data.nextflow.all_imputed.with_activity |>
        filter(strain == paste(names(models[j])))
    }


    #Scale the data for the model
    df_feats_scaled <- as.data.frame(sapply(df[-c(1:6)], function(x) as.vector(scale(x))))

    #Remove features that were zero var in the model
    df_feats_scaled <- df_feats_scaled |>
      dplyr::select(-c(setdiff(colnames(df_feats_scaled), rownames(model$loadings$X))))

    #Predict using the model selected in the first loop
    pred <- predict(model, newdata = df_feats_scaled)
    pred_classes <- pred$class$max.dist[, 1]  # predictions at final comp

    #Create the confusion matrix and measures
    cm <- caret::confusionMatrix(
      positive = "10-50_1/day",
      factor(pred_classes, levels = levels(as.factor(df$tx))),
      factor(df$tx, levels = levels(as.factor(df$tx)))
    )

    #Summarize the findings within one model to group comparison
    if(names(models[j]) != names(models[i])){
      model.acc <- data.frame(
      model         = paste(names(models[i])),
      strain        = paste(names(models[j])),
      accuracy      = cm[["overall"]][["Accuracy"]],
      sensitivity   = cm$byClass["Sensitivity"],
      specificity   = cm$byClass["Specificity"],
      f1            = cm$byClass["F1"]
    )
    }else{
      # Self-comparison: use LOO-CV metrics (no data leakage) instead of zeroing out
      self_row <- loocv_self_lookup[[ loocv_key(names(models[i])) ]]
      model.acc <- data.frame(
        model       = names(models[i]),
        strain      = names(models[j]),
        accuracy    = self_row$accuracy,
        sensitivity = self_row$recall,       # recall == sensitivity
        specificity = self_row$specificity,
        f1          = self_row$f_beta        # f_beta == F1 (beta = 1)
      )
    }


    if(is.null(model.loop)){
      model.loop <- model.acc
    }else{model.loop <- rbind(model.loop, model.acc)}
  }

  if(is.null(cross_group_model_performance)){
    cross_group_model_performance <- model.loop
  }else{cross_group_model_performance <- rbind(cross_group_model_performance, model.loop)}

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
      grid.text(sprintf("%.2f", mat[i, j]), x, y,
                gp = gpar(fontsize = 8,
                          col = ifelse(mat[i, j] < 0.6, "white", "black")))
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

plot.acc <- plot_cross_group_heatmap(cross_group_model_performance, "accuracy")
plot.sens <- plot_cross_group_heatmap(cross_group_model_performance, "sensitivity")
plot.spec <- plot_cross_group_heatmap(cross_group_model_performance, "specificity")
plot.f1 <- plot_cross_group_heatmap(cross_group_model_performance, "f1")

plot.acc_vals <- plot_cross_group_heatmap(cross_group_model_performance, "accuracy", numbers = TRUE)
plot.sens_vals <- plot_cross_group_heatmap(cross_group_model_performance, "sensitivity", numbers = TRUE)
plot.spec_vals <- plot_cross_group_heatmap(cross_group_model_performance, "specificity", numbers = TRUE)
plot.f1_vals <- plot_cross_group_heatmap(cross_group_model_performance, "f1")


#Print the figures
heatmap.width <- 5.7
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
