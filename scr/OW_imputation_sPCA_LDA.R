#Code written by Jake for Opioid withdrawal analysis

#----SETUP:     Load libraries, set working directory,and functions----
library(tidyverse)
library(gtable)
library(grid)
library(janitor)
library(roxygen2)
library(mixOmics)
library(VennDiagram)
library(RColorBrewer)
library(ComplexHeatmap)
library(circlize)

#Set working directory
setwd("C:/Users/beierj/OneDrive - The Jackson Laboratory/Desktop/OW_preprint_analysis")

#Jake's functions for OW project
source("scr/OW_preprint_functions.R")
source("scr/OW_package_functions.R")

#----SETUP:     Set variables and directories----

#Set maximum % missing data and minimum number of not NA values for NA filtering
na.filtering.thresholds <- c(50, 3)

#Set baseline variance for sPCA anlaysis
sPCA_var_goal <- .925

#Set dimensions for figures
sPCA.width <- 2
sPCA.height <- 2

sPLSDA.width <- 3
sPLSDA.height <- 3

#Set order for confusion matricies
dose_order <- c("Naive", "10-50_1/day")

#----SETUP:     Import, and clead data----
#Import data and clean Nextflow names
data.nextflow.raw <- read.csv("OW_final_nextflow_dataset.csv") %>% 
  clean_names()

#Subset data to just observations for final analysis
data.nextflow.raw$tx[grep("aseline", data.nextflow.raw$network_filename)] <- "Naive"
#Filter only Naive and low chronic mice, remove fecal boli
data.nextflow.raw <- data.nextflow.raw %>% 
  filter(tx == "Naive" | tx == "10-50_1/day") %>% 
  filter( (inter_inj == 30 & tx == "Naive") | inter_inj == 120 ) %>%
  filter(strain != "C3H/HeJ") %>% 
  dplyr::select(!x0:x149) %>% 
  dplyr::select(!c(ll, inter_inj, file_name, pen_id, cohort))

#----SETUP:     Create a summary table of the number of mice with only baseline, only withdrawal, or both observations----

#Create and print a summary of all mice used in the study
#Does not break groups down by sex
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

#Create and print a summary of all mice used in the study
#Breaks groups down by sex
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

#Create a venn diagram
# Create lists of mouse_ids
naive_mice <- data.nextflow.raw %>%
  filter(tx == "Naive") %>%
  pull(mouse_id) %>%
  unique()

low_dose_mice <- data.nextflow.raw %>%
  filter(tx == "10-50_1/day") %>%
  pull(mouse_id) %>%
  unique()

# Suppress VennDiagram log files
futile.logger::flog.threshold(futile.logger::ERROR, name = "VennDiagramLogger")

# Create Venn diagram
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

#----SETUP:     All Mice: Generating sPCA and sPLSDA dataframes----
#   Removing features with too many NAs
#   Imputing missing data
#   Imputing missing mice (i.e. missing Naive or Withdrawal observations)

# Summarize NA count and percent by strain for each column
na_summary.all_strains <- make_na_summary(data.nextflow.raw, by_strain = TRUE) %>% 
  filter_na_summary(na.filtering.thresholds)

#Remove features that did not pass NA thresholds for appropriate imputation
data.nextflow.all <- data.nextflow.raw %>% 
  dplyr::select(-c(na_summary.all_strains$feature))

#Median impute by strain and tx
data.nextflow.all_imputed <- median_imputation_by_strain_and_tx(data.nextflow.all)
write.csv(data.nextflow.all_imputed, "results/all_mice_imputed.csv", row.names = FALSE)

#Complete missing BL data, then median impute by strain and tx
data.nextflow.all_completed_imputed <- complete_and_impute(data.nextflow.all, "mouse_id", "tx",
                                                           group_cols = c("strain", "tx"), 
                                                           value_cols = c(6:ncol(data.nextflow.all) ) )
write.csv(data.nextflow.all_completed_imputed, "results/all_mice_imputed_completed.csv", row.names = FALSE)



#Create data frame with delta values (withdrawal - baseline) from imputed values
#Separate baseline (Naive) and withdrawal (treatment) observations
baseline <- data.nextflow.all_completed_imputed %>% 
  filter(tx == "Naive") %>% 
  arrange(mouse_id)

withdrawal <- data.nextflow.all_completed_imputed %>% 
  filter(tx != "Naive") %>% 
  arrange(mouse_id)

#Merge metadata with subtracted features
data.nextflow.all_mouse_imputed_completed_deltas <- cbind(withdrawal[c(1:3)], (withdrawal[-c(1:3)] - baseline[-c(1:3)]))
#Write csv
write.csv(data.nextflow.all_mouse_imputed_completed_deltas, "results/all_mouse_imputed_completed_deltas.csv", row.names = FALSE)



#----MODELS:    All Mice: create sPCA sPLS-DA figures----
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


#----MODELS:    Strain specific: Generating sPCA and sPLS-DA figures----
#   Subest data frame for each strain, then...
#     Remove features with too many NAs
#     Impute missing data
#     Impute missing mice (i.e. missing Naive or Withdrawal observations)

strains<- data.frame(
  strains = unique(data.nextflow.raw$strain)
)

#creating an object to save strain specific sPLS-DA models for subsequent analysis
models <- NULL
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
  
  #All Mice: Preparing data frames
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

#----MODELS:    Delta Mice: create sPCA/sPLSDA figures----

#Include Activity level factor to the data.nextflow df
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


########sPCA and sPLSDAs for delta values, colored by locomotion/activity group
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



########sPCA and sPLSDAs for delta values, colored by locomotion/activity group, no legends
sPCA_strain_deltas_activity <- sPCA_sPLSDA_by_group(data.nextflow.all_mouse_imputed_completed_deltas.with_activity,
                                                     obs_id_col = "mouse_id", contrast_col = "activity", other_metadata = "strain",
                                                     var_threshold = sPCA_var_goal , first_pheno_col = 6,
                                                     spca_color_var = "locomotion", spca_color_palette = strain_delta_loco.colors,
                                                     sPLSDA_color_var = "activity", sPLSDA_color_palette = strain_delta_loco_sPLSDA.colors
                                                    )
#sPLSDA figures
print_fixed_panel_size(sPCA_strain_deltas_activity$fig_splsda_scatter, "results/preprint_figures/sPLS-DA_plots/deltas/all_mice_activity_sPLSDA_loco_color.pdf", sPLSDA.width, sPLSDA.height)


#----MODELS:    sPLSDAs for high and low activity strains----

#Include Activity level factor to the data.nextflow df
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


#### sPCA analysis for high activity mice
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


#### sPCA analysis for low activity mice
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

#----MODELS:    All mouse sPLSDA with tx as shape and strain as color----
sPCA_all_mice.tx_shape_strain_color_sPLSDA <- sPCA_sPLSDA_by_group(data.nextflow.all_imputed, obs_id_col = "network_filename", contrast_col = "tx", other_metadata = "strain",
                                   var_threshold = sPCA_var_goal , first_pheno_col = 6,
                                   spca_color_var = "tx", spca_color_palette = withdrawal_colors,
                                   sPLSDA_color_var = "strain", sPLSDA_color_palette = strain_delta.colors,
                                   sPLSDA_shape_var = "tx", sPLSDA_shape_values = tx_shapes)

#sPLSDA figures
print_fixed_panel_size(sPCA_all_mice.tx_shape_strain_color_sPLSDA$fig_splsda_scatter,
                       "results/preprint_figures/sPLS-DA_plots/all_mice_tx_sPLS-DA_strain_color_tx_shape.pdf", sPLSDA.width, sPLSDA.height)

#----SUMMARIZE:             Compile LOOCV summaries----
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

#----MODEL PERFORMANCE:     Create a matrix comparing model performance----

#I am using the all_mice feature set, which is also used for high and low strain specific analysis. 
#This is the feature set with the most removed features, and therefore ensures that there are no
# features in one model that are not in another, which would prevent comparison of model performance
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
# The compiled CSV is written at lines 466-479, immediately before this section.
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
  

#----MODEL PERFORMANCE:     Create a heatmap comparing model performance----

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

# Color scale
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