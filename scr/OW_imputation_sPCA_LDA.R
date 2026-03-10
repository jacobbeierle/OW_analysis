#Code written by Jake for Opioid withdrawal analysis

#----Load libraries, set working directory,and functions----
library(tidyverse)
library(gtable)
library(grid)
library(janitor)
library(roxygen2)
library(mixOmics)
library(VennDiagram)
library(RColorBrewer)

library(sPCAjake)

#Set working directory
setwd("C:/Users/beierj/OneDrive - The Jackson Laboratory/Desktop/OW_preprint_analysis")

#Jake's functions for OW project
source("scr/OW_preprint_functions.R")
source("scr/OW_package_functions.R")

#----Set variables and directories----

#Set maximum % missing data and minimum number of not NA values for NA filtering
na.filtering.thresholds <- c(50, 3)

#Set baseline variance for sPCA anlaysis
sPCA_var_goal <- .925

#Set dimensions for figures
sPCA.width <- 2
sPCA.height <- 2

LDA.width <- 3
LDA.height <- 3

#----Import, and clead data----
#Import data and clean Nextflow names
data.nextflow.raw <- read.csv("OW_final_nextflow_dataset.csv") %>% 
  clean_names()

#Subset data to just observations for final analysis
data.nextflow.raw$tx[grep("aseline", data.nextflow.raw$network_filename)] <- "Naive"
#Filter only Naive and low chronic mice, remove fecal boli
data.nextflow.raw <- data.nextflow.raw %>% 
  filter(tx == "Naive" | tx == "10-50_1/day") %>% 
  filter(strain != "C3H/HeJ") %>% 
  dplyr::select(!x0:x149) %>% 
  dplyr::select(!c(ll, inter_inj, file_name, pen_id, cohort))

#----Create a summary table of the number of mice with only baseline, only withdrawal, or both observations----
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

#----All Mice: Generating sPCA and LDA dataframes----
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



#----All Mice: create sPCA LDA figures----
sPCA_all_mice <- sPCA_LDA_by_group(data.nextflow.all_imputed, obs_id_col = "network_filename", contrast_col = "tx", other_metadata = "strain",
                                var_threshold = sPCA_var_goal , first_pheno_col = 6,
                                lda_color_var = "tx", lda_color_palette = withdrawal_colors,
                                spca_color_var = "tx", spca_color_palette = withdrawal_colors)

all_mice_loocv <- loocv(sPCA_all_mice$model_sPLSDA_sPCA)


#sPCA figures
print_fixed_panel_size(sPCA_all_mice$fig_spca_scatter, "results/preprint_figures/sPCA_plots/all_mice_sPCA.pdf", sPCA.width, sPCA.height)
print_fixed_panel_size(sPCA_all_mice$fig_spca_explained_var, "results/preprint_figures/sPCA_plots/all_mice_PC_var_explained.pdf")
#sPCA tables
write.csv(sPCA_all_mice$df_spca_scores, "results/preprint_figures/sPCA_plots/all_mice_PC_values.csv", row.names = FALSE)
write.csv(sPCA_all_mice$df_spca_feature_loadings, "results/preprint_figures/sPCA_plots/all_mice_PC_feature_loadings.csv")

#Raw LDA figures
print_fixed_panel_size(sPCA_all_mice$fig_splsda_raw_scatter, "results/preprint_figures/lda_plots/all_mice_tx_raw_LDA.pdf", LDA.width, LDA.height)
print_fixed_panel_size(sPCA_all_mice$fig_splsda_raw_ld1_loadings, "results/preprint_figures/lda_plots/all_mice_tx_raw_LDA_LD1_loadings.pdf", width = 20)
#Raw LDA tables
write.csv(sPCA_all_mice$df_splsda_raw_scores, "results/preprint_figures/lda_plots/all_mice_raw_LD_values.csv")
write.csv(sPCA_all_mice$df_splsda_raw_loadings, "results/preprint_figures/lda_plots/all_mice_raw_LD_feature_loadings.csv")

#PC LDA figures
print_fixed_panel_size(sPCA_all_mice$fig_spca_lda_scatter, "results/preprint_figures/lda_plots/all_mice_tx_PC_LDA.pdf", LDA.width, LDA.height)
print_fixed_panel_size(sPCA_all_mice$fig_spca_lda_loadings, "results/preprint_figures/lda_plots/all_mice_tx_PC_LDA_loadings.pdf", LDA.width, LDA.height)
#PC LDA tables
write.csv(sPCA_all_mice$df_spca_lda_feature_importance, "results/preprint_figures/lda_plots/all_mice_PC_LD1_feature_importance.csv", row.names = FALSE)

#LOOCV confusion matrix
print_fixed_panel_size(all_mice_loocv$fig_conf_matrix, "results/preprint_figures/lda_plots/conf_matrix/all_mice_PC_LDA_conf_matrix.pdf", 3, 3)
write.csv(all_mice_loocv$performance_summary, "results/preprint_figures/lda_plots/conf_matrix/all_mice_loocv_summary.csv", row.names = FALSE)


#----Strain specific: Generating sPCA and LDA figures----
#   Subest data frame for each strain, then...
#     Remove features with too many NAs
#     Impute missing data
#     Impute missing mice (i.e. missing Naive or Withdrawal observations)

strains<- data.frame(
  strains = unique(data.nextflow.raw$strain),
  var = c(rep(.9, 9))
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
  
  #All Mice: Preparing data frames----
  sPCA_strain_specific <- sPCA_LDA_by_group(data.nextflow.strain_specific_imputed, obs_id_col = "network_filename", contrast_col = "tx", other_metadata = "strain",
                                                          var_threshold = sPCA_var_goal , first_pheno_col = 6,
                                                          spca_color_var = "tx", spca_color_palette = withdrawal_colors,
                                                          lda_color_var = "tx", lda_color_palette = withdrawal_colors)
  
  strain_specific_loocv <- loocv(sPCA_strain_specific$model_sPLSDA_sPCA)
  
  #sPCA figures
  print_fixed_panel_size(sPCA_strain_specific$fig_spca_scatter, paste0("results/preprint_figures/sPCA_plots/strain_specific/", clean_strain, "_sPCA.pdf"), sPCA.width, sPCA.height)
  print_fixed_panel_size(sPCA_strain_specific$fig_spca_explained_var, paste0("results/preprint_figures/sPCA_plots/strain_specific/", clean_strain, "_PC_var_explained.pdf"))
  #sPCA tables
  write.csv(sPCA_strain_specific$df_spca_scores, paste0("results/preprint_figures/sPCA_plots/strain_specific/", clean_strain, "_PC_values.csv"), row.names = FALSE)
  write.csv(sPCA_strain_specific$df_spca_feature_loadings, paste0("results/preprint_figures/sPCA_plots/strain_specific/", clean_strain, "_PC_feature_loadings.csv"))
  
  #Raw LDA figures
  print_fixed_panel_size(sPCA_strain_specific$fig_splsda_raw_scatter, paste0("results/preprint_figures/lda_plots/strain_specific/", clean_strain, "_tx_raw_LDA.pdf"), LDA.width, LDA.height)
  print_fixed_panel_size(sPCA_strain_specific$fig_splsda_raw_ld1_loadings, paste0("results/preprint_figures/lda_plots/strain_specific/", clean_strain, "_tx_raw_LDA_LD1_loadings.pdf"), width = 20)
  #Raw LDA tables
  write.csv(sPCA_strain_specific$df_splsda_raw_scores, paste0("results/preprint_figures/lda_plots/strain_specific/", clean_strain, "_raw_LD_values.csv"))
  write.csv(sPCA_strain_specific$df_splsda_raw_loadings,  paste0("results/preprint_figures/lda_plots/strain_specific/", clean_strain, "_raw_LD_loadings.csv"))
  
  #PC LDA figures
  print_fixed_panel_size(sPCA_strain_specific$fig_spca_lda_scatter, paste0("results/preprint_figures/lda_plots/strain_specific/", clean_strain, "_tx_PC_LDA.pdf"), LDA.width, LDA.height)
  print_fixed_panel_size(sPCA_strain_specific$fig_spca_lda_loadings, 
                         paste0("results/preprint_figures/lda_plots/strain_specific/", clean_strain, "_tx_PC_LDA_loadings.pdf"), LDA.width, LDA.height)
  #Raw LDA tables
  write.csv(sPCA_strain_specific$df_spca_lda_feature_importance, paste0("results/preprint_figures/lda_plots/strain_specific/", clean_strain, "_PC_LD1_feature_importance.csv"), row.names = FALSE)
  
  #LOOCV confusion matrix
  print_fixed_panel_size(strain_specific_loocv$fig_conf_matrix, paste0("results/preprint_figures/lda_plots/conf_matrix/", clean_strain,"_PC_LDA_conf_matrix.pdf"), 3, 3)
  write.csv(strain_specific_loocv$performance_summary, paste0("results/preprint_figures/lda_plots/conf_matrix/", clean_strain,"_loocv_summary.csv"), row.names = FALSE)
  
}

#----Delta Mice: create sPCA/LDA figures----

strain_delta_loco.colors <- brewer.pal(9, "Greens")[4:9]
strain_delta_loco_LDA.colors <- c(
  "Low" = "#74C476",      # Deep blue
  "High" = "#00441B"   # Deep red
)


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

#sPCA and LDAs for delta values, colored by strain
sPCA_strain_deltas <- sPCA_LDA_by_group(data.nextflow.all_mouse_imputed_completed_deltas.with_activity, 
                                       obs_id_col = "mouse_id", contrast_col = "activity", other_metadata = "strain", include_legend = FALSE,
                                       var_threshold = sPCA_var_goal , first_pheno_col = 6,
                                       spca_color_var = "strain", spca_color_palette = strain_delta.colors,
                                       lda_color_var = "strain", lda_color_palette = strain_delta.colors
                                       )
delta_high_low_loocv <- loocv(sPCA_strain_deltas$model_sPLSDA_sPCA)


#sPCA figures
print_fixed_panel_size(sPCA_strain_deltas$fig_spca_scatter, "results/preprint_figures/sPCA_plots/deltas/all_mice_sPCA.pdf", sPCA.width, sPCA.height)
print_fixed_panel_size(sPCA_strain_deltas$fig_spca_explained_var, "results/preprint_figures/sPCA_plots/deltas/all_mice_PC_var_explained.pdf")
#sPCA tables
write.csv(sPCA_strain_deltas$df_spca_scores, "results/preprint_figures/sPCA_plots/deltas/all_mice_PC_values.csv", row.names = FALSE)
write.csv(sPCA_strain_deltas$df_spca_feature_loadings, "results/preprint_figures/sPCA_plots/deltas/all_mice_PC_feature_loadings.csv")

#Raw LDA figures
print_fixed_panel_size(sPCA_strain_deltas$fig_splsda_raw_scatter, "results/preprint_figures/lda_plots/deltas/all_mice_activity_raw_LDA.pdf", LDA.width, LDA.height)
print_fixed_panel_size(sPCA_strain_deltas$fig_splsda_raw_ld1_loadings, "results/preprint_figures/lda_plots/deltas/all_mice_activity_raw_LDA_LD1_loadings.pdf", width = 20)
#Raw LDA tables
write.csv(sPCA_strain_deltas$df_splsda_raw_scores, "results/preprint_figures/lda_plots/deltas/all_mice_raw_LD_values.csv")
write.csv(sPCA_strain_deltas$df_splsda_raw_loadings, "results/preprint_figures/lda_plots/deltas/all_mice_raw_LD_feature_loadings.csv")

#PC LDA figures
print_fixed_panel_size(sPCA_strain_deltas$fig_spca_lda_scatter, "results/preprint_figures/lda_plots/deltas/all_mice_activity_PC_LDA.pdf", LDA.width, LDA.height)
print_fixed_panel_size(sPCA_strain_deltas$fig_spca_lda_loadings, "results/preprint_figures/lda_plots/deltas/all_mice_activity_PC_LDA_loadings.pdf", LDA.width, LDA.height)
#Raw LDA tables
write.csv(sPCA_strain_deltas$df_spca_lda_feature_importance, "results/preprint_figures/lda_plots/deltas/all_mice_PC_LD1_feature_importance.csv", row.names = FALSE)

#LOOCV confusion matrix
print_fixed_panel_size(delta_high_low_loocv$fig_conf_matrix, "results/preprint_figures/lda_plots/conf_matrix/delta_high_low_PC_LDA_conf_matrix.pdf", 3, 3)
write.csv(delta_high_low_loocv$performance_summary, "results/preprint_figures/lda_plots/conf_matrix/delta_high_low_loocv_summary.csv", row.names = FALSE)



#sPCA and LDAs for delta values, colored by locomotion/activity group
sPCA_strain_deltas_activity <- sPCA_LDA_by_group(data.nextflow.all_mouse_imputed_completed_deltas.with_activity,
                                        obs_id_col = "mouse_id", contrast_col = "activity", other_metadata = "strain", include_legend = TRUE,
                                        var_threshold = sPCA_var_goal , first_pheno_col = 6,
                                        spca_color_var = "locomotion", spca_color_palette = strain_delta_loco.colors,
                                        lda_color_var = "activity", lda_color_palette = strain_delta_loco_LDA.colors)
#sPCA figures
print_fixed_panel_size(sPCA_strain_deltas_activity$fig_spca_scatter, "results/preprint_figures/sPCA_plots/deltas/all_mice_sPCA_loco_color.pdf", sPCA.width, sPCA.height)


#sPCA and LDAs for delta values, colored by locomotion/activity group, no legends
sPCA_strain_deltas_activity <- sPCA_LDA_by_group(data.nextflow.all_mouse_imputed_completed_deltas.with_activity,
                                                 obs_id_col = "mouse_id", contrast_col = "activity", other_metadata = "strain",
                                                 var_threshold = sPCA_var_goal , first_pheno_col = 6,
                                                 spca_color_var = "locomotion", spca_color_palette = strain_delta_loco.colors,
                                                 lda_color_var = "activity", lda_color_palette = strain_delta_loco_LDA.colors)
#Raw LDA figures
print_fixed_panel_size(sPCA_strain_deltas_activity$fig_splsda_raw_scatter, "results/preprint_figures/lda_plots/deltas/all_mice_activity_raw_LDA_loco_color.pdf", LDA.width, LDA.height)
#PC LDA figures
print_fixed_panel_size(sPCA_strain_deltas_activity$fig_spca_lda_scatter, "results/preprint_figures/lda_plots/deltas/all_mice_activity_PC_LDA_loco_color.pdf", LDA.width, LDA.height)


#----LDAs for high and low activity strains----

strain_delta_loco.colors <- brewer.pal(9, "Greens")[4:9]
strain_delta_loco_LDA.colors <- c(
  "Low" = "#74C476",      # Deep blue
  "High" = "#00441B"   # Deep red
)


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



sPCA_high_activity_mice <- sPCA_LDA_by_group(data.nextflow.all_imputed.with_activity |> filter(activity == "High"), 
                                   obs_id_col = "network_filename", contrast_col = "tx", other_metadata = "strain",
                                   var_threshold = sPCA_var_goal , first_pheno_col = 7,
                                   spca_color_var = "tx", spca_color_palette = withdrawal_colors,
                                   lda_color_var = "tx", lda_color_palette = withdrawal_colors)

high_activity_loocv <- loocv(sPCA_high_activity_mice$model_sPLSDA_sPCA)

#sPCA figures
print_fixed_panel_size(sPCA_high_activity_mice$fig_spca_scatter, "results/preprint_figures/sPCA_plots/high_activity_mice_sPCA.pdf", sPCA.width, sPCA.height)
print_fixed_panel_size(sPCA_high_activity_mice$fig_spca_explained_var, "results/preprint_figures/sPCA_plots/high_activity_mice_PC_var_explained.pdf")
#sPCA tables
write.csv(sPCA_high_activity_mice$df_spca_scores, "results/preprint_figures/sPCA_plots/high_activity_mice_PC_values.csv", row.names = FALSE)
write.csv(sPCA_high_activity_mice$df_spca_feature_loadings, "results/preprint_figures/sPCA_plots/high_activity_mice_PC_feature_loadings.csv")

#Raw LDA figures
print_fixed_panel_size(sPCA_high_activity_mice$fig_splsda_raw_scatter, "results/preprint_figures/lda_plots/high_activity_mice_tx_raw_LDA.pdf", LDA.width, LDA.height)
print_fixed_panel_size(sPCA_high_activity_mice$fig_splsda_raw_ld1_loadings, "results/preprint_figures/lda_plots/high_activity_mice_tx_raw_LDA_LD1_loadings.pdf", width = 20)
#Raw LDA tables
write.csv(sPCA_high_activity_mice$df_splsda_raw_scores, "results/preprint_figures/lda_plots/high_activity_mice_raw_LD_values.csv")
write.csv(sPCA_high_activity_mice$df_splsda_raw_loadings, "results/preprint_figures/lda_plots/high_activity_mice_raw_LD_feature_loadings.csv")

#PC LDA figures
print_fixed_panel_size(sPCA_high_activity_mice$fig_spca_lda_scatter, "results/preprint_figures/lda_plots/high_activity_mice_tx_PC_LDA.pdf", LDA.width, LDA.height)
print_fixed_panel_size(sPCA_high_activity_mice$fig_spca_lda_loadings, "results/preprint_figures/lda_plots/high_activity_mice_tx_PC_LDA_loadings.pdf", LDA.width, LDA.height)
#Raw LDA tables
write.csv(sPCA_high_activity_mice$df_spca_lda_feature_importance, "results/preprint_figures/lda_plots/high_activity_mice_PC_LD1_feature_importance.csv", row.names = FALSE)

#LOOCV confusion matrix
print_fixed_panel_size(high_activity_loocv$fig_conf_matrix, "results/preprint_figures/lda_plots/conf_matrix/high_activity_PC_LDA_conf_matrix.pdf", 3, 3)
write.csv(high_activity_loocv$performance_summary, "results/preprint_figures/lda_plots/conf_matrix/high_activity_loocv_summary.csv", row.names = FALSE)




sPCA_low_activity_mice <- sPCA_LDA_by_group(data.nextflow.all_imputed.with_activity |> filter(activity == "Low"), 
                                             obs_id_col = "network_filename", contrast_col = "tx", other_metadata = "strain",
                                             var_threshold = sPCA_var_goal , first_pheno_col = 7,
                                             spca_color_var = "tx", spca_color_palette = withdrawal_colors,
                                             lda_color_var = "tx", lda_color_palette = withdrawal_colors)

low_activity_loocv <- loocv(sPCA_low_activity_mice$model_sPLSDA_sPCA)


#sPCA figures
print_fixed_panel_size(sPCA_low_activity_mice$fig_spca_scatter, "results/preprint_figures/sPCA_plots/low_activity_mice_sPCA.pdf", sPCA.width, sPCA.height)
print_fixed_panel_size(sPCA_low_activity_mice$fig_spca_explained_var, "results/preprint_figures/sPCA_plots/low_activity_mice_PC_var_explained.pdf")
#sPCA tables
write.csv(sPCA_low_activity_mice$df_spca_scores, "results/preprint_figures/sPCA_plots/low_activity_mice_PC_values.csv", row.names = FALSE)
write.csv(sPCA_low_activity_mice$df_spca_feature_loadings, "results/preprint_figures/sPCA_plots/low_activity_mice_PC_feature_loadings.csv")

#Raw LDA figures
print_fixed_panel_size(sPCA_low_activity_mice$fig_splsda_raw_scatter, "results/preprint_figures/lda_plots/low_activity_mice_tx_raw_LDA.pdf", LDA.width, LDA.height)
print_fixed_panel_size(sPCA_low_activity_mice$fig_splsda_raw_ld1_loadings, "results/preprint_figures/lda_plots/low_activity_mice_tx_raw_LDA_LD1_loadings.pdf", width = 20)
#Raw LDA tables
write.csv(sPCA_low_activity_mice$df_splsda_raw_scores, "results/preprint_figures/lda_plots/low_activity_mice_raw_LD_values.csv")
write.csv(sPCA_low_activity_mice$df_splsda_raw_loadings, "results/preprint_figures/lda_plots/low_activity_mice_raw_LD_feature_loadings.csv")

#PC LDA figures
print_fixed_panel_size(sPCA_low_activity_mice$fig_spca_lda_scatter, "results/preprint_figures/lda_plots/low_activity_mice_tx_PC_LDA.pdf", LDA.width, LDA.height)
print_fixed_panel_size(sPCA_low_activity_mice$fig_spca_lda_loadings, "results/preprint_figures/lda_plots/low_activity_mice_tx_PC_LDA_loadings.pdf", LDA.width, LDA.height)
#Raw LDA tables
write.csv(sPCA_low_activity_mice$df_spca_lda_feature_importance, "results/preprint_figures/lda_plots/low_activity_mice_PC_LD1_feature_importance.csv", row.names = FALSE)


#LOOCV confusion matrix
print_fixed_panel_size(low_activity_loocv$fig_conf_matrix, "results/preprint_figures/lda_plots/conf_matrix/low_activity_PC_LDA_conf_matrix.pdf", 3, 3)
write.csv(low_activity_loocv$performance_summary, "results/preprint_figures/lda_plots/conf_matrix/low_activity_loocv_summary.csv", row.names = FALSE)



#----All mouse LDA with tx as shape and strain as color----



sPCA_all_mice.tx_shape_strain_color_LDA <- sPCA_LDA_by_group(data.nextflow.all_imputed, obs_id_col = "network_filename", contrast_col = "tx", other_metadata = "strain",
                                   var_threshold = sPCA_var_goal , first_pheno_col = 6,
                                   spca_color_var = "tx", spca_color_palette = withdrawal_colors,
                                   lda_color_var = "strain", lda_color_palette = strain_delta.colors,
                                   lda_shape_var = "tx", lda_shape_values = tx_shapes)

#Raw LDA figures
print_fixed_panel_size(sPCA_all_mice.tx_shape_strain_color_LDA$fig_splsda_raw_scatter,
                       "results/preprint_figures/lda_plots/all_mice_tx_raw_LDA_strain_color_tx_shape.pdf", LDA.width, LDA.height)
#PC LDA figures
print_fixed_panel_size(sPCA_all_mice.tx_shape_strain_color_LDA$fig_spca_lda_scatter,
                       "results/preprint_figures/lda_plots/all_mice_tx_PC_LDA_strain_color_tx_shape.pdf", LDA.width, LDA.height)



#----sPCA at baseline to support different behavioral features----


sPCA_baseline_mice_all_strains <- sPCA_LDA_by_group(baseline, obs_id_col = "mouse_id", contrast_col = "strain",
                                   var_threshold = sPCA_var_goal , first_pheno_col = 4,
                                   spca_color_var = "strain", spca_color_palette = strain_delta.colors,
                                   lda_color_var = "strain", lda_color_palette = strain_delta.colors)



#sPCA figures
print_fixed_panel_size(sPCA_baseline_mice_all_strains$fig_spca_scatter, "results/preprint_figures/sPCA_plots/baseline_mice_sPCA.pdf", sPCA.width, sPCA.height)
print_fixed_panel_size(sPCA_baseline_mice_all_strains$fig_spca_explained_var, "results/preprint_figures/sPCA_plots/baseline_mice_PC_var_explained.pdf")
#sPCA tables
write.csv(sPCA_baseline_mice_all_strains$df_spca_scores, "results/preprint_figures/sPCA_plots/baseline_mice_PC_values.csv", row.names = FALSE)
write.csv(sPCA_baseline_mice_all_strains$df_spca_feature_loadings, "results/preprint_figures/sPCA_plots/baseline_mice_PC_feature_loadings.csv")





#----sPCA and LDAs with no imputation, removing any feature with an NA col----



#Create summary of all cols with NAs
na_summary.remove_all_nas <- make_na_summary(data.nextflow.raw)  %>% 
  filter(n_na > 0) %>% 
  distinct(feature)

#Remove features that did not pass NA thresholds for appropriate imputation
data.nextflow.all_noNAs <- data.nextflow.raw %>% 
  dplyr::select(-c(na_summary.remove_all_nas$feature))

#Median impute by strain and tx
write.csv(data.nextflow.all_noNAs, "results/all_mice_imputed_all_na_feat_removed.csv", row.names = FALSE)

#Complete missing BL data, then median impute by strain and tx
data.nextflow.all_completed_no_na_feat <- complete_and_impute(data.nextflow.all_noNAs, "mouse_id", "tx",
                                                           group_cols = c("strain", "tx"), 
                                                           value_cols = c(6:ncol(data.nextflow.all_noNAs) ) )
write.csv(data.nextflow.all_completed_no_na_feat, "results/all_mice_no_nas_completed.csv", row.names = FALSE)






#sPCA and LDA analysis
sPCA_all_mice_noNAs <- sPCA_LDA_by_group(data.nextflow.all_noNAs, obs_id_col = "network_filename", 
                                         contrast_col = "tx", other_metadata = "strain",
                                         var_threshold = sPCA_var_goal , first_pheno_col = 6,
                                         spca_color_var = "tx", spca_color_palette = withdrawal_colors,
                                         lda_color_var = "tx", lda_color_palette = withdrawal_colors)

#sPCA figures
print_fixed_panel_size(sPCA_all_mice_noNAs$fig_spca_scatter, "results/preprint_figures/sPCA_plots/all_mice_noNAs_sPCA.pdf", sPCA.width, sPCA.height)
print_fixed_panel_size(sPCA_all_mice_noNAs$fig_spca_explained_var, "results/preprint_figures/sPCA_plots/all_mice_noNAs_PC_var_explained.pdf")
#sPCA tables
write.csv(sPCA_all_mice_noNAs$df_spca_scores, "results/preprint_figures/sPCA_plots/all_mice_noNAs_PC_values.csv", row.names = FALSE)
write.csv(sPCA_all_mice_noNAs$df_spca_feature_loadings, "results/preprint_figures/sPCA_plots/all_mice_noNAs_PC_feature_loadings.csv")

#Raw LDA figures
print_fixed_panel_size(sPCA_all_mice_noNAs$fig_splsda_raw_scatter, "results/preprint_figures/lda_plots/all_mice_noNAs_tx_raw_LDA.pdf", LDA.width, LDA.height)
print_fixed_panel_size(sPCA_all_mice_noNAs$fig_splsda_raw_ld1_loadings, "results/preprint_figures/lda_plots/all_mice_noNAs_tx_raw_LDA_LD1_loadings.pdf", width = 20)
#Raw LDA tables
write.csv(sPCA_all_mice_noNAs$df_splsda_raw_scores, "results/preprint_figures/lda_plots/all_mice_noNAs_raw_LD_values.csv")
write.csv(sPCA_all_mice_noNAs$df_splsda_raw_loadings, "results/preprint_figures/lda_plots/all_mice_noNAs_raw_LD_feature_loadings.csv")

#PC LDA figures
print_fixed_panel_size(sPCA_all_mice_noNAs$fig_spca_lda_scatter, "results/preprint_figures/lda_plots/all_mice_noNAs_tx_PC_LDA.pdf", LDA.width, LDA.height)
print_fixed_panel_size(sPCA_all_mice_noNAs$fig_spca_lda_loadings, "results/preprint_figures/lda_plots/all_mice_noNAs_tx_PC_LDA_loadings.pdf", LDA.width, LDA.height)
#Raw LDA tables
write.csv(sPCA_all_mice_noNAs$df_spca_lda_feature_importance, "results/preprint_figures/lda_plots/all_mice_noNAs_PC_LD1_feature_importance.csv", row.names = FALSE)




#Strain specific: Generating sPCA and LDA figures
#   Subest data frame for each strain, then...
#     Remove features with too many NAs
#     Impute missing data
#     Impute missing mice (i.e. missing Naive or Withdrawal observations)

strains<- data.frame(
  strains = unique(data.nextflow.raw$strain),
  ncomp = c(15, 15, 15, 15, 15, 11, 15, 11, 8)
)

for(i in 1:length(unique(strains$strains))){
  strain_name <- strains$strains[i]
  clean_strain <- gsub("/", "", strain_name)
  
  # Summarize NA count and percent by strain for each column
  na_summary.strain_specific <- data.nextflow.raw %>% 
    filter(strain == strain_name) %>% 
    make_na_summary()  %>% 
    filter(n_na > 0) %>% 
    distinct(feature)
  
  #Remove features that did not pass NA thresholds for appropriate imputation
  data.nextflow.strain_specific <- data.nextflow.raw %>% 
    filter(strain == strain_name) %>% 
    dplyr::select(-c(na_summary.strain_specific$feature))
  
  #All Mice: Preparing data frames----
  sPCA_strain_specific_no_NAs <- sPCA_LDA_by_group(data.nextflow.strain_specific, obs_id_col = "network_filename", contrast_col = "tx", other_metadata = "strain",
                                            var_threshold = sPCA_var_goal , first_pheno_col = 6,
                                            spca_color_var = "tx", spca_color_palette = withdrawal_colors,
                                            lda_color_var = "tx", lda_color_palette = withdrawal_colors)
  
  
  #sPCA figures
  print_fixed_panel_size(sPCA_strain_specific_no_NAs$fig_spca_scatter, paste0("results/preprint_figures/sPCA_plots/strain_specific/", clean_strain, "_noNAs_sPCA.pdf"), sPCA.width, sPCA.height)
  print_fixed_panel_size(sPCA_strain_specific_no_NAs$fig_spca_explained_var, paste0("results/preprint_figures/sPCA_plots/strain_specific/", clean_strain, "_noNAs_PC_var_explained.pdf"))
  #sPCA tables
  write.csv(sPCA_strain_specific_no_NAs$df_spca_scores, paste0("results/preprint_figures/sPCA_plots/strain_specific/", clean_strain, "_noNAs_PC_values.csv"), row.names = FALSE)
  write.csv(sPCA_strain_specific_no_NAs$df_spca_feature_loadings, paste0("results/preprint_figures/sPCA_plots/strain_specific/", clean_strain, "_noNAs_PC_feature_loadings.csv"))
  
  #Raw LDA figures
  print_fixed_panel_size(sPCA_strain_specific_no_NAs$fig_splsda_raw_scatter, paste0("results/preprint_figures/lda_plots/strain_specific/", clean_strain, "_noNAs_tx_raw_LDA.pdf"), LDA.width, LDA.height)
  print_fixed_panel_size(sPCA_strain_specific_no_NAs$fig_splsda_raw_ld1_loadings, paste0("results/preprint_figures/lda_plots/strain_specific/", clean_strain, "_noNAs_tx_raw_LDA_LD1_loadings.pdf"), width = 20)
  #Raw LDA tables
  write.csv(sPCA_strain_specific_no_NAs$df_splsda_raw_scores, paste0("results/preprint_figures/lda_plots/strain_specific/", clean_strain, "_noNAs_raw_LD_values.csv"))
  write.csv(sPCA_strain_specific_no_NAs$df_splsda_raw_loadings,  paste0("results/preprint_figures/lda_plots/strain_specific/", clean_strain, "_noNAs_raw_LD_loadings.csv"))
  
  #PC LDA figures
  print_fixed_panel_size(sPCA_strain_specific_no_NAs$fig_spca_lda_scatter, paste0("results/preprint_figures/lda_plots/strain_specific/", clean_strain, "_noNAs_tx_PC_LDA.pdf"), LDA.width, LDA.height)
  print_fixed_panel_size(sPCA_strain_specific_no_NAs$fig_spca_lda_loadings, 
                         paste0("results/preprint_figures/lda_plots/strain_specific/", clean_strain, "_noNAs_tx_PC_LDA_loadings.pdf"), LDA.width, LDA.height)
  #Raw LDA tables
  write.csv(sPCA_strain_specific_no_NAs$df_spca_lda_feature_importance, paste0("results/preprint_figures/lda_plots/strain_specific/", clean_strain, "_noNAs_PC_LD1_feature_importance.csv"), row.names = FALSE)
  
}





