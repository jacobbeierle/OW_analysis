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

#library(sPCAjake)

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
dose_order <- c("Naive", "10-50_1/day", "20-100_2/day")

#----SETUP:     Import, and clead data----
#Import data and clean Nextflow names
data.nextflow.raw <- read.csv("OW_final_nextflow_dataset.csv") %>% 
  clean_names()

#Subset data to just observations for final analysis
data.nextflow.raw$tx[grep("aseline", data.nextflow.raw$network_filename)] <- "Naive"
#Filter only Naive and low chronic mice, remove fecal boli
data.nextflow.raw <- data.nextflow.raw %>% 
  filter(tx == "Naive" | tx == "10-50_1/day" | tx == "20-100_2/day") %>% 
  filter(strain == "129S1/SvlmJ" | strain =="BALB/cJ" | strain == "C57BL/6J" | strain == "DBA/2J") %>% 
  dplyr::select(!x0:x149) %>% 
  dplyr::select(!c(ll, inter_inj, file_name, pen_id, cohort))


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
write.csv(data.nextflow.all_imputed, "results/dose_response_all_mice_imputed.csv", row.names = FALSE)

#----MODELS:    All Mice: create sPCA sPLSDA figures----
sPCA_all_mice <- sPCA_sPLSDA_by_group(data.nextflow.all_imputed, obs_id_col = "network_filename", contrast_col = "tx", other_metadata = "strain",
                                       var_threshold = sPCA_var_goal , first_pheno_col = 6,
                                       sPLSDA_color_var = "tx", sPLSDA_shape_var = "strain",
                                       spca_color_var = "tx", spca_shape_var = "strain", 
                                      include_legend = TRUE)


all_mice_loocv <- loocv_multiclass(sPCA_all_mice$model_sPLSDA, reference_group = "Naive")
all_mice_loocv$fig_conf_matrix <- all_mice_loocv$fig_conf_matrix +
  ggplot2::scale_x_discrete(limits = dose_order, labels = c("Naive" = "Baseline", "10-50_1/day" = "Low", "20-100_2/day" = "High")) +
  ggplot2::scale_y_discrete(limits = rev(dose_order), labels = c("Naive" = "Baseline", "10-50_1/day" = "Low", "20-100_2/day" = "High"))

#----MODELS:    Strain specific: Generating sPCA and sPLSDA figures----
#   Subest data frame for each strain, then...
#     Remove features with too many NAs
#     Impute missing data
#     Impute missing mice (i.e. missing Naive or Withdrawal observations)

strains<- data.frame(
  strains = unique(data.nextflow.raw$strain)
)

strain_specific_removed_feats <- c()
models <- NULL
for(i in 1:length(unique(strains$strains))){
  strain_name <- strains$strains[i]
  clean_strain <- gsub("/", "", strain_name)
  
  # Summarize NA count and percent by strain for each column
  na_summary.strain_specific <- data.nextflow.raw %>% 
    filter(strain == strain_name) %>% 
    make_na_summary() %>% 
    filter_na_summary(na.filtering.thresholds)
  
  temp <- data.frame(strain = rep(strain_name, nrow(na_summary.strain_specific)),
                     feature = na_summary.strain_specific$feature)
  strain_specific_removed_feats <- rbind(strain_specific_removed_feats, temp)
  
  #Remove features that did not pass NA thresholds for appropriate imputation
  data.nextflow.strain_specific <- data.nextflow.raw %>% 
    filter(strain == strain_name) %>% 
    dplyr::select(-c(na_summary.strain_specific$feature))
  
  #Median impute by strain and tx
  data.nextflow.strain_specific_imputed <- median_imputation_by_strain_and_tx(data.nextflow.strain_specific)
  write.csv(data.nextflow.strain_specific_imputed, paste0("results/", clean_strain, "dose_response_imputed.csv"), row.names = FALSE)
  
  #All Mice: Preparing data frames
  sPCA_strain_specific <- sPCA_sPLSDA_by_group(data.nextflow.strain_specific_imputed, obs_id_col = "network_filename", contrast_col = "tx", other_metadata = "strain",
                                            var_threshold = sPCA_var_goal , first_pheno_col = 6,
                                            spca_color_var = "tx", spca_color_palette = withdrawal_colors,
                                            sPLSDA_color_var = "tx", sPLSDA_color_palette = withdrawal_colors)
  strain_specific_loocv <- loocv_multiclass(sPCA_strain_specific$model_sPLSDA, reference_group = "Naive")
  strain_specific_loocv$fig_conf_matrix <- strain_specific_loocv$fig_conf_matrix +
    ggplot2::scale_x_discrete(limits = dose_order, labels = c("Naive" = "Baseline", "10-50_1/day" = "Low", "20-100_2/day" = "High")) +
    ggplot2::scale_y_discrete(limits = rev(dose_order), labels = c("Naive" = "Baseline", "10-50_1/day" = "Low", "20-100_2/day" = "High"))
  
  
  #sPCA figures
  print_fixed_panel_size(sPCA_strain_specific$fig_spca_scatter, paste0("results/preprint_figures/dose_response/sPCA_plots/", clean_strain, "_sPCA.pdf"), sPCA.width, sPCA.height)
  print_fixed_panel_size(sPCA_strain_specific$fig_spca_explained_var, paste0("results/preprint_figures/dose_response/sPCA_plots/", clean_strain, "_PC_var_explained.pdf"))
  #sPCA tables
  write.csv(sPCA_strain_specific$df_spca_scores, paste0("results/preprint_figures/dose_response/sPCA_plots/", clean_strain, "_PC_values.csv"), row.names = FALSE)
  write.csv(sPCA_strain_specific$df_spca_feature_loadings, paste0("results/preprint_figures/dose_response/sPCA_plots/", clean_strain, "_PC_feature_loadings.csv"))
  
  #sPLSDA figures
  print_fixed_panel_size(sPCA_strain_specific$fig_splsda_scatter, paste0("results/preprint_figures/dose_response/sPLS-DA_plots/", clean_strain, "_tx_sPLS-DA.pdf"), sPLSDA.width, sPLSDA.height)
  print_fixed_panel_size(sPCA_strain_specific$fig_splsda_ld1_loadings, paste0("results/preprint_figures/dose_response/sPLS-DA_plots/", clean_strain, "_tx_sPLS-DA_LD1_loadings.pdf"), width = 20)
  #sPLSDA tables
  write.csv(sPCA_strain_specific$df_splsda_scores, paste0("results/preprint_figures/dose_response/sPLS-DA_plots/", clean_strain, "_LD_values.csv"))
  write.csv(sPCA_strain_specific$df_splsda_loadings,  paste0("results/preprint_figures/dose_response/sPLS-DA_plots/", clean_strain, "_LD_feature_loadings.csv"))
  #LOOCV confusion matrix
  print_fixed_panel_size(strain_specific_loocv$fig_conf_matrix, paste0("results/preprint_figures/dose_response/sPLS-DA_plots/conf_matrix/", clean_strain,"_sPLS-DA_conf_matrix.pdf"), 3, 3)
  write.csv(strain_specific_loocv$performance_summary, paste0("results/preprint_figures/dose_response/sPLS-DA_plots/conf_matrix/", clean_strain,"_loocv_summary.csv"), row.names = FALSE)
  
  
}
