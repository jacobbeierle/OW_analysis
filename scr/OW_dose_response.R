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
sPCA.width <- 2.5
sPCA.height <- 2.5

sPLSDA.width <- 2.5
sPLSDA.height <- 2.5

#Set order for confusion matricies
dose_order <- c("Naive", "10-50_1/day", "20-100_2/day")

#----SETUP:     Import, and clead data----
#Import data and clean Nextflow names
data.nextflow.raw <- read.csv("OW_final_nextflow_dataset.csv") %>% 
  clean_names()

#Subset data to just observations for final analysis
data.nextflow.raw$tx[grep("aseline", data.nextflow.raw$network_filename)] <- "Naive"

#----SETUP:     3 doses, 4 strains:       Import, and clead data----
#Filter only Naive and low chronic mice, remove fecal boli
data.nextflow.3dose_4strains <- data.nextflow.raw %>% 
  filter(tx == "Naive" | tx == "10-50_1/day" | tx == "20-100_2/day") %>% 
  filter( (inter_inj == 30 & tx == "Naive") | inter_inj == 120 ) %>%
  filter(strain == "129S1/SvlmJ" | strain =="BALB/cJ" | strain == "C57BL/6J" | strain == "DBA/2J") %>% 
  dplyr::select(!x0:x149) %>% 
  dplyr::select(!c(ll, inter_inj, file_name, pen_id, cohort))


#----SETUP:     3 doses, 4 strains:       All Mice: Generating sPCA and sPLSDA dataframes----
#   Removing features with too many NAs
#   Imputing missing data
#   Imputing missing mice (i.e. missing Naive or Withdrawal observations)

# Summarize NA count and percent by strain for each column
na_summary.all_strains <- make_na_summary(data.nextflow.3dose_4strains, by_strain = TRUE) %>% 
  filter_na_summary(na.filtering.thresholds)

#Remove features that did not pass NA thresholds for appropriate imputation
data.nextflow.all <- data.nextflow.3dose_4strains %>% 
  dplyr::select(-c(na_summary.all_strains$feature))

#Median impute by strain and tx
data.nextflow.all_imputed <- median_imputation_by_strain_and_tx(data.nextflow.all)
write.csv(data.nextflow.all_imputed, "results/dose_response_all_mice_imputed.csv", row.names = FALSE)

#----MODELS:    3 doses, 4 strains:       All Mice: create sPCA sPLSDA figures----
sPCA_all_mice.3dose_4strains <- sPCA_sPLSDA_by_group(data.nextflow.all_imputed, obs_id_col = "network_filename", contrast_col = "tx", other_metadata = "strain",
                                      var_threshold = sPCA_var_goal , first_pheno_col = 6,
                                      sPLSDA_color_var = "tx", sPLSDA_color_palette = withdrawal_dose_response_colors,
                                      spca_color_var = "tx", spca_color_palette = withdrawal_dose_response_colors,
                                      sPLSDA_shape_var = "strain", sPLSDA_shape_values = dose_response_strain_shapes,
                                      spca_shape_var = "strain", spca_shape_values = dose_response_strain_shapes,
                                      include_legend = FALSE)

sPCA_all_mice.3dose_4strains$fig_splsda_scatter <- sPCA_all_mice.3dose_4strains$fig_splsda_scatter + theme_sPCA() + theme(legend.position = "none")

all_mice_loocv.3dose_4strains <- loocv_multiclass(sPCA_all_mice.3dose_4strains$model_sPLSDA, reference_group = "Naive")
all_mice_loocv.3dose_4strains$fig_conf_matrix <- all_mice_loocv.3dose_4strains$fig_conf_matrix +
  ggplot2::scale_x_discrete(limits = dose_order, labels = c("Naive" = "Baseline", "10-50_1/day" = "Low", "20-100_2/day" = "High")) +
  ggplot2::scale_y_discrete(limits = rev(dose_order), labels = c("Naive" = "Baseline", "10-50_1/day" = "Low", "20-100_2/day" = "High"))

#sPCA figures
print_fixed_panel_size(sPCA_all_mice.3dose_4strains$fig_spca_scatter, "results/preprint_figures/dose_response/3dose_4strains/sPCA_plots/all_mice_sPCA.pdf", sPCA.width, sPCA.height)
print_fixed_panel_size(sPCA_all_mice.3dose_4strains$fig_spca_explained_var, "results/preprint_figures/dose_response/3dose_4strains/sPCA_plots/all_mice_PC_var_explained.pdf")
#sPCA tables
write.csv(sPCA_all_mice.3dose_4strains$df_spca_scores, "results/preprint_figures/dose_response/3dose_4strains/sPCA_plots/all_mice_PC_values.csv", row.names = FALSE)
write.csv(sPCA_all_mice.3dose_4strains$df_spca_feature_loadings, "results/preprint_figures/dose_response/3dose_4strains/sPCA_plots/all_mice_PC_feature_loadings.csv")

#sPLS-DA figures
print_fixed_panel_size(sPCA_all_mice.3dose_4strains$fig_splsda_scatter, "results/preprint_figures/dose_response/3dose_4strains/sPLS-DA_plots/all_mice_tx_sPLS-DA.pdf", sPLSDA.width, sPLSDA.height)
print_fixed_panel_size(sPCA_all_mice.3dose_4strains$fig_splsda_ld1_loadings, "results/preprint_figures/dose_response/3dose_4strains/sPLS-DA_plots/all_mice_tx_sPLS-DA_comp1_loadings.pdf", width = 20)
#sPLS-DA tables
write.csv(sPCA_all_mice.3dose_4strains$df_splsda_scores, "results/preprint_figures/dose_response/3dose_4strains/sPLS-DA_plots/all_mice_sPLS-DA_values.csv")
write.csv(sPCA_all_mice.3dose_4strains$df_splsda_loadings, "results/preprint_figures/dose_response/3dose_4strains/sPLS-DA_plots/all_mice_sPLS-DA_feature_loadings.csv")
#LOOCV confusion matrix
print_fixed_panel_size(all_mice_loocv.3dose_4strains$fig_conf_matrix, "results/preprint_figures/dose_response/3dose_4strains/sPLS-DA_plots/conf_matrix/all_mice_sPLS-DA_conf_matrix.pdf", 3, 3)
write.csv(all_mice_loocv.3dose_4strains$performance_summary, "results/preprint_figures/dose_response/3dose_4strains/sPLS-DA_plots/conf_matrix/all_mice_sPLS-DA_loocv_summary.csv", row.names = FALSE)


#----MODELS:    3 doses, 4 strains:       Strain specific: Generating sPCA and sPLSDA figures----
#   Subest data frame for each strain, then...
#     Remove features with too many NAs
#     Impute missing data
#     Impute missing mice (i.e. missing Naive or Withdrawal observations)

strains<- data.frame(
  strains = unique(data.nextflow.3dose_4strains$strain)
)

strain_specific_removed_feats <- c()
models.3dose_4strains <- NULL
for(i in 1:length(unique(strains$strains))){
  strain_name <- strains$strains[i]
  clean_strain <- gsub("/", "", strain_name)
  
  # Summarize NA count and percent by strain for each column
  na_summary.strain_specific <- data.nextflow.3dose_4strains %>% 
    filter(strain == strain_name) %>% 
    make_na_summary() %>% 
    filter_na_summary(na.filtering.thresholds)
  
  temp <- data.frame(strain = rep(strain_name, nrow(na_summary.strain_specific)),
                     feature = na_summary.strain_specific$feature)
  strain_specific_removed_feats <- rbind(strain_specific_removed_feats, temp)
  
  #Remove features that did not pass NA thresholds for appropriate imputation
  data.nextflow.strain_specific <- data.nextflow.3dose_4strains %>% 
    filter(strain == strain_name) %>% 
    dplyr::select(-c(na_summary.strain_specific$feature))
  
  #Median impute by strain and tx
  data.nextflow.strain_specific_imputed <- median_imputation_by_strain_and_tx(data.nextflow.strain_specific)
  write.csv(data.nextflow.strain_specific_imputed, paste0("results/", clean_strain, "dose_response_imputed.csv"), row.names = FALSE)
  
  #All Mice: Preparing data frames
  sPCA_strain_specific.3dose_4strains <- sPCA_sPLSDA_by_group(data.nextflow.strain_specific_imputed, obs_id_col = "network_filename", contrast_col = "tx", other_metadata = "strain",
                                            var_threshold = sPCA_var_goal , first_pheno_col = 6,
                                            sPLSDA_color_var = "tx", sPLSDA_color_palette = withdrawal_dose_response_colors,
                                            spca_color_var = "tx", spca_color_palette = withdrawal_dose_response_colors)
  strain_specific_loocv.3dose_4strains <- loocv_multiclass(sPCA_strain_specific.3dose_4strains$model_sPLSDA, reference_group = "Naive")
  strain_specific_loocv.3dose_4strains$fig_conf_matrix <- strain_specific_loocv.3dose_4strains$fig_conf_matrix +
    ggplot2::scale_x_discrete(limits = dose_order, labels = c("Naive" = "Baseline", "10-50_1/day" = "Low", "20-100_2/day" = "High")) +
    ggplot2::scale_y_discrete(limits = rev(dose_order), labels = c("Naive" = "Baseline", "10-50_1/day" = "Low", "20-100_2/day" = "High"))
  
  
  #sPCA figures
  print_fixed_panel_size(sPCA_strain_specific.3dose_4strains$fig_spca_scatter, paste0("results/preprint_figures/dose_response/3dose_4strains/sPCA_plots/", clean_strain, "_sPCA.pdf"), sPCA.width, sPCA.height)
  print_fixed_panel_size(sPCA_strain_specific.3dose_4strains$fig_spca_explained_var, paste0("results/preprint_figures/dose_response/3dose_4strains/sPCA_plots/", clean_strain, "_PC_var_explained.pdf"))
  #sPCA tables
  write.csv(sPCA_strain_specific.3dose_4strains$df_spca_scores, paste0("results/preprint_figures/dose_response/3dose_4strains/sPCA_plots/", clean_strain, "_PC_values.csv"), row.names = FALSE)
  write.csv(sPCA_strain_specific.3dose_4strains$df_spca_feature_loadings, paste0("results/preprint_figures/dose_response/3dose_4strains/sPCA_plots/", clean_strain, "_PC_feature_loadings.csv"))
  
  #sPLSDA figures
  print_fixed_panel_size(sPCA_strain_specific.3dose_4strains$fig_splsda_scatter, paste0("results/preprint_figures/dose_response/3dose_4strains/sPLS-DA_plots/", clean_strain, "_tx_sPLS-DA.pdf"), sPLSDA.width, sPLSDA.height)
  print_fixed_panel_size(sPCA_strain_specific.3dose_4strains$fig_splsda_ld1_loadings, paste0("results/preprint_figures/dose_response/3dose_4strains/sPLS-DA_plots/", clean_strain, "_tx_sPLS-DA_LD1_loadings.pdf"), width = 20)
  #sPLSDA tables
  write.csv(sPCA_strain_specific.3dose_4strains$df_splsda_scores, paste0("results/preprint_figures/dose_response/3dose_4strains/sPLS-DA_plots/", clean_strain, "_LD_values.csv"))
  write.csv(sPCA_strain_specific.3dose_4strains$df_splsda_loadings,  paste0("results/preprint_figures/dose_response/3dose_4strains/sPLS-DA_plots/", clean_strain, "_LD_feature_loadings.csv"))
  #LOOCV confusion matrix
  print_fixed_panel_size(strain_specific_loocv.3dose_4strains$fig_conf_matrix, paste0("results/preprint_figures/dose_response/3dose_4strains/sPLS-DA_plots/conf_matrix/", clean_strain,"_sPLS-DA_conf_matrix.pdf"), 3, 3)
  write.csv(strain_specific_loocv.3dose_4strains$performance_summary, paste0("results/preprint_figures/dose_response/3dose_4strains/sPLS-DA_plots/conf_matrix/", clean_strain,"_loocv_summary.csv"), row.names = FALSE)
  
  
}

#----SUMMARIZE: 3 doses, 4 strains:                   Compile LOOCV summaries----
list.files(
  path = "results/preprint_figures/dose_response/3dose_4strains/sPLS-DA_plots/conf_matrix/",
  pattern = ".+loocv_summary\\.csv",
  full.names = TRUE
) %>% 
  read_csv(id = "strain") %>% 
  mutate(strain = str_remove(strain, "_loocv_summary.csv"),
         strain = str_remove(strain, "results/preprint_figures/dose_response/3dose_4strains/sPLS-DA_plots/conf_matrix/")) |> 
  mutate(strain = factor(strain, levels = c(
    "all_mice", "high_activity", "low_activity",
    sort(setdiff(unique(strain), c("all_mice", "high_activity", "low_activity")))
  ))) %>%
  arrange(strain) |> 
  write.csv("results/preprint_figures/dose_response/3dose_4strains/sPLS-DA_plots/conf_matrix/compiled_dose_response_conf_matrix_summary.csv", row.names = FALSE)





#----SETUP:     B6J only, all doses:       Import, and clean data----
#Filter only Naive and low chronic mice, remove fecal boli
data.nextflow.B6J_all_doses <- data.nextflow.raw %>% 
  filter(strain == "C57BL/6J") %>% 
  filter( (inter_inj == 30 & tx == "Naive") | inter_inj == 120 ) %>%
  dplyr::select(!x0:x149) %>% 
  dplyr::select(!c(ll, inter_inj, file_name, pen_id, cohort))



#----SETUP:     B6J only, all doses:      Generating sPCA and sPLSDA dataframes----
#   Removing features with too many NAs
#   Imputing missing data
#   Imputing missing mice (i.e. missing Naive or Withdrawal observations)

# Summarize NA count and percent by strain for each column
na_summary.all_strains <- make_na_summary(data.nextflow.B6J_all_doses, by_strain = TRUE) %>% 
  filter_na_summary(na.filtering.thresholds)

#Remove features that did not pass NA thresholds for appropriate imputation
data.nextflow.all <- data.nextflow.B6J_all_doses %>% 
  dplyr::select(-c(na_summary.all_strains$feature))

#Median impute by strain and tx
data.nextflow.all_imputed <- median_imputation_by_strain_and_tx(data.nextflow.all)
write.csv(data.nextflow.all_imputed, "results/preprint_figures/dose_response/B6J/4doses/dose_response_B6J_4dose_imputed.csv", row.names = FALSE)


#----MODELS:    B6J only, all doses:       All Mice: create sPCA sPLSDA figures----
dose_order <- c("Naive", "Acute","10-50_1/day", "20-100_2/day")

sPCA_all_mice.B6J_all_doses <- sPCA_sPLSDA_by_group(data.nextflow.all_imputed, obs_id_col = "network_filename", contrast_col = "tx",
                                                     var_threshold = sPCA_var_goal , first_pheno_col = 6,
                                                     sPLSDA_color_var = "tx",
                                                     spca_color_var = "tx",
                                                     include_legend = TRUE)

sPCA_all_mice.B6J_all_doses$fig_splsda_scatter <- sPCA_all_mice.B6J_all_doses$fig_splsda_scatter + theme_sPCA() + theme(legend.position = "none")

all_mice_loocv.B6J_all_doses <- loocv_multiclass(sPCA_all_mice.B6J_all_doses$model_sPLSDA, reference_group = "Naive", ncomp = 2)
all_mice_loocv.B6J_all_doses$fig_conf_matrix <- all_mice_loocv.B6J_all_doses$fig_conf_matrix +
  ggplot2::scale_x_discrete(limits = dose_order, labels = c("Naive" = "Baseline", "Acute" = "Acute", "10-50_1/day" = "Low", "20-100_2/day" = "High")) +
  ggplot2::scale_y_discrete(limits = rev(dose_order), labels = c("Naive" = "Baseline", "Acute" = "Acute", "10-50_1/day" = "Low", "20-100_2/day" = "High"))

#sPCA figures
print_fixed_panel_size(sPCA_all_mice.B6J_all_doses$fig_spca_scatter, "results/preprint_figures/dose_response/B6J/4doses/all_mice_sPCA.pdf", sPCA.width, sPCA.height)
print_fixed_panel_size(sPCA_all_mice.B6J_all_doses$fig_spca_explained_var, "results/preprint_figures/dose_response/B6J/4doses/all_mice_PC_var_explained.pdf")
#sPCA tables
write.csv(sPCA_all_mice.B6J_all_doses$df_spca_scores, "results/preprint_figures/dose_response/B6J/4doses/all_mice_PC_values.csv", row.names = FALSE)
write.csv(sPCA_all_mice.B6J_all_doses$df_spca_feature_loadings, "results/preprint_figures/dose_response/B6J/4doses/all_mice_PC_feature_loadings.csv")

#sPLS-DA figures
print_fixed_panel_size(sPCA_all_mice.B6J_all_doses$fig_splsda_scatter, "results/preprint_figures/dose_response/B6J/4doses/all_mice_tx_sPLS-DA.pdf", sPLSDA.width, sPLSDA.height)
print_fixed_panel_size(sPCA_all_mice.B6J_all_doses$fig_splsda_ld1_loadings, "results/preprint_figures/dose_response/B6J/4doses/all_mice_tx_sPLS-DA_comp1_loadings.pdf", width = 20)
#sPLS-DA tables
write.csv(sPCA_all_mice.B6J_all_doses$df_splsda_scores, "results/preprint_figures/dose_response/B6J/4doses/all_mice_sPLS-DA_values.csv")
write.csv(sPCA_all_mice.B6J_all_doses$df_splsda_loadings, "results/preprint_figures/dose_response/B6J/4doses/all_mice_sPLS-DA_feature_loadings.csv")
#LOOCV confusion matrix
print_fixed_panel_size(all_mice_loocv.B6J_all_doses$fig_conf_matrix, "results/preprint_figures/dose_response/B6J/4doses/conf_matrix/all_mice_sPLS-DA_conf_matrix.pdf", 3, 3)
write.csv(all_mice_loocv.B6J_all_doses$performance_summary, "results/preprint_figures/dose_response/B6J/4doses/conf_matrix/all_mice_sPLS-DA_loocv_summary.csv", row.names = FALSE)


# Extract all 3 variates
scores <- data.frame(
  sPCA_all_mice.B6J_all_doses$model_sPLSDA$variates$X[, 1:3]
)
scores$dose <- sPCA_all_mice.B6J_all_doses$model_sPLSDA$Y

# Centroids in 3D
centroids <- scores %>%
  group_by(dose) %>%
  summarise(across(comp1:comp3, mean))

low  <- centroids %>% filter(dose == "Naive") %>% dplyr::select(comp1:comp3) %>% unlist()
high <- centroids %>% filter(dose == "20-100_2/day") %>% dplyr::select(comp1:comp3) %>% unlist()

# Axis vector and normalization
axis_vec <- high - low
axis_vec <- axis_vec / sqrt(sum(axis_vec^2))

# Center on low-dose centroid, then project
centered <- sweep(as.matrix(scores[, paste0("comp", 1:3)]), 2, low)
scores$behavior_score <- centered %*% axis_vec

ggplot(scores, aes(dose, behavior_score, color = dose, fill = dose)) +
  stat_summary(geom = "col") +
  geom_jitter(height = 0, width = 0.15, alpha = .3, color = "black") +
  stat_summary(geom = "errorbar", width = 0.5, color = "black" ) +
  labs(y = "Withdrwawl Score",
       x = NULL) +
  theme_strain_deltas() +
  theme(strip.text = element_text(size = rel(1.3), face = "bold"))


#Stats on the figure
model <- lm(scores$behavior_score ~ scores$dose)
shapiro.test(residuals(model))
aov.model <- aov(model)
TukeyHSD(aov.model)




#----SETUP:     B6J only, 3 doses:       Import, and clean data----
#Filter only Naive and low chronic mice, remove fecal boli
data.nextflow.B6J_3_doses <- data.nextflow.raw %>% 
  filter(strain == "C57BL/6J") %>% 
  filter( (inter_inj == 30 & tx == "Naive") | inter_inj == 120 ) %>%
  filter(tx != "20-100_2/day") %>%
  dplyr::select(!x0:x149) %>% 
  dplyr::select(!c(ll, inter_inj, file_name, pen_id, cohort))



#----SETUP:     B6J only, all doses:      Generating sPCA and sPLSDA dataframes----
#   Removing features with too many NAs
#   Imputing missing data
#   Imputing missing mice (i.e. missing Naive or Withdrawal observations)

# Summarize NA count and percent by strain for each column
na_summary.all_strains <- make_na_summary(data.nextflow.B6J_3_doses, by_strain = TRUE) %>% 
  filter_na_summary(na.filtering.thresholds)

#Remove features that did not pass NA thresholds for appropriate imputation
data.nextflow.all <- data.nextflow.B6J_3_doses %>% 
  dplyr::select(-c(na_summary.all_strains$feature))

#Median impute by strain and tx
data.nextflow.all_imputed <- median_imputation_by_strain_and_tx(data.nextflow.all)
write.csv(data.nextflow.all_imputed, "results/preprint_figures/dose_response/B6J/4doses/dose_response_B6J_3dose_imputed.csv", row.names = FALSE)


#----MODELS:    B6J only, all doses:       All Mice: create sPCA sPLSDA figures----
dose_order <- c("Naive", "Acute","10-50_1/day")

sPCA_all_mice.B6J_all_doses <- sPCA_sPLSDA_by_group(data.nextflow.all_imputed, obs_id_col = "network_filename", contrast_col = "tx",
                                                    var_threshold = sPCA_var_goal , first_pheno_col = 6,
                                                    sPLSDA_color_var = "tx", sPLSDA_color_palette = B6J_withdrawal_dose_response_colors, 
                                                    spca_color_var = "tx", spca_color_palette = B6J_withdrawal_dose_response_colors,
                                                    include_legend = FALSE)

sPCA_all_mice.B6J_all_doses$fig_splsda_scatter <- sPCA_all_mice.B6J_all_doses$fig_splsda_scatter + theme_sPCA() + theme(legend.position = "none")

all_mice_loocv.B6J_all_doses <- loocv_multiclass(sPCA_all_mice.B6J_all_doses$model_sPLSDA, reference_group = "Naive")
all_mice_loocv.B6J_all_doses$fig_conf_matrix <- all_mice_loocv.B6J_all_doses$fig_conf_matrix +
  ggplot2::scale_x_discrete(limits = dose_order, labels = c("Naive" = "Baseline", "Acute" = "Acute", "10-50_1/day" = "Chronic")) +
  ggplot2::scale_y_discrete(limits = rev(dose_order), labels = c("Naive" = "Baseline", "Acute" = "Acute", "10-50_1/day" = "Chronic"))

#sPCA figures
print_fixed_panel_size(sPCA_all_mice.B6J_all_doses$fig_spca_scatter, "results/preprint_figures/dose_response/B6J/acute_lowchronic/all_mice_sPCA.pdf", sPCA.width, sPCA.height)
print_fixed_panel_size(sPCA_all_mice.B6J_all_doses$fig_spca_explained_var, "results/preprint_figures/dose_response/B6J/acute_lowchronic/all_mice_PC_var_explained.pdf")
#sPCA tables
write.csv(sPCA_all_mice.B6J_all_doses$df_spca_scores, "results/preprint_figures/dose_response/B6J/acute_lowchronic/all_mice_PC_values.csv", row.names = FALSE)
write.csv(sPCA_all_mice.B6J_all_doses$df_spca_feature_loadings, "results/preprint_figures/dose_response/B6J/acute_lowchronic/all_mice_PC_feature_loadings.csv")

#sPLS-DA figures
print_fixed_panel_size(sPCA_all_mice.B6J_all_doses$fig_splsda_scatter, "results/preprint_figures/dose_response/B6J/acute_lowchronic/all_mice_tx_sPLS-DA.pdf", sPLSDA.width, sPLSDA.height)
print_fixed_panel_size(sPCA_all_mice.B6J_all_doses$fig_splsda_ld1_loadings, "results/preprint_figures/dose_response/B6J/acute_lowchronic/all_mice_tx_sPLS-DA_comp1_loadings.pdf", width = 20)
#sPLS-DA tables
write.csv(sPCA_all_mice.B6J_all_doses$df_splsda_scores, "results/preprint_figures/dose_response/B6J/acute_lowchronic/all_mice_sPLS-DA_values.csv")
write.csv(sPCA_all_mice.B6J_all_doses$df_splsda_loadings, "results/preprint_figures/dose_response/B6J/acute_lowchronic/all_mice_sPLS-DA_feature_loadings.csv")
#LOOCV confusion matrix
print_fixed_panel_size(all_mice_loocv.B6J_all_doses$fig_conf_matrix, "results/preprint_figures/dose_response/B6J/acute_lowchronic/all_mice_sPLS-DA_conf_matrix.pdf", 3, 3)
write.csv(all_mice_loocv.B6J_all_doses$performance_summary, "results/preprint_figures/dose_response/B6J/acute_lowchronic/all_mice_sPLS-DA_loocv_summary.csv", row.names = FALSE)





# Extract sPLS-DA scores (variates)
scores <- data.frame(
  comp1 = sPCA_all_mice.B6J_all_doses$model_sPLSDA$variates$X[, 1],
  comp2 = sPCA_all_mice.B6J_all_doses$model_sPLSDA$variates$X[, 2],
  dose  = sPCA_all_mice.B6J_all_doses$model_sPLSDA$Y
)


# Compute centroids per dose group
centroids <- scores %>%
  group_by(dose) %>%
  summarise(c1 = mean(comp1), c2 = mean(comp2))

# Define the axis vector (low dose → high dose)
# Adjust factor levels to match your actual dose ordering
low  <- centroids %>% filter(dose == "Naive")
high <- centroids %>% filter(dose == "10-50_1/day")
axis_vec <- c(high$c1 - low$c1, high$c2 - low$c2)

# Normalize
axis_vec <- axis_vec / sqrt(sum(axis_vec^2))

# Project every sample onto this axis
scores$behavior_score <- scores$comp1 * axis_vec[1] + scores$comp2 * axis_vec[2]


scores$behavior_score <- scores$comp1 * axis_vec[1] + scores$comp2 * axis_vec[2]



#----Plot and run statistics----
p1 <- ggplot(scores, aes(dose, behavior_score, color = dose, fill = dose)) +
  stat_summary(geom = "col") +
  geom_jitter(height = 0, width = 0.15, alpha = .3, color = "black") +
  stat_summary(geom = "errorbar", width = 0.5, color = "black" ) +
  labs(y = "Withdrwawl Score",
       x = NULL) +
  theme_strain_deltas() +
  scale_color_manual(values = B6J_withdrawal_dose_response_colors) +
  scale_fill_manual(values = B6J_withdrawal_dose_response_colors) +
  theme(strip.text = element_text(size = rel(1.3), face = "bold")) +
  scale_x_discrete(limits = dose_order, labels = c("Naive" = "Baseline", "Acute" = "Low", "10-50_1/day" = "High"))

#p1

print_fixed_panel_size(p1, "results/preprint_figures/dose_response/B6J/acute_lowchronic/withdrawal_score_panel.pdf", 1, 3)



#Stats on the figure
model <- lm(scores$behavior_score ~ scores$dose)
shapiro.test(residuals(model))
aov.model <- aov(model)
TukeyHSD(aov.model)




#----OR MODELLING: Regularized Ordinal Regression (Cumulative Link Models)----
#   For each of the 4 strains, fits a regularized cumulative link model (CLM)
#   using proportional-odds logistic regression with lasso penalty (ordinalNet).
#   Leave-one-out cross-validation (LOO-CV) guards against overfitting when
#   features >> observations.  Outputs per strain:
#     - OR_linear_predictor_scores.pdf  (continuous ordinal score per sample)
#     - OR_feature_weights.pdf / .csv   (non-zero lasso coefficients)
#     - OR_conf_matrix.pdf              (LOO-CV confusion matrix, loocv_multiclass style)
#     - OR_loocv_summary.csv            (per-class + overall performance metrics)
#
#   C57BL/6J is run twice:
#     C57BL6J/3dose/   — same 3 doses shared by all strains
#     C57BL6J/4dose/   — full 4-dose design (Naive, Acute, Low, High)

library(ordinalNet)
source("scr/utils.R")

# Dose levels and display labels for the two designs
dose_levels_or_3dose <- c("Naive", "10-50_1/day", "20-100_2/day")
dose_levels_or_4dose <- c("Naive", "Acute", "10-50_1/day", "20-100_2/day")
dose_labels_or_3dose <- c("Naive" = "Baseline", "10-50_1/day" = "Low", "20-100_2/day" = "High")
dose_labels_or_4dose <- c("Naive" = "Baseline", "Acute" = "Acute", "10-50_1/day" = "Low", "20-100_2/day" = "High")

or_base_path       <- "results/preprint_figures/dose_response/OR_modelling/"
first_pheno_col_or <- 6   # columns 1-5 are metadata; features start at column 6

# Helper: run the full CLM pipeline on a prepared feature matrix and save all outputs.
# Arguments:
#   X_raw         — unscaled feature matrix (observations x features, zero-var cols removed)
#   y_ord         — ordered factor of dose labels
#   dose_levels   — character vector of ordered dose levels
#   dose_labels   — named character vector for axis labels
#   color_palette — named color vector for score plot
#   out_path      — output directory path (trailing slash included)
run_or_pipeline <- function(X_raw, y_ord, dose_levels, dose_labels,
                             color_palette, out_path) {

  # ---- Full-data scaling ----
  X_scaled <- scale(X_raw)

  # ---- Full regularized CLM (lasso, proportional-odds) ----
  fit_or          <- ordinalNet(x = X_scaled, y = y_ord,
                                family = "cumulative", link = "logit",
                                alpha = 1, standardize = FALSE, maxiterOut = 500)
  best_lambda_idx <- which.min(fit_or$aic)

  # ---- LOO-CV: rescale on each training fold to avoid data leakage ----
  n_obs          <- nrow(X_raw)
  loocv_preds    <- character(n_obs)
  loocv_prob_mat <- matrix(0, nrow = n_obs, ncol = length(dose_levels))

  for (j in seq_len(n_obs)) {
    train_idx <- setdiff(seq_len(n_obs), j)

    X_tr_raw  <- X_raw[train_idx, , drop = FALSE]
    X_te_raw  <- X_raw[j,         , drop = FALSE]

    tr_center <- colMeans(X_tr_raw)
    tr_sd     <- apply(X_tr_raw, 2, sd)
    nzsd      <- tr_sd > 0   # guard: drop columns with zero variance in this fold

    X_tr_s <- scale(X_tr_raw[, nzsd, drop = FALSE],
                    center = tr_center[nzsd], scale = tr_sd[nzsd])
    X_te_s <- scale(X_te_raw[, nzsd, drop = FALSE],
                    center = tr_center[nzsd], scale = tr_sd[nzsd])

    fit_loo <- ordinalNet(x = X_tr_s, y = y_ord[train_idx],
                          family = "cumulative", link = "logit",
                          alpha = 1, standardize = FALSE, maxiterOut = 500)
    lam_idx <- min(best_lambda_idx, length(fit_loo$aic))

    pred_probs_vec      <- as.numeric(predict(fit_loo, newx = X_te_s,
                                              whichLambda = lam_idx, type = "response"))
    loocv_prob_mat[j, ] <- pred_probs_vec
    loocv_preds[j]      <- dose_levels[which.max(pred_probs_vec)]
  }

  loocv_preds  <- factor(loocv_preds,             levels = dose_levels)
  actual_doses <- factor(as.character(y_ord),      levels = dose_levels)

  # ---- Ranked Probability Score (RPS) ----
  # type="response" returns P(Y=k); cumsum converts to cumulative P(Y<=k) for k=1..K-1.
  # RPS_i = mean((F_k - O_k)^2) over k=1..K-1, where O_k = 1 if true class <= k.
  # Null model uses global marginal class proportions; skill = 1 - mean(RPS)/null_RPS.
  K_rps    <- length(dose_levels)
  true_idx <- as.integer(y_ord)   # ordered factor -> integer level indices (1, 2, 3, ...)

  null_props <- as.numeric(table(y_ord)[dose_levels]) / n_obs
  null_F     <- cumsum(null_props)[seq_len(K_rps - 1)]

  rps_obs      <- numeric(n_obs)
  null_rps_obs <- numeric(n_obs)

  for (j in seq_len(n_obs)) {
    F_pred  <- cumsum(loocv_prob_mat[j, ])[seq_len(K_rps - 1)]
    O       <- as.integer(seq_len(K_rps - 1) >= true_idx[j])
    rps_obs[j]      <- mean((F_pred - O)^2)
    null_rps_obs[j] <- mean((null_F  - O)^2)
  }

  mean_rps  <- mean(rps_obs)
  null_rps  <- mean(null_rps_obs)
  rps_skill <- 1 - mean_rps / null_rps

  boot_rps <- bootstrap_rps_skill(rps_obs, null_rps_obs,
                                   B = 10000L, seed = 42L)

  rps_summary <- data.frame(
    metric = c("mean_LOO_RPS", "null_RPS", "RPS_skill_score",
               "RPS_skill_CI_lower_2.5", "RPS_skill_CI_upper_97.5"),
    value  = round(c(mean_rps, null_rps, rps_skill,
                     boot_rps$ci_lower, boot_rps$ci_upper), 4)
  )

  rps_obs_df <- data.frame(
    observation = seq_len(n_obs),
    dose        = as.character(y_ord),
    rps         = round(rps_obs, 4)
  )

  # ---- Linear predictor score per observation ----
  # ordinalNet parameterization: logit P(Y <= k) = theta_k + eta, eta = X*beta.
  # Higher eta therefore means LOWER dose category (Naive). Negate to obtain
  # eta' = -X*beta so that higher eta' -> higher dose category (more intuitive).
  # Thresholds theta_k mark category boundaries at eta' = theta_k (increasing
  # left-to-right) and their labels remain correct without further adjustment.
  K          <- nlevels(y_ord)
  coef_vec   <- as.numeric(coef(fit_or, whichLambda = best_lambda_idx))
  thresholds <- coef_vec[seq_len(K - 1)]
  names(thresholds) <- paste0(dose_levels[-K], "|", dose_levels[-1])
  beta_vec   <- coef_vec[K:length(coef_vec)]   # drop the K-1 threshold intercepts
  names(beta_vec) <- colnames(X_scaled)

  eta_scores <- -as.numeric(X_scaled %*% beta_vec)   # negated: higher = higher dose
  or_scores  <- data.frame(
    dose      = factor(as.character(y_ord), levels = dose_levels),
    eta_score = eta_scores
  )

  # ---- Feature weights table ----
  or_coef_df <- data.frame(feature = names(beta_vec), coefficient = beta_vec) %>%
    dplyr::filter(coefficient != 0) %>%
    dplyr::arrange(coefficient) %>%
    dplyr::mutate(feature = factor(feature, levels = feature))

  # ---- LOO-CV confusion matrix data ----
  conf_mat_or <- table(
    Predicted = factor(loocv_preds,  levels = dose_levels),
    Actual    = factor(actual_doses, levels = dose_levels)
  )

  conf_df_or <- as.data.frame(conf_mat_or) %>%
    dplyr::group_by(Actual) %>%
    dplyr::mutate(
      Total = sum(Freq),
      Pct   = round(Freq / Total * 100, 1),
      Label = paste0(Freq, "\n(", Pct, "%)")
    ) %>%
    dplyr::ungroup()

  # ---- LOO-CV performance summary (mirrors loocv_multiclass structure) ----
  or_per_class <- lapply(dose_levels, function(cls) {
    tp <- conf_mat_or[cls, cls]
    fp <- sum(conf_mat_or[cls, ]) - tp
    fn <- sum(conf_mat_or[, cls]) - tp
    tn <- sum(conf_mat_or) - tp - fp - fn
    rc <- if ((tp + fn) > 0) tp / (tp + fn) else 0
    sp <- if ((tn + fp) > 0) tn / (tn + fp) else 0
    pr <- if ((tp + fp) > 0) tp / (tp + fp) else 0
    f1 <- if ((pr + rc) > 0) 2 * pr * rc / (pr + rc) else 0
    data.frame(class = cls, recall = rc, specificity = sp, precision = pr, f_beta = f1)
  })
  or_performance <- do.call(rbind, or_per_class)

  or_overall <- data.frame(
    class       = "overall",
    recall      = mean(or_performance$recall),
    specificity = NA_real_,
    precision   = mean(or_performance$precision),
    f_beta      = mean(or_performance$f_beta),
    accuracy    = sum(diag(conf_mat_or)) / sum(conf_mat_or),
    ber         = 1 - mean(or_performance$recall)
  )

  # ---- Return all results; file writing handled by save_or_outputs() ----
  return(list(
    or_scores      = or_scores,
    or_coef_df     = or_coef_df,
    conf_df_or     = conf_df_or,
    conf_mat_or    = conf_mat_or,
    or_performance = or_performance,
    or_overall     = or_overall,
    rps_summary    = rps_summary,
    rps_obs_df     = rps_obs_df,
    rps_obs        = rps_obs,        # raw per-obs RPS (unrounded)
    null_rps_obs   = null_rps_obs,   # raw per-obs null RPS (unrounded)
    boot_rps       = boot_rps,       # full bootstrap result list
    thresholds     = thresholds,     # named τ_k vector (K-1 values)
    eta_scores     = eta_scores,     # per-obs linear predictor (unrounded)
    dose_levels    = dose_levels,
    dose_labels    = dose_labels,
    color_palette  = color_palette,
    n_groups       = length(dose_levels),
    out_path       = out_path
  ))
}


# Build all ggplot objects from a run_or_pipeline() result list.
# Returns a named list of figures; does NOT write any files.
# Re-run this (without re-fitting) to update plot styles before saving.
build_or_figures <- function(res) {

  dose_levels <- res$dose_levels
  dose_labels <- res$dose_labels
  n_groups    <- res$n_groups

  # ---- Figure 1: Ordinal regression score per observation ----
  fig_scores <- ggplot(res$or_scores, aes(dose, eta_score,
                                          color = dose, fill = dose)) +
    stat_summary(geom = "col") +
    geom_jitter(height = 0, width = 0.15, alpha = 0.3, color = "black") +
    stat_summary(geom = "errorbar", width = 0.5, color = "black") +
    labs(y = "Ordinal Regression Score", x = NULL) +
    theme_strain_deltas() +
    scale_color_manual(values = res$color_palette) +
    scale_fill_manual(values  = res$color_palette) +
    scale_x_discrete(limits = dose_levels, labels = dose_labels)

  # ---- Figure 2: Feature weights (NULL when all coefficients are zero) ----
  fig_weights <- NULL
  if (nrow(res$or_coef_df) > 0) {
    fig_weights <- ggplot(res$or_coef_df, aes(x = feature, y = coefficient)) +
      geom_bar(stat = "identity", color = "black") +
      theme_classic(base_size = 12) +
      labs(x = "Feature", y = "OR Coefficient") +
      theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5),
            axis.title   = element_text(size = 14))
  }

  # ---- Figure 3: LOO-CV confusion matrix (mirrors loocv_multiclass style) ----
  fig_conf <- ggplot2::ggplot(res$conf_df_or,
                               ggplot2::aes(x = Actual, y = Predicted, fill = Pct)) +
    ggplot2::geom_tile(color = "white", linewidth = 1.2) +
    ggplot2::annotate("rect",
                      xmin = 0.5, xmax = n_groups + 0.5,
                      ymin = 0.5, ymax = n_groups + 0.5,
                      fill = NA, color = "black", linewidth = 0.5) +
    ggplot2::geom_text(ggplot2::aes(label = Label), size = 5, fontface = "bold") +
    ggplot2::scale_fill_gradient(low = "white", high = "steelblue") +
    ggplot2::labs(x = "Actual", y = "Predicted") +
    ggplot2::theme_minimal(base_size = 20) +
    ggplot2::theme(
      legend.position = "none",
      panel.grid      = ggplot2::element_blank(),
      axis.text.y     = ggplot2::element_text(size = 16, angle = 90, hjust = 0.5),
      axis.text.x     = ggplot2::element_text(size = 16)
    ) +
    ggplot2::coord_equal() +
    ggplot2::scale_x_discrete(limits = dose_levels,      labels = dose_labels) +
    ggplot2::scale_y_discrete(limits = rev(dose_levels), labels = dose_labels)

  # ---- Figure 4: Latent variable / threshold diagram ----
  fig_latent <- plot_or_latent_diagram(res)

  list(
    fig_scores  = fig_scores,
    fig_weights = fig_weights,   # NULL if model produced no non-zero coefficients
    fig_conf    = fig_conf,
    fig_latent  = fig_latent
  )
}


# Write all figures and CSVs for one strain from pre-built figure and result lists.
# Pass the output of build_or_figures() as `figs` and run_or_pipeline() as `res`.
# To update figures without re-fitting: re-run build_or_figures() then save_or_outputs().
save_or_outputs <- function(res, figs) {

  out_path <- res$out_path
  dir.create(out_path, showWarnings = FALSE, recursive = TRUE)

  # ---- PDFs ----
  print_fixed_panel_size(figs$fig_scores,
                         paste0(out_path, "OR_linear_predictor_scores.pdf"),
                         2.5, 2.5)

  if (!is.null(figs$fig_weights)) {
    print_fixed_panel_size(figs$fig_weights,
                           paste0(out_path, "OR_feature_weights.pdf"),
                           width = 20)
  }

  print_fixed_panel_size(figs$fig_conf,
                         paste0(out_path, "OR_conf_matrix.pdf"),
                         3, 3)

  print_fixed_panel_size(figs$fig_latent,
                         paste0(out_path, "OR_latent_diagram.pdf"),
                         4, 2.8)

  # ---- CSVs ----
  write.csv(res$or_coef_df,
            paste0(out_path, "OR_feature_weights.csv"), row.names = FALSE)

  write.csv(dplyr::bind_rows(res$or_performance, res$or_overall),
            paste0(out_path, "OR_loocv_summary.csv"), row.names = FALSE)

  write.csv(res$rps_summary,
            paste0(out_path, "OR_rps_summary.csv"), row.names = FALSE)

  write.csv(res$rps_obs_df,
            paste0(out_path, "OR_rps_per_obs.csv"), row.names = FALSE)
}


#----MODELS:    OR compute (run once — LOO-CV is slow) ----
# Results are stored in or_results; file writing happens in the output section below.
# To update figures without re-fitting: skip this section and re-run only the output loop.

or_results   <- list()

# 3-dose loop: all 4 strains. C57BL/6J routed to C57BL6J/3dose/.
for (i in seq_len(nrow(strains))) {
  strain_name  <- strains$strains[i]
  clean_strain <- gsub("/", "", strain_name)

  if (clean_strain == "C57BL6J") {
    or_strain_path <- paste0(or_base_path, "C57BL6J/3dose/")
  } else {
    or_strain_path <- paste0(or_base_path, clean_strain, "/")
  }

  # Data prep: mirrors the strain-specific loop at lines 127-143
  na_summary.or_strain <- data.nextflow.3dose_4strains %>%
    filter(strain == strain_name) %>%
    make_na_summary() %>%
    filter_na_summary(na.filtering.thresholds)

  data.or_strain <- data.nextflow.3dose_4strains %>%
    filter(strain == strain_name) %>%
    dplyr::select(-c(na_summary.or_strain$feature))

  data.or_strain_imputed <- median_imputation_by_strain_and_tx(data.or_strain)

  X_raw_or <- as.matrix(data.or_strain_imputed[,
                          first_pheno_col_or:ncol(data.or_strain_imputed)])
  y_ord_or  <- factor(data.or_strain_imputed$tx,
                      levels = dose_levels_or_3dose, ordered = TRUE)
  X_raw_or  <- X_raw_or[, apply(X_raw_or, 2, var, na.rm = TRUE) > 0, drop = FALSE]

  or_results[[clean_strain]] <- run_or_pipeline(
    X_raw         = X_raw_or,
    y_ord         = y_ord_or,
    dose_levels   = dose_levels_or_3dose,
    dose_labels   = dose_labels_or_3dose,
    color_palette = withdrawal_dose_response_colors,
    out_path      = or_strain_path
  )
}

# C57BL/6J 4-dose: re-applies NA filtering and imputation to data.nextflow.B6J_all_doses
# (defined at line 199; still in scope but its imputed derivative was overwritten at line 325).
or_b6j_path <- paste0(or_base_path, "C57BL6J/4dose/")

na_summary.or_b6j <- make_na_summary(data.nextflow.B6J_all_doses, by_strain = TRUE) %>%
  filter_na_summary(na.filtering.thresholds)

data.or_b6j <- data.nextflow.B6J_all_doses %>%
  dplyr::select(-c(na_summary.or_b6j$feature))

data.or_b6j_imputed <- median_imputation_by_strain_and_tx(data.or_b6j)

X_raw_b6j <- as.matrix(data.or_b6j_imputed[,
               first_pheno_col_or:ncol(data.or_b6j_imputed)])
y_ord_b6j  <- factor(data.or_b6j_imputed$tx,
                     levels = dose_levels_or_4dose, ordered = TRUE)
X_raw_b6j  <- X_raw_b6j[, apply(X_raw_b6j, 2, var, na.rm = TRUE) > 0, drop = FALSE]

or_results[["C57BL6J_4dose"]] <- run_or_pipeline(
  X_raw         = X_raw_b6j,
  y_ord         = y_ord_b6j,
  dose_levels   = dose_levels_or_4dose,
  dose_labels   = dose_labels_or_4dose,
  color_palette = withdrawal_dose_response_colors,
  out_path      = or_b6j_path
)


#----FIGURES:   OR build ggplot objects (re-run to update styles without re-fitting) ----
or_figures <- lapply(or_results, build_or_figures)


#----OUTPUTS:   OR write figures and CSVs (re-run independently to update figures) ----
for (nm in names(or_results)) {
  save_or_outputs(or_results[[nm]], or_figures[[nm]])
}

