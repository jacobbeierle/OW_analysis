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

all_mice_loocv.B6J_all_doses <- loocv_multiclass(sPCA_all_mice.B6J_all_doses$model_sPLSDA, reference_group = "Naive", ncomp = 3)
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





