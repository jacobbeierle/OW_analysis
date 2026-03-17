#----EXTRA:     sPCA at baseline to support different behavioral features----


sPCA_baseline_mice_all_strains <- sPCA_sPLSDA_by_group(baseline, obs_id_col = "mouse_id", contrast_col = "strain",
                                                       var_threshold = sPCA_var_goal , first_pheno_col = 4,
                                                       spca_color_var = "strain", spca_color_palette = strain_delta.colors,
                                                       sPLSDA_color_var = "strain", sPLSDA_color_palette = strain_delta.colors
)



#sPCA figures
print_fixed_panel_size(sPCA_baseline_mice_all_strains$fig_spca_scatter, "results/preprint_figures/sPCA_plots/baseline_mice_sPCA.pdf", sPCA.width, sPCA.height)
print_fixed_panel_size(sPCA_baseline_mice_all_strains$fig_spca_explained_var, "results/preprint_figures/sPCA_plots/baseline_mice_PC_var_explained.pdf")
#sPCA tables
write.csv(sPCA_baseline_mice_all_strains$df_spca_scores, "results/preprint_figures/sPCA_plots/baseline_mice_PC_values.csv", row.names = FALSE)
write.csv(sPCA_baseline_mice_all_strains$df_spca_feature_loadings, "results/preprint_figures/sPCA_plots/baseline_mice_PC_feature_loadings.csv")



#----EXTRA:     NOT USED IN FIGURES, SANDBOX FOR JAKE: sPCA and sPLSDAs with no imputation, removing any feature with an NA col----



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






#sPCA and sPLSDA analysis
sPCA_all_mice_noNAs <- sPCA_sPLSDA_by_group(data.nextflow.all_noNAs, obs_id_col = "network_filename", 
                                            contrast_col = "tx", other_metadata = "strain",
                                            var_threshold = sPCA_var_goal , first_pheno_col = 6,
                                            spca_color_var = "tx", spca_color_palette = withdrawal_colors,
                                            sPLSDA_color_var = "tx", sPLSDA_color_palette = withdrawal_colors)

#sPCA figures
print_fixed_panel_size(sPCA_all_mice_noNAs$fig_spca_scatter, "results/preprint_figures/sPCA_plots/all_mice_noNAs_sPCA.pdf", sPCA.width, sPCA.height)
print_fixed_panel_size(sPCA_all_mice_noNAs$fig_spca_explained_var, "results/preprint_figures/sPCA_plots/all_mice_noNAs_PC_var_explained.pdf")
#sPCA tables
write.csv(sPCA_all_mice_noNAs$df_spca_scores, "results/preprint_figures/sPCA_plots/all_mice_noNAs_PC_values.csv", row.names = FALSE)
write.csv(sPCA_all_mice_noNAs$df_spca_feature_loadings, "results/preprint_figures/sPCA_plots/all_mice_noNAs_PC_feature_loadings.csv")

#Raw sPLSDA figures
print_fixed_panel_size(sPCA_all_mice_noNAs$fig_splsda_raw_scatter, "results/preprint_figures/sPLS-DA_plots/all_mice_noNAs_tx_raw_sPLS-DA.pdf", sPLS-DA.width, sPLS-DA.height)
print_fixed_panel_size(sPCA_all_mice_noNAs$fig_splsda_raw_ld1_loadings, "results/preprint_figures/sPLS-DA_plots/all_mice_noNAs_tx_raw_sPLS-DA_LD1_loadings.pdf", width = 20)
#Raw sPLS-DA tables
write.csv(sPCA_all_mice_noNAs$df_splsda_raw_scores, "results/preprint_figures/sPLS-DA_plots/all_mice_noNAs_raw_LD_values.csv")
write.csv(sPCA_all_mice_noNAs$df_splsda_raw_loadings, "results/preprint_figures/sPLS-DA_plots/all_mice_noNAs_raw_LD_feature_loadings.csv")


#Strain specific: Generating sPCA and sPLS-DA figures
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
  sPCA_strain_specific_no_NAs <- sPCA_sPLS-DA_by_group(data.nextflow.strain_specific, obs_id_col = "network_filename", contrast_col = "tx", other_metadata = "strain",
                                                       var_threshold = sPCA_var_goal , first_pheno_col = 6,
                                                       spca_color_var = "tx", spca_color_palette = withdrawal_colors,
                                                       sPLS-DA_color_var = "tx", sPLS-DA_color_palette = withdrawal_colors)
  
  
  #sPCA figures
  print_fixed_panel_size(sPCA_strain_specific_no_NAs$fig_spca_scatter, paste0("results/preprint_figures/sPCA_plots/strain_specific/", clean_strain, "_noNAs_sPCA.pdf"), sPCA.width, sPCA.height)
  print_fixed_panel_size(sPCA_strain_specific_no_NAs$fig_spca_explained_var, paste0("results/preprint_figures/sPCA_plots/strain_specific/", clean_strain, "_noNAs_PC_var_explained.pdf"))
  #sPCA tables
  write.csv(sPCA_strain_specific_no_NAs$df_spca_scores, paste0("results/preprint_figures/sPCA_plots/strain_specific/", clean_strain, "_noNAs_PC_values.csv"), row.names = FALSE)
  write.csv(sPCA_strain_specific_no_NAs$df_spca_feature_loadings, paste0("results/preprint_figures/sPCA_plots/strain_specific/", clean_strain, "_noNAs_PC_feature_loadings.csv"))
  
  #Raw sPLS-DA figures
  print_fixed_panel_size(sPCA_strain_specific_no_NAs$fig_splsda_raw_scatter, paste0("results/preprint_figures/sPLS-DA_plots/strain_specific/", clean_strain, "_noNAs_tx_raw_sPLS-DA.pdf"), sPLS-DA.width, sPLS-DA.height)
  print_fixed_panel_size(sPCA_strain_specific_no_NAs$fig_splsda_raw_ld1_loadings, paste0("results/preprint_figures/sPLS-DA_plots/strain_specific/", clean_strain, "_noNAs_tx_raw_sPLS-DA_LD1_loadings.pdf"), width = 20)
  #Raw sPLS-DA tables
  write.csv(sPCA_strain_specific_no_NAs$df_splsda_raw_scores, paste0("results/preprint_figures/sPLS-DA_plots/strain_specific/", clean_strain, "_noNAs_raw_LD_values.csv"))
  write.csv(sPCA_strain_specific_no_NAs$df_splsda_raw_loadings,  paste0("results/preprint_figures/sPLS-DA_plots/strain_specific/", clean_strain, "_noNAs_raw_LD_loadings.csv"))
  
}




