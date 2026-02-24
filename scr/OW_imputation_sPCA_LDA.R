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

#Set working directory
setwd("C:/Users/beierj/Desktop/OW_preprint_analysis/")

#Jake's functions for OW project
source("scr/OW_preprint_functions.R")

#----Set variables and directories----

#Set maximum % missing data and minimum number of not NA values for NA filtering
na.filtering.thresholds <- c(50, 3)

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
#----All Mice: Generating sPCA and LDA figures----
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

#baseline$mouse_id == withdrawal$mouse_id
#sum(colnames(baseline) != colnames(withdrawal))

#Merge metadata with subtracted features
data.nextflow.all_mouse_imputed_completed_deltas <- cbind(withdrawal[c(1:3)], (withdrawal[-c(1:3)] - baseline[-c(1:3)]))
#Write csv
write.csv(data.nextflow.all_mouse_imputed_completed_deltas, "results/all_mouse_imputed_completed_deltas.csv", row.names = FALSE)



#----All Mice: create sPCA figures----
sPCA_all_mice <- sPCA_LDA_by_tx(data.nextflow.all_imputed)

#sPCA figures
print_fixed_panel_size(sPCA_all_mice$fig_sPCA, "results/preprint_figures/sPCA_plots/all_mice_sPCA.pdf", sPCA.width, sPCA.height)
print_fixed_panel_size(sPCA_all_mice$fig_sPC_explained_var, "results/preprint_figures/sPCA_plots/all_mice_PC_var_explained.pdf")
print_fixed_panel_size(sPCA_all_mice$fig_sPCA_PC1_loadings, "results/preprint_figures/sPCA_plots/all_mice_PC1_loadings.pdf", width = 80)
#sPCA tables
write.csv(sPCA_all_mice$df_sPCA_vals_per_mouse, "results/preprint_figures/sPCA_plots/all_mice_PC_values.csv", row.names = FALSE)
write.csv(sPCA_all_mice$df_sPCA_feature_loadings_df, "results/preprint_figures/sPCA_plots/all_mice_PC_loadings.csv")

#LDA figures
print_fixed_panel_size(sPCA_all_mice$fig_tx_LDA, "results/preprint_figures/lda_plots/all_mice_tx_LDA.pdf", LDA.width, LDA.height)
print_fixed_panel_size(sPCA_all_mice$fig_tx_LDA_LD1_loadings, "results/preprint_figures/lda_plots/all_mice_tx_LD1_loadings.pdf", width = 20)
#LDA tables
write.csv(sPCA_all_mice$df_tx_LDA_val_per_mouse, "results/preprint_figures/lda_plots/all_mice_LD_values.csv")
write.csv(sPCA_all_mice$df_tx_LDA_loadings, "results/preprint_figures/lda_plots/all_mice_LD_loadings.csv")


#Strain specific: Generating sPCA and LDA figures----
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
  sPCA_strain_specific <- sPCA_LDA_by_tx(data.nextflow.strain_specific_imputed, sPCA_ncomp = strains$ncomp[i])
  
  #sPCA figures
  print_fixed_panel_size(sPCA_strain_specific$fig_sPCA, paste0("results/preprint_figures/sPCA_plots/", clean_strain, "_sPCA.pdf"), sPCA.width, sPCA.height)
  print_fixed_panel_size(sPCA_strain_specific$fig_sPC_explained_var, paste0("results/preprint_figures/sPCA_plots/", clean_strain, "_PC_var_explained.pdf"))
  print_fixed_panel_size(sPCA_strain_specific$fig_sPCA_PC1_loadings, paste0("results/preprint_figures/sPCA_plots/", clean_strain, "_PC1_loadings.pdf"), width = 80)
  #sPCA tables
  write.csv(sPCA_strain_specific$df_sPCA_vals_per_mouse, paste0("results/preprint_figures/sPCA_plots/", clean_strain, "_PC_values.csv"), row.names = FALSE)
  write.csv(sPCA_strain_specific$df_sPCA_feature_loadings_df, paste0("results/preprint_figures/sPCA_plots/", clean_strain, "_PC_loadings.csv"))
  
  #LDA figures
  print_fixed_panel_size(sPCA_strain_specific$fig_tx_LDA, paste0("results/preprint_figures/lda_plots/", clean_strain, "_tx_LDA.pdf"), sPCA.width, sPCA.height)
  print_fixed_panel_size(sPCA_strain_specific$fig_tx_LDA_LD1_loadings, paste0("results/preprint_figures/lda_plots/", clean_strain, "_tx_LD1_loadings.pdf"), width = 20)
  write.csv(sPCA_strain_specific$df_tx_LDA_val_per_mouse, paste0("results/preprint_figures/lda_plots/", clean_strain, "_LD_values.csv"))
  write.csv(sPCA_strain_specific$df_tx_LDA_loadings, paste0("results/preprint_figures/lda_plots/", clean_strain, "_LD_loadings.csv"))
  
}


#----Delta Mice: create sPCA/LDA figures----

strain_delta.colors <- brewer.pal(8, "Dark2")
strain_delta.colors <- c( strain_delta.colors, "#9E9E9E", "#545454")

strain_delta_loco.colors <- brewer.pal(9, "Greens")[4:9]
strain_delta_loco_LDA.colors <- brewer.pal(9, "Greens")[3:9]


#Remove features with zero variance or one data point with varying value
no_var_cols <- identify_constant_cols(data.nextflow.all_mouse_imputed_completed_deltas)

if(!is.null(no_var_cols)){
  df <- data.nextflow.all_mouse_imputed_completed_deltas %>% dplyr::select(!c(no_var_cols$feature))
} else{df <- data.nextflow.all_mouse_imputed_completed_deltas}

#Zscore transform
df.zscore <- as.data.frame(sapply(df[4:ncol(df)], function(x) as.vector(scale(x))))

#Create the sPCA object with n_comp components
pca.results <- mixOmics::spca(df.zscore, ncomp = 15)

#Extract the explained variance of each PC, plot for visualization
explained_var <- as.data.frame(pca.results[["prop_expl_var"]]) |> 
  rownames_to_column(var = "PC") |> 
  mutate(PC = str_remove(PC, "PC")) |> 
  mutate(PC = as.numeric(PC)) |> 
  ggplot(aes(PC, X)) +
  geom_col()

#Make a dataframe with the first 2 principle components to plot
dfpc <- pca.results$X %*% pca.results$loadings[[1]] |>
  bind_cols(df |> dplyr::select(strain, mouse_id)) |>
  mutate(strain = factor(strain)) %>% 
  left_join(data.frame(mouse_id = baseline$mouse_id, locomotion = baseline$bin_sum_60_locomotion_distance_cm_threshold/100))
#is.na(dfpc$locomotion)

#plot each mouse by the first 2 principle components, colored by tx
p1 <- dfpc |>
  ggplot(aes(x = PC1, y = PC2, group = strain)) +
  geom_point(size = 2.5, aes(color = strain)) +
  #stat_ellipse(geom = "polygon", aes(color = tx), alpha = 0) +
  scale_color_manual(values = strain_delta.colors) +
  labs(
    x = paste0("PC1 (", round(pca.results$prop_expl_var$X[1], 2)*100, "%)"),
    y = paste0("PC2 (", round(pca.results$prop_expl_var$X[2], 2)*100, "%)")
  ) +
  theme_sPCA_LDA()
p1

print_fixed_panel_size(p1, "results/preprint_figures/lda_plots/all_deltas_by_strain.pdf", width = 3, height = 3)

p2 <- dfpc |>
  ggplot(aes(x = PC1, y = PC2)) +
  geom_point(size = 2.5, aes(color = locomotion)) +
  scale_color_gradientn(colors = brewer.pal(9, "Greens")[4:9], limits = c(0, 300),
                        guide = guide_colorbar(reverse = FALSE)) +
  #stat_ellipse(geom = "polygon", aes(color = tx), alpha = 0) +
  #scale_color_manual(values = strain_delta.colors) +
  labs(
    x = paste0("PC1 (", round(pca.results$prop_expl_var$X[1], 2)*100, "%)"),
    y = paste0("PC2 (", round(pca.results$prop_expl_var$X[2], 2)*100, "%)"),
    color = "Baseline\nLocomotion"
  ) +
  theme_minimal(base_size = 11, base_family = "") +
  theme(
    #Legend styling
    legend.title = element_text(face = "bold"),
    # Panel styling - clean and minimal
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    panel.background = element_rect(fill = "white", color = NA),
    panel.border = element_rect(fill = NA, color = "black", linewidth = 0.5),
    
    # Axis styling - no ticks
    axis.line = element_blank(),
    axis.ticks = element_blank(),
    axis.text = element_text(color = "black", size = rel(1.2)),
    axis.title = element_text(color = "black", size = rel(1.8), face = "bold"),
    
    # Plot styling
    plot.background = element_rect(fill = "white", color = NA),
    plot.title = element_text(face = "bold", size = rel(1.2), hjust = 0.5),
    plot.margin = margin(10, 10, 10, 10)
  )
p2

print_fixed_panel_size(p2, "results/preprint_figures/lda_plots/all_deltas_by_loco.pdf", width = 3, height = 3)

df <- df %>% 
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
  ))

#Generating the LDA from the sparse PCA
Y <- df |> pull(activity) |> as.factor()
res <- splsda(df.zscore, Y)

#Create data frame with LDA loadings
dff <- res$X %*% res$loadings[[1]] |>
  bind_cols(df |> dplyr::select(strain, mouse_id, activity)) |>
  mutate(tx = factor(activity))



p3 <- dff |> ggplot(aes(x = comp1, y = comp2)) + 
  geom_point(size = 1.75, aes(color = activity)) + 
  #stat_ellipse(geom = "polygon", aes(color = tx), alpha = 0, level = 0.99) + 
  #scale_color_manual(values = withdrawal_colors) +
  #flabs(x = latex2exp::TeX("$LD_\\1$"), y = latex2exp::TeX("$LD_\\2$")) +
  labs(x = latex2exp::TeX("$\\textbf{LD}_{\\textbf{1}}$"), 
       y = latex2exp::TeX("$\\textbf{LD}_{\\textbf{2}}$"),
       color = "Strain\nActivity") +
  theme(
    #Legend styling
    legend.position = "none",
    legend.title = element_text(face = "bold"),
    legend.text = element_text(size = rel(1)),
    
    # Panel styling - clean and minimal
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    panel.background = element_rect(fill = "white", color = NA),
    panel.border = element_rect(fill = NA, color = "black", linewidth = 0.5),
    
    # Axis styling - no ticks
    axis.line = element_blank(),
    axis.ticks = element_blank(),
    axis.text = element_text(color = "black", size = rel(1.2)),
    axis.title = element_text(color = "black", size = rel(1.8), face = "bold"),
    
    # Plot styling
    plot.background = element_rect(fill = "white", color = NA),
    plot.title = element_text(face = "bold", size = rel(1.2), hjust = 0.5),
    plot.margin = margin(10, 10, 10, 10)
  )


p3
print_fixed_panel_size(p3, "results/preprint_figures/lda_plots/all_deltas_LDA_activity.pdf", width = 3, height = 3)


p5 <- dff |> ggplot(aes(x = comp1, y = comp2)) + 
  geom_point(size = 1.75, aes(color = strain)) + 
  #stat_ellipse(geom = "polygon", aes(color = tx), alpha = 0, level = 0.99) + 
  #scale_color_manual(values = withdrawal_colors) +
  #flabs(x = latex2exp::TeX("$LD_\\1$"), y = latex2exp::TeX("$LD_\\2$")) +
  labs(x = latex2exp::TeX("$\\textbf{LD}_{\\textbf{1}}$"), 
       y = latex2exp::TeX("$\\textbf{LD}_{\\textbf{2}}$")) +
  theme_LDA()
p5

#theme_minimal(base_size = 12) +  
#theme(axis.text.x = element_text(size = 12), axis.text.y = element_text(size = 12), 
#      strip.text = element_text(size = 15), axis.title.x = element_text(size = 14), 
#      axis.title.y = element_text(size = 14), legend.text = element_text(size=14), 
#      legend.title = element_text(size=14)) + 
#guides(color = guide_legend(title = "tx"))


#Filter and order the LD feature for easier visualization
df_loadings <- res$loadings[[1]] |> as.data.frame() |>
  rownames_to_column(var = "Feature") |>
  filter(abs(comp1) > 0.05)

df_loadings$Feature <- factor(df_loadings$Feature, levels = df_loadings$Feature)


df_loadings <- res$loadings[[1]] |> as.data.frame() |> rownames_to_column(var = "Feature") |> filter(abs(comp1) > 0.05)
df_loadings$Feature <- factor(df_loadings$Feature, levels = df_loadings$Feature)
p4 <- df_loadings %>% 
  mutate(abs_comp1 = abs(comp1))|>
  slice_max(abs_comp1, n=50) %>% 
  ggplot(aes(x = Feature, y = comp1)) +
  geom_bar(stat = "identity", color = 'black') +
  theme_classic(base_size = 12) +
  labs(x = "Feature", y = latex2exp::TeX("Loading")) +
  theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5),
        axis.title.x = element_text(size = 14),
        axis.title.y = element_text(size = 14))
p4


print_fixed_panel_size(p4, "results/preprint_figures/lda_plots/all_deltas_LDA_activity_loadings.pdf", width = 12, height = 3)



df_loadings %>% 
  mutate(abs_comp1 = abs(comp1)) %>% 
  slice_max(abs_comp1, n = 25)












#sPCA and LDAs with no imputation, removing any feature with an NA col----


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
sPCA_all_mice_noNAs <- sPCA_LDA_by_tx(data.nextflow.all_noNAs)

#sPCA figures
print_fixed_panel_size(sPCA_all_mice_noNAs$fig_sPCA, "results/preprint_figures/sPCA_plots/all_mice_noN_noNAs_sPCA.pdf", sPCA.width, sPCA.height)
print_fixed_panel_size(sPCA_all_mice_noNAs$fig_sPC_explained_var, "results/preprint_figures/sPCA_plots/all_mice_noNAs_PC_var_explained.pdf")
print_fixed_panel_size(sPCA_all_mice_noNAs$fig_sPCA_PC1_loadings, "results/preprint_figures/sPCA_plots/all_mice_noNAs_PC1_loadings.pdf", width = 80)
#sPCA tables
write.csv(sPCA_all_mice_noNAs$df_sPCA_vals_per_mouse, "results/preprint_figures/sPCA_plots/all_mice_noNAs_PC_values.csv", row.names = FALSE)
write.csv(sPCA_all_mice_noNAs$df_sPCA_feature_loadings_df, "results/preprint_figures/sPCA_plots/all_mice_noNAs_PC_loadings.csv")

#LDA figures
print_fixed_panel_size(sPCA_all_mice_noNAs$fig_tx_LDA, "results/preprint_figures/lda_plots/all_mice_noNAs_tx_LDA.pdf", LDA.width, LDA.height)
print_fixed_panel_size(sPCA_all_mice_noNAs$fig_tx_LDA_LD1_loadings, "results/preprint_figures/lda_plots/all_mice_noNAs_tx_LD1_loadings.pdf", width = 20)
#LDA tables
write.csv(sPCA_all_mice_noNAs$df_tx_LDA_val_per_mouse, "results/preprint_figures/lda_plots/all_mice_noNAs_LD_values.csv")
write.csv(sPCA_all_mice_noNAs$df_tx_LDA_loadings, "results/preprint_figures/lda_plots/all_mice_noNAs_LD_loadings.csv")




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
  sPCA_strain_specific <- sPCA_LDA_by_tx(data.nextflow.strain_specific, sPCA_ncomp = strains$ncomp[i])
  
  #sPCA figures
  print_fixed_panel_size(sPCA_strain_specific$fig_sPCA, paste0("results/preprint_figures/sPCA_plots/", clean_strain, "_noNAs_sPCA.pdf"), sPCA.width, sPCA.height)
  print_fixed_panel_size(sPCA_strain_specific$fig_sPC_explained_var, paste0("results/preprint_figures/sPCA_plots/", clean_strain, "_noNAs_PC_var_explained.pdf"))
  print_fixed_panel_size(sPCA_strain_specific$fig_sPCA_PC1_loadings, paste0("results/preprint_figures/sPCA_plots/", clean_strain, "_noNAs_PC1_loadings.pdf"), width = 80)
  #sPCA tables
  write.csv(sPCA_strain_specific$df_sPCA_vals_per_mouse, paste0("results/preprint_figures/sPCA_plots/", clean_strain, "_noNAs_PC_values.csv"), row.names = FALSE)
  write.csv(sPCA_strain_specific$df_sPCA_feature_loadings_df, paste0("results/preprint_figures/sPCA_plots/", clean_strain, "_noNAs_PC_loadings.csv"))
  
  #LDA figures
  print_fixed_panel_size(sPCA_strain_specific$fig_tx_LDA, paste0("results/preprint_figures/lda_plots/", clean_strain, "_noNAs_tx_LDA.pdf"), sPCA.width, sPCA.height)
  print_fixed_panel_size(sPCA_strain_specific$fig_tx_LDA_LD1_loadings, paste0("results/preprint_figures/lda_plots/", clean_strain, "_noNAs_tx_LD1_loadings.pdf"), width = 20)
  write.csv(sPCA_strain_specific$df_tx_LDA_val_per_mouse, paste0("results/preprint_figures/lda_plots/", clean_strain, "_noNAs_LD_values.csv"))
  write.csv(sPCA_strain_specific$df_tx_LDA_loadings, paste0("results/preprint_figures/lda_plots/", clean_strain, "_noNAs_LD_loadings.csv"))
  
}





