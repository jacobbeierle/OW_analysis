


#Load libraries, set working directory,and functions----
library(tidyverse)
library(gtable)
library(grid)
library(RColorBrewer)

#Set working directory
setwd("C:/Users/beierj/Desktop/OW_preprint_analysis/")

#Jake's functions for OW project
source("scr/OW_preprint_functions.R")

#Set variables and directories----

#Set maximum % missing data and minimum number of not NA values for NA filtering
na.filtering.thresholds <- c(50, 3)

#Set dimensions for figures
strain_delta_fig.width <- 10
strain_delta_fig.height <- 10

#Import data----
data.nextflow_delta <- read.csv("results/all_mouse_imputed_completed_deltas.csv")


#Find features that have the highest differences between strains and plot-----
# I use Z score here to normalize difference in magnitude of units
strain_avg_deltas <- cbind(data.nextflow_delta[2], scale(data.nextflow_delta[-c(1:3)]) ) %>%
  group_by(strain) %>% 
  summarise(across(where(is.numeric), 
                   ~mean(.x, na.rm = TRUE),
                   .names = "{.col}")) %>% 
  ungroup() %>%
  summarise(across(where(is.numeric), 
                   list(range = ~max(.x, na.rm = TRUE) - min(.x, na.rm = TRUE)),
                   .names = "{.col}")) %>% 
  t() %>% as.data.frame() %>% 
  rownames_to_column(var = "feature") %>%
  slice_max(V1, n = 100)


#Plot those bad boys all in one PDF to choose the best for the paper----
#Plot as facet wrap
p2 <- data.nextflow_delta %>% 
  dplyr::select(strain, strain_avg_deltas$feature) %>% 
  pivot_longer(
    cols = where(is.numeric),
    names_to = "feature",
    values_to = "value"
  ) %>% 
  mutate(feature = factor(feature, levels = strain_avg_deltas$feature)) %>%
  arrange(feature) %>% 
  ggplot(aes(x = strain, y = value, group = strain, fill = strain)) +
    stat_summary(geom = "col") +
    geom_jitter(height = 0, width = 0.3, alpha = .3) +
    stat_summary(geom = "errorbar") +
    facet_wrap(facets = "feature", scales = "free_y", nrow = 20) +
    labs(y = NULL, x = NULL) +
    theme_strain_deltas() +
    theme(strip.text = element_text(size = rel(1.3), face = "bold"))

pdf("results/preprint_figures/strain_deltas/strain_pheno_max_var_survey_facet.pdf", 
    width = 20, height = 70)
print(p2)
dev.off()
  


#Identify and plot features that are consistently altered across strain----

high_consistency_wd_features <- select_consistent_features(data.nextflow_delta) %>% 
  filter(
    feature != "mouse_id",
    directional_consistency > .7
    ) %>% 
  arrange(desc(signal_to_noise)) %>% 
  slice_max(signal_to_noise, n = 100)


#Plot as facet wrap
p2 <- data.nextflow_delta %>% 
  dplyr::select(strain, high_consistency_wd_features$feature) %>% 
  pivot_longer(
    cols = where(is.numeric),
    names_to = "feature",
    values_to = "value"
  ) %>% 
  mutate(feature = factor(feature, levels = high_consistency_wd_features$feature)) %>%
  arrange(feature) %>% 
  ggplot(aes(x = strain, y = value, group = strain, fill = strain)) +
    stat_summary(geom = "col") +
    geom_jitter(height = 0, width = 0.3, alpha = .3) +
    stat_summary(geom = "errorbar") +
    facet_wrap(facets = "feature", scales = "free_y", nrow = 20) +
    labs(y = NULL, x = NULL) +
    theme_strain_deltas() +
    theme(strip.text = element_text(size = rel(1.3), face = "bold"))

pdf("results/preprint_figures/strain_deltas/strain_pheno_consistent_pheno_survey_facet.pdf", 
    width = 20, height = 70)
print(p2)
dev.off()

#----Find phenos with differing directional effects----
opposite_wd_features <- select_consistent_features(data.nextflow_delta) %>% 
  filter(
    feature != "mouse_id",
    directional_consistency < .6 & directional_consistency > .4,
    prop_zero < 0.35
  ) 

#----Plot figures for strain delta figure----

strain_delta.colors <- brewer.pal(8, "Dark2")
strain_delta.colors <- c( strain_delta.colors, "#E0E0E0", "#666666")


theme_strain_deltas <- function(base_size = 11, base_family = "") {
  theme_minimal(base_size = base_size, base_family = base_family) +
    theme(
      # Remove legend
      legend.position = "none",
      
      # Panel styling - clean and minimal
      panel.grid.major = element_blank(),
      panel.grid.minor = element_blank(),
      panel.background = element_rect(fill = "white", color = NA),
      panel.border = element_rect(fill = NA, color = "black", linewidth = 0.5),
      
      # Axis styling - no ticks
      axis.line = element_blank(),
      axis.ticks = element_blank(),
      axis.text = element_text(color = "black", size = rel(0.9)),
      axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1, face = "bold"),
      axis.title = element_text(color = "black", size = rel(1.0), face = "bold"),
      
      # Plot styling
      plot.background = element_rect(fill = "white", color = NA),
      plot.title = element_text(face = "bold", size = rel(1.2), hjust = 0.5),
      plot.margin = margin(10, 10, 10, 10)
    )
}

plot_delta <- function(df, yaxis, yaxis_lab = NULL, x_axis = "strain", width = 1.5, height = 3){
  p1 <- df %>% 
    ggplot(aes(x = .data[[x_axis]], y = .data[[yaxis]], group = .data[["strain"]], fill = .data[["strain"]])) +
    stat_summary(geom = "col") +
    geom_jitter(height = 0, width = 0.15, alpha = .3) +
    stat_summary(geom = "errorbar", width = 0.5) +
    labs(y = bquote(bold(Delta ~ .(yaxis_lab))),
         x = NULL) +
    theme_strain_deltas() +
    scale_fill_manual(values = strain_delta.colors) +
    theme(strip.text = element_text(size = rel(1.3), face = "bold"))
  
  print_fixed_panel_size(p1, paste0("results/preprint_figures/strain_deltas/", yaxis, ".pdf"),
                         width = width, height = height)
  return(p1)
}



plot_delta(data.nextflow_delta, "bin_sum_30_freezing_bout_behavior", "Freezing bouts, 30m")
#plot_delta(data.nextflow_delta, "bin_sum_30_freezing_time_secs", "Freezing time (min), 30m")
plot_delta(data.nextflow_delta, "bin_sum_30_jumping_bout_behavior", "Jumping bouts, 30m")
plot_delta(data.nextflow_delta, "bin_sum_60_jumping_bout_behavior", "Jumping bouts, 60m")

#Locomotion
plot_delta(data.nextflow_delta, "bin_sum_30_locomotion_distance_cm_threshold", "Locomotion, 30m")
plot_delta(data.nextflow_delta, "bin_sum_60_locomotion_distance_cm_threshold", "Locomotion, 60m")
plot_delta(data.nextflow_delta, "bin_sum_120_locomotion_distance_cm_threshold", "Locomotion, 120m")

plot_delta(data.nextflow_delta, "bin_sum_30_sap_bout_behavior", "Stretch attend bouts, 30m")
plot_delta(data.nextflow_delta, "bin_sum_60_sap_bout_behavior", "Stretch attend bouts, 60m")

#rearing
plot_delta(data.nextflow_delta, "bin_sum_30_rearing_supported_bout_behavior", "Supported rearing bouts, 30m")
plot_delta(data.nextflow_delta, "bin_sum_60_rearing_supported_bout_behavior", "Supported rearing bouts, 60m")

plot_delta(data.nextflow_delta, "bin_sum_30_rearing_supported_time_secs", "Supported rearing time, 30m")

#Step length
plot_delta(data.nextflow_delta, "step_length_10", "Step length, 10m/s")
plot_delta(data.nextflow_delta, "step_length_15", "Step length, 15m/s")
plot_delta(data.nextflow_delta, "step_length_20", "Step length, 20m/s")
#Step width
plot_delta(data.nextflow_delta, "step_width_10", "Step width, 10m/s")
plot_delta(data.nextflow_delta, "step_width_15", "Step width, 15m/s")
plot_delta(data.nextflow_delta, "step_width_20", "Step width, 20m/s")


#corner facing
plot_delta(data.nextflow_delta, "bin_sum_30_corner_facing_time_secs", "Corner facing (m), 30 min")
plot_delta(data.nextflow_delta, "bin_sum_30_wall_facing_time_secs", "Wall facing (m), 30 min")




data.nextflow_delta$bin_sum_30_corner_facing_time_secs














#temp sandbox------------------
#Plot as separate figs
pdf("results/preprint_figures/strain_deltas/strain_pheno_survey.pdf", 
    width = strain_delta_fig.width, height = strain_delta_fig.height)

for(i in 1:nrow(strain_avg_deltas)){
  feature_to_plot <- strain_avg_deltas$feature[i]
  
  p1 <- data.nextflow_delta %>%  
    dplyr::select(strain, strain_avg_deltas$feature[i]) %>% 
    rename(feature = strain_avg_deltas$feature[i]) %>% 
    ggplot(aes(x = strain, y = feature, group = strain, fill = strain)) +
      stat_summary(geom = "col") +
      geom_jitter(height = 0, width = 0.3, alpha = .3) +
      stat_summary(geom = "errorbar") +
      labs(y = paste(strain_avg_deltas$feature[i]), 
           x = NULL) +
      theme_strain_deltas()
  
  print(p1)
}

dev.off()
  
  
data.nextflow_delta %>% 
  ggplot(aes(x = strain, y = bin_sum_30_freeze_bout_behavior, group = strain, fill = strain)) +
  stat_summary(geom = "col") +
  geom_jitter(height = 0, width = 0.3, alpha = .3) +
  stat_summary(geom = "errorbar") +
  labs(x = NULL) +
  theme_strain_deltas()
  
data.nextflow_delta %>% 
  ggplot(aes(x = strain, y = bin_sum_30_jumping_bout_behavior, group = strain, fill = strain)) +
  stat_summary(geom = "col") +
  geom_jitter(height = 0, width = 0.3, alpha = .3) +
  stat_summary(geom = "errorbar") +
  labs(x = NULL) +
  theme_strain_deltas()
  
  
  