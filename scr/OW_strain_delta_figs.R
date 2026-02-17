





#Load libraries, set working directory,and functions----
library(tidyverse)
library(gtable)
library(grid)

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
  
  
  