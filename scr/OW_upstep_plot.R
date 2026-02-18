#----Load libraries, set working directory,and functions----
library(tidyverse)
library(gtable)
library(grid)
library(ComplexUpset)
library(ggupset)


#Set working directory
setwd("C:/Users/beierj/Desktop/OW_preprint_analysis/results/preprint_figures/lda_plots/")

#Jake's functions for OW project
source("../../../scr/OW_preprint_functions.R")

#----Set values for figures up top----
n_top_features <- 25
upset_cols <- 20
#----Import data frames----
LDA_features <- list.files(pattern = "_LD_loadings.csv") %>% 
  read_csv(id = "strain") %>% 
  mutate(strain = str_remove(strain, "_LD_loadings.csv"))%>%
  mutate(
    strain = case_when(
      str_detect(strain, "SWR") ~ "SWR/J",
      str_detect(strain, "AJ") ~ "A/J",
      str_detect(strain, "BALBcJ") ~ "BALBc/J",
      str_detect(strain, "129S1SvlmJ") ~ "129S1/SvlmJ",
      str_detect(strain, "AKRJ") ~ "AKR/J",
      str_detect(strain, "NODShiLtJ") ~ "NOD/ShiLtJ",
      str_detect(strain, "C57BL6J") ~ "C57BL/6J",
      str_detect(strain, "CASTEiJ") ~ "CAST/EiJ",
      str_detect(strain, "DBA2J") ~ "DBA/2J",
      str_detect(strain, "all_mice") ~ "All mice",
      TRUE ~ NA)
  )

colnames(LDA_features) <- c("strain", "feature", "comp1", "comp2")

#LDA_features$strain[LDA_features$strain == "all_mice"]

#----Subset data to reasonable set of features per strain----

upset_df <- LDA_features %>% 
  dplyr::select(-comp2) %>% 
  mutate(abs_comp1 = abs(comp1)) %>% 
  group_by(strain) %>% 
  slice_max(abs_comp1, n = n_top_features) %>%
  mutate(feature = ifelse(comp1 < 0, 
                          paste0(feature, "_negative"), 
                          paste0(feature, "_positive"))) %>% 
  group_by(feature) %>%
  summarise(strains = list(unique(strain)), .groups = 'drop')


upset.fig<- upset_df %>%
  ggplot(aes(x=strains)) +
    geom_bar(aes(fill = after_stat(count))) +
    geom_text(stat = 'count', aes(label = after_stat(count)), 
              vjust = 1.5, size = 2.75, fontface = "bold") +
    labs(x= NULL, y = "Unique LDA features") +
    scale_x_upset(n_intersections = 22) +
    scale_fill_gradient(low = "pink", high = "#B91C1C", guide = "none") +  # Light pink to dark red
    scale_y_continuous(limits = c(0, 20.5), breaks = seq(5, 20, 5), expand = c(0.01, 0)) +
    theme_up_set()
#upset.fig

print_fixed_panel_size(upset.fig, "LDA_feat_upset.pdf", height = 2.5, width = 3.5)




