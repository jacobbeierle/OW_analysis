#----Load libraries, set working directory,and functions----
library(tidyverse)
library(gtable)
library(grid)
library(ComplexUpset)
library(ggupset)
#library(sPCAjake)

#Set working directory
setwd("C:/Users/beierj/OneDrive - The Jackson Laboratory/Desktop/OW_preprint_analysis/results/preprint_figures/lda_plots/")

#Jake's functions for OW project
source("../../../scr/OW_preprint_functions.R")
source("../../../scr/OW_package_functions.R")
#----Set values for figures up top----
n_top_features <- 50
upset_cols <- 20
#----Import data frames----
LDA_features <- list.files(pattern = "PC_LD1_feature_importance.csv", recursive = TRUE) %>% 
  read_csv(id = "strain") %>% 
  filter(!str_detect(strain, "noNAs")) %>% 
  mutate(strain = str_remove(strain, "_PC_LD1_feature_importance.csv"))%>%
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
      str_detect(strain, "high_activity_mice") ~ "High activity",
      str_detect(strain, "low_activity_mice") ~ "Low activity",
      str_detect(strain, "all_mice") ~ "All mice",
      TRUE ~ NA)
  )
colnames(LDA_features) <- c("strain", "feature", "comp1", "comp2")

#----Subset data to reasonable set of features per strain----

upset_df <- LDA_features %>% 
  dplyr::select(-comp2) %>% 
  mutate(abs_comp1 = abs(comp1)) %>% 
  group_by(strain) %>% 
  slice_max(abs_comp1, n = n_top_features) %>%
  mutate(feature_dir = ifelse(comp1 < 0, 
                          paste0(feature, "_negative"), 
                          paste0(feature, "_positive"))) %>% 
  ungroup() |> 
  group_by(feature_dir) %>%
  summarise(strains = list(unique(strain)))

#some minor qc to make sure the above code works
sets_data <- upset_df %>%
  separate_rows(strains, sep = "&") %>%  # Adjust separator if needed
  mutate(present = 1) %>%
  pivot_wider(names_from = strains, values_from = present, values_fill = 0) |> 
  filter(`High activity` == 0 & 
          `Low activity` == 0 &
          `All mice` == 0 &
          `SWR/J`  == 0 &
          `A/J` == 0 &
          `BALBc/J` == 1 &
          `129S1/SvlmJ`  == 0 &
          `AKR/J` == 0,
          `NOD/ShiLtJ` == 0 &
          `C57BL/6J` == 0 &
          `CAST/EiJ` == 0 &
          `DBA/2J` == 0)




# Main theme function for Up set plot------
theme_up_set <- function(base_size = 11, base_family = "") {
  theme_minimal(base_size = base_size, base_family = base_family) +
    theme(
      # Remove legend
      legend.position = "none",
      
      # Panel styling - clean and minimal
      panel.grid.major = element_blank(),
      panel.grid.minor = element_blank(),
      panel.background = element_rect(fill = "white", color = NA),
      panel.border = element_rect(fill = NA, color = "black", linewidth = 0.5),
      
      # Axis styling
      axis.line = element_blank(),
      axis.text.y = element_text(color = "transparent"),
      axis.text = element_text(color = "black", size = rel(0.9)),
      #axis.title = element_text(color = "black", size = rel(1.0), face = "bold"),
      axis.title = element_text(color = "black", size = rel(2)),
      axis.title.y = element_text(vjust = -15),
      
      # Plot styling
      plot.background = element_rect(fill = "white", color = NA),
      plot.title = element_text(face = "bold", size = rel(1.2), hjust = 0.5),
      plot.margin = margin(10, 10, 10, 10)
    ) +
    theme_combmatrix(
      combmatrix.label.text = element_text(size = 12, color = "black"),
      combmatrix.panel.point.size = 2.5,
      combmatrix.panel.line.size = .75,
      combmatrix.panel.striped.fill = c("white", "grey95"),
      combmatrix.label.height = unit(2, "in")
    )
}

#Create Upstep figure ----

upset.fig<- upset_df %>%
  ggplot(aes(x=strains)) +
    geom_bar(aes(fill = after_stat(count))) +
    geom_text(stat = 'count', aes(label = after_stat(count)), 
              vjust = -.4, size = 5, fontface = "bold") +
    labs(x= NULL, y = "LDA features") +
    scale_x_upset(n_intersections = 23, order_by = "freq") +
    #scale_x_upset() +
    scale_fill_gradient(low = "pink", high = "#B91C1C", guide = "none") +  # Light pink to dark red
    scale_y_continuous(limits = c(0, 40), breaks = seq(5, 20, 5), expand = c(0.01, 0)) +
    theme_up_set()



upset.fig

print_fixed_panel_size(upset.fig, "LDA_feat_upset.pdf", height = 2.5, width = 6.6)



#----Raw feature LDA overlap----
raw_LDA_features <- list.files(pattern = "raw_LD_feature_loadings.csv", recursive = TRUE, full.names = FALSE) %>% 
  read_csv(id = "strain") %>% 
  filter(!str_detect(strain, "noNAs")) %>% 
  mutate(strain = str_remove(strain, "_raw_LD_feature_loadings.csv"),
         strain = str_remove(strain, "results/preprint_figures/lda_plots/"),
         strain = str_remove(strain, "strain_specific/"),
         strain = str_remove(strain, "deltas/"))%>%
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
      str_detect(strain, "high_activity_mice") ~ "High activity",
      str_detect(strain, "low_activity_mice") ~ "Low activity",
      str_detect(strain, "all_mice") ~ "All mice",
      TRUE ~ NA)
  )
colnames(raw_LDA_features) <- c("strain", "feature", "comp1", "comp2")

upset_df_raw <- raw_LDA_features %>% 
  dplyr::select(-comp2) %>% 
  mutate(abs_comp1 = abs(comp1)) %>% 
  group_by(strain) %>% 
  slice_max(abs_comp1, n = n_top_features) %>%
  mutate(feature_dir = ifelse(comp1 < 0, 
                              paste0(feature, "_negative"), 
                              paste0(feature, "_positive"))) %>% 
  ungroup() |> 
  group_by(feature_dir) %>%
  summarise(strains = list(unique(strain)))

upset_raw.fig<- upset_df_raw %>%
  ggplot(aes(x=strains)) +
  geom_bar(aes(fill = after_stat(count))) +
  geom_text(stat = 'count', aes(label = after_stat(count)), 
            vjust = -.4, size = 5, fontface = "bold") +
  labs(x= NULL, y = "LDA features") +
  scale_x_upset(n_intersections = 23, order_by = "freq") +
  #scale_x_upset() +
  scale_fill_gradient(low = "pink", high = "#B91C1C", guide = "none") +  # Light pink to dark red
  scale_y_continuous(limits = c(0, 50), breaks = seq(5, 20, 5), expand = c(0.01, 0)) +
  theme_up_set()



upset_raw.fig

print_fixed_panel_size(upset_raw.fig, "LDA_raw_feat_upset.pdf", height = 2.5, width = 6.6)
#----No NA features----

LDA_features_noNAs <- list.files(pattern = "_LD_loadings.csv") %>% 
  read_csv(id = "strain") %>% 
  filter(str_detect(strain, "noNAs")) %>% 
  mutate(strain = str_remove(strain, "_noNAs_LD_loadings.csv"))%>%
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
      str_detect(strain, "all_mice") ~ "All mice"
    ))
colnames(LDA_features_noNAs) <- c("strain", "feature", "comp1", "comp2")


upset_df_noNAs <- LDA_features_noNAs %>% 
  dplyr::select(-comp2) %>% 
  mutate(abs_comp1 = abs(comp1)) %>% 
  group_by(strain) %>% 
  slice_max(abs_comp1, n = n_top_features) %>%
  mutate(feature = ifelse(comp1 < 0, 
                          paste0(feature, "_negative"), 
                          paste0(feature, "_positive"))) %>% 
  group_by(feature) %>%
  summarise(strains = list(unique(strain)), .groups = 'drop')




upset.fig_noNAs<- upset_df_noNAs %>%
  ggplot(aes(x=strains)) +
  geom_bar(aes(fill = after_stat(count))) +
  geom_text(stat = 'count', aes(label = after_stat(count)), 
            vjust = -.4, size = 5, fontface = "bold") +
  labs(x= NULL, y = "LDA features") +
  scale_x_upset(n_intersections = 23) +
  scale_fill_gradient(low = "pink", high = "#B91C1C", guide = "none") +  # Light pink to dark red
  scale_y_continuous(limits = c(0, 24.5), breaks = seq(5, 20, 5), expand = c(0.01, 0)) +
  theme_up_set()
#upset.fig

print_fixed_panel_size(upset.fig_noNAs, "LDA_feat_upset_noNAs.pdf", height = 2.5, width = 6.6)


