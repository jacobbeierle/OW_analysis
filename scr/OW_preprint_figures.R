

#Load libraries and functions----
library(tidyverse)
library(janitor)
library(roxygen2)

#Jake's functions for OW project
source("scr/OW_preprint_functions.R")

#Set variables and directories----

#Set maximum % missing data and minimum number of not NA values for NA filtering
na.filtering.thresholds <- c(50, 3)


#Set working directory, import, and clead data----
setwd("C:/Users/beierj/Desktop/OW_preprint_analysis/")

#Import data and clean Nextflow names
data.nextflow.raw <- read.csv("OW_final_nextflow_dataset.csv") %>% 
  clean_names()


#Subset data to just observations for final analysis
data.nextflow.raw$tx[grep("aseline", data.nextflow.raw$network_filename)] <- "Naive"
#Filter only Naive and low chronic mice, remove fecal boli
data.nextflow.raw <- data.nextflow.raw %>% 
  filter(tx == "Naive" | tx == "10-50_1/day") %>% 
  filter(strain != "C3H/HeJ") %>% 
  select(!x0:x149) %>% 
  select(!c(ll, inter_inj, file_name, pen_id, cohort))

#Create a summary table of the number of mice with only baseline, only withdrawal, or both observations----
strain_category_summary <- data.nextflow.raw %>%
  select(mouse_id, strain, tx) %>%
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
  select(strain, `Naive only`, Both, `Withdrawal only`, everything()) %>%
  arrange(strain) %>%
  mutate(Total = rowSums(select(., -strain))) %>%
  bind_rows(
    summarise(., across(where(is.numeric), sum),
              strain = "Total")
  )
  
write_csv(strain_category_summary, "figs/preprint_figures/treatment_summary.csv")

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

pdf("figs/preprint_figures/tx_venn.pdf")
grid.draw(venn.plot)
dev.off()
#All Mice: Preparing data frames----
#   Removing features with too many NAs
#   Imputing missing data
#   Imputing missing mice (i.e. missing Naive or Withdrawal observations)

# Summarize NA count and percent by strain for each column
na_summary.all_strains <- make_na_summary(data.nextflow.raw, by_strain = TRUE) %>% 
  filter_na_summary(na.filtering.thresholds)

#Remove features that did not pass NA thresholds for appropriate imputation
data.nextflow.all <- data.nextflow.raw %>% 
  select(-c(na_summary.all_strains$feature))

#Median impute by strain and tx
data.nextflow.all_imputed <- median_imputation_by_strain_and_tx(data.nextflow.all)

#Complete missing BL data, then median impute by strain and tx
data.nextflow.all_completed_imputed <- complete_and_impute(data.nextflow.all, "mouse_id", "tx",
                                                           group_cols = c("strain", "tx"), 
                                                           value_cols = c(6:ncol(data.nextflow.all) ) )


#All Mice: Preparing data frames----

#Remove features with zero variance
no_var_cols <- identify_constant_cols(data.nextflow.all_imputed %>% filter(strain == "A/J"))

if(!is.null(no_var_cols)){
  data.nextflow.all_imputed <- data.nextflow.all_imputed %>% select(!c(no_var_cols$feature))
}

#Zscore transform



#sPCA

#LDA







