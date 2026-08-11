#---- Load libraries and intitiate enviornment----
library(tidyverse)
library(grid)
library(janitor)
library(RColorBrewer)

setwd("C:/Users/beierj/OneDrive - The Jackson Laboratory/Desktop/OW_preprint_analysis")

source("src/utils.R")


#----Import data----
data.nextflow.raw <- read.csv("OW_final_nextflow_dataset.csv") %>%
  clean_names()

# Label baseline sessions as "Naive" (identified by filename keyword).
data.nextflow.raw$tx[grep("aseline", data.nextflow.raw$network_filename)] <- "Naive"

# Retain only mice used in the final analysis 
data.nextflow <- data.nextflow.raw %>%
  filter(strain != "C3H/HeJ") %>%
  filter(tx != "NAL") %>%
  filter( (inter_inj == 30 & tx == "Naive") | inter_inj == 120 ) %>%
  filter( tx == "Naive" | tx == "10-50_1/day" | ( (strain == "129S1/SvImJ" | strain =="BALB/cJ" | strain == "C57BL/6J" | strain == "DBA/2J") & tx == "20-100_2/day")) |> 
  dplyr::select(!x0:x149) %>%
  dplyr::select(!c(ll, inter_inj, file_name, pen_id, cohort)) |> 
  mutate(activity = case_when(
    strain == "129S1/SvImJ" ~ "Low",
    strain == "A/J" ~ "Low",
    strain == "AKR/J" ~ "Low",
    strain == "BALB/cJ" ~ "Low",
    strain == "C57BL/6J" ~ "High",
    strain == "CAST/EiJ" ~ "High",
    strain == "DBA/2J" ~ "High",
    strain == "NOD/ShiLtJ" ~ "High",
    strain == "SWR/J" ~ "High"
  )) %>%
  mutate(JAX_ID = case_when(
    strain == "129S1/SvImJ" ~ "002448",
    strain == "A/J" ~ "000646",
    strain == "AKR/J" ~ "000648",
    strain == "BALB/cJ" ~ "000651",
    strain == "C57BL/6J" ~ "000664",
    strain == "CAST/EiJ" ~ "000928",
    strain == "DBA/2J" ~ "000671",
    strain == "NOD/ShiLtJ" ~ "001976",
    strain == "SWR/J" ~ "000689"
  )) %>%
  relocate(activity)



#---- Summary of mice by strain and observation type (Naive only / Both / Withdrawal only).----
# Does not break groups down by sex.
strain_category_summary <- data.nextflow %>%
  dplyr::select(mouse_id, strain, tx, JAX_ID) %>%
  distinct() %>%
  group_by(mouse_id, strain, JAX_ID) %>%
  summarise(
    has_naive = any(tx == "Naive"),
    has_withdrawal = any(tx == "10-50_1/day"),
    has_high_withdrawal = any(tx == "20-100_2/day"),
    .groups = 'drop'
  ) %>%
  mutate(
    category = case_when(
      has_naive & has_withdrawal ~ "Withdrawal and Naive",
      has_naive & has_high_withdrawal ~ "High Withdrawal and Naive",
      has_naive & !has_withdrawal ~ "Naive only",
      !has_naive & has_withdrawal ~ "Withdrawal only",
      !has_naive & has_high_withdrawal ~ "High Withdrawal only",
      TRUE ~ "Other"
    )
  ) %>%
  group_by(strain, category, JAX_ID) %>%
  summarise(n_mice = n(), .groups = 'drop') %>%
  pivot_wider(names_from = category,
              values_from = n_mice,
              values_fill = 0) %>%
  dplyr::select(strain, JAX_ID, `Naive only`, `Withdrawal only`, `Withdrawal and Naive`, `High Withdrawal only`, `High Withdrawal and Naive`, everything()) %>%
  arrange(strain) %>%
  mutate(Total = rowSums(dplyr::select(., -strain, -JAX_ID))) %>%
  bind_rows(
    summarise(., across(where(is.numeric), sum),
              strain = "Total")
  )

write_csv(strain_category_summary, "results/preprint_figures/tables/treatment_summary.csv")


# Same summary broken down by sex.
strain_sex_category_summary <- data.nextflow %>%
  dplyr::select(mouse_id, strain, tx, sex, JAX_ID) %>%
  distinct() %>%
  group_by(mouse_id, strain, sex, JAX_ID) %>%
  summarise(
    has_naive = any(tx == "Naive"),
    has_withdrawal = any(tx == "10-50_1/day"),
    has_high_withdrawal = any(tx == "20-100_2/day"),
    .groups = 'drop'
  )  %>%
  mutate(
    category = case_when(
      has_naive & has_withdrawal ~ "Withdrawal and Naive",
      has_naive & has_high_withdrawal ~ "High Withdrawal and Naive",
      has_naive & !has_withdrawal ~ "Naive only",
      !has_naive & has_withdrawal ~ "Withdrawal only",
      !has_naive & has_high_withdrawal ~ "High Withdrawal only",
      TRUE ~ "Other"
    )
  ) %>%
  group_by(strain, category, sex, JAX_ID) %>%
  summarise(n_mice = n(), .groups = 'drop') %>%
  pivot_wider(names_from = category,
              values_from = n_mice,
              values_fill = 0) %>%
  dplyr::select(strain, sex, JAX_ID, `Naive only`, `Withdrawal only`, `Withdrawal and Naive`, `High Withdrawal only`, `High Withdrawal and Naive`, everything()) %>%
  arrange(strain, sex) %>%
  mutate(Total = rowSums(dplyr::select(., -c(strain, sex, , JAX_ID)))) %>%
  bind_rows(
    # Total rows must stay split by sex, so summarise within each sex.
    # Without .by these collapse into a single row of all mice pooled across sexes.
    summarise(., across(where(is.numeric), sum),
              strain = "Total", .by = sex)
  ) |>
  relocate(strain, sex)

write_csv(strain_sex_category_summary, "results/preprint_figures/tables/treatment_by_sex_summary.csv")


#---- Summary of mice by activity level and observation type (Naive only / Both / Withdrawal only).----
# Does not break groups down by sex.
activity_category_summary <- data.nextflow %>%
  dplyr::select(mouse_id, activity, tx) %>%
  distinct() %>%
  group_by(mouse_id, activity) %>%
  summarise(
    has_naive = any(tx == "Naive"),
    has_withdrawal = any(tx == "10-50_1/day"),
    has_high_withdrawal = any(tx == "20-100_2/day"),
    .groups = 'drop'
  ) %>%
  mutate(
    category = case_when(
      has_naive & has_withdrawal ~ "Withdrawal and Naive",
      has_naive & has_high_withdrawal ~ "High Withdrawal and Naive",
      has_naive & !has_withdrawal ~ "Naive only",
      !has_naive & has_withdrawal ~ "Withdrawal only",
      !has_naive & has_high_withdrawal ~ "High Withdrawal only",
      TRUE ~ "Other"
    )
  ) %>%
  group_by(activity, category) %>%
  summarise(n_mice = n(), .groups = 'drop') %>%
  pivot_wider(names_from = category,
              values_from = n_mice,
              values_fill = 0) %>%
  dplyr::select(activity, `Naive only`, `Withdrawal only`, `Withdrawal and Naive`, `High Withdrawal only`, `High Withdrawal and Naive`, everything()) %>%
  arrange(activity) %>%
  mutate(Total = rowSums(dplyr::select(., -activity))) %>%
  bind_rows(
    summarise(., across(where(is.numeric), sum),
              activity = "Total")
  ) |> 
  mutate(JAX_ID = NA) |> 
  relocate(activity, JAX_ID) |> 
  rename(strain = activity)

write_csv(activity_category_summary, "results/preprint_figures/tables/activity_summary.csv")


# Same summary broken down by sex.
activity_sex_category_summary <- data.nextflow %>%
  dplyr::select(mouse_id, activity, tx, sex) %>%
  distinct() %>%
  group_by(mouse_id, activity, sex) %>%
  summarise(
    has_naive = any(tx == "Naive"),
    has_withdrawal = any(tx == "10-50_1/day"),
    has_high_withdrawal = any(tx == "20-100_2/day"),
    .groups = 'drop'
  )  %>%
  mutate(
    category = case_when(
      has_naive & has_withdrawal ~ "Withdrawal and Naive",
      has_naive & has_high_withdrawal ~ "High Withdrawal and Naive",
      has_naive & !has_withdrawal ~ "Naive only",
      !has_naive & has_withdrawal ~ "Withdrawal only",
      !has_naive & has_high_withdrawal ~ "High Withdrawal only",
      TRUE ~ "Other"
    )
  ) %>%
  group_by(activity, category, sex) %>%
  summarise(n_mice = n(), .groups = 'drop') %>%
  pivot_wider(names_from = category,
              values_from = n_mice,
              values_fill = 0) %>%
  dplyr::select(activity, sex, `Naive only`, `Withdrawal only`, `Withdrawal and Naive`, `High Withdrawal only`, `High Withdrawal and Naive`, everything()) %>%
  arrange(activity, sex) %>%
  mutate(Total = rowSums(dplyr::select(., -c(activity, sex,)))) %>%
  bind_rows(
    summarise(., across(where(is.numeric), sum),
              activity = "Total", .by = sex)
  ) |>
  mutate(JAX_ID = NA) |> 
  relocate(activity, sex, JAX_ID) |> 
  rename(strain = activity)

write_csv(activity_sex_category_summary, "results/preprint_figures/tables/activity_by_sex_summary.csv")

#---- Coalate all summaries----

final_collapsed_summary <- rbind(strain_category_summary[-10,], activity_category_summary)

sex_final_collapsed_summary <- rbind(strain_sex_category_summary[-c(18,19), ], activity_sex_category_summary)

#---- Export summaries as copy-paste ready LaTeX ----

# Data frame column name -> header text printed in the LaTeX table. Values are
# treated as literal LaTeX (so math/macros are allowed); columns missing from
# this map fall back to their name with underscores swapped for spaces.
latex_header_labels <- c(
  strain                      = "Strain",
  sex                         = "Sex",
  JAX_ID                      = "JAX ID",
  `Naive only`                = "Naive Only",
  `Withdrawal only`           = "Withdrawal Only",
  `Withdrawal and Naive`      = "Both",
  `High Withdrawal only`      = "High Withdrawal Only",
  `High Withdrawal and Naive` = "High Both",
  Total                       = "Total"
)

# The pooled rows carried over from the activity summaries get manuscript
# labels. Membership in this map also marks where the second \midrule goes,
# separating the per-strain rows from the pooled rows.
latex_row_labels <- c(
  High  = "High Activity",
  Low   = "Low Activity",
  Total = "All mice"
)

# df_to_latex() / write_latex_table() live in utils.R §10.
write_latex_table(final_collapsed_summary,
                  "results/preprint_figures/tables/n_sex_collapsed.txt",
                  caption       = "Sample size",
                  label         = "tab:n_sex_collapsed",
                  header_labels = latex_header_labels,
                  row_labels    = latex_row_labels)

write_latex_table(sex_final_collapsed_summary,
                  "results/preprint_figures/tables/n_by_sex.txt",
                  caption       = "Sample size by sex",
                  label         = "tab:n_by_sex",
                  header_labels = latex_header_labels,
                  row_labels    = latex_row_labels)


#---- Ordinal regression model performance (RPS / RPSS) ----

# Re-derived from the CSVs that OW_dose_response.R -> save_or_outputs() already
# wrote; no models are refit here. Reading the saved outputs means this table
# can never disagree with the figures built from the same run.
or_base_path <- "results/preprint_figures/dose_response/OR_modelling/"

# Display label -> model subdirectory. Order here sets the row order.
# C57BL/6J uses the 3-dose design so every row shares the same three classes
# (Naive / 10-50_1/day / 20-100_2/day). C57BL6J/4dose adds an Acute class and
# so is not comparable to the other rows — deliberately excluded.
or_models <- c(
  "All mice"    = "all_strains",
  "129S1/SvImJ" = "129S1SvImJ",
  "BALB/cJ"     = "BALBcJ",
  "C57BL/6J"    = "C57BL6J/3dose",
  "DBA/2J"      = "DBA2J"
)

# RPS skill score and its bootstrap CI come from OR_rps_summary.csv (long
# metric/value form); the F-beta and accuracy come from the single "overall"
# row of OR_kfold_cv_summary.csv. Both lookups are by name rather than by
# position, and assert they matched exactly one record, so a change to either
# file's row order or contents fails loudly instead of shifting a column.
or_performance <- bind_rows(lapply(names(or_models), function(label) {
  model_path <- file.path(or_base_path, or_models[[label]])

  rps <- read.csv(file.path(model_path, "OR_rps_summary.csv"))
  get_rps <- function(metric) {
    value <- rps$value[rps$metric == metric]
    if (length(value) != 1) {
      stop("expected one '", metric, "' in ", model_path, "/OR_rps_summary.csv",
           " but found ", length(value))
    }
    value
  }

  cv <- read.csv(file.path(model_path, "OR_kfold_cv_summary.csv"))
  overall <- cv[cv$class == "overall", ]
  if (nrow(overall) != 1) {
    stop("expected one 'overall' row in ", model_path,
         "/OR_kfold_cv_summary.csv but found ", nrow(overall))
  }

  data.frame(
    `OR Model`         = label,
    `RPSS`             = get_rps("RPS_skill_score"),
    `RPSS lower 2.5`   = get_rps("RPS_skill_CI_lower_2.5"),
    `RPSS upper 97.5`  = get_rps("RPS_skill_CI_upper_97.5"),
    `overall F1 beta`  = overall$f_beta,
    `overall accuracy` = overall$accuracy,
    check.names        = FALSE
  )
}))

write_csv(or_performance, "results/preprint_figures/tables/OR_model_metrics.csv")

# Column names already read as the wanted headers, so no header_labels map is
# needed. RPSS keeps the 4 decimals the source CSVs are rounded to; F-beta and
# accuracy are reported to 2.
write_latex_table(or_performance,
                  "results/preprint_figures/tables/OR_model_metrics.txt",
                  caption    = paste("Performance metrics for ordinal regression",
                                     "models predicting withdrawal severity"),
                  label      = "tab:OR_metrics",
                  col_format = list(
                    `RPSS`             = function(x) latex_round(x, 4),
                    `RPSS lower 2.5`   = function(x) latex_round(x, 4),
                    `RPSS upper 97.5`  = function(x) latex_round(x, 4),
                    `overall F1 beta`  = function(x) latex_round(x, 2),
                    `overall accuracy` = function(x) latex_round(x, 2)
                  ),
                  resizebox  = TRUE)

