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

# Escape the characters LaTeX treats as markup. Strain names only contain "/",
# which is safe, but this keeps the exporter honest if labels ever change.
escape_latex <- function(x) {
  # Park backslashes on a placeholder first, otherwise the braces that
  # \textbackslash{} introduces get escaped again by the next substitution.
  x <- gsub("\\", "@BACKSLASH@", x, fixed = TRUE)
  x <- gsub("([&%$#_{}])", "\\\\\\1", x)
  x <- gsub("~", "\\textasciitilde{}", x, fixed = TRUE)
  x <- gsub("^", "\\textasciicircum{}", x, fixed = TRUE)
  gsub("@BACKSLASH@", "\\textbackslash{}", x, fixed = TRUE)
}

# Render a summary data frame as a standalone LaTeX table. Column count, order
# and content come from the data frame itself, so this handles the sex-split
# tables unchanged. To drop columns, dplyr::select() them out before calling.
summary_to_latex <- function(df,
                             caption = "Sample size",
                             label   = "tab:n_sex_collapsed",
                             na_text = "NA") {
  df <- as.data.frame(df)
  
  header <- unname(latex_header_labels[names(df)])
  missing_label <- is.na(header)
  header[missing_label] <- escape_latex(gsub("_", " ", names(df)[missing_label]))
  
  # Counts print as integers; pooled rows have no JAX ID, so NA -> na_text.
  cells <- lapply(df, function(col) {
    out <- if (is.numeric(col)) formatC(col, format = "d") else escape_latex(as.character(col))
    out[is.na(col)] <- na_text
    out
  })
  mat <- do.call(cbind, cells)
  
  # Relabel the pooled rows and locate the start of that block.
  keys <- as.character(df[[1]])
  pooled <- keys %in% names(latex_row_labels)
  mat[pooled, 1] <- unname(latex_row_labels[keys[pooled]])
  pooled_start <- if (any(pooled)) min(which(pooled)) else NA_integer_
  
  body <- paste(apply(mat, 1, paste, collapse = " & "), "\\\\")
  if (!is.na(pooled_start) && pooled_start > 1L) {
    body <- append(body, "\\midrule", after = pooled_start - 1L)
  }
  
  c(
    "\\begin{table}[htbp]",
    "\\centering",
    "\\rowcolors{2}{gray!15}{white}",
    paste0("\\begin{tabular}{", strrep("c", ncol(df)), "}"),
    "\\toprule",
    paste(paste(header, collapse = " & "), "\\\\"),
    "\\midrule",
    body,
    "\\bottomrule",
    "\\end{tabular}",
    paste0("\\caption{", caption, "}"),
    paste0("\\label{", label, "}"),
    "\\end{table}"
  )
}

write_summary_latex <- function(df, file, ...) {
  lines <- summary_to_latex(df, ...)
  dir.create(dirname(file), recursive = TRUE, showWarnings = FALSE)
  writeLines(lines, file)
  invisible(lines)
}

write_summary_latex(final_collapsed_summary,
                    "results/preprint_figures/tables/n_sex_collapsed.txt",
                    caption = "Sample size",
                    label   = "tab:n_sex_collapsed")

write_summary_latex(sex_final_collapsed_summary,
                    "results/preprint_figures/tables/n_by_sex.txt",
                    caption = "Sample size by sex",
                    label   = "tab:n_by_sex")

