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
  filter(strain != "SWR/J") %>%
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
    strain == "NOD/ShiLtJ" ~ "High"
  )) %>%
  mutate(JAX_ID = case_when(
    strain == "129S1/SvImJ" ~ "002448",
    strain == "A/J" ~ "000646",
    strain == "AKR/J" ~ "000648",
    strain == "BALB/cJ" ~ "000651",
    strain == "C57BL/6J" ~ "000664",
    strain == "CAST/EiJ" ~ "000928",
    strain == "DBA/2J" ~ "000671",
    strain == "NOD/ShiLtJ" ~ "001976"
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


#---- OR non-zero feature loadings (CSV only) ----

# Companion to the sPCA/sPLS-DA non-zero loading tables further down this
# script, but simpler on two counts: an OR fit is a single linear predictor, so
# there are no per-component columns to namespace, and OR_feature_weights.csv
# (written by save_or_outputs() in OW_dose_response.R) already holds only the
# non-zero lasso coefficients -- there is no zero-filled "full" loading matrix
# upstream to re-derive selection from, so unlike compile_loading_table() below
# there is no `!= 0` step and no parameter CSV to assert the counts against. NA
# in a model's column means the feature was not selected by it OR was outside
# its input feature set; those two states are not distinguishable from this
# file alone.
#
# Reuses the or_models / or_base_path map from the performance table above, so
# this table's model list and column order can never drift from that one's.
or_loadings_per_model <- lapply(names(or_models), function(label) {
  path  <- file.path(or_base_path, or_models[[label]], "OR_feature_weights.csv")
  coefs <- read.csv(path) %>%
    dplyr::rename(Feature = feature)
  names(coefs)[names(coefs) == "coefficient"] <- label
  coefs
})

or_nonzero_loadings <- purrr::reduce(or_loadings_per_model, dplyr::full_join, by = "Feature")

# Rank by how many models selected the feature, then by the strongest
# coefficient it attracted anywhere, then by name -- the same scheme the
# sPCA/sPLS-DA tables use below, so all three supplemental tables read
# consistently. method = "radix" keeps the name tiebreak byte-order rather than
# locale-dependent.
or_vals    <- as.matrix(or_nonzero_loadings[, -1, drop = FALSE])
or_nz      <- !is.na(or_vals)
or_max_abs <- vapply(seq_len(nrow(or_vals)),
                     function(i) max(abs(or_vals[i, or_nz[i, ]])),
                     numeric(1))
or_ord <- order(-rowSums(or_nz), -or_max_abs, or_nonzero_loadings$Feature,
               method = "radix")
or_nonzero_loadings <- dplyr::as_tibble(or_nonzero_loadings[or_ord, , drop = FALSE])

write_csv(or_nonzero_loadings, "results/preprint_figures/tables/OR_nonzero_loadings.csv")

# No LaTeX companion: compile_loading_table() below is built for the
# multi-component, zero-filled sPCA/sPLS-DA loading files and doesn't fit this
# single-column, already-nonzero-only OR file, so this table is assembled
# separately rather than forced through that helper.


#---- sPCA final model parameters (supplemental) ----

# Re-derived from the parameter CSV that OW_imputation_sPCA_LDA.R already wrote;
# nothing is refit or re-tuned here. The intermediate CSV is the table as it
# appears in the manuscript, so the .txt below is only a rendering of it.
spca_params_raw <- read.csv(
  "results/preprint_figures/sPCA_plots/spca_tuning/sPCA_final_model_parameters.csv",
  check.names = FALSE
)

# sPCA_deltas_loco is the same fit as sPCA_strain_deltas carried under a second
# label, so it would print as a duplicate row. Dropping it by name (and checking
# the name matched) means a rename upstream fails loudly instead of silently
# leaving the duplicate in the supplemental table.
if (!"sPCA_deltas_loco" %in% spca_params_raw$fit_label) {
  stop("expected a 'sPCA_deltas_loco' row in sPCA_final_model_parameters.csv ",
       "but found none")
}

# Tuning provenance (folds / repeats / null correlation / components searched)
# plus what the final fit kept. The diagnostic columns behind those decisions
# (t_at_cut, p_at_cut, ncomp_clamped, ...) stay in the source CSV.
spca_params_keep <- c(
  "model_name", "folds_used", "fold_sizes", "nrepeat", "null_cor",
  "k_searched", "ncomp_fitted", "keepX_prop_fitted",
  "n_nonzero_loadings", "cum_var_explained"
)

missing_cols <- setdiff(spca_params_keep, names(spca_params_raw))
if (length(missing_cols) > 0) {
  stop("sPCA_final_model_parameters.csv is missing column(s): ",
       paste(missing_cols, collapse = ", "))
}

spca_parameters <- spca_params_raw %>%
  filter(fit_label != "sPCA_deltas_loco") %>%
  dplyr::select(all_of(spca_params_keep))

write_csv(spca_parameters, "results/preprint_figures/tables/sPCA_model_parameters.csv")

# Most columns hold one short value, so the header is what sets the column
# width. \shortstack breaks those titles over several lines and keeps the
# column as narrow as its values — it is a kernel macro, so no extra package is
# needed in the manuscript preamble.
#
# Every header must sit on the same line. \shortstack is a \vbox, so its *last*
# line rests on the row baseline and the stack grows upward; a p{} cell is the
# opposite, resting its *first* line there and hanging the rest below. Mixing
# the two staggers the header row, so the two p{} columns get their header cell
# overridden to a centred one with \multicolumn{1}{c}{} and are stacked like
# the rest. Keep each stacked line narrower than its p{} width, or the
# \multicolumn cell's natural width widens the column.
spca_header_labels <- c(
  model_name         = "Model",
  folds_used         = "Folds",
  fold_sizes         = "Fold sizes",
  nrepeat            = "Repeats",
  null_cor           = "\\shortstack{Null\\\\correlation}",
  k_searched         = "\\shortstack{Components\\\\searched}",
  ncomp_fitted       = "\\shortstack{Components\\\\fitted}",
  keepX_prop_fitted  = paste0("\\multicolumn{1}{c}{\\shortstack{Proportion of",
                              "\\\\retained\\\\features}}"),
  n_nonzero_loadings = paste0("\\multicolumn{1}{c}{\\shortstack{Nonzero",
                              "\\\\loadings per\\\\component}}"),
  cum_var_explained  = "\\shortstack{Cumulative\\\\variance\\\\explained}"
)

# The two per-component columns are "/"-joined lists up to 15 entries long, so
# they are the only ones given a fixed-width (wrapping) column. TeX will not
# break inside a run of digits and slashes on its own, so each separator gets an
# explicit break opportunity; the values are digits, dots and slashes only, so
# there is nothing to escape ahead of that verbatim insertion.
latex_break_at_slash <- function(x) gsub("/", "/\\\\allowbreak{}", x)

write_latex_table(spca_parameters,
                  "results/preprint_figures/tables/sPCA_model_parameters.txt",
                  caption       = paste("Tuning and final model parameters for",
                                        "the sparse PCA models"),
                  label         = "tab:sPCA_parameters",
                  header_labels = spca_header_labels,
                  # trim_zeros = FALSE keeps each numeric column at one decimal
                  # width, so 0.150 lines up under 0.205 instead of printing as
                  # 0.15. cum_var_explained keeps the 4 decimals it is stored at.
                  col_format    = list(
                    null_cor           = function(x) latex_round(x, 3, trim_zeros = FALSE),
                    cum_var_explained  = function(x) latex_round(x, 4, trim_zeros = FALSE),
                    keepX_prop_fitted  = latex_break_at_slash,
                    n_nonzero_loadings = latex_break_at_slash
                  ),
                  align         = "lccccccp{2.6cm}p{2.2cm}c",
                  resizebox     = TRUE)


#---- sPLS-DA final model parameters (supplemental) ----

# Companion to the sPCA parameter table above, built the same way: read the
# parameter CSV that OW_imputation_sPCA_LDA.R already wrote, subset it, and
# render that subset. Nothing is refit or re-tuned here.
splsda_params_raw <- read.csv(
  "results/preprint_figures/sPLS-DA_plots/splsda_tuning/sPLSDA_final_model_parameters.csv",
  check.names = FALSE
)

# sPLSDA_all_mice.tx_shape_strain_color is the all_mice fit carried under a
# second label for a differently annotated figure, so it would print as a
# duplicate row. Checking the name matched means a rename upstream fails loudly
# instead of silently leaving the duplicate in the supplemental table.
if (!"sPLSDA_all_mice.tx_shape_strain_color" %in% splsda_params_raw$fit_label) {
  stop("expected a 'sPLSDA_all_mice.tx_shape_strain_color' row in ",
       "sPLSDA_final_model_parameters.csv but found none")
}

# Model size (observations, features) and what the final fit kept. The columns
# recording how ncomp was arrived at (ncomp_floored, ncomp_source, min_ncomp)
# and keepX_fitted stay in the source CSV.
splsda_params_keep <- c(
  "model_name", "n_obs", "n_feat", "ncomp_fitted", "ncomp_cv_selected",
  "n_nonzero_loadings"
)

splsda_missing_cols <- setdiff(splsda_params_keep, names(splsda_params_raw))
if (length(splsda_missing_cols) > 0) {
  stop("sPLSDA_final_model_parameters.csv is missing column(s): ",
       paste(splsda_missing_cols, collapse = ", "))
}

splsda_parameters <- splsda_params_raw %>%
  filter(fit_label != "sPLSDA_all_mice.tx_shape_strain_color") %>%
  dplyr::select(all_of(splsda_params_keep))

write_csv(splsda_parameters, "results/preprint_figures/tables/sPLSDA_model_parameters.csv")

# Every value here is short (at most three components), so no column needs a
# fixed-width wrapping cell and the stacked headers can stay plain \shortstack
# without the \multicolumn override the sPCA table needs.
splsda_header_labels <- c(
  model_name         = "Model",
  n_obs              = "Observations",
  n_feat             = "Features",
  ncomp_fitted       = "\\shortstack{Components\\\\fitted}",
  ncomp_cv_selected  = "\\shortstack{Components\\\\selected by CV}",
  n_nonzero_loadings = "\\shortstack{Nonzero\\\\loadings per\\\\component}"
)

# This CSV joins its per-component list on "|" rather than the sPCA CSV's "/".
# A bare "|" is not a vertical bar in LaTeX text mode — what it prints depends
# on the font encoding — so the separator is emitted as \textbar{}, a kernel
# macro needing no package. The values are otherwise digits only, so there is
# nothing to escape ahead of that verbatim insertion.
#
# The pipe is escaped in the pattern rather than passing fixed = TRUE, which
# would also stop gsub() collapsing the replacement's "\\" into the single
# backslash the macro needs.
latex_pipe_sep <- function(x) gsub("\\|", "\\\\textbar{}", x)

# No resizebox: at six narrow columns this table is already within \textwidth,
# and \resizebox{\textwidth} would scale it *up* past the body text size.
write_latex_table(splsda_parameters,
                  "results/preprint_figures/tables/sPLSDA_model_parameters.txt",
                  caption       = paste("Tuning and final model parameters for",
                                        "the sparse PLS-DA models"),
                  label         = "tab:sPLSDA_parameters",
                  header_labels = splsda_header_labels,
                  col_format    = list(
                    n_nonzero_loadings = latex_pipe_sep
                  ),
                  align         = "lccccc")


#---- Cross-model non-zero feature loadings (supplemental) ----

# The two parameter tables above report how MANY non-zero loadings each model
# kept; these two report WHICH features those were, as one wide table per model
# family -- features down the rows, model x component across the columns.
#
# Built by reading the per-model *_feature_loadings.csv files that
# OW_imputation_sPCA_LDA.R -> save_spca_outputs() / the sPLS-DA section already
# wrote. Nothing is refit, and the per-model non-zero counts are asserted
# against the parameter CSVs below, so these tables cannot silently disagree
# with the figures built from the same run.
#
# READING THE SIGNS. A loading's sign encodes an arbitrary component
# orientation: mixOmics may flip a component end-for-end, and it does so
# independently per component -- in the all-mouse sPLS-DA the withdrawal class
# is positive on comp1 but negative on comp2 and comp3, which is why the figures
# colour bars by group mean (splsda_higher_in) and never by sign(loading).
# Signs are therefore comparable WITHIN a column and not ACROSS columns. What is
# comparable across columns is the magnitude and the selected/not-selected
# pattern. Both captions say so.

loading_base_path <- "results/preprint_figures/"

#' Compile per-model loadings into one wide feature x model table.
#'
#' `files` maps model name -> path under loading_base_path; its order sets the
#' column order. `expected_nonzero` maps model name -> the integer vector of
#' per-component non-zero counts that model's parameter CSV recorded.
compile_loading_table <- function(files, expected_nonzero) {
  per_model <- lapply(names(files), function(model) {
    path <- file.path(loading_base_path, files[[model]])

    # These files were written by write.csv() with the default
    # row.names = TRUE, so the header opens with an EMPTY name and the feature
    # names are the row names. row.names = 1 is required, not cosmetic --
    # without it the features arrive as a column called "X".
    loads <- read.csv(path, row.names = 1, check.names = FALSE)

    # `!= 0` is an exact test on purpose: mixOmics soft-thresholds the
    # non-selected loadings to true zeros rather than shrinking them towards
    # zero, so there is no tolerance to pick. Do NOT re-derive this from keepX;
    # a fit can retain one MORE feature than keepX asked for.
    #
    # colSums() returns doubles and the parameter CSV parses to integers, so
    # these are compared by value -- identical() is FALSE on 254 vs 254L.
    got  <- unname(colSums(loads != 0))
    want <- expected_nonzero[[model]]
    if (length(got) != length(want) || !all(got == want)) {
      stop("non-zero loading counts for '", model, "' disagree with its ",
           "parameter CSV: file has ", paste(got, collapse = "/"),
           " but the parameter table records ", paste(want, collapse = "/"))
    }

    # Namespace the components by model before the join, since every model has
    # a PC1 / comp1.
    names(loads) <- paste0(model, "_", names(loads))
    tibble::rownames_to_column(loads, var = "Feature")
  })

  # full_join, not bind: the feature sets differ per model because the NA filter
  # and imputation are re-run per strain (321 features pooled, up to 652 for
  # C57BL/6J). A feature outside a model's input therefore lands as NA in that
  # model's columns, which is a genuinely different state from a 0 meaning "in
  # the feature set, but not selected". The two are kept distinct all the way
  # to the output.
  wide <- purrr::reduce(per_model, dplyr::full_join, by = "Feature")

  # Drop any feature that is zero or absent everywhere -- it was selected by no
  # model and would be an empty row. On the sPCA side this removes only 2 of 675
  # features, which is expected: several models retain 80% of their inputs.
  vals <- as.matrix(wide[, -1, drop = FALSE])
  nz   <- !is.na(vals) & vals != 0
  keep <- rowSums(nz) > 0

  wide <- wide[keep, , drop = FALSE]
  vals <- vals[keep, , drop = FALSE]
  nz   <- nz[keep, , drop = FALSE]

  # Rank by how many columns selected the feature, then by the strongest loading
  # it attracted anywhere, then by name -- so the most reproducibly selected
  # phenotypes lead and the order never depends on join order. max() is taken
  # over the non-zero cells only, so the all-NA warning cannot arise.
  #
  # method = "radix" sorts the name tiebreak by byte rather than by locale
  # collation, so the row order is the same on any machine that runs this.
  max_abs <- vapply(seq_len(nrow(vals)),
                    function(i) max(abs(vals[i, nz[i, ]])),
                    numeric(1))

  ord <- order(-rowSums(nz), -max_abs, wide$Feature, method = "radix")
  dplyr::as_tibble(wide[ord, , drop = FALSE])
}

#' Parse a parameter CSV's per-component non-zero counts into integer vectors.
#'
#' `sep` is "/" for the sPCA table and "|" for the sPLS-DA one. `keep` optionally
#' truncates each vector to that model's first n entries.
parse_nonzero_counts <- function(params, sep, keep = NULL) {
  out <- lapply(seq_len(nrow(params)), function(i) {
    v <- as.integer(strsplit(params$n_nonzero_loadings[i], sep, fixed = TRUE)[[1]])
    if (is.null(keep)) v else v[seq_len(keep[i])]
  })
  setNames(out, params$model_name)
}


#---- sPCA non-zero loadings (CSV only) ----

# Two naming traps in this map, both inherited from save_spca_outputs():
#   * the `deltas` model is written under the prefix "all_mice" inside
#     sPCA_plots/deltas/, so its filename does not match its model name;
#   * sPCA_deltas_loco is the same fit carried under a second label for a
#     recoloured figure and writes no loadings CSV at all, so unlike the
#     parameter table above there is no duplicate row to filter out here.
spca_loading_files <- c(
  all_mice_baseline = "sPCA_plots/all_mice_baseline_PC_feature_loadings.csv",
  all_mice          = "sPCA_plots/all_mice_PC_feature_loadings.csv",
  deltas            = "sPCA_plots/deltas/all_mice_PC_feature_loadings.csv",
  high_activity     = "sPCA_plots/high_activity_mice_PC_feature_loadings.csv",
  low_activity      = "sPCA_plots/low_activity_mice_PC_feature_loadings.csv",
  setNames(
    paste0("sPCA_plots/strain_specific/",
           c("129S1SvImJ", "AJ", "AKRJ", "BALBcJ", "C57BL6J", "CASTEiJ",
             "DBA2J", "NODShiLtJ"),
           "_PC_feature_loadings.csv"),
    c("129S1SvImJ", "AJ", "AKRJ", "BALBcJ", "C57BL6J", "CASTEiJ",
      "DBA2J", "NODShiLtJ"))
)

# spca_parameters was already filtered to one row per model above, so its
# model_name column is the authoritative model list; anything in the map that is
# not in it (or the reverse) is a rename that should fail loudly.
spca_missing_models <- setdiff(names(spca_loading_files), spca_parameters$model_name)
spca_extra_models   <- setdiff(spca_parameters$model_name, names(spca_loading_files))
if (length(spca_missing_models) > 0 || length(spca_extra_models) > 0) {
  stop("sPCA loading file map and sPCA_final_model_parameters.csv disagree; ",
       "map-only: ", paste(spca_missing_models, collapse = ", "),
       "; parameters-only: ", paste(spca_extra_models, collapse = ", "))
}

# Every fitted component of every model, per the supplemental record this table
# is meant to be. keep = NULL because the sPCA CSVs hold all ncomp_fitted
# components, matching the parameter table's list length exactly.
spca_nonzero_loadings <- compile_loading_table(
  spca_loading_files,
  parse_nonzero_counts(spca_parameters, sep = "/")
)

write_csv(spca_nonzero_loadings,
          "results/preprint_figures/tables/sPCA_nonzero_loadings.csv")

# No write_latex_table() companion, deliberately. At 13 models x all their
# components this is 90 numeric columns, which no page geometry and no font size
# will make readable -- it is a data artifact to be read as a spreadsheet, not a
# typeset table. Do not "fix" the missing .txt.


#---- sPLS-DA non-zero loadings (CSV + LaTeX) ----

# Naming trap: the two activity models use the infix "_LD_" where every other
# sPLS-DA model uses "_sPLS-DA_".
splsda_loading_files <- c(
  all_mice      = "sPLS-DA_plots/all_mice_sPLS-DA_feature_loadings.csv",
  high_activity = "sPLS-DA_plots/high_activity_mice_LD_feature_loadings.csv",
  low_activity  = "sPLS-DA_plots/low_activity_mice_LD_feature_loadings.csv",
  setNames(
    paste0("sPLS-DA_plots/strain_specific/",
           c("129S1SvImJ", "AJ", "AKRJ", "BALBcJ", "C57BL6J", "CASTEiJ",
             "DBA2J", "NODShiLtJ"),
           "_sPLS-DA_feature_loadings.csv"),
    c("129S1SvImJ", "AJ", "AKRJ", "BALBcJ", "C57BL6J", "CASTEiJ",
      "DBA2J", "NODShiLtJ"))
)

splsda_missing_models <- setdiff(names(splsda_loading_files), splsda_parameters$model_name)
splsda_extra_models   <- setdiff(splsda_parameters$model_name, names(splsda_loading_files))
if (length(splsda_missing_models) > 0 || length(splsda_extra_models) > 0) {
  stop("sPLS-DA loading file map and sPLSDA_final_model_parameters.csv ",
       "disagree; map-only: ", paste(splsda_missing_models, collapse = ", "),
       "; parameters-only: ", paste(splsda_extra_models, collapse = ", "))
}

# The saved CSVs hold df_splsda_loadings_selected, i.e. only the CV-selected
# components, while n_nonzero_loadings lists all ncomp_fitted of them -- so the
# expected counts are truncated to ncomp_cv_selected. compile_loading_table()
# then asserts the file really has that many columns, which is what makes an
# upstream change to what gets written fail here rather than silently widen the
# table.
splsda_nonzero_loadings <- compile_loading_table(
  splsda_loading_files,
  parse_nonzero_counts(splsda_parameters, sep = "|",
                       keep = splsda_parameters$ncomp_cv_selected)
)

write_csv(splsda_nonzero_loadings,
          "results/preprint_figures/tables/sPLSDA_nonzero_loadings.csv")

# Display spellings match the OR table's or_models map above.
splsda_display_names <- c(
  all_mice      = "All mice",
  high_activity = "High activity",
  low_activity  = "Low activity",
  `129S1SvImJ`  = "129S1/SvImJ",
  AJ            = "A/J",
  AKRJ          = "AKR/J",
  BALBcJ        = "BALB/cJ",
  C57BL6J       = "C57BL/6J",
  CASTEiJ       = "CAST/EiJ",
  DBA2J         = "DBA/2J",
  NODShiLtJ     = "NOD/ShiLtJ"
)

# Column names arrive as "<model>_comp<k>"; split on the LAST underscore, since
# several model names contain one themselves.
splsda_value_cols <- setdiff(names(splsda_nonzero_loadings), "Feature")
splsda_col_model  <- sub("_comp[0-9]+$", "", splsda_value_cols)
splsda_col_comp   <- sub("^.*_comp", "", splsda_value_cols)

# Feature names run to 61 characters, so the first column is the only one given
# a fixed-width (wrapping) cell; the rest are narrow numbers.
#
# That p{} column is also why the Feature header carries the
# \multicolumn{1}{l}{} override described at the sPCA parameter table above: a
# \shortstack is a \vbox resting its LAST line on the row baseline, a p{} cell
# rests its FIRST line there, and mixing the two staggers the header row. An
# empty leading \shortstack line puts "Feature" on the same baseline as the
# stacked model headers.
splsda_header_labels <- c(
  Feature = "\\multicolumn{1}{l}{\\shortstack{\\\\Feature}}",
  setNames(
    paste0("\\shortstack{", splsda_display_names[splsda_col_model],
           "\\\\comp ", splsda_col_comp, "}"),
    splsda_value_cols)
)

# EVERY numeric column needs an explicit formatter. The unformatted-numeric
# fallback in df_to_latex() is formatC(format = "d"), which would render every
# loading as 0.
#
# Four decimals, not three: the smallest selected loading here is 6.3e-05 and
# three of them round to zero at 3 dp -- one feature's entire row would then
# print as zeros and be indistinguishable from a row nothing selected, which is
# exactly the distinction this table exists to show. At 4 dp nothing collapses.
#
# trim_zeros = FALSE holds every column at the same decimal width so the values
# line up, but an exact zero is then written back as a bare "0". That is the
# "present in the feature set, not selected" marker and wants to read as
# different from a small loading, not as 0.0000 lost among them.
latex_loading <- function(x) {
  out <- latex_round(x, 4, trim_zeros = FALSE)
  out[!is.na(x) & x == 0] <- "0"
  out
}

splsda_col_format <- setNames(
  replicate(length(splsda_value_cols), latex_loading, simplify = FALSE),
  splsda_value_cols
)

# longtable rather than resizebox: at 372 rows this table spans pages, and
# \resizebox cannot take a longtable.
#
# Landscape because 15 columns do not fit portrait. The padding is what decides
# it, not the digits: \tabcolsep is 6pt each side, so 15 columns cost 6.3cm of
# separation before a single number is set. At scriptsize the whole table is
# roughly 3.4cm + 14 x 0.86cm + 6.3cm ~ 21.7cm, over the 16.5cm portrait
# \textwidth but comfortably inside the ~22.9cm landscape one.
#
# na_text distinguishes the two zero-ish states: "---" means the feature was
# never in that model's input at all, a literal 0 means the model had it and did
# not select it.
write_latex_table(splsda_nonzero_loadings,
                  "results/preprint_figures/tables/sPLSDA_nonzero_loadings.txt",
                  caption       = paste(
                    "Non-zero feature loadings on the CV-selected components of",
                    "each sparse PLS-DA model. A dash marks a feature absent",
                    "from that model's input; 0 marks a feature present but not",
                    "selected. Component orientation is arbitrary, so signs are",
                    "comparable within a column but not between columns."),
                  label         = "tab:sPLSDA_nonzero_loadings",
                  header_labels = splsda_header_labels,
                  col_format    = splsda_col_format,
                  align         = paste0("p{3.4cm}",
                                         strrep("c", length(splsda_value_cols))),
                  na_text       = "---",
                  longtable     = TRUE,
                  font_size     = "scriptsize",
                  landscape     = TRUE)


#---- Modelling feature definitions (supplemental) ----

# One row per phenotype x measure combination that reaches ANY of the three
# model families (sPCA, sPLS-DA, ordinal regression), carrying what the
# phenotype is, what the measure does to it, and the unit the cell is in.
#
# Bin size is deliberately NOT a key. bin_sum_5.Freezing_time_secs and
# bin_sum_150.Freezing_time_secs are the same quantity over different windows,
# so they collapse to one row; n_columns records how many concrete columns fed
# it and example_column names one of them.
#
# Definitions come from Nextflow_features_measures.xlsx, which is hand-curated
# and is the single source of truth: fix a blank cell there, re-run, and this
# table updates. Everything this script cannot fill from it is listed on the
# "unresolved" sheet and printed to the console, so the gaps are visible rather
# than silently empty.

feature_guide_path <- "results/preprint_figures/tables/Nextflow_features_measures.xlsx"
feature_definitions_path <- "results/preprint_figures/tables/modelling_feature_definitions.xlsx"

# Neither package is attached at the top of this script; both are used
# namespaced and only by this section.
for (pkg in c("readxl", "writexl")) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    stop("the feature definition table needs the '", pkg, "' package")
  }
}

#' Read one sheet of the hand-curated feature guide.
#'
#' Excel takes a lock on an open workbook that defeats readxl -- and even
#' file.copy() -- while file.exists() still returns TRUE, so the raw error is
#' the thoroughly unhelpful "zip file ... cannot be opened". Name the likely
#' cause instead.
read_feature_guide <- function(path, sheet) {
  out <- tryCatch(
    suppressMessages(readxl::read_excel(path, sheet = sheet)),
    error = function(e) {
      stop("could not read sheet '", sheet, "' of ", path, ".\n  ",
           conditionMessage(e), "\n  If the workbook is open in Excel, close it ",
           "and re-run: Excel's lock blocks readxl even though the file is ",
           "clearly there.", call. = FALSE)
    })

  # Absent values are stored as the literal text "NA", not as empty cells, so
  # they arrive as strings and would defeat every is.na() test downstream.
  dplyr::mutate(out, dplyr::across(where(is.character),
                                   ~ dplyr::na_if(dplyr::na_if(trimws(.x), "NA"), "")))
}

guide_phenotypes <- read_feature_guide(feature_guide_path, "Phenotypes")
guide_measures   <- read_feature_guide(feature_guide_path, "Measures")

if (anyDuplicated(guide_phenotypes$Feature) > 0) {
  stop("the guide's Phenotypes sheet repeats a Feature: ",
       paste(unique(guide_phenotypes$Feature[duplicated(guide_phenotypes$Feature)]),
             collapse = ", "))
}
if (anyDuplicated(guide_measures[c("Pipeline", "measure")]) > 0) {
  stop("the guide's Measures sheet repeats a Pipeline/measure pair")
}


#---- The feature union across all three model families ----

# spca_nonzero_loadings and splsda_nonzero_loadings were built above and already
# span every model in each family. The OR side reuses the same or_base_path /
# or_models maps the performance table uses -- verified to be exactly the five
# directories that hold an OR_feature_weights.csv, so the map needs no extension.
or_feature_weights <- unlist(lapply(or_models, function(model_dir) {
  read.csv(file.path(or_base_path, model_dir, "OR_feature_weights.csv"))$feature
}), use.names = FALSE)

modelled_features <- sort(unique(c(spca_nonzero_loadings$Feature,
                                   splsda_nonzero_loadings$Feature,
                                   or_feature_weights)))

# The models were fitted on clean_names() spellings
# (bin_sum_5_rearing_supported_bout_behavior); the phenotype and measure are
# only recoverable from the RAW header, where a "." separates the bin prefix
# from the phenotype and spaces survive. data.nextflow.raw was clean_names()-ed
# on import, so re-read the header alone -- nrows = 1 reads one data row, not
# the 2.5 MB file.
dataset_raw_names <- names(read.csv("OW_final_nextflow_dataset.csv", nrows = 1,
                                    check.names = FALSE))
feature_name_map <- tibble::tibble(raw   = dataset_raw_names,
                                   clean = janitor::make_clean_names(dataset_raw_names))

# make_clean_names() de-duplicates by appending suffixes, which would silently
# break the raw <-> clean correspondence this whole section rests on.
if (anyDuplicated(feature_name_map$clean) > 0) {
  stop("make_clean_names() collided on the dataset header, so raw feature names ",
       "can no longer be recovered from the modelled (cleaned) names")
}


#---- Parsing feature names into phenotype + measure ----

# Four grammars, and they must be tried in this order.
#
#   JABS           bin_<sum|avg|first|last>_<minutes>.<Phenotype>_<measure>
#   morphometrics  <mean|median>_rearpaw_<dur>m      <- measure is a PREFIX here
#   morphometrics  <aABC|dAC|dB>_<measure>_<dur>m
#   gait           <Phenotype>[ Variance][.<speed bin>]_<dur>m
#
# The rearpaw rule must precede the gait rule, which is the catch-all for
# anything ending in a duration.

# Longest-first: distance_cm_threshold and distance_cm_seg both end in a string
# that a plain distance_cm suffix would also match, so a shorter name earlier in
# this vector would swallow them.
JABS_MEASURES <- c("latency_first_prediction", "latency_last_prediction",
                   "distance_cm_threshold", "distance_cm_seg", "distance_cm",
                   "avg_bout_length", "bout_behavior", "time_secs")

#' Split raw feature names into pipeline / phenotype / measure / stem.
#'
#' `stem` is the name with its bin, speed bin and duration stripped -- the
#' bin-independent feature identity, and the key the output table groups on.
#' A NA `pipeline` means the name matched no grammar; a NA `measure` on a gait
#' row means the grammar carries no measure and the guide must supply it.
#'
#' `window_min` and `speed_bin` are the binning coordinates stem throws away:
#' the analysis window in minutes (every pipeline has one) and, for the gait
#' stride features only, the cm/s speed bin the strides were sorted into.
#' format_bins() collapses them back into the table's `bins` column.
parse_feature_names <- function(raw) {
  n          <- length(raw)
  pipeline   <- rep(NA_character_, n)
  phenotype  <- rep(NA_character_, n)
  measure    <- rep(NA_character_, n)
  stem       <- rep(NA_character_, n)
  window_min <- rep(NA_integer_, n)
  speed_bin  <- rep(NA_integer_, n)

  is_jabs <- grepl("^bin_(sum|avg|first|last)_[0-9]+\\.", raw)
  if (any(is_jabs)) {
    rest <- sub("^bin_(sum|avg|first|last)_[0-9]+\\.", "", raw[is_jabs])
    m    <- rep(NA_character_, length(rest))
    for (suffix in JABS_MEASURES) {
      hit    <- is.na(m) & grepl(paste0("_", suffix, "$"), rest)
      m[hit] <- suffix
    }
    pipeline[is_jabs]   <- "JABS"
    stem[is_jabs]       <- rest
    measure[is_jabs]    <- m
    window_min[is_jabs] <- as.integer(
      sub("^bin_(sum|avg|first|last)_([0-9]+)\\..*$", "\\2", raw[is_jabs]))
    phenotype[is_jabs] <- mapply(
      function(r, s) if (is.na(s)) NA_character_ else sub(paste0("_", s, "$"), "", r),
      rest, m, USE.NAMES = FALSE)
  }

  rearpaw_re <- "^(mean|median)_rearpaw_[0-9]+m$"
  is_rearpaw <- !is_jabs & grepl(rearpaw_re, raw)
  pipeline[is_rearpaw]  <- "morphometrics"
  phenotype[is_rearpaw] <- "rearpaw"
  measure[is_rearpaw]   <- sub(rearpaw_re, "\\1", raw[is_rearpaw])
  stem[is_rearpaw]      <- sub("_[0-9]+m$", "", raw[is_rearpaw])
  window_min[is_rearpaw] <- as.integer(sub("^.*_([0-9]+)m$", "\\1", raw[is_rearpaw]))

  morph_re <- "^(aABC|dAC|dB)_(mean|stdev|min|max|median)_[0-9]+m$"
  is_morph <- !is_jabs & !is_rearpaw & grepl(morph_re, raw)
  pipeline[is_morph]  <- "morphometrics"
  phenotype[is_morph] <- sub(morph_re, "\\1", raw[is_morph])
  measure[is_morph]   <- sub(morph_re, "\\2", raw[is_morph])
  stem[is_morph]      <- sub("_[0-9]+m$", "", raw[is_morph])
  window_min[is_morph] <- as.integer(sub("^.*_([0-9]+)m$", "\\1", raw[is_morph]))

  is_gait <- !is_jabs & !is_rearpaw & !is_morph & grepl("_[0-9]+m$", raw)
  if (any(is_gait)) {
    # Strip the session duration, then the optional speed bin. Stride features
    # are reported within 10/15/20/25 cm/s bins; the four whole-track features
    # (Distance Traveled, Body Length, Speed, Speed Variance) carry none.
    gait_stem <- sub("_[0-9]+m$", "", raw[is_gait])
    speeds    <- ifelse(grepl("\\.(10|15|20|25)$", gait_stem),
                        sub("^.*\\.(10|15|20|25)$", "\\1", gait_stem), NA_character_)
    gait_stem <- sub("\\.(10|15|20|25)$", "", gait_stem)

    pipeline[is_gait]   <- "gait"
    stem[is_gait]       <- gait_stem
    speed_bin[is_gait]  <- as.integer(speeds)
    window_min[is_gait] <- as.integer(sub("^.*_([0-9]+)m$", "\\1", raw[is_gait]))
    # "variance" is the only measure a gait name states; every other gait
    # feature is an aggregation the name does not record, so the guide has to
    # say which one. NA here is a question, not a parse failure.
    measure[is_gait]   <- ifelse(grepl(" Variance$", gait_stem), "variance", NA_character_)
    phenotype[is_gait] <- sub(" Variance$", "", gait_stem)
  }

  tibble::tibble(pipeline = pipeline, phenotype = phenotype,
                 measure = measure, stem = stem,
                 window_min = window_min, speed_bin = speed_bin)
}

#' Describe the bins one feature was computed over.
#'
#' Derived from the columns that actually reached a model rather than from the
#' nominal grid, so a feature the NA filter thinned out reports the bins it
#' really has. Every pipeline bins by analysis window; the gait stride features
#' additionally sort strides into cm/s speed bins, which is the "A x B" case.
format_bins <- function(window_min, speed_bin) {
  windows <- paste(sort(unique(window_min)), collapse = ", ")
  speeds  <- sort(unique(speed_bin[!is.na(speed_bin)]))
  if (length(speeds) == 0) {
    paste0(windows, " min")
  } else {
    paste0(paste(speeds, collapse = ", "), " cm/s x ", windows, " min")
  }
}

modelled_map <- dplyr::filter(feature_name_map, clean %in% modelled_features)
if (nrow(modelled_map) != length(modelled_features)) {
  stop("of the ", length(modelled_features), " modelled features, ",
       length(modelled_features) - nrow(modelled_map), " are not columns of ",
       "OW_final_nextflow_dataset.csv: ",
       paste(utils::head(setdiff(modelled_features, feature_name_map$clean), 10),
             collapse = ", "))
}
modelled_map <- dplyr::bind_cols(modelled_map, parse_feature_names(modelled_map$raw))

unparsed_features <- modelled_map$raw[is.na(modelled_map$pipeline)]
if (length(unparsed_features) > 0) {
  stop("these modelled features match none of the four naming grammars, so ",
       "their phenotype and measure cannot be recovered: ",
       paste(utils::head(unparsed_features, 10), collapse = ", "))
}

# Every phenotype and every name-borne measure must be spelled exactly as the
# guide spells it, because the joins below are exact-string. A rename on either
# side should fail here rather than quietly produce a row of empty definitions.
unknown_phenotypes <- setdiff(modelled_map$phenotype, guide_phenotypes$Feature)
if (length(unknown_phenotypes) > 0) {
  stop("these phenotypes are in the modelled data but not on the guide's ",
       "Phenotypes sheet: ", paste(unknown_phenotypes, collapse = ", "))
}
unknown_measures <- dplyr::anti_join(
  dplyr::distinct(dplyr::filter(modelled_map, !is.na(measure)), pipeline, measure),
  dplyr::select(guide_measures, pipeline = Pipeline, measure),
  by = c("pipeline", "measure"))
if (nrow(unknown_measures) > 0) {
  stop("these pipeline/measure pairs are in the modelled data but not on the ",
       "guide's Measures sheet: ",
       paste(unknown_measures$pipeline, unknown_measures$measure,
             sep = "/", collapse = ", "))
}


#---- Which measure do the gait features carry? ----

# Measures$phenotyes (sic) is a comma-separated phenotype list per measure.
# Inverting it gives Speed -> mean and Distance Traveled / Stride Count -> sum;
# the "median" row lists no phenotypes at all. Only the non-variance gait rows
# need it, since "variance" is already recoverable from the feature name.
gait_base_measure <- guide_measures %>%
  dplyr::filter(Pipeline == "gait", measure != "variance", !is.na(phenotyes)) %>%
  dplyr::mutate(phenotype = strsplit(phenotyes, ",")) %>%
  tidyr::unnest(phenotype) %>%
  dplyr::mutate(phenotype = trimws(phenotype)) %>%
  dplyr::filter(phenotype != "") %>%
  dplyr::select(phenotype, measure)

# Inferred, and recorded as such. The guide's "median" row names no phenotypes,
# but the Body Length phenotype definition is explicit -- "median body length of
# active strides". The nine remaining non-variance gait features have no
# documented aggregation anywhere; the guide's own Notes column already lists
# them as "Unresolved gait phenos", so they are left blank and reported rather
# than guessed at.
GAIT_MEASURE_INFERRED <- c("Body Length" = "median")


#---- Units ----

# Units attach to the MEASURE for JABS -- a bout count is a count whichever
# behaviour it counts -- and to the PHENOTYPE for gait and morphometrics, where
# a Step Length is cm whether you take its mean or its minimum.

# Two JABS units the guide does not settle, both resolved against the data:
#
#   time_secs        the guide says "minutes?". It is minutes despite the name:
#                    In Periphery caps at 4.98 in the 5-minute bin and at 149.98
#                    in the 150-minute one, which is only possible in minutes.
#   avg_bout_length  the guide leaves this blank. It is frames at 30 fps: the
#                    minima are whole numbers (5, 13, 15) and the Locomotion
#                    median of 40 is a plausible 1.3 s bout only as frames.
#
# The latency measures corroborate the frame rate -- bin_last_5 caps at exactly
# 9000 = 5 x 60 x 30 -- so the guide's "frame" is left as it stands.
JABS_UNIT_INFERRED <- c(time_secs       = "minutes",
                        avg_bout_length = "frames")

# Blank in the guide, but each phenotype's own definition says what it is: the
# three amplitudes are divided by body length, and temporal symmetry is
# (l - r) / (l + r).
GAIT_UNIT_INFERRED <- c(
  "Amplitude Tail Base" = "dimensionless (normalised to body length)",
  "Amplitude Nose"      = "dimensionless (normalised to body length)",
  "Amplitude Tail Tip"  = "dimensionless (normalised to body length)",
  "Temporal Symmetry"   = "dimensionless (ratio)")


#---- Assemble ----

# stem is the finest key and is 1:1 with pipeline/phenotype/measure, so grouping
# on it collapses the bin variants and nothing else. sort(method = "radix")
# picks the example by byte rather than by locale, so the column is the same on
# any machine that runs this.
feature_definitions <- modelled_map %>%
  dplyr::group_by(pipeline, phenotype, measure, feature = stem) %>%
  dplyr::summarise(n_columns      = dplyr::n(),
                   bins           = format_bins(window_min, speed_bin),
                   example_column = sort(raw, method = "radix")[1],
                   .groups        = "drop") %>%
  dplyr::mutate(
    measure_source = dplyr::case_when(
      !is.na(measure)                             ~ "name",
      phenotype %in% gait_base_measure$phenotype  ~ "guide",
      phenotype %in% names(GAIT_MEASURE_INFERRED) ~ "inferred",
      TRUE                                        ~ "unresolved"),
    measure = dplyr::case_when(
      measure_source == "name"     ~ measure,
      measure_source == "guide"    ~ gait_base_measure$measure[
                                       match(phenotype, gait_base_measure$phenotype)],
      measure_source == "inferred" ~ unname(GAIT_MEASURE_INFERRED[phenotype]),
      TRUE                         ~ NA_character_)) %>%
  dplyr::left_join(
    dplyr::select(guide_phenotypes,
                  phenotype            = Feature,
                  phenotype_type       = type,
                  phenotype_definition = Definition,
                  phenotype_units      = Units),
    by = "phenotype") %>%
  dplyr::left_join(
    dplyr::select(guide_measures,
                  pipeline           = Pipeline,
                  measure,
                  measure_definition = definition,
                  measure_units      = units),
    by = c("pipeline", "measure")) %>%
  dplyr::mutate(
    units_source = dplyr::case_when(
      pipeline == "JABS" & measure %in% names(JABS_UNIT_INFERRED) ~ "inferred",
      pipeline == "JABS" & !is.na(measure_units)                  ~ "guide",
      pipeline != "JABS" & !is.na(phenotype_units)                ~ "guide",
      phenotype %in% names(GAIT_UNIT_INFERRED)                    ~ "inferred",
      TRUE                                                        ~ "unresolved"),
    units = dplyr::case_when(
      pipeline == "JABS" & measure %in% names(JABS_UNIT_INFERRED) ~
        unname(JABS_UNIT_INFERRED[measure]),
      pipeline == "JABS"                       ~ measure_units,
      !is.na(phenotype_units)                  ~ phenotype_units,
      phenotype %in% names(GAIT_UNIT_INFERRED) ~ unname(GAIT_UNIT_INFERRED[phenotype]),
      TRUE                                     ~ NA_character_)) %>%
  dplyr::arrange(pipeline, phenotype, measure)


#---- What could not be filled ----

# Built BEFORE the ** markers go on, so the tests below see real NA and real
# values rather than decorated strings.
gap <- function(rows, field, note) {
  dplyr::transmute(rows, feature, pipeline, phenotype,
                   field = field, note = note)
}

feature_gaps <- dplyr::bind_rows(
  gap(dplyr::filter(feature_definitions, is.na(phenotype_definition)),
      "phenotype_definition",
      "Phenotypes sheet has no Definition for this phenotype"),
  gap(dplyr::filter(feature_definitions, measure_source == "unresolved"),
      "measure",
      paste("gait feature whose aggregation across strides is undocumented;",
            "only its variance form is defined")),
  gap(dplyr::filter(feature_definitions,
                    !is.na(measure) & is.na(measure_definition)),
      "measure_definition",
      "Measures sheet has no definition for this pipeline/measure pair"),
  gap(dplyr::filter(feature_definitions, units_source == "unresolved"),
      "units",
      "neither the measure nor the phenotype carries a unit in the guide"))

# Flagged by reading the guide, not derived from it -- judgement calls that want
# a human decision, kept here so they travel with the gaps rather than living
# only in a commit message.
review_notes <- dplyr::bind_rows(
  gap(dplyr::filter(feature_definitions, measure == "variance"),
      "units",
      paste("variance rows inherit the base phenotype's unit; a variance of a",
            "cm quantity is cm^2. Not squared automatically because the guide",
            "does not say whether these are variances or SDs")),
  tibble::tibble(
    feature   = c("SAP_time_secs", "Turn_right_time_secs", "aABC_mean"),
    pipeline  = c("JABS", "JABS", "morphometrics"),
    phenotype = c("SAP", "Turn_right", "dAC"),
    field     = c("phenotype_definition", "phenotype_definition", "units"),
    note      = c(
      "definition is an expansion of the acronym only: 'Stretch attend posture'",
      "definition has a typo: 'Moust rurns right'. Left verbatim; fix it in the guide",
      paste("definition says dAC is 'normalized by the max dAC recorded'",
            "(dimensionless) but the Units cell says cm"))))

feature_unresolved <- dplyr::bind_rows(
  dplyr::mutate(feature_gaps,  status = "missing"),
  dplyr::mutate(review_notes,  status = "review")) %>%
  dplyr::arrange(status, pipeline, phenotype, field) %>%
  dplyr::relocate(status)


#---- Write ----

# writexl cannot style individual cells and openxlsx is not installed, so an
# inferred value is marked two ways instead: the inferred column names the
# fields, and the value itself is prefixed "**". Filter or sort on either to
# review everything this script decided for itself.
feature_definitions <- feature_definitions %>%
  dplyr::mutate(
    inferred = trimws(gsub(",\\s*$", "", paste0(
      ifelse(measure_source == "inferred", "measure, ", ""),
      ifelse(units_source   == "inferred", "units", "")))),
    measure  = ifelse(measure_source == "inferred", paste0("**", measure), measure),
    units    = ifelse(units_source   == "inferred", paste0("**", units),   units)) %>%
  dplyr::select(feature, pipeline, phenotype, phenotype_type, phenotype_definition,
                measure, measure_definition, units, bins, inferred,
                example_column, n_columns)

# Every modelled feature must land in exactly one row, or the table is not the
# summary of the models it claims to be.
if (sum(feature_definitions$n_columns) != length(modelled_features)) {
  stop("the definition table accounts for ", sum(feature_definitions$n_columns),
       " feature columns but the models used ", length(modelled_features))
}

tryCatch(
  writexl::write_xlsx(list(definitions = feature_definitions,
                           unresolved  = feature_unresolved),
                      feature_definitions_path),
  error = function(e) {
    stop("could not write ", feature_definitions_path, ".\n  ",
         conditionMessage(e), "\n  If that workbook is open in Excel, close it ",
         "and re-run.", call. = FALSE)
  })

message("Feature definitions: ", nrow(feature_definitions), " rows covering ",
        sum(feature_definitions$n_columns), " modelled feature columns (",
        paste(names(table(feature_definitions$pipeline)),
              table(feature_definitions$pipeline), sep = " ", collapse = ", "), ")")
if (nrow(feature_gaps) > 0) {
  message("  ", nrow(feature_gaps), " cells could not be filled from the guide:")
  for (gap_field in unique(feature_gaps$field)) {
    rows <- dplyr::filter(feature_gaps, field == gap_field)
    message("    ", gap_field, " (", nrow(rows), "): ",
            paste(unique(rows$phenotype), collapse = ", "))
  }
  message("  See the 'unresolved' sheet of ", feature_definitions_path)
}
