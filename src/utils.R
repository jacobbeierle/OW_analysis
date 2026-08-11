# =============================================================================
# utils.R
# Consolidated utility functions, color palettes, and ggplot2 themes for the
# opioid withdrawal preprint analysis. Sourced at the top of every analysis
# script — do not load individual sections manually.
#
# Scripts that source this file and the sections they rely on:
#   OW_strain_delta_figs.R    — §1 palettes, §2 themes, §3 plot export,
#                               §5 feature selection, §10 LaTeX export
#   OW_imputation_sPCA_LDA.R  — §1 palettes, §2 themes, §3 plot export,
#                               §4 imputation, §6 dimensionality reduction,
#                               §7 cross-validation
#   OW_dose_response.R        — §1 palettes, §2 themes, §3 plot export,
#                               §4 imputation, §6 dimensionality reduction,
#                               §7 cross-validation, §8 statistical utilities,
#                               §9 visualization utilities
#   create_summary_table.R    — §10 LaTeX export
#
# Sections:
#   1. Color Palettes & Shapes
#   2. Theme Functions
#   3. Plot Export
#   4. Data Quality & Imputation
#   5. Feature Selection
#   6. Dimensionality Reduction (sPCA / sPLS-DA)
#   7. Cross-Validation
#   8. Statistical Utilities
#   9. Visualization Utilities
#  10. LaTeX Table Export
# =============================================================================


# =============================================================================
# 1. Color Palettes & Shapes
#    Used by: OW_strain_delta_figs.R, OW_imputation_sPCA_LDA.R,
#             OW_dose_response.R
# =============================================================================

# Two-group treatment palette (Baseline / Withdrawal).
# Used in OW_imputation_sPCA_LDA.R for all-mice, strain-specific, and
# activity-group sPCA & sPLS-DA scatter plots.
withdrawal_colors <- c(
  "Naive"        = "#2C5F8D",
  "10-50_1/day"  = "#C84630"
)

# Four-group dose-response palette (Baseline, Acute, Low chronic, High chronic).
# Used in OW_dose_response.R for 3-dose/4-strain sPCA, sPLS-DA, and OR score plots.
withdrawal_dose_response_colors <- c(
  "Naive"        = "#2C5F8D",
  "Acute"        = "#C47A2B",
  "10-50_1/day"  = "#C84630",
  "20-100_2/day" = "#32093B"
)

# C57BL/6J-only 3-dose palette (Baseline, Acute, Low chronic).
# Used in OW_dose_response.R for the B6J acute + low-chronic dose design.
B6J_withdrawal_dose_response_colors <- c(
  "Naive"       = "#2C5F8D",
  "Acute"       = "#7AB648",
  "10-50_1/day" = "#C84630"
)

# Nine-strain palette (RColorBrewer Dark2 extended with 2 greys).
# Used in OW_strain_delta_figs.R for per-strain bar plots and in
# OW_imputation_sPCA_LDA.R for delta-value sPCA scatter plots.
strain_delta.colors <- RColorBrewer::brewer.pal(8, "Dark2") %>% c("#9E9E9E", "#545454")

# Green gradient (light → dark) mapped to continuous baseline locomotion score.
# Used in OW_imputation_sPCA_LDA.R for the delta sPCA plot coloured by locomotion.
strain_delta_loco.colors <- brewer.pal(9, "Greens")[4:9]

# Two-level activity-group palette (Low / High baseline locomotion).
# Used in OW_imputation_sPCA_LDA.R for the delta sPLS-DA scatter plot.
strain_delta_loco_sPLSDA.colors <- c(
  "Low"  = "#74C476",
  "High" = "#00441B"
)

# Point shape mapping for treatment condition (Withdrawal = ×, Naive = filled circle).
# Used in OW_imputation_sPCA_LDA.R for the all-mice sPLS-DA with tx shape + strain colour.
tx_shapes <- c("10-50_1/day" = 4, "Naive" = 21)

# Point shape mapping for the four strains in the multi-strain dose-response design.
# Used in OW_dose_response.R sPCA and sPLS-DA scatter plots.
dose_response_strain_shapes <- c(
  "129S1/SvImJ" = 23,
  "BALB/cJ"     = 25,
  "C57BL/6J"    = 21,
  "DBA/2J"      = 8
)


# =============================================================================
# 2. Theme Functions
#    Used by: OW_strain_delta_figs.R  — theme_strain_deltas
#             OW_imputation_sPCA_LDA.R — theme_strain_deltas, theme_sPCA,
#                                        theme_sPLSDA
#             OW_dose_response.R       — theme_strain_deltas, theme_sPCA,
#                                        theme_sPLSDA
# =============================================================================

#' ggplot2 Theme for Strain Delta Bar Plots
#'
#' Minimal white-panel theme used for per-strain withdrawal-delta summary bar
#' plots. Hides x-axis tick labels (strain identity is conveyed by fill colour),
#' rotates y-axis tick labels 90 degrees, and renders axis titles in bold at
#' 1.3x base size.
#'
#' @param base_size Numeric. Base font size in points. Default 11.
#' @param base_family Character. Base font family. Default \code{""} (device default).
#'
#' @return A \code{ggplot2} theme object.
#'
#' @seealso \code{\link{theme_sPCA}}, \code{\link{theme_sPLSDA}}
#' @export
theme_strain_deltas <- function(base_size = 11, base_family = "") {
  ggplot2::theme_minimal(base_size = base_size, base_family = base_family) +
    ggplot2::theme(
      # Remove legend
      legend.position = "none",

      # Panel styling - clean and minimal
      panel.grid.major = ggplot2::element_blank(),
      panel.grid.minor = ggplot2::element_blank(),
      panel.background = ggplot2::element_rect(fill = "white", color = NA),
      panel.border = ggplot2::element_rect(fill = NA, color = "black", linewidth = 0.5),

      # Axis styling - no ticks
      axis.line = ggplot2::element_blank(),
      axis.ticks = ggplot2::element_blank(),
      axis.text.y = ggplot2::element_text(color = "black", size = ggplot2::rel(1.1),
                                          angle = 90, hjust = 0.5, vjust = -1),
      axis.text.x = ggplot2::element_blank(),
      axis.title = ggplot2::element_text(color = "black", size = ggplot2::rel(1.3), face = "bold"),
      axis.title.y = ggplot2::element_text(vjust = -1),

      # Plot styling
      plot.background = ggplot2::element_rect(fill = "white", color = NA),
      plot.title = ggplot2::element_text(face = "bold", size = ggplot2::rel(1.2), hjust = 0.5),
      plot.margin = ggplot2::margin(10, 10, 10, 10)
    )
}

#' ggplot2 Theme for sPCA Scatter Plots
#'
#' Minimal white-panel theme used for sparse PCA score scatter plots. Retains
#' both axes with tick labels at 1.1x base size and bold axis titles at
#' 1.5x base size. Applied after \code{sPCA_sPLSDA_by_group()} to override
#' the default theme on the returned scatter figure.
#'
#' @param base_size Numeric. Base font size in points. Default 11.
#' @param base_family Character. Base font family. Default \code{""} (device default).
#'
#' @return A \code{ggplot2} theme object.
#'
#' @seealso \code{\link{theme_strain_deltas}}, \code{\link{theme_sPLSDA}}
#' @export
theme_sPCA <- function(base_size = 11, base_family = "") {
  ggplot2::theme_minimal(base_size = base_size, base_family = base_family) +
    ggplot2::theme(
      # Panel styling - clean and minimal
      panel.grid.major = ggplot2::element_blank(),
      panel.grid.minor = ggplot2::element_blank(),
      panel.background = ggplot2::element_rect(fill = "white", color = NA),
      panel.border = ggplot2::element_rect(fill = NA, color = "black", linewidth = 0.5),

      # Axis styling - no ticks
      axis.line = ggplot2::element_blank(),
      axis.ticks = ggplot2::element_blank(),
      axis.text = ggplot2::element_text(color = "black", size = ggplot2::rel(1.1)),
      axis.title = ggplot2::element_text(color = "black", size = ggplot2::rel(1.5), face = "bold"),

      # Plot styling
      plot.background = ggplot2::element_rect(fill = "white", color = NA),
      plot.title = ggplot2::element_text(face = "bold", size = ggplot2::rel(1.2), hjust = 0.5),
      plot.margin = ggplot2::margin(10, 10, 10, 10)
    )
}

#' ggplot2 Theme for sPLS-DA Scatter Plots
#'
#' Minimal white-panel theme used for sparse PLS-DA latent variable scatter
#' plots. Similar to \code{theme_sPCA} but with larger axis title text
#' (1.8x base size) to suit the wider panel format used for sPLS-DA figures.
#'
#' @param base_size Numeric. Base font size in points. Default 11.
#' @param base_family Character. Base font family. Default \code{""} (device default).
#'
#' @return A \code{ggplot2} theme object.
#'
#' @seealso \code{\link{theme_strain_deltas}}, \code{\link{theme_sPCA}}
#' @export
theme_sPLSDA <- function(base_size = 11, base_family = "") {
  ggplot2::theme_minimal(base_size = base_size, base_family = base_family) +
    ggplot2::theme(
      # Panel styling - clean and minimal
      panel.grid.major = ggplot2::element_blank(),
      panel.grid.minor = ggplot2::element_blank(),
      panel.background = ggplot2::element_rect(fill = "white", color = NA),
      panel.border = ggplot2::element_rect(fill = NA, color = "black", linewidth = 0.5),

      # Axis styling - no ticks
      axis.line = ggplot2::element_blank(),
      axis.ticks = ggplot2::element_blank(),
      axis.text = ggplot2::element_text(color = "black", size = ggplot2::rel(1.2)),
      axis.title = ggplot2::element_text(color = "black", size = ggplot2::rel(1.8), face = "bold"),

      # Plot styling
      plot.background = ggplot2::element_rect(fill = "white", color = NA),
      plot.title = ggplot2::element_text(face = "bold", size = ggplot2::rel(1.2), hjust = 0.5),
      plot.margin = ggplot2::margin(10, 10, 10, 10)
    )
}


# =============================================================================
# 3. Plot Export
#    Used by: OW_strain_delta_figs.R, OW_imputation_sPCA_LDA.R,
#             OW_dose_response.R
# =============================================================================

#' Export a ggplot to PDF with Fixed Panel Dimensions
#'
#' Converts a ggplot object to a grob and overrides the panel width and height
#' to exact physical dimensions before exporting to PDF. The total page size is
#' computed from the modified grob so that the plotting region is identical
#' across figures regardless of axis labels, legends, or other non-panel
#' elements.
#'
#' @param plot_object A ggplot2 plot object to export.
#' @param filename Character. File path for the output PDF (e.g.,
#'   `"figures/lda_scatter.pdf"`). Parent directories must already exist.
#' @param width Numeric. Desired panel width in inches. Default is 3.
#' @param height Numeric. Desired panel height in inches. Default is 2.5.
#'
#' @return Called for its side effect (writes a PDF to `filename`). Returns
#'   invisibly.
#'
#' @importFrom grid unit convertWidth convertHeight grid.draw
#' @importFrom ggplot2 ggplotGrob
#' @importFrom grDevices pdf dev.off
#'
#' @export
print_fixed_panel_size <- function(plot_object, filename, width = 3, height = 2.5) {

  h <- grid::unit(height, "in")
  w <- grid::unit(width, "in")

  g <- ggplot2::ggplotGrob(plot_object)
  # Find the panel
  panel_idx <- g$layout[g$layout$name == "panel", ]
  # Set fixed dimensions
  g$widths[panel_idx$l] <- w
  g$heights[panel_idx$t] <- h
  width <- grid::convertWidth(sum(g$widths), "in", valueOnly = TRUE)
  height <- grid::convertHeight(sum(g$heights), "in", valueOnly = TRUE)

  # Export with exact dimensions
  grDevices::pdf(filename, width = width, height = height, bg = "transparent")
  grid::grid.draw(g)
  grDevices::dev.off()

}


# Saves a vertical stack of ggplots to PDF with each subplot's panel locked
# to the inch heights in `panel_heights` (top-to-bottom). Panel width is
# locked to `panel_width`. PDF canvas auto-sizes to the result. Bypasses
# patchwork's layout entirely for sizing reliability.
print_fixed_panel_size_multi <- function(plots, filename,
                                         panel_width, panel_heights) {
  stopifnot(length(plots) == length(panel_heights))

  grobs <- lapply(seq_along(plots), function(i) {
    g <- ggplot2::ggplotGrob(plots[[i]])
    panel_idx <- g$layout[g$layout$name == "panel", ]
    g$heights[panel_idx$t] <- grid::unit(panel_heights[i], "in")
    g$widths[panel_idx$l]  <- grid::unit(panel_width, "in")
    g
  })

  combined <- Reduce(function(a, b) rbind(a, b, size = "first"), grobs)

  width  <- grid::convertWidth(sum(combined$widths),   "in", valueOnly = TRUE)
  height <- grid::convertHeight(sum(combined$heights), "in", valueOnly = TRUE)

  grDevices::pdf(filename, width = width, height = height, bg = "transparent")
  grid::grid.draw(combined)
  grDevices::dev.off()
}


# =============================================================================
# 4. Data Quality & Imputation
#    Used by: OW_imputation_sPCA_LDA.R, OW_dose_response.R
#
#    Intended call order:
#      make_na_summary()                  — compute per-feature missingness
#      filter_na_summary()                — flag features that exceed thresholds
#      median_imputation_by_strain_and_tx() — impute remaining NAs
#      complete_and_impute()              — synthesise missing timepoints then re-impute
# =============================================================================

#' Summarize Missing Data by Treatment (and Optionally by Strain)
#'
#' Computes per-feature NA counts and percentages grouped by treatment (and
#' optionally by strain). The output is passed directly to
#' \code{\link{filter_na_summary}} to flag features for removal before
#' imputation.
#'
#' @param df A data frame containing at minimum the columns \code{tx} and
#'   the numeric behavioral feature columns, plus \code{strain} if
#'   \code{by_strain = TRUE}.
#' @param by_strain Logical. If \code{TRUE}, results are grouped by both
#'   \code{strain} and \code{tx}. If \code{FALSE} (default), results are
#'   grouped by \code{tx} only.
#'
#' @return A tibble in long format with one row per feature per group, and
#'   columns: strain (if \code{by_strain = TRUE}), tx, n, feature, n_na,
#'   n_not_na, pct_na.
#'
#' @seealso \code{\link{filter_na_summary}}
#' @importFrom dplyr group_by summarise across n
#' @importFrom tidyr pivot_longer
#' @export
make_na_summary <- function(df, by_strain = FALSE){

  if(by_strain){
    na_summary <- df |>
      dplyr::group_by(strain, tx) |>
      dplyr::summarise(
        n = dplyr::n(),
        dplyr::across(distance_traveled_150m:median_rearpaw_60m, list(
          n_na = ~sum(is.na(.)),
          n_not_na = ~sum(!is.na(.)),
          pct_na = ~round(mean(is.na(.)) * 100, 1)
        )),
        .groups = "drop"
      ) |>
      tidyr::pivot_longer(-c(strain, tx, n),
                          names_to = c("feature", ".value"),
                          names_pattern = "(.+)_(n_na|n_not_na|pct_na)")
  }else{
    na_summary <- df |>
      dplyr::group_by(tx) |>
      dplyr::summarise(
        n = dplyr::n(),
        dplyr::across(distance_traveled_150m:median_rearpaw_60m, list(
          n_na = ~sum(is.na(.)),
          n_not_na = ~sum(!is.na(.)),
          pct_na = ~round(mean(is.na(.)) * 100, 1)
        )),
        .groups = "drop"
      ) |>
      tidyr::pivot_longer(-c(tx, n),
                          names_to = c("feature", ".value"),
                          names_pattern = "(.+)_(n_na|n_not_na|pct_na)")
  }
  return(na_summary)
}


#' Filter and Rank Variables with High Missingness
#'
#' Decides which features are observed robustly enough for median imputation to
#' carry meaning. The returned tibble is a \strong{removal list} — the caller
#' drops these features with \code{dplyr::select(-c(...$feature))}.
#'
#' The decision is a cascade, evaluated for every feature in every
#' strain/treatment group produced by \code{\link{make_na_summary}}:
#' \enumerate{
#'   \item \code{pct_na > perc_missing} — more than the tolerated share of the
#'     group is missing. Discard the feature
#'     (\code{reason = "exceeds_pct_missing"}).
#'   \item Otherwise \code{n_na > 0 & n_not_na < min_n_not_na} — something is
#'     missing, but too few observations remain to impute it from. Discard the
#'     feature (\code{reason = "too_few_observations"}).
#'   \item Otherwise keep the feature and impute its missing values.
#' }
#'
#' A feature is removed from the analysis group if \emph{any single} group hits
#' branch 1 or 2. Branch order is load-bearing: a group over the percentage bar
#' is labelled \code{"exceeds_pct_missing"} even when it also holds fewer than
#' \code{min_n_not_na} observations.
#'
#' Two properties of the cascade are deliberate:
#' \itemize{
#'   \item \strong{Both thresholds are inclusive.} Exactly \code{perc_missing}
#'     percent missing, or exactly \code{min_n_not_na} observations, is
#'     acceptable and is kept.
#'   \item \strong{Branch 2 is gated on \code{n_na > 0}.} The observation floor
#'     exists to keep the imputation median trustworthy, so it applies only where
#'     a median will actually be computed. A group of 2 fully-measured mice has
#'     nothing to impute and is kept; the same group missing one value is
#'     discarded. The gate reads \code{n_na} rather than \code{pct_na} because
#'     \code{\link{make_na_summary}} rounds \code{pct_na} to one decimal place.
#' }
#'
#' Both thresholds are defined once at the top of each analysis script as
#' \code{na.max.pct.missing} and \code{na.min.observations}, and passed here by
#' name. Pass them as scalars: handing a two-element vector to
#' \code{perc_missing} silently recycles it across the summary rows, testing
#' alternate rows against alternate thresholds.
#'
#' @param df A tibble produced by \code{\link{make_na_summary}}.
#' @param perc_missing Numeric. Maximum tolerated percentage of missing values in
#'   a group; groups strictly above this are discarded. Default 50.
#' @param min_n_not_na Integer. Minimum number of non-missing observations a
#'   group must retain once anything is missing; groups strictly below this are
#'   discarded. Default 3.
#'
#' @return A tibble of the features to remove, sorted descending by \code{n},
#'   with columns \code{feature}, \code{n} (how many groups triggered removal),
#'   and \code{reason} (the branch that fired, or the distinct branches joined by
#'   \code{"+"} when a feature fails different bars in different groups).
#'
#' @seealso \code{\link{make_na_summary}}
#' @importFrom dplyr mutate case_when filter group_by summarize arrange desc n
#' @export
filter_na_summary <- function(df, perc_missing = 50, min_n_not_na = 3){
  df |>
    dplyr::mutate(
      reason = dplyr::case_when(
        # 1. Too much of this group is missing for a median to mean anything.
        pct_na > perc_missing               ~ "exceeds_pct_missing",
        # 2. Something is missing, but too little remains to impute it from.
        #    Gated on n_na so a fully-measured group is never penalised for size.
        n_na > 0 & n_not_na < min_n_not_na  ~ "too_few_observations",
        # 3. Otherwise the feature is kept and its missing values are imputed.
        TRUE                                ~ NA_character_
      )
    ) |>
    dplyr::filter(!is.na(reason)) |>
    dplyr::group_by(feature) |>
    dplyr::summarize(
      n      = dplyr::n(),
      reason = paste(sort(unique(reason)), collapse = "+"),
      .groups = "drop"
    ) |>
    dplyr::arrange(dplyr::desc(n))
}


#' Median Imputation by Strain and Treatment
#'
#' Replaces \code{NA} values in each numeric column with the within-group
#' median, where groups are defined by the combination of \code{strain} and
#' \code{tx}. Preserves group-level variation while allowing downstream
#' analyses to proceed without listwise deletion.
#'
#' @param df A data frame containing at minimum the columns \code{strain}
#'   (character/factor identifying the mouse strain) and \code{tx}
#'   (character/factor identifying the treatment condition), plus any number
#'   of numeric behavioral feature columns.
#'
#' @return A data frame with the same structure as \code{df}, with \code{NA}
#'   values in numeric columns replaced by the within-group median.
#'
#' @export
median_imputation_by_strain_and_tx <- function(df){
  imputed_df <- df |>
    dplyr::group_by(strain, tx) |>
    dplyr::mutate(dplyr::across(dplyr::where(is.numeric),
                                ~ ifelse(is.na(.), median(., na.rm = TRUE), .))) |>
    dplyr::ungroup()

  return(imputed_df)

}


#' Complete Missing Timepoints and Impute by Group
#'
#' Ensures every subject has a row for every timepoint by inserting NA rows
#' where timepoints are absent, then imputes remaining missing values with
#' group-level medians.
#'
#' @param df A data frame in long or semi-wide format.
#' @param id_col Character. Column name uniquely identifying each subject.
#' @param time_col Character. Column name for the timepoint variable.
#' @param group_cols Character vector. Column names defining the grouping
#'   structure for median imputation.
#' @param value_cols Character or integer vector. Column names (or indices) of
#'   the numeric variables to impute.
#'
#' @return A data frame with one row per subject per timepoint, NA values
#'   replaced with within-group medians.
#'
#' @importFrom dplyr select distinct left_join group_by mutate across all_of ungroup
#' @importFrom tidyr crossing
#' @importFrom rlang sym
#'
#' @export
complete_and_impute <- function(df, id_col, time_col, group_cols, value_cols) {

  # Handle column indices if passed instead of names
  if (is.numeric(value_cols)) {
    value_cols <- names(df)[value_cols]
  }

  # Mouse-level factors (constant per mouse) - remove time_col for skeleton
  mouse_level_groups <- setdiff(group_cols, time_col)

  # Get the factor levels associated with each mouse
  mouse_factors <- df |>
    dplyr::select(all_of(c(id_col, mouse_level_groups))) |>
    distinct()

  # Get all timepoints that should exist
  all_timepoints <- unique(df[[time_col]])

  # Create complete skeleton: every mouse x every timepoint
  complete_skeleton <- mouse_factors |>
    crossing(!!sym(time_col) := all_timepoints)

  # Join back the original data (value columns only)
  df_complete <- complete_skeleton |>
    left_join(
      df |> dplyr::select(all_of(c(id_col, time_col, value_cols))),
      by = c(id_col, time_col)
    )

  # Impute using full group_cols (strain + tx)
  df_imputed <- df_complete |>
    group_by(across(all_of(group_cols))) |>
    mutate(across(all_of(value_cols),
                  ~ifelse(is.na(.), median(., na.rm = TRUE), .))) |>
    ungroup()

  return(df_imputed)
}


# =============================================================================
# 5. Feature Selection
#    Used by: OW_strain_delta_figs.R
# =============================================================================

#' Screen for Directionally Consistent Phenotypes
#'
#' Two-stage feature screening applied to withdrawal-delta data. First, for
#' each numeric feature the function computes the proportion of per-mouse
#' values that are positive, negative, or effectively zero (below
#' \code{zero_tolerance}). Directional consistency is defined as the larger of
#' the two proportions (positive or negative), ranging from 0.5 (no
#' consistent direction) to 1.0 (all mice change in the same direction).
#' Second, a signal-to-noise ratio (mean absolute change divided by SD) is
#' computed to rank the retained features. Callers typically filter by a
#' minimum consistency (e.g., \code{> 0.7}) and then rank by
#' \code{signal_to_noise}.
#'
#' @param df A data frame whose numeric columns are treated as features.
#'   A \code{strain} column is expected but is excluded from feature scoring.
#' @param zero_tolerance Numeric. Dead-zone threshold: per-mouse values with
#'   absolute magnitude below this are counted as zero rather than positive or
#'   negative, preventing noise near zero from inflating directional
#'   consistency. Default 0.05.
#'
#' @return A data frame with one row per feature and columns: feature,
#'   mean_change, sd_change, cv, prop_positive, prop_negative, prop_zero,
#'   directional_consistency, signal_to_noise.
#'
#' @export
select_consistent_features <- function(df, zero_tolerance = 0.05) {

  # Get numeric feature columns only
  feature_cols <- df %>% dplyr::select(where(is.numeric)) %>% names()

  # Calculate metrics for each feature
  feature_metrics <- data.frame(
    feature = character(),
    mean_change = numeric(),
    sd_change = numeric(),
    cv = numeric(),
    prop_positive = numeric(),
    prop_negative = numeric(),
    prop_zero = numeric(),
    directional_consistency = numeric(),
    signal_to_noise = numeric(),
    stringsAsFactors = FALSE
  )

  for (feat in feature_cols) {
    values <- df[[feat]]
    values_clean <- values[!is.na(values)]

    # Basic statistics
    mean_val <- mean(values_clean)
    sd_val <- sd(values_clean)
    cv_val <- abs(sd_val / mean_val) * 100

    # Directional proportions
    prop_pos <- sum(values_clean > zero_tolerance) / length(values_clean)
    prop_neg <- sum(values_clean < -zero_tolerance) / length(values_clean)
    prop_zero <- sum(abs(values_clean) <= zero_tolerance) / length(values_clean)

    # Directional consistency: what proportion goes in the predominant direction?
    dir_consistency <- max(prop_pos, prop_neg)

    # Signal to noise: mean absolute change / SD
    signal_to_noise <- mean(abs(values_clean)) / sd_val

    feature_metrics <- rbind(feature_metrics, data.frame(
      feature = feat,
      mean_change = mean_val,
      sd_change = sd_val,
      cv = cv_val,
      prop_positive = prop_pos,
      prop_negative = prop_neg,
      prop_zero = prop_zero,
      directional_consistency = dir_consistency,
      signal_to_noise = signal_to_noise
    ))
  }

  return(feature_metrics)
}


# =============================================================================
# 6. Dimensionality Reduction (sPCA / sPLS-DA)
#    Used by: OW_imputation_sPCA_LDA.R, OW_dose_response.R
# =============================================================================

#' Sparse PCA and sPLS-DA Analysis by Group
#'
#' Performs sparse PCA and supervised sPLS-DA on behavioral feature data.
#'
#' @param df A data frame where columns 1 to (`first_pheno_col` - 1) contain
#'   metadata and columns `first_pheno_col` to `ncol(df)` contain numeric
#'   behavioral features.
#' @param obs_id_col Character string naming the column that uniquely identifies
#'   each observation.
#' @param contrast_col Character string naming the grouping variable for sPLS-DA.
#' @param other_metadata Character vector of additional metadata columns to
#'   carry through, or NULL.
#' @param spca_ncomp Integer or NULL. Number of sparse PCs. When NULL, auto-
#'   selected from a preliminary standard PCA using `var_threshold`.
#' @param var_threshold Numeric. Cumulative variance threshold for auto-
#'   selecting `spca_ncomp`. Default 0.90.
#' @param spca_max_iter Integer. Maximum number of iterations for the iterative
#'   sparse-SVD (NIPALS-type) algorithm used by mixOmics::spca. Default 1000.
#' @param splsda_ncomp Integer. Number of sPLS-DA components. Default 2.
#' @param first_pheno_col Integer. Column index where phenotype features begin.
#'   Default 6.
#' @param spca_color_var Character or NULL. Metadata column mapped to color in
#'   the sPCA scatter.
#' @param spca_shape_var Character or NULL. Metadata column mapped to shape in
#'   the sPCA scatter.
#' @param spca_color_palette Named color vector (discrete) or color vector/list
#'   (continuous), or NULL.
#' @param spca_shape_values Named shape vector, or NULL.
#' @param sPLSDA_color_var Character or NULL. Metadata column mapped to color in
#'   the sPLS-DA scatter.
#' @param sPLSDA_shape_var Character or NULL. Metadata column mapped to shape in
#'   the sPLS-DA scatter.
#' @param sPLSDA_color_palette Named color vector or NULL.
#' @param sPLSDA_shape_values Named shape vector, or NULL.
#' @param include_legend Logical. Whether to include legends. Default FALSE.
#'
#' @return A named list with sPCA and sPLS-DA outputs (scores, loadings, figures,
#'   model objects).
#'
#' @export
sPCA_sPLSDA_by_group <- function(df,
                                 obs_id_col,
                                 contrast_col,
                                 other_metadata     = NULL,
                                 spca_ncomp         = NULL,
                                 var_threshold      = 0.90,
                                 spca_max_iter      = 1000,
                                 splsda_ncomp       = 2,
                                 first_pheno_col    = 6,
                                 spca_color_var     = NULL,
                                 spca_shape_var     = NULL,
                                 spca_color_palette = NULL,
                                 spca_shape_values  = NULL,
                                 sPLSDA_color_var      = NULL,
                                 sPLSDA_shape_var      = NULL,
                                 sPLSDA_color_palette  = NULL,
                                 sPLSDA_shape_values   = NULL,
                                 include_legend     = FALSE) {

  # ---------------------------------------------------------------------------
  # Helper: apply the appropriate color scale based on continuous vs discrete
  # ---------------------------------------------------------------------------
  apply_color_scale <- function(p, color_palette, is_continuous, scale_type = "color") {

    scale_fn <- switch(scale_type,
                       color = list(manual    = ggplot2::scale_color_manual,
                                    gradient  = ggplot2::scale_color_gradient,
                                    gradientn = ggplot2::scale_color_gradientn),
                       fill  = list(manual    = ggplot2::scale_fill_manual,
                                    gradient  = ggplot2::scale_fill_gradient,
                                    gradientn = ggplot2::scale_fill_gradientn))

    if (is.null(color_palette)) return(p)

    if (is_continuous) {
      if (is.list(color_palette) && all(c("low", "high") %in% names(color_palette))) {
        p <- p + scale_fn$gradient(low = color_palette$low, high = color_palette$high)
      } else {
        p <- p + scale_fn$gradientn(colors = color_palette)
      }
    } else {
      p <- p + scale_fn$manual(values = color_palette)
    }

    p
  }

  # ---------------------------------------------------------------------------
  # Helper: build a scatter plot with optional color and shape mappings
  # ---------------------------------------------------------------------------
  build_scatter <- function(plot_df, x_col, y_col, x_lab, y_lab,
                            color_var, shape_var,
                            color_palette, shape_values,
                            point_size, plot_theme, include_legend) {

    p <- ggplot2::ggplot(plot_df, ggplot2::aes(x = .data[[x_col]], y = .data[[y_col]]))

    # Detect whether color variable is continuous
    color_is_continuous <- FALSE
    if (!is.null(color_var)) {
      color_is_continuous <- is.numeric(plot_df[[color_var]])
    }

    # Assemble point aesthetics dynamically
    point_mapping <- list()
    if (!is.null(color_var)) point_mapping[["colour"]] <- rlang::sym(color_var)
    if (!is.null(shape_var)) point_mapping[["shape"]]  <- rlang::sym(shape_var)

    # When shape is mapped, also map fill to the color variable so that
    # fillable point shapes (21-25) are colored consistently
    if (!is.null(shape_var) && !is.null(color_var)) {
      point_mapping[["fill"]] <- rlang::sym(color_var)
    }

    if (length(point_mapping) > 0) {
      p <- p + ggplot2::geom_point(size = point_size,
                                   mapping = do.call(ggplot2::aes, point_mapping))
    } else {
      p <- p + ggplot2::geom_point(size = point_size)
    }

    # Apply color and fill scales
    if (!is.null(color_var)) {
      p <- apply_color_scale(p, color_palette, color_is_continuous, "color")

      if (!is.null(shape_var)) {
        p <- apply_color_scale(p, color_palette, color_is_continuous, "fill")
      }
    }

    # Apply shape scale
    if (!is.null(shape_var) && !is.null(shape_values)) {
      p <- p + ggplot2::scale_shape_manual(values = shape_values)
    }

    p <- p + ggplot2::labs(x = x_lab, y = y_lab) + plot_theme

    if (!include_legend) {
      p <- p + ggplot2::theme(legend.position = "none")
    }

    p
  }

  # ---------------------------------------------------------------------------
  # 0. Preprocessing: remove zero-variance features and z-score transform
  # ---------------------------------------------------------------------------

  # Remove 0 variance features
  df <- df |> dplyr::select(1:(first_pheno_col - 1),
                            dplyr::where(~ is.numeric(.) && var(., na.rm = TRUE) > 0))

  feature_matrix   <- df[first_pheno_col:ncol(df)]
  zscored_features <- as.data.frame(sapply(feature_matrix, function(x) as.vector(scale(x))))
  treatment_labels <- df |> dplyr::pull(!!rlang::sym(contrast_col)) |> as.factor()

  # Report splsda_ncomp being used
  message("sPLS-DA fitting with ncomp = ", splsda_ncomp, ".")

  # Assemble the set of metadata columns to retain in score data frames
  metadata_cols <- unique(c(
    obs_id_col, contrast_col,
    spca_color_var, spca_shape_var,
    sPLSDA_color_var,  sPLSDA_shape_var,
    other_metadata
  ))

  # Identify which metadata columns are continuous
  continuous_meta <- metadata_cols[sapply(metadata_cols, function(col) is.numeric(df[[col]]))]
  cols_to_not_coerce <- unique(c(obs_id_col, continuous_meta))

  # ---------------------------------------------------------------------------
  # Determine number of sparse PCs
  # ---------------------------------------------------------------------------
  max_ncomp <- min(nrow(zscored_features), ncol(zscored_features)) - 1

  if (is.null(spca_ncomp)) {
    pre_pca             <- prcomp(zscored_features, center = FALSE, scale. = FALSE)
    pre_pca_cumvar      <- cumsum(pre_pca$sdev^2) / sum(pre_pca$sdev^2)
    spca_ncomp          <- which(pre_pca_cumvar >= var_threshold)[1]

    if (is.na(spca_ncomp)) {
      spca_ncomp <- max_ncomp
      warning("Standard PCA cumulative variance never reached ", var_threshold * 100,
              "%. Using maximum components: ", spca_ncomp, ".")
    } else {
      spca_ncomp <- min(spca_ncomp, max_ncomp)
    }

    message("spca_ncomp auto-selected: ", spca_ncomp, " components ",
            "(standard PCA captures ", round(pre_pca_cumvar[spca_ncomp] * 100, 1),
            "% at this rank; threshold: ", var_threshold * 100, "%).")

  } else if (spca_ncomp > max_ncomp) {
    warning("Requested spca_ncomp (", spca_ncomp, ") exceeds maximum (",
            max_ncomp, "). Clamping to ", max_ncomp, ".")
    spca_ncomp <- max_ncomp
  }

  # ---------------------------------------------------------------------------
  # 1. Sparse PCA
  # ---------------------------------------------------------------------------
  spca_model <- mixOmics::spca(zscored_features, ncomp = spca_ncomp,
                               max.iter = spca_max_iter)

  # Cumulative variance explained by the sparse PCA
  spca_cumulative_var <- sum(spca_model$prop_expl_var$X)

  # Variance explained per component
  fig_spca_explained_var <- spca_model$prop_expl_var |>
    as.data.frame() |>
    tibble::rownames_to_column(var = "PC") |>
    dplyr::mutate(PC = as.numeric(stringr::str_remove(PC, "PC"))) |>
    ggplot2::ggplot(ggplot2::aes(PC, X)) +
    ggplot2::geom_col()

  # Per-mouse PC scores with metadata
  spca_loading_matrix <- spca_model$loadings[[1]]
  spca_scores <- (spca_model$X %*% spca_loading_matrix) |>
    dplyr::bind_cols(df |> dplyr::select(dplyr::all_of(metadata_cols))) |>
    dplyr::mutate(dplyr::across(dplyr::all_of(setdiff(metadata_cols, cols_to_not_coerce)),
                                as.factor))

  # PC1 vs PC2 scatter plot
  pct_var_pc1 <- round(spca_model$prop_expl_var$X[1] * 100, 1)
  pct_var_pc2 <- round(spca_model$prop_expl_var$X[2] * 100, 1)

  fig_spca_scatter <- build_scatter(
    plot_df       = spca_scores,
    x_col         = "PC1",
    y_col         = "PC2",
    x_lab         = paste0("PC1 (", pct_var_pc1, "%)"),
    y_lab         = paste0("PC2 (", pct_var_pc2, "%)"),
    color_var     = spca_color_var,
    shape_var     = spca_shape_var,
    color_palette = spca_color_palette,
    shape_values  = spca_shape_values,
    point_size    = 2,
    plot_theme    = theme_sPCA(),
    include_legend = include_legend
  )

  # PC1 feature loadings bar plot
  spca_loadings_df <- spca_loading_matrix |>
    as.data.frame() |>
    tibble::rownames_to_column(var = "Feature")

  # ---------------------------------------------------------------------------
  # 2. sPLS-DA on z-scored features
  # ---------------------------------------------------------------------------
  splsda_model <- mixOmics::splsda(zscored_features, treatment_labels,
                                   ncomp = splsda_ncomp)

  splsda_scores <- (splsda_model$X %*% splsda_model$loadings[[1]]) |>
    dplyr::bind_cols(df |> dplyr::select(dplyr::all_of(metadata_cols))) |>
    dplyr::mutate(dplyr::across(dplyr::all_of(setdiff(metadata_cols, cols_to_not_coerce)),
                                as.factor))

  # sPLS-DA scatter plot
  if (splsda_ncomp >= 2) {
    fig_splsda_scatter <- build_scatter(
      plot_df       = splsda_scores,
      x_col         = "comp1",
      y_col         = "comp2",
      x_lab         = "Comp 1",
      y_lab         = "Comp 2",
      color_var     = sPLSDA_color_var,
      shape_var     = sPLSDA_shape_var,
      color_palette = sPLSDA_color_palette,
      shape_values  = sPLSDA_shape_values,
      point_size    = 2,
      plot_theme    = theme_sPLSDA(),
      include_legend = include_legend
    )
  } else {
    # Single-component: jitter plot on LD1
    p <- ggplot2::ggplot(splsda_scores,
                         ggplot2::aes(x = .data[[contrast_col]], y = .data[["comp1"]]))

    point_mapping <- list()
    if (!is.null(sPLSDA_color_var)) point_mapping[["colour"]] <- rlang::sym(sPLSDA_color_var)
    if (!is.null(sPLSDA_shape_var)) point_mapping[["shape"]]  <- rlang::sym(sPLSDA_shape_var)
    if (!is.null(sPLSDA_shape_var) && !is.null(sPLSDA_color_var)) {
      point_mapping[["fill"]] <- rlang::sym(sPLSDA_color_var)
    }

    if (length(point_mapping) > 0) {
      p <- p + ggplot2::geom_jitter(width = 0.2, size = 2,
                                    mapping = do.call(ggplot2::aes, point_mapping))
    } else {
      p <- p + ggplot2::geom_jitter(width = 0.2, size = 2)
    }

    if (!is.null(sPLSDA_color_var)) {
      color_is_continuous <- is.numeric(splsda_scores[[sPLSDA_color_var]])
      p <- apply_color_scale(p, sPLSDA_color_palette, color_is_continuous, "color")
      if (!is.null(sPLSDA_shape_var)) {
        p <- apply_color_scale(p, sPLSDA_color_palette, color_is_continuous, "fill")
      }
    }
    if (!is.null(sPLSDA_shape_var) && !is.null(sPLSDA_shape_values)) {
      p <- p + ggplot2::scale_shape_manual(values = sPLSDA_shape_values)
    }

    p <- p +
      ggplot2::labs(x = NULL,
                    y = latex2exp::TeX("$\\textbf{LD}_{\\textbf{1}}$")) +
      theme_sPLSDA()

    if (!include_legend) {
      p <- p + ggplot2::theme(legend.position = "none")
    }

    fig_splsda_scatter <- p
  }

  # LD1 feature loadings (filtered to |loading| > 0.05)
  splsda_loadings <- splsda_model$loadings[[1]] |>
    as.data.frame() |>
    tibble::rownames_to_column(var = "Feature") |>
    dplyr::filter(abs(comp1) > 0.05) |>
    dplyr::mutate(Feature = factor(Feature, levels = Feature))

  fig_splsda_ld1_loadings <- splsda_loadings |>
    ggplot2::ggplot(ggplot2::aes(x = Feature, y = comp1)) +
    ggplot2::geom_bar(stat = "identity", color = "black") +
    ggplot2::theme_classic(base_size = 12) +
    ggplot2::labs(x = "Feature", y = "Loading") +
    ggplot2::theme(axis.text.x  = ggplot2::element_text(angle = 90, hjust = 1, vjust = 0.5),
                   axis.title.x = ggplot2::element_text(size = 14),
                   axis.title.y = ggplot2::element_text(size = 14))

  # ---------------------------------------------------------------------------
  # 3. Assemble and return outputs
  # ---------------------------------------------------------------------------
  output_list <- list(
    # Sparse PCA
    spca_ncomp                 = spca_ncomp,
    spca_cumulative_var        = spca_cumulative_var,
    fig_spca_explained_var     = fig_spca_explained_var,
    df_spca_feature_loadings   = spca_loading_matrix,
    df_spca_scores             = as.data.frame(spca_scores),
    fig_spca_scatter           = fig_spca_scatter,
    model_sPCA                 = spca_model,
    # sPLS-DA
    splsda_ncomp            = splsda_ncomp,
    fig_splsda_scatter      = fig_splsda_scatter,
    df_splsda_scores        = splsda_scores,
    fig_splsda_ld1_loadings = fig_splsda_ld1_loadings,
    df_splsda_loadings      = splsda_model$loadings[[1]],
    model_sPLSDA            = splsda_model
  )

  return(output_list)
}


#' Scatter Plot of a Test Group Projected into Another Model's sPLS-DA Space
#'
#' Renders the 2-component sPLS-DA latent space of one model group and overlays
#' a second (test) group projected into it, together with the class centroids
#' used by \code{centroids.dist} to assign labels. Styled to match the scatter
#' plots produced by \code{\link{sPCA_sPLSDA_by_group}}.
#'
#' Layer order and encoding:
#' \itemize{
#'   \item model group — translucent triangles, drawn behind
#'   \item test group  — solid circles, drawn in front
#'   \item centroids   — X marks (\code{shape = 4})
#' }
#' All three layers are colored by the same variable and palette.
#'
#' Note on coordinates: the component scores passed in must come from the
#' model's latent variates (\code{model$variates$X} for the training group,
#' \code{predict(model, newdata)$variates} for the test group), not from
#' \code{X \%*\% loadings}. Only the variate space is the space the centroids
#' live in. This differs from \code{sPCA_sPLSDA_by_group}'s own score tables on
#' component 2 (see that function's \code{df_splsda_scores}); component 1 is
#' identical either way.
#'
#' @param model_scores Data frame of the model (training) group's scores with
#'   columns \code{comp1}, \code{comp2}, and \code{color_var}.
#' @param test_scores Data frame of the projected test group's scores, same
#'   columns as \code{model_scores}.
#' @param centroids Data frame of class centroids, same columns.
#' @param color_var Character. Column mapped to color. Default \code{"tx"}.
#' @param color_palette Named character vector of colors. Default
#'   \code{withdrawal_colors}.
#' @param model_alpha Numeric. Opacity of the model-group layer. Default 0.25.
#' @param point_size Numeric. Size of observation points. Default 2.
#' @param centroid_size Numeric. Size of the centroid X marks. Default 4.
#' @param centroid_stroke Numeric. Line weight of the centroid X marks.
#'   Default 1.4.
#' @param include_legend Logical. If FALSE (default) the legend is suppressed,
#'   matching the other sPLS-DA figures.
#'
#' @return A ggplot object.
#'
#' @importFrom ggplot2 ggplot geom_point aes scale_color_manual labs theme
#'
#' @export
plot_cross_model_projection <- function(model_scores, test_scores, centroids,
                                        color_var       = "tx",
                                        color_palette   = withdrawal_colors,
                                        model_alpha     = 0.25,
                                        point_size      = 2,
                                        centroid_size   = 4,
                                        centroid_stroke = 1.4,
                                        include_legend  = FALSE) {

  p <- ggplot2::ggplot() +
    # Model group behind, translucent triangles
    ggplot2::geom_point(data = model_scores,
                        ggplot2::aes(x = comp1, y = comp2,
                                     colour = .data[[color_var]]),
                        shape = 17, alpha = model_alpha, size = point_size) +
    # Test group in front, solid circles (shape 19 = geom_point's default,
    # so these points match the existing sPLS-DA scatters exactly)
    ggplot2::geom_point(data = test_scores,
                        ggplot2::aes(x = comp1, y = comp2,
                                     colour = .data[[color_var]]),
                        shape = 19, size = point_size) +
    # Class centroids used to classify the test group
    ggplot2::geom_point(data = centroids,
                        ggplot2::aes(x = comp1, y = comp2,
                                     colour = .data[[color_var]]),
                        shape = 4, size = centroid_size, stroke = centroid_stroke) +
    ggplot2::scale_color_manual(values = color_palette) +
    ggplot2::labs(x = "Comp 1", y = "Comp 2") +
    theme_sPLSDA()

  if (!include_legend) {
    p <- p + ggplot2::theme(legend.position = "none")
  }

  p
}


# =============================================================================
# 7. Cross-Validation
#    Used by: OW_imputation_sPCA_LDA.R, OW_dose_response.R
#
#    loocv()            — binary sPLS-DA models (2 groups), leave-one-out
#    kfold_splsda()     — binary sPLS-DA models (2 groups), k-fold
#    loocv_multiclass() — multi-class sPLS-DA models (3+ groups)
# =============================================================================

#' Leave-One-Out Cross-Validation for 2-Group sPLS-DA
#'
#' Runs LOO cross-validation on a fitted \code{mixOmics::splsda} model using
#' centroid distance classification on component 1, and returns classification
#' performance metrics and a confusion matrix heatmap. For models with three or
#' more outcome classes use \code{\link{loocv_multiclass}} instead.
#'
#' @param model A fitted \code{mixOmics::splsda} model object with exactly two
#'   outcome levels in \code{model$Y}.
#' @param reference_group Character. The positive class level in \code{model$Y}
#'   used as the reference when computing precision, recall, and F-beta.
#' @param beta Numeric. Beta parameter for the F-beta score weighting recall
#'   relative to precision. Default 1 (F1 score).
#'
#' @return A named list with elements \code{performance_summary} (a tibble of
#'   accuracy, precision, recall, and F-beta) and \code{fig_conf_matrix} (a
#'   ggplot2 confusion matrix tile plot).
#'
#' @seealso \code{\link{loocv_multiclass}}
#' @importFrom mixOmics perf
#' @importFrom dplyr group_by mutate ungroup
#' @importFrom ggplot2 ggplot aes geom_tile geom_text annotate scale_fill_gradient
#'   labs theme_minimal theme element_blank element_text coord_equal
#'
#' @export
loocv <- function(model, reference_group, beta = 1) {

  # Validate reference_group
  group_levels <- levels(model$Y)
  if (!reference_group %in% group_levels) {
    stop("reference_group '", reference_group, "' not found in model$Y. ",
         "Available levels: ", paste(group_levels, collapse = ", "), ".")
  }

  # Identify the non-reference group
  other_group <- setdiff(group_levels, reference_group)
  if (length(other_group) != 1) {
    stop("This function currently supports exactly 2 groups. Found ",
         length(group_levels), " levels: ",
         paste(group_levels, collapse = ", "), ".")
  }

  # Run LOO cross-validation
  perf.result <- mixOmics::perf(
    model,
    validation = "loo",
    dist = "centroids.dist"
  )

  predicted <- as.factor(perf.result$class$centroids.dist[, , "comp1"])
  actual    <- model$Y

  # Build confusion matrix
  conf.mat <- table(
    Predicted = factor(predicted, levels = group_levels),
    Actual    = factor(actual,    levels = group_levels)
  )
  print(conf.mat)

  # Index by name using reference_group, not by position
  tp <- conf.mat[reference_group, reference_group]
  tn <- conf.mat[other_group,     other_group]
  fp <- conf.mat[reference_group, other_group]
  fn <- conf.mat[other_group,     reference_group]

  accuracy    <- (tp + tn) / sum(conf.mat)
  recall      <- tp / (tp + fn)
  specificity <- tn / (tn + fp)
  precision   <- tp / (tp + fp)
  ber         <- 1 - (recall + specificity) / 2

  f_beta <- if (precision + recall > 0) {
    (1 + beta^2) * (precision * recall) / ((beta^2 * precision) + recall)
  } else {
    0
  }

  performance_summary <- data.frame(
    accuracy    = accuracy,
    specificity = specificity,
    recall      = recall,
    precision   = precision,
    f_beta      = f_beta
  )

  # Build confusion matrix plot
  conf.df <- as.data.frame(conf.mat) |>
    dplyr::group_by(Actual) |>
    dplyr::mutate(
      Total = sum(Freq),
      Pct   = round(Freq / Total * 100, 1),
      Label = paste0(Freq, "\n(", Pct, "%)")
    ) |>
    dplyr::ungroup()

  p <- ggplot2::ggplot(conf.df, ggplot2::aes(x = Actual, y = Predicted, fill = Pct)) +
    ggplot2::geom_tile(color = "white", linewidth = 1.2) +
    ggplot2::annotate("rect",
                      xmin = 0.5, xmax = length(unique(conf.df$Actual)) + 0.5,
                      ymin = 0.5, ymax = length(unique(conf.df$Predicted)) + 0.5,
                      fill = NA, color = "black", linewidth = .5) +
    ggplot2::geom_text(ggplot2::aes(label = Label), size = 6, fontface = "bold") +
    ggplot2::scale_fill_gradient(low = "white", high = "steelblue") +
    ggplot2::labs(
      title    = NULL,
      subtitle = NULL,
      x = "Actual",
      y = "Predicted"
    ) +
    ggplot2::theme_minimal(base_size = 20) +
    ggplot2::theme(
      legend.position = "none",
      panel.grid      = ggplot2::element_blank(),
      axis.text.y     = ggplot2::element_text(size = 18, angle = 90, hjust = 0.5),
      axis.text.x     = ggplot2::element_text(size = 18)
    ) +
    ggplot2::coord_equal()

  return(list(
    performance_summary = performance_summary,
    fig_conf_matrix     = p
  ))

}


#' Assign Cross-Validation Folds at the Group (Subject) Level
#'
#' Maps each observation to a fold such that all observations sharing a
#' \code{group_vec} value (e.g. a mouse's baseline and withdrawal rows) land in
#' the same fold. This gives subject-grouped / leave-one-subject-out CV so that
#' no subject is split across train and test.
#'
#' @param group_vec Vector of group ids (e.g. mouse_id), one per observation.
#' @param k_folds Integer. Requested number of folds; capped at the number of
#'   unique groups. Default 10.
#' @param seed Integer. Random seed set before shuffling groups. Default 42.
#'
#' @return Integer vector, one fold id per observation (same length and order as
#'   \code{group_vec}); observations with the same group id share a fold.
#'
#' @export
assign_folds_by_group <- function(group_vec, k_folds = 10L, seed = 42L) {
  groups <- unique(group_vec)
  k      <- min(k_folds, length(groups))

  set.seed(seed)
  shuffled    <- sample(groups)
  group_fold  <- stats::setNames(rep_len(seq_len(k), length(shuffled)), shuffled)

  unname(group_fold[match(group_vec, names(group_fold))])
}


#' K-Fold Cross-Validation for 2-Group sPLS-DA
#'
#' Runs subject-grouped k-fold cross-validation on a fitted
#' \code{mixOmics::splsda} model using centroid distance classification up to a
#' specified component, and returns classification performance metrics and a
#' confusion matrix heatmap. Folds are assigned at the \code{group} (e.g. mouse)
#' level via \code{\link{assign_folds_by_group}} so that all observations from a
#' subject stay together (no within-subject leakage). The model is refit on each
#' training fold and held-out observations are classified, mirroring the design
#' of the manual k-fold CV in \code{run_or_pipeline()} (OW_dose_response.R).
#' For models with three or more outcome classes use \code{\link{loocv_multiclass}}.
#'
#' @param model A fitted \code{mixOmics::splsda} model object with exactly two
#'   outcome levels in \code{model$Y}.
#' @param reference_group Character. The positive class level in \code{model$Y}
#'   used as the reference when computing precision, recall, and F-beta.
#' @param group Vector of subject ids (e.g. mouse_id) aligned by position to the
#'   rows of \code{model$X} / \code{model$Y}. All observations sharing an id are
#'   kept in the same fold. If \code{NULL}, each observation is its own group
#'   (standard observation-level folds).
#' @param k_folds Integer. Number of folds, capped at the number of unique
#'   groups. Default 10.
#' @param seed Integer. Random seed set before fold assignment for
#'   reproducibility. Default 42.
#' @param ncomp Integer. Number of sPLS-DA components to use for classification.
#'   Must be between 1 and the number of components in the fitted model.
#'   Default 2, matching the \code{splsda_ncomp = 2} default in
#'   \code{sPCA_sPLSDA_by_group()}.
#' @param beta Numeric. Beta parameter for the F-beta score weighting recall
#'   relative to precision. Default 1 (F1 score).
#'
#' @return A named list with elements \code{performance_summary} (a data frame
#'   of accuracy, specificity, recall, precision, and F-beta) and
#'   \code{fig_conf_matrix} (a ggplot2 confusion matrix tile plot). Structure
#'   is identical to \code{\link{loocv}} for drop-in compatibility.
#'
#' @seealso \code{\link{loocv}}, \code{\link{loocv_multiclass}}, \code{\link{assign_folds_by_group}}
#' @importFrom mixOmics splsda
#' @importFrom dplyr group_by mutate ungroup
#' @importFrom ggplot2 ggplot aes geom_tile geom_text annotate scale_fill_gradient
#'   labs theme_minimal theme element_blank element_text coord_equal
#'
#' @export
kfold_splsda <- function(model, reference_group, group = NULL, k_folds = 10L, seed = 42L, ncomp = 2L, beta = 1) {

  # Validate reference_group
  group_levels <- levels(model$Y)
  if (!reference_group %in% group_levels) {
    stop("reference_group '", reference_group, "' not found in model$Y. ",
         "Available levels: ", paste(group_levels, collapse = ", "), ".")
  }

  # Identify the non-reference group
  other_group <- setdiff(group_levels, reference_group)
  if (length(other_group) != 1) {
    stop("This function currently supports exactly 2 groups. Found ",
         length(group_levels), " levels: ",
         paste(group_levels, collapse = ", "), ".")
  }

  # Validate ncomp — mirrors loocv_multiclass()
  max_ncomp <- model$ncomp[1]
  if (ncomp < 1 || ncomp > max_ncomp) {
    stop("ncomp must be between 1 and ", max_ncomp,
         " (the number of components in the fitted model). Got: ", ncomp, ".")
  }

  # Subject-grouped k-fold CV. mixOmics::perf() accepts only an integer fold
  # count (no custom/grouped folds), so fold assignment and the refit/predict
  # loop are done manually. Folds are assigned at the `group` (e.g. mouse) level
  # via assign_folds_by_group() so a subject's observations never split across
  # train and test. When group is NULL each observation is its own group.
  if (is.null(group)) group <- seq_along(model$Y)
  if (length(group) != length(model$Y)) {
    stop("`group` must have one entry per observation (length(model$Y) = ",
         length(model$Y), "). Got length ", length(group), ".")
  }

  fold_ids <- assign_folds_by_group(group, k_folds = k_folds, seed = seed)

  # Refit the sPLS-DA on each training fold (same recipe as the fitted model:
  # max_ncomp components, non-sparse) and classify the held-out fold via centroid
  # distance. Pool predicted and actual labels across folds.
  predicted <- character(0)
  actual    <- character(0)
  for (f in sort(unique(fold_ids))) {
    test_idx  <- which(fold_ids == f)
    train_idx <- which(fold_ids != f)

    fold_fit <- mixOmics::splsda(
      model$X[train_idx, , drop = FALSE],
      model$Y[train_idx],
      ncomp = max_ncomp
    )

    fold_pred <- predict(fold_fit, newdata = model$X[test_idx, , drop = FALSE])
    predicted <- c(predicted, as.character(fold_pred$class$centroids.dist[, ncomp]))
    actual    <- c(actual,    as.character(model$Y[test_idx]))
  }

  predicted <- factor(predicted, levels = group_levels)
  actual    <- factor(actual,    levels = group_levels)

  # Build confusion matrix
  conf.mat <- table(
    Predicted = factor(predicted, levels = group_levels),
    Actual    = factor(actual,    levels = group_levels)
  )
  print(conf.mat)

  # Index by name using reference_group, not by position
  tp <- conf.mat[reference_group, reference_group]
  tn <- conf.mat[other_group,     other_group]
  fp <- conf.mat[reference_group, other_group]
  fn <- conf.mat[other_group,     reference_group]

  accuracy    <- (tp + tn) / sum(conf.mat)
  recall      <- tp / (tp + fn)
  specificity <- tn / (tn + fp)
  precision   <- tp / (tp + fp)
  ber         <- 1 - (recall + specificity) / 2

  f_beta <- if (precision + recall > 0) {
    (1 + beta^2) * (precision * recall) / ((beta^2 * precision) + recall)
  } else {
    0
  }

  performance_summary <- data.frame(
    accuracy    = accuracy,
    specificity = specificity,
    recall      = recall,
    precision   = precision,
    f_beta      = f_beta
  )

  # Build confusion matrix plot
  conf.df <- as.data.frame(conf.mat) |>
    dplyr::group_by(Actual) |>
    dplyr::mutate(
      Total = sum(Freq),
      Pct   = round(Freq / Total * 100, 1),
      Label = paste0(Freq, "\n(", Pct, "%)")
    ) |>
    dplyr::ungroup()

  p <- ggplot2::ggplot(conf.df, ggplot2::aes(x = Actual, y = Predicted, fill = Pct)) +
    ggplot2::geom_tile(color = "white", linewidth = 1.2) +
    ggplot2::annotate("rect",
                      xmin = 0.5, xmax = length(unique(conf.df$Actual)) + 0.5,
                      ymin = 0.5, ymax = length(unique(conf.df$Predicted)) + 0.5,
                      fill = NA, color = "black", linewidth = .5) +
    ggplot2::geom_text(ggplot2::aes(label = Label), size = 6, fontface = "bold") +
    ggplot2::scale_fill_gradient(low = "white", high = "steelblue") +
    ggplot2::labs(
      title    = NULL,
      subtitle = NULL,
      x = "Actual",
      y = "Predicted"
    ) +
    ggplot2::theme_minimal(base_size = 20) +
    ggplot2::theme(
      legend.position = "none",
      panel.grid      = ggplot2::element_blank(),
      axis.text.y     = ggplot2::element_text(size = 18, angle = 90, hjust = 0.5),
      axis.text.x     = ggplot2::element_text(size = 18)
    ) +
    ggplot2::coord_equal()

  return(list(
    performance_summary = performance_summary,
    fig_conf_matrix     = p
  ))

}


#' Leave-One-Out Cross-Validation for Multi-Class sPLS-DA
#'
#' Runs LOO cross-validation on a fitted `mixOmics::splsda` model using
#' centroid distance classification, and returns per-class and overall
#' performance metrics and a confusion matrix heatmap. Designed for 3+ groups.
#'
#' @param model A fitted `mixOmics::splsda` model object.
#' @param reference_group Character. The primary positive class in `model$Y`.
#' @param ncomp Integer. Number of sPLS-DA components to use for classification.
#'   Default 2.
#' @param beta Numeric. Beta parameter for the F-beta score. Default 1 (F1).
#'
#' @return A named list with `performance_summary`, `overall_summary`, and
#'   `fig_conf_matrix`.
#'
#' @importFrom mixOmics perf
#' @importFrom dplyr group_by mutate ungroup
#' @importFrom ggplot2 ggplot aes geom_tile geom_text annotate scale_fill_gradient
#'   labs theme_minimal theme element_blank element_text coord_equal
#'
#' @export
loocv_multiclass <- function(model, reference_group, ncomp = 2, beta = 1) {

  # Validate inputs
  group_levels <- levels(model$Y)
  n_groups     <- length(group_levels)
  max_ncomp    <- model$ncomp[1]

  if (!reference_group %in% group_levels) {
    stop("reference_group '", reference_group, "' not found in model$Y. ",
         "Available levels: ", paste(group_levels, collapse = ", "), ".")
  }

  if (ncomp < 1 || ncomp > max_ncomp) {
    stop("ncomp must be between 1 and ", max_ncomp,
         " (the number of components in the fitted model). Got: ", ncomp, ".")
  }

  if (ncomp > (n_groups - 1)) {
    message("Note: ncomp = ", ncomp, " exceeds K - 1 = ", n_groups - 1,
            " discriminant axes for ", n_groups, " groups. ",
            "Components beyond K - 1 carry no additional discriminant information.")
  }

  # Run LOO cross-validation
  perf.result <- mixOmics::perf(
    model,
    validation = "loo",
    dist = "centroids.dist"
  )

  # Build the component label to index into the perf results
  comp_label <- paste0("comp", ncomp)
  predicted  <- as.factor(perf.result$class$centroids.dist[, , comp_label])
  actual     <- model$Y

  # Build confusion matrix
  conf.mat <- table(
    Predicted = factor(predicted, levels = group_levels),
    Actual    = factor(actual,    levels = group_levels)
  )
  print(conf.mat)

  # ---------------------------------------------------------------------------
  # Per-class one-vs-rest metrics
  # ---------------------------------------------------------------------------
  per_class <- lapply(group_levels, function(cls) {

    tp <- conf.mat[cls, cls]
    fp <- sum(conf.mat[cls, ]) - tp
    fn <- sum(conf.mat[, cls]) - tp
    tn <- sum(conf.mat) - tp - fp - fn

    recall      <- if ((tp + fn) > 0) tp / (tp + fn) else 0
    specificity <- if ((tn + fp) > 0) tn / (tn + fp) else 0
    precision   <- if ((tp + fp) > 0) tp / (tp + fp) else 0

    f_beta_val <- if ((precision + recall) > 0) {
      (1 + beta^2) * (precision * recall) / ((beta^2 * precision) + recall)
    } else {
      0
    }

    data.frame(
      class       = cls,
      recall      = recall,
      specificity = specificity,
      precision   = precision,
      f_beta      = f_beta_val,
      stringsAsFactors = FALSE
    )
  })

  performance_summary <- do.call(rbind, per_class)

  # ---------------------------------------------------------------------------
  # Overall / macro-averaged metrics
  # ---------------------------------------------------------------------------
  accuracy        <- sum(diag(conf.mat)) / sum(conf.mat)
  macro_recall    <- mean(performance_summary$recall)
  macro_precision <- mean(performance_summary$precision)
  macro_f_beta    <- mean(performance_summary$f_beta)
  ber             <- 1 - macro_recall

  overall_summary <- data.frame(
    accuracy        = accuracy,
    macro_recall    = macro_recall,
    macro_precision = macro_precision,
    macro_f_beta    = macro_f_beta,
    ber             = ber,
    ncomp           = ncomp
  )

  # ---------------------------------------------------------------------------
  # Confusion matrix plot
  # ---------------------------------------------------------------------------
  conf.df <- as.data.frame(conf.mat) |>
    dplyr::group_by(Actual) |>
    dplyr::mutate(
      Total = sum(Freq),
      Pct   = round(Freq / Total * 100, 1),
      Label = paste0(Freq, "\n(", Pct, "%)")
    ) |>
    dplyr::ungroup()

  p <- ggplot2::ggplot(conf.df, ggplot2::aes(x = Actual, y = Predicted, fill = Pct)) +
    ggplot2::geom_tile(color = "white", linewidth = 1.2) +
    ggplot2::annotate("rect",
                      xmin = 0.5, xmax = n_groups + 0.5,
                      ymin = 0.5, ymax = n_groups + 0.5,
                      fill = NA, color = "black", linewidth = .5) +
    ggplot2::geom_text(ggplot2::aes(label = Label), size = 5, fontface = "bold") +
    ggplot2::scale_fill_gradient(low = "white", high = "steelblue") +
    ggplot2::labs(
      title    = NULL,
      subtitle = NULL,
      x = "Actual",
      y = "Predicted"
    ) +
    ggplot2::theme_minimal(base_size = 20) +
    ggplot2::theme(
      legend.position = "none",
      panel.grid      = ggplot2::element_blank(),
      axis.text.y     = ggplot2::element_text(size = 16, angle = 90, hjust = 0.5),
      axis.text.x     = ggplot2::element_text(size = 16)
    ) +
    ggplot2::coord_equal()

  return(list(
    performance_summary = performance_summary,
    overall_summary     = overall_summary,
    fig_conf_matrix     = p
  ))

}


# =============================================================================
# 8. Statistical Utilities
#    Used by: OW_dose_response.R
# =============================================================================

#' Bootstrap Confidence Interval for RPS Skill Score
#'
#' Quantifies uncertainty in the Ranked Probability Score (RPS) skill score
#' using paired percentile bootstrapping. The skill score is defined as:
#'
#'   skill = 1 - mean(RPS_model) / mean(RPS_null)
#'
#' where RPS_null is the RPS of a null model that predicts the marginal class
#' proportions for every observation. A skill of 1.0 means perfect prediction;
#' 0.0 means the model is no better than the null; negative values mean it is
#' worse. Resampling is \emph{paired} — the same index set is applied to both
#' \code{rps_obs} and \code{null_rps_obs} on every bootstrap draw — so the CI
#' correctly reflects variability in the skill difference rather than in each
#' RPS vector separately.
#'
#' Called by \code{run_or_pipeline()} at step 3d after per-observation RPS
#' values have been computed for both the LOO-CV model and the null model.
#'
#' @param rps_obs Numeric vector. Per-observation RPS values from the LOO-CV
#'   model (one value per held-out observation, range [0, 1]).
#' @param null_rps_obs Numeric vector of the same length as \code{rps_obs}.
#'   Per-observation RPS values from the null (marginal-proportion) model,
#'   computed once per fold in \code{run_or_pipeline()} step 3a-3b.
#' @param B Integer. Number of bootstrap resamples. Default 10000.
#' @param seed Integer. Random seed passed to \code{set.seed()} for
#'   reproducibility. Default 42.
#' @param conf_level Numeric. Coverage probability for the percentile
#'   interval. Default 0.95 (i.e., 2.5th and 97.5th percentiles).
#'
#' @return A named list:
#'   \describe{
#'     \item{observed}{Scalar. Point estimate of the skill score on the
#'       full data: \code{1 - mean(rps_obs) / mean(null_rps_obs)}.}
#'     \item{ci_lower}{Scalar. Lower bound of the bootstrap percentile CI.}
#'     \item{ci_upper}{Scalar. Upper bound of the bootstrap percentile CI.}
#'     \item{conf_level}{Numeric. The requested coverage level (echoed from
#'       the \code{conf_level} argument).}
#'     \item{boot_skills}{Numeric vector of length \code{B}. The full
#'       distribution of bootstrap skill scores; useful for diagnostics or
#'       plotting the bootstrap distribution.}
#'   }
#'
#' @importFrom stats quantile
#'
#' @export
bootstrap_rps_skill <- function(rps_obs, null_rps_obs, B = 10000L,
                                seed = 42L, conf_level = 0.95) {

  stopifnot(
    is.numeric(rps_obs),
    is.numeric(null_rps_obs),
    length(rps_obs) == length(null_rps_obs),
    length(rps_obs) > 0,
    B > 0
  )

  set.seed(seed)

  n <- length(rps_obs)

  # Point estimate: skill score on the full LOO-CV result.
  observed_skill <- 1 - mean(rps_obs) / mean(null_rps_obs)

  # Paired bootstrap: resample observation indices and recompute the skill
  # score on each bootstrap sample. Pairing preserves the per-observation
  # relationship between the model RPS and the null RPS.
  boot_skills <- numeric(B)
  for (b in seq_len(B)) {
    idx <- sample.int(n, replace = TRUE)
    boot_skills[b] <- 1 - mean(rps_obs[idx]) / mean(null_rps_obs[idx])
  }

  # Percentile CI: use the alpha/2 and 1-alpha/2 quantiles of the bootstrap
  # distribution (no bias-correction — appropriate for symmetric skill scores).
  alpha <- 1 - conf_level
  ci <- stats::quantile(boot_skills, probs = c(alpha / 2, 1 - alpha / 2),
                         names = FALSE)

  list(
    observed    = observed_skill,
    ci_lower    = ci[1],
    ci_upper    = ci[2],
    conf_level  = conf_level,
    boot_skills = boot_skills
  )
}


# =============================================================================
# 9. Visualization Utilities
#    Used by: OW_dose_response.R
# =============================================================================

#' Plot Latent Variable Distribution with Threshold Cutpoints
#'
#' For a proportional-odds CLM with logit link, draws one logistic density
#' curve per dose group (centred at the group-mean eta), vertical dashed lines
#' at each estimated threshold, and a rug of individual observed eta values
#' coloured by group.
#'
#' @param res Named list returned by \code{run_or_pipeline()}. Must contain:
#'   \code{or_scores}, \code{eta_scores}, \code{thresholds},
#'   \code{dose_levels}, \code{dose_labels}, \code{color_palette}.
#' @param n_pts Integer. Number of points used to draw each density curve.
#'   Default 400.
#' @param x_pad Numeric. Padding (in linear-predictor units) added to each
#'   side of the observed eta range. Default 1.5.
#'
#' @return A \code{ggplot2} object.
#'
#' @importFrom stats dlogis
#' @importFrom ggplot2 ggplot aes geom_line geom_vline annotate geom_rug
#'   scale_color_manual labs theme_classic theme element_text
#'
#' @export
plot_or_latent_diagram <- function(res, n_pts = 400L, x_pad = 1.5) {

  dose_levels <- res$dose_levels
  dose_labels <- res$dose_labels
  thresholds  <- res$thresholds
  eta_vec     <- res$eta_scores
  or_scores   <- res$or_scores
  pal         <- res$color_palette

  x_seq <- seq(min(eta_vec) - x_pad, max(eta_vec) + x_pad, length.out = n_pts)

  group_means <- tapply(or_scores$eta_score, or_scores$dose, mean)

  dens_df <- do.call(rbind, lapply(dose_levels, function(grp) {
    data.frame(
      x    = x_seq,
      y    = stats::dlogis(x_seq, location = group_means[grp], scale = 1),
      dose = factor(grp, levels = dose_levels)
    )
  }))

  ggplot2::ggplot() +
    ggplot2::geom_line(data = dens_df,
                       ggplot2::aes(x = x, y = y, color = dose),
                       linewidth = 0.9) +
    ggplot2::geom_vline(xintercept = thresholds,
                        linetype = "dashed", color = "grey40", linewidth = 0.6) +
    ggplot2::geom_rug(data  = or_scores,
                      ggplot2::aes(x = eta_score, color = dose),
                      sides = "b", alpha = 0.6, linewidth = 0.35,
                      length = ggplot2::unit(0.1, "npc")) +
    ggplot2::scale_color_manual(values = pal,
                                labels = dose_labels,
                                name   = "Dose") +
    ggplot2::scale_y_continuous(expand = ggplot2::expansion(mult = c(0.13, 0.05))) +
    ggplot2::labs(x = NULL,
                  y = "Density") +
    ggplot2::theme_classic(base_size = 12) +
    ggplot2::theme(
      legend.position = "right",
      axis.title      = ggplot2::element_text(size = 12, face = "bold"),
      axis.text       = ggplot2::element_text(color = "black")
    )
}


# =============================================================================
# 10. LaTeX Table Export
#     Used by: create_summary_table.R, OW_strain_delta_figs.R
#
# Turns a finished summary/statistics data frame into a booktabs table written
# to a .txt file, ready to paste into the manuscript. The generated preamble
# requires \usepackage{booktabs} and \usepackage[table]{xcolor}; passing
# resizebox = TRUE additionally requires \usepackage{graphicx}.
# =============================================================================

#' Escape LaTeX Special Characters
#'
#' Escapes the characters LaTeX treats as markup so data values can be dropped
#' into a table cell verbatim. Needed mainly for feature names such as
#' \code{bin_sum_30_freezing_time_secs}, where every underscore would otherwise
#' start a subscript and abort the build.
#'
#' @param x Character vector.
#'
#' @return Character vector of the same length, safe to emit inside a cell.
#'
#' @export
escape_latex <- function(x) {
  # Park backslashes on a placeholder first, otherwise the braces that
  # \textbackslash{} introduces get escaped again by the next substitution.
  x <- gsub("\\", "@BACKSLASH@", x, fixed = TRUE)
  x <- gsub("([&%$#_{}])", "\\\\\\1", x)
  x <- gsub("~", "\\textasciitilde{}", x, fixed = TRUE)
  x <- gsub("^", "\\textasciicircum{}", x, fixed = TRUE)
  gsub("@BACKSLASH@", "\\textbackslash{}", x, fixed = TRUE)
}

#' Format p-values in Compact Scientific Notation
#'
#' Fixed mantissa precision with an unpadded exponent — \code{3.4e-13} rather
#' than R's default \code{3.4e-13} / \code{4.1e-03} inconsistency. Exponents of
#' zero collapse to the mantissa alone.
#'
#' @param x Numeric vector.
#' @param digits Integer. Digits after the decimal point in the mantissa.
#'   Default 1.
#'
#' @return Character vector; \code{NA} in, \code{NA} out.
#'
#' @export
latex_sci <- function(x, digits = 1) {
  res <- rep(NA_character_, length(x))
  ok  <- !is.na(x)
  if (any(ok)) {
    out  <- sprintf(paste0("%.", digits, "e"), x[ok])
    mant <- sub("e[+-][0-9]+$", "", out)
    expo <- as.integer(sub("^.*e", "", out))
    res[ok] <- ifelse(expo == 0, mant, paste0(mant, "e", expo))
  }
  res
}

#' Format Numbers at Fixed Decimal Precision
#'
#' Rounds to \code{digits} decimals and, by default, drops trailing zeros in
#' the decimal part: 91.0 prints as "91", 0.70 as "0.7", 75.83 as "75.8".
#' Only zeros after a decimal point are removed, so integer-valued columns
#' formatted with \code{digits = 0} are left alone (10 stays "10", not "1").
#'
#' @param x Numeric vector.
#' @param digits Integer. Decimal places to keep. Default 1.
#' @param trim_zeros Logical. Drop trailing zeros after the decimal point.
#'   Set FALSE to keep every column at the same decimal width. Default TRUE.
#'
#' @return Character vector; \code{NA} in, \code{NA} out.
#'
#' @export
latex_round <- function(x, digits = 1, trim_zeros = TRUE) {
  res <- rep(NA_character_, length(x))
  ok  <- !is.na(x)
  if (any(ok)) {
    out <- formatC(round(x[ok], digits), format = "f", digits = digits)
    if (trim_zeros) {
      out <- sub("(\\.[0-9]*?)0+$", "\\1", out)  # 0.70 -> 0.7, 91.0 -> "91."
      out <- sub("\\.$", "", out)                # 91. -> 91
    }
    res[ok] <- out
  }
  res
}

#' Render a Data Frame as a Standalone LaTeX Table
#'
#' Column count, order and content are taken from \code{df}, so the same call
#' handles the sex-collapsed and sex-split sample-size tables as well as the
#' phenotype statistics table. To drop columns, \code{dplyr::select()} them out
#' before calling.
#'
#' @param df Data frame to render.
#' @param caption,label Strings inserted into \code{\\caption{}} and
#'   \code{\\label{}} verbatim (so LaTeX markup is allowed).
#' @param header_labels Named character vector mapping column name to header
#'   text. Values are treated as literal LaTeX, which is how a header such as
#'   \code{"$\\chi^2$"} survives unescaped. Columns absent from the map fall
#'   back to their name with underscores turned into spaces.
#' @param col_format Named list mapping column name to a function applied to
#'   that column. Output is inserted verbatim — pre-escape it if the values can
#'   contain LaTeX specials. Unformatted numeric columns print as integers;
#'   unformatted text columns are escaped.
#' @param row_labels Named character vector mapping first-column values to
#'   replacement labels (literal LaTeX). Matching rows are treated as a
#'   trailing summary block and gain a second \code{\\midrule} above them.
#' @param resizebox Logical. Wrap the tabular in
#'   \code{\\resizebox{\\textwidth}{!}{...}} so wide tables shrink to the text
#'   block. Default FALSE.
#' @param align Column specification string, e.g. \code{"lcccc"}. Default NULL
#'   centres every column.
#' @param na_text String substituted for \code{NA} cells. Default "NA".
#'
#' @return Character vector of LaTeX lines.
#'
#' @export
df_to_latex <- function(df,
                        caption,
                        label,
                        header_labels = NULL,
                        col_format    = NULL,
                        row_labels    = NULL,
                        resizebox     = FALSE,
                        align         = NULL,
                        na_text       = "NA") {
  df  <- as.data.frame(df)
  nms <- names(df)

  header <- if (is.null(header_labels)) {
    rep(NA_character_, length(nms))
  } else {
    unname(header_labels[nms])
  }
  unmapped <- is.na(header)
  header[unmapped] <- escape_latex(gsub("_", " ", nms[unmapped]))

  cells <- lapply(nms, function(nm) {
    col <- df[[nm]]
    out <- if (!is.null(col_format[[nm]])) {
      as.character(col_format[[nm]](col))
    } else if (is.numeric(col)) {
      formatC(col, format = "d")
    } else {
      escape_latex(as.character(col))
    }
    out[is.na(out) | is.na(col)] <- na_text
    out
  })
  mat <- do.call(cbind, cells)

  extra_rule <- NA_integer_
  if (!is.null(row_labels)) {
    keys <- as.character(df[[1]])
    hit  <- keys %in% names(row_labels)
    mat[hit, 1] <- unname(row_labels[keys[hit]])
    if (any(hit)) extra_rule <- min(which(hit))
  }

  body <- paste(apply(mat, 1, paste, collapse = " & "), "\\\\")
  if (!is.na(extra_rule) && extra_rule > 1L) {
    body <- append(body, "\\midrule", after = extra_rule - 1L)
  }

  tabular <- c(
    paste0("\\begin{tabular}{",
           if (is.null(align)) strrep("c", ncol(df)) else align, "}"),
    "\\toprule",
    paste(paste(header, collapse = " & "), "\\\\"),
    "\\midrule",
    body,
    "\\bottomrule",
    if (resizebox) "\\end{tabular}%" else "\\end{tabular}"
  )
  if (resizebox) {
    tabular <- c("\\resizebox{\\textwidth}{!}{%", tabular, "}")
  }

  c(
    "\\begin{table}[htbp]",
    "\\centering",
    "\\rowcolors{2}{gray!15}{white}",
    tabular,
    paste0("\\caption{", caption, "}"),
    paste0("\\label{", label, "}"),
    "\\end{table}"
  )
}

#' Write a LaTeX Table to a Text File
#'
#' Thin wrapper around \code{df_to_latex()} that creates the output directory
#' if needed and writes the lines to \code{file}.
#'
#' @param df Data frame to render.
#' @param file Output path (a .txt to paste from).
#' @param ... Passed through to \code{df_to_latex()}.
#'
#' @return The LaTeX lines, invisibly.
#'
#' @export
write_latex_table <- function(df, file, ...) {
  lines <- df_to_latex(df, ...)
  dir.create(dirname(file), recursive = TRUE, showWarnings = FALSE)
  writeLines(lines, file)
  invisible(lines)
}
