#----Main theme function for sPCA/LDA plots----
#' Main theme function for LDA plots
#'
#' Helper function for creating appropriate theme for LDA plots
#'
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

#----Main theme function for LDA plots----
#' Main theme function for LDA plots
#'
#' Helper function for creating appropriate theme for LDA plots
#'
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


#----Function to fix panel heights when exporting pdfs----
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
#' @details
#' The function proceeds in four steps:
#' \enumerate{
#'   \item Converts the plot to a gtable via `ggplot2::ggplotGrob()`.
#'   \item Locates the panel cell in `g$layout` and sets its width and height
#'     to the requested dimensions.
#'   \item Sums all gtable widths and heights to compute the total page size
#'     needed to accommodate both the fixed panel and surrounding elements
#'     (axis labels, titles, margins, legends).
#'   \item Opens a `grDevices::pdf()` device at the computed size with a
#'     transparent background, draws the grob, and closes the device.
#' }
#'
#' Only the first panel found in `g$layout` is resized. This function is
#' intended for single-panel plots; for faceted plots with multiple panels,
#' a different approach is needed.
#'
#' @examples
#' \dontrun{
#' p <- ggplot2::ggplot(mtcars, ggplot2::aes(mpg, hp)) +
#'   ggplot2::geom_point()
#' print_fixed_panel_size(p, "my_figure.pdf", width = 4, height = 3)
#' }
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


#----make_na_summary----
#' Summarize Missing Data by Treatment (and Optionally by Strain)
#'
#' Generates a tidy summary of NA counts, non-NA counts, and percent missingness
#' for behavioral variables (from `distance_traveled` through `median_rearpaw`)
#' grouped by treatment (`tx`) and optionally by `strain`.
#'
#' @param df A data frame containing at minimum the columns `tx`, `distance_traveled`
#'   through `median_rearpaw`, and (if `by_strain = TRUE`) `strain`.
#' @param by_strain Logical. If `TRUE`, results are grouped by both `strain` and `tx`.
#'   If `FALSE` (default), results are grouped by `tx` only.
#'
#' @return A tibble in long format with the following columns:
#'   \describe{
#'     \item{strain}{(Only present when `by_strain = TRUE`) Mouse strain identifier.}
#'     \item{tx}{Treatment group.}
#'     \item{n}{Total number of observations in the group.}
#'     \item{variable}{Name of the behavioral variable being summarized.}
#'     \item{n_na}{Number of NA values for that variable within the group.}
#'     \item{n_not_na}{Number of non-NA values for that variable within the group.}
#'     \item{pct_na}{Percentage of values that are NA, rounded to one decimal place.}
#'   }
#'
#' @details
#' This function is intended for quality-checking behavioral data prior to analysis.
#' It operates on the contiguous block of columns from `distance_traveled` to
#' `median_rearpaw` using tidyselect range syntax, so column order in `df` matters.
#'
#' @examples
#' # Summarize missingness by treatment only
#' make_na_summary(my_data)
#'
#' # Summarize missingness by strain and treatment
#' make_na_summary(my_data, by_strain = TRUE)
#'
#' @importFrom dplyr group_by summarise across n
#' @importFrom tidyr pivot_longer
#'@export
make_na_summary <- function(df, by_strain = FALSE){
  
  if(by_strain){
    na_summary <- df |>
      dplyr::group_by(strain, tx) |>
      dplyr::summarise(
        n = dplyr::n(),
        dplyr::across(distance_traveled:median_rearpaw, list(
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
        dplyr::across(distance_traveled:median_rearpaw, list(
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



#----filter_na_summary----
#' Filter and Rank Variables with High Missingness
#'
#' Identifies behavioral variables that exceed a missingness threshold and fall
#' below a minimum number of non-missing observations, then ranks them by how
#' many groups are affected. Intended to be used on the output of
#' `make_na_summary()` to flag variables that may need to be excluded from
#' downstream analyses.
#'
#' @param df A tibble produced by `make_na_summary()`, containing at minimum the
#'   columns `pct_na`, `n_not_na`, and `feature`.
#' @param perc_missing Numeric. Minimum percent missingness threshold to flag a
#'   variable. Default is `50`.
#' @param min_n_not_na Integer. Maximum number of non-NA observations allowed
#'   for a variable to be flagged. Default is `3`.
#'
#' @return A tibble with two columns:
#'   \describe{
#'     \item{feature}{Name of the behavioral variable meeting both filter criteria.}
#'     \item{n}{Number of treatment (or strain x treatment) groups in which the
#'       variable met the missingness criteria, sorted in descending order.}
#'   }
#'
#' @details
#' Both filter conditions must be met simultaneously for a variable to be
#' flagged (i.e., `pct_na >= perc_missing` AND `n_not_na <= min_n_not_na`).
#' Variables appearing in more groups (higher `n`) are likely stronger
#' candidates for exclusion.
#'
#' Note: This function groups by `feature`, which assumes the `variable` column
#' from `make_na_summary()` has been renamed to `feature` prior to use. Ensure
#' column names are consistent between the two functions.
#'
#' @examples
#' # Flag variables with >=50% missing and <=3 non-NA obs (defaults)
#' na_sum <- make_na_summary(my_data, by_strain = TRUE)
#' filter_na_summary(na_sum)
#'
#' # Use stricter thresholds
#' filter_na_summary(na_sum, perc_missing = 30, min_n_not_na = 5)
#'
#' @importFrom dplyr filter group_by summarize arrange desc n
#'@export
filter_na_summary <- function(df, perc_missing = 50, min_n_not_na = 3){
  df |>
    dplyr::filter(
      pct_na >= perc_missing,
      n_not_na <= min_n_not_na
    ) |>
    dplyr::group_by(feature) |>
    dplyr::summarize(
      n = dplyr::n()
    ) |>
    dplyr::arrange(dplyr::desc(n))
}


#----Median imputation, no completion of missing baseline values----
#' Median Imputation by Strain and Treatment
#'
#' Performs median imputation on numeric variables within each strain-treatment
#' combination group. Missing values are replaced with the median of observed
#' values for that specific strain x treatment group.
#'
#' @param df A data frame containing strain, tx, and numeric variables with
#'   potential missing values
#'
#' @return A data frame with the same structure as the input, where missing
#'   values in numeric columns have been replaced with group-specific medians
#'   (grouped by strain and tx)
#'
#' @details
#' \itemize{
#'   \item Grouping: Data is grouped by both strain AND tx simultaneously
#'   \item Scope: Only numeric columns are imputed
#'   \item Method: Missing values (NA) are replaced with the median of
#'     non-missing values within the same strain-treatment group
#'   \item Baseline handling: Missing baseline values are NOT completed/carried
#'     forward; they remain as imputed values based on group medians
#'   \item Edge cases: If all values within a strain x treatment group are
#'     missing for a given variable, those values will remain NA
#' }
#'
#' @examples
#' \dontrun{
#' # Example input data
#' locomotor_data <- data.frame(
#'   strain = c("C57BL/6J", "C57BL/6J", "DBA/2J", "DBA/2J"),
#'   tx = c("vehicle", "drug", "vehicle", "drug"),
#'   distance_0h = c(100, NA, 120, 110),
#'   distance_24h = c(NA, 95, 115, NA)
#' )
#'
#' # Apply median imputation
#' imputed_data <- median_imputation_by_strain_and_tx(locomotor_data)
#' }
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


#----Median imputation, completion of missing values----
#' Complete Missing Timepoints and Impute by Group
#'
#' Ensures every subject has a row for every timepoint by inserting `NA` rows
#' where timepoints are absent, then imputes remaining missing values with
#' group-level medians. Useful when subjects are expected to have data at every
#' timepoint but some rows are missing entirely (e.g., a recording was dropped),
#' as opposed to individual `NA` cells within an otherwise present row.
#'
#' @param df A data frame in long or semi-wide format containing at minimum the
#'   columns named by `id_col`, `time_col`, all entries in `group_cols`, and
#'   all entries in `value_cols`.
#' @param id_col Character. Column name uniquely identifying each subject
#'   (e.g., `"mouse_id"`, `"network_filename"`).
#' @param time_col Character. Column name for the timepoint variable (e.g.,
#'   `"hour"`, `"session"`). All unique values of this column define the
#'   complete set of timepoints that every subject should have.
#' @param group_cols Character vector. Column names defining the grouping
#'   structure for median imputation (e.g., `c("strain", "tx")`). Medians are
#'   computed within each unique combination of these columns. May or may not
#'   include `time_col`; if `time_col` is present it is excluded when
#'   constructing the subject-level skeleton but retained for grouping during
#'   imputation.
#' @param value_cols Character vector or integer vector. Column names (or
#'   integer positional indices) of the numeric variables to impute. If integer
#'   indices are provided, they are converted to column names internally via
#'   `names(df)`.
#'
#' @return A data frame with:
#'   \itemize{
#'     \item One row per subject per timepoint (fully crossed).
#'     \item `NA` values in `value_cols` replaced with the median of non-missing
#'       values within the corresponding `group_cols` combination.
#'     \item Subject-level metadata columns (all `group_cols` except
#'       `time_col`) carried through from the original data.
#'   }
#'
#' @details
#' The function proceeds in three steps:
#' \enumerate{
#'   \item **Skeleton creation**: Builds a complete subject x timepoint grid by
#'     extracting each subject's constant metadata (all `group_cols` except
#'     `time_col`) via `dplyr::distinct()`, then crossing with every unique
#'     value of `time_col` via `tidyr::crossing()`.
#'   \item **Data join**: Left-joins the original `value_cols` (plus `id_col`
#'     and `time_col`) back onto the skeleton, introducing `NA` for any
#'     subject-timepoint combinations absent in the input.
#'   \item **Imputation**: Groups by all `group_cols` and replaces `NA` values
#'     in `value_cols` with within-group medians.
#' }
#'
#' If all values within a group are `NA` for a given variable, those values
#' remain `NA` after imputation (the median of an all-`NA` vector with
#' `na.rm = TRUE` returns `NA`).
#'
#' @seealso [median_imputation_by_strain_and_tx()] for a simpler version that
#'   imputes without first completing missing timepoints.
#'
#' @examples
#' \dontrun{
#' df_imputed <- complete_and_impute(
#'   df         = my_long_data,
#'   id_col     = "mouse_id",
#'   time_col   = "hour",
#'   group_cols = c("strain", "tx"),
#'   value_cols = c("distance_traveled", "rearing_count", "grooming_pct")
#' )
#'
#' # Using integer column indices for value_cols
#' df_imputed <- complete_and_impute(
#'   df         = my_long_data,
#'   id_col     = "mouse_id",
#'   time_col   = "hour",
#'   group_cols = c("strain", "tx"),
#'   value_cols = 6:50
#' )
#' }
#'
#' @importFrom dplyr select distinct left_join group_by mutate across all_of
#'   ungroup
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
  
  # Create complete skeleton: every mouse × every timepoint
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

#----Sparse PCA and LDA Analysis by Group----
#' Sparse PCA and sPLS-DA Analysis by Group
#'
#' Performs two complementary dimensionality reduction analyses on behavioral
#' feature data:
#'
#' 1. **Sparse PCA (sPCA)**: Reduces high-dimensional features into sparse
#'    principal components for visualization and variance explanation.
#' 2. **sPLS-DA on raw features**: Supervised classification of groups
#'    directly from z-scored behavioral features.
#'
#' @param df A data frame where:
#'   - Columns 1 to (`first_pheno_col` - 1) contain metadata (must include
#'     the columns named by `obs_id_col` and `contrast_col`, plus any columns
#'     referenced by the `*_color_var` and `*_shape_var` arguments).
#'   - Columns `first_pheno_col` to `ncol(df)` contain numeric behavioral features.
#' @param obs_id_col Character string naming the column that uniquely identifies
#'   each observation (e.g., `"network_filename"`, `"mouse_id"`).
#' @param contrast_col Character string naming the column that defines the
#'   grouping variable for supervised discrimination in the sPLS-DA
#'   (e.g., `"tx"`).
#' @param other_metadata Character vector of additional metadata column names to
#'   carry through to score data frames, or NULL.
#' @param spca_ncomp Integer or NULL. Number of sparse principal components to
#'   extract. When NULL (the default), a preliminary standard PCA is run and
#'   the number of components is chosen as the fewest that cumulatively explain
#'   at least `var_threshold` of total variance, clamped to the maximum
#'   allowable value `min(n_samples, n_features) - 1`.
#' @param var_threshold Numeric between 0 and 1. Cumulative variance threshold
#'   used to auto-select `spca_ncomp` when it is NULL. Default is 0.90 (90%).
#'   Ignored when `spca_ncomp` is explicitly provided. Note: this threshold is
#'   applied to standard PCA variance to choose the number of components; the
#'   actual cumulative variance from the sparse PCA (reported in the output as
#'   `spca_cumulative_var`) will typically be lower due to the L1 penalty.
#' @param spca_max_iter Integer. Maximum number of iterations for the SGCCA
#'   algorithm used by `mixOmics::spca()`. Increase if you see convergence
#'   warnings, especially with many components. Default is 1000.
#' @param splsda_ncomp Integer. Number of components to extract in the
#'   sPLS-DA model via `mixOmics::splsda()`. For a K-group contrast, at most
#'   K - 1 components carry discriminant information. Default is 2. Set
#'   explicitly when you need more components (e.g., `3` for a 4-group
#'   contrast) or when you need to match the `ncomp` expected by a downstream
#'   `loocv_multiclass()` call.
#' @param first_pheno_col Integer. Column index where phenotype features begin.
#'   Default is 6.
#' @param spca_color_var Character string naming a metadata column to map to
#'   point color in the sPCA scatter plot, or NULL to omit color mapping.
#'   Automatically detected as continuous (numeric) or discrete (factor/character)
#'   from the column type in `df`.
#' @param spca_shape_var Character string naming a metadata column to map to
#'   point shape in the sPCA scatter plot, or NULL to omit shape mapping.
#' @param spca_color_palette For discrete color variables: a named vector of
#'   colors (passed to `scale_color_manual`). For continuous color variables:
#'   a vector of 2+ colors defining a gradient (passed to
#'   `scale_color_gradientn`), or a named list with elements `low` and `high`
#'   (passed to `scale_color_gradient`). NULL uses ggplot2 defaults in either
#'   case. Ignored when `spca_color_var` is NULL.
#' @param spca_shape_values Named vector of shape codes for `spca_shape_var`
#'   levels (passed to `scale_shape_manual`), or NULL to use default ggplot2
#'   shapes. Ignored when `spca_shape_var` is NULL.
#' @param sPLSDA_color_var Character string naming a metadata column to map to
#'   point color in the sPLS-DA scatter plot, or NULL to omit color mapping.
#'   Automatically detected as continuous or discrete from the column type in
#'   `df`.
#' @param sPLSDA_shape_var Character string naming a metadata column to map to
#'   point shape in the sPLS-DA scatter plot, or NULL to omit shape mapping.
#' @param sPLSDA_color_palette Same format as `spca_color_palette`, applied to
#'   the sPLS-DA scatter plot. Ignored when `sPLSDA_color_var` is NULL.
#' @param sPLSDA_shape_values Named vector of shape codes for `sPLSDA_shape_var`
#'   levels (passed to `scale_shape_manual`), or NULL to use default ggplot2
#'   shapes. Ignored when `sPLSDA_shape_var` is NULL.
#' @param include_legend Logical. Whether to include legends on all scatter
#'   plots. Default is FALSE.
#'
#' @return A named list containing:
#'
#'   **Sparse PCA outputs:**
#'   \describe{
#'     \item{spca_ncomp}{Integer – Number of sparse PCs used (auto-determined
#'       or user-supplied, possibly clamped).}
#'     \item{spca_cumulative_var}{Numeric – Cumulative proportion of variance
#'       explained by the sparse PCA at the chosen number of components.}
#'     \item{fig_spca_explained_var}{ggplot – Variance explained per sparse PC.}
#'     \item{df_spca_feature_loadings}{Matrix – Full sparse PCA loading matrix.}
#'     \item{df_spca_scores}{Data frame – Per-mouse sparse PC scores with metadata.}
#'     \item{fig_spca_scatter}{ggplot – PC1 vs PC2 scatter.}
#'     \item{model_sPCA}{mixOmics spca model object.}
#'   }
#'
#'   **sPLS-DA outputs:**
#'   \describe{
#'     \item{fig_splsda_scatter}{ggplot – LD1 vs LD2 scatter.}
#'     \item{df_splsda_scores}{Data frame – Per-mouse LD scores with metadata.}
#'     \item{fig_splsda_ld1_loadings}{ggplot – Feature loadings on LD1 (filtered).}
#'     \item{df_splsda_loadings}{Matrix – Full sPLS-DA loading matrix.}
#'     \item{model_sPLSDA}{mixOmics splsda model object (fitted with
#'       `splsda_ncomp` components).}
#'   }
#'
#' @details
#' Requires: dplyr, tidyr, tibble, stringr, ggplot2, rlang, mixOmics, latex2exp.
#' Expects helper functions `theme_sPCA()`, `theme_sPLSDA()` in the calling
#' environment.
#'
#' @examples
#' \dontrun{
#' # Auto ncomp for both sPCA and sPLS-DA (K-1 for sPLS-DA)
#' results <- sPCA_sPLSDA_by_group(
#'   my_data,
#'   obs_id_col = "network_filename", contrast_col = "tx",
#'   spca_color_var = "strain", spca_shape_var = "tx",
#'   spca_color_palette = my_strain_colors,
#'   sPLSDA_color_var = "tx", sPLSDA_color_palette = withdrawal_colors
#' )
#'
#' # Explicitly set sPLS-DA to 3 components for a 4-group contrast
#' results <- sPCA_sPLSDA_by_group(
#'   my_data,
#'   obs_id_col = "mouse_id", contrast_col = "dose_group",
#'   splsda_ncomp = 3,
#'   sPLSDA_color_var = "dose_group"
#' )
#'
#' # Then pass the model to loocv_multiclass with matching ncomp
#' loocv_multiclass(results$model_sPLSDA, reference_group = "Naive", ncomp = 3)
#' }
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
  #
  # For continuous variables:
  #   - palette = NULL               -> ggplot2 default (scale_color_continuous)
  #   - palette = list(low, high)    -> scale_color_gradient(low, high)
  #   - palette = c("a", "b", "c")  -> scale_color_gradientn(colors)
  #
  # For discrete variables:
  #   - palette = NULL               -> ggplot2 default discrete scale
  #   - palette = named vector       -> scale_color_manual(values)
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
  #
  # When color_var / shape_var are NULL the corresponding aesthetic is omitted
  # entirely. When a palette / shape vector is NULL but the variable IS mapped,
  # ggplot2 defaults are used. Color scale type (continuous vs discrete) is
  # determined by the column class in plot_df.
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
  
  # Assemble the set of metadata columns to retain in score data frames:
  # always obs_id_col + contrast_col, plus any non-NULL aesthetic mapping columns.
  # c() silently drops NULLs, and unique() prevents duplicates when the same
  # column is used for both color and contrast, etc.
  metadata_cols <- unique(c(
    obs_id_col, contrast_col,
    spca_color_var, spca_shape_var,
    sPLSDA_color_var,  sPLSDA_shape_var,
    other_metadata
  ))
  
  # Identify which metadata columns are continuous (numeric) in the original df
  # so they are NOT coerced to factor when appended to score data frames.
  # obs_id_col is also excluded from factor coercion.
  continuous_meta <- metadata_cols[sapply(metadata_cols, function(col) is.numeric(df[[col]]))]
  cols_to_not_coerce <- unique(c(obs_id_col, continuous_meta))
  
  # ---------------------------------------------------------------------------
  # Determine number of sparse PCs
  # ---------------------------------------------------------------------------
  max_ncomp <- min(nrow(zscored_features), ncol(zscored_features)) - 1
  
  if (is.null(spca_ncomp)) {
    # Run a quick standard PCA to find how many components reach var_threshold.
    # This is only used for component *selection* — the actual cumulative
    # variance reported in the output comes from the sparse PCA itself.
    pre_pca             <- prcomp(zscored_features, center = FALSE, scale. = FALSE)
    pre_pca_cumvar      <- cumsum(pre_pca$sdev^2) / sum(pre_pca$sdev^2)
    spca_ncomp          <- which(pre_pca_cumvar >= var_threshold)[1]
    
    # Guard against edge cases (threshold never reached, exceeds max)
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
  
  # Cumulative variance explained by the *sparse* PCA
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
  # 2. sPLS-DA on z-scored features (direct supervised discrimination)
  # ---------------------------------------------------------------------------
  splsda_model <- mixOmics::splsda(zscored_features, treatment_labels,
                                   ncomp = splsda_ncomp)
  
  splsda_scores <- (splsda_model$X %*% splsda_model$loadings[[1]]) |>
    dplyr::bind_cols(df |> dplyr::select(dplyr::all_of(metadata_cols))) |>
    dplyr::mutate(dplyr::across(dplyr::all_of(setdiff(metadata_cols, cols_to_not_coerce)),
                                as.factor))
  
  # sPLS-DA scatter plot: comp1 vs comp2 when ncomp >= 2,
  # jitter strip plot on comp1 alone when ncomp == 1
  if (splsda_ncomp >= 2) {
    fig_splsda_scatter <- build_scatter(
      plot_df       = splsda_scores,
      x_col         = "comp1",
      y_col         = "comp2",
      x_lab         = latex2exp::TeX("$\\textbf{LD}_{\\textbf{1}}$"),
      y_lab         = latex2exp::TeX("$\\textbf{LD}_{\\textbf{2}}$"),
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
    splsda_ncomp           = splsda_ncomp,
    fig_splsda_scatter     = fig_splsda_scatter,
    df_splsda_scores       = splsda_scores,
    fig_splsda_ld1_loadings = fig_splsda_ld1_loadings,
    df_splsda_loadings     = splsda_model$loadings[[1]],
    model_sPLSDA          = splsda_model
  )
  
  return(output_list)
}

#----LOOCV, making confusion matrices----
#' Leave-One-Out Cross-Validation and Confusion Matrix for sPLS-DA
#'
#' Runs LOO cross-validation on a fitted `mixOmics::splsda` model using
#' centroid distance classification on component 1, computes a confusion
#' matrix, and returns classification performance metrics alongside a
#' publication-ready confusion matrix heatmap.
#'
#' @param model A fitted `mixOmics::splsda` model object.
#' @param reference_group Character string specifying the level of `model$Y`
#'   that should be treated as the **positive class** when computing true
#'   positives, recall, and specificity. Must match one of the levels in
#'   `model$Y`. Default is `"Naive"`.
#' @param beta Numeric. The beta parameter for the F-beta score, controlling
#'   the trade-off between precision and recall. `beta = 1`
#'   (default) gives the standard F1 score (equal weight). `beta < 1` weights
#'   precision more heavily; `beta > 1` weights recall more heavily. For
#'   example, `beta = 2` penalizes false negatives twice as much as false
#'   positives, which may be appropriate when missing a true positive is more
#'   costly than a false alarm.
#'
#' @return A named list with two elements:
#'   \describe{
#'     \item{performance_summary}{Data frame with columns: `accuracy`,
#'       `recall` (TP rate for `reference_group`), `specificity` (TN rate
#'       for the non-reference group), `precision` (positive predictive value),
#'       `f_beta` (F-beta score at the specified `beta`), and `ber` (balanced
#'       error rate).}
#'     \item{fig_conf_matrix}{ggplot object showing the confusion matrix as a
#'       tile heatmap with counts and percentages.}
#'   }
#'
#' @details
#' Performance metrics are defined relative to `reference_group`:
#' \describe{
#'   \item{True Positive (TP)}{Predicted `reference_group`, actually
#'     `reference_group`.}
#'   \item{True Negative (TN)}{Predicted non-reference, actually
#'     non-reference.}
#'   \item{False Positive (FP)}{Predicted `reference_group`, actually
#'     non-reference.}
#'   \item{False Negative (FN)}{Predicted non-reference, actually
#'     `reference_group`.}
#' }
#'
#' The confusion matrix is constructed from LOO predictions on component 1
#' using centroid distance (`centroids.dist`).
#'
#' The F-beta score is computed as:
#' \deqn{F_\beta = (1 + \beta^2) \cdot \frac{precision \cdot recall}{(\beta^2 \cdot precision) + recall}}
#' where recall is TP / (TP + FN) and precision is TP / (TP + FP).
#'
#' @examples
#' \dontrun{
#' model <- mixOmics::splsda(X, Y)
#'
#' # Naive as positive class (default)
#' results <- loocv(model)
#'
#' # Withdrawal group as positive class
#' results <- loocv(model, reference_group = "10-50_1/day")
#'
#' results$performance_summary
#' results$fig_conf_matrix
#' }
#'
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
  
  # F-beta: when beta = 1 this is the standard F1 score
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

#' Leave-One-Out Cross-Validation and Confusion Matrix for Multi-Class sPLS-DA
#'
#' Runs LOO cross-validation on a fitted `mixOmics::splsda` model using
#' centroid distance classification, computes a confusion matrix, and returns
#' per-class and overall performance metrics alongside a publication-ready
#' confusion matrix heatmap. Designed for contrasts with 3+ groups.
#'
#' @param model A fitted `mixOmics::splsda` model object with outcome levels
#'   stored in `model$Y`.
#' @param reference_group Character string specifying the level of `model$Y`
#'   that should be treated as the **positive class** when computing one-vs-rest
#'   metrics. Must match one of the levels in `model$Y`.
#' @param ncomp Integer. Number of sPLS-DA components to use for classification
#'   in the LOO predictions. Predictions at `ncomp` are cumulative, meaning
#'   they incorporate information from components 1 through `ncomp` jointly.
#'   Must be between 1 and the number of components in the fitted model
#'   (`model$ncomp`). For a K-group contrast, at most K - 1 components carry
#'   discriminant information.
#' @param beta Numeric. The beta parameter for the F-beta score, controlling
#'   the trade-off between precision and recall. `beta = 1` (default) gives the
#'   standard F1 score (equal weight). `beta < 1` weights precision more
#'   heavily; `beta > 1` weights recall more heavily.
#'
#' @return A named list with three elements:
#'   \describe{
#'     \item{performance_summary}{Data frame with one row per class. Columns:
#'       `class`, `recall` (TP rate), `specificity` (TN rate), `precision`
#'       (positive predictive value), `f_beta` (F-beta score at the specified
#'       `beta`). The row corresponding to `reference_group` is the primary
#'       class of interest.}
#'     \item{overall_summary}{Data frame with one row. Columns: `accuracy`
#'       (overall), `macro_recall`, `macro_precision`, `macro_f_beta`,
#'       `ber` (balanced error rate, i.e., 1 - mean per-class recall),
#'       `ncomp` (number of components used).}
#'     \item{fig_conf_matrix}{ggplot object showing the confusion matrix as a
#'       tile heatmap with counts and percentages.}
#'   }
#'
#' @details
#' For each class, one-vs-rest metrics are computed:
#' \describe{
#'   \item{TP}{Predicted as this class, actually this class.}
#'   \item{TN}{Predicted as another class, actually another class.}
#'   \item{FP}{Predicted as this class, actually another class.}
#'   \item{FN}{Predicted as another class, actually this class.}
#' }
#'
#' The `perf()` output stores predictions cumulatively: `"comp1"` uses only
#' component 1, `"comp2"` uses components 1 and 2 jointly, and so on. The
#' `ncomp` argument selects which cumulative prediction to evaluate. For a
#' K-group contrast, K - 1 components carry discriminant information, so
#' setting `ncomp` higher than K - 1 will not improve classification.
#'
#' The F-beta score is computed per class as:
#' \deqn{F_\beta = (1 + \beta^2) \cdot \frac{precision \cdot recall}{(\beta^2 \cdot precision) + recall}}
#'
#' Macro-averaged metrics (in `overall_summary`) are the unweighted mean of
#' per-class values, treating all classes equally regardless of sample size.
#'
#' @examples
#' \dontrun{
#' model <- mixOmics::splsda(X, Y, ncomp = 3)
#'
#' # Use 2 components (appropriate for 3 groups)
#' results <- loocv_multiclass(model, reference_group = "Naive", ncomp = 2)
#'
#' # Use only 1 component to see how much LD1 alone separates the groups
#' results_1comp <- loocv_multiclass(model, reference_group = "Naive", ncomp = 1)
#'
#' results$performance_summary   # per-class metrics
#' results$overall_summary       # macro-averaged metrics + ncomp used
#' results$fig_conf_matrix
#' }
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
