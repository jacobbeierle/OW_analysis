# =============================================================================
# utils.R
# Consolidated utility functions, color palettes, and ggplot2 themes for the
# opioid withdrawal preprint analysis. Sourced at the top of every analysis
# script — do not load individual sections manually.
#
# Scripts that source this file and the sections they rely on:
#   OW_strain_delta_figs.R    — §1 palettes, §2 themes, §3 plot export,
#                               §5 feature selection, §10 LaTeX export,
#                               §11 heritability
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
#  11. Heritability

# =============================================================================
# 0. Setting shared parameters
#    Used by: OW_dose_response.R, OW_imputation_sPCA_LDA.R
# =============================================================================


# NA-filtering QC thresholds. Retune the filter by editing these two values here;
# every call site reads them by name.
#
# A feature is imputed only where it is observed robustly enough for a median to
# mean anything. filter_na_summary() walks a cascade over every strain x tx cell:
#
#   1. more than 25% of the cell missing            -> discard the feature
#   2. else, something missing but < 3 measured     -> discard the feature
#   3. else                                         -> keep it, impute the NAs

na.max.pct.missing  <- 25   # branch 1 bar -> filter_na_summary(perc_missing = )
na.min.observations <- 3    # branch 2 bar -> filter_na_summary(min_n_not_na = )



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
strain_delta_loco.colors <- RColorBrewer::brewer.pal(9, "Greens")[4:9]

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
#    Used by: OW_strain_delta_figs.R  — theme_strain_deltas, theme_heritability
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
      plot.background = ggplot2::element_rect(fill = NA, color = NA),
      plot.title = ggplot2::element_text(face = "bold", size = ggplot2::rel(1.2), hjust = 0.5),
      plot.margin = ggplot2::margin(10, 10, 10, 10)
    )
}

#' ggplot2 Theme for sPCA Scatter Plots
#'
#' Minimal white-panel theme used for sparse PCA score scatter plots. Retains
#' both axes with tick labels at 1.1x base size and bold axis titles at
#' 1.5x base size. Applied after \code{sPCA_by_group()} to override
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
      plot.background = ggplot2::element_rect(fill = NA, color = NA),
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
      plot.background = ggplot2::element_rect(fill = NA, color = NA),
      plot.title = ggplot2::element_text(face = "bold", size = ggplot2::rel(1.2), hjust = 0.5),
      plot.margin = ggplot2::margin(10, 10, 10, 10)
    )
}

#' ggplot2 Theme for Heritability Forest Plots
#'
#' Horizontal point-range plot of H^2 with 95% CIs, one row per phenotype and
#' one colour per estimator. Shares the panel and axis styling of
#' \code{theme_strain_deltas()} and \code{theme_sPCA()}: white panel, black
#' border, no grid, no ticks, black tick labels and bold axis titles. Unlike
#' \code{theme_strain_deltas()}, it keeps the y tick labels horizontal,
#' because they are phenotype names rather than numbers. The legend sits to the
#' right of the panel with one key per line, so the panel keeps the same
#' height as the 1.25 x 2.5 in delta bar panels beside it.
#'
#' Pair it with \code{scale_x_continuous(limits = c(0, 1),
#' expand = expansion(mult = c(0, 0.04)))}. With no left expansion, the left
#' panel border falls exactly at H^2 = 0, which is the lower bound of
#' heritability.
#'
#' @param base_size Numeric. Base font size in points. Default 11.
#' @param base_family Character. Base font family. Default \code{""} (device default).
#'
#' @return A \code{ggplot2} theme object.
#'
#' @seealso \code{\link{theme_strain_deltas}}, \code{\link{theme_sPCA}}
#' @export
theme_heritability <- function(base_size = 11, base_family = "") {
  ggplot2::theme_minimal(base_size = base_size, base_family = base_family) +
    ggplot2::theme(
      # Legend right of the panel, one estimator per line, no box
      legend.position   = "right",
      legend.direction  = "vertical",
      legend.title      = ggplot2::element_blank(),
      legend.text       = ggplot2::element_text(color = "black", size = ggplot2::rel(1.0)),
      legend.background = ggplot2::element_rect(fill = NA, color = NA),
      legend.margin     = ggplot2::margin(0, 0, 0, 0),
      # Default gap between panel and legend is ~11 pt; 3 pt keeps the legend
      # close to the panel so the figure takes less width.
      legend.box.spacing = ggplot2::unit(3, "pt"),

      # Panel styling - clean and minimal
      panel.grid.major = ggplot2::element_blank(),
      panel.grid.minor = ggplot2::element_blank(),
      panel.background = ggplot2::element_rect(fill = "white", color = NA),
      panel.border = ggplot2::element_rect(fill = NA, color = "black", linewidth = 0.5),

      # Axis styling - no ticks; horizontal phenotype labels on y
      axis.line = ggplot2::element_blank(),
      axis.ticks = ggplot2::element_blank(),
      axis.text = ggplot2::element_text(color = "black", size = ggplot2::rel(1.1)),
      axis.title = ggplot2::element_text(color = "black", size = ggplot2::rel(1.3), face = "bold"),

      # Plot styling
      plot.background = ggplot2::element_rect(fill = NA, color = NA),
      plot.title = ggplot2::element_text(face = "bold", size = ggplot2::rel(1.2), hjust = 0.5),
      plot.margin = ggplot2::margin(10, 10, 10, 10)
    )
}


# Transparent page and legend box. Append to any theme that is not built on
# theme_strain_deltas/sPCA/sPLSDA (e.g. theme_classic, whose plot.background is
# white) so the exported PDF is transparent while the panel stays as the base
# theme draws it.
theme_transparent_bg <- function() {
  ggplot2::theme(
    plot.background   = ggplot2::element_rect(fill = NA, color = NA),
    legend.background = ggplot2::element_rect(fill = NA, color = NA)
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


# Two-dimensional generalisation of print_fixed_panel_size_multi(): lays single-
# panel ggplots out in an `ncol`-wide grid. Same reason for bypassing patchwork
# -- sizing reliability.
#
# `panel_width` is a single scalar shared by every panel, deliberately. Width
# cannot vary across the grid the way height can: gtable_rbind() reconciles
# COLUMN widths across every row it stacks (a column has one shared width for
# the whole table), so a column that ever holds a wider panel stretches that
# same column in every other row too -- there is no way to keep a 3.5in panel
# 3.5in wide if it shares a column position with a 5in panel in another row.
# Row HEIGHT has no such cross-row coupling: gtable_rbind() stacks each row's
# own height as-is, so `panel_height` may be a vector, one value per plot.
#
# Because of that asymmetry, plots sharing a ROW still get one shared height
# (gtable_cbind() reconciles row heights the same way rbind reconciles column
# widths), so a short-height panel only stays short if every other panel in
# its row is equally short. `panel_height` is therefore padded to a full row
# per contiguous run of equal height, not just once at the very end -- the
# caller is responsible for sorting `plots` so same-height panels are
# contiguous; a run boundary starts a fresh row.
#
# size = "max", not "first", for both cbind and rbind: a grid mixes panels
# with different axis furniture (class-name break labels on a 1-D panel vs
# numeric break labels on a 2-D one), and "first" would clip whichever is
# wider/taller than the reference panel.
#
# The stopifnot() is the point of failure that print_fixed_panel_size() lacks:
# there, a multi-panel input silently matches no "panel" layout row and the size
# assignments become no-ops, writing an unsized PDF with no warning.
print_fixed_panel_size_grid <- function(plots, filename,
                                        panel_width, panel_height, ncol = 4) {
  stopifnot(length(plots) > 0, ncol >= 1)
  panel_height <- rep_len(panel_height, length(plots))

  grobs <- lapply(seq_along(plots), function(i) {
    g <- ggplot2::ggplotGrob(plots[[i]])
    panel_idx <- g$layout[g$layout$name == "panel", ]
    stopifnot(nrow(panel_idx) == 1L)
    g$widths[panel_idx$l]  <- grid::unit(panel_width,     "in")
    g$heights[panel_idx$t] <- grid::unit(panel_height[i], "in")
    g
  })

  run_id <- cumsum(c(TRUE, diff(panel_height) != 0))
  grobs  <- unlist(lapply(split(grobs, run_id), function(run) {
    pad <- (ncol - length(run) %% ncol) %% ncol
    if (pad > 0) {
      blank <- gtable::gtable(widths = run[[1]]$widths, heights = run[[1]]$heights)
      run <- c(run, rep(list(blank), pad))
    }
    run
  }), recursive = FALSE)

  n_slots  <- length(grobs)
  row_ids  <- rep(seq_len(n_slots / ncol), each = ncol)
  row_gtbl <- lapply(split(grobs, row_ids), function(r)
    Reduce(function(a, b) cbind(a, b, size = "max"), r))
  combined <- Reduce(function(a, b) rbind(a, b, size = "max"), row_gtbl)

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
#
#    tune_spca_model() — EXPENSIVE. Searches keepX per component up to K_max
#                        and records each component's CV reproducibility (§6a)
#    sPCA_by_group()   — unsupervised. Reads that table, cuts it, fits, plots
#    sPLSDA_by_group() — supervised.   mixOmics::splsda + scores / scatter / LD1
#
#    The two models are independent: each z-scores the same feature block via
#    prep_model_matrix(), and neither reads the other's output. Call whichever
#    one an analysis needs, or both.
#
#    The sPCA half is additionally split in two: tuning is persisted to CSV by
#    write_spca_tuning() and read back by read_spca_tuning() / spca_spec(), so
#    fitting and figure work never re-tune. The sPLS-DA half still tunes inline.
#
#    The component count is decided by a per-model SIGNIFICANCE TEST, not a flat
#    threshold: cor_mean is abs(cor(...)), so its value under no reproducibility
#    is E|r|, which depends on test-fold size and runs from 0.14 to 0.61 across
#    these models. Three primitives do the deciding, and everything else --
#    fitting, provenance, every figure -- consumes them and derives nothing:
#      spca_component_tests()   the t-test against each model's chance floor
#      spca_leading_run()       the prefix rule: length of the leading TRUE run
#      .spca_resolve_ncomp()    the min_ncomp floor and the untuned short-circuit
#      spca_null_cor()          E|r| under no signal, from exact fold sizes
#
#    Diagnostics read the same persisted table and refit nothing:
#      spca_reproducibility_table()   per (model, component), tests + fitted flag
#      spca_reproducibility_summary() one row per model; in memory, not written
#      plot_spca_component_repro()          one model
#      plot_spca_component_repro_facet()    all models, FACETED -- see §3 trap
#      plot_spca_component_repro_overlay()  all models, one panel
# =============================================================================

# -----------------------------------------------------------------------------
# §6 internal helpers
#
# Shared by sPCA_by_group() and sPLSDA_by_group(). Not part of the public
# surface -- utils.R is source()d rather than installed, so the absence of
# @export is the only signal available.
# -----------------------------------------------------------------------------

#' Prepare a Feature Matrix for sPCA / sPLS-DA
#'
#' Drops zero-variance features, z-scores the rest, and works out which metadata
#' columns must be left numeric. Both model functions call this so they see the
#' same feature set from the same input.
#'
#' @param df A data frame where columns 1 to (`first_pheno_col` - 1) are
#'   metadata and the remainder are numeric features.
#' @param first_pheno_col Integer. Column index where features begin.
#' @param obs_id_col Character. Column uniquely identifying each observation;
#'   never factor-coerced in the score tables.
#' @param metadata_cols Character vector of metadata columns to carry into the
#'   score tables.
#'
#' @return A list with `df` (zero-variance-filtered, for metadata joins), `X`
#'   (the z-scored feature matrix), `X_raw` (the same features before scaling),
#'   `metadata_cols`, `cols_to_not_coerce`, `n_feat` and `n_obs`.
prep_model_matrix <- function(df, first_pheno_col, obs_id_col, metadata_cols) {

  # Remove 0 variance features
  df <- df |> dplyr::select(1:(first_pheno_col - 1),
                            dplyr::where(~ is.numeric(.) && var(., na.rm = TRUE) > 0))

  feature_matrix   <- df[first_pheno_col:ncol(df)]
  zscored_features <- as.data.frame(sapply(feature_matrix, function(x) as.vector(scale(x))))

  # Identify which metadata columns are continuous
  continuous_meta <- metadata_cols[sapply(metadata_cols, function(col) is.numeric(df[[col]]))]

  list(
    df                 = df,
    X                  = zscored_features,
    # The unscaled features, same columns and same row order as X. kfold_splsda()
    # needs these: it re-derives center/SD from each training fold, which cannot be
    # recovered from X (already z-scored on the FULL data, held-out rows included).
    X_raw              = feature_matrix,
    metadata_cols      = metadata_cols,
    cols_to_not_coerce = unique(c(obs_id_col, continuous_meta)),
    # n_feat is needed by BOTH tuners' default keepX grids, so it is resolved
    # here rather than inside either model's keepX block.
    n_feat             = ncol(zscored_features),
    n_obs              = nrow(zscored_features)
  )
}


#' Attach Metadata to a Score Matrix
#'
#' Binds the retained metadata columns onto a component-score matrix and
#' factor-coerces the discrete ones, leaving the observation id and any
#' continuous metadata numeric.
#'
#' @param score_mat A matrix of component scores, rows aligned to `prep$df`.
#' @param prep A `prep_model_matrix()` result.
#'
#' @return A tibble of scores plus metadata.
attach_score_metadata <- function(score_mat, prep) {
  score_mat |>
    dplyr::bind_cols(prep$df |> dplyr::select(dplyr::all_of(prep$metadata_cols))) |>
    dplyr::mutate(dplyr::across(
      dplyr::all_of(setdiff(prep$metadata_cols, prep$cols_to_not_coerce)),
      as.factor))
}


#' Apply a Color or Fill Scale, Continuous or Discrete
#'
#' @param p A ggplot object.
#' @param color_palette Named color vector (discrete), a color vector, or a list
#'   with `low`/`high` (continuous). NULL returns `p` unchanged.
#' @param is_continuous Logical. Whether the mapped variable is numeric.
#' @param scale_type Either `"color"` or `"fill"`.
#'
#' @return The ggplot object with the scale added.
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


#' Build a Score Scatter Plot with Optional Color and Shape Mappings
#'
#' @param plot_df Data frame of scores plus metadata.
#' @param x_col,y_col Character. Columns mapped to x and y.
#' @param x_lab,y_lab Axis labels.
#' @param color_var,shape_var Character or NULL. Metadata columns mapped to
#'   color and shape.
#' @param color_palette,shape_values Scale values, or NULL.
#' @param point_size Numeric point size.
#' @param plot_theme A ggplot2 theme to apply.
#' @param include_legend Logical. FALSE suppresses all legends.
#'
#' @return A ggplot2 object.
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


# -----------------------------------------------------------------------------
# §6a Sparse PCA
#
# Two stages, deliberately separated:
#
#   tune_spca_model()  EXPENSIVE. Searches keepX for every component up to K_max
#                      and records each component's cross-validated
#                      reproducibility. Decides NOTHING -- it reports.
#   sPCA_by_group()    CHEAP. Reads that table, tests each component against the
#                      model's chance floor at alpha to get ncomp, takes keepX
#                      from the same rows, fits, and builds the figures.
#
# The cut lives at fit time on purpose: changing alpha re-selects components from
# an already-computed table and needs no re-tuning.
#
#   write_spca_tuning() / read_spca_tuning() / spca_spec() move the table
#   between the two stages via CSV, so figures can be rebuilt in a fresh
#   session without repeating the search.
# -----------------------------------------------------------------------------

#' Build a keepX Candidate Grid from Proportions of the Feature Count
#'
#' Turns proportions of \code{n_feat} into the integer \code{keepX} grid both
#' tuners search. Proportions rather than absolute counts keep the grid
#' scale-free: a fixed 10..400 grid means very different sparsity for a
#' 544-feature model than for a 962-feature one.
#'
#' @section Why the top proportion must stay below 1:
#' Both tuners used to force \code{n_feat} itself into every grid as the
#' non-sparse endpoint. That candidate is numerically fragile -- with
#' \code{keepX = n_feat} no soft-thresholding happens, so each \code{spca()}
#' deflation removes its component exactly and strips the residual matrix faster
#' than the sparse settings do, until \code{svd()} hits a matrix LAPACK's
#' divide-and-conquer routine cannot converge on ("error code 1 from Lapack
#' routine 'dgesdd'"). Measured at roughly 1 in 400 keepX paths, and a
#' perturbation of 1 part in 1e11 flips it either way. Keeping the top
#' proportion below 1 removes that candidate by construction.
#'
#' @param keepX_prop Numeric vector of proportions in (0, 1].
#' @param n_feat Integer. The model's feature count.
#'
#' @return A sorted, deduplicated integer vector, every entry in 1..\code{n_feat}.
#'
#' @seealso \code{\link{tune_spca_model}}, \code{\link{tune_splsda_model}}
#' @export
keepX_grid_from_prop <- function(keepX_prop, n_feat) {
  n_feat <- as.integer(n_feat)
  # round() is ties-to-even, so 0.1 * 725 = 72.5 gives 72, not 73. The pmax(1L)
  # is a safety net for feature counts far smaller than anything here (round()
  # returns 0 below n_feat = 21): mixOmics rejects keepX = 0 outright on the sPCA
  # path, but tune.splsda() does NOT, and would pass it straight into splsda().
  g <- as.integer(round(keepX_prop * n_feat))
  sort(unique(pmax(1L, pmin(g, n_feat))))
}

#' Tune sPCA keepX for Every Component up to K_max
#'
#' Runs \code{mixOmics::tune.spca()} over components 1..K_max and returns, for
#' each component, the selected \code{keepX} and the cross-validated
#' reproducibility achieved there. This is the expensive half of the sPCA
#' workflow and is intended to be run once per model, with its output persisted
#' by \code{\link{write_spca_tuning}}.
#'
#' It applies no reproducibility threshold and does not choose a component
#' count. That decision belongs to \code{\link{spca_spec}} at fit time, so the
#' threshold can be changed without repeating this search.
#'
#' @section Why there is no contrast_col or other_metadata:
#' \code{\link{prep_model_matrix}} derives the feature matrix from
#' \code{first_pheno_col} alone -- the zero-variance filter and the
#' \code{df[first_pheno_col:ncol(df)]} slice never consult \code{metadata_cols},
#' which only affects the score tables. So \code{df} plus \code{first_pheno_col}
#' reproduce exactly the matrix \code{\link{sPCA_by_group}} will later fit.
#' **This is the invariant binding tuning to fitting**: if a future change makes
#' \code{X} depend on metadata columns, this function must gain them too.
#'
#' @section K_max and the cross-validation rank cap:
#' K_max starts as the smallest rank of a dense \code{prcomp()} reaching
#' \code{var_threshold} cumulative variance -- the rule that used to live inside
#' \code{sPCA_by_group()}. It is then capped a second time, because
#' \code{tune.spca()} is cross-validated: each fold fits on only
#' \code{n * (folds - 1) / folds} rows, and no PCA can extract more components
#' than its input has rows. Measured on BALB/cJ (n = 11, folds 3, 7 rows per
#' training fold) \code{ncomp = 7} succeeds and \code{ncomp = 8} errors, while
#' the variance rule asks for 8 -- so without the cap that model aborts. The
#' \code{tune.spca()} call is additionally wrapped in a retry that steps K_max
#' down on failure, so an imperfect cap degrades instead of killing a long run.
#'
#' @param df Data frame; columns 1..(`first_pheno_col` - 1) are metadata, the
#'   rest numeric features.
#' @param model_name Character. The key this model is stored and looked up under.
#' @param first_pheno_col Integer. Column index where features begin. Default 6.
#' @param obs_id_col Character. Observation id column. Default
#'   "network_filename".
#' @param var_threshold Numeric. Cumulative-variance target setting K_max.
#'   Default 0.90.
#' @param max_ncomp Integer or NULL. Optional hard ceiling on K_max.
#' @param test_keepX Numeric vector or NULL. Absolute candidate grid, used
#'   verbatim when supplied (entries above the feature count are dropped with a
#'   message). NULL -- the normal case -- derives the grid from
#'   \code{keepX_prop} instead.
#' @param keepX_prop Numeric vector of proportions of the feature count, used
#'   when \code{test_keepX} is NULL. See \code{\link{keepX_grid_from_prop}} for
#'   why the top entry stays below 1.
#' @param nrepeat Integer. Cross-validation repeats. Must be >= 3 for mixOmics
#'   to select an optimum. Default 5.
#' @param folds Integer. Folds, auto-capped at \code{floor(n / 3)}. Default 5.
#' @param seed Integer. Seed passed to \code{tune.spca()}. Default 42.
#'
#' @return An object of class \code{spca_tuning}: a list with \code{model_name},
#'   \code{status} ("tuned", "tuned_reduced_ncomp" or "skipped_small_n"),
#'   \code{df_summary} (one row per searched component -- the rows written to the
#'   compiled CSV), \code{k_max}, \code{k_max_var}, \code{k_cv_max},
#'   \code{n_obs}, \code{n_feat}, \code{first_pheno_col}, \code{test_keepX},
#'   \code{df_tune} (the full keepX x component grid), \code{fig_tune} and the
#'   raw \code{tune_result}.
#'
#' @seealso \code{\link{write_spca_tuning}}, \code{\link{spca_spec}},
#'   \code{\link{sPCA_by_group}}
#' @export
tune_spca_model <- function(df,
                            model_name,
                            first_pheno_col = 6,
                            obs_id_col      = "network_filename",
                            var_threshold   = 0.90,
                            max_ncomp       = NULL,
                            test_keepX      = NULL,
                            keepX_prop      = c(0.025, 0.05, 0.1, 0.2, 0.4, 0.6, 0.8),
                            nrepeat         = 5L,
                            folds           = 5L,
                            seed            = 127L) {

  prep <- prep_model_matrix(df, first_pheno_col, obs_id_col, obs_id_col)

  # ---------------------------------------------------------------------------
  # Candidate grid (identical to the one the fitter used to build internally)
  # ---------------------------------------------------------------------------
  if (is.null(test_keepX)) {
    test_keepX <- keepX_grid_from_prop(keepX_prop, prep$n_feat)
  } else {
    test_keepX <- sort(unique(as.integer(test_keepX)))
  }
  # Clip a caller-supplied grid rather than letting mixOmics reject it:
  # .check_test.keepX() hard-errors on any entry above n_feat with a message
  # naming neither the model nor the offending value.
  dropped <- test_keepX[test_keepX > prep$n_feat]
  if (length(dropped))
    message("  keepX grid entries above the feature count dropped: ",
            paste(dropped, collapse = "/"), " (n_feat = ", prep$n_feat, ").")
  test_keepX <- test_keepX[test_keepX <= prep$n_feat]

  # ---------------------------------------------------------------------------
  # K_max: the dense-PCA variance rule, then the CV rank cap
  # ---------------------------------------------------------------------------
  rank_max  <- min(prep$n_obs, prep$n_feat) - 1L
  pre_pca   <- prcomp(prep$X, center = FALSE, scale. = FALSE)
  cumvar    <- cumsum(pre_pca$sdev^2) / sum(pre_pca$sdev^2)
  k_var     <- which(cumvar >= var_threshold)[1]
  k_max_var <- if (is.na(k_var)) rank_max else min(k_var, rank_max)
  if (!is.null(max_ncomp)) k_max_var <- min(k_max_var, as.integer(max_ncomp))
  k_max_var <- as.integer(k_max_var)

  folds_used <- min(as.integer(folds), floor(prep$n_obs / 3))
  can_tune   <- folds_used >= 3

  k_cv_max <- if (can_tune) {
    as.integer(floor(prep$n_obs * (folds_used - 1) / folds_used))
  } else NA_integer_
  k_max <- if (can_tune) min(k_max_var, k_cv_max) else k_max_var

  # Shared constructor for the compiled-CSV rows, so the tuned and the
  # skipped_small_n paths cannot drift apart in schema.
  make_summary <- function(component, keepX, cor_mean, cor_sd, keepX_source, status) {
    data.frame(
      model           = model_name,
      component       = as.integer(component),
      keepX           = as.integer(keepX),
      cor_mean        = as.numeric(cor_mean),
      cor_sd          = as.numeric(cor_sd),
      keepX_source    = keepX_source,
      k_max           = as.integer(max(component)),
      k_max_var       = k_max_var,
      k_cv_max        = k_cv_max,
      status          = status,
      n_obs           = as.integer(prep$n_obs),
      n_feat          = as.integer(prep$n_feat),
      first_pheno_col = as.integer(first_pheno_col),
      var_threshold   = as.numeric(var_threshold),
      nrepeat         = as.integer(nrepeat),
      folds_used      = as.integer(folds_used),
      seed            = as.integer(seed),
      test_keepX      = paste(test_keepX, collapse = "/"),
      tuned_at        = format(Sys.time(), "%Y-%m-%d %H:%M:%S"),
      stringsAsFactors = FALSE)
  }

  out <- list(model_name = model_name, k_max_var = k_max_var, k_cv_max = k_cv_max,
              n_obs = prep$n_obs, n_feat = prep$n_feat,
              first_pheno_col = first_pheno_col, test_keepX = test_keepX,
              nrepeat = as.integer(nrepeat), folds_used = as.integer(folds_used),
              seed = as.integer(seed), var_threshold = var_threshold)

  # ---------------------------------------------------------------------------
  # Too few observations to cross-validate: record the fallback, do not abort
  # ---------------------------------------------------------------------------
  if (!can_tune) {
    warning("sPCA tuning skipped for '", model_name, "': ", prep$n_obs,
            " observations permit at most ", floor(prep$n_obs / 3),
            " fold(s), and tune.spca() requires folds > 2 (i.e. n >= 9). ",
            "This model will be fitted NON-SPARSE with ", k_max_var,
            " components.", call. = FALSE)
    out$status     <- "skipped_small_n"
    out$k_max      <- k_max_var
    out$df_summary <- make_summary(seq_len(k_max_var), NA_integer_, NA_real_,
                                   NA_real_, "none", "skipped_small_n")
    out$df_tune    <- NULL
    out$fig_tune   <- NULL
    out$tune_result <- NULL
    class(out) <- c("spca_tuning", "list")
    return(out)
  }

  if (nrepeat < 3)
    stop("nrepeat must be >= 3; mixOmics cannot compute an optimum below that. Got: ",
         nrepeat, ".")

  if (k_max < k_max_var)
    message("  K_max capped from ", k_max_var, " to ", k_max,
            " -- each CV fold trains on ", floor(prep$n_obs * (folds_used - 1) / folds_used),
            " of ", prep$n_obs, " rows, which cannot support more components.")

  message("Tuning sPCA '", model_name, "': ", prep$n_obs, " obs x ", prep$n_feat,
          " features, ncomp = ", k_max, ", nrepeat = ", nrepeat,
          ", folds = ", folds_used, ", grid = ", paste(test_keepX, collapse = "/"), ".")

  # ---------------------------------------------------------------------------
  # Tune, stepping K_max down if mixOmics cannot fit the requested rank
  # ---------------------------------------------------------------------------
  tune_result <- NULL
  status      <- "tuned"
  k_try       <- k_max
  while (is.null(tune_result) && k_try >= 2L) {
    tune_result <- tryCatch(
      mixOmics::tune.spca(prep$X, ncomp = k_try, nrepeat = nrepeat,
                          folds = folds_used, test.keepX = test_keepX, seed = seed),
      error = function(e) {
        message("  tune.spca() failed at ncomp = ", k_try, ": ",
                conditionMessage(e), " -- retrying with fewer components.")
        NULL
      })
    if (is.null(tune_result)) {
      k_try  <- k_try - 1L
      status <- "tuned_reduced_ncomp"
    }
  }
  if (is.null(tune_result))
    stop("tune.spca() failed for '", model_name, "' all the way down to ncomp = 2.")

  # ---------------------------------------------------------------------------
  # Per-component: the selected keepX and its reproducibility
  # ---------------------------------------------------------------------------
  df_tune <- tune_spca_table(tune_result)

  per_comp <- do.call(rbind, lapply(seq_len(k_try), function(i) {
    d   <- df_tune[df_tune$comp_num == i, , drop = FALSE]
    sel <- which(d$chosen)
    src <- "parsimony"
    # mixOmics flags no row when it declines to select. Falling back to the
    # peak changes what the number MEANS, so it is recorded, not hidden.
    if (length(sel) != 1L) {
      sel <- which.max(d$cor_mean)
      src <- "argmax_fallback"
    }
    data.frame(component = i, keepX = d$keepX[sel], cor_mean = d$cor_mean[sel],
               cor_sd = d$cor_sd[sel], keepX_source = src,
               stringsAsFactors = FALSE)
  }))

  out$status      <- status
  out$k_max       <- as.integer(k_try)
  out$df_summary  <- make_summary(per_comp$component, per_comp$keepX,
                                  per_comp$cor_mean, per_comp$cor_sd,
                                  per_comp$keepX_source, status)
  out$df_tune     <- df_tune
  out$fig_tune    <- plot_spca_tuning(tune_result)
  out$tune_result <- tune_result
  class(out) <- c("spca_tuning", "list")
  out
}


#' Persist sPCA Tuning Results
#'
#' Writes the compiled per-component table that \code{\link{sPCA_by_group}}
#' reads, plus optional full tuning curves and per-model tuning-curve PDFs.
#'
#' With \code{update = TRUE} the existing compiled table is read, the rows of
#' any model being rewritten are dropped, and the new rows are merged in. That
#' is what makes re-tuning a single model practical: tune one model, call this
#' with just that result, and the other models' rows survive untouched.
#'
#' @param tune_list A \code{spca_tuning} object or a list of them.
#' @param compiled_path Path to the compiled per-component CSV.
#' @param curves_path Path for the full keepX x component curves, or NULL.
#' @param fig_dir Directory for \code{<model>_tuning.pdf}, or NULL.
#' @param update Logical. Merge into an existing table rather than replacing it.
#' @param fig_width,fig_height Panel size for the tuning PDFs.
#'
#' @return The compiled table, invisibly.
#' @seealso \code{\link{tune_spca_model}}, \code{\link{read_spca_tuning}}
#' @export
write_spca_tuning <- function(tune_list, compiled_path, curves_path = NULL,
                              fig_dir = NULL, update = TRUE,
                              fig_width = 3, fig_height = 2.25) {

  if (inherits(tune_list, "spca_tuning")) tune_list <- list(tune_list)

  new_rows <- do.call(rbind, lapply(tune_list, function(x) x$df_summary))
  if (is.null(new_rows) || !nrow(new_rows))
    stop("write_spca_tuning(): nothing to write.", call. = FALSE)

  dir.create(dirname(compiled_path), recursive = TRUE, showWarnings = FALSE)

  if (isTRUE(update) && file.exists(compiled_path)) {
    old <- utils::read.csv(compiled_path, stringsAsFactors = FALSE)
    if (!setequal(names(old), names(new_rows))) {
      warning("Existing tuning table has a different schema; replacing it wholesale.",
              call. = FALSE)
    } else {
      old      <- old[!(old$model %in% unique(new_rows$model)), , drop = FALSE]
      new_rows <- rbind(old, new_rows)
    }
  }
  new_rows <- new_rows[order(new_rows$model, new_rows$component), , drop = FALSE]
  utils::write.csv(new_rows, compiled_path, row.names = FALSE)
  message("Wrote ", nrow(new_rows), " tuning row(s) for ",
          length(unique(new_rows$model)), " model(s) to ", compiled_path)

  # Full curves: diagnostics only, never read back, but the only durable record
  # of an expensive search.
  if (!is.null(curves_path)) {
    curves <- do.call(rbind, lapply(tune_list, function(x) {
      if (is.null(x$df_tune)) return(NULL)
      cbind(model = x$model_name, x$df_tune, stringsAsFactors = FALSE)
    }))
    if (!is.null(curves) && nrow(curves)) {
      if (isTRUE(update) && file.exists(curves_path)) {
        oldc <- utils::read.csv(curves_path, stringsAsFactors = FALSE)
        if (setequal(names(oldc), names(curves)))
          curves <- rbind(oldc[!(oldc$model %in% unique(curves$model)), , drop = FALSE],
                          curves)
      }
      utils::write.csv(curves, curves_path, row.names = FALSE)
    }
  }

  if (!is.null(fig_dir)) {
    dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)
    for (x in tune_list) {
      if (is.null(x$fig_tune)) next
      print_fixed_panel_size(x$fig_tune,
                             file.path(fig_dir, paste0(x$model_name, "_tuning.pdf")),
                             fig_width, fig_height)
    }
  }

  invisible(new_rows)
}


#' Read a Compiled sPCA Tuning Table
#'
#' @param path Path to the compiled CSV written by \code{\link{write_spca_tuning}}.
#' @return A data frame, one row per (model, component).
#' @seealso \code{\link{spca_spec}}
#' @export
read_spca_tuning <- function(path) {
  if (!file.exists(path))
    stop("sPCA tuning table not found:\n  ", path,
         "\nRun the sPCA tuning section (set run_spca_tuning <- TRUE) to build it. ",
         "It is expensive and only needs to be run once.", call. = FALSE)

  tab <- utils::read.csv(path, stringsAsFactors = FALSE)
  # cor_sd / nrepeat / folds_used are required because the SELECTION RULE now
  # depends on them, not just the figures: spca_spec() tests each component
  # against spca_null_cor(n_obs, folds_used) using cor_sd over nrepeat repeats.
  # Without folds_used, spca_null_cor() receives a zero-length argument and
  # errors with a message naming neither the column nor the stale table.
  req <- c("model", "component", "keepX", "cor_mean", "cor_sd", "status",
           "n_obs", "n_feat", "nrepeat", "folds_used")
  miss <- setdiff(req, names(tab))
  if (length(miss))
    stop("sPCA tuning table is missing column(s): ", paste(miss, collapse = ", "),
         ".\nIt was probably written by an older version -- re-run the tuning pass.",
         call. = FALSE)
  tab
}


#' Derive ncomp and keepX from a Tuning Table
#'
#' Applies the component-selection rule to an already-computed tuning table:
#' keep the leading run of components whose cross-validated reproducibility is
#' STATISTICALLY GREATER than that model's own chance floor, stopping at the
#' first component that is not. A later component clearing the floor does not
#' bring itself back -- see the prefix-rule section.
#'
#' The rule lives here, not in \code{\link{tune_spca_model}}, so that changing
#' \code{alpha} re-selects components from the saved table at no cost.
#'
#' @section The test:
#' \code{\link{spca_component_tests}} does the arithmetic -- a one-sided
#' one-sample t-test of the \code{nrepeat} repeat means against
#' \code{\link{spca_null_cor}} -- and this function only turns its
#' \code{significant} column into a count. Read that function's roxygen for the
#' test's exact form and for what its p-value is and is not.
#'
#' @section Why a per-model floor rather than one number:
#' \code{cor_mean} is \code{abs(cor(...))}, so its value under no reproducibility
#' is not 0 but \code{E|r|}, which depends on test-fold size and runs from 0.14
#' (all_mice, n = 160) to 0.61 (DBA/2J, n = 16) on this project. A single flat
#' threshold is therefore a different stringency for every model: at 0.50 it sat
#' BELOW the noise floor for four of the nine strain models, and DBA/2J retained
#' 11 of 11 components from 16 mice while all_mice retained 5 of 33 from 160.
#' Testing against each model's own floor inverts exactly that.
#'
#' @section The prefix rule is mechanical, not stylistic:
#' \code{mixOmics::tune.spca()} scores component k on a test matrix deflated by
#' components 1..k-1, with the earlier \code{keepX} frozen. A value following a
#' non-reproducible component is therefore not a measurement of anything, which
#' is why the run stops rather than skipping.
#'
#' @param spca_tuning Data frame from \code{\link{read_spca_tuning}}.
#' @param model_name Character. Which model's rows to use.
#' @param alpha Numeric in (0, 0.5). Significance level for the per-component
#'   test. Default 0.10, matching the alpha mixOmics uses in its own
#'   \code{t.test.process} keepX selection.
#' @param min_ncomp Integer. Component floor. Default 2 -- see
#'   \code{.spca_resolve_ncomp}. Dormant on the current table.
#' @param expect_n_obs Integer or NULL. Row count of the data about to be
#'   fitted; a mismatch against the tuned value warns that the table is stale.
#'
#' @return A list with \code{spca_ncomp} (the resolved, fitted count),
#'   \code{spca_keepX} (NULL for an untuned model), \code{status},
#'   \code{ncomp_floored}, \code{k_significant} (the raw run, before the floor
#'   and the untuned short-circuit), \code{alpha}, \code{min_ncomp} and
#'   \code{tests} -- the full \code{\link{spca_component_tests}} frame, returned
#'   so callers logging provenance never re-derive it.
#' @seealso \code{\link{spca_component_tests}}, \code{\link{sPCA_by_group}},
#'   \code{\link{spca_reproducibility_table}}
#' @export
spca_spec <- function(spca_tuning, model_name, alpha = 0.10,
                      min_ncomp = 2L, expect_n_obs = NULL) {

  rows <- spca_tuning[spca_tuning$model == model_name, , drop = FALSE]
  if (!nrow(rows))
    stop("No sPCA tuning rows for model '", model_name, "'.\nAvailable models: ",
         paste(sort(unique(spca_tuning$model)), collapse = ", "), call. = FALSE)

  rows   <- rows[order(rows$component), , drop = FALSE]
  status <- rows$status[1]

  if (!is.null(expect_n_obs) &&
      !identical(as.integer(expect_n_obs), as.integer(rows$n_obs[1])))
    warning("'", model_name, "': tuned on n = ", rows$n_obs[1],
            " observations but fitting ", expect_n_obs,
            ". The tuning table is STALE for this data -- re-run the tuning pass.",
            call. = FALSE)

  tests <- spca_component_tests(rows, alpha)   # validates alpha and the schema
  run   <- spca_leading_run(tests$significant)
  res   <- .spca_resolve_ncomp(run, nrow(rows), status, min_ncomp)
  ncomp <- res$ncomp

  # Never tuned: reproduce the historical fallback exactly -- variance-rule
  # component count, no sparsity. Returns before any test result is used; its
  # keepX column is all-NA, and .spca_resolve_ncomp() is what stops that
  # reaching sPCA_by_group()'s anyNA(spca_keepX) stop.
  if (identical(status, "skipped_small_n")) {
    warning("'", model_name, "' has no tuned keepX (status: skipped_small_n). ",
            "Fitting NON-SPARSE with ", ncomp, " components.", call. = FALSE)
    return(list(spca_ncomp = ncomp, spca_keepX = NULL, status = status,
                ncomp_floored = FALSE, k_significant = run, alpha = alpha,
                min_ncomp = as.integer(min_ncomp), tests = tests))
  }

  if (res$floored)
    message("'", model_name, "': reproducibility exceeds the chance floor ",
            "(p < ", alpha, ") for ", run, " leading component(s); using the ",
            ncomp, "-component floor the PC1/PC2 scatter requires. Treat that ",
            "scatter as not cross-validated.")

  # The run reached the search ceiling, so we never observed it stop -- ncomp is
  # a K_max artefact, not a decision. This was live and SILENT under the old flat
  # rule (BALB/cJ 7 of 7, DBA/2J 11 of 11); at alpha = 0.10 no model is censored.
  if (run >= nrow(rows))
    warning("'", model_name, "': all ", nrow(rows), " searched components are ",
            "significant, so the retained run is CENSORED by K_max rather than ",
            "chosen. Re-tune with a larger var_threshold before reporting this ",
            "ncomp.", call. = FALSE)

  list(spca_ncomp    = ncomp,
       spca_keepX    = as.integer(rows$keepX[seq_len(ncomp)]),
       status        = status,
       ncomp_floored = res$floored,
       k_significant = run,
       alpha         = alpha,
       min_ncomp     = as.integer(min_ncomp),
       tests         = tests)
}


#' Length of the Leading TRUE Run
#'
#' The component-retention rule in one place. Both \code{\link{spca_spec}}, which
#' decides what gets fitted, and \code{\link{spca_reproducibility_table}}, which
#' decides what the diagnostic figures mark as retained, call this -- so a figure
#' cannot claim a different component set than the fits used.
#'
#' NA is treated as failure, so an untuned model returns 0 rather than erroring.
#'
#' @param ok Logical vector in component order.
#'
#' @return Integer. 0 if the first element is not TRUE.
#'
#' @seealso \code{\link{spca_spec}}, \code{\link{spca_reproducibility_table}}
spca_leading_run <- function(ok) {
  ok <- !is.na(ok) & ok
  if (!isTRUE(ok[1])) return(0L)
  as.integer(max(which(cumprod(as.integer(ok)) == 1L)))
}


#' TRUE Only Where TRUE, Never Where NA
#'
#' \code{significant} is NA-bearing by design (see
#' \code{\link{spca_component_tests}}), and \code{df[NA, ]} injects all-NA rows
#' rather than dropping them. Every subset on a test outcome goes through this.
#'
#' @param x Logical vector, possibly containing NA.
#' @return Logical vector the same length as \code{x}, with NA as FALSE.
.true_only <- function(x) !is.na(x) & x


#' Per-Component Reproducibility Tests Against the Chance Floor
#'
#' The component-retention TEST in one place. Both \code{\link{spca_spec}}, which
#' decides what gets fitted, and \code{\link{spca_reproducibility_table}}, which
#' decides what the figures mark, call this -- so a figure cannot mark a different
#' component set than the fits used. The companion to
#' \code{\link{spca_leading_run}}, which turns the \code{significant} column into
#' a component count.
#'
#' @section The test, exactly:
#' A one-sided, one-sample Student's t-test -- one sample against a fixed
#' reference constant, not two samples, so not Welch.
#' \itemize{
#'   \item \strong{Sample}: the \code{nrepeat} repeat-level mean reproducibilities
#'     for this (model, component). \code{cor_mean} is their mean and
#'     \code{cor_sd} their SD; each repeat value is itself already an average of
#'     \code{abs(cor(predicted, full-data))} over that repeat's folds.
#'   \item \strong{Reference}: \code{null_cor} from \code{\link{spca_null_cor}} --
#'     the expected value of the same statistic when the component carries no
#'     reproducible signal, at this model's exact fold sizes.
#'   \item \strong{Hypotheses}: H0 \code{mean == null_cor} against H1
#'     \code{mean > null_cor}. One-sided because a component BELOW its chance
#'     floor is not evidence of anything.
#'   \item \strong{Statistic}:
#'     \code{t = (cor_mean - null_cor) / (cor_sd / sqrt(nrepeat))} on
#'     \code{nrepeat - 1} degrees of freedom;
#'     \code{p = pt(t, df, lower.tail = FALSE)}.
#'   \item \strong{Decision}: significant iff \code{p < alpha}.
#' }
#'
#' @section What the p-value is NOT:
#' The \code{nrepeat} values are re-partitions of the SAME animals at the SAME
#' fold count, so \code{cor_sd} measures sensitivity to fold assignment, not
#' sampling variability of the phenotype. The repeats are positively correlated,
#' so the denominator is understated and the test is ANTI-CONSERVATIVE relative
#' to a population claim. Read a significant component as "reproducible across
#' re-partitions of these mice", never as "would replicate in new mice".
#'
#' A 40,000-draw Monte Carlo null validated the LOCATION of \code{null_cor} to
#' three decimals on all 13 tuned models, and reproduced the retained count for
#' 12 of 13 (low_activity 6 vs 9) -- but it sampled INDEPENDENT per-fold
#' \code{|r|}, which is exactly the assumption violated here. So the floor is
#' validated; the standard error's calibration is not.
#'
#' @section Multiple testing:
#' Not corrected, deliberately. The retention rule stops at the first failure, so
#' a false positive buys \code{alpha / (1 - alpha)} expected extra components
#' (about 0.11 at alpha = 0.10 -- one model in nine gains one). Only \code{k + 1}
#' of up to 33 tests is consumed and WHICH ones depends on the outcomes, so this
#' is a sequential stopping rule, not a multiple-comparison family. A Bonferroni
#' over every searched component would also be wrong on its own terms: component
#' k is scored on a matrix deflated by components 1..k-1 and every test reuses the
#' same repeats, so the tests are strongly dependent.
#'
#' @param rows One model's tuning rows. Order does not matter; the result comes
#'   back in \code{component} order.
#' @param alpha Numeric in (0, 0.5). Default 0.10, matching the alpha mixOmics
#'   uses in its own \code{t.test.process} keepX selection.
#'
#' @return A data frame in component order: \code{component}, \code{cor_mean},
#'   \code{cor_sd}, \code{nrepeat}, \code{null_cor}, \code{t_stat},
#'   \code{p_value}, \code{cor_sig_min} (the \code{cor_mean} this component would
#'   need at its own \code{cor_sd} to be significant -- the quantity the figures
#'   draw), \code{cor_ci_lo} (the one-sided lower limit; it clears
#'   \code{null_cor} exactly when the test is significant) and
#'   \code{significant}. \code{significant} is logical NA, never FALSE, where the
#'   test is undefined: FALSE asserts "tested and failed", NA says "not testable".
#'   A model with folds_used = 2 (all-NA \code{cor_mean}) is the live case.
#'
#' @seealso \code{\link{spca_spec}}, \code{\link{spca_leading_run}},
#'   \code{\link{spca_null_cor}}, \code{\link{spca_reproducibility_table}}
spca_component_tests <- function(rows, alpha = 0.10) {

  # A one-sided test at 0.5 degenerates to cor_mean > null_cor. This bound is
  # also what turns a stray 0.50 -- the retired min_cor_threshold, landing in
  # this argument's slot -- into a hard error instead of silent nonsense.
  if (length(alpha) != 1L || is.na(alpha) || alpha <= 0 || alpha >= 0.5)
    stop("alpha must be a single value in (0, 0.5); a one-sided test at 0.5 ",
         "degenerates to cor_mean > null_cor. Got: ", alpha,
         ".\nIf you passed a reproducibility THRESHOLD here, that argument is ",
         "gone -- the rule is now a significance test against each model's ",
         "chance floor.", call. = FALSE)

  # This is the fit-critical path, so the schema guard lives here rather than
  # only in the figure builder: read_spca_tuning() covers everything arriving via
  # CSV, this covers hand-built frames.
  req  <- c("component", "cor_mean", "cor_sd", "nrepeat", "n_obs", "folds_used")
  miss <- setdiff(req, names(rows))
  if (length(miss))
    stop("spca_component_tests(): missing column(s): ",
         paste(miss, collapse = ", "),
         ".\nThe tuning table was probably written by an older version -- ",
         "re-run the tuning pass.", call. = FALSE)

  r <- rows[order(rows$component), , drop = FALSE]

  # Scalar per model. spca_null_cor() is scalar-only by contract and returns NA
  # below min_folds (folds_used = 2).
  null_cor <- spca_null_cor(r$n_obs[1], r$folds_used[1])

  nrep <- as.integer(r$nrepeat)
  df   <- nrep - 1L
  se   <- r$cor_sd / sqrt(nrep)
  tcrit <- stats::qt(1 - alpha, df)

  # cor_sd == 0 needs no special case: five identical repeat means give se = 0,
  # so t = Inf, p = 0, significant -- correct. cor_mean == null_cor with sd == 0
  # gives 0/0 = NaN, p = NA, significant = NA, and spca_leading_run() stops
  # there. Both are the right answers. (Minimum on this project is 2.1e-5.)
  t_stat  <- (r$cor_mean - null_cor) / se
  p_value <- ifelse(df >= 1L, stats::pt(t_stat, df, lower.tail = FALSE), NA_real_)

  data.frame(
    component   = as.integer(r$component),
    cor_mean    = r$cor_mean,
    cor_sd      = r$cor_sd,
    nrepeat     = nrep,
    null_cor    = null_cor,
    t_stat      = t_stat,
    p_value     = p_value,
    cor_sig_min = null_cor + tcrit * se,
    cor_ci_lo   = r$cor_mean - tcrit * se,
    # NA-preserving on purpose: `NA < alpha` is NA, not FALSE.
    significant = p_value < alpha,
    stringsAsFactors = FALSE)
}


#' Resolve a Significant Run into a Fitted Component Count
#'
#' The component floor and the untuned short-circuit in one place.
#' \code{\link{spca_spec}} applies it to decide what gets fitted;
#' \code{\link{spca_reproducibility_table}} applies it so its \code{retained}
#' column means "fitted", which is what the driver asserts against.
#'
#' @section Why min_ncomp exists:
#' \code{\link{sPCA_by_group}} reads \code{prop_expl_var$X[2]} and draws a
#' PC1-vs-PC2 scatter, so a one-component fit has no PC2 column and errors. On
#' the current tuning table the floor fires for NO model -- the four smallest
#' models land on 2 because their leading significant run genuinely IS 2 -- so it
#' is a dormant safety net rather than a live rule. It would fire at
#' alpha = 0.05 for NOD/ShiLtJ, whose PC2 sits at p = 0.081.
#'
#' @section The untuned short-circuit:
#' \code{status == "skipped_small_n"} means \code{tune.spca()} never ran, so
#' there is nothing to test: the historical fallback is the variance-rule
#' component count, fitted non-sparse. \code{"tuned_reduced_ncomp"} is NOT
#' short-circuited -- its \code{cor_mean} values are real and the test applies
#' normally.
#'
#' @param run Integer. Length of the leading significant run.
#' @param k_searched Integer. Components the tuning pass actually searched.
#' @param status Character. The model's \code{status} from the tuning table.
#' @param min_ncomp Integer. Component floor. Default 2.
#'
#' @return A list with \code{ncomp} and \code{floored}.
#'
#' @seealso \code{\link{spca_spec}}, \code{\link{spca_leading_run}}
.spca_resolve_ncomp <- function(run, k_searched, status, min_ncomp = 2L) {
  if (identical(status, "skipped_small_n"))
    return(list(ncomp = as.integer(k_searched), floored = FALSE))
  list(ncomp   = as.integer(min(max(as.integer(min_ncomp), as.integer(run)),
                                as.integer(k_searched))),
       floored = as.integer(run) < as.integer(min_ncomp))
}


#' Expected Reproducibility Under No Signal
#'
#' The value \code{cor_mean} takes when a component carries no reproducible
#' signal at all, at a given model's cross-validation fold sizes.
#'
#' @section Why the floor is not zero:
#' \code{\link{tune_spca_model}} records \code{abs(cor(predicted, full-data))},
#' averaged over folds and then over repeats. The \code{abs()} puts the null
#' expectation well above 0. Under independence \code{r} has density proportional
#' to \code{(1 - r^2)^((m - 4)/2)} for m paired observations, so
#' \code{E|r| = 2 / ((m - 2) * B(1/2, (m - 2)/2))}: 0.64 at m = 3, 0.50 at m = 4,
#' 0.42 at m = 5, 0.21 at m = 16, 0.14 at m = 32.
#'
#' The floor is therefore a property of the TEST FOLD SIZE, not of the data. On
#' this project it runs from 0.14 (all_mice, n = 160 over 5 folds) to 0.61
#' (DBA/2J, n = 16 over 5 folds), which means a single flat reproducibility
#' threshold is a different stringency for every model. At 0.50 it sits BELOW the
#' noise floor for DBA/2J (0.61), NOD/ShiLtJ (0.59), BALB/cJ (0.55) and CAST/EiJ
#' (0.53), and far above it for the pooled models.
#'
#' @section Exact fold sizes, never n / folds:
#' mixOmics splits with \code{split(sample(seq_len(n)), seq_len(folds))}, which
#' puts \code{seq(i, n, by = folds)} in fold i -- so fold sizes are exact integers
#' and generally unequal. E|r| is steeply convex near m = 3, so interpolating at a
#' fractional \code{n / folds} is materially wrong: DBA/2J gives 0.609 from its
#' actual 4/3/3/3/3 split but 0.64 if evaluated at m = 3.2.
#'
#' @section What the line is and is not:
#' This is where the MEAN of the averaged \code{|r|} sits under the null, not an
#' upper bound on noise. A component a little above its floor is not weakly
#' reproducible; it is at chance.
#'
#' @param n_obs Numeric. Observations the model was tuned on.
#' @param folds Numeric. Cross-validation folds used.
#' @param min_folds Numeric. Below this many folds the model was never tuned and
#'   the floor is undefined. Default 3, matching \code{tune.spca()}'s own
#'   \code{folds > 2} requirement.
#'
#' @return Numeric scalar, or NA_real_ when \code{folds} is NA or below
#'   \code{min_folds}.
#'
#' @seealso \code{\link{spca_reproducibility_table}}, \code{\link{spca_spec}}
#' @export
spca_null_cor <- function(n_obs, folds, min_folds = 3) {

  if (length(n_obs) != 1L || length(folds) != 1L)
    stop("spca_null_cor() is scalar; got n_obs of length ", length(n_obs),
         " and folds of length ", length(folds), ".", call. = FALSE)

  if (is.na(folds) || is.na(n_obs) || folds < min_folds) return(NA_real_)

  m <- vapply(seq_len(folds),
              function(i) length(seq(i, n_obs, by = folds)), integer(1))

  # m == 2 is degenerate: |r| is exactly 1 for any two points.
  e <- ifelse(m < 2, NA_real_,
       ifelse(m == 2, 1,
              2 / ((m - 2) * beta(0.5, (m - 2) / 2))))

  mean(e)   # matches tune.spca()'s mean(cor.pred) over folds
}


#' Per-Component Reproducibility Diagnostics for the sPCA Tuning Table
#'
#' Augments the compiled tuning table with what the component-count decision
#' needs: each model's noise floor, the per-component test against it, and which
#' components were consequently fitted. Computes nothing about a fit and changes
#' no fit -- it reports.
#'
#' @section One arithmetic site:
#' Every derived quantity comes from \code{\link{spca_component_tests}} and
#' \code{.spca_resolve_ncomp}, which \code{\link{spca_spec}} also calls. This
#' function only assembles. That is what makes it impossible for a figure to mark
#' a different component set than the fits used, and the driver asserts the two
#' agree.
#'
#' @section retained means FITTED, not significant:
#' \code{retained} is \code{component <= k_retained}, and \code{k_retained} is the
#' RESOLVED count -- the leading significant run after the \code{min_ncomp} floor
#' and the untuned short-circuit. So \code{retained} and \code{significant} can
#' disagree in both directions, and both disagreements are worth seeing:
#' \code{significant & !retained} is a component the prefix rule dropped anyway
#' (41 of 241 on the current table), and \code{retained & !significant} is one the
#' floor or the short-circuit padded in. The figures mark both.
#'
#' The prefix rule is mechanical, not stylistic: component k is scored on a test
#' matrix deflated by components 1..k-1, so a value following a non-reproducible
#' component is not a measurement of anything.
#'
#' @param spca_tuning Data frame from \code{\link{read_spca_tuning}}.
#' @param alpha Numeric in (0, 0.5). Significance level, matching
#'   \code{\link{spca_spec}}. Default 0.10.
#' @param min_ncomp Integer. Component floor, matching \code{\link{spca_spec}}.
#'   Default 2.
#'
#' @return A data frame, one row per (model, component): the input columns plus
#'   \code{tuned}, \code{null_cor}, \code{fold_sizes} (a "/"-joined string),
#'   \code{t_stat}, \code{p_value}, \code{cor_sig_min}, \code{cor_ci_lo},
#'   \code{significant}, \code{k_significant}, \code{k_searched},
#'   \code{k_retained}, \code{ncomp_floored}, \code{retained}, and \code{alpha} /
#'   \code{min_ncomp} as constant columns so every figure form cuts in the same
#'   place.
#'
#' @seealso \code{\link{spca_component_tests}}, \code{\link{spca_null_cor}},
#'   \code{\link{plot_spca_component_repro}}
#' @export
spca_reproducibility_table <- function(spca_tuning, alpha = 0.10,
                                       min_ncomp = 2L) {

  # No schema guard here: spca_component_tests() carries it, because the rule is
  # now on the fit-critical path and must fail there too, not only at figure time.
  parts <- lapply(split(spca_tuning, spca_tuning$model), function(r) {
    r <- r[order(r$component), , drop = FALSE]

    # Keyed off "no finite cor_mean", not status == "skipped_small_n", so a
    # future partially-NA model degrades instead of being drawn as data.
    r$tuned <- any(is.finite(r$cor_mean))

    tst <- spca_component_tests(r, alpha)
    r$null_cor    <- tst$null_cor
    r$t_stat      <- tst$t_stat
    r$p_value     <- tst$p_value
    r$cor_sig_min <- tst$cor_sig_min
    r$cor_ci_lo   <- tst$cor_ci_lo
    r$significant <- tst$significant

    folds <- r$folds_used[1]
    r$fold_sizes <- if (is.na(folds) || folds < 3) NA_character_ else
      paste(vapply(seq_len(folds),
                   function(i) length(seq(i, r$n_obs[1], by = folds)), integer(1)),
            collapse = "/")

    run <- spca_leading_run(tst$significant)
    res <- .spca_resolve_ncomp(run, nrow(r), r$status[1], min_ncomp)

    r$k_significant <- run
    r$k_searched    <- nrow(r)
    r$k_retained    <- res$ncomp     # = what was FITTED
    r$ncomp_floored <- res$floored
    r$retained      <- r$component <= res$ncomp

    r
  })

  out <- do.call(rbind, parts)
  out$alpha     <- alpha
  out$min_ncomp <- as.integer(min_ncomp)
  out <- out[order(match(out$model, unique(spca_tuning$model)), out$component),
             , drop = FALSE]
  rownames(out) <- NULL
  out
}


#' One Row per Model: the Evidence Behind Each Component Count
#'
#' Collapses \code{\link{spca_reproducibility_table}} to one row per model. Held
#' in memory rather than written: \code{spca_param_row()} in
#' \code{OW_imputation_sPCA_LDA.R} persists the same facts from the FIT side, and
#' keeping this derivation separate is what lets the driver assert that the two
#' independently derived paths agree.
#'
#' @section p_at_cut and p_at_next:
#' \code{p_at_cut} is indexed by \code{k_significant}, NOT by \code{k_retained}:
#' if the floor ever fires, the p-value at the fitted count belongs to a
#' non-significant component and would read as evidence. \code{p_at_next} is the
#' p-value of the component that STOPPED the run -- the sensitivity number. 0.11
#' means the count is one component from moving, 0.85 means it is settled. The two
#' together are what replaced a threshold sweep.
#'
#' @param diag A \code{\link{spca_reproducibility_table}} result.
#'
#' @return Data frame, one row per model: \code{model}, \code{status},
#'   \code{n_obs}, \code{folds_used}, \code{fold_sizes}, \code{nrepeat},
#'   \code{null_cor}, \code{cor_comp1}, \code{k_searched}, \code{k_significant},
#'   \code{k_retained}, \code{ncomp_floored}, \code{t_at_cut}, \code{p_at_cut},
#'   \code{p_at_next}, \code{alpha}, \code{min_ncomp}.
#'
#' @seealso \code{\link{spca_reproducibility_table}},
#'   \code{\link{spca_component_tests}}
#' @export
spca_reproducibility_summary <- function(diag) {

  rows <- lapply(split(diag, diag$model), function(r) {
    r <- r[order(r$component), , drop = FALSE]
    k <- r$k_significant[1]
    data.frame(
      model            = r$model[1],
      status           = r$status[1],
      n_obs            = r$n_obs[1],
      folds_used       = r$folds_used[1],
      fold_sizes       = r$fold_sizes[1],
      nrepeat          = r$nrepeat[1],
      null_cor         = r$null_cor[1],
      cor_comp1        = r$cor_mean[1],
      k_searched       = r$k_searched[1],
      k_significant    = k,
      k_retained       = r$k_retained[1],
      ncomp_floored    = r$ncomp_floored[1],
      t_at_cut         = if (k >= 1L) r$t_stat[k]  else NA_real_,
      p_at_cut         = if (k >= 1L) r$p_value[k] else NA_real_,
      # NA when the run was censored by K_max -- there is no next component.
      p_at_next        = if (k < nrow(r)) r$p_value[k + 1L] else NA_real_,
      alpha            = r$alpha[1],
      min_ncomp        = r$min_ncomp[1],
      stringsAsFactors = FALSE)
  })

  out <- do.call(rbind, rows)
  out <- out[order(match(out$model, unique(diag$model))), , drop = FALSE]
  rownames(out) <- NULL
  out
}


#' Sparse PCA by Group
#'
#' Fits a sparse PCA using a component count and per-component \code{keepX}
#' taken from a tuning table, and returns the component scores, feature
#' loadings, a scree plot and a PC1/PC2 scatter.
#'
#' This function does not tune. \code{\link{tune_spca_model}} produces the
#' table, \code{\link{spca_spec}} cuts it by testing each component against the
#' model's chance floor at \code{alpha}, and this function fits the result -- so
#' figures can be rebuilt cheaply and \code{alpha} can be changed without
#' repeating the search.
#'
#' Independent of \code{\link{sPLSDA_by_group}}: the two share only
#' \code{\link{prep_model_matrix}}, and neither consumes the other's output.
#'
#' @param df A data frame where columns 1 to (`first_pheno_col` - 1) contain
#'   metadata and columns `first_pheno_col` to `ncol(df)` contain numeric
#'   behavioral features.
#' @param obs_id_col Character string naming the column that uniquely identifies
#'   each observation.
#' @param spca_tuning Data frame from \code{\link{read_spca_tuning}}.
#' @param model_name Character. Which model's rows of \code{spca_tuning} to use.
#' @param alpha Numeric in (0, 0.5). Components are retained while their
#'   cross-validated reproducibility is significantly above the model's chance
#'   floor at this level. Default 0.10.
#' @param min_ncomp Integer. Component floor, required by the PC1/PC2 scatter.
#'   Default 2.
#' @param contrast_col Character or NULL. Grouping variable carried into
#'   \code{df_spca_scores}. The sPCA fit is unsupervised and ignores it.
#' @param other_metadata Character vector of additional metadata columns to
#'   carry through, or NULL.
#' @param spca_max_iter Integer. Maximum iterations for the iterative
#'   sparse-SVD used by \code{mixOmics::spca}. Default 1000.
#' @param first_pheno_col Integer. Column index where features begin. Default 6.
#' @param spca_color_var Character or NULL. Metadata column mapped to color.
#' @param spca_shape_var Character or NULL. Metadata column mapped to shape.
#' @param spca_color_palette Named color vector (discrete) or color vector/list
#'   (continuous), or NULL.
#' @param spca_shape_values Named shape vector, or NULL.
#' @param include_legend Logical. Whether to include legends. Default FALSE.
#'
#' @return A named list of 8 elements: \code{spca_ncomp},
#'   \code{spca_cumulative_var}, \code{fig_spca_explained_var},
#'   \code{df_spca_feature_loadings}, \code{df_spca_scores},
#'   \code{fig_spca_scatter}, \code{spca_keepX} and \code{model_sPCA}. Tuning
#'   provenance lives in the tuning table, not here.
#'
#' @seealso \code{\link{tune_spca_model}}, \code{\link{spca_spec}},
#'   \code{\link{sPLSDA_by_group}}
#' @export
sPCA_by_group <- function(df,
                          obs_id_col,
                          spca_tuning,
                          model_name,
                          alpha              = 0.10,
                          min_ncomp          = 2L,
                          contrast_col       = NULL,
                          other_metadata     = NULL,
                          spca_max_iter      = 1000,
                          first_pheno_col    = 6,
                          spca_color_var     = NULL,
                          spca_shape_var     = NULL,
                          spca_color_palette = NULL,
                          spca_shape_values  = NULL,
                          include_legend     = FALSE) {

  # ---------------------------------------------------------------------------
  # 0. Preprocessing: remove zero-variance features and z-score transform
  # ---------------------------------------------------------------------------
  metadata_cols <- unique(c(
    obs_id_col, contrast_col,
    spca_color_var, spca_shape_var,
    other_metadata
  ))

  prep <- prep_model_matrix(df, first_pheno_col, obs_id_col, metadata_cols)

  # ---------------------------------------------------------------------------
  # 1. Resolve ncomp and keepX from the tuning table
  # ---------------------------------------------------------------------------
  # Fully named on purpose: this call used to be positional, so renaming
  # spca_spec()'s third argument would silently have bound a threshold to alpha.
  spec       <- spca_spec(spca_tuning, model_name, alpha = alpha,
                          min_ncomp = min_ncomp, expect_n_obs = prep$n_obs)
  spca_ncomp <- spec$spca_ncomp
  spca_keepX <- spec$spca_keepX

  max_ncomp <- min(prep$n_obs, prep$n_feat) - 1L
  if (spca_ncomp > max_ncomp) {
    warning("Requested spca_ncomp (", spca_ncomp, ") exceeds maximum (", max_ncomp,
            "). Clamping to ", max_ncomp, ".")
    spca_ncomp <- max_ncomp
    if (!is.null(spca_keepX)) spca_keepX <- spca_keepX[seq_len(spca_ncomp)]
  }

  if (!is.null(spca_keepX)) {
    if (length(spca_keepX) != spca_ncomp)
      stop("spca_keepX has length ", length(spca_keepX), " but spca_ncomp is ",
           spca_ncomp, " for model '", model_name, "'.")
    if (anyNA(spca_keepX))
      stop("spca_keepX contains NA for model '", model_name, "'.")
    if (any(spca_keepX > prep$n_feat))
      stop("spca_keepX for '", model_name, "' contains values above this data's ",
           "feature count (", prep$n_feat, "): ",
           paste(spca_keepX[spca_keepX > prep$n_feat], collapse = ", "),
           ". The tuning table was computed on a different feature set -- ",
           "re-run the tuning pass for this model.")
  }

  # ---------------------------------------------------------------------------
  # 2. Sparse PCA
  # ---------------------------------------------------------------------------
  # keepX is NULL only for an untuned (skipped_small_n) model, which mixOmics
  # then fits non-sparse -- exactly the historical fallback.
  spca_model <- if (is.null(spca_keepX)) {
    mixOmics::spca(prep$X, ncomp = spca_ncomp,
                   max.iter = spca_max_iter)
  } else {
    mixOmics::spca(prep$X, ncomp = spca_ncomp,
                   max.iter = spca_max_iter, keepX = spca_keepX)
  }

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
  spca_scores <- attach_score_metadata(spca_model$X %*% spca_loading_matrix, prep)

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

  # ---------------------------------------------------------------------------
  # 3. Assemble and return outputs
  # ---------------------------------------------------------------------------
  list(
    spca_ncomp               = spca_ncomp,
    spca_cumulative_var      = spca_cumulative_var,
    fig_spca_explained_var   = fig_spca_explained_var,
    df_spca_feature_loadings = spca_loading_matrix,
    df_spca_scores           = as.data.frame(spca_scores),
    fig_spca_scatter         = fig_spca_scatter,
    spca_keepX               = spca_keepX,
    model_sPCA               = spca_model
  )
}


# -----------------------------------------------------------------------------
# §6b Sparse PLS-DA
#
# Two stages, mirroring §6a:
#
#   tune_splsda_model()  EXPENSIVE (relatively -- seconds, not hours). Searches
#                        keepX per component up to K_max and records mixOmics'
#                        selected component count. Decides nothing itself.
#   sPLSDA_by_group()    CHEAP. Reads that table, resolves ncomp and keepX, fits,
#                        and builds the figures.
#
# Unlike the sPCA side, mixOmics::tune.splsda() DOES select a component count
# (choice.ncomp), so there is no home-grown rule here: the stored value is used
# as-is. The one deviation is a floor of 2 components, so the comp1 x comp2
# scatter can be drawn; when that floor fires it is recorded rather than hidden
# (see splsda_spec()). The floor is presentational only -- kfold_splsda() scores
# at choice_ncomp, so a 1-component model is reported as the 1-component model it
# is, and only its scatter is drawn with a second component.
#
#   write_splsda_tuning() / read_splsda_tuning() / splsda_spec() move the table
#   between the two stages via CSV, so figures rebuild without re-tuning.
# -----------------------------------------------------------------------------

#' Tune sPLS-DA keepX and Component Count
#'
#' Runs \code{mixOmics::tune.splsda()} over components 1..K_max and records, per
#' component, the selected \code{keepX} and its cross-validated error, plus the
#' component count mixOmics selected. Intended to be run once per model with its
#' output persisted by \code{\link{write_splsda_tuning}}.
#'
#' @section Why contrast_col is required here:
#' \code{\link{prep_model_matrix}} derives the feature matrix from
#' \code{first_pheno_col} alone, so \code{df} plus \code{first_pheno_col}
#' reproduce exactly the matrix the fitter will later use. \code{contrast_col} is
#' additionally required because it supplies the \emph{response} -- unlike
#' \code{\link{tune_spca_model}}, where the contrast is decoration. It must be
#' the same column the fitter is later called with, or the tuning row is
#' meaningless for that fit.
#'
#' @section How the component count is chosen:
#' \code{tune.splsda()} returns \code{choice.ncomp}, computed by a forward greedy
#' scan: hold the current best component, run a one-sided t-test over the
#' \code{nrepeat} cross-validated errors asking whether the next component
#' significantly reduces error, adopt it if \code{p < alpha}, continue. This
#' function stores that answer unchanged.
#'
#' Two caveats worth knowing when reading the result. First, mixOmics'
#' \code{signif.threshold} argument is validated but \strong{never forwarded} on
#' the \code{"BER"}/\code{"overall"} branch, so alpha is hard-wired to 0.01 --
#' the documented knob does nothing here. Second, the \code{nrepeat} values the
#' t-test runs on are re-partitions of the same animals, so the test measures
#' sensitivity to fold assignment rather than sampling variability of the
#' phenotype. The per-repeat errors are persisted (\code{df_values}) so the
#' evidence behind the chosen count is inspectable.
#'
#' @section Tuning-time cross-validation and leakage:
#' \code{tune.splsda()} accepts only an integer fold count and has no
#' subject/group argument, so its folds are assigned per observation. Where a
#' mouse contributes both a baseline and a withdrawal row those two rows sit in
#' opposite classes and can be split across train and test, which the rest of
#' this project avoids via \code{\link{assign_folds_by_group}}. The consequence
#' is bounded: \code{keepX} and the component count are \emph{selected} on
#' optimistic error estimates, but the error rates recorded here are tuning
#' diagnostics only -- every reported performance metric still comes from the
#' subject-grouped \code{\link{kfold_splsda}}.
#'
#' @param df Data frame; columns 1..(`first_pheno_col` - 1) are metadata.
#' @param model_name Character. Key this model is stored and looked up under.
#' @param contrast_col Character. The response column. Required.
#' @param first_pheno_col Integer. Column index where features begin. Default 6.
#' @param obs_id_col Character. Observation id column.
#' @param max_ncomp Integer. Components to search. Default 5.
#' @param test_keepX Numeric vector or NULL. Absolute candidate grid, used
#'   verbatim when supplied (entries above the feature count are dropped with a
#'   message). NULL -- the normal case -- derives the grid from
#'   \code{keepX_prop} instead.
#' @param keepX_prop Numeric vector of proportions of the feature count, used
#'   when \code{test_keepX} is NULL. See the note at the grid itself for the
#'   scientific floor the smallest proportion has to clear, and
#'   \code{\link{keepX_grid_from_prop}} for why the top entry stays below 1.
#' @param nrepeat Integer. Cross-validation repeats. Must be >= 3, or mixOmics
#'   returns no component count. Default 5.
#' @param folds Integer. Folds, auto-capped at the smallest class size because
#'   \code{tune.splsda()} stratifies folds by class. Default 5.
#' @param dist Character. Distance used to score held-out samples. Defaults to
#'   \code{"centroids.dist"} to match \code{\link{kfold_splsda}}.
#' @param measure Character. \code{"BER"} or \code{"overall"}.
#' @param seed Integer. Seed passed to \code{tune.splsda()}. Default 42.
#'
#' @return An object of class \code{splsda_tuning}; see \code{df_summary} for the
#'   rows written to the compiled CSV.
#'
#' @seealso \code{\link{write_splsda_tuning}}, \code{\link{splsda_spec}},
#'   \code{\link{sPLSDA_by_group}}
#' @export
tune_splsda_model <- function(df,
                              model_name,
                              contrast_col,
                              first_pheno_col = 6,
                              obs_id_col      = "network_filename",
                              max_ncomp       = 5L,
                              test_keepX      = NULL,
                              keepX_prop      = c(0.025, 0.05, 0.1, 0.2, 0.4, 0.6, 0.8),
                              nrepeat         = 5L,
                              folds           = 5L,
                              dist            = "centroids.dist",
                              measure         = "BER",
                              seed            = 127L) {

  if (identical(dist, "all"))
    stop("dist = \"all\" crashes tune.splsda() when test.keepX is supplied. ",
         "Use \"centroids.dist\", \"max.dist\" or \"mahalanobis.dist\".", call. = FALSE)
  if (!measure %in% c("BER", "overall"))
    stop("measure must be \"BER\" or \"overall\"; \"AUC\" has different ",
         "choice.ncomp semantics and is not supported here. Got: ", measure, ".",
         call. = FALSE)

  prep <- prep_model_matrix(df, first_pheno_col, obs_id_col,
                            unique(c(obs_id_col, contrast_col)))

  if (!contrast_col %in% names(prep$df))
    stop("contrast_col '", contrast_col, "' is not a column of df.", call. = FALSE)

  Y <- prep$df |> dplyr::pull(!!rlang::sym(contrast_col)) |> as.factor()
  if (anyNA(Y))  stop("contrast_col '", contrast_col, "' contains NA.", call. = FALSE)
  if (nlevels(Y) < 2)
    stop("contrast_col '", contrast_col, "' has ", nlevels(Y), " level(s); need >= 2.",
         call. = FALSE)

  class_tab   <- table(Y)
  n_class     <- nlevels(Y)
  min_class_n <- as.integer(min(class_tab))
  class_sizes <- paste(names(class_tab), as.integer(class_tab), sep = "=", collapse = ";")

  # Folds are class-stratified: exceeding the smallest class is only a warning in
  # mixOmics while silently biasing the error rate, so cap it here.
  folds_used <- min(as.integer(folds), min_class_n)
  can_tune   <- folds_used >= 3

  # The grid's lower edge is a deliberate scientific constraint rather than a
  # search boundary. The supervised criterion falls monotonically as features are
  # removed on this data, so an unbounded search does not find an interior
  # optimum -- it runs to the grid's lower edge. With a floor of 1 it selected
  # keepX = 1 on several models (all_mice became a two-feature model), which
  # minimises BER but is not a usable phenotype signature. The floor states the
  # minimum number of features worth reporting; expect keepX to sit ON it for
  # models whose error curve is still falling there. The smallest proportion has
  # to clear that floor: at 0.025 it lands at 14 (n_feat 544) to 24 (n_feat 962)
  # across the models here, comfortably above the 10 this used to hardcode.
  #
  # The model's own feature count is deliberately NOT a candidate any more. It was
  # the non-sparse endpoint the sparse solutions were judged against, but it is
  # also the numerically fragile one -- see keepX_grid_from_prop() for the dgesdd
  # convergence failure it causes -- so the grid now tops out below n_feat.
  if (is.null(test_keepX)) {
    test_keepX <- keepX_grid_from_prop(keepX_prop, prep$n_feat)
  } else {
    test_keepX <- sort(unique(as.integer(test_keepX)))
  }
  dropped    <- test_keepX[test_keepX > prep$n_feat]
  if (length(dropped))
    message("  keepX grid entries above the feature count dropped: ",
            paste(dropped, collapse = "/"), " (n_feat = ", prep$n_feat, ").")
  test_keepX <- test_keepX[test_keepX <= prep$n_feat]
  # tune.splsda() stops below two entries with a message naming no model.
  if (length(test_keepX) < 2L)
    stop("keepX grid for '", model_name, "' collapsed to ", length(test_keepX),
         " entry after clipping to n_feat = ", prep$n_feat,
         "; tune.splsda() requires at least 2.", call. = FALSE)

  k_req      <- as.integer(max_ncomp)
  k_feat_max <- as.integer(prep$n_feat - 1L)
  k_cv_max   <- if (can_tune) {
    as.integer(max(2L, floor(prep$n_obs * (folds_used - 1) / folds_used) - 1L))
  } else NA_integer_
  k_max <- max(2L, min(c(k_req, k_feat_max, if (can_tune) k_cv_max else k_feat_max)))

  make_summary <- function(component, keepX, error_mean, error_sd, keepX_source,
                           choice_ncomp, status) {
    data.frame(
      model           = model_name,
      component       = as.integer(component),
      keepX           = as.integer(keepX),
      error_mean      = as.numeric(error_mean),
      error_sd        = as.numeric(error_sd),
      keepX_source    = keepX_source,
      at_grid_floor   = !is.na(keepX) & keepX == min(test_keepX),
      choice_ncomp    = as.integer(choice_ncomp),
      choice_ncomp_alpha = 0.01,
      k_max           = as.integer(max(component)),
      k_max_req       = k_req,
      k_feat_max      = k_feat_max,
      k_cv_max        = k_cv_max,
      status          = status,
      n_obs           = as.integer(prep$n_obs),
      n_feat          = as.integer(prep$n_feat),
      n_class         = as.integer(n_class),
      min_class_n     = min_class_n,
      class_sizes     = class_sizes,
      contrast_col    = contrast_col,
      first_pheno_col = as.integer(first_pheno_col),
      nrepeat         = as.integer(nrepeat),
      folds_used      = as.integer(folds_used),
      dist            = dist,
      measure         = measure,
      seed            = as.integer(seed),
      test_keepX      = paste(test_keepX, collapse = "/"),
      tuned_at        = format(Sys.time(), "%Y-%m-%d %H:%M:%S"),
      stringsAsFactors = FALSE)
  }

  out <- list(model_name = model_name, contrast_col = contrast_col,
              k_max_req = k_req, k_feat_max = k_feat_max, k_cv_max = k_cv_max,
              n_obs = prep$n_obs, n_feat = prep$n_feat,
              n_class = n_class, min_class_n = min_class_n, class_sizes = class_sizes,
              first_pheno_col = first_pheno_col, test_keepX = test_keepX,
              nrepeat = as.integer(nrepeat), folds_used = as.integer(folds_used),
              dist = dist, measure = measure, seed = as.integer(seed))

  # ---------------------------------------------------------------------------
  # Smallest class too small to cross-validate: record the fallback, do not abort
  # ---------------------------------------------------------------------------
  if (!can_tune) {
    warning("sPLS-DA tuning skipped for '", model_name, "': smallest class has ",
            min_class_n, " observation(s), allowing only ", folds_used,
            " fold(s) (>= 3 required). This model will be fitted NON-SPARSE.",
            call. = FALSE)
    out$status       <- "skipped_small_n"
    out$k_max        <- min(k_req, k_feat_max)
    out$choice_ncomp <- NA_integer_
    out$df_summary   <- make_summary(seq_len(out$k_max), NA_integer_, NA_real_,
                                     NA_real_, "none", NA_integer_, "skipped_small_n")
    out$df_values    <- NULL
    out$df_tune      <- NULL
    out$fig_tune     <- NULL
    out$tune_result  <- NULL
    class(out) <- c("splsda_tuning", "list")
    return(out)
  }

  if (nrepeat < 3)
    stop("nrepeat must be >= 3; below that mixOmics returns no choice.ncomp and ",
         "there is nothing to persist. Got: ", nrepeat, ".", call. = FALSE)

  if (folds_used < as.integer(folds))
    message("  folds reduced from ", folds, " to ", folds_used,
            " -- tune.splsda() stratifies folds by class and the smallest class ",
            "has ", min_class_n, " observation(s).")
  if (k_max < k_req)
    message("  K_max reduced from ", k_req, " to ", k_max,
            " (feature cap ", k_feat_max, ", CV rank cap ", k_cv_max, ").")

  message("Tuning sPLS-DA '", model_name, "': ", prep$n_obs, " obs x ", prep$n_feat,
          " features, ", n_class, " classes (", class_sizes, "), ncomp = ", k_max,
          ", nrepeat = ", nrepeat, ", folds = ", folds_used, ", dist = ", dist,
          ", measure = ", measure, ".")

  # ---------------------------------------------------------------------------
  # Tune, stepping K_max down if mixOmics cannot fit the requested rank
  # ---------------------------------------------------------------------------
  tune_result <- NULL
  status      <- "tuned"
  k_try       <- k_max
  while (is.null(tune_result) && k_try >= 2L) {
    tune_result <- tryCatch(
      mixOmics::tune.splsda(prep$X, Y, ncomp = k_try, test.keepX = test_keepX,
                            folds = folds_used, nrepeat = nrepeat,
                            dist = dist, measure = measure, seed = seed),
      error = function(e) {
        message("  tune.splsda() failed at ncomp = ", k_try, ": ",
                conditionMessage(e), " -- retrying with fewer components.")
        NULL
      })
    if (is.null(tune_result)) {
      k_try  <- k_try - 1L
      status <- "tuned_reduced_ncomp"
    }
  }
  if (is.null(tune_result))
    stop("tune.splsda() failed for '", model_name, "' down to ncomp = 2.", call. = FALSE)

  # ---------------------------------------------------------------------------
  # Per-component: the selected keepX and its error
  # ---------------------------------------------------------------------------
  df_tune <- tune_splsda_table(tune_result)

  per_comp <- do.call(rbind, lapply(seq_len(k_try), function(i) {
    d   <- df_tune[df_tune$comp_num == i, , drop = FALSE]
    sel <- which(d$chosen)
    src <- "choice_keepX"
    # mixOmics picks keepX by plain which.min today, so this should never fire.
    # Recording it is how a future change becomes visible instead of silent.
    if (length(sel) != 1L) {
      sel <- which.min(d$error_mean)
      src <- "argmin_fallback"
    }
    data.frame(component = i, keepX = d$keepX[sel], error_mean = d$error_mean[sel],
               error_sd = d$error_sd[sel], keepX_source = src,
               stringsAsFactors = FALSE)
  }))

  cn           <- tune_result$choice.ncomp
  choice_ncomp <- if (is.null(cn) || is.null(cn$ncomp) || is.na(cn$ncomp)) {
    NA_integer_
  } else as.integer(cn$ncomp)

  ncomp_values <- if (is.null(cn) || is.null(cn$values)) NULL else as.matrix(cn$values)

  # Long form of the per-repeat errors the component-count t-test ran on.
  # Persisted as evidence; nothing reads it back.
  df_values <- if (is.null(ncomp_values)) NULL else {
    do.call(rbind, lapply(seq_len(ncol(ncomp_values)), function(j) {
      data.frame(model = model_name, component = j,
                 repeat_id = seq_len(nrow(ncomp_values)),
                 error = as.numeric(ncomp_values[, j]),
                 keepX = per_comp$keepX[j], measure = measure,
                 tuned_at = format(Sys.time(), "%Y-%m-%d %H:%M:%S"),
                 stringsAsFactors = FALSE)
    }))
  }

  if (is.na(choice_ncomp))
    warning("'", model_name, "': mixOmics returned no choice.ncomp. The fitter ",
            "will fall back to its min_ncomp floor.", call. = FALSE)

  out$status       <- status
  out$k_max        <- as.integer(k_try)
  out$choice_ncomp <- choice_ncomp
  out$ncomp_values <- ncomp_values
  out$df_summary   <- make_summary(per_comp$component, per_comp$keepX,
                                   per_comp$error_mean, per_comp$error_sd,
                                   per_comp$keepX_source, choice_ncomp, status)
  out$df_values    <- df_values
  out$df_tune      <- df_tune
  out$fig_tune     <- plot_splsda_tuning(tune_result)
  out$tune_result  <- tune_result
  class(out) <- c("splsda_tuning", "list")
  out
}


#' Persist sPLS-DA Tuning Results
#'
#' Writes the compiled per-component table that \code{\link{sPLSDA_by_group}}
#' reads, plus optional per-repeat values, full tuning curves, and per-model
#' tuning-curve PDFs.
#'
#' With \code{update = TRUE} the rows of any model being rewritten are dropped
#' and the new rows merged in, so a single model can be re-tuned in isolation.
#'
#' @param tune_list A \code{splsda_tuning} object or a list of them.
#' @param compiled_path Path to the compiled per-component CSV.
#' @param values_path Path for the per-repeat component-count evidence, or NULL.
#' @param curves_path Path for the full keepX x component curves, or NULL.
#' @param fig_dir Directory for \code{<model>_splsda_tuning.pdf}, or NULL.
#' @param update Logical. Merge into an existing table rather than replacing it.
#' @param fig_width,fig_height Panel size for the tuning PDFs.
#'
#' @return The compiled table, invisibly.
#' @seealso \code{\link{tune_splsda_model}}, \code{\link{read_splsda_tuning}}
#' @export
write_splsda_tuning <- function(tune_list, compiled_path,
                                values_path = NULL, curves_path = NULL,
                                fig_dir = NULL, update = TRUE,
                                fig_width = 3, fig_height = 2.25) {

  if (inherits(tune_list, "splsda_tuning")) tune_list <- list(tune_list)

  new_rows <- do.call(rbind, lapply(tune_list, function(x) x$df_summary))
  if (is.null(new_rows) || !nrow(new_rows))
    stop("write_splsda_tuning(): nothing to write.", call. = FALSE)

  dir.create(dirname(compiled_path), recursive = TRUE, showWarnings = FALSE)

  merge_in <- function(path, new) {
    if (isTRUE(update) && file.exists(path)) {
      old <- utils::read.csv(path, stringsAsFactors = FALSE)
      if (!setequal(names(old), names(new))) {
        warning("Existing table at ", path,
                " has a different schema; replacing it wholesale.", call. = FALSE)
      } else {
        new <- rbind(old[!(old$model %in% unique(new$model)), , drop = FALSE], new)
      }
    }
    new
  }

  new_rows <- merge_in(compiled_path, new_rows)
  new_rows <- new_rows[order(new_rows$model, new_rows$component), , drop = FALSE]
  utils::write.csv(new_rows, compiled_path, row.names = FALSE)
  message("Wrote ", nrow(new_rows), " tuning row(s) for ",
          length(unique(new_rows$model)), " model(s) to ", compiled_path)

  if (!is.null(values_path)) {
    vals <- do.call(rbind, lapply(tune_list, function(x) x$df_values))
    if (!is.null(vals) && nrow(vals)) {
      vals <- merge_in(values_path, vals)
      vals <- vals[order(vals$model, vals$component, vals$repeat_id), , drop = FALSE]
      utils::write.csv(vals, values_path, row.names = FALSE)
    }
  }

  if (!is.null(curves_path)) {
    curves <- do.call(rbind, lapply(tune_list, function(x) {
      if (is.null(x$df_tune)) return(NULL)
      cbind(model = x$model_name, x$df_tune, stringsAsFactors = FALSE)
    }))
    if (!is.null(curves) && nrow(curves)) {
      curves <- merge_in(curves_path, curves)
      utils::write.csv(curves, curves_path, row.names = FALSE)
    }
  }

  if (!is.null(fig_dir)) {
    dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)
    for (x in tune_list) {
      if (is.null(x$fig_tune)) next
      print_fixed_panel_size(x$fig_tune,
                             file.path(fig_dir, paste0(x$model_name, "_splsda_tuning.pdf")),
                             fig_width, fig_height)
    }
  }

  invisible(new_rows)
}


#' Read a Compiled sPLS-DA Tuning Table
#'
#' @param path Path to the compiled CSV written by \code{\link{write_splsda_tuning}}.
#' @return A data frame, one row per (model, component).
#' @seealso \code{\link{splsda_spec}}
#' @export
read_splsda_tuning <- function(path) {
  if (!file.exists(path))
    stop("sPLS-DA tuning table not found:\n  ", path,
         "\nRun the sPLS-DA tuning section (set run_splsda_tuning <- TRUE) to ",
         "build it. It only needs to be run once.", call. = FALSE)

  tab <- utils::read.csv(path, stringsAsFactors = FALSE)
  req <- c("model", "component", "keepX", "error_mean", "choice_ncomp",
           "status", "n_obs", "n_feat", "contrast_col")
  miss <- setdiff(req, names(tab))
  if (length(miss))
    stop("sPLS-DA tuning table is missing column(s): ", paste(miss, collapse = ", "),
         ".\nIt was probably written by an older version -- re-run the tuning pass.",
         call. = FALSE)
  tab
}


#' Derive ncomp and keepX from an sPLS-DA Tuning Table
#'
#' Takes mixOmics' selected component count from the table unchanged, applies a
#' floor, and truncates \code{keepX} to match.
#'
#' @details The component count is \strong{not} recomputed here. mixOmics'
#' \code{choice.ncomp} is the published, documented rule and is used as-is; the
#' per-repeat errors behind it are persisted separately as evidence.
#'
#' The one deviation is \code{min_ncomp}. mixOmics documents that the optimal
#' count is usually \code{nlevels(Y) - 1}, which is 1 for a two-class problem --
#' and a one-component model makes \code{\link{kfold_splsda}} fail, since it
#' classifies on two components by default. The floor keeps the pipeline
#' runnable; \code{ncomp_floored} and \code{choice_ncomp_stored} record that it
#' fired, so "cross-validation selected one component and two were retained for
#' visualisation" stays a statable fact rather than a hidden default.
#'
#' Truncating \code{keepX} to the retained components is exact, not an
#' approximation: \code{tune.splsda()} is greedy and sequential, so the keepX
#' prefix from a deeper search equals what a shallower search would have chosen.
#'
#' @param splsda_tuning Data frame from \code{\link{read_splsda_tuning}}.
#' @param model_name Character. Which model's rows to use.
#' @param min_ncomp Integer. Component floor. Default 2.
#' @param expect_n_obs Integer or NULL. Row count of the data about to be
#'   fitted; a mismatch warns that the table is stale.
#'
#' @return A list with \code{splsda_ncomp}, \code{splsda_keepX},
#'   \code{status}, \code{choice_ncomp_stored} and \code{ncomp_floored}.
#' @seealso \code{\link{sPLSDA_by_group}}
#' @export
splsda_spec <- function(splsda_tuning, model_name, min_ncomp = 2L,
                        expect_n_obs = NULL) {

  rows <- splsda_tuning[splsda_tuning$model == model_name, , drop = FALSE]
  if (!nrow(rows))
    stop("No sPLS-DA tuning rows for model '", model_name, "'.\nAvailable models: ",
         paste(sort(unique(splsda_tuning$model)), collapse = ", "), call. = FALSE)

  rows   <- rows[order(rows$component), , drop = FALSE]
  status <- rows$status[1]

  if (!is.null(expect_n_obs) &&
      !identical(as.integer(expect_n_obs), as.integer(rows$n_obs[1])))
    warning("'", model_name, "': tuned on n = ", rows$n_obs[1],
            " observations but fitting ", expect_n_obs,
            ". The tuning table is STALE for this data -- re-run the tuning pass.",
            call. = FALSE)

  stored <- as.integer(rows$choice_ncomp[1])

  if (identical(status, "skipped_small_n")) {
    warning("'", model_name, "' has no tuned keepX (status: skipped_small_n). ",
            "Fitting NON-SPARSE with ", min_ncomp, " components.", call. = FALSE)
    return(list(splsda_ncomp = as.integer(min_ncomp), splsda_keepX = NULL,
                status = status, choice_ncomp_stored = NA_integer_,
                ncomp_floored = FALSE))
  }

  ncomp <- stored
  if (is.na(ncomp)) {
    message("'", model_name, "': no stored choice.ncomp; using the ", min_ncomp,
            "-component floor.")
    ncomp <- as.integer(min_ncomp)
  }

  ncomp_floored <- ncomp < as.integer(min_ncomp)
  ncomp <- min(max(as.integer(ncomp), as.integer(min_ncomp)), nrow(rows))

  if (ncomp_floored)
    message("'", model_name, "': cross-validation selected ", stored,
            " component(s); fitting ", ncomp,
            " so the comp1 x comp2 scatter can be drawn. kfold_splsda() still ",
            "scores at ", stored, ", so report this model as ncomp = ", stored, ".")

  list(splsda_ncomp        = ncomp,
       splsda_keepX        = as.integer(rows$keepX[seq_len(ncomp)]),
       status              = status,
       choice_ncomp_stored = stored,
       ncomp_floored       = ncomp_floored)
}


#' Sparse PLS-DA by Group
#'
#' Fits a supervised sparse PLS-DA discriminating the levels of
#' \code{contrast_col}, and returns the component scores, LD1 feature loadings
#' and a component scatter.
#'
#' This function does not tune. Supply either a tuning table built by
#' \code{\link{tune_splsda_model}} (with \code{model_name}), or an explicit
#' \code{splsda_ncomp} for an ad-hoc fit that has no tuning row.
#'
#' Independent of \code{\link{sPCA_by_group}}: the two share only
#' \code{\link{prep_model_matrix}}, and this model is fitted on the z-scored
#' features directly, NOT on sPCA scores.
#'
#' @param df A data frame where columns 1 to (`first_pheno_col` - 1) contain
#'   metadata and the remainder are numeric features.
#' @param obs_id_col Character string naming the observation id column.
#' @param contrast_col Character string naming the grouping variable. This is the
#'   response the model discriminates.
#' @param splsda_tuning Data frame from \code{\link{read_splsda_tuning}}, or NULL.
#' @param model_name Character. Which model's rows of \code{splsda_tuning} to
#'   use. Required with \code{splsda_tuning}.
#' @param splsda_ncomp Integer or NULL. Explicit component count; mutually
#'   exclusive with \code{splsda_tuning} / \code{model_name}.
#' @param splsda_keepX Integer vector or NULL. Explicit per-component feature
#'   counts. NULL with an explicit \code{splsda_ncomp} gives a non-sparse fit.
#' @param min_ncomp Integer. Component floor applied to a tuned count. Default 2.
#' @param other_metadata Character vector of additional metadata columns, or NULL.
#' @param first_pheno_col Integer. Column index where features begin. Default 6.
#' @param sPLSDA_color_var Character or NULL. Metadata column mapped to color.
#' @param sPLSDA_shape_var Character or NULL. Metadata column mapped to shape.
#' @param sPLSDA_color_palette Named color vector or NULL.
#' @param sPLSDA_shape_values Named shape vector, or NULL.
#' @param include_legend Logical. Whether to include legends. Default FALSE.
#'
#' @return A named list of 13 elements: \code{splsda_ncomp},
#'   \code{fig_splsda_scatter}, \code{df_splsda_scores},
#'   \code{figs_splsda_loadings}, \code{splsda_loading_panel_heights},
#'   \code{df_splsda_loadings}, \code{df_splsda_loadings_selected},
#'   \code{model_sPLSDA}, \code{X_raw}, \code{splsda_keepX},
#'   \code{splsda_tune_status}, \code{splsda_ncomp_source} and
#'   \code{splsda_choice_ncomp}. Tuning provenance lives in the tuning table.
#'
#'   \code{figs_splsda_loadings} holds one feature-loading panel per component
#'   cross-validation selected (named \code{comp1}..\code{compN}), and
#'   \code{splsda_loading_panel_heights} the inch height each should be
#'   exported at -- bar count driven, capped so a 261-feature component does
#'   not size a 57-inch page. Both are keyed by \code{splsda_choice_ncomp}, not
#'   \code{splsda_ncomp}, so a floored model reports one panel rather than two.
#'
#'   \code{df_splsda_loadings} is the full fitted matrix; only
#'   \code{df_splsda_loadings_selected} is trimmed to the CV-selected
#'   components. Report from the latter, compute fit diagnostics from the
#'   former.
#'
#'   The last two exist for \code{\link{kfold_splsda}}, which takes this whole
#'   list rather than just \code{model_sPLSDA}: \code{X_raw} is the unscaled
#'   feature matrix it rescales from per training fold, and
#'   \code{splsda_choice_ncomp} is the component count cross-validation chose
#'   before the \code{min_ncomp} floor, which is the one it scores at.
#'   \code{splsda_ncomp} remains the count that was fitted and plotted.
#'
#' @seealso \code{\link{tune_splsda_model}}, \code{\link{splsda_spec}},
#'   \code{\link{kfold_splsda}}, \code{\link{sPCA_by_group}}
#' @export
sPLSDA_by_group <- function(df,
                            obs_id_col,
                            contrast_col,
                            splsda_tuning          = NULL,
                            model_name             = NULL,
                            splsda_ncomp           = NULL,
                            splsda_keepX           = NULL,
                            min_ncomp              = 2L,
                            other_metadata         = NULL,
                            first_pheno_col        = 6,
                            sPLSDA_color_var       = NULL,
                            sPLSDA_shape_var       = NULL,
                            sPLSDA_color_palette   = NULL,
                            sPLSDA_shape_values    = NULL,
                            include_legend         = FALSE) {

  # ---------------------------------------------------------------------------
  # 0. Preprocessing: remove zero-variance features and z-score transform
  # ---------------------------------------------------------------------------

  # Assemble the set of metadata columns to retain in the score data frame
  metadata_cols <- unique(c(
    obs_id_col, contrast_col,
    sPLSDA_color_var, sPLSDA_shape_var,
    other_metadata
  ))

  prep <- prep_model_matrix(df, first_pheno_col, obs_id_col, metadata_cols)

  # Labels come from the filtered frame so they stay row-aligned with prep$X.
  treatment_labels <- prep$df |> dplyr::pull(!!rlang::sym(contrast_col)) |> as.factor()

  # ---------------------------------------------------------------------------
  # 1. Resolve ncomp and keepX: tuning table, or an explicit spec
  # ---------------------------------------------------------------------------
  from_table <- !is.null(splsda_tuning) || !is.null(model_name)
  explicit   <- !is.null(splsda_ncomp)

  if (from_table && explicit)
    stop("Supply EITHER splsda_tuning + model_name OR an explicit splsda_ncomp, ",
         "not both.", call. = FALSE)
  if (!from_table && !explicit)
    stop("sPLSDA_by_group() no longer tunes. Supply splsda_tuning + model_name ",
         "(built by tune_splsda_model() and read with read_splsda_tuning()), or ",
         "an explicit splsda_ncomp for an ad-hoc fit with no tuning row.",
         call. = FALSE)

  if (from_table) {
    if (is.null(splsda_tuning) || is.null(model_name))
      stop("splsda_tuning and model_name must be supplied together.", call. = FALSE)
    spec                <- splsda_spec(splsda_tuning, model_name,
                                       min_ncomp    = min_ncomp,
                                       expect_n_obs = prep$n_obs)
    splsda_ncomp        <- spec$splsda_ncomp
    splsda_keepX        <- spec$splsda_keepX
    splsda_tune_status  <- spec$status
    splsda_ncomp_source <- if (isTRUE(spec$ncomp_floored)) "mixomics_floored" else "mixomics"
    # The component count cross-validation actually chose, BEFORE the min_ncomp
    # floor. splsda_ncomp is floored to >= 2 so the comp1 x comp2 scatter can be
    # drawn; kfold_splsda() must score the model CV selected, not the floored one.
    splsda_choice_ncomp <- spec$choice_ncomp_stored
  } else {
    splsda_ncomp        <- as.integer(splsda_ncomp)
    splsda_tune_status  <- if (is.null(splsda_keepX)) "non-sparse" else "explicit"
    splsda_ncomp_source <- "explicit"
    # No tuning row on this path, so there is no separate CV-selected count to
    # honour: the explicit ncomp IS the requested model.
    splsda_choice_ncomp <- as.integer(splsda_ncomp)
  }

  max_ncomp <- min(prep$n_obs, prep$n_feat) - 1L
  if (splsda_ncomp > max_ncomp) {
    warning("Requested splsda_ncomp (", splsda_ncomp, ") exceeds maximum (",
            max_ncomp, "). Clamping to ", max_ncomp, ".")
    splsda_ncomp <- max_ncomp
    if (!is.null(splsda_keepX)) splsda_keepX <- splsda_keepX[seq_len(splsda_ncomp)]
  }

  # The scored count can never exceed the fitted count: kfold_splsda() indexes
  # column `splsda_choice_ncomp` of the fold model's centroids.dist.
  if (!is.na(splsda_choice_ncomp))
    splsda_choice_ncomp <- min(max(as.integer(splsda_choice_ncomp), 1L), splsda_ncomp)

  if (!is.null(splsda_keepX)) {
    splsda_keepX <- rep_len(as.integer(splsda_keepX), splsda_ncomp)
    if (anyNA(splsda_keepX))
      stop("splsda_keepX contains NA",
           if (from_table) paste0(" for model '", model_name, "'"), ".")
    if (any(splsda_keepX > prep$n_feat))
      stop("splsda_keepX contains values above this data's feature count (",
           prep$n_feat, "): ",
           paste(splsda_keepX[splsda_keepX > prep$n_feat], collapse = ", "),
           ". The tuning table was computed on a different feature set -- ",
           "re-run the tuning pass for this model.")
  }

  message("sPLS-DA fitting with ncomp = ", splsda_ncomp, ", keepX = ",
          if (is.null(splsda_keepX)) "NULL (non-sparse)" else paste(splsda_keepX, collapse = "/"),
          " (", splsda_tune_status, "/", splsda_ncomp_source, ").")

  # ---------------------------------------------------------------------------
  # 2. sPLS-DA on z-scored features
  # ---------------------------------------------------------------------------
  splsda_model <- if (is.null(splsda_keepX)) {
    mixOmics::splsda(prep$X, treatment_labels,
                     ncomp = splsda_ncomp)
  } else {
    mixOmics::splsda(prep$X, treatment_labels,
                     ncomp = splsda_ncomp, keepX = splsda_keepX)
  }

  splsda_scores <- attach_score_metadata(splsda_model$X %*% splsda_model$loadings[[1]], prep)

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

  # ---------------------------------------------------------------------------
  # 2b. One feature-loading panel per component CROSS-VALIDATION selected
  # ---------------------------------------------------------------------------
  # Not one per FITTED component: splsda_ncomp is floored to >= 2 so the
  # comp1 x comp2 scatter can be drawn, and a component the model does not use
  # should not be reported. For the 9 floored models that difference is the
  # whole point -- they get one panel, not two.
  #
  # NA choice_ncomp (the skipped_small_n path, which also fits non-sparse) falls
  # back to the fitted count, the same fallback kfold_splsda() makes.
  n_report <- if (is.na(splsda_choice_ncomp)) splsda_ncomp else splsda_choice_ncomp

  # Which class actually has the higher mean for each feature. This is what the
  # bar colour reports, and it CANNOT be read off the sign of the loading.
  #
  # A loading's sign is relative to its component's orientation, and that
  # orientation is arbitrary -- mixOmics may flip a component end for end
  # without changing the model. It differs BETWEEN components of the same fit:
  # in the all-mouse model the withdrawal class sits on the POSITIVE side of
  # comp1 (mean score +1.56 vs -1.24) but on the NEGATIVE side of comp2
  # (-1.07 vs +0.85) and comp3 (-1.20 vs +0.95). Colouring by sign alone
  # therefore labelled comp1 correctly and inverted comp2 and comp3 outright.
  #
  # Flipping per component is not enough either: 4 of the 32 features on comp3
  # have a marginal group difference that runs OPPOSITE to their contribution
  # to the discriminant (a feature can help separate the classes while being,
  # on its own, higher in the other one). Only the group means answer the
  # question the legend actually asks. This is
  # mixOmics::plotLoadings(contrib = "max", method = "mean").
  #
  # Computed on X_raw, but z-scoring would give the same answer: it is a
  # per-feature affine transform with a positive scale, so it cannot reorder
  # two class means.
  splsda_class_levels <- levels(treatment_labels)
  splsda_class_means  <- matrix(
    NA_real_, nrow = ncol(prep$X_raw), ncol = length(splsda_class_levels),
    dimnames = list(colnames(prep$X_raw), splsda_class_levels)
  )
  for (lv in splsda_class_levels) {
    splsda_class_means[, lv] <-
      colMeans(prep$X_raw[treatment_labels == lv, , drop = FALSE], na.rm = TRUE)
  }
  splsda_higher_in <- splsda_class_levels[max.col(splsda_class_means, ties.method = "first")]
  names(splsda_higher_in) <- rownames(splsda_class_means)

  figs_splsda_loadings         <- list()
  splsda_loading_panel_heights <- numeric(0)

  for (comp in paste0("comp", seq_len(n_report))) {
    # `!= 0` is an exact test on purpose: mixOmics soft-thresholds the
    # non-selected loadings to true zeros, it does not shrink them to something
    # small, so there is no tolerance to pick. The bar count is then the
    # model's own sparsity rather than a display choice. Do NOT re-derive it
    # from keepX -- a fit can retain one MORE feature than keepX asked for.
    #
    # A non-sparse fit has no zeros to filter on, so plotting its non-zeros
    # would plot every feature. That path keeps the old |loading| > 0.05
    # DISPLAY filter instead.
    comp_loadings <- splsda_model$loadings[[1]][, comp]
    keep <- if (is.null(splsda_keepX)) abs(comp_loadings) > 0.05 else comp_loadings != 0

    df <- splsda_model$loadings[[1]][keep, , drop = FALSE] |>
      as.data.frame() |>
      tibble::rownames_to_column(var = "Feature") |>
      # Ascending, because ggplot draws the FIRST factor level at the bottom of
      # a discrete y axis -- this is what puts the largest positive loading on
      # top.
      dplyr::arrange(.data[[comp]]) |>
      dplyr::mutate(Feature   = factor(Feature, levels = Feature),
                    # Looked up per feature, NOT derived from sign(.data[[comp]]).
                    # See the class-mean block above for why the sign cannot
                    # answer this.
                    Direction = factor(splsda_higher_in[as.character(Feature)],
                                       levels = splsda_class_levels))

    # Height tracks the bar count so bar thickness is constant across panels,
    # but is capped: keepX reaches 261 features on C57BL6J comp1, which at a
    # constant 0.22in per bar would size a 57-inch page. Floored so that an
    # 8-bar panel is not a sliver.
    panel_height <- min(max(0.22 * nrow(df), 1), 10)
    # Label size follows the space each bar actually gets, so a capped panel
    # crowds instead of overprinting. Dense panels stay dense -- 261 selected
    # features is a tuning result, not something the figure can fix.
    label_size   <- min(8, 72 * panel_height / max(nrow(df), 1) * 0.8)

    # Horizontal, unlike the vertical comp1 panel this replaces: feature names
    # run past 50 characters, which rotated x-axis labels cannot carry.
    #
    # Bar LENGTH is the signed loading (the model's quantity); bar COLOUR is the
    # class with the higher group mean (the data's). Those two can disagree, and
    # where they do the disagreement is real: such a feature helps separate the
    # classes while being, on its own, higher in the other one. Do not "fix" it
    # by deriving the colour from the sign -- that is the bug this replaced.
    figs_splsda_loadings[[comp]] <- df |>
      ggplot2::ggplot(ggplot2::aes(x = .data[[comp]], y = Feature, fill = Direction)) +
      ggplot2::geom_col(color = "black", linewidth = 0.2) +
      ggplot2::geom_vline(xintercept = 0, linewidth = 0.3) +
      # Unused levels are dropped, not kept with drop = FALSE: a component whose
      # selected features are all higher in the same class would otherwise carry
      # a legend key labelling nothing drawn.
      ggplot2::scale_fill_manual(values = withdrawal_colors,
                                 labels = c("Naive" = "Baseline", "10-50_1/day" = "Withdrawal"),
                                 name   = "Higher in") +
      ggplot2::theme_classic(base_size = 12) +
      ggplot2::labs(x = "Loading", y = "Feature") +
      ggplot2::theme(axis.text.y  = ggplot2::element_text(size = label_size),
                     axis.title.x = ggplot2::element_text(size = 14),
                     axis.title.y = ggplot2::element_text(size = 14),
                     # Transparent page and legend box; the panel stays white.
                     plot.background   = ggplot2::element_rect(fill = NA, color = NA),
                     legend.background = ggplot2::element_rect(fill = NA, color = NA))

    splsda_loading_panel_heights[[comp]] <- panel_height
  }

  # ---------------------------------------------------------------------------
  # 3. Assemble and return outputs
  # ---------------------------------------------------------------------------
  list(
    splsda_ncomp            = splsda_ncomp,
    fig_splsda_scatter      = fig_splsda_scatter,
    df_splsda_scores        = splsda_scores,
    # One panel per CV-selected component, named comp1..compN, plus the panel
    # height each one should be exported at. The heights are returned rather
    # than recomputed by every caller so the cap rule lives in one place.
    figs_splsda_loadings         = figs_splsda_loadings,
    splsda_loading_panel_heights = splsda_loading_panel_heights,
    # The FULL fitted matrix, n_feat x splsda_ncomp. Deliberately not narrowed:
    # splsda_param_row() derives n_feat and the per-component n_nonzero_loadings
    # from it, and n_nonzero_loadings is meant to be checkable against
    # keepX_fitted element-for-element. Narrowing this would turn "261|130" into
    # "261" while keepX_fitted stayed two-wide, breaking that check on exactly
    # the floored models.
    df_splsda_loadings      = splsda_model$loadings[[1]],
    # The same matrix trimmed to the components CV selected -- what gets
    # reported to CSV, so the table never carries a component the model does
    # not use.
    df_splsda_loadings_selected = splsda_model$loadings[[1]][, seq_len(n_report), drop = FALSE],
    model_sPLSDA            = splsda_model,
    # The unscaled feature matrix, row- and column-aligned with model_sPLSDA$X.
    # kfold_splsda() rescales from it per training fold.
    X_raw                   = prep$X_raw,
    # keepX provenance. splsda_ncomp_source records whether the component count
    # came from mixOmics, from mixOmics floored to min_ncomp, or was explicit.
    splsda_keepX            = splsda_keepX,
    splsda_tune_status      = splsda_tune_status,
    splsda_ncomp_source     = splsda_ncomp_source,
    # The count CV chose before the min_ncomp floor. splsda_ncomp is what got
    # FITTED (and plotted); this is what kfold_splsda() SCORES by default.
    splsda_choice_ncomp     = splsda_choice_ncomp
  )
}


#' Flatten a tune.spca() Result into a Long Data Frame
#'
#' \code{mixOmics::tune.spca()} returns \code{cor.comp} as a list of per-component
#' data frames. This binds them into one long table so the tuning curve can be
#' plotted or written to CSV.
#'
#' @param tune_result A \code{tune.spca} object.
#'
#' @return A data frame with columns \code{comp} (e.g. "comp1"), \code{comp_num},
#'   \code{keepX}, \code{cor_mean}, \code{cor_sd} and \code{chosen} (TRUE on the
#'   selected \code{keepX} for that component).
#'
#' @seealso \code{\link{plot_spca_tuning}}
#' @export
tune_spca_table <- function(tune_result) {
  comps <- names(tune_result$cor.comp)

  do.call(rbind, lapply(seq_along(comps), function(i) {
    d <- tune_result$cor.comp[[i]]
    data.frame(
      comp     = comps[i],
      comp_num = i,
      keepX    = as.integer(d$keepX),
      cor_mean = d$cor.mean,
      cor_sd   = d$cor.sd,
      # opt.keepX is logical with NA everywhere except the selected row.
      chosen   = !is.na(d$opt.keepX) & d$opt.keepX,
      stringsAsFactors = FALSE
    )
  }))
}


#' Plot the sPCA keepX Tuning Curve
#'
#' Renders the diagnostic figure from \code{mixOmics::tune.spca()}: for each
#' component, the mean correlation between the cross-validated component and the
#' component from the model fitted on all the data, against the number of features
#' retained. The selected \code{keepX} is marked with a filled diamond.
#'
#' A higher correlation means the component is more reproducible under
#' cross-validation, so the peak identifies the sparsity level at which the
#' component is most stable. Built from \code{cor.comp} rather than mixOmics'
#' own \code{plot()} method so the figure carries this project's theme and can be
#' exported through \code{\link{print_fixed_panel_size}}.
#'
#' @param tune_result A \code{tune.spca} object.
#' @param max_comp Integer or NULL. Draw only the first \code{max_comp}
#'   components. Useful when many components were tuned. Default NULL (all).
#' @param log_x Logical. Log-scale the x axis, appropriate for the log-spaced
#'   default grid. Default TRUE.
#'
#' @return A \code{ggplot2} object.
#'
#' @seealso \code{\link{tune_spca_table}}, \code{\link{tune_spca_model}}
#' @export
plot_spca_tuning <- function(tune_result, max_comp = NULL, log_x = TRUE) {

  df <- tune_spca_table(tune_result)
  if (!is.null(max_comp)) df <- df[df$comp_num <= max_comp, , drop = FALSE]
  df$comp <- factor(df$comp, levels = unique(df$comp))

  chosen <- df[df$chosen, , drop = FALSE]

  p <- ggplot2::ggplot(df, ggplot2::aes(x = keepX, y = cor_mean,
                                        colour = comp, group = comp)) +
    ggplot2::geom_errorbar(ggplot2::aes(ymin = cor_mean - cor_sd,
                                        ymax = cor_mean + cor_sd),
                           width = 0.04, alpha = 0.7, linewidth = 0.4) +
    ggplot2::geom_line(linewidth = 0.7) +
    ggplot2::geom_point(size = 1.8) +
    # Filled diamond on the selected keepX, matching the mixOmics vignette.
    ggplot2::geom_point(data = chosen, size = 4, shape = 18, show.legend = FALSE) +
    ggplot2::labs(x = "Number of features retained (keepX)",
                  y = "Correlation with full-data component",
                  colour = "Component") +
    theme_sPCA()

  if (log_x) p <- p + ggplot2::scale_x_log10()

  p
}


# -----------------------------------------------------------------------------
# Component-reproducibility figures
#
# plot_spca_tuning() above fixes the component and varies keepX. These fix keepX
# at its tuned value and vary the COMPONENT, which is the view the component
# count is decided on. Three forms; the first two share one layer stack:
#
#   plot_spca_component_repro()         one model, single panel
#   plot_spca_component_repro_facet()   facet_wrap, one panel per model
#   plot_spca_component_repro_overlay() every model on one panel (own stack)
#
# All three take a spca_reproducibility_table() result, so they cannot disagree
# about which components were retained -- and because that table and spca_spec()
# both route through spca_component_tests(), they cannot disagree with the fits.
# -----------------------------------------------------------------------------

# Y range for the raw cor_mean scale. Applied with coord_cartesian(), never
# ylim()/scale_y_continuous(limits=): max(cor_mean + cor_sd) is 1.032 on this
# project, and a scale limit would DROP those rows with a warning rather than
# letting the error bar overflow the panel. The headroom above 1.032 is for the
# cut line's "k = n / m" label, which sits at .spca_repro_klab_y.
.spca_repro_ylim    <- c(0, 1.09)
.spca_repro_klab_y  <- 1.06

# Integer-only breaks. A component axis must never show 2.5.
.spca_comp_breaks <- function(limits) {
  lo <- max(1, floor(limits[1])); hi <- ceiling(limits[2])
  by <- if (hi - lo <= 8) 1 else if (hi - lo <= 20) 4 else 8
  seq(lo, hi, by = by)
}

# Panel for a model with no finite cor_mean. Rendered rather than skipped: the
# project's own rule (OW_imputation_sPCA_LDA.R, cross-group heatmap) is that an
# untunable cell must not read as a low score -- and an untuned model must not
# read as a missing file either.
.spca_repro_blank <- function(r, title) {
  ggplot2::ggplot() +
    ggplot2::annotate("text", x = 0, y = 0, size = 2.4, lineheight = 1.1,
                      label = paste0("not tuned\n(n = ", r$n_obs[1],
                                     " permits <= ", r$folds_used[1],
                                     " folds)\nfitted non-sparse, ",
                                     r$k_searched[1], " components")) +
    ggplot2::coord_cartesian(xlim = c(-1, 1), ylim = c(-1, 1)) +
    ggplot2::labs(x = "Component", y = "CV reproducibility", title = title) +
    theme_sPCA() +
    ggplot2::theme(axis.text = ggplot2::element_blank())
}

# The shared layer stack. Takes one model's rows (or all rows, for the facet) and
# returns a list of layers, so the standalone panel and the facet cannot drift
# apart visually.
.spca_repro_layers <- function(d, nulls = NULL, sd_geom = "errorbar",
                               interval = "sd", cuts = NULL,
                               show_sig_min = TRUE, label_cut = TRUE) {

  fin  <- d[is.finite(d$cor_mean), , drop = FALSE]
  sdok <- fin[is.finite(fin$cor_sd), , drop = FALSE]
  # Subset independently of cor_mean, so a finite mean with an NA sd still draws
  # a bare point instead of vanishing.

  layers <- list()

  # Chance band FIRST, so data sits on top of it. A band, not a line: it is a
  # floor, not a choice. Under the significance rule this is the ONLY horizontal
  # reference -- there is no flat threshold any more, so a component's fate is
  # "is its evidence far enough above THIS band", which is what the per-component
  # significance dash below shows.
  if (!is.null(nulls) && nrow(nulls))
    layers <- c(layers, list(
      ggplot2::geom_rect(data = nulls, inherit.aes = FALSE,
                         ggplot2::aes(xmin = -Inf, xmax = Inf,
                                      ymin = -Inf, ymax = null_cor),
                         fill = "grey55", alpha = 0.12)))

  # Cut line, and the label that names the split it makes.
  if (!is.null(cuts) && nrow(cuts)) {
    layers <- c(layers, list(
      ggplot2::geom_vline(data = cuts, inherit.aes = FALSE,
                          ggplot2::aes(xintercept = k_retained + 0.5),
                          linetype = "dashed", colour = "grey40",
                          linewidth = 0.6)))
    if (isTRUE(label_cut))
      # hjust 1.05 puts it just inside the retained side. The regions are already
      # encoded (solid + filled left, dotted + open right); this names them.
      layers <- c(layers, list(
        ggplot2::geom_text(data = cuts, inherit.aes = FALSE,
                           ggplot2::aes(x = k_retained + 0.5,
                                        y = .spca_repro_klab_y,
                                        label = paste0("k = ", k_retained, " / ",
                                                       k_searched)),
                           hjust = 1.05, vjust = 0.5, size = 1.9,
                           colour = "grey25")))
  }

  if (nrow(sdok)) {
    # width 0.3, NOT plot_spca_tuning()'s 0.04 -- that value is tuned to a
    # log10(keepX) axis spanning 10..962 and is invisible on a linear component
    # axis spanning 1..33.
    #
    # interval = "sd" (default) draws +/- cor_sd. interval = "ci" draws the
    # one-sided lower confidence limit instead, in which case "the whisker
    # reaches into the grey band" IS the test, exactly -- cor_ci_lo clears
    # null_cor precisely when p < alpha.
    # Resolved into plain columns rather than tidy-eval unquoting inside aes():
    # one fewer thing to go wrong, and the frame is throwaway anyway.
    if (identical(interval, "ci")) {
      sdok$.ylo <- sdok$cor_ci_lo
      sdok$.yhi <- sdok$cor_mean
    } else {
      sdok$.ylo <- sdok$cor_mean - sdok$cor_sd
      sdok$.yhi <- sdok$cor_mean + sdok$cor_sd
    }

    layers <- c(layers, list(
      if (identical(sd_geom, "ribbon") && !identical(interval, "ci"))
        ggplot2::geom_ribbon(data = sdok,
                             ggplot2::aes(ymin = .ylo, ymax = .yhi),
                             fill = "grey40", alpha = 0.18, colour = NA)
      else
        ggplot2::geom_errorbar(data = sdok,
                               ggplot2::aes(ymin = .ylo, ymax = .yhi),
                               width = 0.3, alpha = 0.7, linewidth = 0.4)))
  }

  # The per-component significance boundary: the cor_mean this component would
  # have needed, at its OWN cor_sd, to clear its chance floor. Segments, never
  # geom_line -- cor_sig_min moves with each component's cor_sd, so a connected
  # line would imply a smooth function of component number that does not exist.
  if (isTRUE(show_sig_min)) {
    sigok <- fin[is.finite(fin$cor_sig_min), , drop = FALSE]
    if (nrow(sigok))
      layers <- c(layers, list(
        ggplot2::geom_segment(data = sigok, inherit.aes = FALSE,
                              ggplot2::aes(x = component - 0.35,
                                           xend = component + 0.35,
                                           y = cor_sig_min, yend = cor_sig_min),
                              colour = "#C84630", linewidth = 0.35,
                              alpha = 0.8)))
  }

  # Solid over the retained prefix, dotted after. The line BREAK is the strongest
  # "the measurement stops here" cue and needs no legend.
  #
  # Both splits are computed PER MODEL and vectorised off the k_retained column,
  # not off max(ret$component): this same helper serves the facet, where fin
  # holds every model at once, and a global max would give every panel DBA/2J's
  # cut. The tail starts AT the cut so the dotted segment connects to the solid one.
  ret  <- fin[fin$retained, , drop = FALSE]
  tail <- fin[fin$component >= pmax(1L, fin$k_retained), , drop = FALSE]

  # geom_line() warns on a one-observation group, and a single-point segment
  # carries nothing anyway -- it is the cut point, already drawn as a marker.
  .multi <- function(x) {
    if (!nrow(x)) return(x)
    x[x$model %in% names(which(table(x$model) > 1L)), , drop = FALSE]
  }
  ret  <- .multi(ret)
  tail <- .multi(tail)

  if (nrow(ret))
    layers <- c(layers, list(
      ggplot2::geom_line(data = ret, ggplot2::aes(group = model),
                         linewidth = 0.7, colour = "grey20")))
  if (nrow(tail))
    layers <- c(layers, list(
      ggplot2::geom_line(data = tail, ggplot2::aes(group = model),
                         linewidth = 0.5, colour = "grey20",
                         linetype = "dotted", alpha = 0.45)))

  layers <- c(layers, list(
    ggplot2::geom_point(data = fin,
                        ggplot2::aes(shape = retained),
                        size = 1.6, colour = "grey20", fill = "white",
                        stroke = 0.4),
    ggplot2::scale_shape_manual(values = c(`TRUE` = 19, `FALSE` = 21),
                                guide = "none")))

  # x: significant, but the prefix rule dropped it anyway because an earlier
  # component failed. Looks like a bug until you know component k is scored on a
  # matrix deflated by components 1..k-1, so it should be findable, not hidden.
  # .true_only() because `significant` is NA-bearing and fin[NA, ] would inject
  # all-NA rows.
  sig_excl <- fin[!fin$retained & .true_only(fin$significant), , drop = FALSE]
  if (nrow(sig_excl))
    layers <- c(layers, list(
      ggplot2::geom_point(data = sig_excl, shape = 4, size = 1.9,
                          colour = "grey20", stroke = 0.5)))

  # The inverse: fitted despite not being significant -- the min_ncomp floor or
  # the untuned short-circuit padded it in. Empty at alpha = 0.10 on this table,
  # but it is what makes "why is this component in the model?" answerable, and it
  # appears at alpha = 0.05 for NOD/ShiLtJ.
  ret_nonsig <- fin[fin$retained & !.true_only(fin$significant), , drop = FALSE]
  if (nrow(ret_nonsig))
    layers <- c(layers, list(
      ggplot2::geom_point(data = ret_nonsig, shape = 1, size = 2.6,
                          colour = "#C84630", stroke = 0.6)))

  layers
}


#' Plot One Model's Per-Component sPCA Reproducibility
#'
#' Cross-validated reproducibility against component number for a single model --
#' the view the component-count threshold is chosen from, and the transpose of
#' \code{\link{plot_spca_tuning}}, which instead fixes the component and varies
#' \code{keepX}.
#'
#' @section The reference levels:
#' The grey shaded band is this model's chance floor from
#' \code{\link{spca_null_cor}} -- the level \code{cor_mean} reaches with no
#' reproducible signal at all, at THIS model's fold sizes. It is the only
#' horizontal reference: there is no flat threshold, because a component's fate
#' depends on how far above its own floor the evidence reaches.
#'
#' The short red dashes are that per-component boundary: the \code{cor_mean} the
#' component would have needed, at its own \code{cor_sd}, to be significant. A
#' point above its dash was retained on the evidence; a point below it was not.
#' The vertical dashed line is where the retained run stopped, labelled
#' \code{k = <retained> / <searched>}.
#'
#' @section Filled versus open points, and the two markers:
#' Filled points were fitted, open points were not. Because retention is a PREFIX
#' rule, a significant component is still drawn open if any earlier component
#' failed, and carries an \strong{x}: 41 of 241 components on this project are in
#' that state. The inverse -- a component fitted despite not being significant,
#' because the \code{min_ncomp} floor or the untuned short-circuit padded it in --
#' is ringed in red. That is empty at alpha = 0.10 here and appears at 0.05.
#'
#' @section cor_sd is not a standard error:
#' The error bars are +/- one SD of the repeat-level means, with folds already
#' averaged away inside each repeat, so they describe sensitivity to fold
#' assignment rather than sampling variability of the phenotype. They are the
#' input to the test, not a confidence interval. Pass \code{interval = "ci"} to
#' draw the one-sided lower limit instead, under which "the whisker reaches into
#' the grey band" IS the test exactly.
#'
#' @param diag A \code{\link{spca_reproducibility_table}} result.
#' @param model_name Character. Which model's rows to draw.
#' @param alpha Numeric or NULL. Kept for symmetry with the other builders; the
#'   test outcomes are already in \code{diag}, so this only labels. NULL takes
#'   \code{alpha} from \code{diag}. Default NULL.
#' @param show_null Logical. Draw the chance band. Default TRUE.
#' @param sd_geom Either "errorbar" (default) or "ribbon". On the six models with
#'   24-33 searched components the error-bar caps get dense; "ribbon" is the
#'   one-argument escape. Ignored when \code{interval = "ci"}.
#' @param interval Either "sd" (default, +/- \code{cor_sd}) or "ci" (the
#'   one-sided lower confidence limit).
#' @param show_sig_min Logical. Per-component significance dashes. Default TRUE.
#' @param show_cut Logical. Vertical line at the last retained component.
#'   Suppressed when nothing was retained. Default TRUE.
#' @param label_cut Logical. Label the cut line with the retained count. Default
#'   TRUE; FALSE is the escape if small grid panels read as crowded.
#' @param title Character or NULL. NULL derives it from the model name.
#' @param subtitle Logical. n, fold sizes, chance level, k and the two p-values.
#'   Default TRUE.
#'
#' @return A SINGLE-PANEL ggplot2 object, safe for both
#'   \code{\link{print_fixed_panel_size}} and
#'   \code{\link{print_fixed_panel_size_grid}}.
#'
#' @seealso \code{\link{plot_spca_component_repro_facet}},
#'   \code{\link{plot_spca_component_repro_overlay}},
#'   \code{\link{spca_component_tests}}, \code{\link{plot_spca_tuning}}
#' @export
plot_spca_component_repro <- function(diag, model_name, alpha = NULL,
                                      show_null = TRUE, sd_geom = "errorbar",
                                      interval = "sd", show_sig_min = TRUE,
                                      show_cut = TRUE, label_cut = TRUE,
                                      title = NULL, subtitle = TRUE) {

  sd_geom  <- match.arg(sd_geom,  c("errorbar", "ribbon"))
  interval <- match.arg(interval, c("sd", "ci"))

  r <- diag[diag$model == model_name, , drop = FALSE]
  if (!nrow(r))
    stop("plot_spca_component_repro(): no rows for model '", model_name,
         "'.\nAvailable: ", paste(sort(unique(diag$model)), collapse = ", "),
         call. = FALSE)
  r <- r[order(r$component), , drop = FALSE]

  if (is.null(alpha)) alpha <- r$alpha[1]
  if (is.null(title)) title <- model_name

  if (!isTRUE(r$tuned[1])) return(.spca_repro_blank(r, title))

  sub <- if (isTRUE(subtitle)) {
    k  <- r$k_significant[1]
    pc <- if (k >= 1L) format(round(r$p_value[k], 3), nsmall = 3) else "NA"
    pn <- if (k < nrow(r)) format(round(r$p_value[k + 1L], 3), nsmall = 3) else "--"
    paste0("n = ", r$n_obs[1], ", folds ", r$fold_sizes[1],
           ", chance = ", format(round(r$null_cor[1], 2), nsmall = 2),
           ", k = ", r$k_retained[1], " (p = ", pc, ", next ", pn, ")")
  } else NULL

  nulls <- if (isTRUE(show_null) && is.finite(r$null_cor[1]))
    unique(r[, c("model", "null_cor")]) else NULL
  cuts  <- if (isTRUE(show_cut) && r$k_retained[1] >= 1L)
    unique(r[, c("model", "k_retained", "k_searched")]) else NULL

  ggplot2::ggplot(r, ggplot2::aes(x = component, y = cor_mean)) +
    .spca_repro_layers(r, nulls = nulls, sd_geom = sd_geom, interval = interval,
                       cuts = cuts, show_sig_min = show_sig_min,
                       label_cut = label_cut) +
    ggplot2::scale_x_continuous(breaks = .spca_comp_breaks) +
    ggplot2::coord_cartesian(ylim = .spca_repro_ylim) +
    ggplot2::labs(x = "Component", y = "CV reproducibility",
                  title = title, subtitle = sub) +
    theme_sPCA() +
    # theme_sPCA() styles plot.title but not plot.subtitle.
    ggplot2::theme(plot.subtitle = ggplot2::element_text(
      size = ggplot2::rel(0.75), hjust = 0.5, colour = "grey30"))
}


#' Faceted sPCA Reproducibility, One Panel per Model
#'
#' The same panel as \code{\link{plot_spca_component_repro}} for every model at
#' once, with each panel carrying its own chance band and its own per-component
#' significance dashes -- which is the point, since the whole reason the rule is a
#' per-model test is that the floor moves from 0.14 to 0.61 across these models.
#'
#' @section Export -- read this before writing the PDF:
#' This returns a FACETED plot. Do NOT pass it to
#' \code{\link{print_fixed_panel_size}}. Facet panels are named "panel-1-1",
#' "panel-2-1", ... so that function's \code{layout$name == "panel"} lookup
#' matches nothing, the size assignments write into \code{integer(0)}, and it
#' writes a mis-sized PDF with no error and no warning. Export through a raw
#' \code{pdf()} / \code{print()} / \code{dev.off()} call, as
#' \code{OW_strain_delta_figs.R} does for its survey facets -- or build the same
#' figure from a list of \code{\link{plot_spca_component_repro}} panels and hand
#' it to \code{\link{print_fixed_panel_size_grid}}, which asserts single-panel
#' input and so turns this trap into a hard error.
#'
#' @param diag A \code{\link{spca_reproducibility_table}} result.
#' @param models Character or NULL. Which models, in panel order. NULL uses every
#'   model in \code{diag} in its existing order.
#' @param alpha Numeric or NULL. Labels only; NULL takes it from \code{diag}.
#' @param show_null Logical. Per-panel chance band. Default TRUE.
#' @param sd_geom "errorbar" (default) or "ribbon".
#' @param interval "sd" (default) or "ci".
#' @param show_sig_min Logical. Per-component significance dashes. Default TRUE.
#' @param show_cut Logical. Per-panel cut line. Default TRUE.
#' @param label_cut Logical. Label each cut line with its retained count.
#'   Default TRUE.
#' @param ncol Integer. Facet columns. Default 4.
#' @param free_x Logical. Free x per panel. Default TRUE -- \code{k_searched}
#'   ranges 5 to 33, so a fixed axis leaves the small models mostly empty. y is
#'   always fixed, because comparing each curve against its own floor is the
#'   entire purpose.
#' @param strip_size Numeric. \code{rel()} multiplier for strip text. Default
#'   0.85. \code{theme_sPCA()} sets no \code{strip.text}, so it is styled here.
#'   Each strip is TWO lines -- the model name, then its n and chance level --
#'   because on a ~1.5in panel the one-line form was wider than the strip and
#'   ggplot2 clips rather than wraps. Allow for the second line when sizing the
#'   page; the driver's per-row furniture allowance covers it.
#'
#' @return A FACETED ggplot2 object. See the export section above.
#'
#' @seealso \code{\link{plot_spca_component_repro}},
#'   \code{\link{print_fixed_panel_size_grid}}
#' @export
plot_spca_component_repro_facet <- function(diag, models = NULL,
                                            alpha = NULL, show_null = TRUE,
                                            sd_geom = "errorbar",
                                            interval = "sd",
                                            show_sig_min = TRUE,
                                            show_cut = TRUE, label_cut = TRUE,
                                            ncol = 4,
                                            free_x = TRUE, strip_size = 0.85) {

  sd_geom  <- match.arg(sd_geom,  c("errorbar", "ribbon"))
  interval <- match.arg(interval, c("sd", "ci"))
  if (is.null(models)) models <- unique(diag$model)

  d <- diag[diag$model %in% models, , drop = FALSE]
  if (is.null(alpha)) alpha <- d$alpha[1]

  # Strip label carries n and the chance level, so the facet stays scannable in
  # the project's conventional model order while the n-gradient driving the floor
  # is still legible panel to panel.
  #
  # TWO LINES, model on top: a panel is only ~1.5in wide here, and on one line
  # "all_mice_baseline  n=112  chance=0.14" is wider than that -- ggplot2 does not
  # wrap or shrink strip text, it just clips it, and the model name (the half you
  # navigate by) is what runs off the end. Both lines share one style: strip.text
  # is a single element_text, so the second line cannot be shrunk or greyed
  # without ggtext, which this project does not depend on.
  lab <- vapply(models, function(m) {
    r <- d[d$model == m, , drop = FALSE]
    if (!isTRUE(r$tuned[1]))
      paste0(m, "\nn = ", r$n_obs[1], ", untuned")
    else
      paste0(m, "\nn = ", r$n_obs[1], ", chance = ",
             format(round(r$null_cor[1], 2), nsmall = 2))
  }, character(1))
  d$panel <- factor(unname(lab[d$model]), levels = unname(lab))

  # Keep untuned rows in the data so facet_wrap creates the panel, but hold them
  # out of every layer so ggplot never reports removed rows.
  nulls <- if (isTRUE(show_null))
    unique(d[d$tuned & is.finite(d$null_cor), c("panel", "null_cor")]) else NULL
  cuts  <- if (isTRUE(show_cut))
    unique(d[d$tuned & d$k_retained >= 1L,
             c("panel", "k_retained", "k_searched")]) else NULL

  untuned <- unique(d[!d$tuned, c("panel", "n_obs", "k_searched")])

  p <- ggplot2::ggplot(d[d$tuned, , drop = FALSE],
                       ggplot2::aes(x = component, y = cor_mean)) +
    .spca_repro_layers(d[d$tuned, , drop = FALSE], nulls = nulls,
                       sd_geom = sd_geom, interval = interval, cuts = cuts,
                       show_sig_min = show_sig_min, label_cut = label_cut)

  if (nrow(untuned)) {
    # An untuned panel holds no plotted rows, so with scales = "free_x" its x
    # range would collapse onto the label's own single coordinate. geom_blank
    # establishes the scale without drawing anything.
    span <- data.frame(
      panel     = rep(untuned$panel, each = 2),
      component = as.vector(rbind(1L, untuned$k_searched)),
      cor_mean  = 0.5)
    p <- p +
      ggplot2::geom_blank(data = span, inherit.aes = FALSE,
                          ggplot2::aes(x = component, y = cor_mean)) +
      ggplot2::geom_text(data = untuned, inherit.aes = FALSE,
                         ggplot2::aes(x = (1 + k_searched) / 2, y = 0.72,
                                      label = paste0("not tuned\n(n = ", n_obs,
                                                     ", ", k_searched,
                                                     " comps, non-sparse)")),
                         hjust = 0.5, size = 2.2, colour = "grey30",
                         lineheight = 1.1)
  }

  p +
    ggplot2::facet_wrap(~ panel, ncol = ncol, drop = FALSE,
                        scales = if (isTRUE(free_x)) "free_x" else "fixed") +
    ggplot2::scale_x_continuous(breaks = .spca_comp_breaks) +
    ggplot2::coord_cartesian(ylim = .spca_repro_ylim) +
    ggplot2::labs(x = "Component", y = "CV reproducibility") +
    theme_sPCA() +
    ggplot2::theme(
      # lineheight, because the label is two lines -- see the strip label above.
      strip.text = ggplot2::element_text(size = ggplot2::rel(strip_size),
                                         face = "bold", lineheight = 1.15),
      panel.spacing = grid::unit(0.4, "lines"))
}


#' All Models' sPCA Reproducibility on One Panel
#'
#' One line per model on the raw \code{cor_mean} scale, with a filled diamond at
#' each model's last retained component -- the same marker
#' \code{\link{plot_spca_tuning}} uses for a selection.
#'
#' @section No reference level here, by design:
#' The per-model figures carry each model's chance floor and its per-component
#' significance boundary; this one deliberately carries neither, because 14 of
#' each on one panel is unreadable. There is also no flat threshold to draw -- the
#' rule is a per-model test, so no single horizontal line means anything here.
#'
#' The consequence is that curves from models with different fold sizes are NOT
#' directly comparable on this figure: a 0.50 on all_mice (floor 0.14) and a 0.50
#' on DBA/2J (floor 0.61) mean opposite things. The caption says so; read the
#' per-model or faceted form to see it. What this figure is for is comparing the
#' SHAPE of the decay, and seeing where each model's cut lands relative to the
#' others.
#'
#' Error bars are drawn only at each model's cut component, the one place the SD
#' bears on the decision. Bars across every component for every model would be
#' unreadable.
#'
#' @param diag A \code{\link{spca_reproducibility_table}} result.
#' @param models Character or NULL. NULL uses every tuned model.
#' @param max_comp Integer or NULL. Truncate the x axis. NULL draws every
#'   component, which lets all_mice's 33 compress the decision region into the
#'   left fifth of the panel; 15 is usually the readable choice.
#' @param mark_cut Logical. Diamond and error bar at each model's cut. Default TRUE.
#' @param legend_title Character. Default "Model".
#'
#' @return A SINGLE-PANEL ggplot2 object. The legend inflates the page but not the
#'   panel, so \code{\link{print_fixed_panel_size}} is correct here.
#'
#' @seealso \code{\link{plot_spca_component_repro}},
#'   \code{\link{plot_spca_component_repro_facet}}
#' @export
plot_spca_component_repro_overlay <- function(diag, models = NULL,
                                              max_comp = NULL,
                                              mark_cut = TRUE,
                                              legend_title = "Model") {

  d       <- diag[diag$tuned & is.finite(diag$cor_mean), , drop = FALSE]
  dropped <- setdiff(unique(diag$model), unique(d$model))
  if (!is.null(models)) d <- d[d$model %in% models, , drop = FALSE]
  if (!is.null(max_comp)) d <- d[d$component <= max_comp, , drop = FALSE]
  if (!nrow(d))
    stop("plot_spca_component_repro_overlay(): nothing to draw.", call. = FALSE)

  # An explicit `models` sets legend order too -- the compiled table is written
  # alphabetically, which is not this project's model order (aggregates first,
  # then strains).
  d$model <- factor(d$model,
                    levels = intersect(if (is.null(models)) unique(diag$model)
                                       else models,
                                       unique(d$model)))

  cap <- paste0("Diamond: each model's last retained component, with +/-1 SD ",
                "across ", d$nrepeat[1], " CV repeats -- not a standard error.",
                "\nNo reference level is drawn: components are retained by a ",
                "test against each model's OWN chance floor (0.14 to 0.61), so ",
                "no single\nhorizontal line applies and curves are not ",
                "comparable across models. See the per-model figures.")
  if (length(dropped))
    cap <- paste0(cap, "\nNot tuned, omitted: ", paste(dropped, collapse = ", "), ".")

  p <- ggplot2::ggplot(d, ggplot2::aes(x = component, y = cor_mean,
                                       colour = model, group = model)) +
    ggplot2::geom_line(linewidth = 0.6) +
    ggplot2::geom_point(size = 1.1)

  if (isTRUE(mark_cut)) {
    cut <- d[d$component == d$k_retained, , drop = FALSE]
    if (nrow(cut)) {
      sdok <- cut[is.finite(cut$cor_sd), , drop = FALSE]
      if (nrow(sdok))
        p <- p + ggplot2::geom_errorbar(data = sdok,
                                        ggplot2::aes(ymin = cor_mean - cor_sd,
                                                     ymax = cor_mean + cor_sd),
                                        width = 0.3, linewidth = 0.4,
                                        show.legend = FALSE)
      p <- p + ggplot2::geom_point(data = cut, size = 2.8, shape = 18,
                                   show.legend = FALSE)
    }
  }

  p +
    ggplot2::scale_x_continuous(breaks = .spca_comp_breaks) +
    ggplot2::coord_cartesian(ylim = .spca_repro_ylim) +
    ggplot2::labs(x = "Component", y = "CV reproducibility",
                  colour = legend_title, caption = cap) +
    theme_sPCA() +
    ggplot2::theme(
      legend.key.size = grid::unit(0.35, "lines"),
      legend.text     = ggplot2::element_text(size = ggplot2::rel(0.65)),
      legend.title    = ggplot2::element_text(size = ggplot2::rel(0.7)),
      plot.caption    = ggplot2::element_text(size = ggplot2::rel(0.55),
                                              hjust = 0, colour = "grey30"))
}


#' Flatten a tune.splsda() Result into a Long Data Frame
#'
#' \code{mixOmics::tune.splsda()} returns \code{error.rate} and
#' \code{error.rate.sd} as keepX x component matrices. This binds them into one
#' long table for plotting or CSV export, flagging the selected \code{keepX}.
#'
#' @param tune_result A \code{tune.splsda} object.
#'
#' @return A data frame with columns \code{comp}, \code{comp_num}, \code{keepX},
#'   \code{error_mean}, \code{error_sd}, \code{chosen} and \code{measure}.
#'
#' @seealso \code{\link{plot_splsda_tuning}}, \code{\link{tune_spca_table}}
#' @export
tune_splsda_table <- function(tune_result) {
  er    <- tune_result$error.rate
  ersd  <- tune_result$error.rate.sd
  keepX <- as.integer(rownames(er))
  chosen_by_comp <- as.integer(tune_result$choice.keepX)

  do.call(rbind, lapply(seq_len(ncol(er)), function(j) {
    data.frame(
      comp       = colnames(er)[j],
      comp_num   = j,
      keepX      = keepX,
      error_mean = as.numeric(er[, j]),
      error_sd   = if (is.null(ersd)) NA_real_ else as.numeric(ersd[, j]),
      chosen     = keepX == chosen_by_comp[j],
      measure    = tune_result$measure,
      stringsAsFactors = FALSE
    )
  }))
}


#' Plot the sPLS-DA keepX Tuning Curve
#'
#' Classification error against the number of features retained, one line per
#' component, with the selected \code{keepX} marked by a filled diamond. The
#' sPLS-DA counterpart of \code{\link{plot_spca_tuning}}.
#'
#' \strong{Read this curve in the opposite direction to the sPCA one.} The sPCA
#' figure plots a correlation, where higher is better; this plots a balanced error
#' rate, where \emph{lower} is better. mixOmics selects the smallest \code{keepX}
#' that is not significantly worse than the best, so the diamond may sit to the
#' left of the visible minimum.
#'
#' The error rates come from \code{tune.splsda()}'s own observation-level
#' cross-validation, which can split a mouse's paired baseline and withdrawal rows
#' across train and test. Treat them as tuning diagnostics; reported performance
#' comes from \code{\link{kfold_splsda}}.
#'
#' @param tune_result A \code{tune.splsda} object.
#' @param log_x Logical. Log-scale the x axis. Default TRUE.
#'
#' @return A \code{ggplot2} object.
#'
#' @seealso \code{\link{tune_splsda_table}}, \code{\link{plot_spca_tuning}}
#' @export
plot_splsda_tuning <- function(tune_result, log_x = TRUE) {

  df <- tune_splsda_table(tune_result)
  df$comp <- factor(df$comp, levels = unique(df$comp))
  chosen  <- df[df$chosen, , drop = FALSE]

  y_lab <- if (identical(unique(df$measure), "BER")) {
    "Balanced error rate (lower is better)"
  } else {
    paste0(unique(df$measure), " (lower is better)")
  }

  p <- ggplot2::ggplot(df, ggplot2::aes(x = keepX, y = error_mean,
                                        colour = comp, group = comp)) +
    ggplot2::geom_errorbar(ggplot2::aes(ymin = error_mean - error_sd,
                                        ymax = error_mean + error_sd),
                           width = 0.04, alpha = 0.7, linewidth = 0.4) +
    ggplot2::geom_line(linewidth = 0.7) +
    ggplot2::geom_point(size = 1.8) +
    ggplot2::geom_point(data = chosen, size = 4, shape = 18, show.legend = FALSE) +
    ggplot2::labs(x = "Number of features retained (keepX)",
                  y = y_lab, colour = "Component") +
    theme_sPCA()

  if (log_x) p <- p + ggplot2::scale_x_log10()

  p
}


#' Robust Z-Score Against a Reference Distribution
#'
#' Darken a Set of Hex Colors
#'
#' Reduces each color's HSV "value" (brightness) channel by a fixed fraction,
#' leaving hue and saturation untouched, so a darkened color reads as a deeper
#' shade of the same hue rather than an unrelated color. Used to derive the
#' centroid color from the same palette used for the class it marks, instead of
#' introducing a second, disconnected color scheme.
#'
#' @param hex Character vector of colors, anything \code{grDevices::col2rgb}
#'   accepts (hex strings, named R colors). Names, if any, are preserved.
#' @param amount Numeric in [0, 1). Fraction to reduce brightness by. Default
#'   0.35.
#'
#' @return Character vector of hex colors, same length and names as \code{hex}.
#'
#' @importFrom grDevices col2rgb rgb2hsv hsv
darken_hex <- function(hex, amount = 0.35) {
  rgb_mat <- grDevices::col2rgb(hex) / 255
  hsv_mat <- grDevices::rgb2hsv(rgb_mat, maxColorValue = 1)
  hsv_mat["v", ] <- pmax(0, hsv_mat["v", ] * (1 - amount))
  out <- grDevices::hsv(hsv_mat["h", ], hsv_mat["s", ], hsv_mat["v", ])
  names(out) <- names(hex)
  out
}


#' Plot a Test Group Projected into Another Model's sPLS-DA Space
#'
#' Renders one model group's sPLS-DA latent space with a second (test) group
#' placed in it, together with the class centroids \code{centroids.dist} uses to
#' assign labels. Styled to match the scatter plots produced by
#' \code{\link{sPLSDA_by_group}}.
#'
#' Layer order and encoding, identical in both geometries:
#' \itemize{
#'   \item model group — translucent triangles, drawn behind, colored by class
#'   \item test group  — solid circles, drawn in front, colored by class
#'   \item centroids   — X marks (\code{shape = 4}), colored a darker shade of
#'     the same class color (\code{\link{darken_hex}}) rather than sharing the
#'     class color outright, so a centroid reads as "this class, but the mark"
#'     even where it sits inside a dense cluster of same-colored points.
#' }
#'
#' @section Dimensionality:
#' \code{ncomp} selects the geometry, and should be the number of components the
#' cell was actually SCORED at, capped at 2:
#' \itemize{
#'   \item \code{>= 2} — comp1 x comp2 scatter.
#'   \item \code{1} — horizontal strip: comp 1 on x, class on y with vertical
#'     jitter, centroid X marks on each class line. This is the real decision
#'     space of a 1-component cell, not a reduction of the 2-D one: mixOmics
#'     fits components sequentially, so comp-1 variates, loadings and class
#'     centroids are bit-identical whether the model was fitted at 1 component
#'     or at 2. Comp 1 is always on x so 1-D and 2-D panels share an x axis when
#'     combined into a grid.
#' }
#' Most cells in this project score at 1 component while being FITTED at 2 (see
#' \code{splsda_spec}'s \code{min_ncomp} floor), so a 2-D panel would plot a
#' component the classifier never used.
#'
#' @section Outlier labelling:
#' Points are labelled when \code{outlier_col} is a logical column present on the
#' score frame -- the caller decides what counts as extreme and flags it there,
#' so the rule stays a render-time decision this function has no opinion on.
#' \code{model_scores} normally carries no such column, since only test-set
#' points are meant to be labelled; if it has one, its flagged rows are labelled
#' too. In the 1-D geometry the jittered y is computed into a \code{.y} column
#' BEFORE any layer is added and the label layer subsets that frame, rather than
#' each layer re-jittering: \code{position_jitter} draws offsets per layer as a
#' function of row count, so a label layer over a subset would land where no
#' point sits.
#'
#' @section Coordinates:
#' The scores passed in must come from the model's latent variates
#' (\code{model$variates$X} for the training group,
#' \code{predict(model, newdata)$variates} for the test group), not from
#' \code{X \%*\% loadings}. Only the variate space is the space the centroids
#' live in. This differs from \code{sPLSDA_by_group}'s own score tables on
#' component 2 (see that function's \code{df_splsda_scores}); component 1 is
#' identical either way.
#'
#' @param model_scores Data frame of the model (training) group's scores with
#'   columns \code{comp1}, \code{comp2}, and \code{color_var}.
#' @param test_scores Data frame of the test group's scores, same columns.
#' @param centroids Data frame of class centroids, same columns.
#' @param ncomp Integer. Components to plot; clamped to 1 or 2. Default 2.
#' @param panel_title Character or NULL. Small left-aligned title, used to name
#'   the test group when panels are combined into a grid.
#' @param outlier_col Character. Logical column marking points to label. Ignored
#'   when absent from the score frames.
#' @param label_col Character. Column supplying the label text. Default
#'   \code{"mouse_id"}.
#' @param color_var Character. Column mapped to color. Default \code{"tx"}.
#' @param color_palette Named character vector of colors. Its names also supply
#'   the class order on the 1-D y axis. Default \code{withdrawal_colors}.
#' @param model_alpha Numeric. Opacity of the model-group layer. Default 0.25.
#' @param point_size Numeric. Size of observation points. Default 2.
#' @param centroid_size Numeric. Size of the centroid X marks. Default 4.
#' @param centroid_stroke Numeric. Line weight of the centroid X marks.
#'   Default 1.4.
#' @param centroid_darken Numeric in [0, 1). Fraction darker than
#'   \code{color_palette} the centroid marks are drawn, via
#'   \code{\link{darken_hex}}. Default 0.35.
#' @param jitter_height Numeric. Half-height of the 1-D class jitter, in class
#'   units. Default 0.15.
#' @param jitter_seed Integer. Seed for the 1-D jitter, so re-renders are
#'   identical. The caller's RNG state is restored afterwards.
#' @param label_size Numeric. Text size of outlier labels. Default 1.8.
#' @param include_legend Logical. If FALSE (default) the legend is suppressed,
#'   matching the other sPLS-DA figures.
#'
#' @return A ggplot object.
#'
#' @seealso \code{\link{darken_hex}}, \code{\link{print_fixed_panel_size_grid}}
#'
#' @importFrom ggplot2 ggplot geom_point aes scale_color_manual labs theme
#'
#' @export
plot_cross_model_projection <- function(model_scores, test_scores, centroids,
                                        ncomp           = 2L,
                                        panel_title     = NULL,
                                        outlier_col     = ".flag",
                                        label_col       = "mouse_id",
                                        color_var       = "tx",
                                        color_palette   = withdrawal_colors,
                                        model_alpha     = 0.25,
                                        point_size      = 2,
                                        centroid_size   = 4,
                                        centroid_stroke = 1.4,
                                        centroid_darken = 0.35,
                                        jitter_height   = 0.15,
                                        jitter_seed     = 127L,
                                        label_size      = 1.8,
                                        include_legend  = FALSE) {

  ncomp <- max(1L, min(2L, as.integer(ncomp)))
  lvls  <- names(color_palette)

  if (ncomp >= 2L) {
    y_col   <- "comp2"
    y_lab   <- "Comp 2"
    y_scale <- NULL
  } else {
    # Bake the class jitter into a .y column now, so every layer -- including the
    # outlier labels, which see only a subset of the rows -- reads the same
    # offsets. Centroids get zero jitter: their X marks sit on the class line.
    old_seed <- if (exists(".Random.seed", envir = globalenv())) {
      get(".Random.seed", envir = globalenv())
    } else {
      NULL
    }
    set.seed(jitter_seed)
    add_y <- function(df, height) {
      pos <- as.numeric(factor(as.character(df[[color_var]]), levels = lvls))
      df$.y <- pos + if (height > 0) stats::runif(nrow(df), -height, height) else 0
      df
    }
    model_scores <- add_y(model_scores, jitter_height)
    test_scores  <- add_y(test_scores,  jitter_height)
    centroids    <- add_y(centroids,    0)
    if (!is.null(old_seed)) assign(".Random.seed", old_seed, envir = globalenv())

    y_col   <- ".y"
    y_lab   <- NULL
    y_scale <- ggplot2::scale_y_continuous(
      breaks = seq_along(lvls), labels = lvls,
      limits = c(0.5, length(lvls) + 0.5))
  }

  aes_xy    <- ggplot2::aes(x = comp1, y = .data[[y_col]],
                            colour = .data[[color_var]])
  aes_plain <- ggplot2::aes(x = comp1, y = .data[[y_col]])

  # Centroid color: a darker step of the SAME hue as the class it marks, not a
  # value drawn from the shared discrete scale -- ggplot allows only one scale
  # per aesthetic, and model/test already claim "colour" for that scale. Passed
  # as a plain (non-aes) per-row vector, which bypasses the scale system
  # entirely and so cannot clash with it.
  centroid_colour <- darken_hex(color_palette, centroid_darken)[
    as.character(centroids[[color_var]])]

  p <- ggplot2::ggplot() +
    # Model group behind, translucent triangles
    ggplot2::geom_point(data = model_scores, aes_xy,
                        shape = 17, alpha = model_alpha, size = point_size) +
    # Test group in front, solid circles (shape 19 = geom_point's default,
    # so these points match the existing sPLS-DA scatters exactly)
    ggplot2::geom_point(data = test_scores, aes_xy,
                        shape = 19, size = point_size) +
    # Class centroids used to classify the test group
    ggplot2::geom_point(data = centroids, aes_plain, colour = centroid_colour,
                        shape = 4, size = centroid_size, stroke = centroid_stroke) +
    y_scale +
    ggplot2::scale_color_manual(values = color_palette) +
    ggplot2::labs(x = "Comp 1", y = y_lab, title = panel_title) +
    theme_sPLSDA()

  # Outlier labels, drawn from whichever frames actually carry the flag column.
  flagged <- do.call(rbind, lapply(list(model_scores, test_scores), function(df) {
    if (!outlier_col %in% names(df) || !label_col %in% names(df)) return(NULL)
    hit <- which(!is.na(df[[outlier_col]]) & df[[outlier_col]])
    if (!length(hit)) return(NULL)
    data.frame(comp1 = df$comp1[hit], .yy = df[[y_col]][hit],
               .label = as.character(df[[label_col]][hit]),
               stringsAsFactors = FALSE)
  }))

  if (!is.null(flagged) && nrow(flagged)) {
    p <- p + ggrepel::geom_text_repel(
      data = flagged,
      ggplot2::aes(x = comp1, y = .yy, label = .label),
      size = label_size, colour = "black", segment.size = 0.2,
      min.segment.length = 0, max.overlaps = Inf, show.legend = FALSE)
  }

  if (!is.null(panel_title)) {
    p <- p + ggplot2::theme(plot.title = ggplot2::element_text(
      size = ggplot2::rel(0.9), face = "plain", hjust = 0))
  }
  if (!include_legend) {
    p <- p + ggplot2::theme(legend.position = "none")
  }

  p
}


# =============================================================================
# 7. Cross-Validation
#    Used by: OW_imputation_sPCA_LDA.R, OW_dose_response.R
#
#    assign_folds_by_group()             — subject-grouped folds, k capped at the
#                                          subject count. Used by run_or_pipeline().
#    assign_folds_stratified_by_group()  — subject-grouped AND class-stratified,
#                                          k capped at the rarest class's subject
#                                          count. Used by kfold_splsda() and by
#                                          fit_pair_model_kfold().
#    loocv()            — binary sPLS-DA models (2 groups), leave-one-out
#    kfold_splsda()     — binary sPLS-DA models (2 groups), k-fold
#    loocv_multiclass() — multi-class sPLS-DA models (3+ groups)
#
# The two fold assigners are deliberately separate. The stratified one exists
# because kfold_splsda() caps k at the smallest treatment group, which on this
# project's mostly-unpaired mice can otherwise strand a whole class in one fold;
# the plain one is kept byte-identical so its callers' published numbers do not
# move. See assign_folds_stratified_by_group() for the full argument.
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
    theme_transparent_bg() +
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


#' Binary Classification Metrics from Pooled Predictions
#'
#' The single definition of what accuracy / specificity / recall / precision /
#' F-beta / BER mean in this project. Both cross-validation routes call it: the
#' within-model k-fold CV in \code{\link{kfold_splsda}} and the cross-model cells
#' in \code{cell_metrics()} (OW_imputation_sPCA_LDA.R), which previously computed
#' the same quantities by hand and via \code{caret::confusionMatrix()}
#' respectively. One implementation means the diagonal and off-diagonal of the
#' cross-group matrix are comparable by construction rather than by inspection.
#'
#' @param predicted Vector of predicted class labels.
#' @param actual Vector of true class labels, aligned to \code{predicted}.
#' @param reference_group Character. The positive class, used as the reference
#'   for recall, precision and F-beta. Indexed by NAME, never by position.
#' @param levels Character vector of the two class levels, or NULL to derive
#'   them from \code{actual}. Pass explicitly when a fold or cell might not
#'   observe both classes, so the confusion matrix keeps its shape.
#' @param beta Numeric. Weights recall relative to precision. Default 1 (F1).
#'
#' @return A list with \code{metrics} (a one-row data frame: accuracy,
#'   specificity, recall, precision, f_beta, ber) and \code{conf_mat} (the
#'   2 x 2 table, Predicted x Actual).
#'
#' @seealso \code{\link{kfold_splsda}}
#' @export
binary_metrics <- function(predicted, actual, reference_group,
                           levels = NULL, beta = 1) {

  group_levels <- if (is.null(levels)) base::levels(as.factor(actual)) else levels

  if (!reference_group %in% group_levels)
    stop("reference_group '", reference_group, "' is not one of the class levels: ",
         paste(group_levels, collapse = ", "), ".", call. = FALSE)

  other_group <- setdiff(group_levels, reference_group)
  if (length(other_group) != 1)
    stop("binary_metrics() supports exactly 2 classes. Found ",
         length(group_levels), ": ", paste(group_levels, collapse = ", "), ".",
         call. = FALSE)

  conf.mat <- table(
    Predicted = factor(predicted, levels = group_levels),
    Actual    = factor(actual,    levels = group_levels)
  )

  # Index by name, not position: a reference_group that is not the first factor
  # level would otherwise silently invert every metric.
  tp <- conf.mat[reference_group, reference_group]
  tn <- conf.mat[other_group,     other_group]
  fp <- conf.mat[reference_group, other_group]
  fn <- conf.mat[other_group,     reference_group]

  # A class absent from `actual` makes its rate 0/0. Return NA rather than NaN so
  # downstream aggregation with na.rm behaves, and so an empty cell is visible.
  safe_div   <- function(num, den) if (den > 0) num / den else NA_real_
  accuracy    <- safe_div(tp + tn, sum(conf.mat))
  recall      <- safe_div(tp, tp + fn)
  specificity <- safe_div(tn, tn + fp)
  precision   <- safe_div(tp, tp + fp)
  ber         <- if (is.na(recall) || is.na(specificity)) NA_real_ else
                   1 - (recall + specificity) / 2

  f_beta <- if (is.na(precision) || is.na(recall)) {
    NA_real_
  } else if (precision + recall > 0) {
    (1 + beta^2) * (precision * recall) / ((beta^2 * precision) + recall)
  } else {
    0
  }

  list(
    metrics = data.frame(
      accuracy    = accuracy,
      specificity = specificity,
      recall      = recall,
      precision   = precision,
      f_beta      = f_beta,
      ber         = ber
    ),
    conf_mat = conf.mat
  )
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
assign_folds_by_group <- function(group_vec, k_folds = 10L, seed = 127L) {
  groups <- unique(group_vec)
  k      <- min(k_folds, length(groups))

  set.seed(seed)
  shuffled    <- sample(groups)
  group_fold  <- stats::setNames(rep_len(seq_len(k), length(shuffled)), shuffled)

  unname(group_fold[match(group_vec, names(group_fold))])
}


#' Assign Class-Stratified Cross-Validation Folds at the Group (Subject) Level
#'
#' Subject-grouped folds that are additionally stratified by outcome class, and
#' whose fold count is capped by the size of the smallest class rather than by the
#' number of subjects. It merges the two fold-assignment patterns already in this
#' project: the class-stratified round-robin in \code{run_or_pipeline()}
#' (OW_dose_response.R) and the subject-level dealing in
#' \code{\link{assign_folds_by_group}}, which is left unchanged for its existing
#' callers.
#'
#' @section Why stratify:
#' \code{\link{assign_folds_by_group}} caps \code{k} at the number of unique
#' subjects and deals them without regard to class. In this project only 35 of 125
#' mice contribute both a baseline and a withdrawal observation -- four strains have
#' no paired mice at all -- so once \code{k} is capped at the smallest treatment
#' group (as low as 3), unstratified dealing can place every minority-class subject
#' in one fold, leaving that fold's TRAINING set with a single class.
#' \code{mixOmics::splsda()} cannot fit that, and under a fixed seed it is a
#' deterministic failure rather than an occasional one. A strain with a small,
#' lopsided split -- e.g. 3 Naive-only and 5 withdrawal-only mice at \code{k = 3}
#' -- is a worst case, where naive dealing puts all three Naive mice in one fold
#' with probability 2/choose(8,3), about 3.6\%.
#'
#' @section How subjects are dealt:
#' Subjects are grouped into strata by the \emph{set} of classes they contribute
#' (here: Naive-only, withdrawal-only, and both), the strata are visited in sorted
#' label order, and each stratum's shuffled subjects are dealt round-robin onto a
#' cursor \strong{shared across strata}. The shared cursor is what makes this
#' correct: dealing each stratum independently from fold 1 leaves high-numbered
#' folds empty whenever several strata are smaller than \code{k}. Because the cursor
#' fixes how many subjects each stratum sends to each fold, per-fold class
#' composition does not depend on \code{seed} at all -- only which subject lands
#' where does.
#'
#' @param group_vec Vector of subject ids (e.g. mouse_id), one per observation.
#' @param class_vec Vector of outcome class labels, one per observation, aligned by
#'   position to \code{group_vec}.
#' @param k_folds Integer. Requested number of folds. Capped at the number of
#'   distinct subjects contributing the least-represented class, and floored at 2.
#'   Default 10.
#' @param seed Integer. Random seed set before shuffling within strata. Default 42.
#' @param max_attempts Integer. How many times to re-shuffle with an incremented
#'   seed if a draw leaves a fold with an empty test set or a single-class training
#'   set. Default 100. On this project's data no attempt beyond the first is ever
#'   needed; the loop exists so infeasible data fails loudly here rather than as an
#'   opaque error inside mixOmics.
#'
#' @return A named list with \code{fold_ids} (integer, one per observation, same
#'   order as \code{group_vec}), \code{k} (folds actually used),
#'   \code{n_groups_smallest_class} (the cap), \code{n_groups}, and
#'   \code{fold_table} (a data frame of per-fold subject and per-class observation
#'   counts).
#'
#' @seealso \code{\link{assign_folds_by_group}}, \code{\link{kfold_splsda}}
#' @export
assign_folds_stratified_by_group <- function(group_vec, class_vec, k_folds = 10L,
                                             seed = 127L, max_attempts = 100L) {

  if (length(group_vec) != length(class_vec))
    stop("`group_vec` and `class_vec` must be the same length. Got ",
         length(group_vec), " and ", length(class_vec), ".", call. = FALSE)
  if (!length(group_vec))
    stop("`group_vec` is empty; nothing to assign.", call. = FALSE)

  group_chr <- as.character(group_vec)
  class_chr <- as.character(class_vec)
  classes   <- sort(unique(class_chr))

  if (length(classes) < 2)
    stop("Need at least 2 outcome classes to stratify; found ", length(classes),
         " ('", paste(classes, collapse = "', '"), "').", call. = FALSE)

  subjects <- unique(group_chr)

  # --- Fold count -----------------------------------------------------------
  # Cap at the number of distinct SUBJECTS carrying the rarest class, not the
  # number of observations in it. Folds are dealt per subject, so a class cannot
  # reach more folds than it has subjects. The two coincide whenever each subject
  # contributes at most one observation per class (true throughout this project),
  # so this does not move any current fold count -- it just does not silently
  # break if a subject ever contributes two sessions in one condition.
  subjects_per_class      <- vapply(classes,
                                    function(cl) length(unique(group_chr[class_chr == cl])),
                                    integer(1))
  n_groups_smallest_class <- min(subjects_per_class)
  k                       <- max(min(as.integer(k_folds), n_groups_smallest_class), 2L)

  if (k > length(subjects)) k <- length(subjects)
  if (k < 2L)
    stop("Cannot build at least 2 folds: the rarest class has only ",
         n_groups_smallest_class, " subject(s).", call. = FALSE)

  # --- Per-subject class signature -> stratum -------------------------------
  # Label each subject by the SET of classes it contributes, sorted so the label
  # does not depend on row order.
  subject_signature <- vapply(subjects, function(g) {
    paste(sort(unique(class_chr[group_chr == g])), collapse = "+")
  }, character(1))

  strata <- sort(unique(subject_signature))

  # --- Deal, validate, and re-shuffle only if a draw is unusable ------------
  for (attempt in seq_len(max(as.integer(max_attempts), 1L))) {
    set.seed(seed + attempt - 1L)

    subject_fold <- integer(0)
    cursor       <- 0L
    for (s in strata) {
      members <- sample(subjects[subject_signature == s])
      folds_s <- ((cursor + seq_along(members) - 1L) %% k) + 1L
      subject_fold <- c(subject_fold, stats::setNames(folds_s, members))
      cursor <- (cursor + length(members)) %% k
    }

    fold_ids <- unname(subject_fold[match(group_chr, names(subject_fold))])

    # Every fold must be usable: a non-empty test set, and a training set that
    # still contains every class (a single-class training set cannot be fitted).
    test_ok  <- all(vapply(seq_len(k), function(f) any(fold_ids == f), logical(1)))
    train_ok <- all(vapply(seq_len(k),
                           function(f) all(classes %in% class_chr[fold_ids != f]),
                           logical(1)))

    if (test_ok && train_ok) {
      fold_table <- data.frame(
        fold      = seq_len(k),
        n_subject = vapply(seq_len(k),
                           function(f) length(unique(group_chr[fold_ids == f])),
                           integer(1)),
        n_obs     = vapply(seq_len(k), function(f) sum(fold_ids == f), integer(1))
      )
      for (cl in classes) {
        fold_table[[paste0("n_", cl)]] <-
          vapply(seq_len(k), function(f) sum(fold_ids == f & class_chr == cl),
                 integer(1))
      }

      if (attempt > 1L)
        message("assign_folds_stratified_by_group(): usable split found on attempt ",
                attempt, " (seed ", seed + attempt - 1L, ").")

      return(list(
        fold_ids                = fold_ids,
        k                       = k,
        n_groups_smallest_class = n_groups_smallest_class,
        n_groups                = length(subjects),
        fold_table              = fold_table
      ))
    }
  }

  stop("Could not build ", k, " folds that keep every class in every training ",
       "set after ", max_attempts, " attempts. Subjects per class: ",
       paste(sprintf("%s=%d", classes, subjects_per_class), collapse = ", "),
       ". Lower k_folds, or pool this group with another.", call. = FALSE)
}


#' K-Fold Cross-Validation for 2-Group sPLS-DA
#'
#' Runs leakage-controlled k-fold cross-validation on a model fitted by
#' \code{\link{sPLSDA_by_group}}, and returns classification performance metrics
#' and a confusion matrix heatmap. For three or more outcome classes use
#' \code{\link{loocv_multiclass}}.
#'
#' Each fold refits the sPLS-DA with the parameters the tuning pass selected, on
#' features re-scaled from that fold's training rows only, and classifies the
#' held-out observations by centroid distance. Predictions are pooled across folds
#' into one confusion matrix, so every observation is predicted exactly once by a
#' model that never saw its mouse.
#'
#' @section What each fold inherits from the tuned model:
#' \itemize{
#'   \item \strong{keepX} comes from \code{model$keepX}. Cross-validating a sparse
#'     model with dense fold refits would report a different model than the one
#'     being published. A non-sparse model stores \code{rep(ncol(X), ncomp)}, so
#'     this is a no-op for it.
#'   \item \strong{ncomp} defaults to \code{splsda_fit$splsda_choice_ncomp}, the
#'     count cross-validation actually chose -- NOT \code{splsda_ncomp}, which
#'     \code{splsda_spec()} floors at \code{min_ncomp = 2} so the comp1 x comp2
#'     scatter can be drawn. Those differ for most models in this project, and
#'     scoring at the floored count reports a component the tuning rejected.
#'   \item \strong{Scaling is not inherited}, deliberately. \code{model$X} is
#'     z-scored on the full data, so refitting from it would let every fold's
#'     centering and scaling see its own held-out mice. Each fold instead re-derives
#'     center/SD from its training rows, as \code{run_or_pipeline()} does in
#'     OW_dose_response.R. This is why the function needs \code{X_raw} and takes
#'     the whole fit object rather than just the model.
#' }
#'
#' @section Fold structure:
#' Folds come from \code{\link{assign_folds_stratified_by_group}}: subject-grouped,
#' so a mouse's baseline and withdrawal rows never straddle train and test, and
#' class-stratified, with \code{k} capped at the number of mice carrying the rarest
#' class. \code{mixOmics::perf()} is not used because it accepts only an integer
#' fold count and cannot take custom folds.
#'
#' Features that are constant within a training fold get \code{sd = 1}, so they
#' centre to all-zero and earn a near-zero loading. mixOmics tolerates such columns
#' but emits \code{the standard deviation is zero} from \code{cor()} -- benign, and
#' expected on the smaller strain models.
#'
#' @param splsda_fit The list returned by \code{\link{sPLSDA_by_group}}. Must carry
#'   \code{model_sPLSDA}, \code{X_raw} and \code{splsda_choice_ncomp}; a bare
#'   \code{mixOmics::splsda} object is not enough and is rejected with a pointer to
#'   this argument.
#' @param reference_group Character. The positive class level in \code{model$Y}
#'   used as the reference when computing precision, recall, and F-beta.
#' @param group Vector of subject ids (e.g. mouse_id) aligned by position to the
#'   rows of \code{model$X} / \code{model$Y}. All observations sharing an id are
#'   kept in the same fold. If \code{NULL}, each observation is its own group
#'   (observation-level folds, which for paired data reintroduces the leakage this
#'   function exists to avoid).
#' @param k_folds Integer. Requested number of folds. Capped at the number of
#'   subjects carrying the least-represented class, and floored at 2. Default 10.
#' @param seed Integer. Random seed for fold assignment. Default 42.
#' @param ncomp Integer or NULL. Component to classify at. \code{NULL} (default)
#'   uses the tuned \code{splsda_choice_ncomp}; pass a value to override, e.g. for
#'   a sensitivity check.
#' @param beta Numeric. Beta parameter for the F-beta score weighting recall
#'   relative to precision. Default 1 (F1 score).
#'
#' @return A named list with \code{performance_summary} (one row: the pooled
#'   metrics, the across-fold spread, and the run's provenance),
#'   \code{fig_conf_matrix} (a ggplot2 confusion matrix tile plot),
#'   \code{fold_metrics} (per-fold counts, accuracy and BER) and
#'   \code{fold_assignment} (observation to subject to class to fold).
#'   \code{performance_summary} keeps \code{accuracy}, \code{specificity},
#'   \code{recall}, \code{precision} and \code{f_beta} as its first columns, so
#'   readers indexing those by name are unaffected.
#'
#' @seealso \code{\link{sPLSDA_by_group}},
#'   \code{\link{assign_folds_stratified_by_group}}, \code{\link{loocv_multiclass}}
#' @importFrom mixOmics splsda
#' @importFrom dplyr group_by mutate ungroup
#' @importFrom ggplot2 ggplot aes geom_tile geom_text annotate scale_fill_gradient
#'   labs theme_minimal theme element_blank element_text coord_equal
#'
#' @export
kfold_splsda <- function(splsda_fit, reference_group, group = NULL, k_folds = 10L,
                         seed = 127L, ncomp = NULL, beta = 1) {

  # --- Unpack the fit object -------------------------------------------------
  # A bare splsda object carries neither X_raw (needed to rescale per fold) nor
  # the tuned component count, so it cannot be cross-validated correctly here.
  if (inherits(splsda_fit, "mixo_splsda") || inherits(splsda_fit, "mixo_spls")) {
    stop("kfold_splsda() now takes the whole list returned by sPLSDA_by_group(), ",
         "not just its model_sPLSDA element: it needs X_raw to re-scale inside ",
         "each fold and splsda_choice_ncomp to score the tuned component. ",
         "Pass the fit object itself.", call. = FALSE)
  }
  missing_fields <- setdiff(c("model_sPLSDA", "X_raw", "splsda_choice_ncomp"),
                            names(splsda_fit))
  if (length(missing_fields))
    stop("`splsda_fit` is missing ", paste(missing_fields, collapse = ", "),
         ". Expected the list returned by sPLSDA_by_group().", call. = FALSE)

  model <- splsda_fit$model_sPLSDA
  X_raw <- as.data.frame(splsda_fit$X_raw)

  if (nrow(X_raw) != length(model$Y))
    stop("`X_raw` has ", nrow(X_raw), " rows but the model has ",
         length(model$Y), " observations.", call. = FALSE)
  if (!identical(colnames(X_raw), colnames(model$X)))
    stop("`X_raw` columns do not match the fitted model's features. ",
         "Both must come from the same prep_model_matrix() call.", call. = FALSE)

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

  # --- Resolve the component to classify at ---------------------------------
  # Default to what cross-validation chose, not what got fitted: splsda_ncomp is
  # floored at min_ncomp = 2 for the scatter plot, and for most models in this
  # project CV actually selected 1.
  max_ncomp <- model$ncomp[1]
  if (is.null(ncomp)) {
    ncomp <- splsda_fit$splsda_choice_ncomp
    if (is.null(ncomp) || is.na(ncomp)) {
      ncomp <- splsda_fit$splsda_ncomp
      message("No tuned component count available (tuning status: ",
              splsda_fit$splsda_tune_status %||% "unknown",
              "); scoring at the fitted ncomp = ", ncomp, ".")
    }
  }
  ncomp <- as.integer(ncomp)
  if (is.na(ncomp) || ncomp < 1 || ncomp > max_ncomp) {
    stop("ncomp must be between 1 and ", max_ncomp,
         " (the number of components in the fitted model). Got: ", ncomp, ".")
  }

  # keepX must be inherited from the fitted model, otherwise a sparse model would
  # be cross-validated by dense fold refits and the reported metrics would
  # describe a different model than the one being reported. A non-sparse model
  # stores keepX = rep(ncol(X), ncomp), so this is a no-op for it.
  fold_keepX <- model$keepX[seq_len(ncomp)]

  # --- Fold assignment -------------------------------------------------------
  # Subject-grouped so a mouse never straddles train/test, and class-stratified so
  # k can be capped at the rarest class without stranding it in one fold. See
  # assign_folds_stratified_by_group() for why the naive version is unsafe here.
  if (is.null(group)) group <- seq_along(model$Y)
  if (length(group) != length(model$Y)) {
    stop("`group` must have one entry per observation (length(model$Y) = ",
         length(model$Y), "). Got length ", length(group), ".")
  }

  actual_chr <- as.character(model$Y)
  folds      <- assign_folds_stratified_by_group(group, actual_chr,
                                                 k_folds = k_folds, seed = seed)
  fold_ids   <- folds$fold_ids

  message("Cross-validating '", splsda_fit$splsda_tune_status %||% "?",
          "' model at ncomp = ", ncomp, ", keepX = ",
          paste(fold_keepX, collapse = "/"), " over ", folds$k,
          " subject-grouped folds (requested ", k_folds, ", capped by ",
          folds$n_groups_smallest_class, " subjects in the rarest class).")

  # --- Refit and predict, one fold at a time --------------------------------
  predicted   <- character(length(fold_ids))
  fold_rows   <- vector("list", folds$k)

  for (f in seq_len(folds$k)) {
    test_idx  <- which(fold_ids == f)
    train_idx <- which(fold_ids != f)

    # Re-derive the z-scoring from TRAINING rows only, then apply it to both
    # sides. The feature set stays fixed from the full-data fit so every fold
    # sees identical predictors and keepX keeps meaning the same thing. A feature
    # that is constant within this training fold gets sd = 1: it centres to
    # all-zero and contributes nothing rather than dividing by zero.
    X_tr_raw  <- as.matrix(X_raw[train_idx, , drop = FALSE])
    tr_center <- colMeans(X_tr_raw)
    tr_sd     <- apply(X_tr_raw, 2, stats::sd)
    tr_sd[tr_sd == 0 | is.na(tr_sd)] <- 1

    X_tr <- scale(X_tr_raw, center = tr_center, scale = tr_sd)
    X_te <- scale(as.matrix(X_raw[test_idx, , drop = FALSE]),
                  center = tr_center, scale = tr_sd)

    fold_fit <- mixOmics::splsda(X_tr, model$Y[train_idx],
                                 ncomp = ncomp, keepX = fold_keepX)

    fold_pred <- predict(fold_fit, newdata = X_te)
    fold_hat  <- as.character(fold_pred$class$centroids.dist[, ncomp])
    predicted[test_idx] <- fold_hat

    # Per-fold accuracy and BER, from the same helper as the pooled metrics.
    # BER comes back NA when a class is absent from this fold's test set (its
    # recall is undefined) -- stratified folds make that rare, and the summary
    # aggregates with na.rm so it cannot poison the mean either way.
    fold_actual <- actual_chr[test_idx]
    fold_scored <- binary_metrics(fold_hat, fold_actual, reference_group,
                                  levels = group_levels, beta = beta)

    fold_rows[[f]] <- data.frame(
      fold       = f,
      n_subject  = length(unique(as.character(group)[test_idx])),
      n_obs      = length(test_idx),
      n_ref      = sum(fold_actual == reference_group),
      n_other    = sum(fold_actual == other_group),
      accuracy   = fold_scored$metrics$accuracy,
      ber        = fold_scored$metrics$ber
    )
  }

  fold_metrics <- do.call(rbind, fold_rows)

  predicted <- factor(predicted, levels = group_levels)
  actual    <- factor(actual_chr, levels = group_levels)

  # Pooled metrics come from binary_metrics(), the one definition shared with the
  # cross-model cells, so the diagonal and off-diagonal of the cross-group matrix
  # are comparable by construction. Its first five columns keep their original
  # names, so anything indexing this table by name is unaffected by the additions.
  scored   <- binary_metrics(predicted, actual, reference_group,
                             levels = group_levels, beta = beta)
  conf.mat <- scored$conf_mat
  print(conf.mat)

  performance_summary <- data.frame(
    scored$metrics,

    # Across-fold spread. Read it against n_obs per fold: at k = 3 a fold holds
    # 2-3 observations, so per-fold accuracy takes only a few discrete values and
    # its SD is coarse. Methods-table material, not a between-model comparison.
    accuracy_fold_mean = mean(fold_metrics$accuracy, na.rm = TRUE),
    accuracy_fold_sd   = stats::sd(fold_metrics$accuracy, na.rm = TRUE),
    ber_fold_mean      = mean(fold_metrics$ber, na.rm = TRUE),
    ber_fold_sd        = stats::sd(fold_metrics$ber, na.rm = TRUE),
    n_folds_scored     = sum(!is.na(fold_metrics$ber)),

    # Provenance: what was actually cross-validated, and how.
    k_folds_used            = folds$k,
    k_folds_requested       = as.integer(k_folds),
    n_obs                   = length(actual),
    n_groups                = folds$n_groups,
    n_groups_smallest_class = folds$n_groups_smallest_class,
    ncomp_scored            = ncomp,
    ncomp_fitted            = as.integer(max_ncomp),
    keepX_scored            = paste(fold_keepX, collapse = "/"),
    tune_status             = splsda_fit$splsda_tune_status %||% NA_character_,
    seed                    = as.integer(seed),
    stringsAsFactors        = FALSE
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
    theme_transparent_bg() +
    ggplot2::theme(
      legend.position = "none",
      panel.grid      = ggplot2::element_blank(),
      axis.text.y     = ggplot2::element_text(size = 18, angle = 90, hjust = 0.5),
      axis.text.x     = ggplot2::element_text(size = 18)
    ) +
    ggplot2::coord_equal()

  return(list(
    performance_summary = performance_summary,
    fig_conf_matrix     = p,
    # Per-fold detail and the raw assignment, for auditing a fold structure that
    # is no longer a plain "deal the mice into k piles".
    fold_metrics        = fold_metrics,
    fold_assignment     = data.frame(
      observation = seq_along(fold_ids),
      subject     = as.character(group),
      class       = actual_chr,
      fold        = fold_ids,
      predicted   = as.character(predicted),
      stringsAsFactors = FALSE
    )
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
    theme_transparent_bg() +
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
                                seed = 127L, conf_level = 0.95) {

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
#' For a proportional-odds CLM with logit link, draws one kernel density curve
#' per dose group — estimated from that group's observed eta values, not from
#' the distribution the model assumes — vertical dashed lines at each estimated
#' threshold, and a rug of individual observed eta values coloured by group.
#'
#' @param res Named list returned by \code{run_or_pipeline()}. Must contain:
#'   \code{or_scores}, \code{eta_scores}, \code{thresholds},
#'   \code{dose_levels}, \code{dose_labels}, \code{color_palette}.
#' @param n_pts Integer. Number of points used to draw each density curve; also
#'   \code{stats::density()}'s \code{n}. Default 400.
#' @param x_pad Numeric. Padding (in linear-predictor units) added to each
#'   side of the observed eta range. Sets the shared evaluation window passed to
#'   \code{stats::density()} as \code{from}/\code{to}. Default 1.5.
#' @param bw Numeric. Kernel bandwidth, in linear-predictor units. Fixed rather
#'   than data-driven on purpose — see the note below. Default 1.
#'
#' @return A \code{ggplot2} object.
#'
#' @section Bandwidth:
#' \code{bw} is a fixed number, never \code{"nrd0"}. The smallest dose groups
#' hold 4-6 mice and are tightly clustered, so Silverman's rule collapses:
#' DBA2J \code{10-50_1/day} (n = 4, SD 0.17) gets \code{bw.nrd0 = 0.054} and a
#' peak of 3.50 — fourteen times the y range of the other curves, and drawn
#' narrower than its own 0.9 stroke. A fixed bandwidth keeps every peak in the
#' 0.12-0.40 band across all models, so only the curve's \emph{shape} is
#' data-driven. Passing \code{bw} as a number also bypasses bandwidth selection
#' entirely, so \code{stats::density()} never hits its "need at least 2 points"
#' guard on a small group.
#'
#' @importFrom stats density
#' @importFrom ggplot2 ggplot aes geom_line geom_vline annotate geom_rug
#'   scale_color_manual labs theme_classic theme element_text
#'
#' @export
plot_or_latent_diagram <- function(res, n_pts = 400L, x_pad = 1.5, bw = 1) {

  dose_levels <- res$dose_levels
  dose_labels <- res$dose_labels
  thresholds  <- res$thresholds
  eta_vec     <- res$eta_scores
  or_scores   <- res$or_scores
  pal         <- res$color_palette

  x_lo  <- min(eta_vec) - x_pad
  x_hi  <- max(eta_vec) + x_pad
  x_seq <- seq(x_lo, x_hi, length.out = n_pts)

  # Every group is evaluated on the one shared grid x_seq (via from/to/n), so
  # each curve spans the whole padded panel instead of stopping at its own
  # support -- density()'s default window is min(x) - 3*bw to max(x) + 3*bw,
  # which would end the curves mid-panel. Scores come from or_scores$eta_score,
  # the same vector geom_rug() draws below, so curve and rug cannot drift.
  dens_df <- do.call(rbind, lapply(dose_levels, function(grp) {
    data.frame(
      x    = x_seq,
      y    = stats::density(or_scores$eta_score[or_scores$dose == grp],
                            bw = bw, from = x_lo, to = x_hi, n = n_pts)$y,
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
    theme_transparent_bg() +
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
# resizebox = TRUE additionally requires \usepackage{graphicx},
# longtable = TRUE requires \usepackage{longtable}, and landscape = TRUE
# requires \usepackage{pdflscape}.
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
#'   block. Default FALSE. Cannot be combined with \code{longtable}.
#' @param align Column specification string, e.g. \code{"lcccc"}. Default NULL
#'   centres every column.
#' @param na_text String substituted for \code{NA} cells. Default "NA".
#' @param longtable Logical. Emit a \code{longtable} instead of a
#'   \code{table}+\code{tabular} float, so a table longer than a page breaks
#'   across pages with its header repeated. Default FALSE.
#' @param font_size String naming a LaTeX size macro without the backslash,
#'   e.g. \code{"scriptsize"}; the table is wrapped in a group that applies it.
#'   Default NULL leaves the surrounding size alone.
#' @param landscape Logical. Wrap the table in \code{\\begin{landscape}} so a
#'   table too wide for the text block gets the long side of the page. Default
#'   FALSE; TRUE requires \code{\\usepackage{pdflscape}}.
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
                        na_text       = "NA",
                        longtable     = FALSE,
                        font_size     = NULL,
                        landscape     = FALSE) {
  # \resizebox takes a box, and a longtable is not one -- it is a sequence of
  # page-breakable rows. Wrapping one in the other does not shrink the table, it
  # fails to compile. Shrink a longtable with font_size instead.
  if (longtable && resizebox) {
    stop("resizebox = TRUE cannot be combined with longtable = TRUE; ",
         "use font_size to shrink a longtable")
  }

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

  colspec    <- if (is.null(align)) strrep("c", ncol(df)) else align
  header_row <- paste(paste(header, collapse = " & "), "\\\\")

  out <- if (longtable) {
    # A longtable is not a float, so there is no \begin{table}[htbp] and no
    # \centering -- putting one inside a float is exactly what stops it breaking
    # across pages. The caption lives inside the environment instead, and the
    # header block is repeated: \endfirsthead for page one, \endhead for every
    # page after it. \caption[]{} on the repeat keeps the continuation out of
    # the list of tables.
    head_block <- c("\\toprule", header_row, "\\midrule")
    c(
      "\\rowcolors{2}{gray!15}{white}",
      paste0("\\begin{longtable}{", colspec, "}"),
      paste0("\\caption{", caption, "}\\label{", label, "}\\\\"),
      head_block,
      "\\endfirsthead",
      paste0("\\caption[]{", caption, " (continued)}\\\\"),
      head_block,
      "\\endhead",
      "\\midrule",
      paste0("\\multicolumn{", ncol(df),
             "}{r}{\\emph{Continued on next page}}\\\\"),
      "\\endfoot",
      "\\bottomrule",
      "\\endlastfoot",
      body,
      "\\end{longtable}"
    )
  } else {
    tabular <- c(
      paste0("\\begin{tabular}{", colspec, "}"),
      "\\toprule",
      header_row,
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

  # Grouped rather than a bare \scriptsize so the size change cannot leak into
  # the text following the pasted block.
  if (!is.null(font_size)) {
    out <- c(paste0("\\begingroup\\", font_size), out, "\\endgroup")
  }
  # Outside the size group, since landscape starts a new page and the size
  # should apply to the table rather than to the page break.
  if (landscape) {
    out <- c("\\begin{landscape}", out, "\\end{landscape}")
  }
  out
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


# =============================================================================
# 11. Heritability
#     Used by: OW_strain_delta_figs.R
#
# Broad-sense heritability (H^2) across a panel of inbred strains. Mice within
# an inbred strain are genetically identical, so variance BETWEEN strain means
# estimates genetic variance (V_G) and variance WITHIN a strain estimates
# environmental/residual variance (V_E). H^2 = V_G / (V_G + V_E).
#
# Two estimators:
#   fit_h2_icc()          -- intraclass correlation coefficient (ICC) of a
#                            single per-mouse outcome (e.g. a delta score).
#   fit_h2_delta_mixed()  -- H^2 of the withdrawal-minus-baseline change,
#                            estimated from the raw baseline and withdrawal
#                            sessions without first forming per-mouse deltas.
#                            Use this when many mice were recorded in only one
#                            session (see the function's notes).
#
# Both fit by REML with lme4 and return the same one-row tibble, so their rows
# can be bound into one table.
# =============================================================================

#' Boundary-Corrected Likelihood-Ratio Test for a Variance Component
#'
#' Tests H0: V_G = 0. A variance cannot be negative, so under H0 the true
#' value sits on the edge of the parameter space and the usual chi-squared
#' reference is wrong (too conservative). The correct null is a 50:50 mixture
#' of chi-squared distributions with \code{df_drop - 1} and \code{df_drop}
#' degrees of freedom (Self & Liang 1987; Stram & Lee 1994):
#'   \itemize{
#'     \item drop one variance (df_drop = 1): 0.5*chi2_0 + 0.5*chi2_1, i.e. the
#'       naive p-value halved;
#'     \item drop a slope variance plus its covariance with the intercept
#'       (df_drop = 2): 0.5*chi2_1 + 0.5*chi2_2.
#'   }
#' Both models must have identical fixed effects, because the comparison uses
#' REML log-likelihoods and those are only comparable when the fixed effects
#' match.
#'
#' @param ll_full,ll_reduced REML log-likelihoods of the full and reduced model.
#' @param df_drop Integer. Number of covariance parameters removed (1 or 2).
#' @return p-value.
#' @keywords internal
.h2_boundary_lrt <- function(ll_full, ll_reduced, df_drop) {
  stat <- max(0, 2 * (as.numeric(ll_full) - as.numeric(ll_reduced)))
  p_hi <- stats::pchisq(stat, df = df_drop, lower.tail = FALSE)
  # chi2_0 is a point mass at zero, so its tail probability is 0 for stat > 0.
  p_lo <- if (df_drop > 1) stats::pchisq(stat, df = df_drop - 1, lower.tail = FALSE) else 0
  0.5 * p_hi + 0.5 * p_lo
}

#' Percentile Bootstrap CI for H^2 from a Fitted lme4 Model
#'
#' Parametric bootstrap: simulate \code{nsim} new data sets from the fitted
#' model, with fresh random effects each time (\code{use.u = FALSE}). Refit
#' each one and recompute H^2. This propagates uncertainty in the variance
#' components, which is large with only 5-8 strains; Wald intervals on a
#' variance near zero are not usable. Singular refits (V_G = 0, so H^2 = 0)
#' are kept, because they are part of the sampling distribution. Dropping
#' them would push the interval upward.
#'
#' @param fit A \code{merMod}.
#' @param h2_fun Function(fit) -> numeric scalar H^2.
#' @param nsim Integer. Bootstrap replicates.
#' @param seed Integer. Passed to \code{bootMer()}.
#' @param conf_level Numeric coverage. Default 0.95.
#' @return Numeric length-2 vector (lower, upper); NA when nsim = 0.
#' @keywords internal
.h2_boot_ci <- function(fit, h2_fun, nsim, seed, conf_level = 0.95) {
  if (nsim <= 0) return(c(NA_real_, NA_real_))
  # Refits warn "boundary (singular) fit" whenever a replicate draws V_G ~ 0.
  # That is expected here and not an error, so silence it.
  bt <- suppressWarnings(suppressMessages(
    lme4::bootMer(fit, FUN = h2_fun, nsim = nsim, seed = seed,
                  type = "parametric", use.u = FALSE)
  ))
  a <- (1 - conf_level) / 2
  stats::quantile(bt$t[, 1], probs = c(a, 1 - a), na.rm = TRUE, names = FALSE)
}

#' Broad-Sense Heritability as an Intraclass Correlation (ICC)
#'
#' Fits \code{y ~ 1 + (1 | strain)} by REML. The ICC is the share of total
#' variance that lies between strains:
#'
#'   H^2 = sigma^2_strain / (sigma^2_strain + sigma^2_residual).
#'
#' REML gives the same estimate as the one-way ANOVA formula on balanced data,
#' but unlike that formula it handles unequal strain sizes without the
#' n_0 approximation, and it never returns a negative variance.
#'
#' The outcome is z-scored before fitting. H^2 does not depend on units, and
#' z-scoring keeps lme4's optimiser well conditioned when a raw outcome is in
#' the 10^4-10^5 range, as locomotion in cm is. Variance components are scaled
#' back to the original units before they are returned.
#'
#' @param df Data frame, one row per mouse.
#' @param outcome String. Column name of the outcome.
#' @param group String. Grouping (strain) column. Default "strain".
#' @param nsim Integer. Parametric bootstrap replicates for the CI. 0 skips it.
#' @param seed Integer. Bootstrap seed. Default 42.
#'
#' @return One-row tibble: n_strains, n_mice, var_G, var_E, H2, H2_lo, H2_hi,
#'   p_strain, singular, re_structure.
#'
#' @export
fit_h2_icc <- function(df, outcome, group = "strain", nsim = 1000L, seed = 42L) {
  d <- data.frame(y = df[[outcome]], g = factor(df[[group]]))
  d <- d[stats::complete.cases(d), , drop = FALSE]
  y_sd <- stats::sd(d$y)
  d$y  <- (d$y - mean(d$y)) / y_sd

  fit <- lme4::lmer(y ~ 1 + (1 | g), data = d, REML = TRUE)

  h2_of <- function(m) {
    vc <- as.data.frame(lme4::VarCorr(m))
    vg <- vc$vcov[vc$grp == "g"]
    ve <- vc$vcov[vc$grp == "Residual"]
    vg / (vg + ve)
  }
  vc <- as.data.frame(lme4::VarCorr(fit))
  vg <- vc$vcov[vc$grp == "g"]
  ve <- vc$vcov[vc$grp == "Residual"]

  # Reduced model: no strain term. An lm() REML log-likelihood is comparable to
  # the lmer() one because the fixed effects (intercept only) are identical.
  ll_red <- stats::logLik(stats::lm(y ~ 1, data = d), REML = TRUE)
  p      <- .h2_boundary_lrt(stats::logLik(fit), ll_red, df_drop = 1)

  ci <- .h2_boot_ci(fit, h2_of, nsim, seed)

  tibble::tibble(
    n_strains    = nlevels(droplevels(d$g)),
    n_mice       = nrow(d),
    var_G        = vg * y_sd^2,
    var_E        = ve * y_sd^2,
    H2           = vg / (vg + ve),
    H2_lo        = ci[1],
    H2_hi        = ci[2],
    p_strain     = p,
    singular     = lme4::isSingular(fit),
    re_structure = "(1 | strain)"
  )
}

#' Heritability of a Withdrawal Delta from Unpaired Session Data
#'
#' Estimates H^2 of the per-mouse change (withdrawal - baseline) WITHOUT first
#' forming per-mouse deltas. Use this when many mice were recorded in only one
#' session. Filling the missing session with a group median before subtracting
#' takes away that session's variance, so within-strain variance shrinks and an
#' ICC on such deltas is biased upward.
#'
#' Model, fitted by REML to every observed session (one row per mouse x session):
#'
#'   y ~ wd + sex + (1 + wd | strain) + (1 | mouse_id)
#'
#' \describe{
#'   \item{\code{wd}}{0 = baseline (Naive), 1 = withdrawal. Its fixed effect is
#'     the panel-average withdrawal response.}
#'   \item{\code{sex}}{Fixed covariate. Sex is unevenly spread across strains
#'     (e.g. NOD/ShiLtJ is all male), so leaving it out would let sex
#'     differences inflate the strain variance.}
#'   \item{\code{(1 | strain)}}{Strain differences in baseline level. Not the
#'     target.}
#'   \item{\code{(wd | strain)} slope}{Strain differences in the withdrawal
#'     RESPONSE. Its variance, sigma^2_slope, is the genetic variance of the
#'     delta: V_G(delta).}
#'   \item{\code{(1 | mouse_id)}}{A mouse's own persistent offset, shared by
#'     both of its sessions. It is identified only by mice recorded in both
#'     sessions. Without it, the residual would absorb stable between-mouse
#'     differences.}
#' }
#'
#' Within-strain variance of a delta. A delta for mouse m is
#'   (u_m + e_W) - (u_m + e_B) = e_W - e_B.
#' The mouse offset u_m cancels and two independent residuals remain, so
#'   V_E(delta) = 2 sigma^2_residual
#' and
#'   H^2(delta) = sigma^2_slope / (sigma^2_slope + 2 sigma^2_residual).
#' This is the H^2 that a fully paired experiment would estimate.
#'
#' Random-effect structure fallback. With only 7-8 strains, the 2 x 2 strain
#' covariance (intercept variance, slope variance, correlation) is often
#' estimated at a boundary, such as a correlation of +/-1. When the correlated
#' fit is singular, the model is refitted as \code{(1 + wd || strain)}, which
#' drops the correlation. sigma^2_slope is still estimated, and the returned
#' \code{re_structure} records which form was used.
#'
#' Significance. The model is compared with one that has no strain slope,
#' \code{(1 | strain) + (1 | mouse_id)}, using the boundary-corrected LRT in
#' \code{.h2_boundary_lrt()}. Dropping the slope removes two parameters
#' (variance and correlation) in the correlated model, and one in the
#' uncorrelated model.
#'
#' The outcome is z-scored before fitting (see \code{fit_h2_icc()}). var_G and
#' var_E are returned in squared original units, with var_E = 2 sigma^2_residual.
#'
#' @param df Data frame, one row per mouse x session, with columns mouse_id,
#'   strain, sex, tx and the outcome.
#' @param outcome String. Outcome column name.
#' @param baseline_level String. Value of \code{tx} that marks baseline.
#'   Default "Naive".
#' @param nsim,seed As in \code{fit_h2_icc()}.
#'
#' @return One-row tibble with the same columns as \code{fit_h2_icc()}.
#'
#' @export
fit_h2_delta_mixed <- function(df, outcome, baseline_level = "Naive",
                               nsim = 1000L, seed = 42L) {
  d <- data.frame(
    y        = df[[outcome]],
    wd       = as.integer(df[["tx"]] != baseline_level),
    sex      = factor(df[["sex"]]),
    strain   = factor(df[["strain"]]),
    mouse_id = factor(df[["mouse_id"]])
  )
  d <- d[stats::complete.cases(d), , drop = FALSE]
  y_sd <- stats::sd(d$y)
  d$y  <- (d$y - mean(d$y)) / y_sd

  # bobyqa is more reliable than the default nloptwrap on these small
  # random-slope problems. It returns the same optimum and has fewer spurious
  # convergence warnings. The control is written inline in each call, not held
  # in a local variable: bootMer() re-evaluates the call's control argument
  # outside this function, where a local variable would not exist.
  fit_corr <- function(dd) lme4::lmer(y ~ wd + sex + (1 + wd | strain) + (1 | mouse_id),
                                      data = dd, REML = TRUE, control = lme4::lmerControl(optimizer = "bobyqa"))
  fit_uncorr <- function(dd) lme4::lmer(y ~ wd + sex + (1 + wd || strain) + (1 | mouse_id),
                                        data = dd, REML = TRUE, control = lme4::lmerControl(optimizer = "bobyqa"))

  # A singular correlated fit is expected and handled by the fallback below,
  # so its "boundary (singular) fit" message is not useful to the user.
  fit <- suppressMessages(fit_corr(d))
  re_structure <- "(1 + wd | strain) + (1 | mouse_id)"
  df_drop <- 2
  if (lme4::isSingular(fit)) {
    fit <- fit_uncorr(d)
    re_structure <- "(1 + wd || strain) + (1 | mouse_id)"
    df_drop <- 1
  }

  # Pull sigma^2_slope and sigma^2_residual out of VarCorr. With the || form,
  # lme4 names the slope term's group "strain.1", so match on the prefix.
  comps <- function(m) {
    vc <- as.data.frame(lme4::VarCorr(m))
    c(slope = vc$vcov[grepl("^strain", vc$grp) & vc$var1 == "wd" & is.na(vc$var2)],
      resid = vc$vcov[vc$grp == "Residual"])
  }
  h2_of <- function(m) {
    v <- comps(m)
    v[["slope"]] / (v[["slope"]] + 2 * v[["resid"]])
  }
  v  <- comps(fit)
  vg <- v[["slope"]]
  ve <- 2 * v[["resid"]]

  # Reduced model: same fixed effects, no strain slope.
  red <- lme4::lmer(y ~ wd + sex + (1 | strain) + (1 | mouse_id),
                    data = d, REML = TRUE, control = lme4::lmerControl(optimizer = "bobyqa"))
  p   <- .h2_boundary_lrt(stats::logLik(fit), stats::logLik(red), df_drop = df_drop)

  ci <- .h2_boot_ci(fit, h2_of, nsim, seed)

  tibble::tibble(
    n_strains    = nlevels(droplevels(d$strain)),
    n_mice       = nlevels(droplevels(d$mouse_id)),
    var_G        = vg * y_sd^2,
    var_E        = ve * y_sd^2,
    H2           = vg / (vg + ve),
    H2_lo        = ci[1],
    H2_hi        = ci[2],
    p_strain     = p,
    singular     = lme4::isSingular(fit),
    re_structure = re_structure
  )
}
