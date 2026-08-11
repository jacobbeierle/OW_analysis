# OW_strain_delta_figs.R
# Generates strain-level delta phenotype figures for the opioid withdrawal preprint.
#
# Workflow:
#   1. Survey plots  — identify the top 100 most variable / most consistent features
#                      across strains (large facet PDFs used for feature selection)
#   2. Publication figures — fixed-panel PDFs for the 6 features selected for the paper
#   3. Statistics   — Kruskal-Wallis tests confirming strain effects on each measure


# =============================================================================
# Setup
# =============================================================================

library(tidyverse)
library(grid)
library(RColorBrewer)

setwd("C:/Users/beierj/OneDrive - The Jackson Laboratory/Desktop/OW_preprint_analysis/")

source("src/utils.R")


# =============================================================================
# Data Import
# =============================================================================

# Delta scores: per-mouse change from baseline (withdrawal - naive), already
# imputed and completed across all timepoints.
data.nextflow_delta <- read.csv("results/all_mouse_imputed_completed_deltas.csv")
data.nextflow <- read.csv("results/all_mice_imputed.csv")

# =============================================================================
# Survey Plot 1: Top 100 Features by Cross-Strain Variance
# =============================================================================

# Z-score features before averaging so that differences in physical units do not
# drive feature ranking. Compute per-strain mean, then rank by max - min across
# strains to find features that discriminate strains most strongly.
strain_avg_deltas <- cbind(data.nextflow_delta[2], scale(data.nextflow_delta[-c(1:3)])) %>%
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

# Facet survey — one panel per feature, 20 columns wide. Exported as a tall PDF
# for visual inspection and feature selection.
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


# =============================================================================
# Survey Plot 2: Top 100 Features by Directional Consistency Across Strains
# =============================================================================

# Retain features where >70% of strains change in the same direction after
# withdrawal, then rank by signal-to-noise ratio. This captures phenotypes that
# are reliably altered even if the magnitude differs across strains.
high_consistency_wd_features <- select_consistent_features(data.nextflow_delta) %>%
  filter(
    feature != "mouse_id",
    directional_consistency > .7
  ) %>%
  arrange(desc(signal_to_noise)) %>%
  slice_max(signal_to_noise, n = 100)

# Facet survey using the same layout as Survey Plot 1.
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


# =============================================================================
# Publication Figures: Individual Feature Plots
# =============================================================================

# plot_delta() builds a single-feature summary bar plot with jittered individual
# points and saves it as a fixed-panel PDF. Panel dimensions are kept constant
# across all figures so they align in the manuscript layout.
#
# Arguments:
#   df        — data frame containing the feature and a "strain" column
#   yaxis     — column name of the feature to plot (also used as the output filename)
#   yaxis_lab — display label for the y-axis (supports bquote expressions)
#   x_axis    — grouping variable for the x-axis; defaults to "strain"
#   width     — panel width in inches (default 1.25)
#   height    — panel height in inches (default 2.5)
plot_delta <- function(df, yaxis, yaxis_lab = NULL, x_axis = "strain", width = 1.25, height = 2.5) {
  p1 <- df %>%
    ggplot(aes(x = .data[[x_axis]], y = .data[[yaxis]],
               group = .data[["strain"]], fill = .data[["strain"]])) +
    stat_summary(geom = "col") +
    geom_jitter(height = 0, width = 0.15, alpha = .3) +
    stat_summary(geom = "errorbar", width = 0.5) +
    labs(y = bquote(bold(Delta ~ .(yaxis_lab))),
         x = NULL) +
    scale_fill_manual(values = strain_delta.colors) +
    theme_strain_deltas() +
    theme(strip.text = element_text(size = rel(1.3), face = "bold"))

  print_fixed_panel_size(p1,
                         paste0("results/preprint_figures/strain_deltas/", yaxis, ".pdf"),
                         width = width, height = height)
}

# Locomotion is converted from cm to metres before plotting.
data.nextflow_delta.loco <- data.nextflow_delta %>%
  mutate(bin_sum_30_locomotion_distance_cm_threshold = bin_sum_30_locomotion_distance_cm_threshold / 100)

# --- Generate one PDF per selected phenotype ---

#freezing
plot_delta(data.nextflow_delta, "bin_sum_30_freezing_time_secs", "Freezing time (min)")

#jumping
plot_delta(data.nextflow_delta, "bin_sum_30_jumping_bout_behavior", "Jumping bouts")

#locomotion
plot_delta(data.nextflow_delta.loco, "bin_sum_30_locomotion_distance_cm_threshold", "Locomotion (m)")

plot_delta(data.nextflow_delta, "bin_sum_30_sap_bout_behavior", "Stretch attend bouts")

#rearing
plot_delta(data.nextflow_delta, "bin_sum_30_rearing_supported_bout_behavior", "Supported rearing bouts")

plot_delta(data.nextflow_delta, "bin_sum_30_wall_facing_time_secs", "Wall facing (sec)")

#Speed
#plot_delta(data.nextflow_delta, "speed_variance_30m", "Speed Variance")


# =============================================================================
# Publication Figures (no jitter): Individual Feature Plots
# =============================================================================

# Identical to plot_delta() but with the geom_jitter layer of individual points
# removed. Output filenames get a "_nojitter" suffix so they do not overwrite
# the jittered versions.
plot_delta_nojitter <- function(df, yaxis, yaxis_lab = NULL, x_axis = "strain", width = 1.25, height = 2.5) {
  p1 <- df %>%
    ggplot(aes(x = .data[[x_axis]], y = .data[[yaxis]],
               group = .data[["strain"]], fill = .data[["strain"]])) +
    stat_summary(geom = "col") +
    stat_summary(geom = "errorbar", width = 0.5) +
    labs(y = bquote(bold(Delta ~ .(yaxis_lab))),
         x = NULL) +
    scale_fill_manual(values = strain_delta.colors) +
    theme_strain_deltas() +
    theme(strip.text = element_text(size = rel(1.3), face = "bold"))

  print_fixed_panel_size(p1,
                         paste0("results/preprint_figures/strain_deltas/", yaxis, "_nojitter.pdf"),
                         width = width, height = height)
}

# --- Generate one no-jitter PDF per selected phenotype ---

#freezing
plot_delta_nojitter(data.nextflow_delta, "bin_sum_30_freezing_time_secs", "Freezing time (min)")

#jumping
plot_delta_nojitter(data.nextflow_delta, "bin_sum_30_jumping_bout_behavior", "Jumping bouts")

#locomotion
plot_delta_nojitter(data.nextflow_delta.loco, "bin_sum_30_locomotion_distance_cm_threshold", "Locomotion (m)")

plot_delta_nojitter(data.nextflow_delta, "bin_sum_30_sap_bout_behavior", "Stretch attend bouts")

#rearing
plot_delta_nojitter(data.nextflow_delta, "bin_sum_30_rearing_supported_bout_behavior", "Supported rearing bouts")

plot_delta_nojitter(data.nextflow_delta, "bin_sum_30_wall_facing_time_secs", "Wall facing (sec)")

#Speed
#plot_delta_nojitter(data.nextflow_delta, "speed_variance_30m", "Speed Variance")


# =============================================================================
# Statistics: Strain Effects on Individual Measures
# =============================================================================

# delta_stats() fits a linear model and tests residual normality (Shapiro-Wilk).
# Returns a one-way ANOVA if residuals are normal (p > 0.05), otherwise returns
# a non-parametric Kruskal-Wallis test.
delta_stats <- function(outcome, factor) {
  model <- lm(outcome ~ factor)
  if (0.05 < shapiro.test(residuals(model))[["p.value"]]) {
    return(list(shapiro.test(residuals(model)), summary(aov(model))))
  } else {
    return(list(shapiro.test(residuals(model)), kruskal.test(outcome ~ factor)))
  }
}

# None of these are normally distributed — Kruskal-Wallis results apply.
jumping_stats <- delta_stats(data.nextflow_delta$bin_sum_30_jumping_bout_behavior,             data.nextflow_delta$strain)
freezing_stats <- delta_stats(data.nextflow_delta$bin_sum_30_freezing_time_secs,                data.nextflow_delta$strain)
loco_stats <- delta_stats(data.nextflow_delta$bin_sum_30_locomotion_distance_cm_threshold,  data.nextflow_delta$strain)
sap_stats <- delta_stats(data.nextflow_delta$bin_sum_30_sap_bout_behavior,                 data.nextflow_delta$strain)
wallfacing_stats <- delta_stats(data.nextflow_delta$bin_sum_30_wall_facing_time_secs,             data.nextflow_delta$strain)
rearing_stats <- delta_stats(data.nextflow_delta$bin_sum_30_rearing_supported_bout_behavior,   data.nextflow_delta$strain)


# Phenotype label paired with its own test object, so the row label and the
# statistics on that row cannot drift apart. (They previously did: the label
# order ran ... sap, rearing, wall_facing while every statistic column ran
# ... sap, wallfacing, rearing, which swapped the last two rows' labels.)
kw_results <- list(
  bin_sum_30_jumping_bout_behavior            = jumping_stats,
  bin_sum_30_freezing_time_secs               = freezing_stats,
  bin_sum_30_locomotion_distance_cm_threshold = loco_stats,
  bin_sum_30_sap_bout_behavior                = sap_stats,
  bin_sum_30_wall_facing_time_secs            = wallfacing_stats,
  bin_sum_30_rearing_supported_bout_behavior  = rearing_stats
)

pull_stat <- function(f, type) vapply(kw_results, f, type, USE.NAMES = FALSE)

# Named delta_stats_table, not delta_stats: the latter is the test function above,
# and rebinding it here would destroy it — re-running the six calls at lines 241-246
# on their own would then fail with "could not find function". Matches the
# delta_stats_headers / delta_stats_formats naming of its siblings below.
delta_stats_table <- data.frame(
  `Phenotype`          = names(kw_results),
  `Shapiro-Wilk p-val` = pull_stat(function(s) s[[1]][["p.value"]], numeric(1)),
  `Test`               = pull_stat(function(s) s[[2]][["method"]], character(1)),
  `Chi Squared`        = pull_stat(function(s) s[[2]][["statistic"]][["Kruskal-Wallis chi-squared"]], numeric(1)),
  `df`                 = pull_stat(function(s) s[[2]][["parameter"]][["df"]], numeric(1)),
  `Effect of Strain`   = pull_stat(function(s) s[[2]][["p.value"]], numeric(1))
)

write_csv(delta_stats_table, "results/preprint_figures/tables/delta_phenotype_stats.csv")

# --- Same table as copy-paste ready LaTeX (utils.R §10) ---

# data.frame() mangles the backtick-quoted names above into syntactically valid
# ones, so the map keys are the mangled forms. Values are literal LaTeX, which
# is how $\chi^2$ reaches the header unescaped.
delta_stats_headers <- c(
  Phenotype          = "Phenotype",
  Shapiro.Wilk.p.val = "Shapiro-Wilk p-val",
  Test               = "Test",
  Chi.Squared        = "$\\chi^2$",
  df                 = "df",
  Effect.of.Strain   = "Effect of strain"
)

delta_stats_formats <- list(
  Shapiro.Wilk.p.val = latex_sci,
  # kruskal.test() reports "Kruskal-Wallis rank sum test"; the table only needs
  # the test name.
  Test               = function(x) sub(" rank sum test$", "", x),
  Chi.Squared        = latex_round,
  df                 = function(x) latex_round(x, 0),
  Effect.of.Strain   = latex_sci
)

# resizebox because the phenotype names make this table wider than the text block.
write_latex_table(delta_stats_table,
                  "results/preprint_figures/tables/delta_phenotype_stats.txt",
                  caption       = "Significance testing for effect of strain in individual phenotypes",
                  label         = "tab:pvals",
                  header_labels = delta_stats_headers,
                  col_format    = delta_stats_formats,
                  resizebox     = TRUE)



# =============================================================================
# Publication Figures: Individual Feature Plots
# =============================================================================

# plot_delta() builds a single-feature summary bar plot with jittered individual
# points and saves it as a fixed-panel PDF. Panel dimensions are kept constant
# across all figures so they align in the manuscript layout.
#
# Arguments:
#   df        — data frame containing the feature and a "strain" column
#   yaxis     — column name of the feature to plot (also used as the output filename)
#   yaxis_lab — display label for the y-axis (supports bquote expressions)
#   x_axis    — grouping variable for the x-axis; defaults to "strain"
#   width     — panel width in inches (default 1.25)
#   height    — panel height in inches (default 2.5)
plot_baseline <- function(df, yaxis, yaxis_lab = NULL, x_axis = "strain", width = 1.25, height = 2.5) {
  p1 <- df %>%
    ggplot(aes(x = .data[[x_axis]], y = .data[[yaxis]],
               group = .data[["strain"]], fill = .data[["strain"]])) +
    stat_summary(geom = "col") +
    geom_jitter(height = 0, width = 0.15, alpha = .3) +
    stat_summary(geom = "errorbar", width = 0.5) +
    labs(y = bquote(bold(~ .(yaxis_lab))),
         x = NULL) +
    scale_fill_manual(values = strain_delta.colors) +
    theme_strain_deltas() +
    theme(strip.text = element_text(size = rel(1.3), face = "bold"))
  
  print_fixed_panel_size(p1,
                         paste0("results/preprint_figures/strain_deltas/", yaxis, "_baseline_behavior.pdf"),
                         width = .75, height = height)
}

# Locomotion is converted from cm to metres before plotting.
data.nextflow.loco <- data.nextflow %>%
  mutate(bin_sum_30_locomotion_distance_cm_threshold = bin_sum_30_locomotion_distance_cm_threshold / 100)

# --- Generate one PDF per selected phenotype ---

#locomotion
plot_baseline(data.nextflow.loco |> filter(tx == "Naive"), "bin_sum_30_locomotion_distance_cm_threshold", "Locomotion (m)")

