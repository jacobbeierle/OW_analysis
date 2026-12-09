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
    width = 20, height = 70, bg = "transparent")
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
    width = 20, height = 70, bg = "transparent")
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
# Heritability of Δ Phenotypes
# =============================================================================

# Broad-sense heritability (H²) of the six Δ phenotypes above: the share of
# variance in the withdrawal response explained by strain. Mice within an
# inbred strain are genetically identical, so between-strain variance estimates
# genetic variance (V_G) and within-strain variance estimates everything else
# (V_E). H² = V_G / (V_G + V_E). All 8 strains are used.
#
#Only 34 of 115 mice were recorded at both baseline and
# withdrawal, and AKR/J, BALB/cJ and C57BL/6J have no paired mice at all
# (results/preprint_figures/treatment_summary.csv). The completed delta file
# fills each missing session with the strain x tx median
# (complete_and_impute(), OW_imputation_sPCA_LDA.R). For those mice the delta
# carries the variance of one session instead of two.
# So two estimators are reported for each phenotype:
#   A. Linear mixed model (LMM) on observed sessions (PRIMARY). Fitted to
#      all_mice_imputed.csv, which contains only sessions that were actually
#      recorded. The strain random slope on withdrawal gives V_G(Δ), and the
#      within-mouse residual gives V_E(Δ). See fit_h2_delta_mixed() in utils.R
#      §11 for the model and the derivation of V_E(Δ) = 2σ²_residual. In the
#      same simulation it recovered true H² = 0.20 / 0.50 as 0.18 / 0.48.
#   B. ICC (intraclass correlation coefficient) on the completed deltas. These
#      are the values plotted in the figure. Biased upward, as above.
#
# Each row also carries a 95% parametric-bootstrap CI for H² and a
# boundary-corrected LRT p-value for V_G > 0.
#
# Locomotion is left in cm: H² does not depend on units.

# Bootstrap replicates per fit. 6 phenotypes x 2 estimators x 1000 refits
# takes a few minutes. Set to 0 to skip the CIs while iterating.
h2_boot_nsim <- 1000L

# Same phenotype list and order as the Kruskal-Wallis table, so the two tables
# cannot drift apart.
h2_phenotypes <- names(kw_results)

# Display labels, matching the y-axis titles of the figure panels.
h2_labels <- c(
  bin_sum_30_jumping_bout_behavior            = "Jumping bouts",
  bin_sum_30_freezing_time_secs               = "Freezing time",
  bin_sum_30_locomotion_distance_cm_threshold = "Locomotion",
  bin_sum_30_sap_bout_behavior                = "Stretch attend bouts",
  bin_sum_30_wall_facing_time_secs            = "Wall facing",
  bin_sum_30_rearing_supported_bout_behavior  = "Supported rearing bouts"
)

h2_estimators <- c(
  A = "LMM, observed sessions",
  B = "ICC, completed deltas"
)

# Mice recorded in BOTH sessions. Their deltas involve no synthetic values.
# Used only for the estimator-A diagnostic below.
h2_paired_ids <- data.nextflow %>%
  group_by(mouse_id) %>%
  filter(n_distinct(tx) == 2) %>%
  pull(mouse_id) %>%
  unique()

data.nextflow_delta.paired <- data.nextflow_delta %>%
  filter(mouse_id %in% h2_paired_ids)

# Diagnostic for estimator A. Its V_E(Δ) comes ONLY from within-mouse
# differences in the paired mice. If most paired mice show exactly the same
# value in both sessions (a floor effect: e.g. 0 jumps at baseline and at
# withdrawal), σ²_residual collapses toward 0 and H² is pushed toward 1 whatever
# the real within-strain variance is. This is a problem with the data, not with
# the estimator. Rows where more than half of the paired deltas are exactly 0
# are flagged instead of reported at face value.
h2_paired_zero_frac <- vapply(h2_phenotypes, function(p) {
  mean(data.nextflow_delta.paired[[p]] == 0)
}, numeric(1))

h2_table <- map_dfr(h2_phenotypes, function(p) {
  bind_rows(
    fit_h2_delta_mixed(data.nextflow, p, nsim = h2_boot_nsim) %>%
      mutate(Estimator = h2_estimators[["A"]],
             note = if (h2_paired_zero_frac[[p]] > 0.5)
               sprintf("Unreliable: %.0f%% of paired deltas are 0, so residual variance is not identified",
                       100 * h2_paired_zero_frac[[p]])
             else ""),
    fit_h2_icc(data.nextflow_delta, p, nsim = h2_boot_nsim) %>%
      mutate(Estimator = h2_estimators[["B"]],
             note = "Upward-biased: imputed sessions shrink within-strain variance")
  ) %>%
    mutate(Phenotype = p, .before = 1)
}) %>%
  relocate(Estimator, .after = Phenotype)

write_csv(h2_table, "results/preprint_figures/tables/delta_phenotype_heritability.csv")

# --- Same table as copy-paste ready LaTeX (utils.R §10) ---

# H² and its CI share one cell ("0.56 [0.31, 0.79]"). The variance components
# stay in the CSV only: they are in each phenotype's own units, so they cannot
# be compared down the column. A singular fit means V_G = 0, which shows as an
# H² of 0, not as a missing value.
h2_latex <- h2_table %>%
  transmute(
    Phenotype = h2_labels[Phenotype],
    Estimator,
    n_strains,
    n_mice,
    H2_ci = if (h2_boot_nsim > 0)
      sprintf("%s [%s, %s]", latex_round(H2, 2, FALSE),
              latex_round(H2_lo, 2, FALSE), latex_round(H2_hi, 2, FALSE))
    else latex_round(H2, 2, FALSE),
    # Mark unreliable rows rather than drop them, so the table stays complete.
    H2_ci = ifelse(grepl("^Unreliable", note), paste0(H2_ci, "$^\\dagger$"), H2_ci),
    p_strain
  )

write_latex_table(h2_latex,
                  "results/preprint_figures/tables/delta_phenotype_heritability.txt",
                  caption = paste(
                    "Broad-sense heritability ($H^2$) of withdrawal $\\Delta$ phenotypes.",
                    "The linear mixed model (LMM) is fitted to observed sessions only and is the primary estimate.",
                    "The ICC on completed deltas uses the plotted values but is biased upward,",
                    "because sessions imputed for unpaired mice shrink within-strain variance.",
                    "Brackets: 95\\% parametric-bootstrap CI.",
                    "$p$: boundary-corrected LRT for $V_G > 0$.",
                    "$^\\dagger$Not estimable: most paired mice score identically in both sessions."),
                  label         = "tab:h2",
                  header_labels = c(
                    Phenotype = "Phenotype",
                    Estimator = "Estimator",
                    n_strains = "Strains",
                    n_mice    = "Mice",
                    H2_ci     = "$H^2$ [95\\% CI]",
                    p_strain  = "$p$"
                  ),
                  col_format = list(
                    # The table is pre-formatted LaTeX; skip escaping so the
                    # dagger survives.
                    H2_ci     = identity,
                    p_strain  = latex_sci
                  ),
                  align     = "llcccc",
                  resizebox = TRUE)

# --- Figure: H² ± 95% CI per phenotype, mixed model vs completed-delta ICC ---

# Jumping is left out of the figure (it stays in the table). Its LMM H² is not
# estimable (see the diagnostic above), and the trait is essentially
# C57BL/6J-only, so it is discussed in the text instead of plotted. The figure
# shows the primary estimate (A) next to the ICC on the plotted values (B),
# which shows the upward bias from the imputed sessions.
h2_fig_phenotypes <- setdiff(h2_phenotypes, "bin_sum_30_jumping_bout_behavior")
h2_fig_estimators <- h2_estimators

h2_fig_data <- h2_table %>%
  filter(Phenotype %in% h2_fig_phenotypes)

# Phenotypes ordered by the primary estimate (A), so the most heritable
# responses sit at the top.
h2_order <- h2_fig_data %>%
  filter(Estimator == h2_estimators[["A"]]) %>%
  arrange(H2) %>%
  pull(Phenotype)

# Figure-only labels: the two longest names break before "bouts" onto a
# second line, so the y-axis text takes less width. The table keeps the
# one-line h2_labels.
h2_fig_labels <- sub(" bouts$", "\nbouts", h2_labels)
names(h2_fig_labels) <- names(h2_labels)

h2_plot <- h2_fig_data %>%
  mutate(
    Phenotype = factor(h2_fig_labels[Phenotype], levels = h2_fig_labels[h2_order]),
    # Reversed levels: position_dodge stacks the first level at the bottom,
    # so this puts the primary estimate (A) above B in every row.
    Estimator = factor(Estimator, levels = rev(h2_fig_estimators))
  ) %>%
  ggplot(aes(x = H2, y = Phenotype, colour = Estimator)) +
  # Heritability cannot be negative, so 0 is a hard floor and gets a solid
  # line. With no left expansion on the x scale it coincides with the left
  # edge of the panel.
  geom_vline(xintercept = 0, colour = "black", linewidth = 0.5) +
  geom_pointrange(aes(xmin = H2_lo, xmax = H2_hi),
                  position = position_dodge(width = 0.6),
                  # shape 18 = filled diamond. It draws smaller than the
                  # default circle (16), so size is raised to keep it legible.
                  shape = 18, size = 0.8, linewidth = 1) +
  # Navy (LMM) and light grey (ICC) avoid every strain colour (Dark2 has no
  # blue) and the green used for locomotion elsewhere. The light grey also
  # stays clear of the NOD/ShiLtJ strain grey (#666666).
  scale_colour_manual(values = setNames(c("#08306B", "#BDBDBD"), h2_fig_estimators),
                      # unname(): ggplot uses the names of a named breaks
                      # vector as legend labels, which would print "A" / "B".
                      breaks = unname(h2_fig_estimators),
                      # Short legend labels to fit beside a 1.25 in panel. The
                      # full estimator names stay in the table and the caption.
                      # LMM = linear mixed model (estimator A).
                      labels = c("LMM", "ICC")) +
  # Three breaks only: five would collide on a 1.25 in wide panel.
  scale_x_continuous(limits = c(0, 1), breaks = c(0, 0.5, 1),
                     labels = c("0", "0.5", "1"),
                     expand = expansion(mult = c(0, 0.04))) +
  # clip = "off" so a point or CI that ends at exactly 0 is drawn whole and
  # not cut in half by the panel edge.
  coord_cartesian(clip = "off") +
  labs(x = expression(bold(H^2)), y = NULL) +
  theme_heritability()

# Same panel size as the plot_delta() panels (1.25 x 2.5 in), so it lines up
# with them in the figure layout.
print_fixed_panel_size(h2_plot,
                       "results/preprint_figures/strain_deltas/delta_heritability.pdf",
                       width = 1.25, height = 2.5)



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
    # Plain string, not bquote(): plotmath cannot render the "\n" line break.
    # theme_strain_deltas() already makes axis titles bold.
    labs(y = yaxis_lab,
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
plot_baseline(data.nextflow.loco |> filter(tx == "Naive"), "bin_sum_30_locomotion_distance_cm_threshold", "Baseline\nLocomotion (m)")

