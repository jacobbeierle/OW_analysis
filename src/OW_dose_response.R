# OW_dose_response.R
# Ordinal regression modelling for the opioid withdrawal preprint.
#
# Workflow:
#   1. Setup          — libraries, working directory, analysis parameters
#   2. Data import    — raw Nextflow output; label baseline sessions as "Naive"
#   3. 3-dose / 4-strain analysis — data filtering and imputation
#   4. Ordinal regression — regularized CLM with k-fold CV, RPS skill score, latent
#                           variable diagrams; one run per strain / dose design


# =============================================================================
# Setup: Libraries, working directory, parameters
# =============================================================================

library(tidyverse)
library(grid)
library(janitor)
library(RColorBrewer)
library(ordinalNet)
library(patchwork)
library(ComplexHeatmap)
library(circlize)

setwd("C:/Users/beierj/OneDrive - The Jackson Laboratory/Desktop/OW_preprint_analysis")

source("src/utils.R")

or_base_path       <- "results/preprint_figures/dose_response/OR_modelling/"
or_cross_path      <- paste0(or_base_path, "cross_strain/")
first_pheno_col_or <- 6   # columns 1-5 are metadata; features start at column 6


# Dose levels and display labels
dose_levels_or_3dose <- c("Naive", "10-50_1/day", "20-100_2/day")
dose_labels_or_3dose <- c("Naive" = "Baseline", "10-50_1/day" = "Withdrawal", "20-100_2/day" = "High")


# =============================================================================
# Data Import
# =============================================================================

# Import raw Nextflow behavioral output and standardise column names.
data.nextflow.raw <- read.csv("OW_final_nextflow_dataset.csv") %>%
  clean_names()

# Label baseline sessions as "Naive" (identified by filename keyword).
data.nextflow.raw$tx[grep("aseline", data.nextflow.raw$network_filename)] <- "Naive"


# =============================================================================
# Data Filtering and Imputation
# =============================================================================

# Retain only the 3-dose design (Naive, Low, High) for the four strains used in
# the multi-strain dose-response comparison.
data.nextflow.3dose_4strains <- data.nextflow.raw %>%
  filter(tx == "Naive" | tx == "10-50_1/day" | tx == "20-100_2/day") %>%
  filter( (inter_inj == 30 & tx == "Naive") | inter_inj == 120 ) %>%
  filter(strain == "129S1/SvImJ" | strain =="BALB/cJ" | strain == "C57BL/6J" | strain == "DBA/2J") %>%
  dplyr::select(!x0:x149) %>%
  dplyr::select(!c(ll, inter_inj, file_name, pen_id, cohort))

# Flag features that exceed missing-data thresholds in any strain, then drop them.
na_summary.all_strains <- make_na_summary(data.nextflow.3dose_4strains, by_strain = TRUE) %>%
  filter_na_summary(perc_missing = na.max.pct.missing,
                    min_n_not_na = na.min.observations)

data.nextflow.all <- data.nextflow.3dose_4strains %>%
  dplyr::select(-c(na_summary.all_strains$feature))

# Fill remaining NAs with the within-strain, within-treatment median.
data.nextflow.all_imputed <- median_imputation_by_strain_and_tx(data.nextflow.all)
write.csv(data.nextflow.all_imputed, "results/dose_response_all_mice_imputed.csv", row.names = FALSE)

strains <- data.frame(
  strains = unique(data.nextflow.3dose_4strains$strain)
)



# =============================================================================
# Ordinal Regression: Regularized Cumulative Link Models (CLM)
# =============================================================================
#
# For each strain / dose design, fits a regularized CLM using proportional-odds
# logistic regression with lasso penalty (ordinalNet). k-fold CV guards against
# overfitting when features >> observations. The pipeline is split into three
# functions to allow figure styles to be updated without re-running the slow fit:
#   run_or_pipeline()  — fit the model, run k-fold CV, compute RPS; return results list
#   build_or_figures() — build all ggplot objects from a results list
#   save_or_outputs()  — write PDFs and CSVs to disk
#
# Outputs per strain / design:
#   OR_linear_predictor_scores.pdf  — continuous ordinal score per sample
#   OR_feature_weights.pdf / .csv   — non-zero lasso coefficients
#   OR_conf_matrix.pdf              — k-fold CV confusion matrix
#   OR_kfold_cv_summary.csv         — per-class + overall performance metrics
#   OR_rps_summary.csv / _per_obs   — Ranked Probability Score with bootstrap CI


# Helper: run the full CLM pipeline on a prepared feature matrix and save all outputs.
# Arguments:
#   X_raw         — unscaled feature matrix (observations x features, zero-var cols removed)
#   y_ord         — ordered factor of dose labels
#   dose_levels   — character vector of ordered dose levels
#   dose_labels   — named character vector for axis labels
#   color_palette — named color vector for score plot
#   out_path      — output directory path (trailing slash included)
#   group         — optional per-observation subject id (e.g. mouse_id) aligned by
#                   row to X_raw. When supplied, CV folds are subject-grouped so all
#                   rows of one animal (e.g. its baseline and withdrawal observations)
#                   stay in the same fold; NULL gives observation-level stratified folds.
run_or_pipeline <- function(X_raw, y_ord, dose_levels, dose_labels,
                             color_palette, out_path,
                             group = NULL, k_folds = 10L, seed = 42L) {

  # ---- Step 1: Full-data model fit ----
  # Z-score all features so the lasso penalty penalises coefficients on a
  # comparable scale. This full-data fit is used to (a) select the best lambda
  # via AIC and (b) extract linear predictor scores for the final figures.
  # Fix the feature set once: drop any zero-variance columns from the full data
  # so that every CV fold operates on an identical set of predictors.
  full_sd  <- apply(X_raw, 2, sd)
  nzsd     <- full_sd > 0
  X_raw    <- X_raw[, nzsd, drop = FALSE]
  X_scaled <- scale(X_raw)

  # Fit a proportional-odds cumulative logit model with L1 (lasso) penalty.
  # alpha = 1 selects pure lasso; standardize = FALSE because we pre-scaled.
  # ordinalNet fits models across a full regularization path; best_lambda_idx
  # picks the lambda that minimises AIC.
  fit_or          <- ordinalNet(x = X_scaled, y = y_ord,
                                family = "cumulative", link = "logit",
                                alpha = 1, standardize = FALSE, maxiterOut = 500)
  best_lambda_idx <- which.min(fit_or$aic)

  # ---- Step 2: k-fold cross-validation ----
  # Observations are split into k folds. Each iteration holds out one fold,
  # re-scales the remaining observations (to prevent data leakage from the
  # held-out fold's mean/SD), re-fits the CLM on the training folds, and predicts
  # the held-out fold. This yields unbiased per-observation predicted class
  # probabilities with lower variance than LOO-CV.
  n_obs       <- nrow(X_raw)
  cv_preds    <- character(n_obs)          # predicted class label for each held-out obs
  cv_prob_mat <- matrix(0, nrow = n_obs,   # predicted P(Y=k) for each obs x dose level
                        ncol = length(dose_levels))

  # 2a. Fold assignment.
  if (is.null(group)) {
    # Observation-level stratified folds: within each class, shuffle and assign
    # observations round-robin to folds 1..k_folds so each fold has approximately
    # equal class representation. Cap k at the smallest class size so no fold is
    # empty for any class.
    min_class_n <- min(table(y_ord))
    k_folds     <- min(k_folds, min_class_n)

    set.seed(seed)
    fold_ids <- integer(n_obs)
    for (cls in dose_levels) {
      cls_idx <- which(y_ord == cls)
      cls_idx <- sample(cls_idx)                      # shuffle within class
      fold_ids[cls_idx] <- rep_len(seq_len(k_folds), length(cls_idx))
    }
  } else {
    # Subject-grouped folds: all rows of a mouse (e.g. its baseline and
    # withdrawal observations) stay in the same fold, preventing within-mouse
    # leakage. Per-fold class proportions are approximate (a mouse can span dose
    # classes), but the pooled CV metrics are unaffected. k is capped at the
    # number of unique subjects by assign_folds_by_group().
    stopifnot(length(group) == n_obs)
    fold_ids <- assign_folds_by_group(group, k_folds = k_folds, seed = seed)
    k_folds  <- length(unique(fold_ids))
  }

  # Pre-allocate RPS structures needed inside the fold loop (null RPS is
  # computed per fold from training-set class proportions to avoid leakage).
  K_rps        <- length(dose_levels)
  true_idx     <- as.integer(y_ord)
  null_rps_obs <- numeric(n_obs)

  for (f in seq_len(k_folds)) {
    # 2b. Partition: hold out fold f; the rest form the training set.
    test_idx  <- which(fold_ids == f)
    train_idx <- which(fold_ids != f)

    X_tr_raw  <- X_raw[train_idx, , drop = FALSE]
    X_te_raw  <- X_raw[test_idx,  , drop = FALSE]

    # 2c. Compute training-fold mean and SD, then z-score both train and test
    #     using the training-fold statistics (no test-set information leaks in).
    #     Feature set is fixed from Step 1; if a column has zero variance in this
    #     fold's training set, set its SD to 1 (centered values become 0 and the
    #     lasso will naturally zero out the coefficient).
    tr_center <- colMeans(X_tr_raw)
    tr_sd     <- apply(X_tr_raw, 2, sd)
    tr_sd[tr_sd == 0] <- 1

    X_tr_s <- scale(X_tr_raw, center = tr_center, scale = tr_sd)
    X_te_s <- scale(X_te_raw, center = tr_center, scale = tr_sd)
    # Safety: ensure X_te_s stays a matrix (ordinalNet predict fails on vectors).
    if (!is.matrix(X_te_s)) X_te_s <- matrix(X_te_s, nrow = length(test_idx))

    # 2d. Fit the CLM on the training fold with the same lasso settings.
    fit_fold <- ordinalNet(x = X_tr_s, y = y_ord[train_idx],
                           family = "cumulative", link = "logit",
                           alpha = 1, standardize = FALSE, maxiterOut = 1000)

    # 2e. Select lambda using only this fold's training-data AIC (avoids leaking
    #     the full-data lambda choice into the held-out predictions).
    lam_idx <- which.min(fit_fold$aic)

    # 2f. Predict held-out observations: get P(Y=k) for each dose level, then
    #     assign the class with the highest predicted probability.
    pred_probs <- predict(fit_fold, newx = X_te_s,
                          whichLambda = lam_idx, type = "response")
    pred_probs <- matrix(as.numeric(pred_probs), nrow = length(test_idx))
    cv_prob_mat[test_idx, ] <- pred_probs
    cv_preds[test_idx]      <- dose_levels[apply(pred_probs, 1, which.max)]

    # 2g. Fold-specific null CDF: marginal class proportions from training set
    #     only, so the null benchmark does not leak test-fold information.
    n_train    <- length(train_idx)
    null_props <- as.numeric(table(y_ord[train_idx])[dose_levels]) / n_train
    null_F     <- cumsum(null_props)[seq_len(K_rps - 1)]
    for (idx in test_idx) {
      O                 <- as.integer(seq_len(K_rps - 1) >= true_idx[idx])
      null_rps_obs[idx] <- mean((null_F - O)^2)
    }
  }

  # Convert k-fold CV predictions and true labels to factors for confusion matrix.
  cv_preds     <- factor(cv_preds,                  levels = dose_levels)
  actual_doses <- factor(as.character(y_ord),        levels = dose_levels)

  # ---- Step 3: Ranked Probability Score (RPS) ----
  # RPS measures how well the model's predicted probability distribution matches
  # the true ordinal outcome. Unlike accuracy, RPS penalises predictions that
  # are confidently wrong by *more than one rank* more heavily than near-misses,
  # making it the natural proper scoring rule for ordinal data.
  #
  # For each observation the RPS is computed from cumulative distribution
  # functions (CDFs):
  #   F_pred(k) = P(Y <= k)  — predicted CDF from the CV predicted probs
  #   O(k)      = 1{Y <= k}  — step-function CDF of the true class
  #   RPS_i     = (1/(K-1)) * sum_{k=1}^{K-1} (F_pred(k) - O(k))^2
  #
  # The null model assumes every observation has the same CDF — the marginal
  # class proportions in the training set — so its RPS reflects the baseline
  # difficulty of the classification task.
  #
  # The RPS skill score = 1 - mean(RPS_model) / mean(RPS_null):
  #   1.0 = perfect prediction; 0.0 = no better than the null; < 0 = worse.
  # Bootstrap CIs (10 000 resamples) quantify uncertainty in the skill score.

  # 3a. Per-observation model RPS (null RPS was computed per fold in Step 2g).
  rps_obs <- numeric(n_obs)
  for (j in seq_len(n_obs)) {
    F_pred     <- cumsum(cv_prob_mat[j, ])[seq_len(K_rps - 1)]
    O          <- as.integer(seq_len(K_rps - 1) >= true_idx[j])
    rps_obs[j] <- mean((F_pred - O)^2)
  }

  # 3c. Aggregate: mean RPS, null RPS, and skill score.
  mean_rps  <- mean(rps_obs)
  null_rps  <- mean(null_rps_obs)
  rps_skill <- 1 - mean_rps / null_rps

  # 3d. Bootstrap 95% CI for the skill score (10 000 resamples of observation pairs).
  boot_rps <- bootstrap_rps_skill(rps_obs, null_rps_obs,
                                   B = 10000L, seed = seed)

  # ---- Step 3d-i: Bootstrap diagnostics ----
  # Check 1 — Skewness: the percentile CI assumes the bootstrap distribution
  # is approximately symmetric. A skewness magnitude > 0.5 suggests the
  # percentile interval may undercover; consider switching to BCa intervals.
  boot_mean <- mean(boot_rps$boot_skills)
  boot_sd   <- sd(boot_rps$boot_skills)
  boot_skew <- mean(((boot_rps$boot_skills - boot_mean) / boot_sd)^3)

  if (abs(boot_skew) > 0.5) {
    warning(sprintf(
      "Bootstrap skill score distribution is skewed (skewness = %.2f); ",
      boot_skew),
      "percentile CI may have poor coverage. Consider BCa intervals.",
      call. = FALSE)
  }

  # Check 2 — Stability: re-run bootstrap at 5x resamples and compare CI
  # endpoints. If they shift by more than 0.01 the original B may be too low.
  boot_rps_hi <- bootstrap_rps_skill(rps_obs, null_rps_obs,
                                      B = 50000L, seed = seed)
  ci_shift    <- max(abs(boot_rps$ci_lower - boot_rps_hi$ci_lower),
                     abs(boot_rps$ci_upper - boot_rps_hi$ci_upper))

  if (ci_shift > 0.01) {
    warning(sprintf(
      "Bootstrap CI shifted by %.4f at B=50000 vs B=10000; ",
      ci_shift),
      "consider increasing B for tighter convergence.",
      call. = FALSE)
  }

  # Collect diagnostics for output.
  boot_diagnostics <- data.frame(
    metric = c("boot_skewness", "boot_ci_shift_10k_vs_50k"),
    value  = round(c(boot_skew, ci_shift), 4)
  )

  # 3e. Assemble summary tables.
  rps_summary <- data.frame(
    metric = c("mean_CV_RPS", "null_RPS", "RPS_skill_score",
               "RPS_skill_CI_lower_2.5", "RPS_skill_CI_upper_97.5"),
    value  = round(c(mean_rps, null_rps, rps_skill,
                     boot_rps$ci_lower, boot_rps$ci_upper), 4)
  )

  rps_obs_df <- data.frame(
    observation = seq_len(n_obs),
    dose        = as.character(y_ord),
    rps         = round(rps_obs, 4)
  )

  # ---- Step 4: Linear predictor score per observation ----
  # The CLM decomposes each observation's predicted outcome into a single
  # continuous "latent withdrawal score" (the linear predictor eta) plus a set
  # of threshold parameters that partition the latent axis into ordinal classes.
  #
  # ordinalNet parameterization:
  #   logit P(Y <= k) = theta_k + eta,  where eta = X * beta
  #
  # Under this sign convention, higher eta pushes probability mass toward the
  # LOWEST class (Naive). To make the score more intuitive (higher = more
  # withdrawal-like), we negate: eta' = -(X * beta).
  #
  # The coefficient vector returned by ordinalNet has (K-1) threshold intercepts
  # (theta_1, ..., theta_{K-1}) followed by the feature coefficients (beta).
  # We separate these below.

  # 4a. Extract the full coefficient vector at the best-AIC lambda.
  K          <- nlevels(y_ord)
  coef_vec   <- as.numeric(coef(fit_or, whichLambda = best_lambda_idx))

  # 4b. Separate thresholds (first K-1 values) from feature betas (remaining).
  thresholds <- coef_vec[seq_len(K - 1)]
  names(thresholds) <- paste0(dose_levels[-K], "|", dose_levels[-1])
  beta_vec   <- coef_vec[K:length(coef_vec)]
  names(beta_vec) <- colnames(X_scaled)

  # 4c. Compute the negated linear predictor for each observation.
  eta_scores <- -as.numeric(X_scaled %*% beta_vec)   # negated: higher = higher dose
  or_scores  <- data.frame(
    dose      = factor(as.character(y_ord), levels = dose_levels),
    eta_score = eta_scores
  )

  # ---- Step 5: Feature weights table ----
  # Retain only the non-zero lasso coefficients (features selected by the model)
  # and sort by coefficient value for the loading bar plot.
  or_coef_df <- data.frame(feature = names(beta_vec), coefficient = beta_vec) %>%
    dplyr::filter(coefficient != 0) %>%
    dplyr::arrange(coefficient) %>%
    dplyr::mutate(feature = factor(feature, levels = feature))

  # ---- Step 6: k-fold CV confusion matrix and performance metrics ----
  # Cross-tabulate k-fold CV predicted vs. actual classes.
  conf_mat_or <- table(
    Predicted = factor(cv_preds,  levels = dose_levels),
    Actual    = factor(actual_doses, levels = dose_levels)
  )

  # Annotate each cell with raw count and column-wise percentage for the
  # confusion-matrix tile plot.
  conf_df_or <- as.data.frame(conf_mat_or) %>%
    dplyr::group_by(Actual) %>%
    dplyr::mutate(
      Total = sum(Freq),
      Pct   = round(Freq / Total * 100, 1),
      Label = paste0(Freq, "\n(", Pct, "%)")
    ) %>%
    dplyr::ungroup()

  # Compute per-class metrics (recall, specificity, precision, F1) and an
  # overall summary row (macro-averaged recall/precision/F1, plus accuracy and
  # balanced error rate). Mirrors the output structure of loocv_multiclass().
  or_per_class <- lapply(dose_levels, function(cls) {
    tp <- conf_mat_or[cls, cls]
    fp <- sum(conf_mat_or[cls, ]) - tp
    fn <- sum(conf_mat_or[, cls]) - tp
    tn <- sum(conf_mat_or) - tp - fp - fn
    rc <- if ((tp + fn) > 0) tp / (tp + fn) else 0
    sp <- if ((tn + fp) > 0) tn / (tn + fp) else 0
    pr <- if ((tp + fp) > 0) tp / (tp + fp) else 0
    f1 <- if ((pr + rc) > 0) 2 * pr * rc / (pr + rc) else 0
    data.frame(class = cls, recall = rc, specificity = sp, precision = pr, f_beta = f1)
  })
  or_performance <- do.call(rbind, or_per_class)

  or_overall <- data.frame(
    class       = "overall",
    recall      = mean(or_performance$recall),
    specificity = NA_real_,
    precision   = mean(or_performance$precision),
    f_beta      = mean(or_performance$f_beta),
    accuracy    = sum(diag(conf_mat_or)) / sum(conf_mat_or),
    ber         = 1 - mean(or_performance$recall)
  )

  # ---- Return all results; file writing handled by save_or_outputs() ----
  return(list(
    or_scores      = or_scores,
    or_coef_df     = or_coef_df,
    conf_df_or     = conf_df_or,
    conf_mat_or    = conf_mat_or,
    or_performance = or_performance,
    or_overall     = or_overall,
    rps_summary    = rps_summary,
    rps_obs_df     = rps_obs_df,
    rps_obs        = rps_obs,        # raw per-obs RPS (unrounded)
    null_rps_obs   = null_rps_obs,   # raw per-obs null RPS (unrounded)
    boot_rps       = boot_rps,       # full bootstrap result list
    boot_diagnostics = boot_diagnostics,  # skewness + stability checks
    thresholds     = thresholds,     # named τ_k vector (K-1 values)
    eta_scores     = eta_scores,     # per-obs linear predictor (unrounded)
    # ---- Projection internals (used to score held-out cohorts; see acute section) ----
    X_center        = attr(X_scaled, "scaled:center"),  # training feature means
    X_scale         = attr(X_scaled, "scaled:scale"),   # training feature SDs
    feature_names   = colnames(X_scaled),               # fixed model feature set (post zero-var drop)
    beta_vec        = beta_vec,                          # full named coefficient vector
    fit_or          = fit_or,                            # fitted ordinalNet object (for predict())
    best_lambda_idx = best_lambda_idx,                  # AIC-selected lambda index
    dose_levels    = dose_levels,
    dose_labels    = dose_labels,
    color_palette  = color_palette,
    n_groups       = length(dose_levels),
    out_path       = out_path
  ))
}


# Build all ggplot objects from a run_or_pipeline() result list.
# Returns a named list of figures; does NOT write any files.
# Re-run this (without re-fitting) to update plot styles before saving.
build_or_figures <- function(res) {

  dose_levels <- res$dose_levels
  dose_labels <- res$dose_labels
  n_groups    <- res$n_groups

  # Shared x limits for the latent diagram and score plot so they align when stacked.
  # Matches the default x_pad = 1.5 used inside plot_or_latent_diagram().
  x_lims <- c(min(res$eta_scores) - 1.5, max(res$eta_scores) + 1.5)

  # ---- Figure 1: Ordinal regression score per observation (horizontal strip) ----
  # Displayed horizontally so the eta' axis aligns with OR_latent_diagram when stacked.
  fig_scores <- ggplot(res$or_scores, aes(x = eta_score, y = dose, color = dose)) +
    geom_jitter(width = 0, height = 0.15, alpha = 0.6, size = 2.25) +
    stat_summary(geom = "crossbar",
                 fun = mean, fun.min = mean, fun.max = mean,
                 width = 0.4, color = "black", linewidth = 0.5) +
    labs(x = "Ordinal Regression Score", y = NULL) +
    theme_strain_deltas() +
    theme(
      axis.text.x  = element_blank(),          # remove x-axis tick labels
      axis.ticks.x = element_blank(),          # remove x-axis tick marks
      axis.text.y  = element_blank(),          # remove dose group labels on y-axis
      axis.title.x = element_blank(),          # remove default bottom x title
      plot.title   = element_text(            # reuse plot title slot as top axis label
        hjust = 0.5, size = 11, face = "bold"
      )
    ) +
    ggtitle("Ordinal Regression Score") +
    scale_color_manual(values = res$color_palette) +
    scale_y_discrete(limits = dose_levels, labels = dose_labels) +
    scale_x_continuous(limits = x_lims)

  # ---- Figure 2: Feature weights (NULL when all coefficients are zero) ----
  fig_weights <- NULL
  if (nrow(res$or_coef_df) > 0) {
    # Feature-name text is sized for the printed figure, not the PDF canvas: the
    # panel is locked to 20 in wide by print_fixed_panel_size() and then scaled
    # down to fit a page, so the default rel(0.8) axis text lands near-illegible.
    # The widest model (all_strains, 49 features) leaves ~29 pt of panel per bar,
    # which the 16 pt rotated labels clear -- adding features would tighten that.
    fig_weights <- ggplot(res$or_coef_df, aes(x = feature, y = coefficient)) +
      geom_bar(stat = "identity", color = "black") +
      theme_classic(base_size = 12) +
      theme_transparent_bg() +
      labs(x = "Feature", y = "OR Coefficient") +
      theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5,
                                       size = 16, color = "black"),
            axis.text.y = element_text(size = 14, color = "black"),
            axis.title  = element_text(size = 18))
  }

  # ---- Figure 3: k-fold CV confusion matrix (mirrors loocv_multiclass style) ----
  # "Baseline"/"Withdrawal" are abbreviated to "BL"/"WD" here (confusion-matrix
  # axes only) so they don't crowd each other in the fixed 3x3 in panel at full
  # axis text size.
  conf_labels <- dose_labels
  conf_labels["Naive"]        <- "BL"
  conf_labels["10-50_1/day"]  <- "WD"
  conf_labels["20-100_2/day"] <- "High WD"

  fig_conf <- ggplot2::ggplot(res$conf_df_or,
                               ggplot2::aes(x = Actual, y = Predicted, fill = Pct)) +
    ggplot2::geom_tile(color = "white", linewidth = 1.2) +
    ggplot2::annotate("rect",
                      xmin = 0.5, xmax = n_groups + 0.5,
                      ymin = 0.5, ymax = n_groups + 0.5,
                      fill = NA, color = "black", linewidth = 0.5) +
    ggplot2::geom_text(ggplot2::aes(label = Label), size = 5, fontface = "bold") +
    ggplot2::scale_fill_gradient(low = "white", high = "steelblue") +
    ggplot2::labs(x = "Actual", y = "Predicted") +
    ggplot2::theme_minimal(base_size = 20) +
    theme_transparent_bg() +
    ggplot2::theme(
      legend.position = "none",
      panel.grid      = ggplot2::element_blank(),
      axis.text.y     = ggplot2::element_text(size = 16, angle = 90, hjust = 0.5),
      axis.text.x     = ggplot2::element_text(size = 16)
    ) +
    ggplot2::coord_equal() +
    ggplot2::scale_x_discrete(limits = dose_levels,      labels = conf_labels) +
    ggplot2::scale_y_discrete(limits = rev(dose_levels), labels = conf_labels)

  # ---- Figure 4: Latent variable / threshold diagram ----
  # x limits locked to x_lims so it aligns with fig_scores when stacked.
  fig_latent <- plot_or_latent_diagram(res) +
    ggplot2::scale_x_continuous(limits = x_lims) +
    theme(legend.position = "none")

  # ---- Figure 5: Combined latent + score (stacked, aligned x-axes) ----
  # fig_latent_top: strip bottom x-axis since the score strip below provides the shared axis.
  # fig_scores_bottom: restore x-axis ticks/labels; remove top title (redundant in combined).
  fig_latent_top <- fig_latent +
    ggplot2::theme(
      axis.text.x  = ggplot2::element_blank(),
      axis.ticks.x = ggplot2::element_blank(),
      axis.title.x = ggplot2::element_blank(),
      axis.line    = ggplot2::element_blank(),
      axis.title.y = ggplot2::element_text(size = 21, face = "plain"),
      panel.border = ggplot2::element_rect(fill = NA, color = "black", linewidth = 0.5),
      plot.margin  = ggplot2::margin(5.5, 5.5, 0, 5.5)       # remove bottom gap
    )

  fig_scores_bottom <- fig_scores +
    ggplot2::theme(
      axis.text.x  = ggplot2::element_text(color = "black", size = 13),
      axis.ticks.x = ggplot2::element_line(),
      axis.title.x = ggplot2::element_text(size = 21, face = "plain"),
      plot.title   = ggplot2::element_blank(),
      plot.margin  = ggplot2::margin(0, 5.5, 5.5, 5.5)       # remove top gap
    ) +
    ggplot2::labs(x = "Latent Withdrawal Score")

  fig_combined <- fig_latent_top / fig_scores_bottom +
    patchwork::plot_layout(guides = "collect")

  list(
    fig_scores        = fig_scores,
    fig_weights       = fig_weights,   # NULL if model produced no non-zero coefficients
    fig_conf          = fig_conf,
    fig_latent        = fig_latent,
    fig_latent_top    = fig_latent_top,
    fig_scores_bottom = fig_scores_bottom,
    fig_combined      = fig_combined
  )
}


# Write all figures and CSVs for one strain from pre-built figure and result lists.
# Pass the output of build_or_figures() as `figs` and run_or_pipeline() as `res`.
# To update figures without re-fitting: re-run build_or_figures() then save_or_outputs().
save_or_outputs <- function(res, figs) {

  out_path <- res$out_path
  dir.create(out_path, showWarnings = FALSE, recursive = TRUE)

  # ---- PDFs ----
  print_fixed_panel_size(figs$fig_scores,
                         paste0(out_path, "OR_linear_predictor_scores.pdf"),
                         4, .5)

  if (!is.null(figs$fig_weights)) {
    print_fixed_panel_size(figs$fig_weights,
                           paste0(out_path, "OR_feature_weights.pdf"),
                           width = 20)
  }

  print_fixed_panel_size(figs$fig_conf,
                         paste0(out_path, "OR_conf_matrix.pdf"),
                         3, 3)

  print_fixed_panel_size(figs$fig_latent,
                         paste0(out_path, "OR_latent_diagram.pdf"),
                         4, 1.4)

  print_fixed_panel_size_multi(
    list(figs$fig_latent_top, figs$fig_scores_bottom),
    paste0(out_path, "OR_latent_score_combined.pdf"),
    panel_width   = 5,
    panel_heights = c(1.4, 1.07)
  )

  # ---- CSVs ----
  write.csv(res$or_coef_df,
            paste0(out_path, "OR_feature_weights.csv"), row.names = FALSE)

  write.csv(dplyr::bind_rows(res$or_performance, res$or_overall),
            paste0(out_path, "OR_kfold_cv_summary.csv"), row.names = FALSE)

  write.csv(res$rps_summary,
            paste0(out_path, "OR_rps_summary.csv"), row.names = FALSE)

  write.csv(res$rps_obs_df,
            paste0(out_path, "OR_rps_per_obs.csv"), row.names = FALSE)

  write.csv(res$boot_diagnostics,
            paste0(out_path, "OR_rps_boot_diagnostics.csv"), row.names = FALSE)
}


# =============================================================================
# Ordinal Regression: Compute (run once — k-fold CV is slow)
# =============================================================================
# Results are stored in or_results; file writing happens in the output section below.
# To update figures without re-fitting: skip this section and re-run only the output loop.

or_results   <- list()

# All-strains pooled model
or_all_strains_path <- paste0(or_base_path, "all_strains/")

na_summary.or_all <- data.nextflow.3dose_4strains %>%
  make_na_summary(by_strain = TRUE) %>%
  filter_na_summary(perc_missing = na.max.pct.missing,
                    min_n_not_na = na.min.observations)

data.or_all <- data.nextflow.3dose_4strains %>%
  dplyr::select(-c(na_summary.or_all$feature))

data.or_all_imputed <- median_imputation_by_strain_and_tx(data.or_all)

X_raw_or_all <- as.matrix(data.or_all_imputed[,
                             first_pheno_col_or:ncol(data.or_all_imputed)])
y_ord_or_all  <- factor(data.or_all_imputed$tx,
                        levels = dose_levels_or_3dose, ordered = TRUE)
X_raw_or_all  <- X_raw_or_all[, apply(X_raw_or_all, 2, var, na.rm = TRUE) > 0, drop = FALSE]
X_raw_or_all  <- X_raw_or_all[, colSums(is.na(X_raw_or_all)) == 0, drop = FALSE]

or_results[["all_strains"]] <- run_or_pipeline(
  X_raw         = X_raw_or_all,
  y_ord         = y_ord_or_all,
  dose_levels   = dose_levels_or_3dose,
  dose_labels   = dose_labels_or_3dose,
  color_palette = withdrawal_dose_response_colors,
  out_path      = or_all_strains_path,
  group         = data.or_all_imputed$mouse_id
)

# 3-dose loop: all 4 strains. C57BL/6J routed to C57BL6J/3dose/.
for (i in seq_len(nrow(strains))) {
  strain_name  <- strains$strains[i]
  clean_strain <- gsub("/", "", strain_name)

  if (clean_strain == "C57BL6J") {
    or_strain_path <- paste0(or_base_path, "C57BL6J/3dose/")
  } else {
    or_strain_path <- paste0(or_base_path, clean_strain, "/")
  }

  # Data prep: mirrors the strain-specific loop above
  na_summary.or_strain <- data.nextflow.3dose_4strains %>%
    filter(strain == strain_name) %>%
    make_na_summary() %>%
    filter_na_summary(perc_missing = na.max.pct.missing,
                      min_n_not_na = na.min.observations)

  data.or_strain <- data.nextflow.3dose_4strains %>%
    filter(strain == strain_name) %>%
    dplyr::select(-c(na_summary.or_strain$feature))

  data.or_strain_imputed <- median_imputation_by_strain_and_tx(data.or_strain)

  X_raw_or <- as.matrix(data.or_strain_imputed[,
                          first_pheno_col_or:ncol(data.or_strain_imputed)])
  y_ord_or  <- factor(data.or_strain_imputed$tx,
                      levels = dose_levels_or_3dose, ordered = TRUE)
  X_raw_or  <- X_raw_or[, apply(X_raw_or, 2, var, na.rm = TRUE) > 0, drop = FALSE]

  or_results[[clean_strain]] <- run_or_pipeline(
    X_raw         = X_raw_or,
    y_ord         = y_ord_or,
    dose_levels   = dose_levels_or_3dose,
    dose_labels   = dose_labels_or_3dose,
    color_palette = withdrawal_dose_response_colors,
    out_path      = or_strain_path,
    group         = data.or_strain_imputed$mouse_id
  )
}


# =============================================================================
# Ordinal Regression: Build Figures
# =============================================================================
# Re-run this section (without re-fitting above) to update plot styles.

or_figures <- lapply(or_results, build_or_figures)


# =============================================================================
# Ordinal Regression: Write Outputs
# =============================================================================
# Re-run this section independently to regenerate PDFs and CSVs from stored results.

for (nm in names(or_results)) {
  save_or_outputs(or_results[[nm]], or_figures[[nm]])
}


# =============================================================================
# Ordinal Regression: Cross-Strain Model Performance — Compute
# =============================================================================
#
# Quantifies how well an OR model trained on one strain generalizes to predict
# dose in another strain. Builds a 4x4 (model x test) matrix over the four
# dose-response strains. The headline metric is the RPS skill score; accuracy
# and macro-F1 are emitted alongside in the CSV for reference.
#
#   - Off-diagonal (model != test): fit a fresh CLM on the model strain using the
#     intersection of NA-passing features in both strains, then predict the test
#     strain. Test features are z-scored INTO the model strain's training space
#     (model-strain center/SD) so the held-out mice sit in the model's coordinate
#     system — mirrors fit_pair_model() in OW_imputation_sPCA_LDA.R. Train and
#     test mice are fully disjoint, so off-diagonals carry no leakage.
#   - Diagonal  (model == test): reuse the pre-computed k-fold CV metrics already
#     stored in or_results (honest self-performance, no leakage).

# Helper: features that pass the NA filter for a single strain (full feature
# universe minus the features filter_na_summary() flags for removal).
na_pass_or <- function(strain_name) {
  removed <- data.nextflow.3dose_4strains %>%
    filter(strain == strain_name) %>%
    make_na_summary() %>%
    filter_na_summary(perc_missing = na.max.pct.missing,
                      min_n_not_na = na.min.observations)

  all_feats <- colnames(data.nextflow.3dose_4strains)[first_pheno_col_or:ncol(data.nextflow.3dose_4strains)]
  setdiff(all_feats, removed$feature)
}

# Helper: subset the 3-dose data to one strain, restrict to a feature set, and
# median-impute by strain and tx. Returns the imputed data frame (metadata + feats).
get_or_strain_imputed <- function(strain_name, feat_set) {
  data.nextflow.3dose_4strains %>%
    filter(strain == strain_name) %>%
    dplyr::select(dplyr::all_of(colnames(data.nextflow.3dose_4strains)[1:(first_pheno_col_or - 1)]),
                  dplyr::all_of(feat_set)) %>%
    median_imputation_by_strain_and_tx()
}

# Helper: fit a CLM on model_strain and predict test_strain (off-diagonal cell).
# Returns the predicted class-probability matrix, the ordered true labels, and
# the dose levels.
fit_or_cross <- function(model_strain, test_strain) {
  # Generous feature set: passes NA filter in BOTH strains.
  feat_set <- intersect(na_pass_or(model_strain), na_pass_or(test_strain))

  train_imp <- get_or_strain_imputed(model_strain, feat_set)
  test_imp  <- get_or_strain_imputed(test_strain,  feat_set)

  # Fix the training feature set: drop zero-variance and any residual-NA columns
  # (an all-NA strain x tx cell cannot be median-imputed, leaving NAs behind).
  X_tr_raw <- as.matrix(train_imp[, feat_set, drop = FALSE])
  keep     <- apply(X_tr_raw, 2, var, na.rm = TRUE) > 0 & colSums(is.na(X_tr_raw)) == 0
  X_tr_raw <- X_tr_raw[, keep, drop = FALSE]
  feats_in_model <- colnames(X_tr_raw)

  y_tr <- factor(train_imp$tx, levels = dose_levels_or_3dose, ordered = TRUE)

  # Training z-scoring; reuse the model strain's center/SD to scale the test set.
  tr_center <- colMeans(X_tr_raw)
  tr_sd     <- apply(X_tr_raw, 2, sd)
  tr_sd[tr_sd == 0] <- 1
  X_tr_s <- scale(X_tr_raw, center = tr_center, scale = tr_sd)

  fit <- ordinalNet(x = X_tr_s, y = y_tr,
                    family = "cumulative", link = "logit",
                    alpha = 1, standardize = FALSE, maxiterOut = 500)
  best_lambda_idx <- which.min(fit$aic)

  # Scale test features INTO the training space (model strain center/SD).
  X_te_raw <- as.matrix(test_imp[, feats_in_model, drop = FALSE])
  X_te_s   <- scale(X_te_raw, center = tr_center, scale = tr_sd)
  if (!is.matrix(X_te_s)) X_te_s <- matrix(X_te_s, nrow = nrow(test_imp))

  probs <- predict(fit, newx = X_te_s, whichLambda = best_lambda_idx, type = "response")
  probs <- matrix(as.numeric(probs), nrow = nrow(test_imp))

  list(
    probs       = probs,
    y_true      = factor(test_imp$tx, levels = dose_levels_or_3dose, ordered = TRUE),
    dose_levels = dose_levels_or_3dose
  )
}

# Helper: cross-prediction metrics from a predicted-probability matrix.
#   rps_skill — RPS skill vs the test strain's marginal dose proportions (the
#               no-skill base-rate benchmark for that test set).
#   accuracy  — exact-class agreement.
#   macro_f1  — unweighted mean per-class F1 across the three doses.
or_cross_metrics <- function(probs, y_true, dose_levels) {
  K        <- length(dose_levels)
  true_idx <- as.integer(y_true)
  n_obs    <- length(true_idx)

  # Per-obs RPS and a per-obs null built from the test strain's marginal props.
  null_props <- as.numeric(table(y_true)[dose_levels]) / n_obs
  null_F     <- cumsum(null_props)[seq_len(K - 1)]
  rps_obs    <- numeric(n_obs)
  null_obs   <- numeric(n_obs)
  for (j in seq_len(n_obs)) {
    F_pred      <- cumsum(probs[j, ])[seq_len(K - 1)]
    O           <- as.integer(seq_len(K - 1) >= true_idx[j])
    rps_obs[j]  <- mean((F_pred - O)^2)
    null_obs[j] <- mean((null_F - O)^2)
  }
  rps_skill <- 1 - mean(rps_obs) / mean(null_obs)

  # Exact accuracy and macro-F1 from the confusion matrix.
  pred_cls <- factor(dose_levels[apply(probs, 1, which.max)], levels = dose_levels)
  cm       <- table(Predicted = pred_cls,
                    Actual    = factor(as.character(y_true), levels = dose_levels))
  accuracy <- sum(diag(cm)) / sum(cm)
  f1_per   <- vapply(dose_levels, function(cls) {
    tp <- cm[cls, cls]
    fp <- sum(cm[cls, ]) - tp
    fn <- sum(cm[, cls]) - tp
    pr <- if ((tp + fp) > 0) tp / (tp + fp) else 0
    rc <- if ((tp + fn) > 0) tp / (tp + fn) else 0
    if ((pr + rc) > 0) 2 * pr * rc / (pr + rc) else 0
  }, numeric(1))

  list(rps_skill = rps_skill, accuracy = accuracy, macro_f1 = mean(f1_per))
}

# Strain order for the matrix (display names + or_results keys).
cross_strains      <- sort(as.character(strains$strains))
cross_strain_keys  <- gsub("/", "", cross_strains)

# Build the long (model x test) performance table.
or_cross_performance <- NULL
for (model_strain in cross_strains) {
  model_key <- gsub("/", "", model_strain)

  for (test_strain in cross_strains) {
    if (test_strain == model_strain) {
      # Diagonal: reuse pre-computed k-fold CV self-performance.
      self      <- or_results[[model_key]]
      rps_skill <- self$rps_summary$value[self$rps_summary$metric == "RPS_skill_score"]
      row <- data.frame(model = model_strain, test = test_strain,
                        rps_skill = rps_skill,
                        accuracy  = self$or_overall$accuracy,
                        macro_f1  = self$or_overall$f_beta)
    } else {
      # Off-diagonal: fit fresh, predict held-out strain.
      fit_out <- fit_or_cross(model_strain, test_strain)
      m       <- or_cross_metrics(fit_out$probs, fit_out$y_true, fit_out$dose_levels)
      row <- data.frame(model = model_strain, test = test_strain,
                        rps_skill = m$rps_skill,
                        accuracy  = m$accuracy,
                        macro_f1  = m$macro_f1)
    }
    or_cross_performance <- if (is.null(or_cross_performance)) row else rbind(or_cross_performance, row)
  }
}

dir.create(or_cross_path, showWarnings = FALSE, recursive = TRUE)
write.csv(or_cross_performance,
          paste0(or_cross_path, "cross_strain_model_performance.csv"),
          row.names = FALSE)


# =============================================================================
# Ordinal Regression: Cross-Strain Model Performance — Heatmap
# =============================================================================
#
# Renders the cross-strain RPS skill matrix as a ComplexHeatmap tile plot.
# The palette is diverging because RPS skill can be negative (worse than the
# base-rate null): red (< 0) -> white (0) -> steel blue (-> 1).

# Diverging color scale spanning the skill-score range.
or_skill_col_fun <- colorRamp2(
  c(-0.3, 0, 0.5, 1),
  c("#C84630", "#FFFFFF", "#89C4E1", "#08306B")
)

# Local heatmap helper (no activity-group splits — only four strains here).
#   df      — long data frame with columns model, test, and the measure column
#   measure — metric column name to display
#   numbers — if TRUE, print rounded values in each cell
plot_or_cross_heatmap <- function(df, measure, cell_size = 8, numbers = FALSE) {
  wide_df <- df %>%
    dplyr::select(dplyr::all_of(c("model", "test", measure))) %>%
    tidyr::pivot_wider(names_from = test, values_from = dplyr::all_of(measure))

  mat <- as.matrix(wide_df[, -1])
  rownames(mat) <- wide_df$model
  # Order rows and columns consistently.
  mat <- mat[cross_strains, cross_strains, drop = FALSE]

  cell_size     <- unit(cell_size, "mm")
  measure_label <- gsub("_", " ", measure) %>% tools::toTitleCase()

  cell_fun <- if (numbers) {
    function(j, i, x, y, width, height, fill) {
      grid.text(sprintf("%.2f", mat[i, j]), x, y,
                gp = gpar(fontsize = 8,
                          col = ifelse(mat[i, j] < 0.5, "black", "white")))
    }
  } else NULL

  Heatmap(
    mat,
    name              = measure_label,
    col               = or_skill_col_fun,
    cluster_rows      = FALSE,
    cluster_columns   = FALSE,
    row_title         = "Model",
    column_title      = "Test Group",
    column_title_side = "bottom",
    row_names_side    = "left",
    width             = ncol(mat) * cell_size,
    height            = nrow(mat) * cell_size,
    cell_fun          = cell_fun,
    row_names_gp      = gpar(fontsize = 12),
    column_names_gp   = gpar(fontsize = 12),
    row_title_gp      = gpar(fontsize = 16),
    column_title_gp   = gpar(fontsize = 16),
    column_names_rot  = 45,
    heatmap_legend_param = list(
      title_gp  = gpar(fontsize = 12),
      labels_gp = gpar(fontsize = 12)
    )
  )
}

or_heatmap.width  <- 5
or_heatmap.height <- 4.5

pdf(paste0(or_cross_path, "OR_RPS_skill_heatmap.pdf"),
    width = or_heatmap.width, height = or_heatmap.height, bg = "transparent")
draw(plot_or_cross_heatmap(or_cross_performance, "rps_skill"),
     heatmap_legend_side = "right", padding = unit(c(2, 2, 2, 2), "mm"),
     background = "transparent")
dev.off()

pdf(paste0(or_cross_path, "OR_RPS_skill_heatmap_vals.pdf"),
    width = or_heatmap.width, height = or_heatmap.height, bg = "transparent")
draw(plot_or_cross_heatmap(or_cross_performance, "rps_skill", numbers = TRUE),
     heatmap_legend_side = "right", padding = unit(c(2, 2, 2, 2), "mm"),
     background = "transparent")
dev.off()



# =============================================================================
# Map single dose withdrawal observations onto CLM models
# =============================================================================

#
# The "Acute" cohort received a 4th, intermediate opioid exposure that was NOT
# used to train any model. Here we project these mice through the already-fitted
# All-strains and C57BL/6J CLMs (no refit, no leakage) to assign each mouse a
# latent withdrawal score (eta') and a predicted dose class, then compare them to
# the training mice. Hypothesis: Acute mice fall between Naive/Baseline and Low.

# ---- Step 2: Build and impute the Acute cohort (same approach as training) ----
# Mirror the 3-dose / 4-strain column selection so metadata and feature columns
# match the training frame. Do NOT re-run NA filtering: the fitted models dictate
# the feature set; the Acute frame only needs to supply those features.
data.nextflow.acute <- data.nextflow.raw %>%
  filter(tx == "Acute", inter_inj == 120, strain == "C57BL/6J") %>%
  dplyr::select(!x0:x149) %>%
  dplyr::select(!c(ll, inter_inj, file_name, pen_id, cohort))

# Median-impute by strain x tx (a single C57BL/6J x Acute group here). Any feature
# that is all-NA across the cohort stays NaN and is caught by project_onto_or().
data.nextflow.acute_imputed <- median_imputation_by_strain_and_tx(data.nextflow.acute)


# ---- Step 3: Projection helper ----
# Project a held-out cohort through an already-fitted CLM (no refit, no leakage).
# Scales new data into the model's training center/SD space, then computes the
# negated linear predictor (latent withdrawal score eta') and predicted class probs.
# Aborts with an explicit list if any model feature is unavailable or all-NA.
project_onto_or <- function(res, newdata_imputed) {
  feats <- res$feature_names

  # Abort & report if any model feature is unavailable or still NA after imputation.
  missing_cols <- setdiff(feats, colnames(newdata_imputed))
  present      <- intersect(feats, colnames(newdata_imputed))
  X_present    <- as.matrix(newdata_imputed[, present, drop = FALSE])
  na_feats     <- present[colSums(is.na(X_present)) > 0]   # all-NA -> NaN after impute
  if (length(missing_cols) || length(na_feats)) {
    stop("Cannot project: model features unavailable in cohort.\n",
         "  Absent columns: ",
         if (length(missing_cols)) paste(missing_cols, collapse = ", ") else "(none)", "\n",
         "  All-NA after imputation: ",
         if (length(na_feats)) paste(na_feats, collapse = ", ") else "(none)")
  }

  X_new   <- as.matrix(newdata_imputed[, feats, drop = FALSE])   # enforce model feature order
  X_new_s <- scale(X_new, center = res$X_center, scale = res$X_scale)
  if (!is.matrix(X_new_s)) X_new_s <- matrix(X_new_s, nrow = nrow(X_new))

  eta   <- -as.numeric(X_new_s %*% res$beta_vec)                 # same negation as training
  probs <- predict(res$fit_or, newx = X_new_s,
                   whichLambda = res$best_lambda_idx, type = "response")
  probs <- matrix(as.numeric(probs), nrow = nrow(X_new),
                  dimnames = list(NULL, res$dose_levels))

  list(eta        = eta,
       probs      = probs,
       pred_class = res$dose_levels[apply(probs, 1, which.max)])
}


# ---- Step 4: Per-mouse table + cohort summary ----
# Builds a per-mouse table (eta', class probabilities, predicted class, and which
# threshold interval eta' lands in) and a cohort-level summary that contrasts the
# Acute mean eta' against the training-group means — the quantitative hypothesis test.
make_acute_table <- function(res, proj, mouse_ids) {
  # findInterval against the sorted thresholds maps eta' onto an ordinal region.
  thr_sorted <- sort(as.numeric(res$thresholds))
  region     <- res$dose_levels[findInterval(proj$eta, thr_sorted) + 1L]

  data.frame(
    mouse_id         = mouse_ids,
    eta_score        = round(proj$eta, 4),
    P_Naive          = round(proj$probs[, res$dose_levels[1]], 4),
    P_Low            = round(proj$probs[, res$dose_levels[2]], 4),
    P_High           = round(proj$probs[, res$dose_levels[3]], 4),
    pred_class       = proj$pred_class,
    pred_class_label = unname(res$dose_labels[proj$pred_class]),
    threshold_region = region,
    stringsAsFactors = FALSE
  )
}

make_acute_summary <- function(res, proj) {
  train_means <- tapply(res$or_scores$eta_score, res$or_scores$dose, mean)
  class_frac  <- as.numeric(
    table(factor(proj$pred_class, levels = res$dose_levels)) / length(proj$eta)
  )
  data.frame(
    metric = c(paste0("train_mean_eta_", res$dose_levels),
               "acute_mean_eta", "acute_median_eta",
               paste0("acute_frac_pred_", res$dose_levels)),
    value  = round(c(as.numeric(train_means[res$dose_levels]),
                     mean(proj$eta), median(proj$eta),
                     class_frac), 4)
  )
}


# ---- Step 5: Standalone comparison figures (model figures left untouched) ----
acute_group_levels <- c("Naive", "Acute", "10-50_1/day", "20-100_2/day")

# 5a. Latent-score strip: training scores + Acute, ordered Naive -> Acute -> Low -> High.
build_acute_strip <- function(res, proj) {
  comb <- rbind(
    data.frame(dose = as.character(res$or_scores$dose),
               eta_score = res$or_scores$eta_score),
    data.frame(dose = "Acute", eta_score = proj$eta)
  )
  comb$dose <- factor(comb$dose, levels = acute_group_levels)
  labels    <- c(res$dose_labels, "Acute" = "Acute")

  ggplot(comb, aes(x = eta_score, y = dose, color = dose)) +
    geom_vline(xintercept = res$thresholds,
               linetype = "dashed", color = "grey40", linewidth = 0.6) +
    geom_jitter(width = 0, height = 0.15, alpha = 0.6, size = 2.25) +
    stat_summary(geom = "crossbar",
                 fun = mean, fun.min = mean, fun.max = mean,
                 width = 0.4, color = "black", linewidth = 0.5) +
    labs(x = "Latent Withdrawal Score", y = NULL) +
    theme_strain_deltas() +
    theme(
      axis.text.y  = element_text(angle = 0, color = "black"),
      axis.text.x  = element_text(color = "black"),
      axis.ticks.x = element_line(),
      axis.title.x = element_text(size = 12, face = "bold"),
      legend.position = "none"
    ) +
    scale_color_manual(values = withdrawal_dose_response_colors) +
    scale_y_discrete(limits = acute_group_levels, labels = labels)
}

# 5b. Latent density + rug: plot_or_latent_diagram() look extended with a 4th
#     (Acute) kernel density curve and rug, built standalone. bw is fixed at the
#     same 1 as plot_or_latent_diagram() -- change all three together or the
#     projection panels stop being comparable to the per-model panel.
build_acute_latent <- function(res, proj, n_pts = 400L, x_pad = 1.5, bw = 1) {
  all_scores <- rbind(
    data.frame(eta_score = res$or_scores$eta_score,
               dose = as.character(res$or_scores$dose)),
    data.frame(eta_score = proj$eta, dose = "Acute")
  )
  all_scores$dose <- factor(all_scores$dose, levels = acute_group_levels)

  eta_vec <- all_scores$eta_score
  x_lo    <- min(eta_vec) - x_pad
  x_hi    <- max(eta_vec) + x_pad
  x_seq   <- seq(x_lo, x_hi, length.out = n_pts)

  dens_df <- do.call(rbind, lapply(acute_group_levels, function(grp) {
    data.frame(x    = x_seq,
               y    = stats::density(all_scores$eta_score[all_scores$dose == grp],
                                     bw = bw, from = x_lo, to = x_hi, n = n_pts)$y,
               dose = factor(grp, levels = acute_group_levels))
  }))
  labels <- c(res$dose_labels, "Acute" = "Acute")

  ggplot() +
    geom_line(data = dens_df, aes(x = x, y = y, color = dose), linewidth = 0.9) +
    geom_vline(xintercept = res$thresholds,
               linetype = "dashed", color = "grey40", linewidth = 0.6) +
    geom_rug(data = all_scores, aes(x = eta_score, color = dose),
             sides = "b", alpha = 0.6, linewidth = 0.35,
             length = unit(0.1, "npc")) +
    scale_color_manual(values = withdrawal_dose_response_colors,
                       labels = labels, name = "Dose") +
    scale_y_continuous(expand = expansion(mult = c(0.13, 0.05))) +
    labs(x = "Latent Withdrawal Score", y = "Density") +
    theme_classic(base_size = 12) +
    theme_transparent_bg() +
    theme(legend.position = "right",
          axis.title = element_text(size = 12, face = "bold"),
          axis.text  = element_text(color = "black"))
}

# 5c. Predicted-probability stacked bars: one bar per Acute mouse, ordered by eta'.
build_acute_probbars <- function(res, proj, mouse_ids) {
  K <- length(res$dose_levels)
  prob_long <- data.frame(
    mouse = rep(mouse_ids, times = K),
    dose  = factor(rep(res$dose_levels, each = length(mouse_ids)),
                   levels = res$dose_levels),
    prob  = as.numeric(proj$probs)
  )
  prob_long$mouse <- factor(prob_long$mouse,
                            levels = mouse_ids[order(proj$eta)])

  ggplot(prob_long, aes(x = mouse, y = prob, fill = dose)) +
    geom_col(color = "black", linewidth = 0.2) +
    scale_fill_manual(values = withdrawal_dose_response_colors,
                      labels = res$dose_labels, name = "Predicted class") +
    labs(x = "Acute mouse (ordered by latent score)",
         y = "Predicted probability") +
    theme_classic(base_size = 12) +
    theme_transparent_bg() +
    theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5, size = 8),
          axis.title  = element_text(size = 12, face = "bold"))
}

# 5d. Combined latent + score figure, laid out like the per-model
#     OR_latent_score_combined.pdf: density diagram on top, score strip below,
#     sharing one x-axis. No new analysis -- 5a and 5b are reused and only
#     restyled, mirroring the fig_latent_top / fig_scores_bottom treatment in
#     build_or_figures().
#
#   - Both panels get identical x limits so they register when stacked. The range
#     spans training + Acute scores (5b already pads to that range), unlike the
#     per-model figure which only needs the training scores.
#   - Top panel drops its x-axis (the strip below carries the shared one), drops
#     its legend, and gains a panel border.
#   - Bottom panel restores x ticks/labels, drops the title slot, and blanks the
#     dose labels on y. Blanking is required, not cosmetic: print_fixed_panel_size_multi()
#     binds the grobs with size = "first", so the strip inherits the density
#     panel's narrower left margin and long labels such as "20-100_2/day" would
#     be clipped. Row order is Naive -> Acute -> Low -> High, as in 5a, and the
#     labelled version remains available in acute_scores_strip.pdf.
#   - Facing margins are zeroed so the two panels meet without a gap.
build_acute_combined <- function(res, proj, x_pad = 1.5) {

  eta_all <- c(res$or_scores$eta_score, proj$eta)
  x_lims  <- c(min(eta_all) - x_pad, max(eta_all) + x_pad)

  fig_latent_top <- build_acute_latent(res, proj, x_pad = x_pad) +
    scale_x_continuous(limits = x_lims) +
    labs(x = NULL) +
    theme(
      legend.position = "none",
      axis.text.x  = element_blank(),
      axis.ticks.x = element_blank(),
      axis.title.x = element_blank(),
      axis.line    = element_blank(),
      axis.title.y = element_text(size = 21, face = "plain"),
      panel.border = element_rect(fill = NA, color = "black", linewidth = 0.5),
      plot.margin  = margin(5.5, 5.5, 0, 5.5)       # remove bottom gap
    )

  fig_scores_bottom <- build_acute_strip(res, proj) +
    scale_x_continuous(limits = x_lims) +
    labs(x = "Latent Withdrawal Score") +
    theme(
      axis.text.y  = element_blank(),
      axis.text.x  = element_text(color = "black", size = 13),
      # margin(t = 0) matches the per-model figure's canvas height exactly. There
      # fig_scores blanks axis.title.x before fig_scores_bottom re-creates it, so
      # the element has no margin to inherit; 5a sets a title, so without this the
      # ggplot2 default (t = base_size/4 = 2.75 pt) survives and the page comes
      # out 0.038 in taller. Drop the margin argument for default spacing.
      axis.title.x = element_text(size = 21, face = "plain", margin = margin(t = 0)),
      axis.ticks.x = element_line(),
      plot.title   = element_blank(),
      plot.margin  = margin(0, 5.5, 5.5, 5.5)       # remove top gap
    )

  list(fig_latent_top    = fig_latent_top,
       fig_scores_bottom = fig_scores_bottom)
}


# ---- Step 6: Project through both models and write outputs ----
acute_out_base <- paste0(or_base_path, "acute_projection/")
acute_models   <- c("all_strains" = "all_strains", "C57BL6J" = "C57BL6J")
acute_ids      <- data.nextflow.acute_imputed$mouse_id

acute_proj <- list()
for (m in names(acute_models)) {
  res  <- or_results[[acute_models[[m]]]]
  proj <- project_onto_or(res, data.nextflow.acute_imputed)
  acute_proj[[m]] <- proj

  out_path <- paste0(acute_out_base, m, "/")
  dir.create(out_path, showWarnings = FALSE, recursive = TRUE)

  write.csv(make_acute_table(res, proj, acute_ids),
            paste0(out_path, "acute_projection_scores.csv"), row.names = FALSE)
  write.csv(make_acute_summary(res, proj),
            paste0(out_path, "acute_projection_summary.csv"), row.names = FALSE)

  print_fixed_panel_size(build_acute_strip(res, proj),
                         paste0(out_path, "acute_scores_strip.pdf"), 4, 1.5)
  print_fixed_panel_size(build_acute_latent(res, proj),
                         paste0(out_path, "acute_latent_diagram.pdf"), 4, 1.4)
  print_fixed_panel_size(build_acute_probbars(res, proj, acute_ids),
                         paste0(out_path, "acute_pred_probabilities.pdf"), 4, 2.5)

  # Stacked latent + score panel; same geometry as OR_latent_score_combined.pdf
  acute_combined <- build_acute_combined(res, proj)
  print_fixed_panel_size_multi(
    list(acute_combined$fig_latent_top, acute_combined$fig_scores_bottom),
    paste0(out_path, "acute_latent_score_combined.pdf"),
    panel_width   = 5,
    panel_heights = c(1.4, 1.07)
  )
}


# =============================================================================
# Map NAL withdrawal observations onto CLM models
# =============================================================================

#
# The "NAL" cohort is a held-out C57BL/6J treatment group that was NOT used to
# train any model. As with the Acute projection above, we push these mice through
# the already-fitted All-strains and C57BL/6J CLMs (no refit, no leakage) to assign
# each mouse a latent withdrawal score (eta') and a predicted dose class, then
# compare them to the training mice. The generic helpers project_onto_or() and
# make_acute_table() are reused verbatim; only the summary/figure builders are
# re-labelled for NAL.

# ---- Step 2: Build and impute the NAL cohort (same approach as training) ----
# Mirror the 3-dose / 4-strain column selection so metadata and feature columns
# match the training frame. NOTE: unlike the Acute cohort (inter_inj == 120), the
# NAL C57BL/6J mice all have inter_inj == 30, so the filter uses 30 here (120 would
# return 0 rows). Do NOT re-run NA filtering: the fitted models dictate the feature
# set; the NAL frame only needs to supply those features.
data.nextflow.nal <- data.nextflow.raw %>%
  filter(tx == "NAL", inter_inj == 30, strain == "C57BL/6J") %>%
  dplyr::select(!x0:x149) %>%
  dplyr::select(!c(ll, inter_inj, file_name, pen_id, cohort))

# Median-impute by strain x tx (a single C57BL/6J x NAL group here). Any feature
# that is all-NA across the cohort stays NaN and is caught by project_onto_or().
data.nextflow.nal_imputed <- median_imputation_by_strain_and_tx(data.nextflow.nal)


# ---- Step 4: Cohort summary (per-mouse table reuses make_acute_table) ----
# Same structure as make_acute_summary(); only the NAL-specific metric labels differ.
make_nal_summary <- function(res, proj) {
  train_means <- tapply(res$or_scores$eta_score, res$or_scores$dose, mean)
  class_frac  <- as.numeric(
    table(factor(proj$pred_class, levels = res$dose_levels)) / length(proj$eta)
  )
  data.frame(
    metric = c(paste0("train_mean_eta_", res$dose_levels),
               "nal_mean_eta", "nal_median_eta",
               paste0("nal_frac_pred_", res$dose_levels)),
    value  = round(c(as.numeric(train_means[res$dose_levels]),
                     mean(proj$eta), median(proj$eta),
                     class_frac), 4)
  )
}


# ---- Step 5: Standalone comparison figures (model figures left untouched) ----
# NAL placed right after Naive; coloured grey (extend the palette locally so utils.R
# is untouched).
nal_group_levels <- c("Naive", "NAL", "10-50_1/day", "20-100_2/day")
nal_colors       <- c(withdrawal_dose_response_colors, "NAL" = "#7A7A7A")

# 5a. Latent-score strip: training scores + NAL, ordered Naive -> NAL -> Low -> High.
build_nal_strip <- function(res, proj) {
  comb <- rbind(
    data.frame(dose = as.character(res$or_scores$dose),
               eta_score = res$or_scores$eta_score),
    data.frame(dose = "NAL", eta_score = proj$eta)
  )
  comb$dose <- factor(comb$dose, levels = nal_group_levels)
  labels    <- c(res$dose_labels, "NAL" = "NAL")

  ggplot(comb, aes(x = eta_score, y = dose, color = dose)) +
    geom_vline(xintercept = res$thresholds,
               linetype = "dashed", color = "grey40", linewidth = 0.6) +
    geom_jitter(width = 0, height = 0.15, alpha = 0.6, size = 2.25) +
    stat_summary(geom = "crossbar",
                 fun = mean, fun.min = mean, fun.max = mean,
                 width = 0.4, color = "black", linewidth = 0.5) +
    labs(x = "Latent Withdrawal Score", y = NULL) +
    theme_strain_deltas() +
    theme(
      axis.text.y  = element_text(angle = 0, color = "black"),
      axis.text.x  = element_text(color = "black"),
      axis.ticks.x = element_line(),
      axis.title.x = element_text(size = 12, face = "bold"),
      legend.position = "none"
    ) +
    scale_color_manual(values = nal_colors) +
    scale_y_discrete(limits = nal_group_levels, labels = labels)
}

# 5b. Latent density + rug: plot_or_latent_diagram() look extended with a 4th
#     (NAL) kernel density curve and rug, built standalone. bw is fixed at the
#     same 1 as plot_or_latent_diagram() -- change all three together or the
#     projection panels stop being comparable to the per-model panel.
build_nal_latent <- function(res, proj, n_pts = 400L, x_pad = 1.5, bw = 1) {
  all_scores <- rbind(
    data.frame(eta_score = res$or_scores$eta_score,
               dose = as.character(res$or_scores$dose)),
    data.frame(eta_score = proj$eta, dose = "NAL")
  )
  all_scores$dose <- factor(all_scores$dose, levels = nal_group_levels)

  eta_vec <- all_scores$eta_score
  x_lo    <- min(eta_vec) - x_pad
  x_hi    <- max(eta_vec) + x_pad
  x_seq   <- seq(x_lo, x_hi, length.out = n_pts)

  dens_df <- do.call(rbind, lapply(nal_group_levels, function(grp) {
    data.frame(x    = x_seq,
               y    = stats::density(all_scores$eta_score[all_scores$dose == grp],
                                     bw = bw, from = x_lo, to = x_hi, n = n_pts)$y,
               dose = factor(grp, levels = nal_group_levels))
  }))
  labels <- c(res$dose_labels, "NAL" = "NAL")

  ggplot() +
    geom_line(data = dens_df, aes(x = x, y = y, color = dose), linewidth = 0.9) +
    geom_vline(xintercept = res$thresholds,
               linetype = "dashed", color = "grey40", linewidth = 0.6) +
    geom_rug(data = all_scores, aes(x = eta_score, color = dose),
             sides = "b", alpha = 0.6, linewidth = 0.35,
             length = unit(0.1, "npc")) +
    scale_color_manual(values = nal_colors,
                       labels = labels, name = "Dose") +
    scale_y_continuous(expand = expansion(mult = c(0.13, 0.05))) +
    labs(x = "Latent Withdrawal Score", y = "Density") +
    theme_classic(base_size = 12) +
    theme_transparent_bg() +
    theme(legend.position = "right",
          axis.title = element_text(size = 12, face = "bold"),
          axis.text  = element_text(color = "black"))
}

# 5c. Predicted-probability stacked bars: one bar per NAL mouse, ordered by eta'.
build_nal_probbars <- function(res, proj, mouse_ids) {
  K <- length(res$dose_levels)
  prob_long <- data.frame(
    mouse = rep(mouse_ids, times = K),
    dose  = factor(rep(res$dose_levels, each = length(mouse_ids)),
                   levels = res$dose_levels),
    prob  = as.numeric(proj$probs)
  )
  prob_long$mouse <- factor(prob_long$mouse,
                            levels = mouse_ids[order(proj$eta)])

  ggplot(prob_long, aes(x = mouse, y = prob, fill = dose)) +
    geom_col(color = "black", linewidth = 0.2) +
    scale_fill_manual(values = withdrawal_dose_response_colors,
                      labels = res$dose_labels, name = "Predicted class") +
    labs(x = "NAL mouse (ordered by latent score)",
         y = "Predicted probability") +
    theme_classic(base_size = 12) +
    theme_transparent_bg() +
    theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5, size = 8),
          axis.title  = element_text(size = 12, face = "bold"))
}

# 5d. Combined latent + score figure, laid out like the per-model
#     OR_latent_score_combined.pdf: density diagram on top, score strip below,
#     sharing one x-axis. No new analysis -- 5a and 5b are reused and only
#     restyled, mirroring the fig_latent_top / fig_scores_bottom treatment in
#     build_or_figures().
#
#   - Both panels get identical x limits so they register when stacked. The range
#     spans training + NAL scores (5b already pads to that range), unlike the
#     per-model figure which only needs the training scores.
#   - Top panel drops its x-axis (the strip below carries the shared one), drops
#     its legend, and gains a panel border.
#   - Bottom panel restores x ticks/labels, drops the title slot, and blanks the
#     dose labels on y. Blanking is required, not cosmetic: print_fixed_panel_size_multi()
#     binds the grobs with size = "first", so the strip inherits the density
#     panel's narrower left margin and long labels such as "20-100_2/day" would
#     be clipped. Row order is Naive -> NAL -> Low -> High, as in 5a, and the
#     labelled version remains available in nal_scores_strip.pdf.
#   - Facing margins are zeroed so the two panels meet without a gap.
build_nal_combined <- function(res, proj, x_pad = 1.5) {

  eta_all <- c(res$or_scores$eta_score, proj$eta)
  x_lims  <- c(min(eta_all) - x_pad, max(eta_all) + x_pad)

  fig_latent_top <- build_nal_latent(res, proj, x_pad = x_pad) +
    scale_x_continuous(limits = x_lims) +
    labs(x = NULL) +
    theme(
      legend.position = "none",
      axis.text.x  = element_blank(),
      axis.ticks.x = element_blank(),
      axis.title.x = element_blank(),
      axis.line    = element_blank(),
      axis.title.y = element_text(size = 21, face = "plain"),
      panel.border = element_rect(fill = NA, color = "black", linewidth = 0.5),
      plot.margin  = margin(5.5, 5.5, 0, 5.5)       # remove bottom gap
    )

  fig_scores_bottom <- build_nal_strip(res, proj) +
    scale_x_continuous(limits = x_lims) +
    labs(x = "Latent Withdrawal Score") +
    theme(
      axis.text.y  = element_blank(),
      axis.text.x  = element_text(color = "black", size = 13),
      # margin(t = 0) matches the per-model figure's canvas height exactly. There
      # fig_scores blanks axis.title.x before fig_scores_bottom re-creates it, so
      # the element has no margin to inherit; 5a sets a title, so without this the
      # ggplot2 default (t = base_size/4 = 2.75 pt) survives and the page comes
      # out 0.038 in taller. Drop the margin argument for default spacing.
      axis.title.x = element_text(size = 21, face = "plain", margin = margin(t = 0)),
      axis.ticks.x = element_line(),
      plot.title   = element_blank(),
      plot.margin  = margin(0, 5.5, 5.5, 5.5)       # remove top gap
    )

  list(fig_latent_top    = fig_latent_top,
       fig_scores_bottom = fig_scores_bottom)
}


# ---- Step 6: Project through both models and write outputs ----
nal_out_base <- paste0(or_base_path, "nal_projection/")
nal_models   <- c("all_strains" = "all_strains", "C57BL6J" = "C57BL6J")
nal_ids      <- data.nextflow.nal_imputed$mouse_id

nal_proj <- list()
for (m in names(nal_models)) {
  res  <- or_results[[nal_models[[m]]]]
  proj <- project_onto_or(res, data.nextflow.nal_imputed)
  nal_proj[[m]] <- proj

  out_path <- paste0(nal_out_base, m, "/")
  dir.create(out_path, showWarnings = FALSE, recursive = TRUE)

  write.csv(make_acute_table(res, proj, nal_ids),
            paste0(out_path, "nal_projection_scores.csv"), row.names = FALSE)
  write.csv(make_nal_summary(res, proj),
            paste0(out_path, "nal_projection_summary.csv"), row.names = FALSE)

  print_fixed_panel_size(build_nal_strip(res, proj),
                         paste0(out_path, "nal_scores_strip.pdf"), 4, 1.5)
  print_fixed_panel_size(build_nal_latent(res, proj),
                         paste0(out_path, "nal_latent_diagram.pdf"), 4, 1.4)
  print_fixed_panel_size(build_nal_probbars(res, proj, nal_ids),
                         paste0(out_path, "nal_pred_probabilities.pdf"), 4, 2.5)

  # Stacked latent + score panel; same geometry as OR_latent_score_combined.pdf
  nal_combined <- build_nal_combined(res, proj)
  print_fixed_panel_size_multi(
    list(nal_combined$fig_latent_top, nal_combined$fig_scores_bottom),
    paste0(out_path, "nal_latent_score_combined.pdf"),
    panel_width   = 5,
    panel_heights = c(1.4, 1.07)
  )
}
