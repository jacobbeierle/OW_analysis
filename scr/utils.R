#' Bootstrap Confidence Interval for RPS Skill Score
#'
#' Computes a bootstrap confidence interval for the Ranked Probability Score
#' (RPS) skill score using paired resampling. The skill score is defined as
#' \code{1 - mean(rps_obs) / mean(null_rps_obs)}.
#'
#' @param rps_obs Numeric vector. Per-observation RPS values from the model
#'   (e.g., LOO-CV predictions from a cumulative link model).
#' @param null_rps_obs Numeric vector of the same length as \code{rps_obs}.
#'   Per-observation RPS values from the null (marginal) model.
#' @param B Integer. Number of bootstrap iterations. Default is 10000.
#' @param seed Integer. Random seed passed to \code{set.seed()} for
#'   reproducibility. Default is 42.
#' @param conf_level Numeric. Confidence level for the percentile interval.
#'   Default is 0.95.
#'
#' @return A named list with the following elements:
#'   \describe{
#'     \item{observed}{Numeric scalar. The observed RPS skill score.}
#'     \item{ci_lower}{Numeric scalar. Lower bound of the percentile CI.}
#'     \item{ci_upper}{Numeric scalar. Upper bound of the percentile CI.}
#'     \item{conf_level}{Numeric scalar. The confidence level used.}
#'     \item{boot_skills}{Numeric vector of length \code{B}. The bootstrap
#'       distribution of skill scores.}
#'   }
#'
#' @details
#' On each bootstrap iteration, a paired sample of indices (with replacement)
#' is drawn. Both \code{rps_obs} and \code{null_rps_obs} are resampled using
#' the same index vector, preserving the per-observation pairing. The skill
#' score is recomputed on each resample. The confidence interval is obtained
#' via the percentile method (\code{stats::quantile}).
#'
#' @examples
#' \dontrun{
#' result <- bootstrap_rps_skill(rps_obs, null_rps_obs, B = 10000, seed = 42)
#' cat(sprintf("Skill = %.3f [%.3f, %.3f]\n",
#'             result$observed, result$ci_lower, result$ci_upper))
#' }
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
  observed_skill <- 1 - mean(rps_obs) / mean(null_rps_obs)

  boot_skills <- numeric(B)
  for (b in seq_len(B)) {
    idx <- sample.int(n, replace = TRUE)
    boot_skills[b] <- 1 - mean(rps_obs[idx]) / mean(null_rps_obs[idx])
  }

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


#' Plot Latent Variable Distribution with Threshold Cutpoints
#'
#' For a proportional-odds CLM with logit link, the latent variable Y* is
#' logistic-distributed with location = \eqn{\eta} (linear predictor) and
#' scale = 1. This function draws one logistic density curve per dose group
#' (centred at the group-mean \eqn{\eta}), vertical dashed lines at each
#' estimated threshold \eqn{\tau_k}, and a rug of individual observed
#' \eqn{\eta} values coloured by group.
#'
#' @param res Named list returned by \code{run_or_pipeline()}.  Must contain:
#'   \code{or_scores} (data.frame with columns \code{dose} and
#'   \code{eta_score}), \code{eta_scores} (numeric vector), \code{thresholds}
#'   (named numeric vector), \code{dose_levels}, \code{dose_labels},
#'   \code{color_palette}.
#' @param n_pts Integer. Number of points used to draw each density curve.
#'   Default 400.
#' @param x_pad Numeric. Padding (in linear-predictor units) added to each
#'   side of the observed \eqn{\eta} range for the x-axis extent. Default 1.5.
#'
#' @return A \code{ggplot2} object (not written to disk).
#'
#' @details
#' Group-mean etas are derived from \code{res$or_scores$eta_score} grouped by
#' \code{res$or_scores$dose}.  The logistic density is computed via
#' \code{stats::dlogis(x, location = group_mean_eta, scale = 1)}.
#' Threshold labels (e.g. \code{"Naive|10-50_1/day"}) are taken from
#' \code{names(res$thresholds)} and placed at the top of the panel using
#' \code{y = Inf}.
#'
#' @examples
#' \dontrun{
#' fig <- plot_or_latent_diagram(or_results[["129S1SvlmJ"]])
#' print(fig)
#' }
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
    ggplot2::annotate("text",
                      x     = thresholds,
                      y     = Inf,
                      label = names(thresholds),
                      angle = 90, hjust = 1.1, vjust = 0.5,
                      size  = 3, color = "grey30") +
    ggplot2::geom_rug(data  = or_scores,
                      ggplot2::aes(x = eta_score, color = dose),
                      sides = "b", alpha = 0.6, linewidth = 0.35) +
    ggplot2::scale_color_manual(values = pal,
                                labels = dose_labels,
                                name   = "Dose") +
    ggplot2::labs(x = "Latent scale (\u03b7, linear predictor)",
                  y = "Density") +
    ggplot2::theme_classic(base_size = 12) +
    ggplot2::theme(
      legend.position = "right",
      axis.title      = ggplot2::element_text(size = 12, face = "bold"),
      axis.text       = ggplot2::element_text(color = "black")
    )
}
