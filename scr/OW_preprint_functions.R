
# Color palettes for withdrawal groups----

#Pallet for withdrawal vs baseline figures
withdrawal_colors <- c(
  "Naive" = "#2C5F8D",      # Deep blue
  "10-50_1/day" = "#C84630"   # Deep red
)



# Main theme function for sPCA/LDA plots----
theme_sPCA_LDA <- function(base_size = 11, base_family = "") {
  theme_minimal(base_size = base_size, base_family = base_family) +
    theme(
      # Remove legend
      legend.position = "none",
      
      # Panel styling - clean and minimal
      panel.grid.major = element_blank(),
      panel.grid.minor = element_blank(),
      panel.background = element_rect(fill = "white", color = NA),
      panel.border = element_rect(fill = NA, color = "black", linewidth = 0.5),
      
      # Axis styling - no ticks
      axis.line = element_blank(),
      axis.ticks = element_blank(),
      axis.text = element_text(color = "black", size = rel(0.9)),
      axis.title = element_text(color = "black", size = rel(1.0), face = "bold"),
      
      # Plot styling
      plot.background = element_rect(fill = "white", color = NA),
      plot.title = element_text(face = "bold", size = rel(1.2), hjust = 0.5),
      plot.margin = margin(10, 10, 10, 10)
    )
}

# Main theme function for strain delta plots----
theme_strain_deltas <- function(base_size = 11, base_family = "") {
  theme_minimal(base_size = base_size, base_family = base_family) +
    theme(
      # Remove legend
      legend.position = "none",
      
      # Panel styling - clean and minimal
      panel.grid.major = element_blank(),
      panel.grid.minor = element_blank(),
      panel.background = element_rect(fill = "white", color = NA),
      panel.border = element_rect(fill = NA, color = "black", linewidth = 0.5),
      
      # Axis styling - no ticks
      axis.line = element_blank(),
      axis.ticks = element_blank(),
      axis.text = element_text(color = "black", size = rel(0.9)),
      axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1, face = "bold"),
      axis.title = element_text(color = "black", size = rel(1.0), face = "bold"),
      
      # Plot styling
      plot.background = element_rect(fill = "white", color = NA),
      plot.title = element_text(face = "bold", size = rel(1.2), hjust = 0.5),
      plot.margin = margin(10, 10, 10, 10)
    )
}
# Main theme function for Up set plot----
theme_up_set <- function(base_size = 11, base_family = "") {
  theme_minimal(base_size = base_size, base_family = base_family) +
    theme(
      # Remove legend
      legend.position = "none",
      
      # Panel styling - clean and minimal
      panel.grid.major = element_blank(),
      panel.grid.minor = element_blank(),
      panel.background = element_rect(fill = "white", color = NA),
      panel.border = element_rect(fill = NA, color = "black", linewidth = 0.5),
      
      # Axis styling
      axis.line = element_blank(),
      axis.text.y = element_text(color = "transparent"),
      axis.text = element_text(color = "black", size = rel(0.9)),
      #axis.title = element_text(color = "black", size = rel(1.0), face = "bold"),
      axis.title = element_text(color = "black", size = rel(.8)),
      axis.title.y = element_text(vjust = -32),
      
      # Plot styling
      plot.background = element_rect(fill = "white", color = NA),
      plot.title = element_text(face = "bold", size = rel(1.2), hjust = 0.5),
      plot.margin = margin(10, 10, 10, 10)
    ) +
    theme_combmatrix(
      combmatrix.label.text = element_text(size = 7.5, color = "black"),
      combmatrix.panel.point.size = 1.75,
      combmatrix.panel.line.size = .5,
      combmatrix.panel.striped.fill = c("white", "grey95"),
      combmatrix.label.height = unit(1, "in")
    )
}


#Function to fix panel heights when exporting pdfs----

print_fixed_panel_size <- function(plot_object, filename, width = 3, height = 2.5) {
  
  h = unit(height, "in")
  w = unit(width, "in")
  
  g <- ggplotGrob(plot_object)
  # Find the panel
  panel_idx <- g$layout[g$layout$name == "panel", ]
  # Set fixed dimensions
  g$widths[panel_idx$l] <- w
  g$heights[panel_idx$t] <- h
  width <- convertWidth(sum(g$widths), "in", valueOnly = TRUE)
  height <- convertHeight(sum(g$heights), "in", valueOnly = TRUE)
  
  # Export with exact dimensions
  pdf(filename, width = width, height = height)
  grid.draw(g)
  dev.off()
  
}


#make_na_summary----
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

#df <- data.nextflow.raw %>% filter(strain == "A/J")

make_na_summary <- function(df, by_strain = FALSE){

  if(by_strain){
    na_summary <- df %>%
    group_by(strain, tx) %>%
    summarise(
      n = n(),
      across(distance_traveled:median_rearpaw, list(
        n_na = ~sum(is.na(.)),
        n_not_na = ~sum(!is.na(.)),
        pct_na = ~round(mean(is.na(.)) * 100, 1)
      )),
      .groups = "drop"
    ) %>%
    pivot_longer(-c(strain, tx, n), names_to = c("feature", ".value"), names_pattern = "(.+)_(n_na|n_not_na|pct_na)")
  }else{
    na_summary <- df %>%
      group_by(tx) %>%
      summarise(
        n = n(),
        across(distance_traveled:median_rearpaw, list(
          n_na = ~sum(is.na(.)),
          n_not_na = ~sum(!is.na(.)),
          pct_na = ~round(mean(is.na(.)) * 100, 1)
        )),
        .groups = "drop"
      ) %>%
      pivot_longer(-c(tx, n), names_to = c("feature", ".value"), names_pattern = "(.+)_(n_na|n_not_na|pct_na)")
  }
  return(na_summary)
}



#filter_na_summary----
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
filter_na_summary <- function(df, perc_missing = 50, min_n_not_na = 3){
  df %>% 
    filter(
      pct_na >= perc_missing,
      n_not_na <= min_n_not_na
    ) %>% 
    group_by(feature) %>% 
    summarize(
      n = n()
    ) %>% 
    arrange(desc(n))
}


#Median imputation, no completion of missing baseline values----

#' Median Imputation by Strain and Treatment
#'
#' Performs median imputation on numeric variables within each strain-treatment 
#' combination group. Missing values are replaced with the median of observed 
#' values for that specific strain × treatment group.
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
#'   \item Edge cases: If all values within a strain × treatment group are 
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
  imputed_df <- df %>%
    group_by(strain, tx) %>%
    mutate(across(where(is.numeric), ~ ifelse(is.na(.), median(., na.rm = TRUE), .))) %>%
    ungroup()
  
  return(imputed_df)
  
}


#Median imputation, completion of missing values----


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

#Lets start the sPCA functions baybee!----

#Identify constant and near-constant columns in numeric cols----
#' Identify constant and near-constant columns
#' 
#' @param df A data frame
#' @return A data frame with columns: column, network_filename, outlier_value
identify_constant_cols <- function(df) {
  
  results <- lapply(names(df), function(col_name) {
    x <- df[[col_name]]
    
    # Skip non-numeric columns
    if (!is.numeric(x)) return(NULL)
    
    # Count occurrences of each unique value (excluding NA)
    tbl <- table(x, useNA = "no")
    n_unique <- length(tbl)
    
    # Completely constant (all same value)
    if (n_unique <= 1) {
      return(data.frame(
        feature = col_name,
        outlier_value = NA_real_
      ))
    }
    
    # Single outlier: exactly 2 unique values, one appears only once
    if (n_unique == 2 && min(tbl) == 1) {
      outlier_val <- as.numeric(names(tbl)[which.min(tbl)])
      
      return(data.frame(
        feature = col_name,
        outlier_value = outlier_val
      ))
    }
    
    return(NULL)
  })
  
  # Combine into single data frame
  do.call(rbind, Filter(Negate(is.null), results))
}



#Entire sPCA/LDA workflow----

sPCA_LDA_by_tx <- function(df, sPCA_ncomp = 15, first_pheno_col = 6){
  
  #Remove features with zero variance or one data point with varying value
  no_var_cols <- identify_constant_cols(df)
  
  if(!is.null(no_var_cols)){
    df <- df %>% dplyr::select(!c(no_var_cols$feature))
  }
  
  #Zscore transform
  df.zscore <- as.data.frame(sapply(df[first_pheno_col:ncol(df)], function(x) as.vector(scale(x))))
  
  #Create the sPCA object with n_comp components
  pca.results <- mixOmics::spca(df.zscore, ncomp = sPCA_ncomp)
  
  #Extract the explained variance of each PC, plot for visualization
  explained_var <- as.data.frame(pca.results[["prop_expl_var"]]) |> 
    rownames_to_column(var = "PC") |> 
    mutate(PC = str_remove(PC, "PC")) |> 
    mutate(PC = as.numeric(PC)) |> 
    ggplot(aes(PC, X)) +
    geom_col()
  
  #Make a dataframe with the first 2 principle components to plot
  dfpc <- pca.results$X %*% pca.results$loadings[[1]] |>
    bind_cols(df |> dplyr::select(strain, tx, network_filename)) |>
    mutate(strain = factor(strain),
           tx = factor(tx))
  
  #plot each mouse by the first 2 principle components, colored by tx
  p1 <- dfpc |>
    ggplot(aes(x = PC1, y = PC2, group = tx)) +
    geom_point(size = 1.75, aes(color = tx)) +
    #stat_ellipse(geom = "polygon", aes(color = tx), alpha = 0) +
    scale_color_manual(values = withdrawal_colors) +
    labs(
      x = paste0("PC1 (", round(pca.results$prop_expl_var$X[1], 2)*100, "%)"),
      y = paste0("PC2 (", round(pca.results$prop_expl_var$X[2], 2)*100, "%)")
    ) +
    theme_sPCA_LDA()
  
  
  #Plot the features loading to each LD
  df_loadings <- pca.results$loadings[[1]] |> as.data.frame() |>
    rownames_to_column(var = "Feature")
  
  p2 <- df_loadings |>
    ggplot(aes(x = Feature, y = PC1)) +
    geom_bar(stat = "identity") +
    theme_classic(base_size = 12) +
    labs(x = "Feature", y = "Loading") +
    theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5))
  
  
  #Generating the LDA from the sparse PCA
  Y <- df |> pull(tx) |> as.factor()
  res <- splsda(df.zscore, Y)
  
  #Create data frame with LDA loadings
  dff <- res$X %*% res$loadings[[1]] |>
    bind_cols(df |> dplyr::select(strain, tx, network_filename)) |>
    mutate(tx = factor(tx))
  
  
  p3 <- dff |> ggplot(aes(x = comp1, y = comp2)) + 
    geom_point(size = 1.75, aes(color = tx)) + 
    #stat_ellipse(geom = "polygon", aes(color = tx), alpha = 0, level = 0.99) + 
    scale_color_manual(values = withdrawal_colors) +
    #flabs(x = latex2exp::TeX("$LD_\\1$"), y = latex2exp::TeX("$LD_\\2$")) +
    labs(x = latex2exp::TeX("$\\textbf{LD}_{\\textbf{1}}$"), 
         y = latex2exp::TeX("$\\textbf{LD}_{\\textbf{2}}$")) +
    theme_sPCA_LDA()
    #theme_minimal(base_size = 12) +  
    #theme(axis.text.x = element_text(size = 12), axis.text.y = element_text(size = 12), 
    #      strip.text = element_text(size = 15), axis.title.x = element_text(size = 14), 
    #      axis.title.y = element_text(size = 14), legend.text = element_text(size=14), 
    #      legend.title = element_text(size=14)) + 
    #guides(color = guide_legend(title = "tx"))
  
  
  #Filter and order the LD feature for easier visualization
  df_loadings <- res$loadings[[1]] |> as.data.frame() |>
    rownames_to_column(var = "Feature") |>
    filter(abs(comp1) > 0.05)
  
  df_loadings$Feature <- factor(df_loadings$Feature, levels = df_loadings$Feature)
  
  
  df_loadings <- res$loadings[[1]] |> as.data.frame() |> rownames_to_column(var = "Feature") |> filter(abs(comp1) > 0.05)
  df_loadings$Feature <- factor(df_loadings$Feature, levels = df_loadings$Feature)
  p4 <- df_loadings |>
    ggplot(aes(x = Feature, y = comp1)) +
    geom_bar(stat = "identity", color = 'black') +
    theme_classic(base_size = 12) +
    labs(x = "Feature", y = latex2exp::TeX("Loading")) +
    theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5),
          axis.title.x = element_text(size = 14),
          axis.title.y = element_text(size = 14))
  
  
  output.list <- list(explained_var, p2, pca.results[["loadings"]][["X"]], dfpc, p1,
                           p3, dff, p4, res[["loadings"]][["X"]])
  
  names(output.list) <- c("fig_sPC_explained_var", "fig_sPCA_PC1_loadings", "df_sPCA_feature_loadings_df", "df_sPCA_vals_per_mouse", "fig_sPCA",
                          "fig_tx_LDA", "df_tx_LDA_val_per_mouse", "fig_tx_LDA_LD1_loadings", "df_tx_LDA_loadings")

  return(output.list)
}



#Screen for directionally consistend and altered phenotypes in the delta pheno df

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
