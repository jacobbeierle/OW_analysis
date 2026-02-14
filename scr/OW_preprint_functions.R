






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
    select(all_of(c(id_col, mouse_level_groups))) |>
    distinct()
  
  # Get all timepoints that should exist
  all_timepoints <- unique(df[[time_col]])
  
  # Create complete skeleton: every mouse × every timepoint
  complete_skeleton <- mouse_factors |>
    crossing(!!sym(time_col) := all_timepoints)
  
  # Join back the original data (value columns only)
  df_complete <- complete_skeleton |>
    left_join(
      df |> select(all_of(c(id_col, time_col, value_cols))),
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

#Identify constant and near-constant columns----
#' Identify constant and near-constant columns
#' 
#' @param df A data frame (must contain an 'network_filename' column)
#' @return A data frame with columns: column, network_filename, outlier_value
identify_constant_cols <- function(df) {
  
  results <- lapply(names(df), function(col_name) {
    x <- df[[col_name]]
    
    # Count occurrences of each unique value (excluding NA)
    tbl <- table(x, useNA = "no")
    n_unique <- length(tbl)
    
    # Completely constant (all same value)
    if (n_unique <= 1) {
      return(data.frame(
        feature = col_name,
        network_filename = NA_character_,
        outlier_value = NA_character_
      ))
    }
    
    # Single outlier: exactly 2 unique values, one appears only once
    if (n_unique == 2 && min(tbl) == 1) {
      outlier_val <- names(tbl)[which.min(tbl)]
      outlier_idx <- which(as.character(x) == outlier_val)
      
      return(data.frame(
        feature = col_name,
        network_filename = as.character(df$network_filename[outlier_idx]),
        outlier_value = outlier_val
      ))
    }
    
    return(NULL)
  })
  
  # Combine into single data frame
  do.call(rbind, Filter(Negate(is.null), results))
}

#