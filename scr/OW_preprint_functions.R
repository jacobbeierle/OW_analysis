#----Color palettes ----

#Pallet for withdrawal vs baseline figures
withdrawal_colors <- c(
  "Naive" = "#2C5F8D",
  "10-50_1/day" = "#C84630" 
)

withdrawal_dose_response_colors <- c(
  "Naive" = "#2C5F8D", 
  "Acute" = "#C47A2B",
  "10-50_1/day" = "#C84630", 
  "20-100_2/day" = "#32093B"
)

B6J_withdrawal_dose_response_colors <- c(
  "Naive" = "#2C5F8D", 
  "Acute" = "#7AB648",
  "10-50_1/day" = "#C84630"
)
#Strain colors
strain_delta.colors <- RColorBrewer::brewer.pal(8, "Dark2") %>% c("#9E9E9E", "#545454")


#Create a color scheme for bianary and continuous locomotion visualization
strain_delta_loco.colors <- brewer.pal(9, "Greens")[4:9]
strain_delta_loco_sPLSDA.colors <- c(
  "Low" = "#74C476",      # Deep blue
  "High" = "#00441B"   # Deep red
)


#Tx shapes
tx_shapes <- c("10-50_1/day" = 4, "Naive" = 21)

dose_response_strain_shapes <- c("129S1/SvlmJ" = 23, 
                                 "BALB/cJ" = 25, 
                                 "C57BL/6J" = 21,
                                 "DBA/2J" = 8)

#----Main theme function for strain delta plots----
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
      axis.text = ggplot2::element_text(color = "black", size = ggplot2::rel(0.9)),
      axis.text.x = ggplot2::element_text(angle = 90, vjust = 0.5, hjust = 1, face = "bold"),
      axis.title = ggplot2::element_text(color = "black", size = ggplot2::rel(1.0), face = "bold"),
      
      # Plot styling
      plot.background = ggplot2::element_rect(fill = "white", color = NA),
      plot.title = ggplot2::element_text(face = "bold", size = ggplot2::rel(1.2), hjust = 0.5),
      plot.margin = ggplot2::margin(10, 10, 10, 10)
    )
}

#----Main theme for upset plots ----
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
      axis.title = element_text(color = "black", size = rel(2)),
      axis.title.y = element_text(vjust = -15),
      
      # Plot styling
      plot.background = element_rect(fill = "white", color = NA),
      plot.title = element_text(face = "bold", size = rel(1.2), hjust = 0.5),
      plot.margin = margin(10, 10, 10, 10)
    ) +
    theme_combmatrix(
      combmatrix.label.text = element_text(size = 12, color = "black"),
      combmatrix.panel.point.size = 2.5,
      combmatrix.panel.line.size = .75,
      combmatrix.panel.striped.fill = c("white", "grey95"),
      combmatrix.label.height = unit(2, "in")
    )
}

#----Screen for directionally consistend and altered phenotypes in the delta pheno df----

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

