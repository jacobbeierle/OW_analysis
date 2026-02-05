

#Load libraries----
library(readr)
library(tidyverse)
library(janitor)


#functions----
#This functions takes 2 numeric data cols, a ID col and a number, and plot a scatterplot
#with a linear best fit line, and highlights the n points orthoganally furthest from that line.
qc_plot_lm_outliers <- function(x, y, id, n.points = 5){
  temp.dataframe <- data.frame(
    x = x,
    y = y,
    id = id
  )
  
  # Fit the model: y ~ x
  temp.model <- lm(y ~ x, data = temp.dataframe)
  # Extract the slope and intercept
  slope <- coef(temp.model)[["x"]]
  intercept <- coef(temp.model)[["(Intercept)"]]
  
  # Calculate perpendicular distance from each point to the line of best fit
  temp.dataframe <- temp.dataframe |>
    mutate(
      perp_dist = abs(slope * x - y + intercept) / sqrt(slope^2 + 1)
    ) |>
    arrange(desc(perp_dist)) |>
    mutate(
      percentile_order = row_number(),
      plot_label = percentile_order <= n.points
    )
  
  #create labels
  lab.title <- paste0(
    gsub(".+\\$", "", deparse(substitute(x))),
    " vs. ",
    gsub(".+\\$", "", deparse(substitute(y)))
  )
  x.title <- gsub(".+\\$", "", deparse(substitute(x)))
  y.title <- gsub(".+\\$", "", deparse(substitute(y)))
  
  #create the plot
  ggplot(temp.dataframe, aes(x, y))+
    geom_point() +
    geom_point(data = temp.dataframe[temp.dataframe$plot_label == TRUE,], colour = "red3") +
    geom_smooth(method = "lm") +
    ggrepel::geom_text_repel(
      data = temp.dataframe[temp.dataframe$plot_label == TRUE,], # Use the filtered data frame
      aes(label = id),# Specify the column with car names for labels
      colour = "red3",
      box.padding = 0.5,
      point.padding = 0.5,
      min.segment.length = 0.2,
      force = 50,
      force_pull = 0,
      fontface = "bold"
    ) +
    labs(title = lab.title,
         x = x.title,
         y = y.title) +
    theme_minimal(base_size = 12, base_family = "") +
    theme(
      plot.background = element_rect(fill = "white", color = "black", size = 0.5),
      panel.background = element_rect(fill = "white", color = NA),
      panel.grid.major = element_line(color = "grey90"),
      panel.grid.minor = element_blank(),
      axis.text = element_text(color = "black"),
      axis.title = element_text(face = "bold"),
      plot.title = element_text(face = "bold", size = 12 + 2, hjust = 0.5),
      plot.subtitle = element_text(size = 12, hjust = 0.5),
      legend.background = element_rect(fill = "white", color = NA),
      legend.key = element_rect(fill = "white", color = NA),
      panel.border = element_rect(color = "grey2", fill = NA)
    )
}


#Load data -----
setwd("C:\\Users\\beierj\\Desktop\\2025-10-29_OW_Pilot_V1-5_WS1-4")
data.nextflow <-  read_csv("OW_final_nextflow_dataset_no_manual_curration.csv")
data.nextflow <- clean_names(data.nextflow)


#Comparing locomotion ----

test <- data.nextflow |> 
  select(contains("150_locomotion_dist"))


#Compare distance measures within locomotion
qc_plot_lm_outliers(data.nextflow$bin_sum_150_locomotion_distance_cm_seg,
                    data.nextflow$bin_sum_150_locomotion_distance_cm,
                    data.nextflow$network_filename)

qc_plot_lm_outliers(data.nextflow$bin_sum_150_locomotion_distance_cm_threshold,
                    data.nextflow$bin_sum_150_locomotion_distance_cm,
                    data.nextflow$network_filename)

qc_plot_lm_outliers(data.nextflow$bin_sum_150_locomotion_distance_cm_threshold,
                    data.nextflow$bin_sum_150_locomotion_distance_cm_seg,
                    data.nextflow$network_filename)

#Compare distance measures periph vs total locomotion
qc_plot_lm_outliers(data.nextflow$bin_sum_150_locomotion_distance_cm_seg,
                    data.nextflow$bin_sum_150_locomotion_in_periphery_distance_cm_seg,
                    data.nextflow$network_filename) +
  geom_abline(slope = 1, color = "red4", linewidth = 1)

qc_plot_lm_outliers(data.nextflow$bin_sum_150_locomotion_distance_cm_threshold,
                    data.nextflow$bin_sum_150_locomotion_in_periphery_distance_cm_threshold,
                    data.nextflow$network_filename) +
  geom_abline(slope = 1, color = "red4", linewidth = 1)

qc_plot_lm_outliers(data.nextflow$bin_sum_150_locomotion_distance_cm,
                    data.nextflow$bin_sum_150_locomotion_in_periphery_distance_cm,
                    data.nextflow$network_filename) +
  geom_abline(slope = 1, color = "red4", linewidth = 1)



#Compare distance measures within freezing
qc_plot_lm_outliers(data.nextflow$bin_sum_150_freezing_distance_cm_threshold,
                    data.nextflow$bin_sum_150_freezing_distance_cm_seg,
                    data.nextflow$network_filename)

qc_plot_lm_outliers(data.nextflow$bin_sum_150_freezing_distance_cm_seg,
                    data.nextflow$bin_sum_150_freezing_distance_cm_threshold ,
                    data.nextflow$network_filename)

qc_plot_lm_outliers(data.nextflow$bin_sum_150_freeze_distance_cm_threshold,
                    data.nextflow$bin_sum_150_freezing_distance_cm_threshold,
                    data.nextflow$network_filename)

qc_plot_lm_outliers(data.nextflow$bin_sum_150_freeze_distance_cm_seg,
                    data.nextflow$bin_sum_150_freezing_distance_cm_seg,
                    data.nextflow$network_filename)

qc_plot_lm_outliers(data.nextflow$bin_sum_150_freeze_distance_cm,
                    data.nextflow$bin_sum_150_freezing_distance_cm,
                    data.nextflow$network_filename)


qc_plot_lm_outliers(data.nextflow$bin_sum_60_freeze_bout_behavior,
                    data.nextflow$bin_sum_60_freezing_bout_behavior,
                    data.nextflow$network_filename, 10) +
  geom_abline(slope = 1, color = "red4", linewidth = 1)

qc_plot_lm_outliers(data.nextflow$bin_sum_60_freeze_time_secs,
                    data.nextflow$bin_sum_60_freezing_time_secs,
                    data.nextflow$network_filename, 10) +
  geom_abline(slope = 1, color = "red4", linewidth = 1)




#Compare distance measures within jumping
qc_plot_lm_outliers(data.nextflow$bin_sum_150_jumping_distance_cm_threshold,
                    data.nextflow$bin_sum_150_jumping_distance_cm_seg,
                    data.nextflow$network_filename)

qc_plot_lm_outliers(data.nextflow$bin_sum_150_grooming_distance_cm_threshold,
                    data.nextflow$bin_sum_150_grooming_distance_cm_seg,
                    data.nextflow$network_filename)

qc_plot_lm_outliers(data.nextflow$bin_sum_150_grooming_distance_cm_threshold,
                    data.nextflow$bin_sum_150_grooming_distance_cm_threshold ,
                    data.nextflow$network_filename)






#Comparing congruent classifiers
qc_plot_lm_outliers(data.nextflow$bin_sum_5_jumping_bout_behavior,
                    data.nextflow$bin_sum_5_escape_bout_behavior ,
                    data.nextflow$network_filename)

qc_plot_lm_outliers(data.nextflow$bin_sum_10_jumping_bout_behavior,
                    data.nextflow$bin_sum_10_escape_bout_behavior ,
                    data.nextflow$network_filename)

qc_plot_lm_outliers(data.nextflow$bin_sum_150_wild_jumping_bout_behavior,
                    data.nextflow$bin_sum_150_escape_bout_behavior  ,
                    data.nextflow$network_filename) +
  geom_abline(slope = 1, colour = "maroon", size = 1.5)


qc_plot_lm_outliers(data.nextflow$bin_sum_150_jumping_bout_behavior,
                    data.nextflow$bin_sum_150_tail_jerk_bout_behavior  ,
                    data.nextflow$network_filename, 0) 

#Investigate scratch and size siezure

scratch.data <- data.nextflow |> 
  select(
    bin_sum_60_scratch_bout_behavior, 
    bin_avg_60_scratch_avg_bout_length, 
    bin_sum_60_scratch_distance_cm_threshold, 
    network_filename
    ) |> 
  mutate(
    total.time = (bin_sum_60_scratch_bout_behavior * bin_avg_60_scratch_avg_bout_length)/(360*30)
  )

ggplot(data = scratch.data, aes(bin_sum_60_scratch_bout_behavior, total.time, colour = bin_avg_60_scratch_avg_bout_length)) +
  geom_point() +
  scale_color_gradient2(low = "blue", mid =  "blue" ,high = "red", midpoint = 100) +
  labs(color = "avg_bout", title = "Relationship between scratch time, bout length, and bout number")

side_seizure.data <- data.nextflow |> 
  select(
    bin_sum_60_side_seizure_bout_behavior, 
    bin_avg_60_side_seizure_avg_bout_length, 
    bin_sum_60_side_seizure_distance_cm_threshold, 
    network_filename
  ) |> 
  mutate(
    total.time = (bin_sum_60_side_seizure_bout_behavior * bin_avg_60_side_seizure_avg_bout_length)/(360*30)
  )

ggplot(data = side_seizure.data, aes(bin_sum_60_side_seizure_bout_behavior, total.time, colour = bin_avg_60_side_seizure_avg_bout_length)) +
  geom_point() +
  scale_color_gradient2(low = "blue", mid =  "blue" ,high = "red", midpoint = 50) +
  labs(color = "avg_bout", title = "Relationship between side_seizure time, bout length, and bout number") 


qc_plot_lm_outliers(data.nextflow$bin_sum_60_scratch_bout_behavior,
                    data.nextflow$bin_avg_60_scratch_avg_bout_length,
                    data.nextflow$network_filename, 0) 

qc_plot_lm_outliers(data.nextflow$bin_sum_60_side_seizure_bout_behavior,
                    data.nextflow$bin_avg_60_side_seizure_avg_bout_length,
                    data.nextflow$network_filename, 0) 


data.nextflow |> 
  filter(bin_sum_150_jumping_bout_behavior == 0 & bin_sum_150_escape_bout_behavior != 0) |> 
  ggplot(aes(bin_sum_150_escape_bout_behavior)) +
  geom_histogram(breaks = c(0, seq(1, max(data.nextflow$bin_sum_150_escape_bout_behavior, na.rm = TRUE) + 3, by = 3))) +
  labs(title = "Escape bout counts when jumping = 0")

data.nextflow |> 
  summarise(
    n = n(),
    zero_jumping = sum(bin_sum_150_jumping_bout_behavior == 0, na.rm = TRUE),
    zero_jumping_3_esc = sum(bin_sum_150_jumping_bout_behavior == 0 & bin_sum_150_escape_bout_behavior > 0, na.rm = TRUE)
  )

test <- data.nextflow |> 
  select(contains("jumping"),
         contains("escape"),) |> 
  select(!contains("wild")) |> 
  select(contains("bout_")) |> 
  select(contains("sum"))
  pivot_longer(
    
  )
colnames(test)


data.nextflow|> 
  select(contains("jumping"),
         contains("escape"),) |> 
  select(!contains("wild")) |> 
  select(contains("bout_")) |> 
  select(contains("sum")) |> 
  pivot_longer(
    cols = starts_with("bin_sum_"),
    names_to = "bin_behavior",
    values_to = "count"
  ) %>%
  extract(
    bin_behavior,
    into = c("bin_size", "behavior"),
    regex = "bin_sum_(\\d+)_([a-z]+)_bout_behavior",
    convert = TRUE
  ) |> 
  ggplot(aes(x = bin_size, y = count, group = behavior, colour = behavior)) +
  stat_summary(geom = "line") +
  stat_summary(geom = "ribbon", aes(fill = behavior), alpha = 0.3)


# Lets make growth curves for all phenotypes (distance and bouts_behavior) by treatment------

outFileNamePDF <- file.path("master_NF_assesment", "JABS_features_timecourse_per_tx.pdf") 
pdf(outFileNamePDF, 10, 10)

#Time in behavior by tx
p1 <- data.nextflow|> 
  select(contains(c("time", "tx"))) |> 
  select(!contains(c("traveled", "in_corner", "periphery", "locomotion"))) |> 
  select(starts_with("bin_sum_") | contains("tx")) |> 
  pivot_longer(
    cols = starts_with("bin_sum_"),
    names_to = "bin_behavior",
    values_to = "count"
  ) |> 
  mutate(
    tx = case_when(
      tx %in% c("20-100_2/day", "Acute", "10-50_1/day", "20-100_1/day") ~ "MOR",
      tx %in% c("NAL", "Naive") ~ "Control"
    )
  ) |> 
  mutate(tx = as.factor(tx)) |> 
  extract(
    bin_behavior,
    into = c("bin_size", "behavior"),
    regex = "bin_sum_(\\d+)_([\\S]+)_time_secs",
    convert = TRUE
  ) |> 
  ggplot(aes(x = bin_size, y = count)) +
    stat_summary(geom = "ribbon", alpha = 0.3, aes(group = tx, colour = tx, fill = tx)) + stat_summary(geom = "ribbon", alpha = 0.3) + 
    stat_summary(geom = "line", aes(group = tx, colour = tx)) + stat_summary(geom = "line") +
    stat_summary(geom = "point", aes(group = tx, colour = tx)) + stat_summary(geom = "point") +
    facet_wrap(facets = vars(behavior), scales = "free_y")+
    labs(title = "Summed time in behavior over 2.5hrs",
         y = "seconds (?)")

print(p1)

#Bouts of behavior by tx
p1 <- data.nextflow|> 
  select(contains(c("bout", "tx"))) |> 
  select(!contains(c("traveled", "in_corner", "periphery", "locomotion"))) |> 
  select(starts_with("bin_sum_") | contains("tx")) |> 
  pivot_longer(
    cols = starts_with("bin_sum_"),
    names_to = "bin_behavior",
    values_to = "count"
  ) |> 
  mutate(
    tx = case_when(
      tx %in% c("20-100_2/day", "Acute", "10-50_1/day", "20-100_1/day") ~ "MOR",
      tx %in% c("NAL", "Naive") ~ "Control"
    )
  ) |> 
  mutate(tx = as.factor(tx)) |> 
  extract(
    bin_behavior,
    into = c("bin_size", "behavior"),
    regex = "bin_sum_(\\d+)_([\\S]+)_bout_behavior",
    convert = TRUE
  ) |> 
  ggplot(aes(x = bin_size, y = count)) +
  stat_summary(geom = "ribbon", alpha = 0.3, aes(group = tx, colour = tx, fill = tx)) + stat_summary(geom = "ribbon", alpha = 0.3) + 
  stat_summary(geom = "line", aes(group = tx, colour = tx)) + stat_summary(geom = "line") +
  stat_summary(geom = "point", aes(group = tx, colour = tx)) + stat_summary(geom = "point") +
  facet_wrap(facets = vars(behavior), scales = "free_y")+
  labs(title = "Summed bouts of behavior over 2.5hrs",
       y = "bouts")

print(p1)


#JABS Distance measures by tx
p1 <- data.nextflow|> 
  select(contains(c("network", "tx", "locomotion")))|> 
  select(contains(c("network", "tx")) | (starts_with("bin_sum_")))|> 
  select(contains(c("network",  "tx")) | !contains(c("sec", "bout")))|> 
  pivot_longer(
    cols = starts_with("bin_sum_"),
    names_to = "bin_size",
    values_to = "count"
  ) |> 
  mutate(
    tx = case_when(
      tx %in% c("20-100_2/day", "Acute", "10-50_1/day", "20-100_1/day") ~ "MOR",
      tx %in% c("NAL", "Naive") ~ "Control"
    )
  ) |> 
  mutate(tx = as.factor(tx)) |> 
  extract(
    bin_size,
    into = c("bin_size", "behavior"),
    regex = "bin_sum_(\\d+)_([\\S]+)",
    convert = TRUE
  ) |> 
  ggplot(aes(x = bin_size, y = count)) +
  stat_summary(geom = "ribbon", alpha = 0.3, aes(group = tx, colour = tx, fill = tx)) + stat_summary(geom = "ribbon", alpha = 0.3) + 
  stat_summary(geom = "line", aes(group = tx, colour = tx)) + stat_summary(geom = "line") +
  stat_summary(geom = "point", aes(group = tx, colour = tx)) + stat_summary(geom = "point") +
  facet_wrap(facets = vars(behavior))+
  labs(title = "Locomotion over 2.5hrs",
       y = "cm")
print(p1)

#JABS Zone Time measures by tx
p1 <- data.nextflow|> 
  select(contains(c("network", "tx", "corner_time", "periphery_time")))|>
  select(contains(c("network",  "tx")) | !contains(c("locomotion")))|> 
  pivot_longer(
    cols = starts_with("bin_sum_"),
    names_to = "bin_size",
    values_to = "count"
  ) |> 
  mutate(
    tx = case_when(
      tx %in% c("20-100_2/day", "Acute", "10-50_1/day", "20-100_1/day") ~ "MOR",
      tx %in% c("NAL", "Naive") ~ "Control"
    )
  ) |> 
  mutate(tx = as.factor(tx)) |> 
  extract(
    bin_size,
    into = c("bin_size", "behavior"),
    regex = "bin_sum_(\\d+)_([\\S]+)",
    convert = TRUE
  ) |> 
  ggplot(aes(x = bin_size, y = count)) +
  stat_summary(geom = "ribbon", alpha = 0.3, aes(group = tx, colour = tx, fill = tx)) + stat_summary(geom = "ribbon", alpha = 0.3) + 
  stat_summary(geom = "line", aes(group = tx, colour = tx)) + stat_summary(geom = "line") +
  stat_summary(geom = "point", aes(group = tx, colour = tx)) + stat_summary(geom = "point") +
  facet_wrap(facets = vars(behavior))+
  labs(title = "Locomotion over 2.5hrs",
       y = "sec")
print(p1)

dev.off()


# Lets make growth curves for all phenotypes (distance and bouts_behavior) by network filename------

outFileNamePDF <- file.path("master_NF_assesment", "JABS_features_timecourse_per_video.pdf") 
pdf(outFileNamePDF, 20, 20)


p1 <- data.nextflow|> 
  select(contains(c("time", "network")) & !contains(c("traveled", "in_corner", "periphery", "locomotion"))) |> 
  select(starts_with("bin_sum_") | contains("network")) |> 
  pivot_longer(
    cols = starts_with("bin_sum_"),
    names_to = "bin_size",
    values_to = "count"
  ) |> 
  extract(
    bin_size,
    into = c("bin_size", "behavior"),
    regex = "bin_sum_(\\d+)_([\\S]+)_time_secs",
    convert = TRUE
  ) |> 
  ggplot(aes(x = bin_size, y = count)) +
  geom_line(aes(group = network_filename, colour = network_filename)) +
  geom_point(aes(group = network_filename, colour = network_filename)) +
  stat_summary(geom = "line", fun.data = mean_se) +
  stat_summary(geom = "point",  fun.data = mean_se) +
  stat_summary(geom = "ribbon", fun.data = mean_se, alpha = 0.3, colour = "black") + 
  facet_wrap(facets = vars(behavior), scales = "free_y") +
  labs(title = "Summed time in behavior over 2.5hrs",
       y = "seconds (?)",
       x = "mins") +
  theme(legend.position = "none")
print(p1)

#By bout
p1 <- data.nextflow|> 
  select(contains(c("bout", "network")) & !contains(c("traveled", "in_corner", "periphery", "locomotion"))) |> 
  select(starts_with("bin_sum_") | contains("network")) |> 
  pivot_longer(
    cols = starts_with("bin_sum_"),
    names_to = "bin_size",
    values_to = "count"
  ) |> 
  extract(
    bin_size,
    into = c("bin_size", "behavior"),
    regex = "bin_sum_(\\d+)_([\\S]+)_bout_behavior",
    convert = TRUE
  ) |> 
  ggplot(aes(x = bin_size, y = count)) +
  geom_line(aes(group = network_filename, colour = network_filename)) +
  geom_point(aes(group = network_filename, colour = network_filename)) +
  stat_summary(geom = "line", fun.data = mean_se) +
  stat_summary(geom = "ribbon", alpha = 0.3) + 
  stat_summary(geom = "point",  fun.data = mean_se) +
  facet_wrap(facets = vars(behavior), scales = "free_y") +
  labs(title = "Bouts of behavior",
       y = "bouts",
       x = "mins") +
  theme(legend.position = "none")

print(p1)

#JABS Distance measures

p1 <- data.nextflow|> 
  select(contains(c("network", "locomotion")))|> 
  select(contains("network") | (starts_with("bin_sum_")))|> 
  select(contains("network") | !contains(c("sec", "bout")))|> 
  pivot_longer(
    cols = starts_with("bin_sum_"),
    names_to = "bin_size",
    values_to = "count"
  ) |> 
  extract(
    bin_size,
    into = c("bin_size", "behavior"),
    regex = "bin_sum_(\\d+)_([\\S]+)",
    convert = TRUE
  ) |> 
  ggplot(aes(x = bin_size, y = count)) +
  geom_line(aes(group = network_filename, colour = network_filename)) +
  geom_point(aes(group = network_filename, colour = network_filename)) +
  stat_summary(geom = "line", fun.data = mean_se) +
  stat_summary(geom = "ribbon", alpha = 0.3) + 
  stat_summary(geom = "point",  fun.data = mean_se) +
  facet_wrap(facets = vars(behavior), scales = "free_y") +
  labs(title = "JABS Locomotion",
       y = "cm",
       x = "mins") +
  theme(legend.position = "none")

print(p1)

#JABS Zone Time measures by tx
p1 <- data.nextflow|> 
  select(contains(c("network", "corner_time", "periphery_time")))|>
  select(contains(c("network")) | !contains(c("locomotion")))|> 
  pivot_longer(
    cols = starts_with("bin_sum_"),
    names_to = "bin_size",
    values_to = "count"
  ) |> 
  extract(
    bin_size,
    into = c("bin_size", "behavior"),
    regex = "bin_sum_(\\d+)_([\\S]+)",
    convert = TRUE
  ) |> 
  ggplot(aes(x = bin_size, y = count)) +
    geom_line(aes(group = network_filename, colour = network_filename)) +
    geom_point(aes(group = network_filename, colour = network_filename)) +
    stat_summary(geom = "line", fun.data = mean_se) +
    stat_summary(geom = "ribbon", alpha = 0.3) + 
    stat_summary(geom = "point",  fun.data = mean_se) +
    facet_wrap(facets = vars(behavior), scales = "free_y") +
    labs(title = "JABS zone occupation",
         y = "cm",
         x = "mins") +
    theme(legend.position = "none")
print(p1)

dev.off()


#histogram of locomotor ouputs in total, periphery, and corners to inspect frequency of 0s--------


outFileNamePDF <- file.path("master_NF_assesment", "JABS_locomotion_histograms.pdf") 
pdf(outFileNamePDF, 10, 10)

p1 <- data.nextflow|> 
  select(contains(c("network", "locomotion")))|> 
  select(contains("network") | (starts_with("bin_sum_150")))|> 
  select(contains("network") | !contains(c("sec", "bout"))) |> 
  pivot_longer(
    cols = starts_with("bin_sum_150"),
    names_to = "measure",
    values_to = "locomotion"
  ) |>  
  filter(is.finite(locomotion)) |>        # Remove NA, NaN, Inf
  ggplot(aes(x = locomotion, ifelse(after_stat(count) > 0, after_stat(count), NA)), na.rm = TRUE) +
    geom_histogram() +
    geom_vline(xintercept = 1000, color = "red4") +
    facet_wrap(facets = vars(measure)) +
    labs(y = "count")
print(p1)


p1 <- data.nextflow|> 
  select(contains(c("network", "locomotion")))|> 
  select(contains("network") | (starts_with("bin_sum_150")))|> 
  select(contains("network") | !contains(c("sec", "bout"))) |> 
  pivot_longer(
    cols = starts_with("bin_sum_150"),
    names_to = "measure",
    values_to = "locomotion"
  ) |> 
  mutate(locomotion = locomotion + 1) |> 
  filter(is.finite(locomotion)) |>        # Remove NA, NaN, Inf
  ggplot(aes(x = locomotion, ifelse(after_stat(count) > 0, after_stat(count), NA)), na.rm = TRUE) +
    geom_histogram() +
    geom_vline(xintercept = 1000, color = "red4") +
    scale_x_log10() +
    facet_wrap(facets = vars(measure)) +
    labs(y = "count")
print(p1)

p1 <- data.nextflow|> 
  select(contains(c("network", "grooming", "freeze", "freezing")))|> 
  select(contains("network") | (starts_with("bin_sum_150")))|> 
  select(contains("network") | !contains(c("sec", "bout"))) |> 
  pivot_longer(
    cols = starts_with("bin_sum_150"),
    names_to = "measure",
    values_to = "locomotion"
  ) |> 
  mutate(locomotion = locomotion + 1) |> 
  filter(is.finite(locomotion)) |>        # Remove NA, NaN, Inf
  ggplot(aes(x = locomotion, ifelse(after_stat(count) > 0, after_stat(count), NA)), na.rm = TRUE) +
  geom_histogram() +
  geom_vline(xintercept = 100, color = "red4") +
  scale_x_log10() +
  facet_wrap(facets = vars(measure)) +
  labs(y = "count")
print(p1)

dev.off()


View( 
  data.nextflow|> 
  select(contains(c("network", "grooming")))|> 
  select(contains("network") | (starts_with("bin_sum_"))) |> 
  select(contains("network") | (contains("bout")))
)


sum(is.na(data.nextflow$network_filename))
