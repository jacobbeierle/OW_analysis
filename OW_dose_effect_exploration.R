
#Load libraries----
library(readr)
library(tidyverse)
library(janitor)

#Load data -----
setwd("C:\\Users\\beierj\\Desktop\\2025-10-29_OW_Pilot_V1-5_WS1-4")
data.nextflow <-  read_csv("OW_final_nextflow_dataset_no_manual_curration.csv")
data.nextflow <- clean_names(data.nextflow)

data.nextflow$tx <- factor(data.nextflow$tx, 
                           levels = c("Naive", "NAL", "Acute", "10-50_1/day", "20-100_1/day", "20-100_2/day"),
                           ordered = TRUE)


data.nextflow$tx[grep("aseline", data.nextflow$network_filename)] <- "Naive"

OW_theme <- function(){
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
      panel.border = element_rect(color = "grey2", fill = NA),
      axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1)
    )
}

#Remove opioid mice with 30 min iit------
data.nextflow <- data.nextflow |> 
  filter(
    !((tx == "Acute" | tx == "10-50_1/day") & inter_inj ==30)
  )

#Comparing locomotion ----



outFileNamePDF <- file.path("OW_phenotypes_dose_strain.pdf") 
pdf(outFileNamePDF, 8, 8)

#Jumping across all groups
p1 <- ggplot(data.nextflow, aes(x = strain, y = bin_sum_30_jumping_bout_behavior, group = strain, fill = strain)) +
  stat_summary(geom = "col")+
  stat_summary(geom = "errorbar") +
  geom_jitter(height = 0, width = 0.3, alpha = .3) +
  facet_wrap(vars(tx)) +
  OW_theme()
print(p1)

#Jumping across withdrawal groups
p1 <- data.nextflow |> 
  filter(tx != "Naive" & tx != "NAL") |> 
  ggplot(aes(x = strain, y = bin_sum_30_jumping_bout_behavior, group = strain, fill = strain)) +
  stat_summary(geom = "col") +
  geom_jitter(height = 0, width = 0.3, alpha = .3) +
  stat_summary(geom = "errorbar") +
  facet_wrap(vars(tx)) +
  OW_theme()
print(p1)


#freezing
p1 <- ggplot(data.nextflow, aes(x = strain, y = bin_sum_30_freezing_bout_behavior, group = strain, fill = strain)) +
  stat_summary(geom = "col")+
  stat_summary(geom = "errorbar") +
  geom_jitter(height = 0, width = 0.3, alpha = .3) +
  facet_wrap(vars(tx)) +
  OW_theme()
print(p1)

p1 <- data.nextflow |> 
  ggplot(aes(x = strain, y = bin_sum_30_freezing_time_secs, group = strain, fill = strain)) +
  stat_summary(geom = "col") +
  geom_jitter(height = 0, width = 0.2, alpha = .3) +
  stat_summary(geom = "errorbar") +
  facet_wrap(vars(tx)) +
  OW_theme()
print(p1)

p1 <- ggplot(data.nextflow, aes(x = strain, y = bin_avg_30_freezing_avg_bout_length, group = strain, fill = strain)) +
  stat_summary(geom = "col")+
  stat_summary(geom = "errorbar") +
  geom_jitter(height = 0, width = 0.2, alpha = .3) +
  facet_wrap(vars(tx)) +
  OW_theme()
print(p1)


#Locomotion
p1 <- data.nextflow |> 
  ggplot(aes(x = strain, y = bin_sum_30_locomotion_distance_cm_threshold, group = strain, fill = strain)) +
  stat_summary(geom = "col") +
  geom_jitter(height = 0, width = 0.2, alpha = .3) +
  stat_summary(geom = "errorbar") +
  facet_wrap(vars(tx)) +
  OW_theme()
print(p1)

#Grooming
p1 <- ggplot(data.nextflow, aes(x = strain, y = bin_sum_30_grooming_bout_behavior, group = strain, fill = strain)) +
  stat_summary(geom = "col")+
  stat_summary(geom = "errorbar") +
  geom_jitter(height = 0, width = 0.3, alpha = .3) +
  facet_wrap(vars(tx)) +
  OW_theme()
print(p1)

p1 <- ggplot(data.nextflow, aes(x = strain, y = bin_sum_30_grooming_time_secs, group = strain, fill = strain)) +
  stat_summary(geom = "col")+
  stat_summary(geom = "errorbar") +
  geom_jitter(height = 0, width = 0.3, alpha = .3) +
  facet_wrap(vars(tx)) +
  OW_theme()
print(p1)

#Grooming
p1 <- ggplot(data.nextflow, aes(x = strain, y = bin_sum_30_rearing_unsupported_bout_behavior, group = strain, fill = strain)) +
  stat_summary(geom = "col")+
  stat_summary(geom = "errorbar") +
  geom_jitter(height = 0, width = 0.3, alpha = .3) +
  facet_wrap(vars(tx)) +
  OW_theme()
print(p1)

p1 <- ggplot(data.nextflow, aes(x = strain, y = bin_sum_30_rearing_unsupported_time_secs, group = strain, fill = strain)) +
  stat_summary(geom = "col")+
  stat_summary(geom = "errorbar") +
  geom_jitter(height = 0, width = 0.3, alpha = .3) +
  facet_wrap(vars(tx)) +
  OW_theme()
print(p1)

p1 <- ggplot(data.nextflow, aes(x = strain, y = bin_sum_30_rearing_supported_bout_behavior, group = strain, fill = strain)) +
  stat_summary(geom = "col")+
  stat_summary(geom = "errorbar") +
  geom_jitter(height = 0, width = 0.3, alpha = .3) +
  facet_wrap(vars(tx)) +
  OW_theme()
print(p1)

p1 <- ggplot(data.nextflow, aes(x = strain, y = bin_sum_30_rearing_supported_time_secs, group = strain, fill = strain)) +
  stat_summary(geom = "col")+
  stat_summary(geom = "errorbar") +
  geom_jitter(height = 0, width = 0.3, alpha = .3) +
  facet_wrap(vars(tx)) +
  OW_theme()
print(p1)

p1 <- ggplot(data.nextflow, aes(x = strain, y = bin_sum_30_rearing_supported_bout_behavior + bin_sum_30_rearing_unsupported_bout_behavior, group = strain, fill = strain)) +
  stat_summary(geom = "col")+
  stat_summary(geom = "errorbar") +
  geom_jitter(height = 0, width = 0.3, alpha = .3) +
  facet_wrap(vars(tx)) +
  labs(y = "All rearing bouts") +
  OW_theme()
print(p1)

p1 <- ggplot(data.nextflow, aes(x = strain, y = bin_sum_30_rearing_supported_time_secs + bin_sum_30_rearing_unsupported_time_secs, group = strain, fill = strain)) +
  stat_summary(geom = "col")+
  stat_summary(geom = "errorbar") +
  geom_jitter(height = 0, width = 0.3, alpha = .3) +
  facet_wrap(vars(tx)) +
  labs(y = "All rearing time") +
  OW_theme()
print(p1)


#Strech attend
p1 <- ggplot(data.nextflow, aes(x = strain, y = bin_sum_30_sap_bout_behavior, group = strain, fill = strain)) +
  stat_summary(geom = "col")+
  stat_summary(geom = "errorbar") +
  geom_jitter(height = 0, width = 0.3, alpha = .3) +
  facet_wrap(vars(tx)) +
  OW_theme()
print(p1)

#-----phenotypes over time----

p1 <- data.nextflow|> 
  select(contains(c("tx", "strain", "jumping"))) |> 
  select(!contains("wild")) |> 
  select(contains(c("tx", "strain", "bout_"))) |> 
  select(contains(c("tx", "strain", "sum"))) |> 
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
  filter(bin_size <= 60) |> 
  ggplot(aes(x = bin_size, y = count, group = strain, colour = strain)) +
  stat_summary(geom = "line") +
  stat_summary(geom = "point") +
  stat_summary(geom = "ribbon", aes(fill = strain), alpha = 0.3) +
  facet_wrap(vars(tx)) +
  labs(y = "jumping bouts")+
  OW_theme()
print(p1)



p1 <- data.nextflow|> 
  select(contains(c("tx", "strain", "freezing"))) |> 
  select(!contains("wild")) |> 
  select(contains(c("tx", "strain", "bout_"))) |> 
  select(contains(c("tx", "strain", "sum"))) |> 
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
  filter(bin_size <= 60) |> 
  ggplot(aes(x = bin_size, y = count, group = strain, colour = strain)) +
  stat_summary(geom = "line") +
  stat_summary(geom = "point") +
  stat_summary(geom = "ribbon", aes(fill = strain), alpha = 0.3) +
  facet_wrap(vars(tx)) +
  labs(y = "freezing bouts")+
  OW_theme()
print(p1)



p1 <- data.nextflow|> 
  select(contains(c("tx", "strain", "sap"))) |> 
  select(!contains("wild")) |> 
  select(contains(c("tx", "strain", "bout_"))) |> 
  select(contains(c("tx", "strain", "sum"))) |> 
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
  filter(bin_size <= 60) |> 
  ggplot(aes(x = bin_size, y = count, group = strain, colour = strain)) +
  stat_summary(geom = "line") +
  stat_summary(geom = "point") +
  stat_summary(geom = "ribbon", aes(fill = strain), alpha = 0.3) +
  facet_wrap(vars(tx)) +
  labs(y = "strech attend bouts")+
  OW_theme()
print(p1)

p1 <- data.nextflow|> 
  select(contains(c("tx", "strain", "rearing_unsupported"))) |> 
  select(contains(c("tx", "strain", "bout_"))) |> 
  select(contains(c("tx", "strain", "sum"))) |> 
  pivot_longer(
    cols = starts_with("bin_sum_"),
    names_to = "bin_behavior",
    values_to = "count"
  ) %>%
  extract(
    bin_behavior,
    into = c("bin_size", "behavior"),
    regex = "bin_sum_(\\d+)_(\\S+)_bout_behavior",
    convert = TRUE
  ) |> 
  filter(bin_size <= 60) |> 
  ggplot(aes(x = bin_size, y = count, group = strain, colour = strain)) +
  stat_summary(geom = "line") +
  stat_summary(geom = "point") +
  stat_summary(geom = "ribbon", aes(fill = strain), alpha = 0.3) +
  facet_wrap(vars(tx)) +
  labs(y = "unsupported rearing bouts")+
  OW_theme()
print(p1)

p1 <- data.nextflow|> 
  select(contains(c("tx", "strain", "rearing_supported"))) |> 
  select(contains(c("tx", "strain", "bout_"))) |> 
  select(contains(c("tx", "strain", "sum"))) |> 
  pivot_longer(
    cols = starts_with("bin_sum_"),
    names_to = "bin_behavior",
    values_to = "count"
  ) %>%
  extract(
    bin_behavior,
    into = c("bin_size", "behavior"),
    regex = "bin_sum_(\\d+)_(\\S+)_bout_behavior",
    convert = TRUE
  ) |> 
  filter(bin_size <= 60) |> 
  ggplot(aes(x = bin_size, y = count, group = strain, colour = strain)) +
  stat_summary(geom = "line") +
  stat_summary(geom = "point") +
  stat_summary(geom = "ribbon", aes(fill = strain), alpha = 0.3) +
  facet_wrap(vars(tx)) +
  labs(y = "supported rearing bouts")+
  OW_theme()
print(p1)

dev.off()


#Exploring mice with extraordinarily high rearing in the first 5-10 mins-----

rearing_exploration <- data.nextflow|> 
  select(contains(c("tx", "cohort","strain", "network", "rearing_unsupported"))) |> 
  mutate(sec_rearing_5 = (bin_avg_5_rearing_unsupported_avg_bout_length * bin_sum_5_rearing_unsupported_bout_behavior)/30,
         sec_rearing_10 = ((bin_avg_10_rearing_unsupported_avg_bout_length * bin_sum_10_rearing_unsupported_bout_behavior)/30)
         
         )
  
rearing_exploration |> 
  slice_max(sec_rearing_10, n = 5) |> 
  select(c("network_filename", cohort, "strain", "sec_rearing_5", bin_sum_5_rearing_unsupported_bout_behavior ))

rearing_exploration |> 
  slice_sample( n = 5) |> 
  select(c("network_filename", cohort, "strain","sec_rearing_5", bin_sum_5_rearing_unsupported_bout_behavior ))
  
ggplot(rearing_exploration, aes(x = strain, y = sec_rearing_5, group = strain, fill = strain)) +
    stat_summary(geom = "col")+
    stat_summary(geom = "errorbar") +
    geom_jitter(height = 0, width = 0.3, alpha = .3) +
    facet_wrap(vars(tx)) +
    labs(y = "rearing unsupported (seconds)") +
    OW_theme()
  
ggplot(rearing_exploration, aes(x = strain, y = sec_rearing_10, group = strain, fill = strain)) +
  stat_summary(geom = "col")+
  stat_summary(geom = "errorbar") +
  geom_jitter(height = 0, width = 0.3, alpha = .3) +
  facet_wrap(vars(tx)) +
  labs(y = "rearing unsupported (seconds)") +
  OW_theme()

  

p1 <- ggplot(data.nextflow, aes(x = strain, y = bin_sum_30_rearing_supported_bout_behavior + bin_sum_30_rearing_unsupported_bout_behavior, group = strain, fill = strain)) +
  stat_summary(geom = "col")+
  stat_summary(geom = "errorbar") +
  geom_jitter(height = 0, width = 0.3, alpha = .3) +
  facet_wrap(vars(tx)) +
  labs(y = "All rearing bouts") +
  OW_theme()
print(p1)



p1 <- data.nextflow|> 
  select(contains(c("tx", "strain", "rearing_unsupported"))) |> 
  select(contains(c("tx", "strain", "bout_"))) |> 
  select(contains(c("tx", "strain", "sum"))) |> 
  pivot_longer(
    cols = starts_with("bin_sum_"),
    names_to = "bin_behavior",
    values_to = "count"
  ) %>%
  extract(
    bin_behavior,
    into = c("bin_size", "behavior"),
    regex = "bin_sum_(\\d+)_(\\S+)_bout_behavior",
    convert = TRUE
  ) |> 
  filter(bin_size <= 60) |> 
  ggplot(aes(x = bin_size, y = count, group = strain, colour = strain)) +
  stat_summary(geom = "line") +
  stat_summary(geom = "point") +
  stat_summary(geom = "ribbon", aes(fill = strain), alpha = 0.3) +
  facet_wrap(vars(tx)) +
  labs(y = "unsupported rearing bouts")+
  OW_theme()
print(p1)




