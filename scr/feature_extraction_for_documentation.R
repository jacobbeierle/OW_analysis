#----library functions----
library(tidyverse)
library(writexl)
#----Functions----
unlist_string_list <- function(list){
  data.frame(matrix(unlist(list), nrow=length(list), byrow=T))
}

#----Working Directories----
setwd("C:/Users/beierj/OneDrive - The Jackson Laboratory/Desktop/OW_preprint_analysis/")

#----Import Colnames----
JABS_cols <- read_csv("Nextflow_Output/final_nextflow_feature_data/JABS_features_final.csv") %>% 
  colnames()
JABS_col <- data.frame(original_cols = JABS_cols[-1])


morpho_cols <- read_csv("Nextflow_Output/final_nextflow_feature_data/morphometrics_final.csv") %>% 
  colnames()
morpho_cols <- data.frame(original_cols = morpho_cols[-1])


gait_cols <- read_csv("Nextflow_Output/final_nextflow_feature_data/gait_final.csv") %>% 
  colnames()
gait_cols <- data.frame(original_cols = gait_cols[-1])

#----splitting values in JABS data----


JABS_feats <- cbind(JABS_col, unlist_string_list(str_split(JABS_col$original_cols, "\\.", n = 2)))
colnames(JABS_feats) <- c("original", "prefix", "suffix")

JABS_feats$prefix <- sub("_[^_]+$", "", JABS_feats$prefix)

JABS_feats <- JABS_feats %>% 
  mutate(feature = case_when(
    str_detect(suffix, "Rearing_unsupported") ~ "Rearing_unsupported",
    str_detect(suffix, "Rearing_supported") ~ "Rearing_supported",
    str_detect(suffix, "Side_seizure") ~ "Side_seizure",
    str_detect(suffix, "Tail_jerk") ~ "Tail_jerk",
    str_detect(suffix, "Turn_left") ~ "Turn_left",
    str_detect(suffix, "Turn_right") ~ "Turn_right",
    str_detect(suffix, "Wild_jumping") ~ "Wild_jumping",
    str_detect(suffix, "Side_seizure") ~ "Side_seizure",
    .default = str_extract(suffix, "^[^_]+")
  )) %>% 
  mutate(
    suffix = str_remove(suffix, paste0(feature, "_"))
  )

#----splitting values in gait data----

gait_cols$original_cols <- gsub("\\...", "",  gait_cols$original_cols)






data_to_print <- list(as.data.frame(unique(JABS_feats$prefix)), 
                      as.data.frame(unique(JABS_feats$feature)),
                      as.data.frame(unique(JABS_feats$suffix)),
                      as.data.frame(morpho_cols),
                      as.data.frame(unique(gait_cols$original_cols)))


names(data_to_print) <- c("JABS_prefixes", "JABS_features", "JABS_suffixes", "morpho_features", "gait_features")

write_xlsx(data_to_print, "../nextflow_feats.xlsx")

           