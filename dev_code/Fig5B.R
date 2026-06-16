################################################################################
###*** Data preprocessing  ***###
################################################################################
library(tidyverse)
# 1. Load
nearest.nb.df_Tu_core   <- readRDS("/mnt/8TB/Projects/PRECEDENCE/Anastasiia/processed_data/nn_Tu_core.RDS")
nearest.nb.df_Tu_stroma <- readRDS("/mnt/8TB/Projects/PRECEDENCE/Anastasiia/processed_data/nn_Tu_stroma.RDS")
nearest.nb.df_Tu_margin <- readRDS("/mnt/8TB/Projects/PRECEDENCE/Anastasiia/processed_data/nn_Tu_margin.RDS")

# 2. Preprocessing functions
remove_unwanted_rows <- function(df) {
  df %>%
    filter(!grepl("CD3-", From)) %>%
    filter(!grepl("CD3-", To)) %>%
    filter(!grepl("Total Cells", From)) %>%
    filter(!grepl("Total Cells", To))
}

combine_from_to <- function(df) {
  df %>%
    remove_unwanted_rows() %>%
    filter(From != To) %>%
    mutate(From_To = paste(From, To, sep = "_")) %>%
    dplyr::select(JRID, Tissue_Category, From_To, Median)
}

combine_tissue_from_to <- function(df) {
  df %>%
    mutate(From_To = paste0(Tissue_Category, "_", From_To)) %>%
    dplyr::select(JRID, From_To, Median)
}

convert_data_types <- function(df) {
  df %>%
    mutate(
      JRID = as.character(JRID),
      From_To = as.character(From_To),
      Median = as.numeric(Median)
    )
}

reshape_table <- function(df) {
  df %>%
    pivot_wider(names_from = From_To, values_from = Median, values_fn = mean)
}

remove_foxp3_columns <- function(df) {
  df %>% dplyr::select(-matches("FOXP3\\+"))
}

remove_na_features <- function(df, threshold = 0.5) {
  numeric_df <- df %>% dplyr::select(where(is.numeric))
  non_numeric_df <- df %>% dplyr::select(where(~!is.numeric(.)))
  col_na_percent <- colMeans(is.na(numeric_df))
  bind_cols(non_numeric_df, numeric_df[, col_na_percent <= threshold])
}

# 3. Apply full pipeline to each dataset
preprocess_nn_df <- function(df) {
  df %>%
    combine_from_to() %>%
    combine_tissue_from_to() %>%
    convert_data_types() %>%
    reshape_table() %>%
    remove_foxp3_columns() %>%
    remove_na_features()
}

# 4. Run the pipeline
Nearest_Neighbors_core   <- preprocess_nn_df(nearest.nb.df_Tu_core)
Nearest_Neighbors_stroma <- preprocess_nn_df(nearest.nb.df_Tu_stroma)
Nearest_Neighbors_margin <- preprocess_nn_df(nearest.nb.df_Tu_margin)

##################################################################################
###*** Survival Analysis + Forest Plot ***###
##################################################################################
library(survival)
library(dplyr)
library(stringr)
library(forestplot)
library(grid)

# Load survival data
suv.info.comm.df <- readRDS("/mnt/8TB/Projects/PRECEDENCE/Anastasiia/code/Distance/suv.info.comm.df.Rds")
colnames(suv.info.comm.df) <- c("JRID", "Age", "Gender", "OS.exact", "status")

# Cox regression function
cox_regression_analysis <- function(data, survival_data) {
  merged_data <- inner_join(survival_data, data, by = "JRID")
  cox_results <- list()
  
  for (feature_name in setdiff(colnames(merged_data), c("JRID", "OS.exact", "status"))) {
    tmp_df <- merged_data %>%
      dplyr::select(OS.exact, status, all_of(feature_name)) %>%
      filter(complete.cases(.))
    
    if (length(unique(tmp_df[[feature_name]])) > 1) {
      cox_model <- coxph(Surv(OS.exact, status) ~ ., data = tmp_df)
      summary_model <- summary(cox_model)
      HR <- summary_model$coefficients[, "exp(coef)"]
      HR_CI <- exp(confint(cox_model))
      P_Value <- summary_model$coefficients[, "Pr(>|z|)"]
      
      cox_results[[feature_name]] <- data.frame(
        Feature = feature_name,
        HR = round(HR, 2),
        HR_CI = paste0(round(HR_CI[1], 2), "-", round(HR_CI[2], 2)),
        P_Value = P_Value)}}
  
  if (length(cox_results) > 0) {
    results_df <- do.call(rbind, cox_results)
    results_df$p_adj <- p.adjust(results_df$P_Value, method = "fdr")
    return(results_df %>% filter(P_Value < 0.05))
  } else {return(NULL)}}

# Run Cox regression on each table
cox_results_core   <- cox_regression_analysis(Nearest_Neighbors_core, suv.info.comm.df)
cox_results_stroma <- cox_regression_analysis(Nearest_Neighbors_stroma, suv.info.comm.df)
cox_results_margin <- cox_regression_analysis(Nearest_Neighbors_margin, suv.info.comm.df)

# Add location labels
cox_results_core   <- cox_results_core   %>% mutate(Location = "Core")
cox_results_stroma <- cox_results_stroma %>% mutate(Location = "Stroma")
cox_results_margin <- cox_results_margin %>% mutate(Location = "Margin")

# Combine
cox_combined_results <- bind_rows(cox_results_core, cox_results_stroma, cox_results_margin)
rownames(cox_combined_results) <- NULL

# Clean features (remove identical from/to and CD3+_CD3+)
process_feature <- function(df) {
  df %>%
    mutate(
      area = word(Feature, 1, sep = "_"),
      from = word(Feature, 2, sep = "_"),
      to = word(Feature, 3, sep = "_")
    ) %>%
    filter(!(grepl("CD3\\+", from) & grepl("CD3\\+", to))) %>%
    filter(from != to) %>%
    dplyr::select(-area, -from, -to)
}

cox_combined_results <- process_feature(cox_combined_results)


# Sort filtered_cox_results by HR descending
filtered_cox_results <- cox_combined_results %>%
  arrange(desc(HR))

filtered_cox_results_total <- filtered_cox_results[grep("Total area_", filtered_cox_results$Feature), ]
filtered_cox_results_no_total <- filtered_cox_results[!grepl("Total area_", filtered_cox_results$Feature), ]


#filtered_cox_results_no_total
# Re-split CI after sorting
HR_CI_split <- strsplit(filtered_cox_results_no_total$HR_CI, "-")
HR_lower <- as.numeric(sapply(HR_CI_split, `[`, 1))
HR_upper <- as.numeric(sapply(HR_CI_split, `[`, 2))

# Rebuild labeltext
labeltext <- rbind(
  c("Feature", "Location", "HR", "95% CI", "P-value", "Adj_PVal"),
  cbind(
    filtered_cox_results_no_total$Feature,
    filtered_cox_results_no_total$Location,
    round(filtered_cox_results_no_total$HR, 2),
    paste0("(", HR_lower, "-", HR_upper, ")"),
    round(filtered_cox_results_no_total$P_Value, 3),
    signif(filtered_cox_results_no_total$p_adj, 3)))

# Update numeric vectors
mean_vals  <- c(NA, filtered_cox_results_no_total$HR)
lower_vals <- c(NA, HR_lower)
upper_vals <- c(NA, HR_upper)

# Font styles (only header bold, rest plain)
font_styles <- fpTxtGp(
  ticks = gpar(fontsize = 8),
  xlab = gpar(fontsize = 10),
  title = gpar(fontsize = 12))


#Fig5B
# Final forest plot
#png("/mnt/8TB/Projects/PRECEDENCE/Anastasiia/plots/Fig5B.png", width = 10, height = 4, units = 'in', res = 600)
forestplot(
  labeltext = labeltext,
  mean = mean_vals,
  lower = lower_vals,
  upper = upper_vals,
  is.summary = c(TRUE, rep(FALSE, nrow(filtered_cox_results_no_total))),
  xlab = "Hazard Ratio (HR)",
  graph.pos = 3,
  clip = c(min(HR_lower, na.rm = TRUE), max(HR_upper, na.rm = TRUE)),
  boxsize = 0.3,
  zero = 1,
  col = fpColors(box = "royalblue", line = "darkblue", zero = "gray"),
  lineheight = unit(8, "mm"),
  colgap = unit(4, "mm"),
  txt_gp = font_styles
) |>
  fp_set_zebra_style("#F0F0F0", "white")

#dev.off()
################################################################################
#supplementary

#filtered_cox_results_total
# Re-split CI after sorting
HR_CI_split <- strsplit(filtered_cox_results_total$HR_CI, "-")
HR_lower <- as.numeric(sapply(HR_CI_split, `[`, 1))
HR_upper <- as.numeric(sapply(HR_CI_split, `[`, 2))

# Rebuild labeltext
labeltext <- rbind(
  c("Feature", "Location", "HR", "95% CI", "P-value", "Adj_PVal"),
  cbind(
    filtered_cox_results_total$Feature,
    filtered_cox_results_total$Location,
    round(filtered_cox_results_total$HR, 2),
    paste0("(", HR_lower, "-", HR_upper, ")"),
    round(filtered_cox_results_total$P_Value, 3),
    signif(filtered_cox_results_total$p_adj, 3)))

# Update numeric vectors
mean_vals  <- c(NA, filtered_cox_results_total$HR)
lower_vals <- c(NA, HR_lower)
upper_vals <- c(NA, HR_upper)

# Font styles (only header bold, rest plain)
font_styles <- fpTxtGp(
  ticks = gpar(fontsize = 8),
  xlab = gpar(fontsize = 10),
  title = gpar(fontsize = 12))




#Fig5B_supp
# Final forest plot
png("/mnt/8TB/Projects/PRECEDENCE/Anastasiia/plots/Fig5B_supp.png", width = 10, height = 3, units = 'in', res = 600)
forestplot(
  labeltext = labeltext,
  mean = mean_vals,
  lower = lower_vals,
  upper = upper_vals,
  is.summary = c(TRUE, rep(FALSE, nrow(filtered_cox_results_total))),
  xlab = "Hazard Ratio (HR)",
  graph.pos = 3,
  clip = c(min(HR_lower, na.rm = TRUE), max(HR_upper, na.rm = TRUE)),
  boxsize = 0.3,
  zero = 1,
  col = fpColors(box = "royalblue", line = "darkblue", zero = "gray"),
  lineheight = unit(8, "mm"),
  colgap = unit(4, "mm"),
  txt_gp = font_styles
) |>
  fp_set_zebra_style("#F0F0F0", "white")

dev.off()
