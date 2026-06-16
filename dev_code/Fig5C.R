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


# Load survival data
suv.info.comm.df <- readRDS("/mnt/8TB/Projects/PRECEDENCE/Anastasiia/code/Distance/suv.info.comm.df.Rds")
colnames(suv.info.comm.df) <- c("JRID", "Age", "Gender", "OS.exact", "status")



#k-m plot
library(survival)
library(survminer)
library(dplyr)

# Ensure that all datasets match the survival data by filtering and reordering
align_dataset <- function(nearest_neighbors, survival_df) {
  nearest_neighbors <- nearest_neighbors %>% filter(JRID %in% survival_df$JRID)  # Keep only matching JRIDs
  nearest_neighbors <- nearest_neighbors[match(survival_df$JRID, nearest_neighbors$JRID), ]  # Reorder to match
  return(nearest_neighbors)
}

# Align all datasets with survival data
Nearest_Neighbors_core <- align_dataset(Nearest_Neighbors_core, suv.info.comm.df)
Nearest_Neighbors_stroma <- align_dataset(Nearest_Neighbors_stroma, suv.info.comm.df)
Nearest_Neighbors_margin <- align_dataset(Nearest_Neighbors_margin, suv.info.comm.df)

# Verify that all datasets now have the same rows & order
stopifnot(nrow(Nearest_Neighbors_core) == nrow(suv.info.comm.df))
stopifnot(nrow(Nearest_Neighbors_stroma) == nrow(suv.info.comm.df))
stopifnot(nrow(Nearest_Neighbors_margin) == nrow(suv.info.comm.df))
################################################################################
################################################################################
library(survival)
library(survminer)
library(dplyr)

# Initialize a list to store plots and p-values
km_plots <- list()
pval_results <- data.frame(Feature = character(), Dataset = character(), P.Value = numeric(), stringsAsFactors = FALSE)

# Extract all feature columns (exclude JRID)
core_features <- setdiff(colnames(Nearest_Neighbors_core), "JRID")
stroma_features <- setdiff(colnames(Nearest_Neighbors_stroma), "JRID")
margin_features <- setdiff(colnames(Nearest_Neighbors_margin), "JRID")

# Create dataset mappings
datasets <- list("Core" = Nearest_Neighbors_core, "Stroma" = Nearest_Neighbors_stroma, "Margin" = Nearest_Neighbors_margin)
features <- list("Core" = core_features, "Stroma" = stroma_features, "Margin" = margin_features)

# Loop through each dataset
for (dataset_name in names(datasets)) {
  
  dataset <- datasets[[dataset_name]]
  dataset_features <- features[[dataset_name]]
  
  # Loop through each feature in the dataset
  for (feature_name in dataset_features) {
    
    # Extract feature values & survival data
    feature_values <- dataset[[feature_name]]
    OS_times <- suv.info.comm.df$OS.exact
    event_status <- suv.info.comm.df$status
    
    # Remove missing values
    km_data <- data.frame(OS.exact = OS_times, status = event_status, feature = feature_values)
    km_data <- km_data[complete.cases(km_data), ]  # Keep complete cases only
    
    # Skip if too few data points
    if (nrow(km_data) < 10) {
      next
    }
    
    # Categorize based on the **median cutoff**
    median_cutoff <- median(km_data$feature, na.rm = TRUE)
    km_data$Feature_Group <- ifelse(km_data$feature > median_cutoff, "High", "Low")
    
    # Create survival object
    surv_obj <- Surv(time = km_data$OS.exact, event = km_data$status)
    
    # Fit Kaplan-Meier curve
    fit <- survfit(surv_obj ~ Feature_Group, data = km_data)
    
    # Perform log-rank test
    surv_diff <- survdiff(surv_obj ~ Feature_Group, data = km_data)
    p_value <- 1 - pchisq(surv_diff$chisq, df = length(surv_diff$n) - 1)
    
    # Store p-values
    pval_results <- rbind(pval_results, data.frame(Feature = feature_name, Dataset = dataset_name, P.Value = p_value))
    
    # Save significant plots
    if (p_value < 0.05) {
      km_plots[[paste(dataset_name, feature_name, sep = "_")]] <- ggsurvplot(
        fit, 
        data = km_data,  
        pval = TRUE,  # Display log-rank test p-value
        risk.table = TRUE,  # Show risk table
        conf.int = TRUE,  
        legend.title = "", 
        palette = c("#D55E00", "#0072B2"),
        legend.labs = c("High", "Low"),
        title = paste(dataset_name, ",", feature_name),  
        xlab = "Time (OS exact)", 
        ylab = "Survival Probability",
        # palette = c("red", "blue"),
        ggtheme = theme_minimal()
      )
    }
  }
}
# Adjust p-values using BH correction
pval_results$Adj.P.Value <- p.adjust(pval_results$P.Value, method = "BH")

# Filter significant features based on adjusted p-value
significant_features <- pval_results %>%
  filter(P.Value < 0.05) %>%
  filter(!grepl("CD3-", Feature) & !grepl("Total Cells", Feature))

dim(significant_features)



# Define the directory for saving plots
plot_dir <- "/mnt/8TB/Projects/PRECEDENCE/Anastasiia/plots/"

# Define the list of indices from significant_features to plot
indices_to_plot <- c(1:37)

# Loop through selected indices from significant_features
for (i in seq_along(indices_to_plot)) {
  index <- indices_to_plot[i]
  
  # Extract dataset and feature name from significant_features
  dataset_name <- significant_features$Dataset[index]
  feature_name <- significant_features$Feature[index]
  
  # Construct the key used in km_plots
  km_key <- paste(dataset_name, feature_name, sep = "_")
  
  # Define the plot filename
  plot_filename <- paste0(plot_dir, "km_", i, ".png")
  
  # Check if the key exists in km_plots to avoid errors
  if (km_key %in% names(km_plots)) {
    png(plot_filename, width = 7, height = 7, units = "in", res = 300)
    print(km_plots[[km_key]])
    dev.off()
    
    # Print confirmation message
    print(paste("Saved plot:", plot_filename))
  } else {
    warning(paste("Feature", km_key, "not found in km_plots - Skipping"))
  }
}
