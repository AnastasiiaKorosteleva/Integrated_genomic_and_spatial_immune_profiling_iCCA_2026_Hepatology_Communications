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
colnames(datasets$Core)   <- gsub("/FOXP3-", "", colnames(datasets$Core))
colnames(datasets$Stroma) <- gsub("/FOXP3-", "", colnames(datasets$Stroma))
colnames(datasets$Margin) <- gsub("/FOXP3-", "", colnames(datasets$Margin))

features <- list("Core" = core_features, "Stroma" = stroma_features, "Margin" = margin_features)
features <- lapply(features, function(x) gsub("/FOXP3-", "", x))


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
        pval.coord = c(120, 0.75),
        pval = TRUE,  # Display log-rank test p-value
        risk.table = TRUE,  # Show risk table
        conf.int = FALSE,  
        legend.title = "", 
       # palette = c("#D55E00", "#0072B2"),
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

# Define the directory for saving plots
plot_dir <- "/mnt/8TB/Projects/PRECEDENCE/Anastasiia/code/TIGIT_paper/plots/"

# Define the list of indices from significant_features to plot
indices_to_plot <- c(12,1,3, 13)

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


#eps 

# Define the list of indices from significant_features to plot
indices_to_plot <- c(12, 1, 3, 13)

# Define corresponding plot labels
plot_labels <- c("D", "E", "F", "G")

# Loop through selected indices from significant_features
for (i in seq_along(indices_to_plot)) {
  index <- indices_to_plot[i]
  
  # Extract dataset and feature name from significant_features
  dataset_name <- significant_features$Dataset[index]
  feature_name <- significant_features$Feature[index]
  
  # Construct the key used in km_plots
  km_key <- paste(dataset_name, feature_name, sep = "_")
  
  # Define the plot filename (EPS format)
  plot_filename <- paste0(plot_dir, "Fig5", plot_labels[i], ".eps")
  
  # Check if the key exists in km_plots to avoid errors
  if (km_key %in% names(km_plots)) {
    setEPS()
    postscript(plot_filename, width = 7, height = 7, horizontal = FALSE,
               onefile = FALSE, paper = "special")
    
    print(km_plots[[km_key]])
    dev.off()
    
    # Print confirmation message
    print(paste("Saved EPS plot:", plot_filename))
  } else {
    warning(paste("Feature", km_key, "not found in km_plots - Skipping"))
  }
}

################################################################################
################################################################################


################################################################################
# KM plot 1 by quartiles
# Log-rank p-value, p-trend, and HR per quartile increase
################################################################################

library(dplyr)
library(ggplot2)
library(survival)
library(survminer)

# -------------------------------------------------------------------------
# Select KM plot 1 feature
# -------------------------------------------------------------------------
#do for all indecies


indices_to_plot <- c(12, 1, 3, 13)

km1_index <- indices_to_plot[4]

dataset_name <- significant_features$Dataset[km1_index]
feature_name <- significant_features$Feature[km1_index]

cat("KM plot 1 dataset:", dataset_name, "\n")
cat("KM plot 1 feature:", feature_name, "\n")

# -------------------------------------------------------------------------
# Extract correct dataset
# -------------------------------------------------------------------------

dataset <- datasets[[dataset_name]]

if (!feature_name %in% colnames(dataset)) {
  stop(paste("Feature", feature_name, "not found in dataset", dataset_name))
}

# -------------------------------------------------------------------------
# Build dataframe with patient-level values
# -------------------------------------------------------------------------

Fig_KM1_values <- data.frame(
  JRID = suv.info.comm.df$JRID,
  OS.exact = suv.info.comm.df$OS.exact,
  status = suv.info.comm.df$status,
  value = dataset[[feature_name]]
) %>%
  filter(
    !is.na(value),
    !is.na(OS.exact),
    !is.na(status)
  ) %>%
  arrange(value) %>%
  mutate(
    patient_order = row_number()
  )

# -------------------------------------------------------------------------
# Basic diagnostics
# -------------------------------------------------------------------------

n_total <- nrow(Fig_KM1_values)

cat("\nTotal patients:", n_total, "\n")
cat("Value summary:\n")
print(summary(Fig_KM1_values$value))

# -------------------------------------------------------------------------
# Create quartile groups
# -------------------------------------------------------------------------

Fig_KM1_values <- Fig_KM1_values %>%
  mutate(
    quartile_num = ntile(value, 4),
    value_group = factor(
      paste0("Q", quartile_num),
      levels = c("Q1", "Q2", "Q3", "Q4")
    )
  )

cat("\nPatients per quartile:\n")
print(table(Fig_KM1_values$value_group))

View(Fig_KM1_values)

# -------------------------------------------------------------------------
# Kaplan-Meier data
# -------------------------------------------------------------------------

km_quartile_data <- Fig_KM1_values %>%
  filter(!is.na(value_group)) %>%
  mutate(
    value_group = droplevels(value_group),
    quartile_num = as.numeric(quartile_num)
  )

# -------------------------------------------------------------------------
# Survival object
# -------------------------------------------------------------------------

surv_obj_quartiles <- Surv(
  time = km_quartile_data$OS.exact,
  event = km_quartile_data$status
)

# -------------------------------------------------------------------------
# Fit Kaplan-Meier model by quartile
# -------------------------------------------------------------------------

fit_quartiles <- survfit(
  surv_obj_quartiles ~ value_group,
  data = km_quartile_data
)

# -------------------------------------------------------------------------
# Log-rank test
# -------------------------------------------------------------------------

surv_diff_quartiles <- survdiff(
  surv_obj_quartiles ~ value_group,
  data = km_quartile_data
)

p_value_logrank <- 1 - pchisq(
  surv_diff_quartiles$chisq,
  df = length(surv_diff_quartiles$n) - 1
)

cat("\nLog-rank p-value:", p_value_logrank, "\n")

# -------------------------------------------------------------------------
# Cox model for trend across quartiles
# quartile_num is treated as ordinal numeric: Q1 = 1, Q2 = 2, Q3 = 3, Q4 = 4
# HR = hazard ratio per one-quartile increase
# -------------------------------------------------------------------------

cox_trend <- coxph(
  surv_obj_quartiles ~ quartile_num,
  data = km_quartile_data
)

cox_summary <- summary(cox_trend)

hr_per_quartile <- cox_summary$coefficients[1, "exp(coef)"]
hr_lower <- cox_summary$conf.int[1, "lower .95"]
hr_upper <- cox_summary$conf.int[1, "upper .95"]
p_value_trend <- cox_summary$coefficients[1, "Pr(>|z|)"]

cat("\nHR per quartile increase:", hr_per_quartile, "\n")
cat("95% CI:", hr_lower, "-", hr_upper, "\n")
cat("P-trend:", p_value_trend, "\n")

# -------------------------------------------------------------------------
# Formatting function for p-values
# -------------------------------------------------------------------------

format_p <- function(p) {
  ifelse(
    p < 0.001,
    "<0.001",
    paste0("=", signif(p, 3))
  )
}

plot_label <- paste0(
  "Log-rank p ", format_p(p_value_logrank),
  "\nP-trend ", format_p(p_value_trend),
  "\nHR per quartile = ", round(hr_per_quartile, 2),
  " (95% CI ", round(hr_lower, 2), "-", round(hr_upper, 2), ")"
)

# -------------------------------------------------------------------------
# Plot KM curve
# -------------------------------------------------------------------------

p_km_quartiles <- ggsurvplot(
  fit_quartiles,
  data = km_quartile_data,
  pval = FALSE,
  risk.table = TRUE,
  conf.int = FALSE,
  legend.title = "",
  legend.labs = levels(km_quartile_data$value_group),
  title = paste0(dataset_name, ": ", feature_name),
  xlab = "Time, months",
  ylab = "Overall survival probability",
  ggtheme = theme_minimal(base_size = 14),
  risk.table.height = 0.25
)

# Add custom statistics to KM plot
p_km_quartiles$plot <- p_km_quartiles$plot +
  annotate(
    "text",
    x = 80,
    y = 0.70,
    label = plot_label,
    hjust = 0,
    size = 4
  )

print(p_km_quartiles)

# -------------------------------------------------------------------------
# Save KM plot
# -------------------------------------------------------------------------

plot_dir <- "/mnt/8TB/Projects/PRECEDENCE/Anastasiia/code/TIGIT_paper/plots/"

if (!dir.exists(plot_dir)) {
  dir.create(plot_dir, recursive = TRUE)
}

png(
  filename = paste0(plot_dir, "KM1_quartiles_KM.png"),
  width = 8,
  height = 8,
  units = "in",
  res = 300
)

print(p_km_quartiles)

dev.off()

setEPS()

postscript(
  file = paste0(plot_dir, "KM1_quartiles_KM.eps"),
  width = 8,
  height = 8,
  horizontal = FALSE,
  onefile = FALSE,
  paper = "special"
)

print(p_km_quartiles)

dev.off()






################################################################################
### Multivariable Cox regression for selected KM features
### indices_to_plot <- c(12, 1, 3, 13)
################################################################################

library(dplyr)
library(survival)
library(survminer)

library(ggplot2)
library(readxl)
library(tidyr)

plot_dir <- "/mnt/8TB/Projects/PRECEDENCE/Anastasiia/code/TIGIT_paper/plots/"

indices_to_plot <- c(12, 1, 3, 13)
plot_labels <- c("D", "E", "F", "G")

################################################################################
# 1. Load clinical data
################################################################################

Clinical <- readRDS(
  "/mnt/8TB/Projects/PRECEDENCE/Anastasiia/result_files/Clinical_STIM_Hanover.rds"
)

################################################################################
# 2. Load mIHC-to-RNAseq mapping
################################################################################

mIHC_rnaPatID <- read_excel(
  "/mnt/8TB/Projects/PRECEDENCE/Anastasiia/input_data/mIHC_rnaPatID.xlsx"
)

id_map <- mIHC_rnaPatID %>%
  dplyr::rename(
    PatID = `PatID (extern for sequencing)`,
    JRID  = `Patient ID (intern for mIHC)`
  ) %>%
  dplyr::select(PatID, JRID)

################################################################################
# 3. Prepare clinical data
################################################################################


Clinical_cox <- Clinical %>%
  dplyr::left_join(id_map, by = "PatID") %>%
  dplyr::mutate(
    status = as.numeric(OS_Status),
    OS = as.numeric(OS_Months),
    Age = as.numeric(Age_at_diagnosis_years),
    
    Disease_stage_at_diagnosis = factor(Disease_stage_at_diagnosis),
    Histological_Grading = factor(Histological_Grading),
    Resection_margin = factor(`Resection margin (R0/R1/Rx)`),
    Duct_morphology = factor(Duct),
    
    Tumordiameter = as.numeric(`Tumordiameter (in cm)` ),
    Tumor_number = as.numeric(`Tumor number`)
  )



################################################################################
# 4. Run Cox regression for selected KM features
################################################################################

cox_results_list <- list()
cox_models <- list()
cox_complete_cases <- data.frame()

for (i in seq_along(indices_to_plot)) {
  
  index <- indices_to_plot[i]
  plot_label <- plot_labels[i]
  
  dataset_name <- significant_features$Dataset[index]
  feature_name <- significant_features$Feature[index]
  
  cat("\n========================================\n")
  cat("Running Cox model for Fig5", plot_label, "\n", sep = "")
  cat("Dataset:", dataset_name, "\n")
  cat("Feature:", feature_name, "\n")
  
  dataset <- datasets[[dataset_name]]
  
  if (!feature_name %in% colnames(dataset)) {
    warning(paste("Feature", feature_name, "not found in dataset", dataset_name))
    next
  }
  
  feature_df <- data.frame(
    JRID = suv.info.comm.df$JRID,
    feature_value = dataset[[feature_name]]
  )
  
  median_cutoff <- median(feature_df$feature_value, na.rm = TRUE)
  
  feature_df <- feature_df %>%
    dplyr::mutate(
      Group = ifelse(feature_value > median_cutoff, "High", "Low"),
      Group = factor(Group, levels = c("Low", "High"))
    )
  
  cox_df <- Clinical_cox %>%
    dplyr::left_join(feature_df, by = "JRID") %>%
    dplyr::select(
      OS,
      status,
      Group,
      Age,
      Disease_stage_at_diagnosis,
      Histological_Grading,
      Resection_margin,
      Tumordiameter,
      Tumor_number,
      Duct_morphology
    ) %>%
    tidyr::drop_na()
  
  cat("Complete cases:", nrow(cox_df), "\n")
  
  if (nrow(cox_df) < 20) {
    warning(paste("Too few complete cases for", feature_name))
    next
  }
  
  cox_model <- coxph(
    Surv(OS, status) ~
      Group +
      Age +
      Disease_stage_at_diagnosis +
      Histological_Grading +
      Resection_margin +
      Tumordiameter +
      Tumor_number +
      Duct_morphology,
    data = cox_df
  )
  
  cox_models[[paste0("Fig5", plot_label)]] <- cox_model
  
  cox_summary <- broom::tidy(
    cox_model,
    exponentiate = TRUE,
    conf.int = TRUE
  ) %>%
    dplyr::mutate(
      Fig = paste0("Fig5", plot_label),
      Dataset = dataset_name,
      Feature = feature_name,
      N = nrow(cox_df)
    ) %>%
    dplyr::select(
      Fig,
      Dataset,
      Feature,
      N,
      term,
      estimate,
      conf.low,
      conf.high,
      p.value
    )
  
  cox_results_list[[paste0("Fig5", plot_label)]] <- cox_summary
  
  cox_complete_cases <- rbind(
    cox_complete_cases,
    data.frame(
      Fig = paste0("Fig5", plot_label),
      Dataset = dataset_name,
      Feature = feature_name,
      N_complete = nrow(cox_df)
    )
  )
  
  print(summary(cox_model))
}




################################################################################
# SAVE 4 QUARTILE KM PLOTS + 4 MULTIVARIABLE COX FOREST PLOTS
# PNG + EPS
################################################################################

library(dplyr)
library(ggplot2)
library(survival)
library(survminer)
library(readxl)
library(tidyr)
library(grid)

################################################################################
# Settings
################################################################################

plot_dir <- "/mnt/8TB/Projects/PRECEDENCE/Anastasiia/code/TIGIT_paper/plots/"

if (!dir.exists(plot_dir)) {
  dir.create(plot_dir, recursive = TRUE)
}

indices_to_plot <- c(12, 1, 3, 13)
plot_labels <- c("D", "E", "F", "G")

################################################################################
# Helper: clean filenames
################################################################################

clean_filename <- function(x) {
  x <- gsub("[^A-Za-z0-9_]+", "_", x)
  x <- gsub("_+", "_", x)
  x <- gsub("^_|_$", "", x)
  x
}

################################################################################
# Helper: format p-values
################################################################################

format_p <- function(p) {
  ifelse(
    is.na(p),
    "NA",
    ifelse(
      p < 0.001,
      "<0.001",
      paste0("=", signif(p, 3))
    )
  )
}

################################################################################
# Helper: save ggsurvplot safely as PNG and EPS
################################################################################

save_survplot_png_eps <- function(survplot_object, file_base, width = 8, height = 8) {
  
  # PNG
  png(
    filename = paste0(plot_dir, file_base, ".png"),
    width = width,
    height = height,
    units = "in",
    res = 300
  )
  print(survplot_object)
  dev.off()
  
  # EPS
  setEPS()
  postscript(
    file = paste0(plot_dir, file_base, ".eps"),
    width = width,
    height = height,
    horizontal = FALSE,
    onefile = FALSE,
    paper = "special"
  )
  print(survplot_object)
  dev.off()
}

################################################################################
# Helper: save ggplot / ggforest object safely as PNG and EPS
################################################################################

save_plot_png_eps <- function(plot_object, file_base, width = 9, height = 6) {
  
  # PNG
  png(
    filename = paste0(plot_dir, file_base, ".png"),
    width = width,
    height = height,
    units = "in",
    res = 300
  )
  print(plot_object)
  dev.off()
  
  # EPS
  setEPS()
  postscript(
    file = paste0(plot_dir, file_base, ".eps"),
    width = width,
    height = height,
    horizontal = FALSE,
    onefile = FALSE,
    paper = "special"
  )
  print(plot_object)
  dev.off()
}

################################################################################
# PART 1: SAVE 4 QUARTILE KM PLOTS
################################################################################

quartile_results_list <- list()

for (i in seq_along(indices_to_plot)) {
  
  index <- indices_to_plot[i]
  plot_label <- plot_labels[i]
  
  dataset_name <- significant_features$Dataset[index]
  feature_name <- significant_features$Feature[index]
  
  cat("\n========================================\n")
  cat("Saving quartile KM plot for Fig", plot_label, "\n", sep = "")
  cat("Dataset:", dataset_name, "\n")
  cat("Feature:", feature_name, "\n")
  
  dataset <- datasets[[dataset_name]]
  
  if (!feature_name %in% colnames(dataset)) {
    warning(paste("Feature", feature_name, "not found in dataset", dataset_name))
    next
  }
  
  # Build patient-level dataframe
  km_values <- data.frame(
    JRID = suv.info.comm.df$JRID,
    OS.exact = suv.info.comm.df$OS.exact,
    status = suv.info.comm.df$status,
    value = dataset[[feature_name]]
  ) %>%
    filter(
      !is.na(value),
      !is.na(OS.exact),
      !is.na(status)
    ) %>%
    arrange(value) %>%
    mutate(
      patient_order = row_number(),
      quartile_num = ntile(value, 4),
      value_group = factor(
        paste0("Q", quartile_num),
        levels = c("Q1", "Q2", "Q3", "Q4")
      )
    )
  
  cat("Total patients:", nrow(km_values), "\n")
  cat("Patients per quartile:\n")
  print(table(km_values$value_group))
  
  km_quartile_data <- km_values %>%
    filter(!is.na(value_group)) %>%
    mutate(
      value_group = droplevels(value_group),
      quartile_num = as.numeric(quartile_num)
    )
  
  surv_obj_quartiles <- Surv(
    time = km_quartile_data$OS.exact,
    event = km_quartile_data$status
  )
  
  # KM fit
  fit_quartiles <- survfit(
    surv_obj_quartiles ~ value_group,
    data = km_quartile_data
  )
  
  # Log-rank test
  surv_diff_quartiles <- survdiff(
    surv_obj_quartiles ~ value_group,
    data = km_quartile_data
  )
  
  p_value_logrank <- 1 - pchisq(
    surv_diff_quartiles$chisq,
    df = length(surv_diff_quartiles$n) - 1
  )
  
  # Cox trend model
  cox_trend <- coxph(
    surv_obj_quartiles ~ quartile_num,
    data = km_quartile_data
  )
  
  cox_summary <- summary(cox_trend)
  
  hr_per_quartile <- cox_summary$coefficients[1, "exp(coef)"]
  hr_lower <- cox_summary$conf.int[1, "lower .95"]
  hr_upper <- cox_summary$conf.int[1, "upper .95"]
  p_value_trend <- cox_summary$coefficients[1, "Pr(>|z|)"]
  
  cat("Log-rank p-value:", p_value_logrank, "\n")
  cat("P-trend:", p_value_trend, "\n")
  cat("HR per quartile:", hr_per_quartile, "\n")
  
  plot_text <- paste0(
    "Log-rank p ", format_p(p_value_logrank),
    "\nP-trend ", format_p(p_value_trend),
    "\nHR per quartile = ", round(hr_per_quartile, 2),
    " (95% CI ", round(hr_lower, 2), "-", round(hr_upper, 2), ")"
  )
  
  p_km_quartiles <- ggsurvplot(
    fit_quartiles,
    data = km_quartile_data,
    pval = FALSE,
    risk.table = TRUE,
    conf.int = FALSE,
    legend.title = "",
    legend.labs = levels(km_quartile_data$value_group),
    title = paste0("Fig ", plot_label, ": ", dataset_name, " - ", feature_name),
    xlab = "Time, months",
    ylab = "Overall survival probability",
    ggtheme = theme_minimal(base_size = 14),
    risk.table.height = 0.25
  )
  
  p_km_quartiles$plot <- p_km_quartiles$plot +
    annotate(
      "text",
      x = 80,
      y = 0.70,
      label = plot_text,
      hjust = 0,
      size = 4
    )
  
  file_base <- paste0(
    "Fig", plot_label,
    "_quartiles_KM_",
    clean_filename(dataset_name),
    "_",
    clean_filename(feature_name)
  )
  
  save_survplot_png_eps(
    survplot_object = p_km_quartiles,
    file_base = file_base,
    width = 8,
    height = 8
  )
  
  quartile_results_list[[paste0("Fig", plot_label)]] <- data.frame(
    Fig = paste0("Fig", plot_label),
    Dataset = dataset_name,
    Feature = feature_name,
    N = nrow(km_quartile_data),
    Logrank_p = p_value_logrank,
    P_trend = p_value_trend,
    HR_per_quartile = hr_per_quartile,
    CI_lower = hr_lower,
    CI_upper = hr_upper
  )
}

quartile_results <- bind_rows(quartile_results_list)

write.csv(
  quartile_results,
  file = paste0(plot_dir, "quartile_KM_results_summary.csv"),
  row.names = FALSE
)

################################################################################
# PART 2: PREPARE CLINICAL DATA FOR MULTIVARIABLE COX MODELS
################################################################################

Clinical <- readRDS(
  "/mnt/8TB/Projects/PRECEDENCE/Anastasiia/result_files/Clinical_STIM_Hanover.rds"
)

mIHC_rnaPatID <- read_excel(
  "/mnt/8TB/Projects/PRECEDENCE/Anastasiia/input_data/mIHC_rnaPatID.xlsx"
)

id_map <- mIHC_rnaPatID %>%
  dplyr::rename(
    PatID = `PatID (extern for sequencing)`,
    JRID  = `Patient ID (intern for mIHC)`
  ) %>%
  dplyr::select(PatID, JRID)

Clinical_cox <- Clinical %>%
  dplyr::left_join(id_map, by = "PatID") %>%
  dplyr::mutate(
    status = as.numeric(OS_Status),
    OS = as.numeric(OS_Months),
    Age = as.numeric(Age_at_diagnosis_years),
    
    Disease_stage_at_diagnosis = factor(Disease_stage_at_diagnosis),
    Histological_Grading = factor(Histological_Grading),
    Resection_margin = factor(`Resection margin (R0/R1/Rx)`),
    Duct_morphology = factor(Duct),
    
    Tumordiameter = as.numeric(`Tumordiameter (in cm)`),
    Tumor_number = as.numeric(`Tumor number`)
  )

################################################################################
# PART 3: SAVE 4 MULTIVARIABLE COX FOREST PLOTS
################################################################################

cox_results_list <- list()
cox_models <- list()
cox_complete_cases <- data.frame()

for (i in seq_along(indices_to_plot)) {
  
  index <- indices_to_plot[i]
  plot_label <- plot_labels[i]
  
  dataset_name <- significant_features$Dataset[index]
  feature_name <- significant_features$Feature[index]
  
  cat("\n========================================\n")
  cat("Running multivariable Cox model for Fig", plot_label, "\n", sep = "")
  cat("Dataset:", dataset_name, "\n")
  cat("Feature:", feature_name, "\n")
  
  dataset <- datasets[[dataset_name]]
  
  if (!feature_name %in% colnames(dataset)) {
    warning(paste("Feature", feature_name, "not found in dataset", dataset_name))
    next
  }
  
  feature_df <- data.frame(
    JRID = suv.info.comm.df$JRID,
    feature_value = dataset[[feature_name]]
  )
  
  median_cutoff <- median(feature_df$feature_value, na.rm = TRUE)
  
  feature_df <- feature_df %>%
    dplyr::mutate(
      Group = ifelse(feature_value > median_cutoff, "High", "Low"),
      Group = factor(Group, levels = c("Low", "High"))
    )
  
  cox_df <- Clinical_cox %>%
    dplyr::left_join(feature_df, by = "JRID") %>%
    dplyr::select(
      OS,
      status,
      Group,
      Age,
      Disease_stage_at_diagnosis,
      Histological_Grading,
      Resection_margin,
      Tumordiameter,
      Tumor_number,
      Duct_morphology
    ) %>%
    tidyr::drop_na()
  
  cat("Complete cases:", nrow(cox_df), "\n")
  
  if (nrow(cox_df) < 20) {
    warning(paste("Too few complete cases for", feature_name))
    next
  }
  
  cox_model <- coxph(
    Surv(OS, status) ~
      Group +
      Age +
      Disease_stage_at_diagnosis +
      Histological_Grading +
      Resection_margin +
      Tumordiameter +
      Tumor_number +
      Duct_morphology,
    data = cox_df
  )
  
  cox_models[[paste0("Fig", plot_label)]] <- cox_model
  
  print(summary(cox_model))
  
  # Save tidy Cox results
  cox_summary_table <- broom::tidy(
    cox_model,
    exponentiate = TRUE,
    conf.int = TRUE
  ) %>%
    dplyr::mutate(
      Fig = paste0("Fig", plot_label),
      Dataset = dataset_name,
      Feature = feature_name,
      N = nrow(cox_df)
    ) %>%
    dplyr::select(
      Fig,
      Dataset,
      Feature,
      N,
      term,
      estimate,
      conf.low,
      conf.high,
      p.value
    )
  
  cox_results_list[[paste0("Fig", plot_label)]] <- cox_summary_table
  
  cox_complete_cases <- rbind(
    cox_complete_cases,
    data.frame(
      Fig = paste0("Fig", plot_label),
      Dataset = dataset_name,
      Feature = feature_name,
      N_complete = nrow(cox_df)
    )
  )
  
  # Forest plot
  forest_plot <- ggforest(
    cox_model,
    data = cox_df,
    main = paste0("Fig ", plot_label, ": Multivariable Cox model"),
    cpositions = c(0.02, 0.22, 0.40),
    fontsize = 0.8,
    refLabel = "Reference",
    noDigits = 2
  )
  
  file_base <- paste0(
    "Fig", plot_label,
    "_multivariable_Cox_forest_",
    clean_filename(dataset_name),
    "_",
    clean_filename(feature_name)
  )
  
  save_plot_png_eps(
    plot_object = forest_plot,
    file_base = file_base,
    width = 9,
    height = 6
  )
}

cox_results <- bind_rows(cox_results_list)

write.csv(
  cox_results,
  file = paste0(plot_dir, "multivariable_cox_results_summary.csv"),
  row.names = FALSE
)

write.csv(
  cox_complete_cases,
  file = paste0(plot_dir, "multivariable_cox_complete_cases_summary.csv"),
  row.names = FALSE
)

################################################################################
# DONE
################################################################################

cat("\nDone.\n")
cat("Saved 4 quartile KM PNG/EPS plots if all features were found.\n")
cat("Saved 4 multivariable Cox PNG/EPS forest plots if models had enough complete cases.\n")
cat("Output folder:\n", plot_dir, "\n")