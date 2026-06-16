################################################################################
# Fig3_D_quadr and Fig3_E_quadr
# Quartile KM plots + EPS export
################################################################################

library(dplyr)
library(readxl)
library(survival)
library(survminer)
library(ggplot2)

################################################################################
# 1. Load segmented panel two data
################################################################################

Merged_Tumor_Data <- readRDS(
  "/mnt/8TB/Projects/PRECEDENCE/Anastasiia/processed_data/panel_two-segmented_log2.rds"
)

# Remove features with too many zeros
zero_fraction <- colMeans(Merged_Tumor_Data == 0, na.rm = TRUE)
Merged_Tumor_Data <- Merged_Tumor_Data[, zero_fraction <= 0.8]

dim(Merged_Tumor_Data)

################################################################################
# 2. Load and clean clinical data
################################################################################

info.df <- read_excel(
  "/mnt/8TB/Projects/PRECEDENCE/Anastasiia/input_data/Clinical_and_FMI_Data_Ireland_JR_finished.xlsx"
)


colnames(info.df) <- c(
  "PatID",
  "FMI",
  "mIHC_Slide_ID",
  "TLO",
  "Tu_morphology",
  "duct.size",
  "Gender",
  "Age",
  "diagnosis.stage",
  "histological.grading",
  "status",
  "OS.days",
  "OS.exact"
)

info.df <- info.df %>%
  dplyr::select(PatID, status, OS.exact) %>%
  dplyr::mutate(
    status = as.numeric(status),
    OS.exact = as.numeric(OS.exact)
  ) %>%
  dplyr::filter(status %in% c(0, 1)) %>%
  dplyr::filter(!is.na(OS.exact), !is.na(status))

################################################################################
# 3. Keep common patients only
################################################################################

common_patients <- intersect(Merged_Tumor_Data$PatID, info.df$PatID)

Merged_Tumor_Data <- Merged_Tumor_Data %>%
  dplyr::filter(PatID %in% common_patients) %>%
  dplyr::arrange(PatID)

info.df <- info.df %>%
  dplyr::filter(PatID %in% common_patients) %>%
  dplyr::arrange(PatID)

identical(Merged_Tumor_Data$PatID, info.df$PatID)

################################################################################
# 4. Find significant KM features using median split
################################################################################

cell.density.names <- colnames(Merged_Tumor_Data)[-1]

km_results <- data.frame(
  Feature = character(),
  P.Value = numeric(),
  stringsAsFactors = FALSE
)

for (feature_name in cell.density.names) {
  
  feature_values <- Merged_Tumor_Data[[feature_name]]
  OS_times <- info.df$OS.exact
  event_status <- info.df$status
  
  km_data <- data.frame(
    OS.exact = OS_times,
    status = event_status,
    feature = feature_values
  )
  
  km_data <- km_data[complete.cases(km_data), ]
  
  median_cutoff <- median(km_data$feature, na.rm = TRUE)
  
  km_data$Feature_Group <- ifelse(
    km_data$feature > median_cutoff,
    "High",
    "Low"
  )
  
  surv_obj <- Surv(
    time = km_data$OS.exact,
    event = km_data$status
  )
  
  surv_diff <- survdiff(surv_obj ~ Feature_Group, data = km_data)
  
  p_value <- 1 - pchisq(
    surv_diff$chisq,
    df = length(surv_diff$n) - 1
  )
  
  km_results <- rbind(
    km_results,
    data.frame(
      Feature = feature_name,
      P.Value = p_value
    )
  )
}

significant_features <- km_results %>%
  dplyr::filter(P.Value < 0.05)

dim(significant_features)
print(significant_features)

################################################################################
# 5. Function for quartile KM plot
################################################################################

plot_quartile_km <- function(feature_name, plot_title, output_prefix) {
  
  df <- Merged_Tumor_Data %>%
    dplyr::select(PatID, value = all_of(feature_name)) %>%
    dplyr::left_join(
      info.df %>%
        dplyr::select(PatID, OS = OS.exact, status),
      by = "PatID"
    ) %>%
    dplyr::filter(
      !is.na(value),
      !is.na(OS),
      !is.na(status),
      status %in% c(0, 1)
    ) %>%
    dplyr::mutate(
      Quartile_num = dplyr::ntile(value, 4),
      Quartile = factor(
        Quartile_num,
        levels = c(1, 2, 3, 4),
        labels = c(
          "Q1 lowest",
          "Q2",
          "Q3",
          "Q4 highest"
        )
      )
    )
  
  df$Quartile <- factor(
    df$Quartile,
    levels = c("Q1 lowest", "Q2", "Q3", "Q4 highest")
  )
  
  df$Quartile_num <- as.numeric(df$Quartile)
  
  ##############################################################################
  # Quartile summary
  ##############################################################################
  
  quartile_summary <- df %>%
    dplyr::group_by(Quartile) %>%
    dplyr::summarise(
      n = n(),
      min_value = min(value, na.rm = TRUE),
      median_value = median(value, na.rm = TRUE),
      max_value = max(value, na.rm = TRUE),
      .groups = "drop"
    )
  
  print(quartile_summary)
  
  ##############################################################################
  # Survival analysis
  ##############################################################################
  
  surv_obj <- Surv(
    time = df$OS,
    event = df$status
  )
  
  fit_quartiles <- survfit(
    surv_obj ~ Quartile,
    data = df
  )
  
  # Overall log-rank test across 4 quartiles
  logrank_test <- survdiff(
    surv_obj ~ Quartile,
    data = df
  )
  
  logrank_p <- 1 - pchisq(
    logrank_test$chisq,
    df = length(logrank_test$n) - 1
  )
  
  # Cox trend test: Q1 -> Q4
  cox_trend <- coxph(
    Surv(OS, status) ~ Quartile_num,
    data = df
  )
  
  cox_trend_summary <- summary(cox_trend)
  
  trend_p <- cox_trend_summary$coefficients[1, "Pr(>|z|)"]
  trend_hr <- cox_trend_summary$coefficients[1, "exp(coef)"]
  trend_ci_low <- cox_trend_summary$conf.int[1, "lower .95"]
  trend_ci_high <- cox_trend_summary$conf.int[1, "upper .95"]
  
  cat("\nFeature:", feature_name, "\n")
  cat("Log-rank p:", signif(logrank_p, 3), "\n")
  cat("HR per quartile increase:", round(trend_hr, 3), "\n")
  cat("95% CI:", round(trend_ci_low, 3), "-", round(trend_ci_high, 3), "\n")
  cat("P trend:", signif(trend_p, 3), "\n")
  
  trend_label <- paste0(
    "Log-rank p = ", signif(logrank_p, 3),
    "\nP trend = ", signif(trend_p, 3),
    "\nHR per quartile = ", round(trend_hr, 2)
  )
  
  ##############################################################################
  # KM plot
  ##############################################################################
  
  km_plot <- ggsurvplot(
    fit_quartiles,
    data = df,
    pval = FALSE,
    risk.table = TRUE,
    conf.int = FALSE,
    title = plot_title,
    legend.title = "",
    legend.labs = levels(df$Quartile),
    xlab = "Time (months)",
    ylab = "Survival probability",
    ggtheme = theme_minimal() +
      theme(
        plot.title = element_text(
          size = 8,
          face = "bold",
          hjust = 0
        )
      )
  )
  
  km_plot$plot <- km_plot$plot +
    annotate(
      "text",
      x = max(df$OS, na.rm = TRUE) * 0.65,
      y = 0.95,
      label = trend_label,
      size = 3,
      hjust = 0
    )
  
  ##############################################################################
  # Save PNG
  ##############################################################################
  
  png(
    filename = paste0(
      "/mnt/8TB/Projects/PRECEDENCE/Anastasiia/code/TIGIT_paper/plots/",
      output_prefix,
      ".png"
    ),
    width = 6,
    height = 6,
    units = "in",
    res = 600
  )
  
  print(km_plot)
  
  dev.off()
  
  ##############################################################################
  # Save EPS
  ##############################################################################
  
  ggsave(
    filename = paste0(
      "/mnt/8TB/Projects/PRECEDENCE/Anastasiia/code/TIGIT_paper/plots/",
      output_prefix,
      ".eps"
    ),
    plot = print(km_plot),
    device = cairo_ps,
    width = 6,
    height = 6,
    units = "in"
  )
  
  return(km_plot)
}



################################################################################
# See all patient values for Fig3_D feature
################################################################################

feature_name <- significant_features$Feature[7]

Fig3_D_all_patient_values <- Merged_Tumor_Data %>%
  dplyr::select(PatID, value = all_of(feature_name)) %>%
  dplyr::left_join(
    info.df %>%
      dplyr::select(PatID, OS = OS.exact, status),
    by = "PatID"
  ) %>%
  dplyr::filter(
    !is.na(value),
    !is.na(OS),
    !is.na(status),
    status %in% c(0, 1)
  ) %>%
  dplyr::mutate(
    Quartile_num = dplyr::ntile(value, 4),
    Quartile = factor(
      Quartile_num,
      levels = c(1, 2, 3, 4),
      labels = c("Q1 lowest", "Q2", "Q3", "Q4 highest")
    ),
    status_label = dplyr::case_when(
      status == 0 ~ "Alive",
      status == 1 ~ "Deceased"
    )
  ) %>%
  dplyr::arrange(value)



################################################################################
# Fig3_D custom groups:
# value == 0  -> Q1 lowest
# value > 0   -> split into Q2 / Q3 / Q4 highest
################################################################################

feature_name <- significant_features$Feature[7]

Fig3_D_custom_quartiles <- Merged_Tumor_Data %>%
  dplyr::select(PatID, value = all_of(feature_name)) %>%
  dplyr::left_join(
    info.df %>%
      dplyr::select(PatID, OS = OS.exact, status),
    by = "PatID"
  ) %>%
  dplyr::filter(
    !is.na(value),
    !is.na(OS),
    !is.na(status),
    status %in% c(0, 1)
  ) %>%
  dplyr::mutate(
    Positive_rank = NA_integer_
  )

Fig3_D_custom_quartiles$Positive_rank[
  Fig3_D_custom_quartiles$value > 0
] <- dplyr::ntile(
  Fig3_D_custom_quartiles$value[Fig3_D_custom_quartiles$value > 0],
  3
)

Fig3_D_custom_quartiles <- Fig3_D_custom_quartiles %>%
  dplyr::mutate(
    Quartile = dplyr::case_when(
      value == 0 ~ "Q1 lowest",
      value > 0 & Positive_rank == 1 ~ "Q2",
      value > 0 & Positive_rank == 2 ~ "Q3",
      value > 0 & Positive_rank == 3 ~ "Q4 highest"
    ),
    Quartile = factor(
      Quartile,
      levels = c("Q1 lowest", "Q2", "Q3", "Q4 highest")
    ),
    Quartile_num = as.numeric(Quartile)
  )


################################################################################
# Check new groups
################################################################################

Fig3_D_custom_quartile_numbers <- Fig3_D_custom_quartiles %>%
  dplyr::group_by(Quartile) %>%
  dplyr::summarise(
    n_patients = n(),
    min_value = min(value, na.rm = TRUE),
    median_value = median(value, na.rm = TRUE),
    mean_value = mean(value, na.rm = TRUE),
    max_value = max(value, na.rm = TRUE),
    n_events = sum(status == 1, na.rm = TRUE),
    n_alive = sum(status == 0, na.rm = TRUE),
    .groups = "drop"
  )

print(Fig3_D_custom_quartile_numbers)

################################################################################
# Plot Fig3_D with custom groups:
# Q1 = all zero values
# Q2-Q4 = tertiles of positive values
################################################################################

surv_obj <- Surv(
  time = Fig3_D_custom_quartiles$OS,
  event = Fig3_D_custom_quartiles$status
)

fit_quartiles <- survfit(
  surv_obj ~ Quartile,
  data = Fig3_D_custom_quartiles
)

################################################################################
# Log-rank test across all 4 groups
################################################################################

logrank_test <- survdiff(
  surv_obj ~ Quartile,
  data = Fig3_D_custom_quartiles
)

logrank_p <- 1 - pchisq(
  logrank_test$chisq,
  df = length(logrank_test$n) - 1
)

################################################################################
# Cox trend test: Zero -> low positive -> medium positive -> high positive
################################################################################

cox_trend <- coxph(
  Surv(OS, status) ~ Quartile_num,
  data = Fig3_D_custom_quartiles
)

cox_trend_summary <- summary(cox_trend)

trend_p <- cox_trend_summary$coefficients[1, "Pr(>|z|)"]
trend_hr <- cox_trend_summary$coefficients[1, "exp(coef)"]
trend_ci_low <- cox_trend_summary$conf.int[1, "lower .95"]
trend_ci_high <- cox_trend_summary$conf.int[1, "upper .95"]

cat("\nFig3_D custom grouping:\n")
cat("Log-rank p:", signif(logrank_p, 3), "\n")
cat("HR per group increase:", round(trend_hr, 3), "\n")
cat("95% CI:", round(trend_ci_low, 3), "-", round(trend_ci_high, 3), "\n")
cat("P trend:", signif(trend_p, 3), "\n")

trend_label <- paste0(
  "Log-rank p = ", signif(logrank_p, 3),
  "\nP trend = ", signif(trend_p, 3),
  "\nHR per group = ", round(trend_hr, 2)
)

################################################################################
# KM plot
################################################################################

Fig3_D_quadr_custom_plot <- ggsurvplot(
  fit_quartiles,
  data = Fig3_D_custom_quartiles,
  pval = FALSE,
  risk.table = TRUE,
  conf.int = FALSE,
  title = "CD3+/TIGIT+/PD1-/LAG3-/CTLA4- / CD3+",
  legend.title = "",
  legend.labs = c(
    "Zero",
    "Low positive",
    "Medium positive",
    "High positive"
  ),
  xlab = "Time (months)",
  ylab = "Survival probability",
  ggtheme = theme_minimal() +
    theme(
      plot.title = element_text(
        size = 8,
        face = "bold",
        hjust = 0
      )
    )
)

Fig3_D_quadr_custom_plot$plot <- Fig3_D_quadr_custom_plot$plot +
  annotate(
    "text",
    x = max(Fig3_D_custom_quartiles$OS, na.rm = TRUE) * 0.65,
    y = 0.95,
    label = trend_label,
    size = 3,
    hjust = 0
  )

################################################################################
# Save PNG
################################################################################

png(
  "/mnt/8TB/Projects/PRECEDENCE/Anastasiia/code/TIGIT_paper/plots/Fig3_E_quadr_custom_zero.png",
  width = 6,
  height = 6,
  units = "in",
  res = 600
)

print(Fig3_D_quadr_custom_plot)

dev.off()

################################################################################
# Save EPS
################################################################################

# Save EPS manually
out_eps <- "/mnt/8TB/Projects/PRECEDENCE/Anastasiia/code/TIGIT_paper/plots/Fig3_E_quadr_custom_zero.eps"

grDevices::cairo_ps(
  filename = out_eps,
  width = 6,
  height = 6,
  onefile = FALSE,
  fallback_resolution = 600
)

print(Fig3_D_quadr_custom_plot)

dev.off()
################################################################################
# 7. 
################################################################################
# Fig3_E: Zero vs Positive KM plot
# Use this because 97/123 patients have value == 0, so quartiles are not valid
################################################################################

feature_name <- significant_features$Feature[3]

################################################################################
# 1. Prepare patient-level data
################################################################################

Fig3_E_zero_positive <- Merged_Tumor_Data %>%
  dplyr::select(PatID, value = all_of(feature_name)) %>%
  dplyr::left_join(
    info.df %>%
      dplyr::select(PatID, OS = OS.exact, status),
    by = "PatID"
  ) %>%
  dplyr::filter(
    !is.na(value),
    !is.na(OS),
    !is.na(status),
    status %in% c(0, 1)
  ) %>%
  dplyr::mutate(
    Group = dplyr::case_when(
      value == 0 ~ "Zero",
      value > 0 ~ "Positive"
    ),
    Group = factor(
      Group,
      levels = c("Zero", "Positive")
    ),
    status_label = dplyr::case_when(
      status == 0 ~ "Alive",
      status == 1 ~ "Deceased",
      TRUE ~ NA_character_
    )
  )

################################################################################
# 2. Check group numbers
################################################################################

Fig3_E_group_numbers <- Fig3_E_zero_positive %>%
  dplyr::group_by(Group) %>%
  dplyr::summarise(
    n_patients = n(),
    min_value = min(value, na.rm = TRUE),
    median_value = median(value, na.rm = TRUE),
    mean_value = mean(value, na.rm = TRUE),
    max_value = max(value, na.rm = TRUE),
    n_events = sum(status == 1, na.rm = TRUE),
    n_alive = sum(status == 0, na.rm = TRUE),
    .groups = "drop"
  )

print(Fig3_E_group_numbers)


################################################################################
# 3. Patient-level table
################################################################################

Fig3_E_all_patient_values_zero_positive <- Fig3_E_zero_positive %>%
  dplyr::arrange(Group, value) %>%
  dplyr::select(
    PatID,
    Group,
    value,
    OS,
    status,
    status_label
  )



################################################################################
# 4. Survival analysis
################################################################################

surv_obj <- Surv(
  time = Fig3_E_zero_positive$OS,
  event = Fig3_E_zero_positive$status
)

fit_zero_positive <- survfit(
  surv_obj ~ Group,
  data = Fig3_E_zero_positive
)

logrank_test <- survdiff(
  surv_obj ~ Group,
  data = Fig3_E_zero_positive
)

logrank_p <- 1 - pchisq(
  logrank_test$chisq,
  df = length(logrank_test$n) - 1
)

cox_model <- coxph(
  Surv(OS, status) ~ Group,
  data = Fig3_E_zero_positive
)

cox_summary <- summary(cox_model)

hr <- cox_summary$coefficients[1, "exp(coef)"]
cox_p <- cox_summary$coefficients[1, "Pr(>|z|)"]
ci_low <- cox_summary$conf.int[1, "lower .95"]
ci_high <- cox_summary$conf.int[1, "upper .95"]

cat("\nFig3_E Zero vs Positive:\n")
cat("Feature:", feature_name, "\n")
cat("Log-rank p:", signif(logrank_p, 3), "\n")
cat("HR Positive vs Zero:", round(hr, 3), "\n")
cat("95% CI:", round(ci_low, 3), "-", round(ci_high, 3), "\n")
cat("Cox p:", signif(cox_p, 3), "\n")

################################################################################
# 5. KM plot
################################################################################

cox_label <- paste0(
  "Log-rank p = ", signif(logrank_p, 3),
  "\nHR Positive vs Zero = ", round(hr, 2),
  "\nCox p = ", signif(cox_p, 3)
)

Fig3_E_zero_positive_plot <- ggsurvplot(
  fit_zero_positive,
  data = Fig3_E_zero_positive,
  pval = FALSE,
  risk.table = TRUE,
  conf.int = FALSE,
  title = "CD3+/TIGIT-/PD1-/LAG3+/CTLA4- / CD3+",
  legend.title = "",
  legend.labs = c("Zero", "Positive"),
  xlab = "Time (months)",
  ylab = "Survival probability",
  ggtheme = theme_minimal() +
    theme(
      plot.title = element_text(
        size = 8,
        face = "bold",
        hjust = 0
      )
    )
)

Fig3_E_zero_positive_plot$plot <- Fig3_E_zero_positive_plot$plot +
  annotate(
    "text",
    x = max(Fig3_E_zero_positive$OS, na.rm = TRUE) * 0.65,
    y = 0.95,
    label = cox_label,
    size = 3,
    hjust = 0
  )

Fig3_E_zero_positive_plot

################################################################################
# 6. Save PNG
################################################################################

png(
  "/mnt/8TB/Projects/PRECEDENCE/Anastasiia/code/TIGIT_paper/plots/Fig3_D_zero_positive.png",
  width = 6,
  height = 6,
  units = "in",
  res = 600
)

print(Fig3_E_zero_positive_plot)

dev.off()

################################################################################
# 7. Save EPS
################################################################################
# Save Fig3_E_zero_positive_plot as EPS manually

out_eps <- "/mnt/8TB/Projects/PRECEDENCE/Anastasiia/code/TIGIT_paper/plots/Fig3_D_zero_positive.eps"

grDevices::cairo_ps(
  filename = out_eps,
  width = 6,
  height = 6,
  onefile = FALSE,
  fallback_resolution = 600
)

print(Fig3_E_zero_positive_plot)

dev.off()

