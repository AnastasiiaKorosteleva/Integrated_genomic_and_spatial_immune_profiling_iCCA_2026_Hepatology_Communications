#2. survival - all 4 quartiles + trend test

library(survival)
library(survminer)
library(dplyr)
library(readxl)
library(ggplot2)

# Calculate fraction of CD3+ cells without inhibitory checkpoints
No_IC_Core <- panel_two_raw$`Core-CD3+/TIGIT-/PD1-/LAG3-/CTLA4-/FOXP3-` /
  panel_two_raw$`Core-CD3+`

core_df <- data.frame(
  PatID = panel_two_raw$PatID,
  No_IC_Core = No_IC_Core
)

# Create 4 quartiles
core_df <- core_df %>%
 dplyr:: filter(!is.na(No_IC_Core)) %>%
  dplyr::mutate(
    Quartile_num = ntile(No_IC_Core, 4),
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

# Check quartile ranges
quartile_summary <- core_df %>%
 dplyr:: group_by(Quartile) %>%
  dplyr::summarise(
    n = n(),
    min_value = min(No_IC_Core, na.rm = TRUE),
    median_value = median(No_IC_Core, na.rm = TRUE),
    max_value = max(No_IC_Core, na.rm = TRUE),
    .groups = "drop"
  )

print(quartile_summary)

# Load Clinical data
Clinical <- read_excel(
  "/mnt/8TB/Projects/PRECEDENCE/Anastasiia/input_data/Clinical_and_FMI_Data_Ireland_JR_finished.xlsx"
)

# Clean clinical data
Clinical_clean <- Clinical %>%
  dplyr::mutate(
    PatID = `PatID (RNAseq)`,
    status = as.numeric(`Survival status (0:alive, 1:deceased, 9:unknown)`),
    OS = as.numeric(`OS (months)`)
  ) %>%
  dplyr:: filter(status %in% c(0, 1)) %>%
  dplyr:: filter(!is.na(OS), !is.na(status))

# Merge clinical and immune data
merged_df <- left_join(core_df, Clinical_clean, by = "PatID") %>%
  dplyr:: filter(!is.na(OS), !is.na(status), !is.na(Quartile))

# Make sure quartiles are ordered correctly
merged_df$Quartile <- factor(
  merged_df$Quartile,
  levels = c("Q1 lowest", "Q2", "Q3", "Q4 highest")
)

merged_df$Quartile_num <- as.numeric(merged_df$Quartile)

# Survival object
surv_obj <- Surv(time = merged_df$OS, event = merged_df$status)

# Kaplan-Meier fit for 4 quartiles
fit_quartiles <- survfit(surv_obj ~ Quartile, data = merged_df)

# Overall log-rank test across all 4 quartiles
logrank_test <- survdiff(surv_obj ~ Quartile, data = merged_df)
logrank_p <- 1 - pchisq(logrank_test$chisq, df = length(logrank_test$n) - 1)

cat("\nOverall log-rank p-value across 4 quartiles:", signif(logrank_p, 3), "\n")

# Cox trend test
# This tests whether survival changes progressively from Q1 -> Q4
cox_trend <- coxph(
  Surv(OS, status) ~ Quartile_num,
  data = merged_df
)

cox_trend_summary <- summary(cox_trend)

trend_p <- cox_trend_summary$coefficients[1, "Pr(>|z|)"]
trend_hr <- cox_trend_summary$coefficients[1, "exp(coef)"]
trend_ci_low <- cox_trend_summary$conf.int[1, "lower .95"]
trend_ci_high <- cox_trend_summary$conf.int[1, "upper .95"]

cat("\nCox trend test:\n")
cat("HR per quartile increase:", round(trend_hr, 3), "\n")
cat("95% CI:", round(trend_ci_low, 3), "-", round(trend_ci_high, 3), "\n")
cat("p-trend:", signif(trend_p, 3), "\n")

# Text to add to plot
trend_label <- paste0(
  "Log-rank p = ", signif(logrank_p, 3),
  "\nP trend = ", signif(trend_p, 3),
  "\nHR per quartile = ", round(trend_hr, 2)
)

# Kaplan-Meier plot with all 4 quartiles
km_plot <- ggsurvplot(
  fit_quartiles,
  data = merged_df,
  pval = FALSE,
  risk.table = TRUE,
  conf.int = FALSE,
  title = "CD3+/TIGIT-/PD1-/LAG3-/CTLA4-/FOXP3- / CD3+ in core by quartiles",
  legend.title = "",
  legend.labs = levels(merged_df$Quartile),
  xlab = "Time (months)",
  ylab = "Survival probability",
  ggtheme = theme_minimal() +
    theme(
      plot.title = element_text(size = 8, face = "bold", hjust = 0)
    )
)

# Add log-rank and trend-test text to KM plot
km_plot$plot <- km_plot$plot +
  annotate(
    "text",
    x = max(merged_df$OS, na.rm = TRUE) * 0.65,
    y = 0.95,
    label = trend_label,
    size = 3,
    hjust = 0
  )









# Table showing real values and assigned quartile for every patient
core_quartile_values <- core_df %>%
  dplyr::arrange(No_IC_Core) %>%
  dplyr::select(
    PatID,
    No_IC_Core,
    Quartile_num,
    Quartile
  )

View(core_quartile_values)











# Save Kaplan-Meier plot
png(
  "/mnt/8TB/Projects/PRECEDENCE/Anastasiia/code/TIGIT_paper/plots/Fig3_C_quartiles_KM_trend.png",
  width = 6,
  height = 6,
  units = "in",
  res = 600
)

print(km_plot)

dev.off()

# Optional: separate trend plot showing HR direction across quartiles
# Cox model using Q1 as reference
cox_quartile <- coxph(
  Surv(OS, status) ~ Quartile,
  data = merged_df
)

cox_quartile_summary <- summary(cox_quartile)

hr_df <- data.frame(
  Quartile = rownames(cox_quartile_summary$coefficients),
  HR = cox_quartile_summary$coefficients[, "exp(coef)"],
  CI_low = cox_quartile_summary$conf.int[, "lower .95"],
  CI_high = cox_quartile_summary$conf.int[, "upper .95"],
  p_value = cox_quartile_summary$coefficients[, "Pr(>|z|)"]
)

# Add Q1 reference manually
hr_df <- bind_rows(
  data.frame(
    Quartile = "Q1 lowest",
    HR = 1,
    CI_low = 1,
    CI_high = 1,
    p_value = NA
  ),
  hr_df
)

hr_df$Quartile <- gsub("Quartile", "", hr_df$Quartile)
hr_df$Quartile <- factor(
  hr_df$Quartile,
  levels = c("Q1 lowest", "Q2", "Q3", "Q4 highest")
)

trend_plot <- ggplot(hr_df, aes(x = Quartile, y = HR)) +
  geom_point(size = 3) +
  geom_errorbar(
    aes(ymin = CI_low, ymax = CI_high),
    width = 0.15
  ) +
  geom_hline(yintercept = 1, linetype = "dashed") +
  labs(
    title = "Hazard ratio by quartile",
    subtitle = paste0(
      "P trend = ", signif(trend_p, 3),
      "; HR per quartile increase = ", round(trend_hr, 2)
    ),
    x = "Quartile of No-IC CD3+ fraction in core",
    y = "Hazard ratio"
  ) +
  theme_minimal() +
  theme(
    plot.title = element_text(size = 10, face = "bold"),
    axis.text.x = element_text(angle = 30, hjust = 1)
  )



# Save trend plot
png(
  "/mnt/8TB/Projects/PRECEDENCE/Anastasiia/code/TIGIT_paper/plots/Fig3_C_quartiles_HR_trend.png",
  width = 5,
  height = 4,
  units = "in",
  res = 300
)

print(trend_plot)

dev.off()

################################################################################
# EPS 1: Quartile KM plot with trend test
################################################################################

out_eps <- "/mnt/8TB/Projects/PRECEDENCE/Anastasiia/code/TIGIT_paper/plots/Fig3_C_quartiles_KM_trend.eps"

grDevices::cairo_ps(
  filename = out_eps,
  width = 6,
  height = 6,
  onefile = FALSE,
  fallback_resolution = 600
)

print(km_plot)

dev.off()


################################################################################
# EPS 2: Quartile HR trend plot
################################################################################

out_eps <- "/mnt/8TB/Projects/PRECEDENCE/Anastasiia/code/TIGIT_paper/plots/Fig3_C_quartiles_HR_trend.eps"

grDevices::cairo_ps(
  filename = out_eps,
  width = 5,
  height = 4,
  onefile = FALSE,
  fallback_resolution = 600
)

print(trend_plot)

dev.off()


################################################################################
# Additional KM plot: median split High vs Low
################################################################################

# Median threshold
median_cutoff <- median(core_df$No_IC_Core, na.rm = TRUE)

# Create High / Low groups
core_df_median <- core_df %>%
  dplyr::mutate(
    No_IC_Core_group = ifelse(
      No_IC_Core > median_cutoff,
      "High",
      "Low"
    ),
    No_IC_Core_group = factor(
      No_IC_Core_group,
      levels = c("Low", "High")
    )
  )

cat("\nMedian cutoff for No_IC_Core:", median_cutoff, "\n")

# Merge with clinical data
merged_df_median <- left_join(core_df_median, Clinical_clean, by = "PatID") %>%
  dplyr::filter(
    !is.na(OS),
    !is.na(status),
    !is.na(No_IC_Core_group)
  )

# Survival object
surv_obj_median <- Surv(
  time = merged_df_median$OS,
  event = merged_df_median$status
)

# Kaplan-Meier fit
fit_median <- survfit(
  surv_obj_median ~ No_IC_Core_group,
  data = merged_df_median
)

# Log-rank test
logrank_median <- survdiff(
  surv_obj_median ~ No_IC_Core_group,
  data = merged_df_median
)

logrank_median_p <- 1 - pchisq(
  logrank_median$chisq,
  df = length(logrank_median$n) - 1
)

cat("\nMedian split log-rank p-value:", signif(logrank_median_p, 3), "\n")

# Cox model: High vs Low
cox_median <- coxph(
  Surv(OS, status) ~ No_IC_Core_group,
  data = merged_df_median
)

cox_median_summary <- summary(cox_median)

median_hr <- cox_median_summary$coefficients[1, "exp(coef)"]
median_ci_low <- cox_median_summary$conf.int[1, "lower .95"]
median_ci_high <- cox_median_summary$conf.int[1, "upper .95"]
median_p <- cox_median_summary$coefficients[1, "Pr(>|z|)"]

cat("\nCox model High vs Low:\n")
cat("HR High vs Low:", round(median_hr, 3), "\n")
cat("95% CI:", round(median_ci_low, 3), "-", round(median_ci_high, 3), "\n")
cat("p-value:", signif(median_p, 3), "\n")

# Label for plot
median_label <- paste0(
  "Log-rank p = ", signif(logrank_median_p, 3),
  "\nHR High vs Low = ", round(median_hr, 2),
  "\n95% CI = ", round(median_ci_low, 2), "-", round(median_ci_high, 2)
)

# Kaplan-Meier plot
km_plot_median <- ggsurvplot(
  fit_median,
  data = merged_df_median,
  pval = FALSE,
  risk.table = TRUE,
  conf.int = FALSE,
  title = "CD3+/TIGIT-/PD1-/LAG3-/CTLA4-/FOXP3- / CD3+ in core",
  legend.title = "",
  legend.labs = c("Low", "High"),
  xlab = "Time (months)",
  ylab = "Survival probability",
  ggtheme = theme_minimal() +
    theme(
      plot.title = element_text(size = 8, face = "bold", hjust = 0)
    )
)

# Add p-value and HR text
km_plot_median$plot <- km_plot_median$plot +
  annotate(
    "text",
    x = max(merged_df_median$OS, na.rm = TRUE) * 0.65,
    y = 0.95,
    label = median_label,
    size = 3,
    hjust = 0
  )



# EPS 3: Median-split KM plot

out_eps <- "/mnt/8TB/Projects/PRECEDENCE/Anastasiia/code/TIGIT_paper/plots/Fig3_C_median_KM.eps"

grDevices::cairo_ps(
  filename = out_eps,
  width = 6,
  height = 6,
  onefile = FALSE,
  fallback_resolution = 600
)

print(km_plot_median)

dev.off()

# Save median KM plot
png(
  "/mnt/8TB/Projects/PRECEDENCE/Anastasiia/code/TIGIT_paper/plots/Fig3_C_median_KM.png",
  width = 6,
  height = 6,
  units = "in",
  res = 600
)

print(km_plot_median)

dev.off()


