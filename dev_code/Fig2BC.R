#################################################################################
Merged_Tumor_Data <- readRDS("/mnt/8TB/Projects/PRECEDENCE/Anastasiia/processed_data/panel_two-segmented_raw.rds")

#survival analysis
info.df=read_excel("/mnt/8TB/Projects/PRECEDENCE/Anastasiia/input_data/Clinical_and_FMI_Data_Ireland_JR_finished.xlsx")
col.exp=colnames(info.df)
colnames(info.df)=c("PatID","FMI", "mIHC_Slide_ID", "TLO","Tu_morphology", "duct.size","Gender",
                    "Age","diagnosis.stage","histological.grading","status","OS.days","OS.exact")

info.df$FMI <- NULL
info.df$mIHC_Slide_ID <- NULL
info.df$TLO <- NULL
info.df$Tu_morphology <- NULL
info.df$duct.size <- NULL
info.df$Gender <- NULL
info.df$Age <- NULL
info.df$diagnosis.stage <- NULL
info.df$histological.grading <- NULL
info.df$OS.days<- NULL


common_patients <- intersect(Merged_Tumor_Data$PatID, info.df$PatID)
Merged_Tumor_Data <- Merged_Tumor_Data[Merged_Tumor_Data$PatID %in% common_patients, ]
info.df <- info.df[info.df$PatID %in% common_patients, ]
Merged_Tumor_Data <- Merged_Tumor_Data[order(Merged_Tumor_Data$PatID), ]
info.df <- info.df[order(info.df$PatID), ]
identical(Merged_Tumor_Data$PatID, info.df$PatID)


#Core
#fractions of IC+ cells
Stroma_TIGIT <- Merged_Tumor_Data$`CD3+/TIGIT+/PD1-/LAG3-/CTLA4-/FOXP3-_stroma_segmented_Core` / 
  Merged_Tumor_Data$`CD3+_stroma_segmented_Core`

Tumor_TIGIT <- Merged_Tumor_Data$`CD3+/TIGIT+/PD1-/LAG3-/CTLA4-/FOXP3-_tumor_segmented_Core` / 
  Merged_Tumor_Data$`CD3+_tumor_segmented_Core`

Stroma_PD1 <- Merged_Tumor_Data$`CD3+/TIGIT-/PD1+/LAG3-/CTLA4-/FOXP3-_stroma_segmented_Core` / 
  Merged_Tumor_Data$`CD3+_stroma_segmented_Core`

Tumor_PD1 <- Merged_Tumor_Data$`CD3+/TIGIT-/PD1+/LAG3-/CTLA4-/FOXP3-_tumor_segmented_Core` / 
  Merged_Tumor_Data$`CD3+_tumor_segmented_Core`

Stroma_LAG3 <- Merged_Tumor_Data$`CD3+/TIGIT-/PD1-/LAG3+/CTLA4-/FOXP3-_stroma_segmented_Core` / 
  Merged_Tumor_Data$`CD3+_stroma_segmented_Core`

Tumor_LAG3 <- Merged_Tumor_Data$`CD3+/TIGIT-/PD1-/LAG3+/CTLA4-/FOXP3-_tumor_segmented_Core` / 
  Merged_Tumor_Data$`CD3+_tumor_segmented_Core`

Stroma_CTLA4 <- Merged_Tumor_Data$`CD3+/TIGIT-/PD1-/LAG3-/CTLA4+/FOXP3-_stroma_segmented_Core` / 
  Merged_Tumor_Data$`CD3+_stroma_segmented_Core`

Tumor_CTLA4 <- Merged_Tumor_Data$`CD3+/TIGIT-/PD1-/LAG3-/CTLA4+/FOXP3-_tumor_segmented_Core` / 
  Merged_Tumor_Data$`CD3+_tumor_segmented_Core`

Stroma_TIGIT_PD1 <- Merged_Tumor_Data$`CD3+/TIGIT+/PD1+/LAG3-_stroma_segmented_Core` / 
  Merged_Tumor_Data$`CD3+_stroma_segmented_Core`

Tumor_TIGIT_PD1 <- Merged_Tumor_Data$`CD3+/TIGIT+/PD1+/LAG3-_tumor_segmented_Core` / 
  Merged_Tumor_Data$`CD3+_tumor_segmented_Core`

Stroma_TIGIT_LAG3 <- Merged_Tumor_Data$`CD3+/TIGIT+/PD1-/LAG3+_stroma_segmented_Core` / 
  Merged_Tumor_Data$`CD3+_stroma_segmented_Core`

Tumor_TIGIT_LAG3 <- Merged_Tumor_Data$`CD3+/TIGIT+/PD1-/LAG3+_tumor_segmented_Core` / 
  Merged_Tumor_Data$`CD3+_tumor_segmented_Core`

Stroma_PD1_LAG3 <- Merged_Tumor_Data$`CD3+/TIGIT-/PD1+/LAG3+_stroma_segmented_Core` / 
  Merged_Tumor_Data$`CD3+_stroma_segmented_Core`

Tumor_PD1_LAG3 <- Merged_Tumor_Data$`CD3+/TIGIT-/PD1+/LAG3+_tumor_segmented_Core` / 
  Merged_Tumor_Data$`CD3+_tumor_segmented_Core`

fractions_core <- data.frame(
  Stroma_TIGIT, Tumor_TIGIT,
  Stroma_PD1, Tumor_PD1,
  Stroma_LAG3, Tumor_LAG3,
  Stroma_CTLA4, Tumor_CTLA4,
  Stroma_TIGIT_PD1, Tumor_TIGIT_PD1,
  Stroma_TIGIT_LAG3, Tumor_TIGIT_LAG3,
  Stroma_PD1_LAG3, Tumor_PD1_LAG3)



# Function to calculate mean and standard error
calculate_mean_se <- function(data) {
  mean_values <- colMeans(data, na.rm = TRUE)
  se_values <- apply(data, 2, function(x) sd(x, na.rm = TRUE) / sqrt(sum(!is.na(x))))
  return(list(mean = mean_values, se = se_values))
}

# Compute mean and standard error
fractions_stats <- calculate_mean_se(fractions_core)
mean_values <- fractions_stats$mean
se_values <- fractions_stats$se

# Define the correct order of factors
ordered_fractions_core <- c(
  "Stroma_TIGIT", "Tumor_TIGIT",
  "Stroma_PD1", "Tumor_PD1",
  "Stroma_LAG3", "Tumor_LAG3",
  "Stroma_CTLA4", "Tumor_CTLA4",
  "Stroma_TIGIT_PD1", "Tumor_TIGIT_PD1",
  "Stroma_TIGIT_LAG3", "Tumor_TIGIT_LAG3",
  "Stroma_PD1_LAG3", "Tumor_PD1_LAG3"
)

# Create a dataframe for plotting
fractions_plot_data <- data.frame(
  Fraction = factor(names(mean_values), levels = ordered_fractions_core),
  Mean = mean_values,
  SE = se_values,
  Type = rep(c("Stroma", "Tumor"), length(mean_values) / 2)
)

# Assign colors
color_map <- c("Stroma" = "#008001", "Tumor" = "#a00000")


library(ggplot2)

# Wilcoxon test + BH correction
p_vals <- sapply(seq(1, ncol(fractions_core), by = 2), function(i) {
  wilcox.test(fractions_core[[i]], fractions_core[[i + 1]], paired = TRUE)$p.value
})
adj_p <- p.adjust(p_vals, method = "BH")

# Only show significant comparisons
sig_idx <- which(adj_p < 0.05)
significance <- ifelse(adj_p < 0.001, "***",
                       ifelse(adj_p < 0.01, "**",
                              ifelse(adj_p < 0.05, "*", "")))

# Significance lines and labels at fixed Y, only for significant ones
sig_y <- 0.04
sig_df <- data.frame(
  x = (sig_idx - 1) * 2 + 1.5,
  y = sig_y,
  label = significance[sig_idx]
)

# Line width for half-bar distance
bar_offset <- 0.4

# Plot Fig2B
png("/mnt/8TB/Projects/PRECEDENCE/Anastasiia/plots/Fig2B.png", width = 7, height = 5, units = 'in', res = 600)
ggplot(fractions_plot_data, aes(x = Fraction, y = Mean, fill = Type)) +
  geom_bar(stat = "identity", position = position_dodge(width = 0.8), width = 0.7) +
  geom_errorbar(aes(ymin = Mean - SE, ymax = Mean + SE),
                width = 0.2, position = position_dodge(width = 0.8)) +
  geom_segment(data = sig_df,
               aes(x = x - bar_offset, xend = x + bar_offset, y = y, yend = y),
               inherit.aes = FALSE) +
  geom_text(data = sig_df,
            aes(x = x, y = y + 0.002, label = label),
            inherit.aes = FALSE, size = 5) +
  scale_fill_manual(values = color_map) +
  theme_minimal() +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1),
    legend.position = "none",
    plot.title = element_text(face = "bold", size = 22)
  ) +
  xlab(NULL) +
  ylab("Fraction") +
  ggtitle("IC expression in sub-segmented Core")
dev.off()

################################################################################
#Fig2C
#Stroma

Stroma_TIGIT <- Merged_Tumor_Data$`CD3+/TIGIT+/PD1-/LAG3-/CTLA4-/FOXP3-_stroma_segmented_Stroma` / 
  Merged_Tumor_Data$`CD3+_stroma_segmented_Stroma`

Tumor_TIGIT <- Merged_Tumor_Data$`CD3+/TIGIT+/PD1-/LAG3-/CTLA4-/FOXP3-_tumor_segmented_Stroma` / 
  Merged_Tumor_Data$`CD3+_tumor_segmented_Stroma`

Stroma_PD1 <- Merged_Tumor_Data$`CD3+/TIGIT-/PD1+/LAG3-/CTLA4-/FOXP3-_stroma_segmented_Stroma` / 
  Merged_Tumor_Data$`CD3+_stroma_segmented_Stroma`

Tumor_PD1 <- Merged_Tumor_Data$`CD3+/TIGIT-/PD1+/LAG3-/CTLA4-/FOXP3-_tumor_segmented_Stroma` / 
  Merged_Tumor_Data$`CD3+_tumor_segmented_Stroma`

Stroma_LAG3 <- Merged_Tumor_Data$`CD3+/TIGIT-/PD1-/LAG3+/CTLA4-/FOXP3-_stroma_segmented_Stroma` / 
  Merged_Tumor_Data$`CD3+_stroma_segmented_Stroma`

Tumor_LAG3 <- Merged_Tumor_Data$`CD3+/TIGIT-/PD1-/LAG3+/CTLA4-/FOXP3-_tumor_segmented_Stroma` / 
  Merged_Tumor_Data$`CD3+_tumor_segmented_Stroma`

Stroma_CTLA4 <- Merged_Tumor_Data$`CD3+/TIGIT-/PD1-/LAG3-/CTLA4+/FOXP3-_stroma_segmented_Stroma` / 
  Merged_Tumor_Data$`CD3+_stroma_segmented_Stroma`

Tumor_CTLA4 <- Merged_Tumor_Data$`CD3+/TIGIT-/PD1-/LAG3-/CTLA4+/FOXP3-_tumor_segmented_Stroma` / 
  Merged_Tumor_Data$`CD3+_tumor_segmented_Stroma`

Stroma_TIGIT_PD1 <- Merged_Tumor_Data$`CD3+/TIGIT+/PD1+/LAG3-_stroma_segmented_Stroma` / 
  Merged_Tumor_Data$`CD3+_stroma_segmented_Stroma`

Tumor_TIGIT_PD1 <- Merged_Tumor_Data$`CD3+/TIGIT+/PD1+/LAG3-_tumor_segmented_Stroma` / 
  Merged_Tumor_Data$`CD3+_tumor_segmented_Stroma`

Stroma_TIGIT_LAG3 <- Merged_Tumor_Data$`CD3+/TIGIT+/PD1-/LAG3+_stroma_segmented_Stroma` / 
  Merged_Tumor_Data$`CD3+_stroma_segmented_Stroma`

Tumor_TIGIT_LAG3 <- Merged_Tumor_Data$`CD3+/TIGIT+/PD1-/LAG3+_tumor_segmented_Stroma` / 
  Merged_Tumor_Data$`CD3+_tumor_segmented_Stroma`

Stroma_PD1_LAG3 <- Merged_Tumor_Data$`CD3+/TIGIT-/PD1+/LAG3+_stroma_segmented_Stroma` / 
  Merged_Tumor_Data$`CD3+_stroma_segmented_Stroma`

Tumor_PD1_LAG3 <- Merged_Tumor_Data$`CD3+/TIGIT-/PD1+/LAG3+_tumor_segmented_Stroma` / 
  Merged_Tumor_Data$`CD3+_tumor_segmented_Stroma`


# Create the fractions dataframe
fractions <- data.frame(
  Stroma_TIGIT, Tumor_TIGIT,
  Stroma_PD1, Tumor_PD1,
  Stroma_LAG3, Tumor_LAG3,
  Stroma_CTLA4, Tumor_CTLA4,
  Stroma_TIGIT_PD1, Tumor_TIGIT_PD1,
  Stroma_TIGIT_LAG3, Tumor_TIGIT_LAG3,
  Stroma_PD1_LAG3, Tumor_PD1_LAG3
)


fractions <- na.omit(fractions)
# Function to calculate mean and standard error
calculate_mean_se <- function(data) {
  mean_values <- colMeans(data, na.rm = TRUE)
  se_values <- apply(data, 2, function(x) sd(x, na.rm = TRUE) / sqrt(sum(!is.na(x))))
  return(list(mean = mean_values, se = se_values))
}

# Compute mean and SE
fractions_stats <- calculate_mean_se(fractions)
mean_values <- fractions_stats$mean
se_values <- fractions_stats$se

# Define the correct order of factors
ordered_fractions <- c(
  "Stroma_TIGIT", "Tumor_TIGIT",
  "Stroma_PD1", "Tumor_PD1",
  "Stroma_LAG3", "Tumor_LAG3",
  "Stroma_CTLA4", "Tumor_CTLA4",
  "Stroma_TIGIT_PD1", "Tumor_TIGIT_PD1",
  "Stroma_TIGIT_LAG3", "Tumor_TIGIT_LAG3",
  "Stroma_PD1_LAG3", "Tumor_PD1_LAG3"
)

# Create a dataframe for plotting
fractions_plot_data <- data.frame(
  Fraction = factor(names(mean_values), levels = ordered_fractions),
  Mean = mean_values,
  SE = se_values,
  Type = rep(c("Stroma", "Tumor"), length(mean_values) / 2)
)

# Assign colors
color_map <- c("Stroma" = "#008001", "Tumor" = "#a00000")

#Fig2C


# Generate comparison names
comparison_names <- sapply(seq(1, ncol(fractions), by = 2), function(i) {
  paste0(names(fractions)[i], " vs ", names(fractions)[i + 1])
})

# Wilcoxon test + BH correction
p_vals <- sapply(seq(1, ncol(fractions), by = 2), function(i) {
  wilcox.test(fractions[[i]], fractions[[i + 1]], paired = TRUE)$p.value
})
adj_p <- p.adjust(p_vals, method = "BH")

# Combine into a named data frame
wilcox_results <- data.frame(
  Comparison = comparison_names,
  Raw_p = p_vals,
  Adjusted_p = adj_p
)

#print(wilcox_results)

# Only show significant comparisons
sig_idx <- which(adj_p < 0.05)
significance <- ifelse(adj_p < 0.001, "***",
                       ifelse(adj_p < 0.01, "**",
                              ifelse(adj_p < 0.05, "*", "")))

# Significance lines and labels at fixed Y, only for significant ones
sig_y <- 0.05
sig_df <- data.frame(
  x = (sig_idx - 1) * 2 + 1.5,
  y = sig_y,
  label = significance[sig_idx]
)

# Line width for half-bar distance
bar_offset <- 0.4

# Plot Fig2C
png("/mnt/8TB/Projects/PRECEDENCE/Anastasiia/plots/Fig2C.png", width = 7, height = 5, units = 'in', res = 600)
ggplot(fractions_plot_data, aes(x = Fraction, y = Mean, fill = Type)) +
  geom_bar(stat = "identity", position = position_dodge(width = 0.8), width = 0.7) +
  geom_errorbar(aes(ymin = Mean - SE, ymax = Mean + SE),
                width = 0.2, position = position_dodge(width = 0.8)) +
  geom_segment(data = sig_df,
               aes(x = x - bar_offset, xend = x + bar_offset, y = y, yend = y),
               inherit.aes = FALSE) +
  geom_text(data = sig_df,
            aes(x = x, y = y + 0.002, label = label),
            inherit.aes = FALSE, size = 5) +
  scale_fill_manual(values = color_map) +
  theme_minimal() +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1),
    legend.position = "none",
    plot.title = element_text(face = "bold", size = 22)
  ) +
  xlab(NULL) +
  ylab("Fraction") +
  ggtitle("IC expression in sub-segmented Stroma")
dev.off()
