panel_two_raw <- readRDS("/mnt/8TB/Projects/PRECEDENCE/Anastasiia/processed_data/panel_two_raw.rds")

#A
library(ggplot2)
library(dplyr)
library(tidyr)
library(ggpubr)

#Calculate ratios for each region
panel_two_raw <- panel_two_raw %>%
  mutate(
    Core = `Core-CD3+/TIGIT-/PD1-/LAG3-/CTLA4-/FOXP3-` / `Core-CD3+`,
    Stroma = `Stroma-CD3+/TIGIT-/PD1-/LAG3-/CTLA4-/FOXP3-` / `Stroma-CD3+`,
    Margin = `Margin-CD3+/TIGIT-/PD1-/LAG3-/CTLA4-/FOXP3-` / `Margin-CD3+`,
    Liver = `Liver-CD3+/TIGIT-/PD1-/LAG3-/CTLA4-/FOXP3-` / `Liver-CD3+`
  )


ratios_long <- panel_two_raw %>%
  dplyr::select(Core, Stroma, Margin, Liver) %>%
  pivot_longer(cols = everything(), names_to = "Region", values_to = "Ratio")

# Plot

ratios_long$Region <- factor(ratios_long$Region, levels = c("Core", "Stroma", "Margin", "Liver"))

# Save to PNG
png("/mnt/8TB/Projects/PRECEDENCE/Anastasiia/plots/Fig3_a.png", width = 5.4, height = 5, units = 'in', res = 300)

ggplot(ratios_long, aes(x = Region, y = Ratio, fill = Region)) +
  geom_boxplot(alpha = 0.7, outlier.shape = NA) +
  geom_jitter(width = 0.15, size = 1.5, alpha = 0.6) +
  stat_compare_means(
    method = "wilcox.test",
    label = "p.signif",
    comparisons = list(
      c("Core", "Stroma"),
      c("Core", "Margin"),
      c("Core", "Liver"),
      c("Stroma", "Margin"),
      c("Stroma", "Liver"),
      c("Margin", "Liver")
    )
  ) +
  theme_minimal() +
  theme(
    plot.title = element_text(size = 10, face = "bold", hjust = 0),
    axis.text.x = element_text(size = 8, face = "bold"),
    axis.title = element_text(size = 8, face = "bold"),
    legend.position = "none"
  ) +
  labs(
    title = "Fraction of CD3+/TIGIT-/PD1-/LAG3-/CTLA4-/FOXP3- cells over CD3+",
    x = "", y = "Ratio"
  )

dev.off()


###############################################################################
#B

library(dplyr)
library(survival)
library(survminer)
library(readxl)

# Calculate Core ratio
panel_two_raw <- panel_two_raw %>%
  mutate(Core_ratio = `Core-CD3+/TIGIT-/PD1-/LAG3-/CTLA4-/FOXP3-` / `Core-CD3+`)

#  Read clinical data
Clinical <- read_excel("/mnt/8TB/Projects/PRECEDENCE/Anastasiia/input_data/Clinical_and_FMI_Data_Ireland_JR_finished.xlsx")

# Select relevant columns & rename for clarity
clinical_clean <- Clinical %>%
  dplyr::select(PatID = `PatID (RNAseq)`,
         OS = `OS (months)`,
         Status = `Survival status (0:alive, 1:deceased, 9:unknown)`) %>%
  filter(Status %in% c(0,1))  # Remove unknown survival status

# Merge clinical and panel data
merged_df <- panel_two_raw %>%
  dplyr::select(PatID, Core_ratio) %>%
  inner_join(clinical_clean, by = "PatID")

# Define groups based on 25th percentile
q25 <- quantile(merged_df$Core_ratio, 0.25, na.rm = TRUE)

merged_df <- merged_df %>%
  mutate(Group = ifelse(Core_ratio <= q25, "Low_25%", "Other"))

# Create and plot Kaplan–Meier curve
fit <- survfit(Surv(OS, Status) ~ Group, data = merged_df)
library(survminer)
library(survival)

png("/mnt/8TB/Projects/PRECEDENCE/Anastasiia/plots/Fig3_b.png", width = 5.4, height = 5, units = 'in', res = 300)

ggsurvplot(
  fit,
  data = merged_df,
  risk.table = TRUE,
  pval = TRUE,
  palette = c("#D55E00", "#0072B2"),
  title = "CD3+/TIGIT-/PD1-/LAG3-/CTLA4-/FOXP3- Low_q vs Others",
  xlab = "Time (months)",
  ylab = "Survival Probability",
  legend.title = "",
  legend.labs = c("Low 25%", "Other"),
  ggtheme = theme_minimal() +
    theme(
      plot.title = element_text(size = 10, face = "bold", hjust = 0)  # smaller + left-aligned
    )
)

dev.off()

###############################################################################
#C

Merged_Tumor_Data <- readRDS("/mnt/8TB/Projects/PRECEDENCE/Anastasiia/processed_data/panel_two-segmented_raw.rds")

# long-format data
fractions_df <- data.frame(
  Segmentation = rep(c("Stroma_Segmented_Core", "Tumor_Segmented_Core"), 
                     each = nrow(Merged_Tumor_Data)),
  Fraction = c(
    Merged_Tumor_Data$`CD3+/TIGIT-/PD1-/LAG3-/CTLA4-/FOXP3-_stroma_segmented_Core` / 
      Merged_Tumor_Data$`CD3+_stroma_segmented_Core`,
    
    Merged_Tumor_Data$`CD3+/TIGIT-/PD1-/LAG3-/CTLA4-/FOXP3-_tumor_segmented_Core` / 
      Merged_Tumor_Data$`CD3+_tumor_segmented_Core`))

# Remove any NA values
fractions_df <- na.omit(fractions_df)

png("/mnt/8TB/Projects/PRECEDENCE/Anastasiia/plots/fig3C_1.png", width = 4, height = 3, units = "in", res=300)
ggplot(fractions_df, aes(x = Segmentation, y = Fraction, color = Segmentation)) +
  geom_jitter(width = 0.2, size = 2, alpha = 0.7) +
  stat_summary(fun = mean, geom = "point", shape = 23, size = 7, fill = "black", color = "black") +
  scale_color_manual(values = c("Stroma_Segmented_Core" = "#008001", "Tumor_Segmented_Core" = "#a00000")) +
  theme_minimal() +
  labs(
    title = "CD3+/TIGIT-/PD1-/LAG3-/CTLA4-/FOXP3- over CD3+",
    x = "",
    y = "Fraction (%)"
  ) +
  theme(
    plot.title = element_text(size = 10, face = "bold", hjust = 0),  # Smaller & left-aligned
    legend.position = "none"
  )

dev.off()


library(survival)
library(survminer)
library(dplyr)

# `fractions_df` add PatID
fractions_df <- data.frame(
  Segmentation = rep(c("Stroma_Segmented_Core", "Tumor_Segmented_Core"), each = nrow(Merged_Tumor_Data)),
  Fraction = c(
    Merged_Tumor_Data$`CD3+/TIGIT-/PD1-/LAG3-/CTLA4-/FOXP3-_stroma_segmented_Core` / 
      Merged_Tumor_Data$`CD3+_stroma_segmented_Core`,
    
    Merged_Tumor_Data$`CD3+/TIGIT-/PD1-/LAG3-/CTLA4-/FOXP3-_tumor_segmented_Core` / 
      Merged_Tumor_Data$`CD3+_tumor_segmented_Core`
  ),
  PatID = rep(Merged_Tumor_Data$PatID, 2)
)

# clinical data
clinical_clean <- Clinical %>%
  dplyr::select(PatID = `PatID (RNAseq)`,
                OS = `OS (months)`,
                Status = `Survival status (0:alive, 1:deceased, 9:unknown)`) %>%
  filter(Status %in% c(0, 1))

# Merge data
fractions_df <- fractions_df %>%
  left_join(clinical_clean, by = "PatID") %>%
  filter(!is.na(Fraction))

# Plot K-M for Tumor_Segmented_Core
tumor_sub <- fractions_df %>% filter(Segmentation == "Tumor_Segmented_Core")
q25_tumor <- quantile(tumor_sub$Fraction, 0.25, na.rm = TRUE)
tumor_sub$Group <- ifelse(tumor_sub$Fraction <= q25_tumor, "Low 25%", "Other")
fit_tumor <- survfit(Surv(OS, Status) ~ Group, data = tumor_sub)


#fig3C
png("/mnt/8TB/Projects/PRECEDENCE/Anastasiia/plots/fig3C_2.png", width = 5, height = 5, units = "in", res=300)
ggsurvplot(
  fit_tumor,
  data = tumor_sub,
  risk.table = TRUE,
  pval = TRUE,
  palette = c("#D55E00", "#0072B2"),
  title = "Tumor Segmented Core: Low 25% vs Other",
  xlab = "Time (months)",
  ylab = "Survival Probability",
  legend.title = "",
  legend.labs = c("Low 25%", "Other"),
  ggtheme = theme_minimal() +
    theme(plot.title = element_text(size = 10, face = "bold", hjust = 0)))
dev.off()

# Plot K-M for Stroma_Segmented_Core
stroma_sub <- fractions_df %>% filter(Segmentation == "Stroma_Segmented_Core")
q25_stroma <- quantile(stroma_sub$Fraction, 0.25, na.rm = TRUE)
stroma_sub$Group <- ifelse(stroma_sub$Fraction <= q25_stroma, "Low 25%", "Other")
fit_stroma <- survfit(Surv(OS, Status) ~ Group, data = stroma_sub)

png("/mnt/8TB/Projects/PRECEDENCE/Anastasiia/plots/fig3C_3.png", width = 5, height = 5, units = "in", res=300)
ggsurvplot(
  fit_stroma,
  data = stroma_sub,
  risk.table = TRUE,
  pval = TRUE,
  palette = c("#D55E00", "#0072B2"),
  title = "Stroma Segmented Core: Low 25% vs Other",
  xlab = "Time (months)",
  ylab = "Survival Probability",
  legend.title = "",
  legend.labs = c("Low 25%", "Other"),
  ggtheme = theme_minimal() +
    theme(plot.title = element_text(size = 10, face = "bold", hjust = 0)))
dev.off()



##############################################################################
#D

Merged_Tumor_Data <- readRDS("/mnt/8TB/Projects/PRECEDENCE/Anastasiia/processed_data/panel_two-segmented_raw.rds")

# long-format data
fractions_df <- data.frame(
  Segmentation = rep(c("Stroma_Segmented_Stroma", "Tumor_Segmented_Stroma"), 
                     each = nrow(Merged_Tumor_Data)),
  Fraction = c(
    Merged_Tumor_Data$`CD3+/TIGIT-/PD1-/LAG3-/CTLA4-/FOXP3-_stroma_segmented_Stroma` / 
      Merged_Tumor_Data$`CD3+_stroma_segmented_Stroma`,
    
    Merged_Tumor_Data$`CD3+/TIGIT-/PD1-/LAG3-/CTLA4-/FOXP3-_tumor_segmented_Stroma` / 
      Merged_Tumor_Data$`CD3+_tumor_segmented_Stroma` ))

# Remove any NA values
fractions_df <- na.omit(fractions_df)
View(fractions_df)

png("/mnt/8TB/Projects/PRECEDENCE/Anastasiia/plots/fig3D_1.png", width = 4, height = 3, units = "in", res=300)
ggplot(fractions_df, aes(x = Segmentation, y = Fraction, color = Segmentation)) +
  geom_jitter(width = 0.2, size = 2, alpha = 0.7) +
  stat_summary(fun = mean, geom = "point", shape = 23, size = 7, fill = "black", color = "black") +
  scale_color_manual(values = c("Stroma_Segmented_Stroma" = "#008001", "Tumor_Segmented_Stroma" = "#a00000")) +
  theme_minimal() +
  labs(
    title = "CD3+/TIGIT-/PD1-/LAG3-/CTLA4-/FOXP3- over CD3+",
    x = "",
    y = "Fraction (%)"
  ) +
  theme(
    plot.title = element_text(size = 10, face = "bold", hjust = 0),  # Smaller & left-aligned
    legend.position = "none"
  )

dev.off()


library(survival)
library(survminer)
library(dplyr)

# `fractions_df` and add PatID
fractions_df <- data.frame(
  Segmentation = rep(c("Stroma_Segmented_Stroma", "Tumor_Segmented_Stroma"), each = nrow(Merged_Tumor_Data)),
  Fraction = c(
    Merged_Tumor_Data$`CD3+/TIGIT-/PD1-/LAG3-/CTLA4-/FOXP3-_stroma_segmented_Stroma` / 
      Merged_Tumor_Data$`CD3+_stroma_segmented_Stroma`,
    
    Merged_Tumor_Data$`CD3+/TIGIT-/PD1-/LAG3-/CTLA4-/FOXP3-_tumor_segmented_Stroma` / 
      Merged_Tumor_Data$`CD3+_tumor_segmented_Stroma`
  ),
  PatID = rep(Merged_Tumor_Data$PatID, 2)
)

#clinical data
clinical_clean <- Clinical %>%
  dplyr::select(PatID = `PatID (RNAseq)`,
                OS = `OS (months)`,
                Status = `Survival status (0:alive, 1:deceased, 9:unknown)`) %>%
  filter(Status %in% c(0, 1))


fractions_df <- fractions_df %>%
  left_join(clinical_clean, by = "PatID") %>%
  filter(!is.na(Fraction))

#  Plot K-M 
tumor_sub <- fractions_df %>% filter(Segmentation == "Tumor_Segmented_Stroma")
q25_tumor <- quantile(tumor_sub$Fraction, 0.25, na.rm = TRUE)
tumor_sub$Group <- ifelse(tumor_sub$Fraction <= q25_tumor, "Low 25%", "Other")
fit_tumor <- survfit(Surv(OS, Status) ~ Group, data = tumor_sub)


#fig3C
png("/mnt/8TB/Projects/PRECEDENCE/Anastasiia/plots/fig3D_2.png", width = 5, height = 5, units = "in", res=300)
ggsurvplot(
  fit_tumor,
  data = tumor_sub,
  risk.table = TRUE,
  pval = TRUE,
  palette = c("#D55E00", "#0072B2"),
  title = "Tumor Segmented Stroma: Low 25% vs Other",
  xlab = "Time (months)",
  ylab = "Survival Probability",
  legend.title = "",
  legend.labs = c("Low 25%", "Other"),
  ggtheme = theme_minimal() +
    theme(plot.title = element_text(size = 10, face = "bold", hjust = 0)))
dev.off()


#fig3D
# Step 5: Plot K-M for Stroma_Segmented_Core
stroma_sub <- fractions_df %>% filter(Segmentation == "Stroma_Segmented_Stroma")
q25_stroma <- quantile(stroma_sub$Fraction, 0.25, na.rm = TRUE)
stroma_sub$Group <- ifelse(stroma_sub$Fraction <= q25_stroma, "Low 25%", "Other")
fit_stroma <- survfit(Surv(OS, Status) ~ Group, data = stroma_sub)

png("/mnt/8TB/Projects/PRECEDENCE/Anastasiia/plots/fig3D_3.png", width = 5, height = 5, units = "in", res=300)
ggsurvplot(
  fit_stroma,
  data = stroma_sub,
  risk.table = TRUE,
  pval = TRUE,
  palette = c("#D55E00", "#0072B2"),
  title = "Stroma Segmented Stroma: Low 25% vs Other",
  xlab = "Time (months)",
  ylab = "Survival Probability",
  legend.title = "",
  legend.labs = c("Low 25%", "Other"),
  ggtheme = theme_minimal() +
    theme(plot.title = element_text(size = 10, face = "bold", hjust = 0)))
dev.off()



