Merged_Tumor_Data <- readRDS("/mnt/8TB/Projects/PRECEDENCE/Anastasiia/processed_data/panel_two-segmented_raw.rds")

################################################################################
#tumor cells



library(ggplot2)
library(dplyr)
library(tidyr)

# Calculate ratios
Merged_Tumor_Data <- Merged_Tumor_Data %>%
  mutate(
    Core_Stroma_segmented_Ratio = `AE13+/TIGIT+_stroma_segmented_Core` / `AE13+_stroma_segmented_Core`,
    Core_Tumor_segmented_Ratio = `AE13+/TIGIT+_tumor_segmented_Core` / `AE13+_tumor_segmented_Core`,
    Stroma_Stroma_segmented_Ratio = `AE13+/TIGIT+_stroma_segmented_Stroma` / `AE13+_stroma_segmented_Stroma`,
    Stroma_Tumor_segmented_Ratio = `AE13+/TIGIT+_tumor_segmented_Stroma` / `AE13+_tumor_segmented_Stroma`
  )

# Convert to long format
ratio_long <- Merged_Tumor_Data %>%
  dplyr::select(Core_Stroma_segmented_Ratio, Core_Tumor_segmented_Ratio, Stroma_Stroma_segmented_Ratio, Stroma_Tumor_segmented_Ratio) %>%
  pivot_longer(cols = everything(), names_to = "Ratio", values_to = "Value") %>%
  mutate(
    Type = ifelse(grepl("Stroma_segmented", Ratio), "Stroma_seg", "Tumor_seg"),  # Assign labels for bars
    Category = ifelse(grepl("Core", Ratio), "Core", "Stroma")  # Assign "Core" or "Stroma" label
  )

# Rename bars for clarity
ratio_long$Ratio <- recode(ratio_long$Ratio,
                           "Core_Stroma_segmented_Ratio" = "Stroma_seg",
                           "Core_Tumor_segmented_Ratio" = "Tumor_seg",
                           "Stroma_Stroma_segmented_Ratio" = "Stroma_seg",
                           "Stroma_Tumor_segmented_Ratio" = "Tumor_seg")

# Compute mean values for each ratio (keeping Type and Category)
ratio_means <- ratio_long %>%
  group_by(Ratio, Type, Category) %>%
  summarise(Mean_Value = mean(Value, na.rm = TRUE), .groups = "drop")


# Define colors
colors <- c("Stroma_seg" = "#008001", "Tumor_seg" = "#a00000")




library(ggplot2)
library(dplyr)
library(tidyr)
library(patchwork)  # Library to combine plots

# Set common y-axis limit
y_limit <- c(0, 0.5)

# ---- PLOT FOR CORE ----
core_data <- ratio_long %>% filter(Category == "Core")
core_means <- ratio_means %>% filter(Category == "Core")

plot_core <- ggplot(core_data, aes(x = Ratio, y = Value, fill = Type)) +
  geom_bar(data = core_means, aes(x = Ratio, y = Mean_Value, fill = Type), 
           stat = "identity", alpha = 0.7, show.legend = FALSE) +  # Mean bar
  geom_jitter(width = 0.2, alpha = 0.5, color = "black", size = 1.5) +  # Individual data points
  scale_fill_manual(values = colors, guide = "none") +  # Hides the legend
  labs(title = "Core", y = "Ratio", x = "") + 
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 0, hjust = 0.5),  
        axis.text.y = element_text(size = 12),  
        plot.title = element_text(size = 14)) +  # **Makes title bold**
  ylim(y_limit)  # Set y-axis limit

# ---- PLOT FOR STROMA ----
stroma_data <- ratio_long %>% filter(Category == "Stroma")
stroma_means <- ratio_means %>% filter(Category == "Stroma")

plot_stroma <- ggplot(stroma_data, aes(x = Ratio, y = Value, fill = Type)) +
  geom_bar(data = stroma_means, aes(x = Ratio, y = Mean_Value, fill = Type), 
           stat = "identity", alpha = 0.7, show.legend = FALSE) +  # Mean bar
  geom_jitter(width = 0.2, alpha = 0.5, color = "black", size = 1.5) +  # Individual data points
  scale_fill_manual(values = colors, guide = "none") +  # Hides the legend
  labs(title = "Stroma", y = "", x = "") + 
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 0, hjust = 0.5),
        plot.title = element_text(size = 14)) +  # **Make title bold**
  ylim(y_limit)  # Set y-axis limit


combined_plot <- (plot_core | plot_stroma) + 
  plot_annotation(title = "AE13+/TIGIT+ in AE13+", theme = theme(plot.title = element_text(size = 12, face = "bold")))  

png("/mnt/8TB/Projects/PRECEDENCE/Anastasiia/plots/TIGIT_cancer_seg.png", res = 600, width = 4.5, height = 3, units = 'in')
print(combined_plot)
dev.off()




################################################################################
#PD1 + TIGIT

merged_data <- readRDS("/mnt/8TB/Projects/PRECEDENCE/Anastasiia/processed_data/panel_one_raw.rds")


library(ggplot2)
library(dplyr)
library(tidyr)  # Ensure tidyr is loaded for pivot_longer()

# Calculate ratios
merged_data <- merged_data %>%
  mutate(
    Core_Ratio = `Core-AE1_3+/PDL1+` / `Core-AE1_3+`,
    Stroma_Ratio = `Stroma-AE1_3+/PDL1+` / `Stroma-AE1_3+`,
    Margin_Ratio = `Margin-AE1_3+/PDL1+` / `Margin-AE1_3+`
  )

# Convert to long format for plotting
ratio_long <- merged_data %>%
  dplyr::select(Core_Ratio, Stroma_Ratio, Margin_Ratio) %>%
  pivot_longer(cols = everything(), names_to = "Ratio", values_to = "Value")

# Compute mean values for each ratio
ratio_means <- ratio_long %>%
  group_by(Ratio) %>%
  summarise(Mean_Value = mean(Value, na.rm = TRUE))

ratio_means_PDL1 <- ratio_means
ggplot_colors <- c("#F8766D", "#7CAE00", "#00BFC4")

# Create bar plot with shadowed real data points and no legend
ggplot(ratio_long, aes(x = Ratio, y = Value, fill = Ratio)) +
  geom_bar(data = ratio_means, aes(x = Ratio, y = Mean_Value, fill = Ratio), 
           stat = "identity", alpha = 0.7, show.legend = FALSE) +  # Mean bar
  geom_jitter(width = 0.2, alpha = 0.5, color = "black", size = 1.5) +  # Shadowed individual points
  scale_fill_manual(values = ggplot_colors, guide = "none") +  # Hides legend
  labs(title = "AE1_3+/PDL1+ in AE1_3+", y = "Ratio", x = "") +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))


################################################################################

panel_two_raw=readRDS("/mnt/8TB/Projects/PRECEDENCE/Anastasiia/input_data/panel_two_raw_data.Rds")


library(ggplot2)
library(dplyr)

# Calculate ratios
panel_two_raw <- panel_two_raw %>%
  mutate(
    Core_Ratio = `Core_AE13+/TIGIT+` / `Core_AE13+`,
    Stroma_Ratio = `Stroma_AE13+/TIGIT+` / `Stroma_AE13+`,
    Margin_Ratio = `Margin_AE13+/TIGIT+` / `Margin_AE13+`
  )

# Compute mean values for each ratio
ratio_means <- colMeans(panel_two_raw %>% dplyr::select(Core_Ratio, Stroma_Ratio, Margin_Ratio), na.rm = TRUE)

# Convert to data frame for plotting
ratio_df <- data.frame(
  Ratio = factor(names(ratio_means), levels = c("Core_Ratio", "Stroma_Ratio", "Margin_Ratio")),
  Mean_Value = ratio_means
)

ratio_means_TIGIT <- ratio_df
# Define custom ggplot2 colors
ggplot_colors <- c("#F8766D", "#7CAE00", "#00BFC4", "#C77CFF")

# Create bar plot using custom colors
ggplot(ratio_df, aes(x = Ratio, y = Mean_Value, fill = Ratio)) +
  geom_bar(stat = "identity") +
  labs(title = "Barplot of AE13+/TIGIT+ Ratios", y = "Ratio", x = "") +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  scale_fill_manual(values = ggplot_colors)




ratio_means_PDL1
ratio_means_TIGIT


################################################################################

library(ggplot2)
library(dplyr)
library(tidyr)

# ---- Prepare TIGIT Data (panel_two_raw) ----
panel_two_raw <- panel_two_raw %>%
  mutate(
    Core = `Core_AE13+/TIGIT+` / `Core_AE13+`,
    Stroma = `Stroma_AE13+/TIGIT+` / `Stroma_AE13+`,
    Margin = `Margin_AE13+/TIGIT+` / `Margin_AE13+`
  )

tigit_long <- panel_two_raw %>%
  dplyr::select(Core, Stroma, Margin) %>%
  pivot_longer(cols = everything(), names_to = "Group", values_to = "Value") %>%
  mutate(Type = "TIGIT")

# ---- Prepare PDL1 Data (merged_data) ----
merged_data <- merged_data %>%
  mutate(
    Core = `Core-AE1_3+/PDL1+` / `Core-AE1_3+`,
    Stroma = `Stroma-AE1_3+/PDL1+` / `Stroma-AE1_3+`,
    Margin = `Margin-AE1_3+/PDL1+` / `Margin-AE1_3+`
  )

pdl1_long <- merged_data %>%
  dplyr::select(Core, Stroma, Margin) %>%
  pivot_longer(cols = everything(), names_to = "Group", values_to = "Value") %>%
  mutate(Type = "PDL1")

# ---- Combine Data ----
ratio_long <- bind_rows(tigit_long, pdl1_long)

# ---- Compute Means for Bar Plot ----
ratio_means <- ratio_long %>%
  group_by(Group, Type) %>%
  summarise(Mean_Value = mean(Value, na.rm = TRUE), .groups = "drop") %>%
  mutate(Label = sprintf("mean = %.2f", Mean_Value))  # Format mean text

# Define colors: PDL1 → "#F8766D", TIGIT → "#D55E00"
ggplot_colors <- c("PDL1" = "#138d75", "TIGIT" = "#D55E00")








png("/mnt/8TB/Projects/PRECEDENCE/Anastasiia/plots/cancer_cells1.png", width = 6, height = 4, units = 'in', res = 300)
# ---- Create Bar Plot with Mean Labels ----

ggplot(ratio_long, aes(x = Group, y = Value, fill = Type)) +
  geom_bar(data = ratio_means, aes(x = Group, y = Mean_Value, fill = Type), 
           stat = "identity", alpha = 0.7, position = position_dodge(width = 0.9)) +
  geom_jitter(aes(color = Type), position = position_dodge(width = 0.9), alpha = 0.5, size = 1.5) +
  geom_text(data = ratio_means, aes(x = Group, y = Mean_Value + 0.01, label = Label, fill = Type),
            position = position_dodge(width = 0.9), vjust = 0, size = 3, color = "black", angle = 30) +
  geom_vline(xintercept = c(1.5, 2.5), linetype = "dashed", color = "gray50") +  # Vertical dividers
  scale_fill_manual(values = ggplot_colors, name = "Expression Type", labels = c("PDL1", "TIGIT")) +
  scale_color_manual(values = ggplot_colors, guide = "none") +
  labs(title = "PDL1 and TIGIT Expression Ratios", y = "Ratio", x = "") + 
  theme_minimal() +
  theme(
    plot.title = element_text(size = 16, face = "bold", hjust = 0),
    axis.text.x = element_text(size = 12, face = "bold"),
    axis.title.x = element_blank(),
    legend.position = "top",
    legend.title = element_blank(),
    legend.text = element_text(size = 12, face = "bold")
  )


dev.off()


##############################################################################
#plot


library(ggplot2)
library(dplyr)
library(tidyr)
library(ggbreak)  # Import ggbreak
png("/mnt/8TB/Projects/PRECEDENCE/Anastasiia/plots/cancer_cells1.png", width = 4, height = 7, units = 'in', res = 300)

# ---- Create Bar Plot with Broken Y-Axis ----
ggplot(ratio_long, aes(x = Group, y = Value, fill = Type)) +
  geom_bar(data = ratio_means, aes(x = Group, y = Mean_Value, fill = Type), 
           stat = "identity", alpha = 0.7, position = position_dodge(width = 0.9)) +  # Mean bars
  geom_jitter(aes(color = Type), position = position_dodge(width = 0.9), alpha = 0.5, size = 1.5) +  # Individual points
  geom_text(data = ratio_means, aes(x = Group, y = Mean_Value + 0.01, label = Label, fill = Type), 
            position = position_dodge(width = 0.9), vjust = 0, size = 1.5, color = "black") +  # Mean labels
  scale_fill_manual(values = ggplot_colors, name = "Expression Type", labels = c("PDL1", "TIGIT")) +  # Legend
  scale_color_manual(values = ggplot_colors, guide = "none") +  # Ensures dots match fill colors, no extra legend
  labs(title = "PDL1 and TIGIT/Cancer Cells", y = "Ratio", x = "") +
  theme_minimal() +
  theme(axis.text.x = element_text(size = 12, face = "bold"),
        axis.title.x = element_blank(),
        legend.position = "top",
        legend.title = element_blank(),
        legend.text = element_text(size = 12, face = "bold")) 

dev.off()



