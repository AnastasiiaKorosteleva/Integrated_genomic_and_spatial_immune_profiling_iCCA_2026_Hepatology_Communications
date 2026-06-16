################################################################################
#read the data
nearest.nb.df_Tu_core   <- readRDS("/mnt/8TB/Projects/PRECEDENCE/Anastasiia/processed_data/nn_Tu_core.RDS")
nearest.nb.df_Tu_stroma <- readRDS("/mnt/8TB/Projects/PRECEDENCE/Anastasiia/processed_data/nn_Tu_stroma.RDS")
nearest.nb.df_Tu_margin <- readRDS("/mnt/8TB/Projects/PRECEDENCE/Anastasiia/processed_data/nn_Tu_margin.RDS")
nearest.nb.df_Tu_liver  <- readRDS("/mnt/8TB/Projects/PRECEDENCE/Anastasiia/processed_data/nn_Liver.RDS")


################################################################################
#nearest.nb.df_Tu_core
################################################################################


median1 <- nearest.nb.df_Tu_core %>%
  filter(From == "CD3+/TIGIT-/PD1-/LAG3-/CTLA4-/FOXP3-", 
         To == "AE13+", 
         Tissue_Category == "Total area") %>%
  pull(Median)

median2 <- nearest.nb.df_Tu_core %>%
  filter(From == "CD3+/TIGIT+/PD1-/LAG3-/CTLA4-/FOXP3-", 
         To == "AE13+", 
         Tissue_Category == "Total area") %>%
  pull(Median)

median3 <- nearest.nb.df_Tu_core %>%
  filter(From == "CD3+/TIGIT-/PD1+/LAG3-/CTLA4-/FOXP3-", 
         To == "AE13+", 
         Tissue_Category == "Total area") %>%
  pull(Median)

median4 <- nearest.nb.df_Tu_core %>%
  filter(From == "CD3+/TIGIT-/PD1-/LAG3+/CTLA4-/FOXP3-", 
         To == "AE13+", 
         Tissue_Category == "Total area") %>%
  pull(Median)

median5 <- nearest.nb.df_Tu_core %>%
  filter(From == "CD3+/TIGIT-/PD1-/LAG3-/CTLA4+/FOXP3-", 
         To == "AE13+", 
         Tissue_Category == "Total area") %>%
  pull(Median)

median6 <- nearest.nb.df_Tu_core %>%
  filter(From == "CD3+/TIGIT+/PD1-/LAG3+", 
         To == "AE13+", 
         Tissue_Category == "Total area") %>%
  pull(Median)

median7 <- nearest.nb.df_Tu_core %>%
  filter(From == "CD3+/TIGIT+/PD1+/LAG3-", 
         To == "AE13+", 
         Tissue_Category == "Total area") %>%
  pull(Median)

median8 <- nearest.nb.df_Tu_core %>%
  filter(From == "CD3+/TIGIT-/PD1+/LAG3+", 
         To == "AE13+", 
         Tissue_Category == "Total area") %>%
  pull(Median)


p_values <- c(
  wilcox.test(median1, median2, paired = TRUE)$p.value,
  wilcox.test(median1, median3, paired = TRUE)$p.value,
  wilcox.test(median1, median4, paired = TRUE)$p.value,
  wilcox.test(median1, median5, paired = TRUE)$p.value,
  wilcox.test(median1, median6, paired = TRUE)$p.value,
  wilcox.test(median1, median7, paired = TRUE)$p.value,
  wilcox.test(median1, median8, paired = TRUE)$p.value
)


p_values_adjusted <- p.adjust(p_values, method = "BH")
from_names <- c(
  
  "CD3+/TIGIT+/PD1-/LAG3-/CTLA4-/FOXP3-",  # median2
  "CD3+/TIGIT-/PD1+/LAG3-/CTLA4-/FOXP3-",  # median3
  "CD3+/TIGIT-/PD1-/LAG3+/CTLA4-/FOXP3-",  # median4
  "CD3+/TIGIT-/PD1-/LAG3-/CTLA4+/FOXP3-",  # median5
  "CD3+/TIGIT+/PD1-/LAG3+",                # median6
  "CD3+/TIGIT+/PD1+/LAG3-",                # median7
  "CD3+/TIGIT-/PD1+/LAG3+"                 # median8
)

p_values_adjusted <- p.adjust(p_values, method = "BH")
dfcore <- data.frame(from_names,p_values_adjusted)



significant_from_names <- dfcore %>%
  filter(p_values_adjusted < 0.05) %>%
  pull(from_names)

median_map <- list(
  "CD3+/TIGIT+/PD1-/LAG3-/CTLA4-/FOXP3-" = median2,
  "CD3+/TIGIT-/PD1+/LAG3-/CTLA4-/FOXP3-" = median3,
  "CD3+/TIGIT-/PD1-/LAG3+/CTLA4-/FOXP3-" = median4,
  "CD3+/TIGIT-/PD1-/LAG3-/CTLA4+/FOXP3-" = median5,
  "CD3+/TIGIT+/PD1-/LAG3+" = median6,
  "CD3+/TIGIT+/PD1+/LAG3-" = median7,
  "CD3+/TIGIT-/PD1+/LAG3+" = median8
)





median_data <- data.frame(
  Value = c(median1, unlist(lapply(significant_from_names, function(name) median_map[[name]]))),
  Group = c(rep("CD3+/TIGIT-/PD1-/LAG3-/CTLA4-/FOXP3-", length(median1)),
            rep(significant_from_names, times = sapply(significant_from_names, function(name) length(median_map[[name]]))))
)



short_labels <- list(
  "CD3+/TIGIT-/PD1-/LAG3-/CTLA4-/FOXP3-" = "CD3+/IC-",
  "CD3+/TIGIT+/PD1-/LAG3-/CTLA4-/FOXP3-" = "CD3+/TIGIT+",
  "CD3+/TIGIT-/PD1+/LAG3-/CTLA4-/FOXP3-" = "CD3+/PD1+",
  "CD3+/TIGIT-/PD1-/LAG3+/CTLA4-/FOXP3-" = "CD3+/LAG3+",
  "CD3+/TIGIT-/PD1-/LAG3-/CTLA4+/FOXP3-" = "CD3+/CTLA4+",
  "CD3+/TIGIT+/PD1-/LAG3+" = "CD3+/TIGIT+/LAG3+",
  "CD3+/TIGIT+/PD1+/LAG3-" = "CD3+/PD1+/TIGIT+",
  "CD3+/TIGIT-/PD1+/LAG3+" = "CD3+/PD1+/LAG3+"
)

median_data$Group <- sapply(median_data$Group, function(name) short_labels[[name]])


color_mapping <- setNames(
  c("darkgrey", rep("lightblue", length(significant_from_names))),
  c("CD3+/ICI-", sapply(significant_from_names, function(name) short_labels[[name]]))
)




significant_results <- dfcore %>%
  filter(p_values_adjusted < 0.05)



significant_results$from_names <- sapply(significant_results$from_names, function(name) short_labels[[name]])


significant_pairs <- lapply(significant_results$from_names, function(name) {
  c("CD3+/IC-", name)
})


median_data_core <- median_data

#png()
y_positions <- c(80, 75, 85) 

#png("/mnt/8TB/Projects/PRECEDENCE/Anastasiia/plots/Core.png",  width = 6, height = 10, res = 300, units = 'in')


ggplot(median_data, aes(x = Group, y = Value, fill = Group)) +
  geom_boxplot() +
  scale_fill_manual(values = color_mapping) +
  theme_minimal() +
  labs(title = "Core",
       x = "Group",
       y = "Median Value") +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1, size = 14),  # Larger x-axis text
    axis.text.y = element_text(size = 14),  # Larger y-axis text
    axis.title.x = element_text(size = 16),  # Larger x-axis label
    axis.title.y = element_text(size = 16),  # Larger y-axis label
    plot.title = element_text(size = 18),  # Larger title
    legend.position = "none"
  ) +
  geom_signif(
    comparisons = significant_pairs,
    annotations = sprintf("p_adj = %.3g", significant_results$p_values_adjusted),
    y_position = y_positions,  
    tip_length = 0.01,
    textsize = 5  # Text size for significance annotations
  )


#dev.off()

################################################################################
################################################################################
#nearest.nb.df_Tu_stroma

median1 <- nearest.nb.df_Tu_stroma %>%
  filter(From == "CD3+/TIGIT-/PD1-/LAG3-/CTLA4-/FOXP3-", 
         To == "AE13+", 
         Tissue_Category == "Total area") %>%
  pull(Median)

median2 <- nearest.nb.df_Tu_stroma %>%
  filter(From == "CD3+/TIGIT+/PD1-/LAG3-/CTLA4-/FOXP3-", 
         To == "AE13+", 
         Tissue_Category == "Total area") %>%
  pull(Median)

median3 <- nearest.nb.df_Tu_stroma %>%
  filter(From == "CD3+/TIGIT-/PD1+/LAG3-/CTLA4-/FOXP3-", 
         To == "AE13+", 
         Tissue_Category == "Total area") %>%
  pull(Median)

median4 <- nearest.nb.df_Tu_stroma %>%
  filter(From == "CD3+/TIGIT-/PD1-/LAG3+/CTLA4-/FOXP3-", 
         To == "AE13+", 
         Tissue_Category == "Total area") %>%
  pull(Median)

median5 <- nearest.nb.df_Tu_stroma %>%
  filter(From == "CD3+/TIGIT-/PD1-/LAG3-/CTLA4+/FOXP3-", 
         To == "AE13+", 
         Tissue_Category == "Total area") %>%
  pull(Median)

median6 <- nearest.nb.df_Tu_stroma %>%
  filter(From == "CD3+/TIGIT+/PD1-/LAG3+", 
         To == "AE13+", 
         Tissue_Category == "Total area") %>%
  pull(Median)

median7 <- nearest.nb.df_Tu_stroma %>%
  filter(From == "CD3+/TIGIT+/PD1+/LAG3-", 
         To == "AE13+", 
         Tissue_Category == "Total area") %>%
  pull(Median)

median8 <- nearest.nb.df_Tu_stroma %>%
  filter(From == "CD3+/TIGIT-/PD1+/LAG3+", 
         To == "AE13+", 
         Tissue_Category == "Total area") %>%
  pull(Median)


p_values <- c(
  wilcox.test(median1, median2, paired = TRUE)$p.value,
  wilcox.test(median1, median3, paired = TRUE)$p.value,
  wilcox.test(median1, median4, paired = TRUE)$p.value,
  wilcox.test(median1, median5, paired = TRUE)$p.value,
  wilcox.test(median1, median6, paired = TRUE)$p.value,
  wilcox.test(median1, median7, paired = TRUE)$p.value,
  wilcox.test(median1, median8, paired = TRUE)$p.value
)


p_values_adjusted <- p.adjust(p_values, method = "BH")
from_names <- c(
  "CD3+/TIGIT+/PD1-/LAG3-/CTLA4-/FOXP3-",  # median2
  "CD3+/TIGIT-/PD1+/LAG3-/CTLA4-/FOXP3-",  # median3
  "CD3+/TIGIT-/PD1-/LAG3+/CTLA4-/FOXP3-",  # median4
  "CD3+/TIGIT-/PD1-/LAG3-/CTLA4+/FOXP3-",  # median5
  "CD3+/TIGIT+/PD1-/LAG3+",                # median6
  "CD3+/TIGIT+/PD1+/LAG3-",                # median7
  "CD3+/TIGIT-/PD1+/LAG3+"                 # median8
)

p_values_adjusted <- p.adjust(p_values, method = "BH")
dfstroma <- data.frame(from_names,p_values_adjusted)





significant_from_names <- dfstroma %>%
  filter(p_values_adjusted < 0.05) %>%
  pull(from_names)

median_map <- list(
  "CD3+/TIGIT+/PD1-/LAG3-/CTLA4-/FOXP3-" = median2,
  "CD3+/TIGIT-/PD1+/LAG3-/CTLA4-/FOXP3-" = median3,
  "CD3+/TIGIT-/PD1-/LAG3+/CTLA4-/FOXP3-" = median4,
  "CD3+/TIGIT-/PD1-/LAG3-/CTLA4+/FOXP3-" = median5,
  "CD3+/TIGIT+/PD1-/LAG3+" = median6,
  "CD3+/TIGIT+/PD1+/LAG3-" = median7,
  "CD3+/TIGIT-/PD1+/LAG3+" = median8
)





median_data <- data.frame(
  Value = c(median1, unlist(lapply(significant_from_names, function(name) median_map[[name]]))),
  Group = c(rep("CD3+/TIGIT-/PD1-/LAG3-/CTLA4-/FOXP3-", length(median1)),
            rep(significant_from_names, times = sapply(significant_from_names, function(name) length(median_map[[name]]))))
)



short_labels <- list(
  "CD3+/TIGIT-/PD1-/LAG3-/CTLA4-/FOXP3-" = "CD3+/ICI-",
  "CD3+/TIGIT+/PD1-/LAG3-/CTLA4-/FOXP3-" = "CD3+/TIGIT+",
  "CD3+/TIGIT-/PD1+/LAG3-/CTLA4-/FOXP3-" = "CD3+/PD1+",
  "CD3+/TIGIT-/PD1-/LAG3+/CTLA4-/FOXP3-" = "CD3+/LAG3+",
  "CD3+/TIGIT-/PD1-/LAG3-/CTLA4+/FOXP3-" = "CD3+/CTLA4+",
  "CD3+/TIGIT+/PD1-/LAG3+" = "CD3+/TIGIT+/LAG3+",
  "CD3+/TIGIT+/PD1+/LAG3-" = "CD3+/PD1+/TIGIT+",
  "CD3+/TIGIT-/PD1+/LAG3+" = "CD3+/PD1+/LAG3+"
)

median_data$Group <- sapply(median_data$Group, function(name) short_labels[[name]])


color_mapping <- setNames(
  c("darkgrey", rep("lightblue", length(significant_from_names))),
  c("CD3+/ICI-", sapply(significant_from_names, function(name) short_labels[[name]]))
)




significant_results <- dfstroma %>%
  filter(p_values_adjusted < 0.05)



significant_results$from_names <- sapply(significant_results$from_names, function(name) short_labels[[name]])


significant_pairs <- lapply(significant_results$from_names, function(name) {
  c("CD3+/ICI-", name)
})



median_data_stroma <- median_data
#png()
y_positions <- c(250,220) 



ggplot(median_data, aes(x = Group, y = Value, fill = Group)) +
  geom_boxplot() +
  scale_fill_manual(values = color_mapping) +
  theme_minimal() +
  labs(title = "Stroma",
       x = "Group",
       y = "Median Value") +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1, size = 14),  # Larger x-axis text
    axis.text.y = element_text(size = 14),  # Larger y-axis text
    axis.title.x = element_text(size = 16),  # Larger x-axis label
    axis.title.y = element_text(size = 16),  # Larger y-axis label
    plot.title = element_text(size = 18),  # Larger title
    legend.position = "none"
  ) +
  geom_signif(
    comparisons = significant_pairs,
    annotations = sprintf("p_adj = %.3g", significant_results$p_values_adjusted),
    y_position = y_positions,  
    tip_length = 0.01,
    textsize = 5  # Text size for significance annotations
  )





################################################################################
################################################################################
#nearest.nb.df_Tu_margin

median1 <- nearest.nb.df_Tu_margin %>%
  filter(From == "CD3+/TIGIT-/PD1-/LAG3-/CTLA4-/FOXP3-", 
         To == "AE13+", 
         Tissue_Category == "Total area") %>%
  pull(Median)

median2 <- nearest.nb.df_Tu_margin %>%
  filter(From == "CD3+/TIGIT+/PD1-/LAG3-/CTLA4-/FOXP3-", 
         To == "AE13+", 
         Tissue_Category == "Total area") %>%
  pull(Median)

median3 <- nearest.nb.df_Tu_margin %>%
  filter(From == "CD3+/TIGIT-/PD1+/LAG3-/CTLA4-/FOXP3-", 
         To == "AE13+", 
         Tissue_Category == "Total area") %>%
  pull(Median)

median4 <- nearest.nb.df_Tu_margin %>%
  filter(From == "CD3+/TIGIT-/PD1-/LAG3+/CTLA4-/FOXP3-", 
         To == "AE13+", 
         Tissue_Category == "Total area") %>%
  pull(Median)

median5 <- nearest.nb.df_Tu_margin %>%
  filter(From == "CD3+/TIGIT-/PD1-/LAG3-/CTLA4+/FOXP3-", 
         To == "AE13+", 
         Tissue_Category == "Total area") %>%
  pull(Median)

median6 <- nearest.nb.df_Tu_margin %>%
  filter(From == "CD3+/TIGIT+/PD1-/LAG3+", 
         To == "AE13+", 
         Tissue_Category == "Total area") %>%
  pull(Median)

median7 <- nearest.nb.df_Tu_margin %>%
  filter(From == "CD3+/TIGIT+/PD1+/LAG3-", 
         To == "AE13+", 
         Tissue_Category == "Total area") %>%
  pull(Median)

median8 <- nearest.nb.df_Tu_margin %>%
  filter(From == "CD3+/TIGIT-/PD1+/LAG3+", 
         To == "AE13+", 
         Tissue_Category == "Total area") %>%
  pull(Median)


p_values <- c(
  wilcox.test(median1, median2, paired = TRUE)$p.value,
  wilcox.test(median1, median3, paired = TRUE)$p.value,
  wilcox.test(median1, median4, paired = TRUE)$p.value,
  wilcox.test(median1, median5, paired = TRUE)$p.value,
  wilcox.test(median1, median6, paired = TRUE)$p.value,
  wilcox.test(median1, median7, paired = TRUE)$p.value,
  wilcox.test(median1, median8, paired = TRUE)$p.value
)


p_values_adjusted <- p.adjust(p_values, method = "BH")
from_names <- c(
  "CD3+/TIGIT+/PD1-/LAG3-/CTLA4-/FOXP3-",  # median2
  "CD3+/TIGIT-/PD1+/LAG3-/CTLA4-/FOXP3-",  # median3
  "CD3+/TIGIT-/PD1-/LAG3+/CTLA4-/FOXP3-",  # median4
  "CD3+/TIGIT-/PD1-/LAG3-/CTLA4+/FOXP3-",  # median5
  "CD3+/TIGIT+/PD1-/LAG3+",                # median6
  "CD3+/TIGIT+/PD1+/LAG3-",                # median7
  "CD3+/TIGIT-/PD1+/LAG3+"                 # median8
)

p_values_adjusted <- p.adjust(p_values, method = "BH")
dfmargin <- data.frame(from_names,p_values_adjusted)




significant_from_names <- dfmargin %>%
  filter(p_values_adjusted < 0.05) %>%
  pull(from_names)

median_map <- list(
  "CD3+/TIGIT+/PD1-/LAG3-/CTLA4-/FOXP3-" = median2,
  "CD3+/TIGIT-/PD1+/LAG3-/CTLA4-/FOXP3-" = median3,
  "CD3+/TIGIT-/PD1-/LAG3+/CTLA4-/FOXP3-" = median4,
  "CD3+/TIGIT-/PD1-/LAG3-/CTLA4+/FOXP3-" = median5,
  "CD3+/TIGIT+/PD1-/LAG3+" = median6,
  "CD3+/TIGIT+/PD1+/LAG3-" = median7,
  "CD3+/TIGIT-/PD1+/LAG3+" = median8
)





median_data <- data.frame(
  Value = c(median1, unlist(lapply(significant_from_names, function(name) median_map[[name]]))),
  Group = c(rep("CD3+/TIGIT-/PD1-/LAG3-/CTLA4-/FOXP3-", length(median1)),
            rep(significant_from_names, times = sapply(significant_from_names, function(name) length(median_map[[name]]))))
)



short_labels <- list(
  "CD3+/TIGIT-/PD1-/LAG3-/CTLA4-/FOXP3-" = "CD3+/ICI-",
  "CD3+/TIGIT+/PD1-/LAG3-/CTLA4-/FOXP3-" = "CD3+/TIGIT+",
  "CD3+/TIGIT-/PD1+/LAG3-/CTLA4-/FOXP3-" = "CD3+/PD1+",
  "CD3+/TIGIT-/PD1-/LAG3+/CTLA4-/FOXP3-" = "CD3+/LAG3+",
  "CD3+/TIGIT-/PD1-/LAG3-/CTLA4+/FOXP3-" = "CD3+/CTLA4+",
  "CD3+/TIGIT+/PD1-/LAG3+" = "CD3+/TIGIT+/LAG3+",
  "CD3+/TIGIT+/PD1+/LAG3-" = "CD3+/PD1+/TIGIT+",
  "CD3+/TIGIT-/PD1+/LAG3+" = "CD3+/PD1+/LAG3+"
)

median_data$Group <- sapply(median_data$Group, function(name) short_labels[[name]])


color_mapping <- setNames(
  c("darkgrey", rep("lightblue", length(significant_from_names))),
  c("CD3+/ICI-", sapply(significant_from_names, function(name) short_labels[[name]]))
)




significant_results <- dfmargin %>%
  filter(p_values_adjusted < 0.05)



significant_results$from_names <- sapply(significant_results$from_names, function(name) short_labels[[name]])


significant_pairs <- lapply(significant_results$from_names, function(name) {
  c("CD3+/ICI-", name)
})
y_positions <- c(165,215,190) 



median_data_margin <- median_data
ggplot(median_data, aes(x = Group, y = Value, fill = Group)) +
  geom_boxplot() +
  scale_fill_manual(values = color_mapping) +
  theme_minimal() +
  labs(title = "Margin",
       x = "Group",
       y = "Median Value") +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1, size = 14),  # Larger x-axis text
    axis.text.y = element_text(size = 14),  # Larger y-axis text
    axis.title.x = element_text(size = 16),  # Larger x-axis label
    axis.title.y = element_text(size = 16),  # Larger y-axis label
    plot.title = element_text(size = 18),  # Larger title
    legend.position = "none"
  ) +
  geom_signif(
    comparisons = significant_pairs,
    annotations = sprintf("p_adj = %.3g", significant_results$p_values_adjusted),
    y_position = y_positions,  
    tip_length = 0.01,
    textsize = 5  # Text size for significance annotations
  )


#################################################################################
#################################################################################
View(median_data_core)
dim(median_data_stroma)
dim(median_data_margin)

library(ggplot2)
library(dplyr)
library(ggsignif)
library(patchwork)

# Load Data
nearest.nb.df_Tu_core   <- readRDS("/mnt/8TB/Projects/PRECEDENCE/Anastasiia/processed_data/nn_Tu_core.RDS")
nearest.nb.df_Tu_stroma <- readRDS("/mnt/8TB/Projects/PRECEDENCE/Anastasiia/processed_data/nn_Tu_stroma.RDS")
nearest.nb.df_Tu_margin <- readRDS("/mnt/8TB/Projects/PRECEDENCE/Anastasiia/processed_data/nn_Tu_margin.RDS")

# Setup
from_base <- "CD3+/TIGIT-/PD1-/LAG3-/CTLA4-/FOXP3-"
to_cell   <- "AE13+"
tissue    <- "Total area"

variants <- c(
  "CD3+/TIGIT+/PD1-/LAG3-/CTLA4-/FOXP3-",
  "CD3+/TIGIT-/PD1+/LAG3-/CTLA4-/FOXP3-",
  "CD3+/TIGIT-/PD1-/LAG3+/CTLA4-/FOXP3-",
  "CD3+/TIGIT-/PD1-/LAG3-/CTLA4+/FOXP3-",
  "CD3+/TIGIT+/PD1-/LAG3+",
  "CD3+/TIGIT+/PD1+/LAG3-",
  "CD3+/TIGIT-/PD1+/LAG3+"
)

short_labels <- list(
  "CD3+/TIGIT-/PD1-/LAG3-/CTLA4-/FOXP3-" = "CD3+/ICI-",
  "CD3+/TIGIT+/PD1-/LAG3-/CTLA4-/FOXP3-" = "CD3+/TIGIT+",
  "CD3+/TIGIT-/PD1+/LAG3-/CTLA4-/FOXP3-" = "CD3+/PD1+",
  "CD3+/TIGIT-/PD1-/LAG3+/CTLA4-/FOXP3-" = "CD3+/LAG3+",
  "CD3+/TIGIT-/PD1-/LAG3-/CTLA4+/FOXP3-" = "CD3+/CTLA4+",
  "CD3+/TIGIT+/PD1-/LAG3+" = "CD3+/TIGIT+/LAG3+",
  "CD3+/TIGIT+/PD1+/LAG3-" = "CD3+/PD1+/TIGIT+",
  "CD3+/TIGIT-/PD1+/LAG3+" = "CD3+/PD1+/LAG3+"
)

# Function to generate boxplot
plot_distance_boxplot <- function(df, region_name, y_label = NULL, x_label = NULL, y_pos = c(80, 100, 120)) {
  median1 <- df %>%
    filter(From == from_base, To == to_cell, Tissue_Category == tissue) %>%
    pull(Median)
  
  medians_list <- list()
  p_values <- c()
  sig_names <- c()
  
  for (variant in variants) {
    variant_median <- df %>%
      filter(From == variant, To == to_cell, Tissue_Category == tissue) %>%
      pull(Median)
    
    if (length(variant_median) > 0) {
      pval <- wilcox.test(median1, variant_median, paired = TRUE)$p.value
      medians_list[[variant]] <- variant_median
      p_values <- c(p_values, pval)
      sig_names <- c(sig_names, variant)
    }
  }
  
  p_adj <- p.adjust(p_values, method = "BH")
  df_stats <- data.frame(from = sig_names, p_adj = p_adj)
  significant <- df_stats %>% filter(p_adj < 0.05)
  
  median_data <- data.frame(
    Value = c(median1, unlist(medians_list[significant$from])),
    Group = c(rep(from_base, length(median1)),
              rep(significant$from, times = sapply(significant$from, function(name) length(medians_list[[name]]))))
  )
  median_data$Group <- sapply(median_data$Group, function(x) short_labels[[x]])
  base_label <- short_labels[[from_base]]
  
  color_mapping <- setNames(
    c("darkgrey", rep("lightblue", nrow(significant))),
    c(base_label, sapply(significant$from, function(x) short_labels[[x]]))
  )
  
  significant$from <- sapply(significant$from, function(x) short_labels[[x]])
  stars <- sapply(significant$p_adj, function(p) {
    if (p < 0.001) "***"
    else if (p < 0.01) "**"
    else if (p < 0.05) "*"
    else "ns"
  })
  
  pairs <- lapply(significant$from, function(x) c(base_label, x))
  
  p <- ggplot(median_data, aes(x = Group, y = Value, fill = Group)) +
    geom_boxplot() +
    scale_fill_manual(values = color_mapping) +
    theme_minimal() +
    labs(
      title = region_name,
      x = x_label,
      y = y_label
    ) +
    theme(
      axis.text.x = element_text(angle = 45, hjust = 1, size = 14),
      axis.text.y = element_text(size = 14),
      axis.title.x = element_blank(),  # always blank
      axis.title.y = element_text(size = 16),
      plot.title = element_text(size = 18, face = "bold"),
      legend.position = "none"
    ) +
    geom_signif(
      comparisons = pairs,
      annotations = stars,
      y_position = y_pos[1:length(pairs)],
      tip_length = 0.01,
      textsize = 5
    )
  
  return(p)
}

# Generate plots
plot_core <- plot_distance_boxplot(
  nearest.nb.df_Tu_core,
  region_name = "Core",
  y_label = "Median distance to nearest tumor cell, µm",
  y_pos = c(80, 90, 100)
)

plot_stroma <- plot_distance_boxplot(
  nearest.nb.df_Tu_stroma,
  region_name = "Stroma",
  y_label = NULL,
  y_pos = c(300, 280)
)

plot_margin <- plot_distance_boxplot(
  nearest.nb.df_Tu_margin,
  region_name = "Margin",
  y_label = NULL,
  y_pos = c(240, 220, 200)
)

# Combine into one row
combined <- plot_core | plot_stroma | plot_margin

# Save
ggsave("/mnt/8TB/Projects/PRECEDENCE/Anastasiia/code/TIGIT_paper/code/Fig4B.png",
       plot = combined, width = 11, height = 9, dpi = 300)

