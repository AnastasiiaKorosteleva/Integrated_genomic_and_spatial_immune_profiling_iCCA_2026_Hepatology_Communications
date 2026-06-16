#################################################################################
merged_data <- readRDS("/mnt/8TB/Projects/PRECEDENCE/Anastasiia/processed_data/panel_two_log2.rds")

#we will use core and stroma for deseq2 because stroma has most levels of tigit+
quartiles_core <- quantile(merged_data$`Core-CD3+/TIGIT+/PD1-/LAG3-/CTLA4-/FOXP3-`, 
                           probs = c(0.25, 0.5, 0.75), na.rm = TRUE)


quartiles_stroma <- quantile(merged_data$`Stroma-CD3+/TIGIT+/PD1-/LAG3-/CTLA4-/FOXP3-`, 
                             probs = c(0.25, 0.5, 0.75), na.rm = TRUE)



#we will use core and stroma for deseq2
# Identify patients in the top 25% for Stroma
patients_stroma_75 <- merged_data$PatID[merged_data$`Stroma-CD3+/TIGIT+/PD1-/LAG3-/CTLA4-/FOXP3-` >= quartiles_stroma[3]]



##############################################################################
# 
# library(ggplot2)
# library(dplyr)
# library(ggpubr)      # for stat_compare_means
# library(scales)
# 
# marker_col <- "Stroma-CD3+/TIGIT+/PD1-/LAG3-/CTLA4-/FOXP3-"
# 
# plot_data <- merged_data %>%
#   mutate(
#     TIGIT_group = factor(
#       ifelse(PatID %in% patients_stroma_75, "TIGIT high", "TIGIT low"),
#       levels = c("TIGIT low", "TIGIT high")
#     )
#   ) %>%
#   filter(!is.na(.data[[marker_col]]))
# 
# # Colour palette (colourblind-friendly)
# group_colours <- c("TIGIT low" = "#4393C3", "TIGIT high" = "#D6604D")
# 
# p <- ggplot(plot_data, aes(x = TIGIT_group, y = .data[[marker_col]],
#                            colour = TIGIT_group, fill = TIGIT_group)) +
#   
#   # Individual points
#   geom_jitter(
#     width   = 0.15,
#     size    = 2.2,
#     alpha   = 0.65,
#     shape   = 21,
#     stroke  = 0.4,
#     colour  = "white"
#   ) +
#   
#   # Box for IQR
#   geom_boxplot(
#     width        = 0.35,
#     outlier.shape = NA,
#     alpha        = 0.15,
#     colour       = NA,
#     linewidth    = 0
#   ) +
#   
#   # Median line
#   stat_summary(
#     fun      = median,
#     geom     = "crossbar",
#     width    = 0.35,
#     linewidth = 0.8,
#     colour   = "black",
#     fatten   = 0
#   ) +
#   
#   # Significance bracket (Wilcoxon by default)
#   stat_compare_means(
#     method       = "wilcox.test",
#     label        = "p.signif",          # or "p.format" for exact p-value
#     comparisons  = list(c("TIGIT low", "TIGIT high")),
#     bracket.size = 0.4,
#     tip.length   = 0.02,
#     size         = 4,
#     label.y      = max(plot_data[[marker_col]], na.rm = TRUE) * 1.05
#   ) +
#   
#   scale_fill_manual(values = group_colours) +
#   scale_colour_manual(values = group_colours) +
#   scale_y_continuous(
#     expand = expansion(mult = c(0.05, 0.15)),   # room for bracket
#     labels = label_number(accuracy = 0.1)
#   ) +
#   
#   theme_classic(base_size = 11, base_family = "Arial") +
#   theme(
#     # Axes
#     axis.line        = element_line(linewidth = 0.5, colour = "black"),
#     axis.ticks       = element_line(linewidth = 0.4, colour = "black"),
#     axis.ticks.length = unit(2.5, "mm"),
#     axis.text        = element_text(size = 10, colour = "black"),
#     axis.title.y     = element_text(size = 11, colour = "black", margin = margin(r = 8)),
#     axis.title.x     = element_blank(),
#     
#     # Title
#     plot.title       = element_text(size = 12, face = "bold", hjust = 0.5,
#                                     margin = margin(b = 4)),
#     plot.subtitle    = element_text(size = 9,  colour = "grey40", hjust = 0.5,
#                                     margin = margin(b = 10)),
#     
#     # Legend — hide (x-axis labels are self-explanatory)
#     legend.position  = "none",
#     
#     # Plot margins
#     plot.margin      = margin(12, 16, 8, 12, "pt")
#   ) +
#   
#   labs(
#     x        = NULL,
#     y        = expression("CD3"^"+" * "/TIGIT"^"+" * " cells in stroma (%)"),
#     title    = "Stromal TIGIT expression",
#     subtitle = "TIGIT-high vs. TIGIT-low patients"
#   )
# 
# # Save at journal resolution
# ggsave(
#   filename = "/mnt/8TB/Projects/PRECEDENCE/Anastasiia/code/TIGIT_paper/plots/TIGIT_dotplot.png",
#   plot     = p,
#   width    = 3.5,      # single-column figure width
#   height   = 4.0,
#   units    = "in",
#   dpi      = 600
# )


###DESEQ2
counts <- readRDS("/mnt/8TB/Projects/PRECEDENCE/Anastasiia/input_data/all.patients.raw.gene.counts.Rds")
library(DESeq2)

# Define groups: "High Stroma" (Top 25%) vs "Other"
merged_data$Group <- ifelse(merged_data$PatID %in% patients_stroma_75, "High_Stroma", "Other")

# Ensure metadata for DESeq2
col_data <- data.frame(
  row.names = merged_data$PatID,  # Use Patient ID as row names
  condition = factor(merged_data$Group))

common_patients <- intersect(rownames(col_data), colnames(counts))
common_patients <- sort(common_patients)

# Subset and reorder 
counts <- counts[, common_patients, drop = FALSE]  
col_data <- col_data[common_patients, , drop = FALSE]
all(rownames(col_data) == colnames(counts)) 


# Create DESeq2 object
dds <- DESeqDataSetFromMatrix(
  countData = counts, 
  colData = col_data, 
  design = ~ condition)

# Run DESeq2 analysis
dds <- DESeq(dds)
res <- results(dds, contrast = c("condition", "High_Stroma", "Other"))

# Order results by significance
res_df <- as.data.frame(res)
res_df <- res_df[res_df$padj < 0.01, ]
res_df_ulm <-  as.data.frame(res)


# Filter for significantly upregulated genes
res_df <- res_df[res_df$padj < 0.01 & res_df$log2FoldChange > 0, ]
res_df <- na.omit(res_df)
dim(res_df)
de_genes <- rownames(res_df)

# Get normalized counts
normalized_counts <- counts(dds, normalized = TRUE)

# Log2 transformation
normalized_counts_log <- log2(normalized_counts + 1)

# Filter for DE genes
normalized_counts_log_filtered <- normalized_counts_log[rownames(normalized_counts_log) %in% de_genes, ]


library(pheatmap)

# Ensure rownames of col_data match colnames of normalized_counts_log_filtered
annotation_col <- col_data[colnames(normalized_counts_log_filtered), , drop = FALSE]
# Define colors for the annotation
annotation_colors <- list(
  condition = c("High_Stroma" = "red", "Other" = "blue"))

# Order patients in annotation_col
sorted_patients <- rownames(annotation_col[order(annotation_col$condition, decreasing = TRUE), , drop = FALSE])
normalized_counts_log_filtered <- normalized_counts_log_filtered[, sorted_patients]



#png("/mnt/8TB/Projects/PRECEDENCE/Anastasiia/code/TIGIT_paper/plots/fig6A.png", width = 10, height = 6.5, units = 'in', res = 600)

pheatmap(normalized_counts_log_filtered, 
         scale = "row",  
         clustering_distance_rows = "euclidean", 
         clustering_distance_cols = "euclidean",
         clustering_method = "complete",
         show_colnames = FALSE,
         show_rownames = TRUE,
         treeheight_row = 0, 
         legend=TRUE, 
         name="Normalized expression",
         annotation_names_col = FALSE,
         color = colorRampPalette(c("blue", "white", "red"))(100),
         main = "Top up-regulated genes",
         annotation_col = annotation_col[sorted_patients, , drop = FALSE],
         annotation_colors = annotation_colors,
         cluster_cols = FALSE)
#dev.off()


#save as eps
#postscript("/mnt/8TB/Projects/PRECEDENCE/Anastasiia/code/TIGIT_paper/plots/fig6A.eps", 
#width = 10, height = 6.5, horizontal = FALSE, onefile = FALSE, paper = "special", colormodel = "rgb")

pheatmap(normalized_counts_log_filtered, 
         scale = "row",  
         clustering_distance_rows = "euclidean", 
         clustering_distance_cols = "euclidean",
         clustering_method = "complete",
         show_colnames = FALSE,
         show_rownames = TRUE,
         treeheight_row = 0, 
         legend=TRUE, 
         name="Normalized expression",
         annotation_names_col = FALSE,
         color = colorRampPalette(c("blue", "white", "red"))(100),
         main = "Top up-regulated genes",
         annotation_col = annotation_col[sorted_patients, , drop = FALSE],
         annotation_colors = annotation_colors,
         cluster_cols = FALSE)

#dev.off()
###############################################################################
