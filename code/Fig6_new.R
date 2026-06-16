#################################################################################
merged_data <- readRDS("/mnt/8TB/Projects/PRECEDENCE/Anastasiia/processed_data/panel_two_log2.rds")

#we will use stroma for deseq2 because stroma has most levels of tigit+


quartiles_stroma <- quantile(merged_data$`Stroma-CD3+/TIGIT+/PD1-/LAG3-/CTLA4-/FOXP3-`, 
                             probs = c(0.25, 0.5, 0.75), na.rm = TRUE)



#we will use core and stroma for deseq2
# Identify patients in the top 25% for Stroma
patients_stroma_75 <- merged_data$PatID[merged_data$`Stroma-CD3+/TIGIT+/PD1-/LAG3-/CTLA4-/FOXP3-` >= quartiles_stroma[3]]
length(patients_stroma_75)
length(merged_data$PatID)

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


annotation_col$condition <- dplyr::recode(
  annotation_col$condition,
  "High_Stroma" = "TIGIT-high tumors",
  "Other"       = "Others"
)



annotation_colors$condition <- c(
  "TIGIT-high tumors" = "red",
  "Others"            = "blue"
)


unique(annotation_col)
annotation_colors
png("/mnt/8TB/Projects/PRECEDENCE/Anastasiia/code/TIGIT_paper/plots/fig6A.png", width = 10, height = 6.5, units = 'in', res = 600)

pheatmap(
  normalized_counts_log_filtered, 
  scale = "row",  # Standardize row-wise
  clustering_distance_rows = "euclidean", 
  clustering_distance_cols = "euclidean",
  clustering_method = "complete",
  show_colnames = FALSE,
  show_rownames = TRUE,
  treeheight_row = 0, legend=FALSE, annotation_names_col = FALSE,
  color = colorRampPalette(c("blue", "white", "red"))(100),
  main = "Top up-regulated genes, normalized expression",
  
  # Apply the ordered annotation
  annotation_col = annotation_col[sorted_patients, , drop = FALSE],
  annotation_colors = annotation_colors,
  
  # Disable column clustering (optional, keeps order fixed)
  cluster_cols = FALSE)


dev.off()

#save as eps
# Save as EPS directly
postscript("/mnt/8TB/Projects/PRECEDENCE/Anastasiia/code/TIGIT_paper/plots/fig6A.eps", 
           width = 10, height = 6.5, 
           horizontal = FALSE, onefile = FALSE, 
           paper = "special", colormodel = "rgb")

pheatmap(
  normalized_counts_log_filtered, 
  scale = "row",
  clustering_distance_rows = "euclidean", 
  clustering_distance_cols = "euclidean",
  clustering_method = "complete",
  show_colnames = FALSE,
  show_rownames = TRUE,
  treeheight_row = 0, legend = FALSE, annotation_names_col = FALSE,
  color = colorRampPalette(c("blue", "white", "red"))(100),
  main = "Top up-regulated genes, normalized expression",
  annotation_col = annotation_col[sorted_patients, , drop = FALSE],
  annotation_colors = annotation_colors,
  cluster_cols = FALSE)

dev.off()
###############################################################################
