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

#Fig6A
png("/mnt/8TB/Projects/PRECEDENCE/Anastasiia/code/TIGIT_paper/Fig6A_new.png", width = 10, height = 6.5, units = 'in', res = 600)
pheatmap(
  normalized_counts_log_filtered, 
  scale = "row",  # Standardize row-wise
  clustering_distance_rows = "euclidean", 
  clustering_distance_cols = "euclidean",
  clustering_method = "complete",
  show_colnames = FALSE,
  show_rownames = FALSE,
  treeheight_row = 0, legend=FALSE, annotation_names_col = FALSE,
  color = colorRampPalette(c("blue", "white", "red"))(100),
  main = "1329 Differentially expressed genes, normalized expression",
  
  # Apply the ordered annotation
  annotation_col = annotation_col[sorted_patients, , drop = FALSE],
  annotation_colors = annotation_colors,
  
  # Disable column clustering (optional, keeps order fixed)
  cluster_cols = FALSE)
dev.off()
###############################################################################
#Fig.6C


##fgsea
library(msigdbr)
library(fgsea)

tigit <- as.data.frame(res)

named_vector <- tigit$stat
names(named_vector) <- row.names(tigit)
named_vector <- na.omit(named_vector)

#pathways
m_C2_REACTOME <- msigdbr(species = "Homo sapiens", collection = "C2", subcollection = "REACTOME") 
m_C2_REACTOME_list <- split(x = m_C2_REACTOME$gene_symbol, f = m_C2_REACTOME$gs_name)

#fgsea
m_C2_REACTOME <- fgsea(pathways = m_C2_REACTOME_list, stats = named_vector, minSize  = 10)
fgsea_result <- m_C2_REACTOME[order(m_C2_REACTOME$padj), ][1:100, ]

fgsea_result_NegNes <- fgsea_result[fgsea_result$NES < 0, ]
top_neg <- fgsea_result_NegNes[order(fgsea_result_NegNes$padj), ][1:20, ]

fgsea_result_PosNes <- fgsea_result[fgsea_result$NES > 0, ]
top_pos <- fgsea_result_PosNes[order(fgsea_result_PosNes$padj), ][1:20, ]

fgsea_result <- rbind(top_neg,top_pos )
fgsea_result <- fgsea_result[order(fgsea_result$padj), ][1:15, ]
#View(fgsea_result)


library(ggplot2)
library(ggbreak)

# Prep values
fgsea_result$log10padj <- -log10(fgsea_result$padj)
fgsea_result$regulation <- ifelse(fgsea_result$NES > 0, "Positively enriched", "Negatively enriched")

# Order pathways by NES for plotting
fgsea_result$pathway <- factor(fgsea_result$pathway,
                               levels = fgsea_result$pathway[order(fgsea_result$NES)])

png("/mnt/8TB/Projects/PRECEDENCE/Anastasiia/plots/Fig6C.png", width = 13.5, height = 5, units = 'in', res = 600)

ggplot(fgsea_result, aes(x = NES, y = pathway)) +
  geom_point(aes(size = log10padj, color = regulation)) +
  scale_x_continuous(limits = c(min(fgsea_result$NES) - 0.2, max(fgsea_result$NES) + 0.2)) +
  scale_x_break(c(-1.8, 2)) +
  scale_color_manual(values = c("Positively enriched" = "red", "Negatively enriched" = "blue")) +
  scale_size(range = c(2, 6), breaks = c(2, 4, 6)) +  
  labs(x = "Normalized Enrichment Score (NES)",
       y = NULL,
       size = expression(-log[10]("adjusted p-value")),
       color = "Regulation") +
  theme_minimal() +
  theme(
    legend.position = "top",
    axis.text.y = element_text(size = 9),
    axis.text.x = element_text(size = 10),
    plot.title = element_text(face = "bold", size = 16)
  ) +
  ggtitle("")

dev.off()



#################################################################################
###Fig.6B
## decoupler
library(decoupleR)
library(dplyr)
library(tibble)
library(tidyr)
library(ggplot2)
library(pheatmap)
library(ggrepel)



net <- decoupleR::get_collectri(organism = 'human', split_complexes = FALSE)





res_df <- as.data.frame(res)
res_df <- na.omit(res_df)
res_df <- res_df[res_df$pvalue < 0.01, ]



# Run ulm

contrast_acts <- decoupleR::run_ulm(mat = res_df[, 'stat', drop = FALSE], 
                                    net = net, 
                                    .source = 'source', 
                                    .target = 'target',
                                    .mor='mor', 
                                    minsize = 5)



# Filter top TFs in both signs
f_contrast_acts <- contrast_acts %>%
  dplyr::mutate(rnk = NA)

msk <- f_contrast_acts$score > 0

f_contrast_acts[msk, 'rnk'] <- rank(-f_contrast_acts[msk, 'score'])
f_contrast_acts[!msk, 'rnk'] <- rank(-abs(f_contrast_acts[!msk, 'score']))
n_tfs <- 20
tfs <- f_contrast_acts %>%
  dplyr::arrange(rnk) %>%
  head(n_tfs) %>%
  dplyr::pull(source)

f_contrast_acts <- f_contrast_acts %>%
  filter(source %in% tfs)

colors <- rev(RColorBrewer::brewer.pal(n = 11, name = "RdBu")[c(2, 10)])

p <- ggplot2::ggplot(data = f_contrast_acts, 
                     mapping = ggplot2::aes(x = stats::reorder(source, score), 
                                            y = score)) + 
  ggplot2::geom_bar(mapping = ggplot2::aes(fill = score),
                    color = "black",
                    stat = "identity") +
  ggplot2::scale_fill_gradient2(low = colors[1], 
                                mid = "whitesmoke", 
                                high = colors[2], 
                                midpoint = 0) + 
  ggplot2::theme_minimal() +
  ggplot2::theme(axis.title = element_text(face = "bold", size = 12),
                 axis.text.x = ggplot2::element_text(angle = 45, 
                                                     hjust = 1, 
                                                     size = 10, 
                                                     face = "bold"),
                 axis.text.y = ggplot2::element_text(size = 10, 
                                                     face = "bold"),
                 panel.grid.major = element_blank(), 
                 panel.grid.minor = element_blank()) +
  ggplot2::xlab("TFs")

#png("/mnt/8TB/Projects/PRECEDENCE/Anastasiia/plots/Fig6B.png", width = 7, height = 7, units = 'in', res = 300)

p

#dev.off()


