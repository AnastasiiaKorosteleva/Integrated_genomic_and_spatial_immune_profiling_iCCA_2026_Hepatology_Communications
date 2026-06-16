#run Fig_6_A first

################################################################################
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
################################################################################

library(ggplot2)
library(ggbreak)

# Prep values
fgsea_result$log10padj <- -log10(fgsea_result$padj)
fgsea_result$regulation <- ifelse(fgsea_result$NES > 0, "Positively enriched", "Negatively enriched")

fgsea_result$pathway <- str_remove(fgsea_result$pathway, "^REACTOME_")

# Order pathways by NES for plotting
fgsea_result$pathway <- factor(fgsea_result$pathway,
                               levels = fgsea_result$pathway[order(fgsea_result$NES)])



#View(fgsea_result)
library(stringr)



 
png("/mnt/8TB/Projects/PRECEDENCE/Anastasiia/code/TIGIT_paper/plots/Fig6D.png", width = 13.5, height = 5, units = 'in', res = 600)
 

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


 
 
postscript("/mnt/8TB/Projects/PRECEDENCE/Anastasiia/code/TIGIT_paper/plots/Fig6D.eps", width = 13.5, height = 5, horizontal = FALSE, onefile = FALSE, paper = "special", colormodel = "rgb")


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


res_df_ulm <-  as.data.frame(res)
res_df_ulm <- na.omit(res_df_ulm)
res_df_ulm <- res_df_ulm[res_df_ulm$pvalue < 0.01, ]


net <- decoupleR::get_collectri(organism = 'human', split_complexes = FALSE)


res_df_ulm <- na.omit(res_df_ulm)
#View(res_df)
# Run ulm

contrast_acts <- decoupleR::run_ulm(mat = res_df_ulm[, 'stat', drop = FALSE], 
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


png("/mnt/8TB/Projects/PRECEDENCE/Anastasiia/code/TIGIT_paper/plots/Fig6B.png", width = 7, height = 7, units = 'in', res = 600)
p
dev.off()




postscript("/mnt/8TB/Projects/PRECEDENCE/Anastasiia/code/TIGIT_paper/plots/Fig6B.eps", width = 7, height = 7, 
           horizontal = FALSE, onefile = FALSE, paper = "special", colormodel = "rgb")
p
dev.off()

################################################################################

View(f_contrast_acts)

f_contrast_acts$source
f_contrast_acts$score
f_contrast_acts$p_value

sig_tf <- f_contrast_acts[f_contrast_acts$p_value < 0.05, ]


df <- sig_tf



library(ggplot2)

# Prepare data
df$source <- factor(df$source, levels = df$source[order(df$score)])

png("/mnt/8TB/Projects/PRECEDENCE/Anastasiia/code/TIGIT_paper/plots/Fig6B-poster.png", width = 4, height = 10, units = 'in', res = 300)
# Plot heatmap-like table
ggplot(df, aes(x = 1, y = source, fill = score)) +
  geom_tile(color = "white") +
  geom_text(aes(label = source), color = "black", fontface = "bold", size = 7) +  # << size increased
  scale_fill_gradient2(low = "blue", mid = "white", high = "red", midpoint = 0) +
  theme_minimal() +
  theme(
    axis.text.x = element_blank(),
    axis.title = element_blank(),
    axis.ticks = element_blank(),
    panel.grid = element_blank(),
    legend.position = "right"
  ) +
  labs(fill = "Score")
dev.off()



