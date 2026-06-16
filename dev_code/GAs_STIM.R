library(grid)
library(readxl)
STIM_GSVA <- read_excel("/mnt/8TB/Projects/PRECEDENCE/Anastasiia/result_files/STIM_GSVA.xlsx")

table(STIM_GSVA$STIM_Class)
# Frequencies for all classes
prop.table(table(STIM_GSVA$STIM_Class))


STIM_GSVA$InflammationStatus <- ifelse(
  STIM_GSVA$STIM_Class %in% c("Immune_Classical", "Inflammatory_Stroma"),
  "inflamed",
  "non-inflamed"
)

# Count and frequency
table(STIM_GSVA$InflammationStatus)


maf_final <- readRDS("/mnt/8TB/Projects/PRECEDENCE/Anastasiia/result_files/maf_final.rds")



library(dplyr)
library(tidyr)
library(purrr)

# 1. Merge STIM class info into MAF
maf_with_stim <- maf_final %>%
  dplyr::rename(PatientID = Tumor_Sample_Barcode) %>%
  semi_join(STIM_GSVA, by = "PatientID") %>%
  left_join(STIM_GSVA[, c("PatientID", "STIM_Class")], by = "PatientID")

# 2. Create binary mutation matrix: 1 = mutated, 0 = not mutated
mut_matrix <- maf_with_stim %>%
  mutate(mutated = 1) %>%
  distinct(PatientID, Hugo_Symbol, mutated) %>%
  pivot_wider(names_from = Hugo_Symbol, values_from = mutated, values_fill = 0)

# Add STIM class back
mut_matrix <- left_join(mut_matrix, STIM_GSVA[, c("PatientID", "STIM_Class")], by = "PatientID")

# 3. List of genes to analyze
genes <- setdiff(colnames(mut_matrix), c("PatientID", "STIM_Class"))

# 4. Run Fisher test for each gene and each class
run_fisher_by_class <- function(gene, df) {
  map_dfr(unique(df$STIM_Class), function(cls) {
    df$in_class <- df$STIM_Class == cls
    mutated <- df[[gene]]
    
    # Count mutations
    mut_class  <- sum(mutated[df$in_class] == 1, na.rm = TRUE)
    mut_other  <- sum(mutated[!df$in_class] == 1, na.rm = TRUE)
    n_class    <- sum(df$in_class)
    n_other    <- sum(!df$in_class)
    
    # Contingency table
    contingency <- matrix(c(
      mut_class, n_class - mut_class,
      mut_other, n_other - mut_other
    ), nrow = 2, byrow = TRUE)
    
    if (all(contingency >= 0) && all(dim(contingency) == c(2, 2))) {
      test <- fisher.test(contingency)
      tibble(
        gene = gene,
        STIM_Class = cls,
        p_value = test$p.value,
        OR = unname(test$estimate),
        mut_class = mut_class,
        n_class = n_class,
        mut_other = mut_other,
        n_other = n_other
      )
    } else {
      tibble(
        gene = gene,
        STIM_Class = cls,
        p_value = NA,
        OR = NA,
        mut_class = mut_class,
        n_class = n_class,
        mut_other = mut_other,
        n_other = n_other
      )
    }
  })
}

# 5. Run Fisher's test across all genes
fisher_results_all <- map_dfr(genes, ~run_fisher_by_class(.x, mut_matrix))

# 6. Multiple testing correction
fisher_results_all <- fisher_results_all %>%
dplyr::  mutate(adj_p = p.adjust(p_value, method = "BH")) %>%
  dplyr:: arrange(adj_p)

# 7. Highlight genes of interest
# Force-include: IDH1 for Hepatic_Stem_like, KRAS for Inflammatory_Stroma, BRAF for all
significant_results <- fisher_results_all %>%
  filter(
    p_value < 0.05 |
      (gene == "IDH1" & STIM_Class == "Hepatic_Stem_like") |
      (gene == "KRAS" & STIM_Class == "Inflammatory_Stroma") )

# 8. View or save results
View(significant_results)


###frequent mutations

# Show rows where mut_class > 6
significant_results_class_gt6 <- significant_results %>%
  filter(mut_class > 6)


# Show rows where mut_other > 6
significant_results_other_gt6 <- significant_results %>%
  filter(mut_other > 6)



significant_results_combined_unique <- bind_rows(
  significant_results_class_gt6,
  significant_results_other_gt6
) %>%
  distinct()




significant_results_combined_unique$adj_p <- NULL



significant_results_combined_unique <- significant_results_combined_unique %>%
  dplyr::mutate(
    perc_mut_class = round(100 * mut_class / n_class, 1),
    perc_mut_other = round(100 * mut_other / n_other, 1)
  )



significant_results_combined_unique$OR <- NULL
significant_results_combined_unique$mut_class <- NULL
significant_results_combined_unique$n_class <- NULL
significant_results_combined_unique$mut_other <- NULL
significant_results_combined_unique$n_other <- NULL

head(significant_results_combined_unique)



library(ggplot2)
library(tidyr)
library(dplyr)

df <- significant_results_combined_unique %>%
  dplyr::rename(
    `%GAs in Class` = perc_mut_class,
    `%GAs in Others` = perc_mut_other
  )

# Convert wide → long for plotting
df_long <- df %>%
  pivot_longer(cols = c(`%GAs in Class`, `%GAs in Others`, p_value),
               names_to = "variable", values_to = "value")


png("/mnt/8TB/Projects/PRECEDENCE/Anastasiia/code/TIGIT_paper/plots/STIM_GA.png", width = 20, height = 3, units = 'in',
  res = 300)
ggplot(df_long, aes(x = variable, y = gene, fill = value)) +
  geom_tile(color = "white") +
  geom_text(aes(label = round(value, 3)), size = 4) +
  scale_fill_gradient(
    low = "white",
    high = "steelblue",
    name = "# of GAs"   # legend title
  ) +
  facet_wrap(~STIM_Class, scales = "free_y") +
  theme_minimal() +
  theme(
    axis.text.x = element_text(angle = 0, hjust = 1, face = "bold"),
    axis.text.y = element_text(face = "bold"),
    panel.grid.major = element_blank(),
    legend.position = "right"   # show legend
  ) +
  labs(x = "", y = "")

dev.off()




setEPS()
postscript("/mnt/8TB/Projects/PRECEDENCE/Anastasiia/code/TIGIT_paper/plots/STIM_GA.eps",
           width = 20, height = 3, horizontal = FALSE, onefile = FALSE, paper = "special")
ggplot(df_long, aes(x = variable, y = gene, fill = value)) +
  geom_tile(color = "white") +
  geom_text(aes(label = round(value, 3)), size = 4) +
  scale_fill_gradient(
    low = "white",
    high = "steelblue",
    name = "# of GAs"   # legend title
  ) +
  facet_wrap(~STIM_Class, scales = "free_y") +
  theme_minimal() +
  theme(
    axis.text.x = element_text(angle = 0, hjust = 1, face = "bold"),
    axis.text.y = element_text(face = "bold"),
    panel.grid.major = element_blank(),
    legend.position = "right"   # show legend
  ) +
  labs(x = "", y = "")

dev.off()


library(dplyr)

df_sorted <- significant_results_combined_unique %>%
  mutate(p_value = round(p_value, 3)) %>%              # round to 2 decimals
  arrange(STIM_Class)                                  # sort by STIM_Class

df_sorted <- df_sorted %>%
  dplyr::rename(
    `%GAs in Class` = perc_mut_class,
    `%GAs in Others` = perc_mut_other,
    Gene = gene
  )



table_plot <- tableGrob(df_sorted, rows = NULL)



png("/mnt/8TB/Projects/PRECEDENCE/Anastasiia/code/TIGIT_paper/plots/STIM_GA_ver2.png", width = 8, height = 4, units = 'in',
    res = 300)
# Draw the table
grid.newpage()
grid.draw(table_plot)
dev.off()


setEPS()
postscript("/mnt/8TB/Projects/PRECEDENCE/Anastasiia/code/TIGIT_paper/plots/STIM_GA_ver2.eps",
           width = 8, height = 4, horizontal = FALSE, onefile = FALSE, paper = "special")

# Draw the table
grid.newpage()
grid.draw(table_plot)
dev.off()

