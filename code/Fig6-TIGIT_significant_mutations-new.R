library(dplyr)
library(tidyr)

# Load data
maf_final <- readRDS("/mnt/8TB/Projects/PRECEDENCE/Anastasiia/result_files/maf_final.rds")
merged_data <- readRDS("/mnt/8TB/Projects/PRECEDENCE/Anastasiia/processed_data/panel_two_log2.rds")

# 1. Identify top 25% TIGIT+ patients in the Stroma
quartiles_stroma <- quantile(
  merged_data$`Stroma-CD3+/TIGIT+/PD1-/LAG3-/CTLA4-/FOXP3-`,
  probs = c(0.25, 0.5, 0.75),
  na.rm = TRUE
)

patients_stroma_75 <- merged_data$PatID[
  merged_data$`Stroma-CD3+/TIGIT+/PD1-/LAG3-/CTLA4-/FOXP3-` >= quartiles_stroma[3]
]
patients_stroma_75 <- na.omit(patients_stroma_75)

# 2. Annotate MAF with TIGIT_high vs other
maf_annotated <- maf_final %>%
  mutate(group = ifelse(Tumor_Sample_Barcode %in% patients_stroma_75, "TIGIT_high", "other"))
maf_annotated$group
# 3. Count number of unique patients per group
total_patients <- maf_annotated %>%
  dplyr::select(Tumor_Sample_Barcode, group) %>%
  distinct() %>%
  dplyr::count(group) %>%
  pivot_wider(names_from = group, values_from = n, values_fill = 0)

# 4. Count mutation occurrences by group
mutation_counts <- maf_annotated %>%
  dplyr::group_by(Hugo_Symbol, group) %>%
  dplyr::summarise(count = dplyr::n(), .groups = "drop") %>%
  tidyr::pivot_wider(
    names_from = group,
    values_from = count,
    values_fill = 0
  )


# 5. Normalize counts by total patients in group (for plotting if needed)
mutation_counts <- mutation_counts %>%
  mutate(
    TIGIT_high_freq = TIGIT_high / total_patients$TIGIT_high,
    other_freq = other / total_patients$other
  )
# 6. Fisher’s exact test
fisher_results <- apply(mutation_counts[, c("TIGIT_high", "other")], 1, function(x) {
  if (sum(x) > 0) {
    fisher.test(matrix(c(
      x[1], total_patients$TIGIT_high - x[1],
      x[2], total_patients$other - x[2]
    ), nrow = 2))$p.value
  } else {
    NA
  }
})

# 7. Add p-values and enrichment direction
mutation_counts <- mutation_counts %>%
  mutate(
    p_value = fisher_results,
    adj_p = p.adjust(p_value, method = "BH"),
    enriched_in = case_when(
      TIGIT_high_freq > other_freq ~ "TIGIT_high",
      TIGIT_high_freq < other_freq ~ "other",
      TRUE ~ "equal"
    )
  )

# 8. Filter and show significant mutations 
significant_mutations <- mutation_counts %>%
  filter(p_value < 0.05)

# 9. Add mutation percentages to the significant table
significant_mutations <- significant_mutations %>%
  mutate(
    perc_TIGIT_high = round(TIGIT_high_freq * 100, 1),
    perc_other = round(other_freq * 100, 1)
  )




significant_mutations$other <- NULL
significant_mutations$TIGIT_high <- NULL
significant_mutations$adj_p <- NULL
significant_mutations$enriched_in <- NULL



significant_mutations$TIGIT_high_freq <- NULL
significant_mutations$other_freq <- NULL



significant_mutations <- significant_mutations %>%
  dplyr::rename(
    `TIGIT_high_%` = perc_TIGIT_high,
    `Others_%` = perc_other
  )

significant_mutations$p_value <- round(significant_mutations$p_value, 3)
# View updated table
View(significant_mutations)

################################################################################

library(gridExtra)
library(grid)
library(ggplot2)
library(dplyr)
library(knitr)
library(kableExtra)

gene_table <- significant_mutations %>%
  dplyr::select(Hugo_Symbol, `TIGIT_high_%`, `Others_%`, p_value) %>%
  arrange(desc(`TIGIT_high_%`))  # Sort by TIGIT_high_%


table_plot <- tableGrob(gene_table, rows = NULL)

# Save as PNG
ggsave(
  filename = "/mnt/8TB/Projects/PRECEDENCE/Anastasiia/code/TIGIT_paper/plots/fig6-significant_mutations_table.png",
  plot = table_plot,
  width = 7, height = 5, dpi = 300, units = "in"
)



# Save as EPS
ggsave(
  filename = "/mnt/8TB/Projects/PRECEDENCE/Anastasiia/code/TIGIT_paper/plots/fig6-significant_mutations_table.eps",
  plot = table_plot,
  width = 7, height = 5, units = "in",
  device = cairo_ps  # Use cairo_ps for better quality EPS
)

################################################################################
library(readxl)
library(dplyr)
library(ggplot2)

STIM_GSVA <- read_excel("result_files/STIM_GSVA.xlsx")


# Merge TIGIT_high labels with STIM classes
stim_tigit_annot <- STIM_GSVA %>%
  mutate(TIGIT_group = ifelse(PatientID %in% patients_stroma_75, "TIGIT_high", "other"))


# Contingency table: rows = STIM class, columns = TIGIT group
contingency_table <- table(stim_tigit_annot$STIM_Class, stim_tigit_annot$TIGIT_group)
print(contingency_table)

# Fisher test (if table is 2x2 or if cell counts are small)
fisher.test(contingency_table)
# Fisher's Exact Test for Count Data
# p-value = 0.2646


chisq.test(contingency_table)
#X-squared = 5.6315, df = 4, p-value = 0.2284



ggplot(stim_tigit_annot, aes(x = STIM_Class, fill = TIGIT_group)) +
  geom_bar(position = "fill") +  # use "dodge" for absolute counts
  ylab("Proportion") +
  ggtitle("Proportion of TIGIT_high across STIM classes") +
  theme_minimal() +
  coord_flip()
