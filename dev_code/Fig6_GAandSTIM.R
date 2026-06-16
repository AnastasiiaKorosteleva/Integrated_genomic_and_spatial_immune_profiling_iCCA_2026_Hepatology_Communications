#################################################################################
merged_data <- readRDS("/mnt/8TB/Projects/PRECEDENCE/Anastasiia/processed_data/panel_two_log2.rds")
maf_final <- readRDS("/mnt/8TB/Projects/PRECEDENCE/Anastasiia/result_files/maf_final.rds")

#we will use core and stroma for deseq2 because stroma has most levels of tigit+
quartiles_core <- quantile(merged_data$`Core-CD3+/TIGIT+/PD1-/LAG3-/CTLA4-/FOXP3-`, 
                           probs = c(0.25, 0.5, 0.75), na.rm = TRUE)


quartiles_stroma <- quantile(merged_data$`Stroma-CD3+/TIGIT+/PD1-/LAG3-/CTLA4-/FOXP3-`, 
                             probs = c(0.25, 0.5, 0.75), na.rm = TRUE)



#we will use core and stroma for deseq2
# Identify patients in the top 25% for Stroma
patients_stroma_75 <- merged_data$PatID[merged_data$`Stroma-CD3+/TIGIT+/PD1-/LAG3-/CTLA4-/FOXP3-` >= quartiles_stroma[3]]


#GA enrichments


##hceck if TIGIT+ patients has diff in mutations frequencies
#from TIGIT_DESEQ.R
patients_stroma_75




library(dplyr)
library(tidyr)

# Clean and define group
patients_stroma_75 <- unique(na.omit(patients_stroma_75))

maf_final <- maf_final %>%
  mutate(group = ifelse(Tumor_Sample_Barcode %in% patients_stroma_75, "stroma_75", "other"),
         group = as.character(group)) %>%
  drop_na(group)

total_patients <- maf_final %>%
  distinct(Tumor_Sample_Barcode, group) %>%
  group_by(group) %>%
  summarise(n = n(), .groups = "drop") %>%
  pivot_wider(names_from = group, values_from = n, values_fill = 0)

mutation_counts <- maf_final %>%
  distinct(Hugo_Symbol, Tumor_Sample_Barcode, .keep_all = TRUE) %>%
  group_by(Hugo_Symbol, group) %>%
  summarise(n = n(), .groups = "drop") %>%
  pivot_wider(names_from = group, values_from = n, values_fill = 0)


# Normalize (optional, for visualization)
mutation_counts <- mutation_counts %>%
  mutate(
    stroma_75_freq = stroma_75 / total_patients$stroma_75,
    other_freq = other / total_patients$other
  )

# Fisher's exact test
fisher_results <- apply(mutation_counts[, c("stroma_75", "other")], 1, function(x) {
  if (sum(x) > 0) {
    matrix_2x2 <- matrix(
      c(x[1], total_patients$stroma_75 - x[1],
        x[2], total_patients$other - x[2]),
      nrow = 2
    )
    fisher.test(matrix_2x2)$p.value
  } else {
    NA
  }
})

# Add p-values
mutation_counts$p_value <- fisher_results

# Filter significant mutations
significant_mutations <- mutation_counts %>%
  filter(p_value < 0.05)

# View results
View(mutation_counts)
View(significant_mutations)
print(significant_mutations$Hugo_Symbol)

#STIM enrichments
#