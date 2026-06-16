maf_final <- readRDS("/mnt/8TB/Projects/PRECEDENCE/Anastasiia/result_files/maf_final.rds")
#1507 mutations successfully annotated
#1,099 mutations without complex rearr
################################################################################
#add STIM
all_classifiers_df <- readRDS("/mnt/8TB/Projects/PRECEDENCE/Anastasiia/input_data/all.classifiers.df")

STIM <- data.frame(all_classifiers_df$PatID, all_classifiers_df$`Serrano iCCA class`)


STIM <- STIM %>%
  dplyr::rename(Tumor_Sample_Barcode = all_classifiers_df.PatID, 
                STIM_Classifier = all_classifiers_df..Serrano.iCCA.class.)

Clinical <- Clinical %>%
  left_join(STIM, by = "Tumor_Sample_Barcode")


################################################################################
################################################################################
#import MAF

laml <- read.maf(maf = maf_final, clinicalData = Clinical,
                 vc_nonSyn = c("Missense_Mutation", "Nonsense_Mutation", "Splice_Site", 
                               "In_Frame_Ins", "Frame_Shift_Del", "Splice_Site", "Missense_Mutation", "In_Frame_Del", "5'Flank", "Frame_Shift_Ins",
                               "truncation","deletion", "duplication", "rearrangement", "amplification", "fusion", "loss", "copy-number-alteration"))



################################################################################

library(dplyr)
library(tidyr)
library(survival)
library(ggplot2)

## =========================
## 1. Prepare mutation table
## =========================

maf_min <- maf_final %>%
  dplyr::select(
    FMI_SAMPLE_ID_clean,
    Hugo_Symbol,
    Variant_Classification
  ) %>%
  dplyr::mutate(mutated = 1)

## =========================
## 2. Patient × gene binary matrix
## =========================

mut_mat <- maf_min %>%
  dplyr::distinct(FMI_SAMPLE_ID_clean, Hugo_Symbol, mutated) %>%
  tidyr::pivot_wider(
    names_from  = Hugo_Symbol,
    values_from = mutated,
    values_fill = list(mutated = 0)
  )



gene_mut_counts <- colSums(mut_mat[ , -1])



# keep genes mutated in >20 patients
genes_keep <- names(gene_mut_counts[gene_mut_counts > 5])

length(genes_keep)
genes_keep

## =========================
## 4. Prepare clinical survival data
## =========================

clin_surv <- Clinical %>%
  dplyr::select(
    FMI_SAMPLE_ID_clean = `FMI Order ID`,
    OS_exact,
    Status
  ) %>%
  dplyr::filter(!is.na(OS_exact), !is.na(Status)) %>%
  dplyr::mutate(Status = as.numeric(Status))

## =========================
## 5. Merge mutation + survival
## =========================

dat <- clin_surv %>%
  inner_join(mut_mat, by = "FMI_SAMPLE_ID_clean")

## =========================
## 6. Cox models per gene
## =========================

cox_results <- lapply(genes_keep, function(gene) {
  
  df <- dat %>%
    dplyr::select(OS_exact, Status, all_of(gene)) %>%
    dplyr::rename(mut = all_of(gene))
  
  if (length(unique(df$mut)) < 2) return(NULL)
  
  fit <- coxph(Surv(OS_exact, Status) ~ mut, data = df)
  s <- summary(fit)
  
  tibble(
    Gene   = gene,
    HR     = s$coef[1, "exp(coef)"],
    CI_low = s$conf.int[1, "lower .95"],
    CI_high= s$conf.int[1, "upper .95"],
    p      = s$coef[1, "Pr(>|z|)"],
    Mut_n  = sum(df$mut == 1),
    WT_n   = sum(df$mut == 0)
  )
})

cox_df <- bind_rows(cox_results)

## =========================
## 7. Multiple testing correction
## =========================

cox_df <- cox_df %>%
  dplyr::mutate(FDR = p.adjust(p, method = "BH"))


cox_df <- cox_df %>%
  dplyr::filter(p < 0.05) %>%
  dplyr::arrange(p)



## =========================
## 8. Prepare for plotting
## =========================

plot_df <- cox_df %>%
  dplyr::arrange(HR) %>%
  dplyr::mutate(
    p_label   = format.pval(p, digits = 2, eps = 1e-3),
    fdr_label = format.pval(FDR, digits = 2, eps = 1e-3)
  )

## =========================
## 9. Hazard ratio plot
## =========================





postscript(
  '/mnt/8TB/Projects/PRECEDENCE/Anastasiia/code/TIGIT_paper/plots/fig_supp_HR_alterations.eps',
  width = 9, height = 8, horizontal = FALSE, onefile = FALSE, paper = "special"
)







ggplot(plot_df, aes(x = HR, y = reorder(Gene, HR))) +
  geom_point(size = 3, color = "#2C7FB8") +
  geom_errorbarh(aes(xmin = CI_low, xmax = CI_high), height = 0.2) +
  geom_vline(xintercept = 1, linetype = "dashed", color = "grey50") +
  geom_text(
    aes(
      label = paste0(
        "p=", p_label,
        ", FDR=", fdr_label,
        ", WT=", WT_n,
        ", Mut=", Mut_n
      )
    ),
    nudge_x = 0.4,   # move LEFT (log scale friendly)
    nudge_y = 0.4,    # move UP
    hjust = 1,        # right-align text
    size = 3
  ) +
  scale_x_log10() +
  coord_cartesian(
    xlim = c(
      min(plot_df$CI_low, na.rm = TRUE),
      max(plot_df$CI_high, na.rm = TRUE) * 2
    )
  ) +
  labs(
    title = "Prognostic Effect of Gene Alterations (Mutant > 5)",
    x = "Hazard Ratio (log scale)",
    y = ""
  ) +
  theme_classic(base_size = 12)




dev.off()








png("/mnt/8TB/Projects/PRECEDENCE/Anastasiia/code/TIGIT_paper/plots/fig_supp_HR_alterations.png", units = 'in', res = 600,
    width = 9, height = 8)


ggplot(plot_df, aes(x = HR, y = reorder(Gene, HR))) +
  geom_point(size = 3, color = "#2C7FB8") +
  geom_errorbarh(aes(xmin = CI_low, xmax = CI_high), height = 0.2) +
  geom_vline(xintercept = 1, linetype = "dashed", color = "grey50") +
  geom_text(
    aes(
      label = paste0(
        "p=", p_label,
        ", FDR=", fdr_label,
        ", WT=", WT_n,
        ", Mut=", Mut_n
      )
    ),
    nudge_x = 0.4,   # move LEFT (log scale friendly)
    nudge_y = 0.4,    # move UP
    hjust = 1,        # right-align text
    size = 3
  ) +
  scale_x_log10() +
  coord_cartesian(
    xlim = c(
      min(plot_df$CI_low, na.rm = TRUE),
      max(plot_df$CI_high, na.rm = TRUE) * 2
    )
  ) +
  labs(
    title = "Prognostic Effect of Gene Alterations (Mutant > 5)",
    x = "Hazard Ratio (log scale)",
    y = ""
  ) +
  theme_classic(base_size = 12)





dev.off()


