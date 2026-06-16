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

Clinical <- read_excel("/mnt/8TB/Projects/PRECEDENCE/Anastasiia/input_data/Clinical_and_FMI_Data_Ireland_JR_finished.xlsx")



Clinical <- 
  Clinical %>%
  dplyr:: rename(Tumor_Sample_Barcode = `PatID (RNAseq)`)

dim(Clinical)

Clinical <- Clinical %>%
  left_join(STIM, by = "Tumor_Sample_Barcode")

dim(Clinical)
################################################################################
################################################################################
#import MAF

#laml <- read.maf(maf = maf_final, clinicalData = Clinical,
#                 vc_nonSyn = c("Missense_Mutation", "Nonsense_Mutation", "Splice_Site", 
#                               "In_Frame_Ins", "Frame_Shift_Del", "Splice_Site", "Missense_Mutation", "In_Frame_Del", "5'Flank", "Frame_Shift_Ins",
#                               "truncation","deletion", "duplication", "rearrangement", "amplification", "fusion", "loss", "copy-number-alteration"))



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

colnames(Clinical)[
  colnames(Clinical) == "OS (months)"
] <- "OS_exact"

colnames(Clinical)[
  colnames(Clinical) == "Survival status (0:alive, 1:deceased, 9:unknown)"
] <- "Status"


clin_surv <- Clinical %>%
  dplyr::select(
    FMI_SAMPLE_ID_clean = `FMI Order ID`,
    OS_exact,
    Status
  ) %>%
  dplyr::filter(!is.na(OS_exact), !is.na(Status)) %>%
  dplyr::mutate(Status = as.numeric(Status))

dim(clin_surv)
## =========================
## 5. Merge mutation + survival
## =========================

dat <- clin_surv %>%
  inner_join(mut_mat, by = "FMI_SAMPLE_ID_clean")

dim(dat)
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











## =========================================================
## Cox per gene + BH-FDR + add mOS (WT vs Mut) + HR plot (EPS)
## =========================================================

library(dplyr)
library(stringr)
library(tibble)
library(survival)
library(survminer)
library(ggplot2)

## =========================
## 1) Prepare clinical survival data
## =========================
clin_surv <- Clinical %>%
  dplyr::select(
    FMI_SAMPLE_ID_clean = `FMI Order ID`,
    OS_exact,
    Status
  ) %>%
  dplyr::mutate(
    OS_exact = as.numeric(OS_exact),
    Status   = as.character(Status),
    # works for "1:DECEASED", "0:LIVING", "1", "0"
    Status   = str_extract(Status, "[01]"),
    Status   = as.numeric(Status)
  ) %>%
  dplyr::filter(!is.na(OS_exact), !is.na(Status), Status %in% c(0, 1))

## =========================
## 2) Merge mutation matrix + survival
## =========================
# mut_mat must contain FMI_SAMPLE_ID_clean + gene columns (0/1)
dat <- clin_surv %>%
  inner_join(mut_mat, by = "FMI_SAMPLE_ID_clean")

## =========================
## 3) Helper: median OS by group (WT vs Mut)
## =========================
calc_mos <- function(df, time_col = "OS_exact", status_col = "Status", group_col = "mut") {
  
  df2 <- df %>%
    dplyr::mutate(
      time   = as.numeric(.data[[time_col]]),
      status = as.numeric(.data[[status_col]]),
      group  = as.numeric(.data[[group_col]])
    ) %>%
    dplyr::filter(!is.na(time), !is.na(status), status %in% c(0, 1), !is.na(group))
  
  if (length(unique(df2$group)) < 2) {
    return(list(mOS_WT = NA_real_, mOS_Mut = NA_real_))
  }
  
  sf <- survival::survfit(survival::Surv(time, status) ~ group, data = df2)
  
  # Median survival per stratum; returns Inf if median not reached
  tab <- summary(sf)$table
  
  # summary(sf)$table can be vector if only one stratum; guard anyway
  if (is.null(dim(tab))) {
    return(list(mOS_WT = NA_real_, mOS_Mut = NA_real_))
  }
  
  tab_df <- as.data.frame(tab)
  tab_df$strata <- rownames(tab_df)
  
  # median is usually "median" column
  if (!"median" %in% colnames(tab_df)) {
    return(list(mOS_WT = NA_real_, mOS_Mut = NA_real_))
  }
  
  get_median <- function(pattern) {
    out <- tab_df$median[grepl(pattern, tab_df$strata)]
    if (length(out) == 0) return(NA_real_)
    out <- as.numeric(out[1])
    if (is.infinite(out)) return(NA_real_)  # NR (not reached)
    out
  }
  
  mos_wt  <- get_median("group=0")
  mos_mut <- get_median("group=1")
  
  list(mOS_WT = mos_wt, mOS_Mut = mos_mut)
}

## =========================
## 4) Cox models per gene + mOS
## =========================
# genes_keep = vector of gene column names in mut_mat to test
cox_results <- lapply(genes_keep, function(gene) {
  
  df <- dat %>%
    dplyr::select(OS_exact, Status, all_of(gene)) %>%
    dplyr::rename(mut = all_of(gene)) %>%
    dplyr::mutate(
      OS_exact = as.numeric(OS_exact),
      Status   = as.numeric(Status),
      mut      = as.numeric(mut)
    ) %>%
    dplyr::filter(!is.na(OS_exact), !is.na(Status), Status %in% c(0, 1), !is.na(mut))
  
  if (length(unique(df$mut)) < 2) return(NULL)
  
  fit <- survival::coxph(survival::Surv(OS_exact, Status) ~ mut, data = df)
  s <- summary(fit)
  
  mos <- calc_mos(df)
  
  tibble(
    Gene    = gene,
    HR      = s$coef[1, "exp(coef)"],
    CI_low  = s$conf.int[1, "lower .95"],
    CI_high = s$conf.int[1, "upper .95"],
    p       = s$coef[1, "Pr(>|z|)"],
    Mut_n   = sum(df$mut == 1, na.rm = TRUE),
    WT_n    = sum(df$mut == 0, na.rm = TRUE),
    mOS_WT  = mos$mOS_WT,
    mOS_Mut = mos$mOS_Mut
  )
})

cox_df <- dplyr::bind_rows(cox_results)

## =========================
## 5) BH-FDR + (optional) keep only p<0.05 like before
## =========================
cox_df <- cox_df %>%
  dplyr::mutate(FDR = p.adjust(p, method = "BH"))

# Optional: mimic your earlier filtering (gives e.g. 10 rows)
plot_df <- cox_df %>%
  dplyr::filter(p < 0.05) %>%            # remove if you want all genes
  dplyr::arrange(HR) %>%
  dplyr::mutate(
    p_label     = format.pval(p, digits = 2, eps = 1e-3),
    fdr_label   = format.pval(FDR, digits = 2, eps = 1e-3),
    mos_wt_lab  = ifelse(is.na(mOS_WT),  "NR", as.character(round(mOS_WT,  1))),
    mos_mut_lab = ifelse(is.na(mOS_Mut), "NR", as.character(round(mOS_Mut, 1)))
  )

## =========================
## 6) Hazard ratio plot (EPS) with counts + mOS
## =========================
out_file <- "/mnt/8TB/Projects/PRECEDENCE/Anastasiia/code/TIGIT_paper/plots/fig_supp_HR_alterations.eps"



x_min <- min(plot_df$CI_low, na.rm = TRUE)
x_max <- max(plot_df$CI_high, na.rm = TRUE) * 2


postscript(out_file, width = 9, height = 8, horizontal = FALSE, onefile = FALSE, paper = "special")



label_x_text <- 17    # more left than /1.05

ggplot(plot_df, aes(x = HR, y = reorder(Gene, HR))) +
  geom_point(size = 3) +
  geom_errorbarh(aes(xmin = CI_low, xmax = CI_high), height = 0.2) +
  geom_vline(xintercept = 1, linetype = "dashed", color = "grey50") +
  geom_text(
    aes(
      x = label_x_text,
      label = paste0(
        "p=", p_label,
        ", FDR=", fdr_label,
        ", WT=", WT_n,
        ", Mut=", Mut_n,
        ", mOS_WT=", mos_wt_lab,
        ", mOS_Mut=", mos_mut_lab
      )
    ),
    hjust = 1,
    nudge_y = 0.3,   # moves text slightly upward
    size = 3
  ) +
  scale_x_log10(limits = c(x_min, x_max)) +
  labs(
    title = "Prognostic Effect of Gene Alterations",
    x = "Hazard Ratio (log scale)",
    y = ""
  ) +
  theme_classic(base_size = 12) +
  theme(plot.margin = margin(5.5, 120, 5.5, 5.5))



dev.off()

