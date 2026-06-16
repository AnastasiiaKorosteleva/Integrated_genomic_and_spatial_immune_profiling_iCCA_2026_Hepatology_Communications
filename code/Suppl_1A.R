########################################################################
library(dplyr)
library(survival)
library(survminer)
library(readxl)
library(glmnet)
library(tidyr)


maf_final <- readRDS("/mnt/8TB/Projects/PRECEDENCE/Anastasiia/result_files/maf_final.rds")
Clinical <- read_excel("/mnt/8TB/Projects/PRECEDENCE/Anastasiia/input_data/Clinical_and_FMI_Data_Ireland_JR_finished.xlsx")


Clinical <- Clinical %>%
  dplyr::rename(
    PatID = "PatID (RNAseq)",
    status = "Survival status (0:alive, 1:deceased, 9:unknown)",
    OS_months = "OS (months)")


dim(Clinical)
Clinical <- Clinical %>%
  dplyr::filter(PatID %in% unique(maf_final$Tumor_Sample_Barcode))
dim(Clinical)


KRAS_BRAF <- maf_final[maf_final$Hugo_Symbol %in% c("KRAS"), ]
KRAS_BRAF_patients <- unique(KRAS_BRAF$Tumor_Sample_Barcode)

# Filter Clinical data for KRAS/BRAF patients
Clinical$KRAS_BRAF <- ifelse(Clinical$PatID %in% KRAS_BRAF_patients, "Mutated", "WT")
duct_table <- table(Clinical$`small duct/large duct`, Clinical$KRAS_BRAF)

fisher.test(duct_table)
chisq.test(duct_table)


#9 BRAF -- 17 KRAS

# Step 1: Create group column: "KRAS/BRAF" vs "Other"
KRAS_BRAF_clinical <- Clinical %>%
  filter(PatID %in% Clinical$PatID, status %in% c(0, 1)) %>%
  mutate(group = ifelse(PatID %in% KRAS_BRAF_patients, "KRAS", "Other")) %>%
  dplyr::select(PatID, OS_months, status, group)

dim(KRAS_BRAF_clinical)

# Survival object
surv_obj <- Surv(KRAS_BRAF_clinical$OS_months, KRAS_BRAF_clinical$status)

# Fit KM survival model
fit <- survfit(surv_obj ~ group, data = KRAS_BRAF_clinical)

# Plot

ggsurvplot(
  fit,
  data = KRAS_BRAF_clinical,
  pval = TRUE,
  risk.table = TRUE,
  palette = c("#D55E00", "#0072B2"),
  legend.title = "Mutation Group",
  legend.labs = c("KRAS", "Other"),
  xlab = "Overall Survival (months)",
  ylab = "Survival Probability"
)




###############################################################################
###############################################################################
#Glmnet
Clinical_clean <- Clinical %>%
  dplyr::select(PatID, OS_months, status)


mut_matrix <- maf_final %>%
  dplyr::select(Tumor_Sample_Barcode, Hugo_Symbol) %>%
  distinct() %>%  # Keep one row per patient-gene pair
  mutate(mutated = 1) %>%
  pivot_wider(
    names_from = Hugo_Symbol,
    values_from = mutated,
    values_fill = list(mutated = 0) )

glm_data <- inner_join(mut_matrix, Clinical_clean, by = c("Tumor_Sample_Barcode" = "PatID"))

# Remove unknown survival status
glm_data_clean <- glm_data %>%
  filter(status %in% c(0, 1))  # Keep only valid status values

# Prepare input for glmnet
X <- glm_data_clean %>%
  dplyr::select(-Tumor_Sample_Barcode, -OS_months, -status) %>%
  mutate(across(everything(), ~ as.numeric(.))) %>%  # convert each column to numeric
  as.matrix()

# Survival object
y <- Surv(glm_data_clean$OS_months, glm_data_clean$status)
fit <- cv.glmnet(x = X, y = y, family = "cox", alpha = 1)  # Lasso regression

#singles:
coef_df <- as.data.frame(as.matrix(coef(fit, s = "lambda.min")))
nonzero_genes <- rownames(coef_df)[which(coef_df[,1] != 0)]


#too small number of patients for K-M:
genes_of_interest <- c("FLCN", "NKX2-1", "CD79A", "CTCF", "MRE11A")
patient_counts <- sapply(genes_of_interest, function(gene) {
  length(unique(maf_final$Tumor_Sample_Barcode[maf_final$Hugo_Symbol == gene]))})
patient_counts



#doubles:

gene_matrix <- glm_data_clean %>%
  dplyr::select(-Tumor_Sample_Barcode, -OS_months, -status)

# Limit to top mutated genes ( top 20 by frequency)
top_genes <- names(sort(colSums(gene_matrix), decreasing = TRUE))[1:20]
gene_matrix_top <- gene_matrix[, top_genes]

# Create pairwise combinations
library(combinat)
pairs <- combn(top_genes, 2, simplify = FALSE)

# Create interaction matrix
interaction_matrix <- do.call(cbind, lapply(pairs, function(pair) {
  as.numeric(gene_matrix_top[[pair[1]]] == 1 & gene_matrix_top[[pair[2]]] == 1)}))
colnames(interaction_matrix) <- sapply(pairs, function(pair) paste(pair, collapse = "_AND_"))

# Combine with survival data
X_combo <- as.matrix(interaction_matrix)
y_combo <- Surv(glm_data_clean$OS_months, glm_data_clean$status)

# Fit glmnet
fit_combo <- cv.glmnet(x = X_combo, y = y_combo, family = "cox", alpha = 1)

# two GAs combinations
coef_combo_df <- as.data.frame(as.matrix(coef(fit_combo, s = "lambda.min")))
nonzero_combos <- rownames(coef_combo_df)[which(coef_combo_df[,1] != 0)]

# Each row is a patient, each column is a 2-gene combination (1 = both mutated)
nonzero_combos <- rownames(coef_combo_df)[which(coef_combo_df[,1] != 0)]
# Subset the interaction matrix to top selected combos
combo_matrix <- interaction_matrix[, nonzero_combos, drop = FALSE]


combo_counts <- colSums(combo_matrix)
combo_summary <- data.frame(
  Combination = names(combo_counts),
  Patients_with_combination = combo_counts,
  Coefficient = coef_combo_df[names(combo_counts), , drop = FALSE][,1])

combo_summary <- combo_summary[order(-combo_summary$Patients_with_combination), ]



################################################################################
#three GAs combinations
top_genes <- names(sort(colSums(gene_matrix), decreasing = TRUE))[1:20]
triplets <- combn(top_genes, 3, simplify = FALSE)

# Create interaction matrix for 3-gene combinations
interaction_matrix_3 <- do.call(cbind, lapply(triplets, function(triplet) {
  as.numeric(
    gene_matrix_top[[triplet[1]]] == 1 &
      gene_matrix_top[[triplet[2]]] == 1 &
      gene_matrix_top[[triplet[3]]] == 1)}))

colnames(interaction_matrix_3) <- sapply(triplets, function(triplet) paste(triplet, collapse = "_AND_"))

# Prepare survival object
X_triplets <- as.matrix(interaction_matrix_3)
y_triplets <- Surv(glm_data_clean$OS_months, glm_data_clean$status)

# Fit Cox model with lasso for 3-gene combos
fit_triplets <- cv.glmnet(x = X_triplets, y = y_triplets, family = "cox", alpha = 1)

# Extract selected combinations
coef_triplets_df <- as.data.frame(as.matrix(coef(fit_triplets, s = "lambda.min")))
nonzero_triplets <- rownames(coef_triplets_df)[which(coef_triplets_df[,1] != 0)]

# Summarize results
triplet_matrix <- interaction_matrix_3[, nonzero_triplets, drop = FALSE]
triplet_counts <- colSums(triplet_matrix)

triplet_summary <- data.frame(
  Combination = names(triplet_counts),
  Patients_with_combination = triplet_counts,
  Coefficient = coef_triplets_df[names(triplet_counts), , drop = FALSE][,1]
)

# Sort by frequency
triplet_summary <- triplet_summary[order(-triplet_summary$Patients_with_combination), ]

print(triplet_summary)
#################################################################################
#################################################################################
#K-M plots

# Define gene combinations
gene_combinations <- list(
  CDKN2A_CDKN2B = c("CDKN2A-loss", "CDKN2B-loss"),
  CDKN2A_CDKN2B_MTAP = c("CDKN2A-loss", "CDKN2B-loss", "MTAP-loss"),
  TP53 = c("TP53"))


################################################################################
################################################################################


library(patchwork)


make_km_plot <- function(df, combo_name) {
  mutation_label <- unique(df$group[df$group != "Other"])
  df$group <- factor(df$group, levels = c(mutation_label, "Other"))
  
  # Count number of patients in each group
  group_counts <- table(df$group)
  
  # Correctly compute p-value from log-rank test
  surv_diff <- survdiff(Surv(OS_months, status) ~ group, data = df)
  chi_sq <- surv_diff$chisq
  p_val <- 1 - pchisq(chi_sq, df = length(surv_diff$n) - 1)
  
  # Custom label text
  label_text <- paste0(
    "p = ", format.pval(p_val, digits = 3, eps = 1e-3),
    "\n", mutation_label, ": ", group_counts[mutation_label],
    "\nOther: ", group_counts["Other"]
  )
  
  # KM model
  surv_obj <- Surv(df$OS_months, df$status)
  fit <- survfit(surv_obj ~ group, data = df)
  
  # Generate plot
  ggp <- ggsurvplot(fit,
                    data = df,
                    pval = FALSE,  # suppress default p-value
                    risk.table = TRUE,
                    palette = c("#D55E00", "#0072B2"),
                    legend.title = "",
                    legend.labs = levels(df$group),
                    title = combo_name,
                    xlab = "Overall Survival (months)",
                    ylab = "Survival Probability")
  
  # Add annotation
  ggp$plot <- ggp$plot +
    annotate("text",
             x = 60,
             y = 0.85,
             label = label_text,
             hjust = 0,
             size = 3.2)
  
  return(ggp)
}




get_grouped_clinical <- function(gene_list, label, clinical, maf) {
  patients <- Reduce(intersect, lapply(gene_list, function(gene) {
    unique(maf$Tumor_Sample_Barcode[maf$Hugo_Symbol == gene])
  }))
  
  clinical %>%
    mutate(group = ifelse(PatID %in% patients, label, "Other")) %>%
    filter(status %in% c(0, 1)) %>%
    drop_na(OS_months)
}

# ---- Create clinical datasets for each group ----

# KRAS or BRAF
df_kras_braf <- Clinical %>%
  filter(status %in% c(0, 1)) %>%
  mutate(group = ifelse(PatID %in% KRAS_BRAF_patients, "KRAS", "Other")) %>%
  dplyr::select(PatID, OS_months, status, group)



# ERBB2-amplification
df_cdkn2 <- get_grouped_clinical(c("ERBB2-amplification"), "ERBB2-amplification", Clinical, maf_final)
#View(df_cdkn2)
# CDKN2A + CDKN2B + MTAP
df_cdkn2_mtap <- get_grouped_clinical(c("CDKN2A-loss", "CDKN2B-loss", "MTAP-loss"), "CDKN2A-loss+CDKN2B-loss+MTAP-loss", Clinical, maf_final)

# TP53
df_tp53 <- get_grouped_clinical(c("TP53"), "TP53", Clinical, maf_final)

# ---- Create ggsurvplot objects ----

p_kras_braf <- make_km_plot(df_kras_braf, "KRAS")
p_cdkn2a_cdkn2b <- make_km_plot(df_cdkn2, "ERBB2-amplification")
p_cdkn2a_cdkn2b_mtap <- make_km_plot(df_cdkn2_mtap, "CDKN2A-loss and CDKN2B-loss\nand MTAP-loss")
p_tp53 <- make_km_plot(df_tp53, "TP53")

# # ---- Combine using patchwork (plots only, not tables) ----
# 
# combined_plot <- (p_kras_braf$plot | p_cdkn2a_cdkn2b$plot) /
#   (p_cdkn2a_cdkn2b_mtap$plot | p_tp53$plot) +
#   plot_annotation(title = "") &
#   theme(plot.title = element_text(hjust = 0.5))
# 
# 
# 
# 
# #png("/mnt/8TB/Projects/PRECEDENCE/Anastasiia/code/TIGIT_paper/plots/suppGAs.png", width = 7, height = 8, units = 'in', res = 600)
# combined_plot
# #dev.off()

#save as eps
# 
# setEPS()
# postscript("/mnt/8TB/Projects/PRECEDENCE/Anastasiia/code/TIGIT_paper/plots/suppGAs.eps",
#            width = 7, height = 8, horizontal = FALSE, onefile = FALSE, paper = "special")
# 
# print(combined_plot)
# 
# dev.off()



#mOS
surv_obj <- Surv(time = df_kras_braf$OS_months, event = df_kras_braf$status)
fit <- survfit(surv_obj ~ group, data = df_kras_braf)
df_kras_braf_mOS <- summary(fit)$table[, "median"]


surv_obj <- Surv(time = df_cdkn2$OS_months, event = df_cdkn2$status)
fit <- survfit(surv_obj ~ group, data = df_cdkn2)
df_ERBB2_mOS <- summary(fit)$table[, "median"]


surv_obj <- Surv(time = df_cdkn2_mtap$OS_months, event = df_cdkn2_mtap$status)
fit <- survfit(surv_obj ~ group, data = df_cdkn2_mtap)
df_cdkn2_mtap_mOS <- summary(fit)$table[, "median"]


surv_obj <- Surv(time = df_tp53$OS_months, event = df_tp53$status)
fit <- survfit(surv_obj ~ group, data = df_tp53)
df_tp53_mOS <- summary(fit)$table[, "median"]







# KRAS
mos_label <- paste0(
  "mOS KRAS: ", round(df_kras_braf_mOS["group=KRAS"], 1), " months\n",
  "mOS Other: ", round(df_kras_braf_mOS["group=Other"], 1), " months"
)

# add text to plot
p_kras_braf$plot <- p_kras_braf$plot +
  annotate(
    "text",
    x = 180, y = 0.9,        # adjust position if needed
    label = mos_label,
    hjust = 1.1,
    size = 4
  )

p_kras_braf$plot




# ERBB
mos_label <- paste0(
  "mOS ERBB2-ampl: ", round(df_ERBB2_mOS["group=ERBB2-amplification"], 1), " months\n",
  "mOS Other: ", round(df_ERBB2_mOS["group=Other"], 1), " months"
)

# add text to plot
p_cdkn2a_cdkn2b$plot <- p_cdkn2a_cdkn2b$plot +
  annotate(
    "text",
    x = 180, y = 0.9,        # adjust position if needed
    label = mos_label,
    hjust = 1.1,
    size = 4
  )

ERBB2 <- p_cdkn2a_cdkn2b





# p_cdkn2a_cdkn2b_mtap
mos_label <- paste0(
  "mOS CDKN2A-loss+CDKN2B-loss+MTAP-loss : ", round(df_cdkn2_mtap_mOS["group=CDKN2A-loss+CDKN2B-loss+MTAP-loss"], 1), " months\n",
  "mOS Other: ", round(df_cdkn2_mtap_mOS["group=Other"], 1), " months"
)

# add text to plot
p_cdkn2a_cdkn2b_mtap$plot <- p_cdkn2a_cdkn2b_mtap$plot +
  annotate(
    "text",
    x = 180, y = 0.9,        # adjust position if needed
    label = mos_label,
    hjust = 1.1,
    size = 4
  )

p_cdkn2a_cdkn2b_mtap







# p_tp53
mos_label <- paste0(
  "mOS TP53 : ", round(df_tp53_mOS["group=TP53"], 1), " months\n",
  "mOS Other: ", round(df_tp53_mOS["group=Other"], 1), " months"
)

# add text to plot
p_tp53$plot <- p_tp53$plot +
  annotate(
    "text",
    x = 180, y = 0.9,        # adjust position if needed
    label = mos_label,
    hjust = 1.1,
    size = 4
  )

p_tp53





setEPS()
postscript("/mnt/8TB/Projects/PRECEDENCE/Anastasiia/code/TIGIT_paper/plots/ERBB2.eps",
           width = 12, height = 8, horizontal = FALSE, onefile = FALSE, paper = "special")

ERBB2

dev.off()
################################################################################
library(patchwork)

# --- 1. FGFR2 or IDH1/2-altered vs Other ---

target_genes <- c("IDH1", "IDH2", "FGFR2-fusion", "FGFR2-rearrangement")

target_patients <- maf_final %>%
  filter(Hugo_Symbol %in% target_genes) %>%
  pull(Tumor_Sample_Barcode) %>%
  unique()

km_df <- Clinical %>%
  filter(status %in% c(0, 1)) %>%
  mutate(group = ifelse(PatID %in% target_patients, "IDH1/2 or FGFR2-fusion/rearr", "Other")) %>%
  drop_na(OS_months)

km_df$group <- factor(km_df$group, levels = c("IDH1/2 or FGFR2-fusion/rearr", "Other"))

surv_obj <- Surv(km_df$OS_months, km_df$status)
fit <- survfit(surv_obj ~ group, data = km_df)

group_counts_fgfr1 <- table(km_df$group)
p_val_fgfr1 <- 1 - pchisq(survdiff(surv_obj ~ group, data = km_df)$chisq, 1)
label_text_fgfr1 <- paste0(
  "p = ", format.pval(p_val_fgfr1, digits = 3, eps = 1e-3),
  "\nIDH1/2 or FGFR2-fusion/rearr: ", group_counts_fgfr1["IDH1/2 or FGFR2-fusion/rearr"],
  "\nOther: ", group_counts_fgfr1["Other"]
)

gg_fgfr1 <- ggsurvplot(fit,
                       data = km_df,
                       pval = FALSE,
                       risk.table = TRUE,
                       palette = c("#D55E00", "#0072B2"),
                       legend.title = "",
                       legend.labs = levels(km_df$group),
                       title = "",
                       xlab = "Overall Survival (months)",
                       ylab = "Survival Probability")

gg_fgfr1$plot <- gg_fgfr1$plot +
  annotate("text",
           x = 55,
           y = 0.85,
           label = label_text_fgfr1,
           hjust = 0,
           size = 3.5)


# --- 2. IDH1/2 + ARID1A vs IDH1/2 without ARID1A ---

idh_patients <- maf_final %>%
  filter(Hugo_Symbol %in% c("IDH1", "IDH2")) %>%
  pull(Tumor_Sample_Barcode) %>% unique()

arid1a_patients <- maf_final %>%
  filter(Hugo_Symbol == "ARID1A") %>%
  pull(Tumor_Sample_Barcode) %>% unique()

idh_only_patients <- setdiff(idh_patients, arid1a_patients)
idh_plus_arid1a <- intersect(idh_patients, arid1a_patients)

df <- Clinical %>%
  filter(status %in% c(0, 1)) %>%
  mutate(group = case_when(
    PatID %in% idh_plus_arid1a ~ "IDH1/2 + ARID1A",
    PatID %in% idh_only_patients ~ "IDH1/2 without ARID1A",
    TRUE ~ NA_character_
  )) %>%
  filter(!is.na(group)) %>%
  drop_na(OS_months)

df$group <- factor(df$group, levels = c("IDH1/2 + ARID1A", "IDH1/2 without ARID1A"))

surv_obj <- Surv(df$OS_months, df$status)
fit <- survfit(surv_obj ~ group, data = df)

surv_diff <- survdiff(surv_obj ~ group, data = df)
p_val <- 1 - pchisq(surv_diff$chisq, df = length(surv_diff$n) - 1)

group_counts <- table(df$group)
label_text <- paste0(
  "p = ", format.pval(p_val, digits = 3, eps = 1e-3),
  "\nIDH1/2 + ARID1A: ", group_counts["IDH1/2 + ARID1A"],
  "\nIDH1/2 without ARID1A: ", group_counts["IDH1/2 without ARID1A"]
)

gg <- ggsurvplot(fit,
                 data = df,
                 pval = FALSE,
                 risk.table = TRUE,
                 palette = c("#D55E00", "#0072B2"),
                 legend.title = "",
                 legend.labs = levels(df$group),
                 title = "",
                 xlab = "Overall Survival (months)",
                 ylab = "Survival Probability")

gg$plot <- gg$plot +
  annotate("text",
           x = max(df$OS_months, na.rm = TRUE) * 0.5 - 10,
           y = 0.85,
           label = label_text,
           hjust = 0,
           size = 3.5)


# --- 3. PBRM1 ---

pbrm1_patients <- maf_final %>%
  filter(Hugo_Symbol == "PBRM1") %>%
  pull(Tumor_Sample_Barcode) %>% unique()

idh_only_patients <- setdiff(idh_patients, pbrm1_patients)
idh_plus_pbrm1 <- intersect(idh_patients, pbrm1_patients)

df_pbrm1 <- Clinical %>%
  filter(status %in% c(0, 1)) %>%
  mutate(group = case_when(
    PatID %in% idh_plus_pbrm1 ~ "IDH1/2 + PBRM1",
    PatID %in% idh_only_patients ~ "IDH1/2 without PBRM1",
    TRUE ~ NA_character_
  )) %>%
  filter(!is.na(group)) %>%
  drop_na(OS_months)

df_pbrm1$group <- factor(df_pbrm1$group, levels = c("IDH1/2 + PBRM1", "IDH1/2 without PBRM1"))

surv_obj_pbrm1 <- Surv(df_pbrm1$OS_months, df_pbrm1$status)
fit_pbrm1 <- survfit(surv_obj_pbrm1 ~ group, data = df_pbrm1)

surv_diff_pbrm1 <- survdiff(surv_obj_pbrm1 ~ group, data = df_pbrm1)
p_val_pbrm1 <- 1 - pchisq(surv_diff_pbrm1$chisq, df = length(surv_diff_pbrm1$n) - 1)
group_counts_pbrm1 <- table(df_pbrm1$group)

label_text_pbrm1 <- paste0(
  "p = ", format.pval(p_val_pbrm1, digits = 3, eps = 1e-3),
  "\nIDH1/2 + PBRM1: ", group_counts_pbrm1["IDH1/2 + PBRM1"],
  "\nIDH1/2 without PBRM1: ", group_counts_pbrm1["IDH1/2 without PBRM1"]
)

gg_pbrm1 <- ggsurvplot(fit_pbrm1,
                       data = df_pbrm1,
                       pval = FALSE,
                       risk.table = TRUE,
                       palette = c("#D55E00", "#0072B2"),
                       legend.title = "",
                       legend.labs = levels(df_pbrm1$group),
                       title = "",
                       xlab = "Overall Survival (months)",
                       ylab = "Survival Probability")

gg_pbrm1$plot <- gg_pbrm1$plot +
  annotate("text",
           x = max(df_pbrm1$OS_months, na.rm = TRUE) * 0.5 - 10,
           y = 0.85,
           label = label_text_pbrm1,
           hjust = 0,
           size = 3.5)


# --- 4. BAP1 ---

bap1_patients <- maf_final %>%
  filter(Hugo_Symbol == "BAP1") %>%
  pull(Tumor_Sample_Barcode) %>% unique()

idh_only_patients <- setdiff(idh_patients, bap1_patients)
idh_plus_bap1 <- intersect(idh_patients, bap1_patients)

df_bap1 <- Clinical %>%
  filter(status %in% c(0, 1)) %>%
  mutate(group = case_when(
    PatID %in% idh_plus_bap1 ~ "IDH1/2 + BAP1",
    PatID %in% idh_only_patients ~ "IDH1/2 without BAP1",
    TRUE ~ NA_character_
  )) %>%
  filter(!is.na(group)) %>%
  drop_na(OS_months)

df_bap1$group <- factor(df_bap1$group, levels = c("IDH1/2 + BAP1", "IDH1/2 without BAP1"))

surv_obj_bap1 <- Surv(df_bap1$OS_months, df_bap1$status)
fit_bap1 <- survfit(surv_obj_bap1 ~ group, data = df_bap1)

surv_diff_bap1 <- survdiff(surv_obj_bap1 ~ group, data = df_bap1)
p_val_bap1 <- 1 - pchisq(surv_diff_bap1$chisq, df = length(surv_diff_bap1$n) - 1)
group_counts_bap1 <- table(df_bap1$group)

label_text_bap1 <- paste0(
  "p = ", format.pval(p_val_bap1, digits = 3, eps = 1e-3),
  "\nIDH1/2 + BAP1: ", group_counts_bap1["IDH1/2 + BAP1"],
  "\nIDH1/2 without BAP1: ", group_counts_bap1["IDH1/2 without BAP1"]
)

gg_bap1 <- ggsurvplot(fit_bap1,
                      data = df_bap1,
                      pval = FALSE,
                      risk.table = TRUE,
                      palette = c("#D55E00", "#0072B2"),
                      legend.title = "",
                      legend.labs = levels(df_bap1$group),
                      title = "",
                      xlab = "Overall Survival (months)",
                      ylab = "Survival Probability")

gg_bap1$plot <- gg_bap1$plot +
  annotate("text",
           x = max(df_bap1$OS_months, na.rm = TRUE) * 0.5 - 10,
           y = 0.85,
           label = label_text_bap1,
           hjust = 0,
           size = 3.5)


# --- Combine with patchwork ---

combined_plot <- (gg_fgfr1$plot | gg_bap1$plot) /
  (gg$plot        | gg_pbrm1$plot) +
  plot_annotation(title = "") &
  theme(plot.title = element_text(hjust = 0.5))

# Save output
png("/mnt/8TB/Projects/PRECEDENCE/Anastasiia/plots/IDH.png", width = 8, height = 7, units = 'in', res = 600)
combined_plot
dev.off()

