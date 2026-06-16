
maf_final <- readRDS("/mnt/8TB/Projects/PRECEDENCE/Anastasiia/result_files/maf_final.rds")


STIM_GSVA <- read_excel("/mnt/8TB/Projects/PRECEDENCE/Anastasiia/result_files/STIM_GSVA.xlsx")

STIM <- STIM_GSVA




STIM$STIM_Class <- dplyr::recode(
  STIM$STIM_Class,
  "Inflammatory_Stroma" = "Inflammatory Stroma",
  "Desert_like" = "Desert-like",
  "Immune_Classical" = "Immune Classical",
  "Hepatic_Stem_like" = "Hepatic Stem-like",
  "Tumor_Classical" = "Tumor Classical")



unique(STIM$STIM_Class)

STIM <- STIM %>%
  dplyr::rename(Tumor_Sample_Barcode = PatientID, 
                STIM_Classifier = STIM_Class)


library(ComplexHeatmap)
library(dplyr)
library(tidyr)
library(stringr)


# Top 35 genes


# Count frequency of each raw Hugo_Symbol
gene_counts <- maf_final %>%
  dplyr::count(Hugo_Symbol, name = "n_variants") %>%
  arrange(desc(n_variants))

# Top 35 genes
top_genes <- gene_counts %>%
  slice_max(n_variants, n = 35) %>%
  pull(Hugo_Symbol)


# 1. Define mutation type colors - ADD Multi_hit
vc_cols <- c(
  "Missense_Mutation" = "#0080FF",
  "Nonsense_Mutation" = "yellow",
  "Splice_Site" = "#FF00FF",
  "In_Frame_Ins" = "#4DAF4A",
  "Frame_Shift_Del" = "#FF0000",
  "In_Frame_Del" = "#984EA3",
  "5'Flank" = "#FFFF33",
  "Frame_Shift_Ins" = "#FF7F00",
  "loss" = "#377EB8",
  "amplification" = "#E41A1C",
  "truncation" = "#A65628",
  "fusion" = "#F781BF",
  "rearrangement" = "#999999",
  "duplication" = "#66C2A5",
  "deletion" = "#FC8D62",
  "Multi_hit" = "#000000"  # ADDED: Black for multiple hits
)

# 2. Prepare the Mutation Matrix with types - MODIFIED to handle multi-hit genes
mut_matrix <- maf_final %>%
  dplyr::filter(Hugo_Symbol %in% top_genes) %>%
  dplyr::select(Hugo_Symbol, Tumor_Sample_Barcode, Variant_Classification) %>%
  
  # Count mutations per gene per sample
  dplyr::group_by(Hugo_Symbol, Tumor_Sample_Barcode) %>%
  dplyr::mutate(mutation_count = n()) %>%
  dplyr::ungroup() %>%
  
  # Assign Multi_hit for samples with multiple mutations of the same gene
  dplyr::mutate(Variant_Classification = ifelse(mutation_count > 1, "Multi_hit", Variant_Classification)) %>%
  
  dplyr::mutate(impact_order = dplyr::case_when(
    Variant_Classification == "Multi_hit" ~ 0,  # Highest priority for Multi_hit
    Variant_Classification %in% c("truncation", "fusion", "rearrangement") ~ 1,
    Variant_Classification %in% c("nonsense", "frame_shift") ~ 2,
    Variant_Classification %in% c("missense", "in_frame") ~ 3,
    Variant_Classification %in% c("splice_site", "5'flank") ~ 4,
    TRUE ~ 5
  )) %>%
  dplyr::arrange(Hugo_Symbol, Tumor_Sample_Barcode, impact_order) %>%
  dplyr::distinct(Hugo_Symbol, Tumor_Sample_Barcode, .keep_all = TRUE) %>%
  dplyr::select(-impact_order, -mutation_count) %>%
  tidyr::pivot_wider(
    names_from = Tumor_Sample_Barcode,
    values_from = Variant_Classification,
    values_fill = ""
  ) %>%
  tibble::column_to_rownames("Hugo_Symbol") %>%
  as.matrix()

# Ensure all top genes are represented
all_genes_df <- data.frame(Hugo_Symbol = top_genes)
mut_matrix <- all_genes_df %>%
  dplyr::left_join(as.data.frame(mut_matrix) %>% tibble::rownames_to_column("Hugo_Symbol"), 
                   by = "Hugo_Symbol") %>%
  dplyr::mutate(dplyr::across(dplyr::where(is.character), ~tidyr::replace_na(., ""))) %>%
  tibble::column_to_rownames("Hugo_Symbol") %>%
  as.matrix()

# Calculate mutation frequency for each GENE and order from highest to lowest
gene_mutation_freq <- rowSums(mut_matrix != "")


gene_order <- names(sort(gene_mutation_freq, decreasing = TRUE))

# Reorder the mutation matrix rows by gene mutation frequency
mut_matrix_ordered <- mut_matrix[gene_order, , drop = FALSE]




Clinical <-  read_excel("/mnt/8TB/Projects/PRECEDENCE/Anastasiia/input_data/Clinical_and_FMI_Data_Ireland_JR_finished.xlsx")

Clinical <- Clinical %>%
  dplyr::rename(
    TLO = `TLO presence based on mIHC (0:no, 1:yes)`,
    Duct = `small duct/large duct`
  )


Clinical <- Clinical %>%
  dplyr::rename(
    Tumor_Sample_Barcode = `PatID (RNAseq)`,
    Tu_morphology = `Tu_morphology (solid, disperced, mixed)`,
    OS_exact = `OS (months)`,
    Status = `Survival status (0:alive, 1:deceased, 9:unknown)`
  ) %>%
  left_join(STIM, by = "Tumor_Sample_Barcode")



Clinical <- Clinical %>%
  dplyr::mutate(
    Gender = ifelse(`Gender (0:f, 1:m)` == 1, "Male", "Female")
  )

##############################################################################

# 
# library(dplyr)
# 
# # Check variables
# table(Clinical$STIM_Classifier)
# table(Clinical$Status, useNA = "ifany")
# summary(Clinical$OS_exact)
# 
# # Median OS by STIM class using Kaplan-Meier estimate
# library(survival)
# 
# median_os_by_stim <- Clinical %>%
#   filter(
#     !is.na(STIM_Classifier),
#     !is.na(Status),
#     !is.na(OS_exact)
#   ) %>%
#   group_by(STIM_Classifier) %>%
#   do({
#     fit <- survfit(Surv(OS_exact, Status) ~ 1, data = .)
#     med <- summary(fit)$table["median"]
#     
#     data.frame(
#       n = nrow(.),
#       events = sum(.$Status == 1, na.rm = TRUE),
#       median_OS = as.numeric(med)
#     )
#   }) %>%
#   ungroup()
# 
# median_os_by_stim
# 
# 
# median_os_by_stim_ci <- Clinical %>%
#   filter(
#     !is.na(STIM_Classifier),
#     !is.na(Status),
#     !is.na(OS_exact)
#   ) %>%
#   group_by(STIM_Classifier) %>%
#   do({
#     fit <- survfit(Surv(OS_exact, Status) ~ 1, data = .)
#     tab <- summary(fit)$table
#     
#     data.frame(
#       n = nrow(.),
#       events = sum(.$Status == 1, na.rm = TRUE),
#       median_OS = as.numeric(tab["median"]),
#       lower_CI = as.numeric(tab["0.95LCL"]),
#       upper_CI = as.numeric(tab["0.95UCL"])
#     )
#   }) %>%
#   ungroup()
# 
# 
# library(writexl)
# 
# write_xlsx(
#   median_os_by_stim_ci,
#   path = "/mnt/8TB/Projects/PRECEDENCE/Anastasiia/code/TIGIT_paper/plots/median_os_by_stim_ci.xlsx"
# )

##############################################################################
# 3. Prepare Clinical Data Annotation and calculate mutation frequencies for SAMPLES
all_samples <- colnames(mut_matrix_ordered)

# clinical_anno <- Clinical %>%
#   dplyr::select(Tumor_Sample_Barcode, STIM_Classifier, Tu_morphology, Gender) %>%
#   dplyr::filter(Tumor_Sample_Barcode %in% all_samples) %>%
#   dplyr::mutate(
#     Tu_morphology = ifelse(Tu_morphology == "N.A.", "Unknown", Tu_morphology),
#     STIM_Classifier = ifelse(is.na(STIM_Classifier), "Unknown", STIM_Classifier)
#   )

clinical_anno <- Clinical %>%
  dplyr::select(Tumor_Sample_Barcode, STIM_Classifier, Gender) %>%
  dplyr::filter(Tumor_Sample_Barcode %in% all_samples) %>%
  dplyr::mutate(
    
    STIM_Classifier = ifelse(is.na(STIM_Classifier), "Unknown", STIM_Classifier)
  )


# Calculate mutation frequency for each SAMPLE
mutation_freq <- data.frame(
  Tumor_Sample_Barcode = colnames(mut_matrix_ordered),
  Mutation_Frequency = colSums(mut_matrix_ordered != "")
)

# Add mutation frequency to clinical data
clinical_anno <- clinical_anno %>%
  dplyr::left_join(mutation_freq, by = "Tumor_Sample_Barcode")

# Order samples within each STIM group by mutation frequency (descending)
clinical_anno_sorted <- clinical_anno %>%
  dplyr::arrange(STIM_Classifier, desc(Mutation_Frequency)) %>%
  tibble::column_to_rownames("Tumor_Sample_Barcode")

# Reorder the mutation matrix columns to match the sorted clinical data
sample_order <- rownames(clinical_anno_sorted)
mut_matrix_sorted <- mut_matrix_ordered[, sample_order, drop = FALSE]

# Get the STIM groups for the sorted matrix
stim_groups_sorted <- clinical_anno_sorted$STIM_Classifier

# Define colors for ALL possible values in your data
anno_colors <- list(
  STIM_Classifier = c(
    "Inflammatory Stroma" = "#ffd475",
    "Desert-like" = "#3a6cb5", 
    "Tumor Classical" = "#f27772",
    "Immune Classical" = "#b485bb",
    "Hepatic Stem-like" = "#50b95a",
    "Unknown" = "lightgray"
  ),
  
  # Tu_morphology = c(
  #   "stroma rich" = "#2c5c9d",
  #   "stroma poor" = "#c56126", 
  #   "mixed" = "#9b9d9f",
  #   "Unknown" = "lightgray"
  # ),
  
  Gender = c(
    "Male" = "#1f78b4",
    "Female" = "#e31a1c"
  )
)

top_annotation <- HeatmapAnnotation(
  df = clinical_anno_sorted %>% dplyr::select(-Mutation_Frequency), # Remove freq from annotation
  col = anno_colors,
  annotation_name_gp = gpar(fontsize = 16),
  annotation_legend_param = list(
    title_gp = gpar(fontsize = 16, fontface = "bold"),
    labels_gp = gpar(fontsize = 14)
  ),
  gap = unit(2, "mm"),
  simple_anno_size = unit(0.6, "cm")
)






# --- Keep only top 20 genes ---
mut_matrix_top30 <- mut_matrix_sorted[1:30, , drop = FALSE]

# --- Recalculate frequencies ---
gene_freq <- rowSums(mut_matrix_top30 != "") / ncol(mut_matrix_top30) * 100
gene_freq_labels <- paste0(round(gene_freq, 1), "%")

row_anno <- rowAnnotation(
  Frequency = anno_text(
    gene_freq_labels,
    gp = gpar(fontsize = 10),
    just = "right",
    location = 1
  )
)

# --- Build heatmap with the TOP20 matrix ---
main_heatmap <- row_anno + Heatmap(
  matrix = mut_matrix_top30,   # << important, use top20 matrix!
  name = "Mutation Types",
  col = vc_cols,
  rect_gp = gpar(col = "white", lwd = 1),
  row_title = "",
  row_title_gp = gpar(fontsize = 12),
  row_names_gp = gpar(fontsize = 12),
  column_title = "",
  column_title_gp = gpar(fontsize = 12),
  column_names_gp = gpar(fontsize = 0),
  show_column_names = FALSE,
  cluster_rows = FALSE,
  cluster_columns = FALSE,
  show_heatmap_legend = TRUE,
  heatmap_legend_param = list(
    title_gp = gpar(fontsize = 12, fontface = "bold"),
    labels_gp = gpar(fontsize = 12),
    ncol = 2,
    legend_direction = "horizontal"
  ),
  top_annotation = top_annotation,
  use_raster = FALSE,
  column_split = stim_groups_sorted,
  column_gap = unit(4, "mm"),
  border = TRUE,
  cluster_column_slices = FALSE
)




png("/mnt/8TB/Projects/PRECEDENCE/Anastasiia/code/TIGIT_paper/plots/fig1-oncoplot.png", units = 'in', res = 600,
    width = 11, height = 9)

# --- Draw ---
draw(
  main_heatmap,
  heatmap_legend_side = "bottom",
  annotation_legend_side = "bottom")

dev.off()


# 5. Draw the plot in EPS
postscript(
  '/mnt/8TB/Projects/PRECEDENCE/Anastasiia/code/TIGIT_paper/plots/fig1-oncoplot.eps',
  width = 11, height = 9, horizontal = FALSE, onefile = FALSE, paper = "special"
)

draw(
  main_heatmap,
  heatmap_legend_side = "bottom",      # mutation type legend
  annotation_legend_side = "bottom"    # annotation legends
)

dev.off()
#####################################################################################
#####################################################################################
#####################################################################################
#freq:
library(dplyr)


mut_df <- as.data.frame(mut_matrix_sorted)
mut_df$Alteration <- rownames(mut_matrix_sorted)

# Count how many patients have alteration (non-empty entries)
alter_counts <- mut_df %>%
  mutate(Freq = rowSums(mut_df[ , -ncol(mut_df)] != "")) %>%
  dplyr::select(Alteration, Freq)


n_patients <- ncol(mut_matrix_sorted)
alter_counts <- alter_counts %>%
  mutate(Percent = round(100 * Freq / n_patients, 1))
#####################################################################################
#####################################################################################
#####################################################################################

#1. Pathways

pathdb_file <- system.file("extdata", "oncogenic_sig_patwhays.tsv", package = "maftools")
stopifnot(file.exists(pathdb_file))

pathdb <- data.table::fread(pathdb_file)  # columns: Gene, Pathway (as in maftools source)
stopifnot(all(c("Gene","Pathway") %in% colnames(pathdb)))

# Clean pathway naming to match maftools plot labels (dots -> dashes)
pathdb[, Pathway := gsub("\\.", "-", Pathway)]

# Split: pathway -> genes
pw2genes <- split(pathdb$Gene, pathdb$Pathway)

## OPTIONAL: keep only pathways you saw in your maftools oncoplot output
keep_pw <- c("RTK-RAS","PI3K","TP53","NOTCH","WNT","Cell_Cycle","TGF-Beta","NRF2","MYC","Hippo")
pw2genes <- pw2genes[names(pw2genes) %in% keep_pw]



samples_heatmap <- colnames(mut_matrix_top30)  # safest: use exactly what is in the matrix

# make sure stim_groups_sorted is a named vector and aligned to column order
stim_groups_sorted <- clinical_anno_sorted[samples_heatmap, "STIM_Classifier", drop = TRUE]
stopifnot(!any(is.na(samples_heatmap)))
stopifnot(length(stim_groups_sorted) == length(samples_heatmap))
stopifnot(!any(is.na(stim_groups_sorted)))

#2. Main_heatmap

library(ComplexHeatmap)
library(circlize)
library(grid)

mut_matrix_top30 <- mut_matrix_sorted[1:30, , drop = FALSE]

gene_freq <- rowSums(mut_matrix_top30 != "") / ncol(mut_matrix_top30) * 100
gene_freq_labels <- paste0(round(gene_freq, 1), "%")

left_gene_freq <- rowAnnotation(
  Frequency = anno_text(
    gene_freq_labels,
    gp = gpar(fontsize = 10),
    just = "right",
    location = 1
  ),
  width = max_text_width(gene_freq_labels, gp = gpar(fontsize = 10)) + unit(2, "mm")
)

main_heatmap <- Heatmap(
  matrix = mut_matrix_top30,
  name = "Mutation Types",
  col = vc_cols,
  rect_gp = gpar(col = "white", lwd = 1),
  row_title = "",
  row_title_gp = gpar(fontsize = 12),
  row_names_gp = gpar(fontsize = 12),
  column_title = "",
  column_title_gp = gpar(fontsize = 12),
  show_column_names = FALSE,
  cluster_rows = FALSE,
  cluster_columns = FALSE,
  show_heatmap_legend = TRUE,
  heatmap_legend_param = list(
    title_gp = gpar(fontsize = 12, fontface = "bold"),
    labels_gp = gpar(fontsize = 12),
    ncol = 2,
    legend_direction = "horizontal"
  ),
  top_annotation = top_annotation,
  left_annotation = left_gene_freq,     # ✅ moved HERE (fixes %v% error)
  use_raster = FALSE,
  column_order = samples_heatmap,
  column_split = stim_groups_sorted,
  column_gap = unit(4, "mm"),
  border = TRUE,
  cluster_column_slices = FALSE
)


vc_nonSyn <- unique(c(
  "Missense_Mutation","Nonsense_Mutation","Splice_Site","In_Frame_Ins","In_Frame_Del",
  "Frame_Shift_Del","Frame_Shift_Ins","Nonstop_Mutation","Translation_Start_Site",
  "truncation","deletion","duplication","rearrangement","amplification","fusion","loss",
  "copy-number-alteration"
))

maf_dat <- maf_final[maf_final$Tumor_Sample_Barcode %in% samples_heatmap, , drop = FALSE]
maf_dat <- maf_dat[maf_dat$Variant_Classification %in% vc_nonSyn, , drop = FALSE]

denom_n <- length(samples_heatmap)

pw_names <- names(pw2genes)

pw_mat01 <- matrix(
  "No",
  nrow = length(pw_names),
  ncol = length(samples_heatmap),
  dimnames = list(pw_names, samples_heatmap)
)

pw_n_altered <- setNames(integer(length(pw_names)), pw_names)

for (pw in pw_names) {
  genes_pw <- unique(pw2genes[[pw]])
  genes_pw <- genes_pw[!is.na(genes_pw) & nzchar(genes_pw)]
  if (length(genes_pw) == 0) next
  
  hit_samples <- unique(maf_dat$Tumor_Sample_Barcode[maf_dat$Hugo_Symbol %in% genes_pw])
  hit_samples <- intersect(hit_samples, samples_heatmap)
  
  if (length(hit_samples) > 0) pw_mat01[pw, hit_samples] <- "Yes"
  pw_n_altered[pw] <- length(hit_samples)
}

pw_freq <- (pw_n_altered / denom_n) * 100
pw_freq_labels <- paste0(round(pw_freq, 1), "%")

## order pathways most -> least frequent
pw_freq <- (pw_n_altered / denom_n) * 100
pw_freq_labels_Names <- setNames(paste0(round(pw_freq, 1), "%"), names(pw_freq))
ord_pw <- order(pw_n_altered, decreasing = TRUE)
if (exists("topN")) ord_pw <- ord_pw[seq_len(min(topN, length(ord_pw)))]

pw_mat01 <- pw_mat01[ord_pw, , drop = FALSE]
pw_freq_labels_ordered <- pw_freq_labels_Names[rownames(pw_mat01)]

pw_freq_labels_ordered <- unname(pw_freq_labels_Names[rownames(pw_mat01)])



# show first 10
pw_freq_labels_ordered[1:10]

# show all values
pw_freq_labels_ordered

# or if you meant "all rows"
pw_freq_labels_ordered[seq_along(pw_freq_labels_ordered)]




pw_freq_labels <- pw_freq_labels_ordered

left_pw_freq <- rowAnnotation(
  ` ` = anno_text(
    pw_freq_labels,
    gp = gpar(fontsize = 10),
    just = "right",
    location = 1
  ),
  width = max_text_width(pw_freq_labels, gp = gpar(fontsize = 10)) + unit(2, "mm")
)

pw_heatmap <- Heatmap(
  pw_mat01,
  name = "Signalling pathways",
  col = c("No" = "grey80", "Yes" = "black"),
  rect_gp = gpar(col = "white", lwd = 1),
  show_row_names = TRUE,
  row_names_side = "right",
  row_names_gp = gpar(fontsize = 11),
  row_title = NULL,
  show_column_names = FALSE,
  cluster_rows = FALSE,
  cluster_columns = FALSE,
  column_order = samples_heatmap,
  column_split = stim_groups_sorted,
  cluster_column_slices = FALSE,
  border = TRUE,
  left_annotation = left_pw_freq,
  heatmap_height = unit(0.30 * 1.1, "cm") * nrow(pw_mat01),
  heatmap_legend_param = list(
    title = "Signalling\npathways",
    at = c("No", "Yes"),
    labels = c("No", "Yes"),
    title_gp  = gpar(fontsize = 12, fontface = "bold"),
    labels_gp = gpar(fontsize = 12)
  )
)

## -----------------------------
## 3) Combine vertically + draw (NOW WORKS)
## -----------------------------
ht_all <- main_heatmap %v% pw_heatmap

draw(
  ht_all,
  heatmap_legend_side = "bottom",
  annotation_legend_side = "bottom",
  merge_legend = TRUE
)









png("/mnt/8TB/Projects/PRECEDENCE/Anastasiia/code/TIGIT_paper/plots/fig1-oncoplot-pathways.png", units = 'in', res = 600,
    width = 11, height = 9)

draw(
  ht_all,
  heatmap_legend_side = "bottom",
  annotation_legend_side = "bottom",
  merge_legend = TRUE
)


dev.off()





postscript(
  '/mnt/8TB/Projects/PRECEDENCE/Anastasiia/code/TIGIT_paper/plots/fig1-oncoplot-pathways.eps',
  width = 11, height = 9, horizontal = FALSE, onefile = FALSE, paper = "special"
)

draw(
  ht_all,
  heatmap_legend_side = "bottom",
  annotation_legend_side = "bottom",
  merge_legend = TRUE
)


dev.off()
#################################################################################