#produce STIM classes based on ssgsea method
library(readxl)
library(dplyr)
library(GSVA)


#1. Read STIM DEGs
NIHMS1911147_supplement <- read_excel("input_data/NIHMS1911147-supplement-Supplemental_tables (4).xlsx",  sheet = "Suppl. Table S5", col_names = FALSE)
NIHMS1911147_supplement <- NIHMS1911147_supplement[-1, ]
colnames(NIHMS1911147_supplement) <- NIHMS1911147_supplement[1, ]
NIHMS1911147_supplement <- as.data.frame(NIHMS1911147_supplement)
NIHMS1911147_supplement <- NIHMS1911147_supplement[-1, ]


# Get genes for each class
Immune_Classical <- NIHMS1911147_supplement$`Gene ID`[NIHMS1911147_supplement$`5 STIM clusters` == "Immune Classical"]
Inflammatory_Stroma <- NIHMS1911147_supplement$`Gene ID`[NIHMS1911147_supplement$`5 STIM clusters` == "Inflammatory Stroma"]
Hepatic_Stem_like <- NIHMS1911147_supplement$`Gene ID`[NIHMS1911147_supplement$`5 STIM clusters` == "Hepati Stem-like"]
Tumor_Classical <- NIHMS1911147_supplement$`Gene ID`[NIHMS1911147_supplement$`5 STIM clusters` == "Tumor Classical"]
Desert_like <- NIHMS1911147_supplement$`Gene ID`[NIHMS1911147_supplement$`5 STIM clusters` == "Desert-like"]

gene_set_collection <- list(
  Immune_Classical = Immune_Classical,
  Inflammatory_Stroma = Inflammatory_Stroma,
  Hepatic_Stem_like = Hepatic_Stem_like,
  Tumor_Classical = Tumor_Classical,
  Desert_like = Desert_like)

#2. Read Hanover data
raw_counts <- readRDS("/mnt/8TB/Projects/PRECEDENCE/Anastasiia/input_data/all.patients.raw.gene.counts.Rds")

#apply the filter from tutorial
#https://bioconductor.org/packages/devel/bioc/vignettes/DESeq2/inst/doc/DESeq2.html#pre-filtering


# Apply DESeq2 normalization
library(DESeq2)
dds <- DESeqDataSetFromMatrix(
  countData = raw_counts,
  colData = DataFrame(row.names = colnames(raw_counts)),  # dummy metadata if none
  design = ~1  )

dds <- estimateSizeFactors(dds)

smallestGroupSize <- 3
keep <- rowSums(counts(dds) >= 10) >= smallestGroupSize
dds <- dds[keep,]


normalized_counts <- counts(dds, normalized = TRUE)

# Apply log2 transformation
normalized_mRNA <- log2(normalized_counts + 1)



#3. Perform ssGSEA to assign STIM class to each patient
gbmPar <- gsvaParam(normalized_mRNA, gene_set_collection)
gsva_results_STIM <- gsva(gbmPar)
stim_class <- apply(gsva_results_STIM, 2, function(x) names(which.max(x)))

stim_df <- data.frame(PatientID = names(stim_class), STIM_Class = stim_class)
write.xlsx(stim_df, file = "/mnt/8TB/Projects/PRECEDENCE/Anastasiia/result_files/STIM_GSVA.xlsx", row.names = FALSE)



