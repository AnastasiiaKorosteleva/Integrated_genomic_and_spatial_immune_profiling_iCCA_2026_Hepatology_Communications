
# Load libraries
library(readxl)
library(dplyr)
library(tidyr)
library(purrr)

################################################################################
maf_final <- readRDS("/mnt/8TB/Projects/PRECEDENCE/Anastasiia/result_files/maf_final.rds")

STIM_GSVA <- read_excel("/mnt/8TB/Projects/PRECEDENCE/Anastasiia/result_files/STIM_GSVA.xlsx")

STIM <- STIM_GSVA


STIM <- STIM %>%
  dplyr::rename(Tumor_Sample_Barcode = PatientID, 
                STIM_Classifier = STIM_Class)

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
  dplyr:: mutate(
    Gender = ifelse(`Gender (0:f, 1:m)` == 1, "Male", "Female")
  )

################################################################################
#sample check

clinical_non_na <- Clinical %>%
  filter(!is.na(STIM_Classifier))

nrow(clinical_non_na)
#139 has STIM value based on ssgsea

stim_samples <- clinical_non_na$Tumor_Sample_Barcode
head(stim_samples) 

non_common_samples <- setdiff(maf_final$Tumor_Sample_Barcode, stim_samples)

length(unique(maf_final$Tumor_Sample_Barcode))
maf_final %>% 
  filter(Tumor_Sample_Barcode == "ORD-1754285")

maf_final <- maf_final %>%
  filter(Tumor_Sample_Barcode != "ORD-1754285")

#delete "ORD-1754285", as it has no seq
################################################################################


#import MAF
library(maftools)
laml <- read.maf(maf = maf_final, clinicalData = Clinical,
                 vc_nonSyn = c("Missense_Mutation", "Nonsense_Mutation", "Splice_Site", 
                               "In_Frame_Ins", "Frame_Shift_Del", "Splice_Site", "Missense_Mutation", "In_Frame_Del", "5'Flank", "Frame_Shift_Ins",
                               "truncation","deletion", "duplication", "rearrangement", "amplification", "fusion", "loss", "copy-number-alteration"))





#png("/mnt/8TB/Projects/PRECEDENCE/Anastasiia/tmp/pathways.png", width = 10, height = 7, units = 'in', res = 300)

oncoplot(
  maf = laml,
  pathways = "sigpw", topPathways = 5, collapsePathway = TRUE, titleText = "Altered Pathways", 
  
  annoBorderCol = 'white',drawBox = TRUE, 
  fontSize = 0.9, titleFontSize = 1.2, legendFontSize = 1.7, annotationFontSize = 1.7,
  gene_mar = 12, drawRowBar = FALSE,
  barcode_mar = 18, drawColBar = FALSE, 
  clinicalFeatures = "STIM_Classifier",
  sortByAnnotation = TRUE,
  annotationColor = list(
    STIM_Classifier = c(
      "Inflammatory_Stroma" = "#ffd475",
      "Desert_like" = "#3a6cb5",
      "Tumor_Classical" = "#f27772",
      "Immune_Classical" = "#b485bb",
      "Hepatic_Stem_like" = "#50b95a")))


manual_lines <- c(0.23, 0.542,  0.665, 0.757)

for (x in manual_lines) {
  grid.lines(
    x = unit(c(x, x), "npc"),
    y = unit(c(0.28, 0.95), "npc"),  # Adjust y range to match oncoplot height
    gp = gpar(col = "black", lwd = 1.5, lty = "dashed")
  )
}



dev.off()




# Set up EPS device
postscript("/mnt/8TB/Projects/PRECEDENCE/Anastasiia/code/TIGIT_paper/plots/fig1_supp_pathways.eps", 
           width = 10, height = 7, 
           horizontal = FALSE, onefile = FALSE, 
           paper = "special", colormodel = "rgb")

oncoplot(
  maf = laml,
  pathways = "sigpw", topPathways = 15, collapsePathway = TRUE, titleText = "Altered Pathways", 
  
  annoBorderCol = 'white', drawBox = TRUE, 
  fontSize = 0.9, titleFontSize = 1.2, legendFontSize = 1.7, annotationFontSize = 1.7,
  gene_mar = 12, drawRowBar = FALSE,
  barcode_mar = 18, drawColBar = FALSE, 
  clinicalFeatures = "STIM_Classifier",
  sortByAnnotation = TRUE,
  annotationColor = list(
    STIM_Classifier = c(
      "Inflammatory_Stroma" = "#ffd475",
      "Desert_like" = "#3a6cb5",
      "Tumor_Classical" = "#f27772",
      "Immune_Classical" = "#b485bb",
      "Hepatic_Stem_like" = "#50b95a")))

manual_lines <- c(0.363, 0.542, 0.665, 0.757)

for (x in manual_lines) {
  grid.lines(
    x = unit(c(x, x), "npc"),
    y = unit(c(0.28, 0.95), "npc"),  # Adjust y range to match oncoplot height
    gp = gpar(col = "black", lwd = 1.5, lty = "dashed")
  )
}

dev.off()
#################################################################################

# 1. Input mutation and STIM class data
mutations <- maf_final %>% dplyr::select(Tumor_Sample_Barcode, Hugo_Symbol)
stim_classes <- STIM %>% dplyr::select(Tumor_Sample_Barcode, STIM_Classifier)

# 2. Define Sanchez-Vega pathway sheet names
pathway_sheets <- c("Cell Cycle", "HIPPO", "MYC", "NOTCH", "NRF2", 
                    "PI3K", "TGF-Beta", "RTK RAS", "TP53", "WNT")

# 3. Read genes from each pathway into a named list
pathways_list <- set_names(pathway_sheets) %>%
  map(~ read_excel("input_data/1-s2.0-S0092867418303593-mmc3.xlsx", sheet = .x)[[1]] %>% unique())

# 4. For each pathway, create a TRUE/FALSE vector per patient
pathway_patient_flags <- map_dfc(pathways_list, function(genes) {
  patients_with_mutation <- mutations %>%
    filter(Hugo_Symbol %in% genes) %>%
    distinct(Tumor_Sample_Barcode) %>%
    mutate(mutated = TRUE)
  
  # Join to all patients and fill missing with FALSE
  stim_classes %>%
    distinct(Tumor_Sample_Barcode) %>%
    left_join(patients_with_mutation, by = "Tumor_Sample_Barcode") %>%
    mutate(mutated = ifelse(is.na(mutated), FALSE, mutated)) %>%
    arrange(Tumor_Sample_Barcode) %>%
    pull(mutated)
}) %>% set_names(names(pathways_list))


# 5. Get unique patient list
patient_ids <- stim_classes %>%
  distinct(Tumor_Sample_Barcode) %>%
  arrange(Tumor_Sample_Barcode)

# 6. Combine: patient + pathway status
pathway_matrix <- bind_cols(patient_ids, pathway_patient_flags)

# 7. Add STIM classification
pathway_matrix <- left_join(pathway_matrix, stim_classes, by = "Tumor_Sample_Barcode")

# View output
head(pathway_matrix)



# Define your STIM classes and pathway columns
stim_classes_list <- unique(pathway_matrix$STIM_Classifier)
pathway_cols <- setdiff(colnames(pathway_matrix), c("Tumor_Sample_Barcode", "STIM_Classifier"))

# Fisher test function (corrected)
fisher_pathway_stim <- function(pathway, stim_class, data) {
  data <- data %>%
    mutate(
      in_class = STIM_Classifier == stim_class,
      mutated = data[[pathway]]  # correct dynamic column access
    )
  
  # Build 2x2 contingency table
  contingency <- table(data$in_class, data$mutated)
  
  if (all(dim(contingency) == c(2, 2))) {
    ft <- fisher.test(contingency)
    tibble(
      Pathway = pathway,
      STIM_Class = stim_class,
      p_value = ft$p.value,
      OR = as.numeric(ft$estimate),
      in_class_mut = contingency["TRUE", "TRUE"],
      in_class_total = sum(contingency["TRUE", ]),
      other_mut = contingency["FALSE", "TRUE"],
      other_total = sum(contingency["FALSE", ])
    )
  } else {
    tibble(
      Pathway = pathway,
      STIM_Class = stim_class,
      p_value = NA,
      OR = NA,
      in_class_mut = NA,
      in_class_total = NA,
      other_mut = NA,
      other_total = NA
    )
  }
}

# Run Fisher test for all pathway x STIM combinations
fisher_pathway_results <- map_dfr(pathway_cols, function(pathway) {
  map_dfr(stim_classes_list, function(stim) {
    fisher_pathway_stim(pathway, stim, pathway_matrix)
  })
})

# Adjust p-values
fisher_pathway_results <- fisher_pathway_results %>%
  mutate(
    adj_p = p.adjust(p_value, method = "BH"),
    perc_in_class = round(100 * in_class_mut / in_class_total, 1),
    perc_other = round(100 * other_mut / other_total, 1)
  ) %>%
  arrange(adj_p)

# Filter significant results
significant_pathway_results <- fisher_pathway_results %>%
  filter(!is.na(p_value) & p_value < 0.05)

# View

significant_pathway_results$OR <- NULL
significant_pathway_results$in_class_mut <- NULL
significant_pathway_results$in_class_total <- NULL
significant_pathway_results$other_mut <- NULL
significant_pathway_results$other_total <- NULL
significant_pathway_results$adj_p <- NULL

View(significant_pathway_results)

