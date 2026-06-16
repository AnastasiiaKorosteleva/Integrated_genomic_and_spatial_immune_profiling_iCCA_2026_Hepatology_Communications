
#import MAF
library(maftools)
laml <- read.maf(maf = maf_final, clinicalData = Clinical,
                 vc_nonSyn = c("Missense_Mutation", "Nonsense_Mutation", "Splice_Site", 
                               "In_Frame_Ins", "Frame_Shift_Del", "Splice_Site", "Missense_Mutation", "In_Frame_Del", "5'Flank", "Frame_Shift_Ins",
                               "truncation","deletion", "duplication", "rearrangement", "amplification", "fusion", "loss", "copy-number-alteration"))


##Fig1D
#oncoplot




png('/mnt/8TB/Projects/PRECEDENCE/Anastasiia/tmp/fig1.png', width = 20, height = 18, units = 'in', res = 300)

oncoplot(
  maf = laml, annoBorderCol = 'white',drawBox = TRUE, fontSize = 1.3, titleFontSize = 1.5, legendFontSize = 1.7, annotationFontSize = 1.7,
  top = 55, gene_mar = 18, barcode_mar = 18,
  drawColBar = FALSE, 
  clinicalFeatures = c("STIM_Classifier", "Tu_morphology", "TLO", "Duct", "Gender"),
  sortByAnnotation = TRUE,
  annotationColor = list(
    STIM_Classifier = c(
      "Inflammatory_Stroma" = "#ffd475",
      "Desert_like" = "#3a6cb5",
      "Tumor_Classical" = "#f27772",
      "Immune_Classical" = "#b485bb",
      "Hepatic_Stem_like" = "#50b95a"
    ),
    Tu_morphology = c(
      "stroma rich" = "#2c5c9d",
      "stroma poor" = "#c56126",
      "mixed" = "#9b9d9f"
    ),
    TLO = c(
      "0" = "#f0f0f0",
      "1" = "#2ca02c"
    ),
    Duct = c(
      "small" = "#b2df8a",
      "large" = "#1f78b4",
      "N.A." = "lightgray"
    ),
    Gender = c(
      "Male" = "#1f78b4",
      "Female" = "#e31a1c")))




manual_lines <- c(0.3225, 0.5, 0.623, 0.714)

for (x in manual_lines) {
  grid.lines(
    x = unit(c(x, x), "npc"),
    y = unit(c(0.284, 0.984), "npc"),  # Adjust y range to match oncoplot height
    gp = gpar(col = "black", lwd = 1.5, lty = "dashed")
  )
}

dev.off()














#supplementary
#pathways
#png("/mnt/8TB/Projects/PRECEDENCE/Anastasiia/plots/supp.png", width = 7, height = 7, units = 'in', res = 600)
oncoplot(maf = laml, pathways = "sigpw", gene_mar = 8, fontSize = 0.6, topPathways = 15, collapsePathway = TRUE, drawColBar = FALSE, cBioPortal = TRUE, titleText = "Altered Pathways")
#oncoplot(maf = laml, pathways = "sigpw", gene_mar = 8, fontSize = 0.6, topPathways = 5,clinicalFeatures =  "STIM_Classifier", sortByMutation = TRUE)

#dev.off()




#supplementary
#somaticInteractionsx
png("/mnt/8TB/Projects/PRECEDENCE/Anastasiia/code/TIGIT_paper/plots//Supp_somaticInteractions.png",width = 10, height = 10, units = "in", res = 300)
somaticInteractions(
  maf = laml,
  top = 45,
  pvalue = c(0.01, 0.05),
  leftMar = 9,
  topMar = 9,
  fontSize =1  # default is ~1.0 — increase for bigger text
)
dev.off()







#save as eps
setEPS()
postscript("/mnt/8TB/Projects/PRECEDENCE/Anastasiia/code/TIGIT_paper/plots/Supp_somaticInteractions.eps",
           width = 10, height = 10, horizontal = FALSE, onefile = FALSE, paper = "special")

somaticInteractions(
  maf = laml,
  top = 45,
  pvalue = c(0.01, 0.05),
  leftMar = 9,
  topMar = 9,
  fontSize =1)  # default is ~1.0 — increase for bigger text

dev.off()

