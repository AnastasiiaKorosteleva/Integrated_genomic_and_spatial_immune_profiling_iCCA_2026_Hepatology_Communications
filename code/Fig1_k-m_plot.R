library(grid)
library(readxl)
STIM_GSVA <- read_excel("/mnt/8TB/Projects/PRECEDENCE/Anastasiia/result_files/STIM_GSVA.xlsx")

table(STIM_GSVA$STIM_Class)
# Frequencies for all classes
prop.table(table(STIM_GSVA$STIM_Class))


STIM_GSVA$InflammationStatus <- ifelse(
  STIM_GSVA$STIM_Class %in% c("Immune_Classical", "Inflammatory_Stroma"),
  "inflamed",
  "non-inflamed")

# Count and frequency
table(STIM_GSVA$InflammationStatus)
prop.table(table(STIM_GSVA$InflammationStatus))
#################################################################################
##***  survival plot ***###
##################################################################################
library(survival)
library(survminer)
library(dplyr)
library(readxl)

# Load Clinical Data
Clinical <- read_excel("/mnt/8TB/Projects/PRECEDENCE/Anastasiia/input_data/Clinical_and_FMI_Data_Ireland_JR_finished.xlsx")

Clinical <- Clinical %>%
  dplyr::rename(OS.exact = `OS (months)`,
                status = `Survival status (0:alive, 1:deceased, 9:unknown)`,
                PatID = `PatID (RNAseq)`)


# Merge STIM cluster with clinical data
tmp.df <- merge(Clinical, STIM_GSVA, by.x="PatID", by.y="PatientID", all=TRUE)
#166 patients/164 with stim class

tmp.df <- tmp.df %>%
  dplyr::filter(!is.na(OS.exact), status %in% c(0, 1))

dim(tmp.df)

tmp.df$STIM_Class <- dplyr::recode(
  tmp.df$STIM_Class,
  "Inflammatory_Stroma" = "Inflammatory Stroma",
  "Desert_like" = "Desert-like",
  "Immune_Classical" = "Immune Classical",
  "Hepatic_Stem_like" = "Hepatic Stem-like",
  "Tumor_Classical" = "Tumor Classical"
)


unique(tmp.df$STIM_Class)

#138 patients with OS
# Fit survival model
suv.fit <- survfit(Surv(OS.exact, status) ~ STIM_Class, data = tmp.df)
survdiff.test <- survdiff(Surv(OS.exact, status) ~ STIM_Class, data = tmp.df)

# Calculate the correct p-value from the survdiff object
pval <- 1 - pchisq(survdiff.test$chisq, length(survdiff.test$n)-1)


#################################################################################
#################################################################################

library(survival)
library(survminer)
library(ggplot2)

Clrs_strata <- c(
  "STIM_Class=Tumor Classical"     = "#f27772", 
  "STIM_Class=Inflammatory Stroma" = "#ffd475",
  "STIM_Class=Immune Classical"    = "#b485bb",
  "STIM_Class=Hepatic Stem-like"   = "#50b95a",
  "STIM_Class=Desert-like"         = "#3a6cb5")


km <- ggsurvplot(
  suv.fit,
  data = tmp.df,
  risk.table = TRUE,
  legend = "none",
  palette = Clrs_strata,
  censor.shape = 10,
  censor.size = 2,
  xlim = c(0, 150),
  break.time.by = 50,
  ggtheme = theme_bw(base_size = 16),
  risk.table.height = 0.25,
  risk.table.y.text = TRUE,
  risk.table.y.text.col = TRUE)




km







# Save to PNG
png("/mnt/8TB/Projects/PRECEDENCE/Anastasiia/code/TIGIT_paper/plots/fig1-survival.png", 
    width = 9, height = 8, units = "in", res = 600) 
km
dev.off()




# Save to EPS (Vector format for publications)
postscript("/mnt/8TB/Projects/PRECEDENCE/Anastasiia/code/TIGIT_paper/plots/fig1-survival.eps", 
           horizontal = FALSE, onefile = FALSE, paper = "special",
           width = 9, height = 8)
km
dev.off()


