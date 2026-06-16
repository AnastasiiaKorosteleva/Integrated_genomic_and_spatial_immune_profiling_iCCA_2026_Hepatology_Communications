library(dplyr)
library(readxl)

panel_two_raw=readRDS("/mnt/8TB/Projects/PRECEDENCE/Anastasiia/input_data/panel_two_raw_data.Rds")

dim(panel_two_raw)
colnames(panel_two_raw)

info.df=read_excel("/mnt/8TB/Projects/PRECEDENCE/Anastasiia/input_data/Clinical_and_FMI_Data_Ireland_JR_finished.xlsx")
colnames(info.df)
col.exp=colnames(info.df)
colnames(info.df)=c("PatID", "FMI_Order_ID", "mIHC_Slide_ID", "TLO","Tu_morphology", "duct.size","Gender",
                    "Age","diagnosis.stage","histological.grading","status","OS.days","OS.exact")
str(info.df)

#log2 transform 
full_table <- panel_two_raw[, -c(1:3,5)] %>%
  dplyr::mutate(across(- `PatID (extern for sequencing)`, as.numeric)) %>%
  dplyr::mutate(across(- `PatID (extern for sequencing)`, ~log2(. + 1))) %>%
  dplyr::rename(PatID=`PatID (extern for sequencing)`) %>%
  dplyr::select(!contains("Liver"))
dim(full_table) # 141 sampels  73 features

info.df = info.df %>%
 dplyr:: arrange(PatID)
all(full_table$`PatID (extern for sequencing)`==info.df$PatID)

#################################################################################
##** survival analysis **## 
####*** HR forest plot ****###
#################################################################################

suv.df=info.df[, c("OS.exact", "status", "PatID")]

data.type="panel_two_density_log2_transformed"
library(survival)
library(forestplot)   
library(dplyr)
library(survminer)

other.vbs=c("PatID", "OS.exact", "status")

cell.km.df=merge(full_table, suv.df, by="PatID") %>%
  relocate(all_of(other.vbs))
colnames(cell.km.df)
(cell.density.names=setdiff(colnames(cell.km.df), other.vbs))

input.type="log2.transformed"

colnames(cell.km.df)=c(other.vbs, paste("Col.", c(1:length(cell.density.names)), sep=""))
(new.names=paste("Col.", c(1:length(cell.density.names)), sep=""))

Hazard.Ratio.95.CI=vector()
P.Value.org=vector()
X=vector()
X.1=vector()
X.2=vector()
for (vb in new.names) {
  tmp.df=cell.km.df[, c("OS.exact", "status", vb)] %>% filter(complete.cases(.))
  cox.model=coxph(Surv(tmp.df$OS.exact, tmp.df$status) ~ tmp.df[, vb])
  HR=summary(cox.model)$coefficients[, "exp(coef)"]
  HR.CI=exp(confint(cox.model))
  X[vb]=HR
  X.1[vb]=HR.CI[1]
  X.2[vb]=HR.CI[2]
  P.Value.org[vb]=summary(cox.model)$coefficients[, "Pr(>|z|)"]
  Hazard.Ratio.95.CI[[vb]]=paste0(round(HR,2), "(", round(HR.CI[1],2), "-", round(HR.CI[2],2), ")", sep="")
}  
# adjust p-values 
P.Value_adj=round(p.adjust(P.Value.org, method = "BH"),3)
P.Value=P.Value.org


method="Best cutoff"
cutoff.value=vector()
log.rank.pvalue.org=vector()
High.HR=vector()
for (vb in new.names) {
  vb.df=cell.km.df[, c("OS.exact", "status", vb)] %>% filter(complete.cases(.))
  res.cut=surv_cutpoint(vb.df, time = "OS.exact", event = "status", variables=vb)
  res.cat=surv_categorize(res.cut) # Categorize variables
  
  ## names have been changed. 
  
  tmp.df=res.cat[, c("OS.exact", "status", vb)]
  tmp.df[, vb]=factor(tmp.df[, vb], levels = c("low", "high"))
  tmp.df[,vb]=relevel(tmp.df[,vb], ref = "low") 
  
  survdiff.test=survdiff(Surv(tmp.df$OS.exact, tmp.df$status) ~ tmp.df[, vb])
  suv.fit=survfit(Surv(tmp.df$OS.exact, tmp.df$status) ~ tmp.df[, vb])
  cox.model=coxph(Surv(tmp.df$OS.exact, tmp.df$status) ~ tmp.df[, vb])
  cutoff.value[vb]=ifelse(input.type=="proportion", 
                          paste(round(as.numeric(res.cut$cutpoint["cutpoint"]), 3), "%", sep=""), 
                          round(as.numeric(res.cut$cutpoint["cutpoint"]), 3))
  log.rank.pvalue.org[vb]=survdiff.test$pvalue
  High.HR[vb]=round(summary(cox.model)$coefficients[, "exp(coef)"],2)
}
# adjust p-values
log.rank.pvalue_adj=sprintf("%.4f", p.adjust(log.rank.pvalue.org, method="BH"))


cell.types=c("Total_cells", "CD34+", "AE13+", "AE13+/TIGIT+", "CD3+", "CD3+/TIGIT-/PD1-/LAG3-/CTLA4-/FOXP3-", 
             "CD3+/FOXP3+", "CD3+/FOXP3+/TIGIT+", "CD3+/TIGIT+/PD1-/LAG3-/CTLA4-/FOXP3-", 
             "CD3+/TIGIT-/PD1+/LAG3-/CTLA4-/FOXP3-", "CD3+/TIGIT-/PD1-/LAG3+/CTLA4-/FOXP3-",
             "CD3+/TIGIT-/PD1-/LAG3-/CTLA4+/FOXP3-", "CD3+/TIGIT+/PD1+/LAG3-",
             "CD3+/TIGIT+/PD1-/LAG3+", "CD3+/TIGIT-/PD1+/LAG3+", 
             "CD3-/AE13-/CD34-", "CD3-/AE13-/CD34-/TIGIT+", "CD3-/AE13-/CD34-/CTLA4+")
length(cell.types)
positions=c("Total","Core","Stroma","Margin")

# Create the final dataframe including the adjusted p-value
HR.df.forestplot_panel_two <- tibble(
  Cell.Type = rep(cell.types, 4),
  cell.pos = rep(c("Total", "Core", "Stroma", "Margin"), each = length(cell.types)),
  Hazard.Ratio.95.CI = Hazard.Ratio.95.CI,
  P.Value = P.Value,
  P.Value_adj = P.Value_adj,  # Adding adjusted p-value
  mean = X,
  lower = X.1,
  upper = X.2,
  Cutoff.value = cutoff.value,
  Logrank.pvalue_adj = log.rank.pvalue_adj,
  High.group.HR = High.HR
) %>% print(n = Inf)


significant_HR_panel_two <- HR.df.forestplot_panel_two %>% filter(P.Value < 0.05)


significant_HR_panel_two <- significant_HR_panel_two %>%
  filter(cell.pos != "Total")
#View(significant_HR_panel_two)

#################################################################################
# panel one
#################################################################################

merged_data <- readRDS("/mnt/8TB/Projects/PRECEDENCE/Anastasiia/processed_data/panel_one_log2.rds")

info.df=read_excel("/mnt/8TB/Projects/PRECEDENCE/Anastasiia/input_data/Clinical_and_FMI_Data_Ireland_JR_finished.xlsx")

colnames(info.df)=c("PatID", "FMI_ID",  "mIHC_Slide_ID", "TLO", 
                    "Tu_morphology", "duct.size",
                    
                    "Gender", "Age", 
                    
                    "diagnosis.stage",  "histological.grading",
                    
                    "status", "OS.days",
                    "OS.exact" )

info.df$PatID <- NULL
info.df$FMI_ID <- NULL

colnames(info.df)[colnames(info.df) == "mIHC_Slide_ID"] <- "PatID"
colnames(merged_data)[colnames(merged_data) == "Stroma-Average of Immune cells"] <- "Immune cells"

################################################################################
##** survival analysis **## 
####*** HR forest plot ****###
################################################################################

suv.df=info.df[, c("OS.exact", "status", "PatID")]

data.type="panel_one_density_log2_transformed"
library(survival)
library(forestplot)   
library(dplyr)
library(survminer)

other.vbs=c("PatID", "OS.exact", "status")

cell.km.df=merge(merged_data, suv.df, by="PatID") %>%
  relocate(all_of(other.vbs))
colnames(cell.km.df)
(cell.density.names=setdiff(colnames(cell.km.df), other.vbs))

input.type="log2.transformed"

colnames(cell.km.df)=c(other.vbs, paste("Col.", c(1:length(cell.density.names)), sep=""))
(new.names=paste("Col.", c(1:length(cell.density.names)), sep=""))

Hazard.Ratio.95.CI=vector()
P.Value.org=vector()
X=vector()
X.1=vector()
X.2=vector()
for (vb in new.names) {
  tmp.df=cell.km.df[, c("OS.exact", "status", vb)] %>% filter(complete.cases(.))
  cox.model=coxph(Surv(tmp.df$OS.exact, tmp.df$status) ~ tmp.df[, vb])
  HR=summary(cox.model)$coefficients[, "exp(coef)"]
  HR.CI=exp(confint(cox.model))
  X[vb]=HR
  X.1[vb]=HR.CI[1]
  X.2[vb]=HR.CI[2]
  P.Value.org[vb]=summary(cox.model)$coefficients[, "Pr(>|z|)"]
  Hazard.Ratio.95.CI[[vb]]=paste0(round(HR,2), "(", round(HR.CI[1],2), "-", round(HR.CI[2],2), ")", sep="")
}  



# adjust p-values 
P.Value_adj=round(p.adjust(P.Value.org, method = "BH"),3)
P.Value=P.Value.org


method="Best cutoff"
cutoff.value=vector()
log.rank.pvalue.org=vector()
High.HR=vector()
for (vb in new.names) {
  vb.df=cell.km.df[, c("OS.exact", "status", vb)] %>% filter(complete.cases(.))
  res.cut=surv_cutpoint(vb.df, time = "OS.exact", event = "status", variables=vb)
  res.cat=surv_categorize(res.cut) # Categorize variables
  
  ## names have been changed. 
  
  tmp.df=res.cat[, c("OS.exact", "status", vb)]
  tmp.df[, vb]=factor(tmp.df[, vb], levels = c("low", "high"))
  tmp.df[,vb]=relevel(tmp.df[,vb], ref = "low") 
  
  survdiff.test=survdiff(Surv(tmp.df$OS.exact, tmp.df$status) ~ tmp.df[, vb])
  suv.fit=survfit(Surv(tmp.df$OS.exact, tmp.df$status) ~ tmp.df[, vb])
  cox.model=coxph(Surv(tmp.df$OS.exact, tmp.df$status) ~ tmp.df[, vb])
  cutoff.value[vb]=ifelse(input.type=="proportion", 
                          paste(round(as.numeric(res.cut$cutpoint["cutpoint"]), 3), "%", sep=""), 
                          round(as.numeric(res.cut$cutpoint["cutpoint"]), 3))
  log.rank.pvalue.org[vb]=survdiff.test$pvalue
  High.HR[vb]=round(summary(cox.model)$coefficients[, "exp(coef)"],2)
}
# adjust p-values
log.rank.pvalue_adj=sprintf("%.4f", p.adjust(log.rank.pvalue.org, method="BH"))


cell.types=c("Total Cells","Total PDL1", "AE1_3+", "AE1_3+/PDL1+", "Immune cells",
             "PDL1 pos IC", "CD4+", "CD4+/PDL1+", "CD8+",
             "CD8+/PDL1+", "CD20+", "CD20+/PDL1+", "CD68+", 
             "CD68+/PDL1+", "Other", "PDL1+/Other"   
)
length(cell.types)
positions=c("Core","Stroma","Margin")

# Create the final dataframe including the adjusted p-value
HR.df.forestplot_panel_one <- tibble(
  Cell.Type = rep(cell.types, 3),
  cell.pos = rep(c("Core", "Stroma", "Margin"), each = length(cell.types)),
  Hazard.Ratio.95.CI = Hazard.Ratio.95.CI,
  P.Value = P.Value,
  P.Value_adj = P.Value_adj,  # Adding adjusted p-value
  mean = X,
  lower = X.1,
  upper = X.2,
  Cutoff.value = cutoff.value,
  Logrank.pvalue_adj = log.rank.pvalue_adj,
  High.group.HR = High.HR
) %>% print(n = Inf)

significant_HR_panel_one <- HR.df.forestplot_panel_one %>% filter(P.Value < 0.05)
#View(significant_HR_panel_one)
################################################################################
significant_HR <- rbind(significant_HR_panel_one, significant_HR_panel_two)
significant_HR$P.Value <- sprintf("%.3f", significant_HR$P.Value)
significant_HR <- significant_HR[significant_HR$cell.pos != "Total", ]


################################################################################
#forest plot
################################################################################
#Fig4A

library(forestplot)

# Order by Hazard Ratio
significant_HR <- significant_HR[order(significant_HR$Hazard.Ratio.95.CI), ]


# Create the forest plot
significant_HR.df.forestplot.plot <- significant_HR |> 
  forestplot(labeltext = c(Cell.Type, cell.pos, P.Value, Hazard.Ratio.95.CI, 
                           P.Value_adj),
             graph.pos = 4,
             boxsize = 0.4,
             lineheight = unit(8, 'mm'),
             colgap = unit(0.2, "mm"),
             zero = 1,
             clip = c(0.4, 1.7),
             xlab = "Hazard Ratio (95% CI)") |> 
  fp_add_header(
    Cell.Type = "Cell type",   
    cell.pos = "Cell Pos   ",
    P.Value = "PVal", 
    Hazard.Ratio.95.CI = "HR (95% CI)   ",
    P.Value_adj = "Adj_PVal"  
  ) |>  
  fp_set_style(box = "royalblue",
               line = "darkblue",
               summary = "royalblue") |> 
  fp_set_zebra_style("#F0F0F0", "white")

#png("/mnt/8TB/Projects/PRECEDENCE/Anastasiia/plots/Fig4A.png", width = 9, height = 4, units = "in", res = 300)
#significant_HR.df.forestplot.plot
#dev.off()

#Fig4B, Fig4C
Merged_Tumor_Data <- readRDS("/mnt/8TB/Projects/PRECEDENCE/Anastasiia/processed_data/panel_two-segmented_log2.rds")

zero_fraction <- colMeans(Merged_Tumor_Data == 0, na.rm = TRUE)
Merged_Tumor_Data <- Merged_Tumor_Data[, zero_fraction <= 0.8]

dim(Merged_Tumor_Data)
info.df=read_excel("/mnt/8TB/Projects/PRECEDENCE/Anastasiia/input_data/Clinical_and_FMI_Data_Ireland_JR_finished.xlsx")
col.exp=colnames(info.df)
colnames(info.df)=c("PatID","FMI", "mIHC_Slide_ID", "TLO","Tu_morphology", "duct.size","Gender",
                    "Age","diagnosis.stage","histological.grading","status","OS.days","OS.exact")

info.df$FMI <- NULL
info.df$mIHC_Slide_ID <- NULL
info.df$TLO <- NULL
info.df$Tu_morphology <- NULL
info.df$duct.size <- NULL
info.df$Gender <- NULL
info.df$Age <- NULL
info.df$diagnosis.stage <- NULL
info.df$histological.grading <- NULL
info.df$OS.days<- NULL


info.df <- info.df %>%
 dplyr:: filter(status %in% c(0, 1))

common_patients <- intersect(Merged_Tumor_Data$PatID, info.df$PatID)
Merged_Tumor_Data <- Merged_Tumor_Data[Merged_Tumor_Data$PatID %in% common_patients, ]
info.df <- info.df[info.df$PatID %in% common_patients, ]
Merged_Tumor_Data <- Merged_Tumor_Data[order(Merged_Tumor_Data$PatID), ]
info.df <- info.df[order(info.df$PatID), ]
identical(Merged_Tumor_Data$PatID, info.df$PatID)


# km_analysis median separation
cell.density.names <- colnames(Merged_Tumor_Data)[-1]

km_results <- data.frame(Feature = character(), P.Value = numeric(), stringsAsFactors = FALSE)

for (feature_name in cell.density.names) {
  feature_values <- Merged_Tumor_Data[[feature_name]]
  OS_times <- info.df$OS.exact
  event_status <- info.df$status
  km_data <- data.frame(OS.exact = OS_times, status = event_status, feature = feature_values)
  km_data <- km_data[complete.cases(km_data), ]  
  median_cutoff <- median(km_data$feature, na.rm = TRUE)
  km_data$Feature_Group <- ifelse(km_data$feature > median_cutoff, "High", "Low")
  surv_obj <- Surv(time = km_data$OS.exact, event = km_data$status)
  fit <- survfit(surv_obj ~ Feature_Group, data = km_data)
  surv_diff <- survdiff(surv_obj ~ Feature_Group, data = km_data)
  p_value <- 1 - pchisq(surv_diff$chisq, df = length(surv_diff$n) - 1)
  km_results <- rbind(km_results, data.frame(Feature = feature_name, P.Value = p_value))}
#km_results$P.Value_adj <- p.adjust(km_results$P.Value, method = "BH")
significant_features <- km_results[km_results$P.Value < 0.05, ]
dim(significant_features)

################################################################################
#k-m plot
################################################################################


library(survival)
library(survminer)
library(dplyr)

ggsurvplot_Fig4B <- function(feature_name) {
  df <- Merged_Tumor_Data %>%
    dplyr::select(PatID, value = all_of(feature_name)) %>%
    dplyr::left_join(info.df %>% dplyr::select(PatID, OS = OS.exact, status), by = "PatID") %>%
    dplyr::filter(!is.na(value), !is.na(OS), !is.na(status), status %in% c(0, 1)) %>%
    dplyr::mutate(group = ifelse(value > median(value, na.rm = TRUE), "High", "Low"))
  
  fit <- survfit(Surv(OS, status) ~ group, data = df)
  
  ggsurvplot(
    fit,
    data = df,
    risk.table = TRUE,
    pval = TRUE,
    pval.coord = c(130, 0.95),
   #palette = c("#D55E00", "#0072B2"),
    title = "CD3+/TIGIT+/PD1-/LAG3-/CTLA4- /CD3+",
    xlab = "Time (months)",
    ylab = "Survival Probability",
    legend.title = "",
   legend.labs = c("High", "Low"),
    ggtheme = theme_minimal() +
      theme(plot.title = element_text(size = 8, face = "bold", hjust = 0)))}






png("/mnt/8TB/Projects/PRECEDENCE/Anastasiia/code/TIGIT_paper/plots/Fig3_D.png", width = 5, height = 5, units = 'in', res = 300)
ggsurvplot_Fig4B(significant_features$Feature[7])
dev.off()


setEPS()
postscript("/mnt/8TB/Projects/PRECEDENCE/Anastasiia/code/TIGIT_paper/plots/Fig3_D.eps", 
           width = 5.2, height = 5, horizontal = FALSE, onefile = FALSE, paper = "special")
ggsurvplot_Fig4B(significant_features$Feature[7])
dev.off()


###############################################################################
###############################################################################
ggsurvplot_Fig4B <- function(feature_name) {
  df <- Merged_Tumor_Data %>%
    dplyr::select(PatID, value = all_of(feature_name)) %>%
    dplyr::left_join(info.df %>% dplyr::select(PatID, OS = OS.exact, status), by = "PatID") %>%
    dplyr::filter(!is.na(value), !is.na(OS), !is.na(status), status %in% c(0, 1)) %>%
    dplyr::mutate(group = ifelse(value > median(value, na.rm = TRUE), "High", "Low"))
  
  fit <- survfit(Surv(OS, status) ~ group, data = df)
  
  ggsurvplot(
    fit,
    data = df,
    risk.table = TRUE,
    pval = TRUE,
    pval.coord = c(130, 0.95),
    #palette = c("#D55E00", "#0072B2"),
    title = "CD3+/TIGIT-/PD1-/LAG3+/CTLA4- / CD3+",
    xlab = "Time (months)",
    ylab = "Survival Probability",
    legend.title = "",
    legend.labs = c("High", "Low"),
    ggtheme = theme_minimal() +
      theme(plot.title = element_text(size = 8, face = "bold", hjust = 0)))}




png("/mnt/8TB/Projects/PRECEDENCE/Anastasiia/code/TIGIT_paper/plots/Fig3_E.png", width = 5, height = 5, units = 'in', res = 300)
ggsurvplot_Fig4B(significant_features$Feature[3])
dev.off()

#save as eps

setEPS()
postscript("/mnt/8TB/Projects/PRECEDENCE/Anastasiia/code/TIGIT_paper/plots/Fig3_E.eps", 
           width = 5.2, height = 5, horizontal = FALSE, onefile = FALSE, paper = "special")
ggsurvplot_Fig4B(significant_features$Feature[3])
dev.off()

###############################################################################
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
  )



Clinical <- Clinical %>%
  dplyr::mutate(
    Gender = ifelse(`Gender (0:f, 1:m)` == 1, "Male", "Female")
  )


# Rename TLO values: 1 -> yes, 0 -> no
Clinical$TLO <- ifelse(Clinical$TLO == 1, "yes",
                       ifelse(Clinical$TLO == 0, "no", NA))

# Rename columns
names(Clinical)[names(Clinical) == "Age at diagnosis (years)"] <- "Age_at_diagnosis_years"

names(Clinical)[names(Clinical) == "Disease stage at diagnosis"] <- "Disease_stage_at_diagnosis"

names(Clinical)[names(Clinical) == "Histological Grading"] <- "Histological_Grading"

Clinical$`Gender (0:f, 1:m)` <- NULL

STIM_GSVA <- read_excel("/mnt/8TB/Projects/PRECEDENCE/Anastasiia/result_files/STIM_GSVA.xlsx")
Clinical <- merge(Clinical, STIM_GSVA, by.x="Tumor_Sample_Barcode", by.y="PatientID", all=TRUE)






############################################################################################################
# Multivariable Cox for Fig3_D and Fig3_E
# Based on median-separated groups from panel_two-segmented_log2.rds
# Clinical covariates from Clinical_STIM_Hanover.rds
############################################################################################################

library(dplyr)
library(tidyr)
library(survival)
library(survminer)

# ── 1. Load clinical data with STIM / pathology covariates ───────────────────

Clinical <- readRDS(
  "/mnt/8TB/Projects/PRECEDENCE/Anastasiia/result_files/Clinical_STIM_Hanover.rds"
)

colnames(Clinical)
str(Clinical)


# ── 2. Prepare clinical covariates ───────────────────────────────────────────

Clinical_cox <- Clinical %>%
  dplyr::mutate(
    status = as.numeric(OS_Status),
    OS     = as.numeric(OS_Months),
    
    # Age
    Age = as.numeric(Age_at_diagnosis_years),
    
    # STIM class
    STIM = factor(
      STIM_Class,
      levels = c(
        "Desert_like",
        "Hepatic_Stem_like",
        "Immune_Classical",
        "Inflammatory_Stroma",
        "Tumor_Classical"
      )
    ),
    
    # Disease stage
    Stage = factor(
      Disease_stage_at_diagnosis,
      levels = c("1a", "1b", "2", "3a", "3b", "4")
    ),
    
    # Histological grading
    Grade = factor(
      Histological_Grading,
      levels = c("1", "2", "2-3", "3")
    ),
    
    # Resection margin:
    # 0 = R0, 1 = R1, 2 = R2, X = NA
    Resection_margin = dplyr::na_if(
      `Resection margin (R0/R1/Rx)`,
      "X"
    ),
    Resection_margin = factor(
      Resection_margin,
      levels = c("0", "1", "2"),
      labels = c("R0", "R1", "R2")
    ),
    
    # N stage
    N_stage = factor(
      N,
      levels = c(0, 1),
      labels = c("N0", "N+")
    ),
    
    # Tumor diameter
    Tumordiameter = as.numeric(
      `Tumordiameter (in cm)`
    ),
    
    # Tumor number / multifocality
    Tumor_number = as.numeric(
      `Tumor number`
    ),
    
    # Duct morphology
    Duct_morphology = dplyr::na_if(Duct, "N.A."),
    Duct_morphology = factor(
      Duct_morphology,
      levels = c("small", "large")
    ),
    
    # Microvascular invasion
    Microvascular_invasion = factor(
      `Mikrovascular invasion (V-Status)`,
      levels = c(0, 1),
      labels = c("No", "Yes")
    ),
    
    # Perineural invasion
    Perineural_invasion = factor(
      `Perineural invasion (Pn)`,
      levels = c(0, 1),
      labels = c("No", "Yes")
    )
  ) %>%
  dplyr::filter(status %in% c(0, 1)) %>%
  dplyr::select(
    PatID,
    OS,
    status,
    Age,
    STIM,
    Stage,
    Grade,
    Resection_margin,
    N_stage,
    Tumordiameter,
    Tumor_number,
    Duct_morphology,
    Microvascular_invasion,
    Perineural_invasion
  )


# ── 3. Define Fig3_D and Fig3_E features ─────────────────────────────────────
# These are the same features used above:
# Fig3_D = significant_features$Feature[7]
# Fig3_E = significant_features$Feature[3]

feature_Fig3_D <- significant_features$Feature[7]
feature_Fig3_E <- significant_features$Feature[3]

feature_Fig3_D
feature_Fig3_E


# ── 4. Function to create median-separated feature group ─────────────────────

make_feature_group <- function(feature_name, feature_label) {
  
  Merged_Tumor_Data %>%
    dplyr::select(PatID, value = all_of(feature_name)) %>%
    dplyr::filter(!is.na(value)) %>%
    dplyr::mutate(
      Group = ifelse(
        value > median(value, na.rm = TRUE),
        "High",
        "Low"
      ),
      Group = factor(Group, levels = c("Low", "High")),
      Feature = feature_label
    )
}


Fig3_D_df <- make_feature_group(
  feature_name  = feature_Fig3_D,
  feature_label = "Fig3_D_CD3_TIGIT_PD1neg_LAG3neg_CTLA4neg_over_CD3"
)

Fig3_E_df <- make_feature_group(
  feature_name  = feature_Fig3_E,
  feature_label = "Fig3_E_CD3_TIGITneg_PD1neg_LAG3pos_CTLA4neg_over_CD3"
)


# ── 5. Function for multivariable Cox model ──────────────────────────────────

run_multivariable_cox <- function(feature_df, fig_name) {
  
  cox_df <- feature_df %>%
    dplyr::left_join(Clinical_cox, by = "PatID") %>%
    dplyr::filter(
      !is.na(OS),
      !is.na(status),
      !is.na(Group)
    )
  
  message("Total patients after merge for ", fig_name, ": ", nrow(cox_df))
  
  # Variables used in the Cox model
  model_vars <- c(
    "OS",
    "status",
    "Group",
    "Age",
    "Stage",
    "Grade",
    "Resection_margin",
    "Tumordiameter",
    "Tumor_number",
    "Duct_morphology"
  )
  
  # Check missingness
  missing_table <- data.frame(
    Variable = model_vars,
    N_missing = sapply(cox_df[model_vars], function(x) sum(is.na(x))),
    N_available = sapply(cox_df[model_vars], function(x) sum(!is.na(x)))
  ) %>%
    dplyr::mutate(
      Percent_missing = round(N_missing / nrow(cox_df) * 100, 1)
    )
  
  print(missing_table)
  
  # Complete-case dataframe
  cox_df_complete <- cox_df %>%
    dplyr::select(all_of(model_vars)) %>%
    tidyr::drop_na()
  
  message("Number of complete samples for ", fig_name, ": ", nrow(cox_df_complete))
  
  # Fit Cox model
  cox_multi <- survival::coxph(
    survival::Surv(OS, status) ~
      Group +
      Age +
      Stage +
      Grade +
      Resection_margin +
      Tumordiameter +
      Tumor_number +
      Duct_morphology,
    data = cox_df_complete
  )
  
  print(summary(cox_multi))
  
  # PH assumption
  ph_test <- survival::cox.zph(cox_multi)
  print(ph_test)
  
  message("Patients used by coxph for ", fig_name, ": ", cox_multi$n)
  
  # Extract result for GroupHigh
  cox_summary <- summary(cox_multi)
  hr_table    <- as.data.frame(cox_summary$conf.int)
  p_table     <- as.data.frame(cox_summary$coefficients)
  
  result_group <- data.frame(
    Figure  = fig_name,
    Term    = "GroupHigh",
    HR      = round(hr_table["GroupHigh", "exp(coef)"], 2),
    CI_low  = round(hr_table["GroupHigh", "lower .95"], 2),
    CI_high = round(hr_table["GroupHigh", "upper .95"], 2),
    p_value = round(p_table["GroupHigh", "Pr(>|z|)"], 3),
    N       = cox_multi$n
  )
  
  print(result_group)
  
  return(
    list(
      cox_df = cox_df,
      cox_df_complete = cox_df_complete,
      cox_model = cox_multi,
      ph_test = ph_test,
      missing_table = missing_table,
      result_group = result_group
    )
  )
}


# ── 6. Run multivariable Cox models for Fig3_D and Fig3_E ────────────────────

cox_Fig3_D <- run_multivariable_cox(
  feature_df = Fig3_D_df,
  fig_name   = "Fig3_D"
)

cox_Fig3_E <- run_multivariable_cox(
  feature_df = Fig3_E_df,
  fig_name   = "Fig3_E"
)


# ── 7. Combine key results ───────────────────────────────────────────────────

Fig3_DE_multivariable_results <- dplyr::bind_rows(
  cox_Fig3_D$result_group,
  cox_Fig3_E$result_group
)



############################################################################################################
# Save forest plots for Fig3_D and Fig3_E multivariable Cox models
# with feature names shown in plot titles
############################################################################################################

plot_dir <- "/mnt/8TB/Projects/PRECEDENCE/Anastasiia/code/TIGIT_paper/plots/"


# ── Create readable titles ───────────────────────────────────────────────────

title_Fig3_D <- paste0(
  "Multivariable Cox — Fig3_D\n",
  feature_Fig3_D
)

title_Fig3_E <- paste0(
  "Multivariable Cox — Fig3_E\n",
  feature_Fig3_E
)


#PNG ──────────────────────────────────────────────────────────────

png(
  file.path(plot_dir, "Fig3_E_multivariable_cox.png"),
  width = 11,
  height = 10,
  units = "in",
  res = 600
)

ggforest(
  cox_Fig3_D$cox_model,
  data       = cox_Fig3_D$cox_df_complete,
  main       = title_Fig3_D,
  cpositions = c(0.02, 0.22, 0.40),
  fontsize   = 0.9,
  refLabel   = "Reference",
  noDigits   = 2
)

dev.off()


# ── Fig3_D: EPS ──────────────────────────────────────────────────────────────

setEPS()

postscript(
  file.path(plot_dir, "Fig3_E_multivariable_cox.eps"),
  width = 11,
  height = 10,
  horizontal = FALSE,
  onefile = FALSE,
  paper = "special"
)

ggforest(
  cox_Fig3_D$cox_model,
  data       = cox_Fig3_D$cox_df_complete,
  main       = title_Fig3_D,
  cpositions = c(0.02, 0.22, 0.40),
  fontsize   = 0.9,
  refLabel   = "Reference",
  noDigits   = 2
)

dev.off()


# ── Fig3_E: PNG ──────────────────────────────────────────────────────────────

png(
  file.path(plot_dir, "Fig3_D_multivariable_cox.png"),
  width = 11,
  height = 10,
  units = "in",
  res = 600
)

ggforest(
  cox_Fig3_E$cox_model,
  data       = cox_Fig3_E$cox_df_complete,
  main       = title_Fig3_E,
  cpositions = c(0.02, 0.22, 0.40),
  fontsize   = 0.9,
  refLabel   = "Reference",
  noDigits   = 2
)

dev.off()


# ── Fig3_E: EPS ──────────────────────────────────────────────────────────────

setEPS()

postscript(
  file.path(plot_dir, "Fig3_D_multivariable_cox.eps"),
  width = 11,
  height = 10,
  horizontal = FALSE,
  onefile = FALSE,
  paper = "special"
)

ggforest(
  cox_Fig3_E$cox_model,
  data       = cox_Fig3_E$cox_df_complete,
  main       = title_Fig3_E,
  cpositions = c(0.02, 0.22, 0.40),
  fontsize   = 0.9,
  refLabel   = "Reference",
  noDigits   = 2
)

dev.off()