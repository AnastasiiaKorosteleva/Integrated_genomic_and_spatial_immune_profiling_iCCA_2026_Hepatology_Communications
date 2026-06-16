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
  arrange(PatID)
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
#View(significant_HR)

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
significant_HR.df.forestplot.plot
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
  filter(status %in% c(0, 1))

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
#View(significant_features)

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
   palette = c("#D55E00", "#0072B2"),
    title = "TIGIT+ T cells proportion",
    xlab = "Time (months)",
    ylab = "Survival Probability",
    legend.title = "",
   legend.labs = c("High", "Low"),
    ggtheme = theme_minimal() +
      theme(plot.title = element_text(size = 8, face = "bold", hjust = 0)))}



png("/mnt/8TB/Projects/PRECEDENCE/Anastasiia/code/TIGIT_paper/plots/Fig3_C-poster.png", width = 5, height = 5, units = 'in', res = 300)
ggsurvplot_Fig4B(significant_features$Feature[3])
dev.off()


png("/mnt/8TB/Projects/PRECEDENCE/Anastasiia/code/TIGIT_paper/plots/Fig3_D-poster.png", width = 5, height = 5, units = 'in', res = 300)
ggsurvplot_Fig4B(significant_features$Feature[7])
dev.off()

#save as eps


# need to smaler name on a plot
# Save Fig3_C.eps
setEPS()
postscript("/mnt/8TB/Projects/PRECEDENCE/Anastasiia/code/TIGIT_paper/plots/Fig3_C.eps", 
           width = 5.2, height = 5, horizontal = FALSE, onefile = FALSE, paper = "special")
ggsurvplot_Fig4B(significant_features$Feature[3])
dev.off()

# Save Fig3_D.eps
setEPS()
postscript("/mnt/8TB/Projects/PRECEDENCE/Anastasiia/code/TIGIT_paper/plots/Fig3_D.eps", 
           width = 5.2, height = 5, horizontal = FALSE, onefile = FALSE, paper = "special")
ggsurvplot_Fig4B(significant_features$Feature[7])
dev.off()


#supplementary figure
################################################################################
#k-m
################################################################################
library(survminer)
library(survival)
library(dplyr)

colnames(full_table)[colnames(full_table) == "Margin_Total Cells"] <- "Margin_Total_cells"


plot_km_bestcutoff <- function(cell_type, cell_pos) {
  # 1. Build the correct column name
  col_name <- paste0(cell_pos, "_", cell_type)
  
  # 2. Check if column exists
  if (!col_name %in% colnames(full_table)) {
    stop(paste("Column", col_name, "not found in full_table."))
  }
  
  # 3. Build merged dataset
  df <- full_table %>%
    dplyr::select(PatID, value = all_of(col_name)) %>%
    dplyr::left_join(info.df %>% dplyr::select(PatID, OS = OS.exact, status), by = "PatID") %>%
    dplyr::filter(!is.na(value), !is.na(OS), !is.na(status), status %in% c(0,1))
  
  # 4. Best cutoff separation
  cut <- surv_cutpoint(df, time = "OS", event = "status", variables = "value")
  cat_df <- surv_categorize(cut)
  
  # 5. Create and plot KM
  fit <- survfit(Surv(OS, status) ~ value, data = cat_df)
  
  ggsurvplot(
    fit,
    data = cat_df,
    risk.table = TRUE,
    pval = TRUE,
    pval.coord = c(130, 0.95),  # top-right corner
    palette = c("#D55E00", "#0072B2"),
    title = paste0(cell_type, " in ", cell_pos),
    xlab = "Time (months)",
    ylab = "Survival Probability",
    legend.title = "",
    legend.labs = c("High", "Low"),
    ggtheme = theme_minimal() +
      theme(plot.title = element_text(size = 10, face = "bold", hjust = 0))
  )
  
}


png("/mnt/8TB/Projects/PRECEDENCE/Anastasiia/plots/cd34.png", width = 5, height = 5, units = 'in', res = 300)
plot_km_bestcutoff(significant_HR_panel_two$Cell.Type[8],
                   significant_HR_panel_two$cell.pos[8])

dev.off()
################################################################################
#panel1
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
library(survival)
library(survminer)
library(dplyr)

# ---- Shared clinical info
surv_data <- info.df %>%
  dplyr::select(PatID, OS = OS.exact, status) %>%
  filter(status %in% c(0, 1))

# ---- Function to generate KM plot for a single variable
plot_km_by_var <- function(var_name, region_label) {
  df <- merged_data %>%
    dplyr::select(PatID, value = all_of(var_name)) %>%
    left_join(surv_data, by = "PatID") %>%
    filter(!is.na(value), !is.na(OS), !is.na(status))
  
  cut <- surv_cutpoint(df, time = "OS", event = "status", variables = "value")
  cat_df <- surv_categorize(cut)
  fit <- survfit(Surv(OS, status) ~ value, data = cat_df)
  
  ggsurvplot(
    fit,
    data = cat_df,
    risk.table = TRUE,
    pval = TRUE,
    pval.coord = c(130, 0.95),
    palette = c("#D55E00", "#0072B2"),
    title = paste0(" CD20+ in ", region_label),
    xlab = "Time (months)",
    ylab = "Survival Probability",
    legend.title = "",
    legend.labs = c("High", "Low"),
    ggtheme = theme_minimal() +
      theme(plot.title = element_text(size = 10, face = "bold", hjust = 0))
  )
}

# ---- Plot and save

# Stroma-CD20+
png("/mnt/8TB/Projects/PRECEDENCE/Anastasiia/plots/CD20_Stroma.png", width = 5, height = 5, units = "in", res = 300)
plot_km_by_var("Stroma-CD20+", "Stroma")
dev.off()

# Margin-CD20+
png("/mnt/8TB/Projects/PRECEDENCE/Anastasiia/plots/CD20_Margin.png", width = 5, height = 5, units = "in", res = 300)
plot_km_by_var("Margin-CD20+", "Margin")
dev.off()
##################################################################################