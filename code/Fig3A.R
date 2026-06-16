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

##############################
##** survival analysis **## 
####*** HR forest plot ****###
###############################################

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
panel_two_raw=merged_data


dim(panel_two_raw)
colnames(panel_two_raw)
colnames(merged_data)[colnames(merged_data) == "Stroma-Average of Immune cells"] <- "Immune cells"

##############################
##** survival analysis **## 
####*** HR forest plot ****###
###############################################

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
#forest plot
library(forestplot)

#there is no cell type "CD3+/TIGIT-/PD1-/LAG3-/CTLA4-/FOXP3+"
significant_HR <- significant_HR %>%
  mutate(Cell.Type = ifelse(Cell.Type == "CD3+/TIGIT-/PD1-/LAG3-/CTLA4-/FOXP3-",
                            "CD3+/TIGIT-/PD1-/LAG3-/CTLA4-", 
                            Cell.Type))

View(significant_HR)

#delete CD20
library(dplyr)

significant_HR <- significant_HR %>%
  dplyr::filter(Cell.Type != "CD20+")


# Create the forest plot
significant_HR.df.forestplot.plot <- significant_HR |> 
  forestplot(labeltext = c(Cell.Type, cell.pos, P.Value, Hazard.Ratio.95.CI, 
                           P.Value_adj),  # Include cell.pos in labeltext
             graph.pos = 4,
             boxsize = 0.4,
             lineheight = unit(8, 'mm'),
             colgap = unit(0.2, "mm"),
             zero = 1,
             clip = c(0.4, 1.7),
             xlab = "Hazard Ratio (95% CI)") |> 
  fp_add_header(
    Cell.Type = "Cell type",   
    cell.pos = "Cell Pos   ",  # Add header for cell.pos
    P.Value = "PVal", 
    Hazard.Ratio.95.CI = "HR (95% CI)   ",
    P.Value_adj = "Adj_PVal"  
  ) |>  
  fp_set_style(box = "royalblue",
               line = "darkblue",
               summary = "royalblue") |> 
  fp_set_zebra_style("#F0F0F0", "white")  # Alternating row colors: grey and white




png("/mnt/8TB/Projects/PRECEDENCE/Anastasiia/code/TIGIT_paper/plots/Fig3_A_noBcells.png", width = 9, height = 4, units = "in", res = 300)
significant_HR.df.forestplot.plot
dev.off()

#save as eps

setEPS()
postscript("/mnt/8TB/Projects/PRECEDENCE/Anastasiia/code/TIGIT_paper/plots/Fig3_A_noBcells.eps", 
           width = 11, height = 4, horizontal = FALSE, onefile = FALSE, paper = "special")

significant_HR.df.forestplot.plot

dev.off()


