#1. boxplot
panel_two_raw <- readRDS("/mnt/8TB/Projects/PRECEDENCE/Anastasiia/processed_data/panel_two_raw.rds")

library(ggplot2)
library(ggpubr)
library(dplyr)
library(tidyr)



# Compute ratios
No_IC_Core <- panel_two_raw$`Core-CD3+/TIGIT-/PD1-/LAG3-/CTLA4-/FOXP3-` / panel_two_raw$`Core-CD3+`
No_IC_Stroma <- panel_two_raw$`Stroma-CD3+/TIGIT-/PD1-/LAG3-/CTLA4-/FOXP3-` / panel_two_raw$`Stroma-CD3+`
No_IC_Margin <- panel_two_raw$`Margin-CD3+/TIGIT-/PD1-/LAG3-/CTLA4-/FOXP3-` / panel_two_raw$`Margin-CD3+`
No_IC_Liver <- panel_two_raw$`Liver-CD3+/TIGIT-/PD1-/LAG3-/CTLA4-/FOXP3-` / panel_two_raw$`Liver-CD3+`

# Combine into long-format dataframe
no_ic_df <- data.frame(
  PatID = panel_two_raw$PatID,
  Core = No_IC_Core,
  Stroma = No_IC_Stroma,
  Margin = No_IC_Margin,
  Liver = No_IC_Liver
) %>%
  pivot_longer(cols = -PatID, names_to = "Location", values_to = "No_IC_ratio")



ratios <- data.frame(
  Core = No_IC_Core,
  Stroma = No_IC_Stroma,
  Margin = No_IC_Margin,
  Liver = No_IC_Liver
)


pairwise.wilcox.test(
  x = unlist(ratios),
  g = rep(colnames(ratios), each = nrow(ratios)),
  p.adjust.method = "BH"
)

png("/mnt/8TB/Projects/PRECEDENCE/Anastasiia/code/TIGIT_paper/plots/Fig3_B.png", width = 7, height = 7, units = 'in', res = 600)


ggboxplot(no_ic_df, x = "Location", y = "No_IC_ratio", 
          color = "Location", palette = "jco", add = "jitter") +
  stat_compare_means(method = "wilcox.test", label = "p.signif", 
                     comparisons = list(
                       c("Core", "Stroma"),
                       c("Core", "Margin"),
                       c("Core", "Liver"),
                       c("Stroma", "Margin"),
                       c("Stroma", "Liver"),
                       c("Margin", "Liver")
                     )) +
  theme_bw(base_size = 14) +
  theme(
    axis.text.x = element_text(size = 14, face = "bold"),
    plot.title = element_text(size = 10)  # <- control title size here
  ) +
  labs(
    title = "Fraction of TIGIT-/PD1-/LAG3-/CTLA4- / CD3+ cells Across Locations",
    y = "Ratio",
    x = "")



dev.off()




postscript("/mnt/8TB/Projects/PRECEDENCE/Anastasiia/code/TIGIT_paper/plots/Fig3_B.eps", 
           width = 7, height = 7, horizontal = FALSE, onefile = FALSE, paper = "special")

ggboxplot(no_ic_df, x = "Location", y = "No_IC_ratio", 
          color = "Location", palette = "jco", add = "jitter") +
  stat_compare_means(method = "wilcox.test", label = "p.signif", 
                     comparisons = list(
                       c("Core", "Stroma"),
                       c("Core", "Margin"),
                       c("Core", "Liver"),
                       c("Stroma", "Margin"),
                       c("Stroma", "Liver"),
                       c("Margin", "Liver")
                     )) +
  theme_bw(base_size = 14) +
  theme(
    axis.text.x = element_text(size = 14, face = "bold"),
    plot.title = element_text(size = 10)
  ) +
  labs(
    title = "Fraction of TIGIT-/PD1-/LAG3-/CTLA4- / CD3+ cells Across Locations",
    y = "Ratio",
    x = ""
  )

dev.off()
#################################################################################
#2. survival

library(survival)
library(survminer)
library(dplyr)
library(readxl)

No_IC_Core <- panel_two_raw$`Core-CD3+/TIGIT-/PD1-/LAG3-/CTLA4-/FOXP3-` / panel_two_raw$`Core-CD3+`

#there is no CD3+/TIGIT-/PD1-/LAG3-/CTLA4-/FOXP3+ group
#panel_two_raw$`Core-CD3+/TIGIT-/PD1-/LAG3-/CTLA4-/FOXP3+`

core_df <- data.frame(PatID = panel_two_raw$PatID, No_IC_Core = No_IC_Core)

#Determine 25th percentile cutoff
cutoff <- quantile(No_IC_Core, probs = 0.25, na.rm = TRUE)  # 0.7549017

#Classify patients
core_df$Group <- ifelse(core_df$No_IC_Core < cutoff, "Low_No_IC", "Other")
table(core_df$Group)

#Load Clinical data
library(readxl)
Clinical <- read_excel("/mnt/8TB/Projects/PRECEDENCE/Anastasiia/input_data/Clinical_and_FMI_Data_Ireland_JR_finished.xlsx", 
                                                        sheet = "Clinical Data and FMI Data", 
                                                        skip = 1)




#Clean and prepare clinical data
Clinical_clean <- Clinical %>%
  dplyr::mutate(PatID = `PatID (RNA sequencing)`,
         status = as.numeric(`Survival status (0:alive, 1:deceased, 9:unknown)`),
         OS = as.numeric(`OS (months)`)) %>%
  dplyr::filter(status %in% c(0, 1))  # exclude unknowns


merged_df <- left_join(core_df, Clinical_clean, by = "PatID")

#137 compl cases
n_complete <- merged_df %>%
  dplyr::filter(
    !is.na(Group),
    !is.na(`OS (months)`),
    !is.na(status)
  ) %>%
  nrow()





#Create Survival object and plot
surv_obj <- Surv(time = merged_df$OS, event = merged_df$status)

#Fit survival curves
fit <- survfit(surv_obj ~ Group, data = merged_df)


#png("/mnt/8TB/Projects/PRECEDENCE/Anastasiia/code/TIGIT_paper/plots/Fig3_C.png", 
#    width = 5, height = 5, units = 'in', res = 300)

ggsurvplot(
  fit,
  data = merged_df,
  pval = TRUE,
  risk.table = TRUE,
  conf.int = FALSE,
  pval.coord = c(130, 0.95),
  # palette = c("red", "black"),
  title = "Low  CD3+/TIGIT-/PD1-/LAG3-/CTLA4-/ CD3+ in core vs Other",
  legend.labs = c("Under_25%", "Other"),
  xlab = "Time (months)",
  legend.title = "",
  ylab = "Survival probability",
  ggtheme = theme_minimal() +
    theme(
      plot.title = element_text(size = 8, face = "bold", hjust = 0)
    )
)

#dev.off()



##save as eps now


setEPS()
postscript("/mnt/8TB/Projects/PRECEDENCE/Anastasiia/code/TIGIT_paper/plots/Fig3_C.eps", 
           width = 5, height = 5, horizontal = FALSE, onefile = FALSE, paper = "special")

ggsurvplot(
  fit,
  data = merged_df,
  pval = TRUE,
  risk.table = TRUE,
  conf.int = FALSE,
  pval.coord = c(130, 0.95),
  # palette = c("red", "black"),
  title = "Low CD3+/TIGIT-/PD1-/LAG3-/CTLA4-/ CD3+ in core vs Other",
  legend.labs = c("Under_25%", "Other"),
  xlab = "Time (months)",
  legend.title = "",
  ylab = "Survival probability",
  ggtheme = theme_minimal() +
    theme(
      plot.title = element_text(size = 8, face = "bold", hjust = 0)
    )
)

dev.off()
############################################################################################################
############################################################################################################
############################################################################################################
#I have 137 cases on which I do k-m plot!!!

#Multivariate adj for stage, grade, duct size, stroma-rich/poor, TLS status

Clinical <- Clinical %>%
  dplyr::rename(
    PatID = `PatID (RNA sequencing)`,
    Age_at_diagnosis_years = `Age at diagnosis (years)`,
    Disease_stage_at_diagnosis = `Disease stage at diagnosis (ULCC)`,
    Histological_Grading = Grading,
    Gender = `Gender (0:f, 1:m)`
  ) %>%
  dplyr::mutate(
    Gender = dplyr::case_when(
      Gender == 0 ~ "Female",
      Gender == 1 ~ "Male"
    ),
    OS_Status = as.numeric(`Survival status (0:alive, 1:deceased, 9:unknown)`),
    OS_Months = as.numeric(`OS (months)`)
  ) %>%
  dplyr::filter(OS_Status %in% c(0, 1))




dim(Clinical)

library(dplyr)
library(readxl)

Clinical_short <- read_excel(
  "/mnt/8TB/Projects/PRECEDENCE/Anastasiia/input_data/Clinical_and_FMI_Data_Ireland_JR_finished.xlsx"
)


Clinical_short_selected <- Clinical_short %>%
  dplyr::transmute(
    PatID  = `PatID (RNAseq)`,
    Duct   = `small duct/large duct`, 
   Grading = `Histological Grading`)

Clinical <- merge(Clinical,Clinical_short_selected, by= "PatID", all=TRUE)





STIM_GSVA <- read_excel("/mnt/8TB/Projects/PRECEDENCE/Anastasiia/result_files/STIM_GSVA.xlsx")
Clinical <- merge(Clinical, STIM_GSVA, by.x="PatID", by.y="PatientID", all=TRUE)





Clinical <- Clinical %>%
  dplyr::select(
    PatID,
    mIHC_Slide_ID,
    Gender,
  
    Age_at_diagnosis_years,
    Disease_stage_at_diagnosis,
    Histological_Grading,
    T,
    N,
    M,
    `Tumordiameter (in cm)`,
    `Mikrovascular invasion (V-Status)`,
    `Perineural invasion (Pn)`,
    `Resection margin (R0/R1/Rx)`,
    `Tumor number`,
    OS_Status,
    OS_Months,
    Duct,
    STIM_Class)


dim(Clinical)
#166  18
# saveRDS(
#   Clinical,
#   file = "/mnt/8TB/Projects/PRECEDENCE/Anastasiia/result_files/Clinical_STIM_Hanover.rds"
# )
############################################################################################################





############################################################################################################
# Multivariable Cox regression for Fig3_C
# IC- CD3+ fraction in tumor core, adjusted for clinicopathological variables
############################################################################################################

library(dplyr)
library(tidyr)
library(survival)
library(survminer)

# ── 1. Prepare immune variable ──────────────────────────────────────────────

core_df <- panel_two_raw %>%
  dplyr::mutate(
    No_IC_Core = `Core-CD3+/TIGIT-/PD1-/LAG3-/CTLA4-/FOXP3-` / `Core-CD3+`
  ) %>%
  dplyr::select(PatID, No_IC_Core)

cutoff <- quantile(core_df$No_IC_Core, probs = 0.25, na.rm = TRUE)

core_df <- core_df %>%
  dplyr::mutate(
    Group = ifelse(No_IC_Core < cutoff, "Low_No_IC", "Other"),
    Group = factor(Group, levels = c("Other", "Low_No_IC")) # Other = reference
  )






# ── 2. Prepare clinical covariates ───────────────────────────────────────────

Clinical_cox <- Clinical %>%
  dplyr::mutate(
    status = as.numeric(OS_Status),
    OS     = as.numeric(OS_Months),
    
    # Age
    Age = as.numeric(Age_at_diagnosis_years),
    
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
    
    # Duct morphology:
    # "N.A." is treated as missing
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


# ── 3. Merge immune and clinical data ────────────────────────────────────────

cox_df <- core_df %>%
  dplyr::left_join(Clinical_cox, by = "PatID") %>%
  dplyr::filter(
    !is.na(OS),
    !is.na(status),
    !is.na(Group)
  )


# ── 4. Check reference levels ────────────────────────────────────────────────

lapply(
  cox_df[, c(
    "Group",
    "Stage",
    "Grade",
    "Resection_margin",
    "Duct_morphology"
    
  #  "N_stage",
  #  "Microvascular_invasion",
  #  "Perineural_invasion",
    
  )],
  levels
)

# Check numeric variables separately

summary(
  cox_df[, c(
    "Age",
    "Tumordiameter",
    "Tumor_number"
  )]
)


# ── 5. Check number of complete samples used in this model ───────────────────

n_complete <- cox_df %>%
  dplyr::select(
    OS,
    status,
    Group,
    Age,
    Stage,
    Grade,
    Resection_margin,
   # N_stage,
    Tumordiameter,
    Tumor_number,
  #  Microvascular_invasion,
   # Perineural_invasion,
    Duct_morphology
  ) %>%
  tidyr::drop_na() %>%
  nrow()

print(paste("Number of complete samples for Cox model:", n_complete))


# ── 6. Create complete-case dataframe ────────────────────────────────────────

cox_df_complete <- cox_df %>%
  dplyr::select(
    OS,
    status,
    Group,
    Age,
    Stage,
    Grade,
    Resection_margin,
   # N_stage,
    Tumordiameter,
    Tumor_number,
  #  Microvascular_invasion,
   # Perineural_invasion,
    Duct_morphology
  ) %>%
  tidyr::drop_na()


# ── 7. Fit multivariable Cox model ───────────────────────────────────────────

cox_multi <- survival::coxph(
  survival::Surv(OS, status) ~
    Group +
    Age +
    Stage +
    Grade +
    Resection_margin +
  #  N_stage +
    Tumordiameter +
    Tumor_number +
  #  Microvascular_invasion +
  #  Perineural_invasion +
    Duct_morphology,
  data = cox_df_complete
)

summary(cox_multi)


# ── 8. Check proportional hazards assumption ─────────────────────────────────
# p > 0.05 means no strong evidence against proportional hazards assumption

ph_test <- survival::cox.zph(cox_multi)

print(ph_test)
plot(ph_test)


# ── 9. Check number of patients actually used by coxph ───────────────────────

cox_multi$n






# 
# 
# 
# # ── Check how many patients are lost by each variable ────────────────────────
# 
# 
# model_vars <- c(
#   "OS",
#   "status",
#   "Group",
#   "Age",
#   "Stage",
#   "Grade",
#   "Resection_margin",
#   "N_stage",
#   "Tumordiameter",
#   "Tumor_number",
#   "Microvascular_invasion",
#   "Perineural_invasion",
#   "Duct_morphology"
# )
# 
# n_total <- nrow(cox_df)
# 
# print(paste("Total patients after merge:", n_total))
# 
# missing_table <- data.frame(
#   Variable = model_vars,
#   N_missing = sapply(cox_df[model_vars], function(x) sum(is.na(x))),
#   N_available = sapply(cox_df[model_vars], function(x) sum(!is.na(x)))
# ) %>%
#   dplyr::mutate(
#     Percent_missing = round(N_missing / n_total * 100, 1)
#   )
# 
# print(missing_table)
# 








# ── 7. Forest plot ───────────────────────────────────────────────────────────
png("/mnt/8TB/Projects/PRECEDENCE/Anastasiia/code/TIGIT_paper/plots/Fig3_C_multivariable_cox.png",
    width = 9, height = 14, units = "in", res = 600)

ggforest(
  cox_multi,
  data      = cox_df,
  main      = "Multivariable Cox — IC⁻ CD3⁺ fraction, tumor core",
  cpositions = c(0.02, 0.22, 0.40),   # label / N / HR columns
  fontsize  = 0.9,
  refLabel  = "Reference",
  noDigits  = 2
)

dev.off()





# ── 8. EPS version ───────────────────────────────────────────────────────────

setEPS()

postscript(
  "/mnt/8TB/Projects/PRECEDENCE/Anastasiia/code/TIGIT_paper/plots/Fig3_C_multivariable_cox.eps",
  width = 9,
  height = 6,
  horizontal = FALSE,
  onefile = FALSE,
  paper = "special"
)

ggforest(
  cox_multi,
  data       = cox_df,
  main       = "Multivariable Cox - IC- CD3+ fraction, tumor core",
  cpositions = c(0.02, 0.22, 0.40),
  fontsize   = 0.9,
  refLabel   = "Reference",
  noDigits   = 2
)

dev.off()



# ── 9. Extract key result for reporting in text ──────────────────────────────
# Pull HR, 95% CI and p-value for Group (your variable of interest)
cox_summary <- summary(cox_multi)
hr_table    <- as.data.frame(cox_summary$conf.int)
p_table     <- as.data.frame(cox_summary$coefficients)

result_Group <- data.frame(
  HR      = round(hr_table["GroupLow_No_IC", "exp(coef)"],   2),
  CI_low  = round(hr_table["GroupLow_No_IC", "lower .95"],   2),
  CI_high = round(hr_table["GroupLow_No_IC", "upper .95"],   2),
  p_value = round(p_table["GroupLow_No_IC",  "Pr(>|z|)"],    3)
)

print(result_Group)


