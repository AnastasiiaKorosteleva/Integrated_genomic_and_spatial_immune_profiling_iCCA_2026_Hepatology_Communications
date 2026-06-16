# Load necessary packages
library(dplyr)

panel_two_raw_data <- readRDS("/mnt/8TB/Projects/PRECEDENCE/Anastasiia/input_data/panel_two_raw_data.Rds")
panel_two_raw_data$`SampleID (ignore)` <- NULL
panel_two_raw_data$`FMI ID (DNAseq)` <- NULL
panel_two_raw_data$`I Number (Clinical Data)` <- NULL
panel_two_raw_data$`Patient ID (intern for mIHC)` <- NULL



panel_two_raw_data <- panel_two_raw_data %>%
  dplyr::rename(PatID = `PatID (extern for sequencing)`)

panel_two_raw_data <- panel_two_raw_data[, !grepl("^Total", colnames(panel_two_raw_data))]

panel_two_raw_data <- panel_two_raw_data %>%
  dplyr::select(-contains("FOXP3+"))



panel_two_raw_data$Core_AE13_TIGIT_prop <- panel_two_raw_data$`Core_AE13+/TIGIT+` / panel_two_raw_data$`Core_AE13+`
panel_two_raw_data$Stroma_AE13_TIGIT_prop <- panel_two_raw_data$`Stroma_AE13+/TIGIT+` / panel_two_raw_data$`Stroma_AE13+`
panel_two_raw_data$Margin_AE13_TIGIT_prop <- panel_two_raw_data$`Margin_AE13+/TIGIT+` / panel_two_raw_data$`Margin_AE13+`



panel_two_raw_data$Core_CD3_IC_neg_prop    <- panel_two_raw_data$`Core_CD3+/TIGIT-/PD1-/LAG3-/CTLA4-/FOXP3-` / panel_two_raw_data$`Core_CD3+`
panel_two_raw_data$Stroma_CD3_IC_neg_prop  <- panel_two_raw_data$`Stroma_CD3+/TIGIT-/PD1-/LAG3-/CTLA4-/FOXP3-` / panel_two_raw_data$`Stroma_CD3+`
panel_two_raw_data$Margin_CD3_IC_neg_prop  <- panel_two_raw_data$`Margin_CD3+/TIGIT-/PD1-/LAG3-/CTLA4-/FOXP3-` / panel_two_raw_data$`Margin_CD3+`
panel_two_raw_data$Liver_CD3_IC_neg_prop   <- panel_two_raw_data$`Liver_CD3+/TIGIT-/PD1-/LAG3-/CTLA4-/FOXP3-` / panel_two_raw_data$`Liver_CD3+`

panel_two_raw_data$Core_CD3_TIGIT_prop     <- panel_two_raw_data$`Core_CD3+/TIGIT+/PD1-/LAG3-/CTLA4-/FOXP3-` / panel_two_raw_data$`Core_CD3+`
panel_two_raw_data$Stroma_CD3_TIGIT_prop   <- panel_two_raw_data$`Stroma_CD3+/TIGIT+/PD1-/LAG3-/CTLA4-/FOXP3-` / panel_two_raw_data$`Stroma_CD3+`
panel_two_raw_data$Margin_CD3_TIGIT_prop   <- panel_two_raw_data$`Margin_CD3+/TIGIT+/PD1-/LAG3-/CTLA4-/FOXP3-` / panel_two_raw_data$`Margin_CD3+`
panel_two_raw_data$Liver_CD3_TIGIT_prop    <- panel_two_raw_data$`Liver_CD3+/TIGIT+/PD1-/LAG3-/CTLA4-/FOXP3-` / panel_two_raw_data$`Liver_CD3+`

panel_two_raw_data <- panel_two_raw_data %>%
  mutate(
    # PD1+
    Core_CD3_PD1_prop   = `Core_CD3+/TIGIT-/PD1+/LAG3-/CTLA4-/FOXP3-` / `Core_CD3+`,
    Stroma_CD3_PD1_prop = `Stroma_CD3+/TIGIT-/PD1+/LAG3-/CTLA4-/FOXP3-` / `Stroma_CD3+`,
    Margin_CD3_PD1_prop = `Margin_CD3+/TIGIT-/PD1+/LAG3-/CTLA4-/FOXP3-` / `Margin_CD3+`,
    Liver_CD3_PD1_prop  = `Liver_CD3+/TIGIT-/PD1+/LAG3-/CTLA4-/FOXP3-` / `Liver_CD3+`,
    
    # LAG3+
    Core_CD3_LAG3_prop   = `Core_CD3+/TIGIT-/PD1-/LAG3+/CTLA4-/FOXP3-` / `Core_CD3+`,
    Stroma_CD3_LAG3_prop = `Stroma_CD3+/TIGIT-/PD1-/LAG3+/CTLA4-/FOXP3-` / `Stroma_CD3+`,
    Margin_CD3_LAG3_prop = `Margin_CD3+/TIGIT-/PD1-/LAG3+/CTLA4-/FOXP3-` / `Margin_CD3+`,
    Liver_CD3_LAG3_prop  = `Liver_CD3+/TIGIT-/PD1-/LAG3+/CTLA4-/FOXP3-` / `Liver_CD3+`,
    
    # CTLA4+
    Core_CD3_CTLA4_prop   = `Core_CD3+/TIGIT-/PD1-/LAG3-/CTLA4+/FOXP3-` / `Core_CD3+`,
    Stroma_CD3_CTLA4_prop = `Stroma_CD3+/TIGIT-/PD1-/LAG3-/CTLA4+/FOXP3-` / `Stroma_CD3+`,
    Margin_CD3_CTLA4_prop = `Margin_CD3+/TIGIT-/PD1-/LAG3-/CTLA4+/FOXP3-` / `Margin_CD3+`,
    Liver_CD3_CTLA4_prop  = `Liver_CD3+/TIGIT-/PD1-/LAG3-/CTLA4+/FOXP3-` / `Liver_CD3+`,
    
    # TIGIT+PD1+
    Core_CD3_TIGIT_PD1_prop   = `Core_CD3+/TIGIT+/PD1+/LAG3-` / `Core_CD3+`,
    Stroma_CD3_TIGIT_PD1_prop = `Stroma_CD3+/TIGIT+/PD1+/LAG3-` / `Stroma_CD3+`,
    Margin_CD3_TIGIT_PD1_prop = `Margin_CD3+/TIGIT+/PD1+/LAG3-` / `Margin_CD3+`,
    Liver_CD3_TIGIT_PD1_prop  = `Liver_CD3+/TIGIT+/PD1+/LAG3-` / `Liver_CD3+`,
    
    # TIGIT+LAG3+
    Core_CD3_TIGIT_LAG3_prop   = `Core_CD3+/TIGIT+/PD1-/LAG3+` / `Core_CD3+`,
    Stroma_CD3_TIGIT_LAG3_prop = `Stroma_CD3+/TIGIT+/PD1-/LAG3+` / `Stroma_CD3+`,
    Margin_CD3_TIGIT_LAG3_prop = `Margin_CD3+/TIGIT+/PD1-/LAG3+` / `Margin_CD3+`,
    Liver_CD3_TIGIT_LAG3_prop  = `Liver_CD3+/TIGIT+/PD1-/LAG3+` / `Liver_CD3+`,
    
    # PD1+LAG3+
    Core_CD3_PD1_LAG3_prop   = `Core_CD3+/TIGIT-/PD1+/LAG3+` / `Core_CD3+`,
    Stroma_CD3_PD1_LAG3_prop = `Stroma_CD3+/TIGIT-/PD1+/LAG3+` / `Stroma_CD3+`,
    Margin_CD3_PD1_LAG3_prop = `Margin_CD3+/TIGIT-/PD1+/LAG3+` / `Margin_CD3+`,
    Liver_CD3_PD1_LAG3_prop  = `Liver_CD3+/TIGIT-/PD1+/LAG3+` / `Liver_CD3+`
  )


panel_two_raw_data <- panel_two_raw_data %>%
  dplyr::select(
    # Core
    -matches("^Core_AE13\\+/TIGIT\\+$"),
    -matches("^Core_CD3\\+/TIGIT-/PD1-/LAG3-/CTLA4-/FOXP3-$"),
    -matches("^Core_CD3\\+/TIGIT\\+/PD1-/LAG3-/CTLA4-/FOXP3-$"),
    -matches("^Core_CD3\\+/TIGIT-/PD1\\+/LAG3-/CTLA4-/FOXP3-$"),
    -matches("^Core_CD3\\+/TIGIT-/PD1-/LAG3\\+/CTLA4-/FOXP3-$"),
    -matches("^Core_CD3\\+/TIGIT-/PD1-/LAG3-/CTLA4\\+/FOXP3-$"),
    -matches("^Core_CD3\\+/TIGIT\\+/PD1\\+/LAG3-$"),
    -matches("^Core_CD3\\+/TIGIT\\+/PD1-/LAG3\\+$"),
    -matches("^Core_CD3\\+/TIGIT-/PD1\\+/LAG3\\+$"),
    
    # Stroma
    -matches("^Stroma_AE13\\+/TIGIT\\+$"),
    -matches("^Stroma_CD3\\+/TIGIT-/PD1-/LAG3-/CTLA4-/FOXP3-$"),
    -matches("^Stroma_CD3\\+/TIGIT\\+/PD1-/LAG3-/CTLA4-/FOXP3-$"),
    -matches("^Stroma_CD3\\+/TIGIT-/PD1\\+/LAG3-/CTLA4-/FOXP3-$"),
    -matches("^Stroma_CD3\\+/TIGIT-/PD1-/LAG3\\+/CTLA4-/FOXP3-$"),
    -matches("^Stroma_CD3\\+/TIGIT-/PD1-/LAG3-/CTLA4\\+/FOXP3-$"),
    -matches("^Stroma_CD3\\+/TIGIT\\+/PD1\\+/LAG3-$"),
    -matches("^Stroma_CD3\\+/TIGIT\\+/PD1-/LAG3\\+$"),
    -matches("^Stroma_CD3\\+/TIGIT-/PD1\\+/LAG3\\+$"),
    
    # Margin
    -matches("^Margin_AE13\\+/TIGIT\\+$"),
    -matches("^Margin_CD3\\+/TIGIT-/PD1-/LAG3-/CTLA4-/FOXP3-$"),
    -matches("^Margin_CD3\\+/TIGIT\\+/PD1-/LAG3-/CTLA4-/FOXP3-$"),
    -matches("^Margin_CD3\\+/TIGIT-/PD1\\+/LAG3-/CTLA4-/FOXP3-$"),
    -matches("^Margin_CD3\\+/TIGIT-/PD1-/LAG3\\+/CTLA4-/FOXP3-$"),
    -matches("^Margin_CD3\\+/TIGIT-/PD1-/LAG3-/CTLA4\\+/FOXP3-$"),
    -matches("^Margin_CD3\\+/TIGIT\\+/PD1\\+/LAG3-$"),
    -matches("^Margin_CD3\\+/TIGIT\\+/PD1-/LAG3\\+$"),
    -matches("^Margin_CD3\\+/TIGIT-/PD1\\+/LAG3\\+$"),
    
    # Liver
    -matches("^Liver_CD3\\+/TIGIT-/PD1-/LAG3-/CTLA4-/FOXP3-$"),
    -matches("^Liver_CD3\\+/TIGIT\\+/PD1-/LAG3-/CTLA4-/FOXP3-$"),
    -matches("^Liver_CD3\\+/TIGIT-/PD1\\+/LAG3-/CTLA4-/FOXP3-$"),
    -matches("^Liver_CD3\\+/TIGIT-/PD1-/LAG3\\+/CTLA4-/FOXP3-$"),
    -matches("^Liver_CD3\\+/TIGIT-/PD1-/LAG3-/CTLA4\\+/FOXP3-$"),
    -matches("^Liver_CD3\\+/TIGIT\\+/PD1\\+/LAG3-$"),
    -matches("^Liver_CD3\\+/TIGIT\\+/PD1-/LAG3\\+$"),
    -matches("^Liver_CD3\\+/TIGIT-/PD1\\+/LAG3\\+$")
  )


panel_two_raw_data_prop <- panel_two_raw_data
saveRDS(panel_two_raw_data_prop, 
        file = "/mnt/8TB/Projects/PRECEDENCE/Anastasiia/processed_data/panel_two_raw_data_prop.rds")


