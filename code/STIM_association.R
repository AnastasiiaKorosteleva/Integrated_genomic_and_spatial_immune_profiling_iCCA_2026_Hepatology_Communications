Clinical  <- readRDS("/mnt/8TB/Projects/PRECEDENCE/Anastasiia/result_files/Clinical_STIM_Hanover.rds")


library(dplyr)
library(tidyr)
library(purrr)
library(stringr)

# =========================
# 1. Prepare clinical data
# =========================

table(clinical_df$Microvascular_invasion)
clinical_df <- Clinical %>%
  dplyr::mutate(
    STIM_Class = factor(STIM_Class),
    
    Age_at_diagnosis_years = as.numeric(Age_at_diagnosis_years),
    Tumordiameter_cm = as.numeric(`Tumordiameter (in cm)`),
    
    Gender = factor(Gender),
    
    Disease_stage_at_diagnosis = factor(Disease_stage_at_diagnosis),
    Histological_Grading = factor(Histological_Grading),
    
    T = factor(T),
    N = factor(N),
    M = factor(M),
    
    Microvascular_invasion = factor(
      `Mikrovascular invasion (V-Status)`,
      levels = c(0, 1, 2),
      labels = c("0", "1", "2")
    ),
    
    Perineural_invasion = factor(
      `Perineural invasion (Pn)`,
      levels = c(0, 1, 9),
      labels = c("Absent", "Present", "Unknown")
    ),
    
    Resection_margin = factor(
      `Resection margin (R0/R1/Rx)`,
      levels = c("0", "1", "2", "X"),
      labels = c("R0", "R1", "R2", "Rx")
    ),
    
    Tumor_number = factor(`Tumor number`),
    
    Duct = factor(Duct)
  )


# =========================
# 2. Define variables
# =========================

numeric_vars <- c(
  "Age_at_diagnosis_years",
  "Tumordiameter_cm"
)

factor_vars <- c(
  "Gender",
  "Disease_stage_at_diagnosis",
  "Histological_Grading",
  "T",
  "N",
  "M",
  "Microvascular_invasion",
  "Perineural_invasion",
  "Resection_margin",
  "Tumor_number",
  "Duct"
)

stim_classes <- levels(clinical_df$STIM_Class)


# =========================
# 3. Numeric variables:
#    Wilcoxon class vs rest
# =========================

test_numeric_one_vs_rest <- function(df, stim_class, var) {
  
  tmp <- df %>%
    dplyr::filter(!is.na(STIM_Class), !is.na(.data[[var]])) %>%
    dplyr::mutate(
      group = ifelse(STIM_Class == stim_class, stim_class, "Other")
    )
  
  n_class <- sum(tmp$group == stim_class)
  n_other <- sum(tmp$group == "Other")
  
  if (n_class < 3 | n_other < 3) {
    return(NULL)
  }
  
  x_class <- tmp %>%
    dplyr::filter(group == stim_class) %>%
    dplyr::pull(.data[[var]])
  
  x_other <- tmp %>%
    dplyr::filter(group == "Other") %>%
    dplyr::pull(.data[[var]])
  
  p <- wilcox.test(x_class, x_other)$p.value
  
  med_class <- median(x_class, na.rm = TRUE)
  med_other <- median(x_other, na.rm = TRUE)
  
  direction <- dplyr::case_when(
    med_class > med_other ~ "higher",
    med_class < med_other ~ "lower",
    TRUE ~ "same"
  )
  
  tibble(
    STIM_class = stim_class,
    parameter = var,
    level = "numeric",
    test = "Wilcoxon rank-sum",
    direction = direction,
    n_class = n_class,
    n_other = n_other,
    class_value = med_class,
    other_value = med_other,
    effect = med_class - med_other,
    p_value = p
  )
}


numeric_results <- purrr::map_dfr(
  stim_classes,
  function(stim_class) {
    purrr::map_dfr(
      numeric_vars,
      function(var) test_numeric_one_vs_rest(clinical_df, stim_class, var)
    )
  }
)


# =========================
# 4. Factor variables:
#    Fisher exact test for each level
#    Example:
#    STIM class vs others
#    level present vs level absent
# =========================

test_factor_level_one_vs_rest <- function(df, stim_class, var, level_value) {
  
  tmp <- df %>%
    dplyr::filter(!is.na(STIM_Class), !is.na(.data[[var]])) %>%
    dplyr::mutate(
      group = ifelse(STIM_Class == stim_class, stim_class, "Other"),
      has_level = .data[[var]] == level_value
    )
  
  tab <- table(tmp$group, tmp$has_level)
  
  # Need full 2 x 2 table
  if (!all(c(stim_class, "Other") %in% rownames(tab))) {
    return(NULL)
  }
  
  if (!all(c("FALSE", "TRUE") %in% colnames(tab))) {
    return(NULL)
  }
  
  tab <- tab[c(stim_class, "Other"), c("TRUE", "FALSE")]
  
  p <- fisher.test(tab)$p.value
  
  class_with_level <- tab[stim_class, "TRUE"]
  class_without_level <- tab[stim_class, "FALSE"]
  other_with_level <- tab["Other", "TRUE"]
  other_without_level <- tab["Other", "FALSE"]
  
  class_total <- class_with_level + class_without_level
  other_total <- other_with_level + other_without_level
  
  class_prop <- class_with_level / class_total
  other_prop <- other_with_level / other_total
  
  direction <- dplyr::case_when(
    class_prop > other_prop ~ "enriched",
    class_prop < other_prop ~ "depleted",
    TRUE ~ "same"
  )
  
  tibble(
    STIM_class = stim_class,
    parameter = var,
    level = as.character(level_value),
    test = "Fisher exact one-vs-rest",
    direction = direction,
    n_class = class_total,
    n_other = other_total,
    class_count = class_with_level,
    other_count = other_with_level,
    class_value = class_prop,
    other_value = other_prop,
    effect = class_prop - other_prop,
    p_value = p
  )
}


factor_results <- purrr::map_dfr(
  stim_classes,
  function(stim_class) {
    purrr::map_dfr(
      factor_vars,
      function(var) {
        
        levels_var <- clinical_df %>%
          dplyr::filter(!is.na(.data[[var]])) %>%
          dplyr::pull(.data[[var]]) %>%
          unique()
        
        purrr::map_dfr(
          levels_var,
          function(level_value) {
            test_factor_level_one_vs_rest(
              df = clinical_df,
              stim_class = stim_class,
              var = var,
              level_value = level_value
            )
          }
        )
      }
    )
  }
)


# =========================
# 5. Combine results + FDR
# =========================

association_results <- dplyr::bind_rows(
  numeric_results,
  factor_results
) %>%
  dplyr::mutate(
    p_adj_BH = p.adjust(p_value, method = "BH"),
    significant_FDR_0.05 = p_adj_BH < 0.05
  ) %>%
  dplyr::arrange(p_adj_BH, p_value)


# =========================
# 6. View significant results
# =========================



p_adj_sign <- association_results %>%
  dplyr::filter(significant_FDR_0.05) %>%
  dplyr::arrange(p_adj_BH)





p_val_sign <- association_results %>%
  dplyr::filter(p_value < 0.05) %>%
  dplyr::arrange(p_value) %>%
  dplyr::select(
    STIM_class,
    parameter,
    level,
    direction,
    n_class,
    n_other,
    class_count,
    other_count,
    class_value,
    other_value,
    effect,
    p_value,
    p_adj_BH,
    significant_FDR_0.05)



writexl::write_xlsx(
  p_val_sign,
  path = "/mnt/8TB/Projects/PRECEDENCE/Anastasiia/result_files/Clinical_STIM_Hanover.xlsx"
)
