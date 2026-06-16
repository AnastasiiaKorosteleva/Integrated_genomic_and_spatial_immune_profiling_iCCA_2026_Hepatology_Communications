maf_final <- readRDS("/mnt/8TB/Projects/PRECEDENCE/Anastasiia/result_files/maf_final.rds")
length(unique(maf_final$FMI_SAMPLE_ID_clean))
#131




STIM_GSVA <- read_excel("/mnt/8TB/Projects/PRECEDENCE/Anastasiia/result_files/STIM_GSVA.xlsx")

STIM <- STIM_GSVA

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
Clinical <- merge(Clinical, STIM, by.x="Tumor_Sample_Barcode", by.y="PatientID")

##############################################################################




# =========================
# Clinical summary table by STIM class
# Save as PNG
# =========================

library(dplyr)
library(tidyr)
library(gridExtra)
library(grid)

# -------------------------
# Output file
# -------------------------

out_png <- "/mnt/8TB/Projects/PRECEDENCE/Anastasiia/code/TIGIT_paper/plots/CLinical_table.png"


# -------------------------
# STIM class order
# -------------------------

stim_levels <- c(
  "Desert_like",
  "Hepatic_Stem_like",
  "Immune_Classical",
  "Inflammatory_Stroma",
  "Tumor_Classical"
)

Clinical <- Clinical %>%
  dplyr::mutate(
    STIM_Class = factor(STIM_Class, levels = stim_levels)
  ) %>%
  dplyr::filter(!is.na(STIM_Class))

# -------------------------
# Helper functions
# -------------------------

median_range <- function(x) {
  x <- suppressWarnings(as.numeric(x))
  x <- x[!is.na(x)]
  
  if (length(x) == 0) return("")
  
  med <- round(median(x), 1)
  min_x <- round(min(x), 1)
  max_x <- round(max(x), 1)
  
  med <- ifelse(med %% 1 == 0, as.integer(med), med)
  min_x <- ifelse(min_x %% 1 == 0, as.integer(min_x), min_x)
  max_x <- ifelse(max_x %% 1 == 0, as.integer(max_x), max_x)
  
  paste0(med, " (", min_x, "-", max_x, ")")
}

format_n_percent <- function(n, denom) {
  if (is.na(n)) n <- 0
  
  pct <- ifelse(denom == 0, 0, round(100 * n / denom, 1))
  pct <- ifelse(pct %% 1 == 0, as.integer(pct), pct)
  
  paste0(n, " (", pct, ")")
}

clean_category <- function(x) {
  x <- as.character(x)
  x[is.na(x) | x == "" | x == "NA" | x == "N/A" | x == "N.A."] <- "N.A."
  x
}

# -------------------------
# Continuous summary
# -------------------------

summarise_continuous <- function(data, variable, section_name, row_name) {
  
  n_all <- nrow(data)
  stim_counts <- table(data$STIM_Class)
  
  all_cases <- data %>%
    dplyr::summarise(value = median_range(.data[[variable]])) %>%
    dplyr::mutate(
      section = section_name,
      characteristic = row_name,
      group = paste0("All cases\n(n = ", n_all, ")")
    )
  
  by_stim <- data %>%
    dplyr::group_by(STIM_Class) %>%
    dplyr::summarise(
      value = median_range(.data[[variable]]),
      .groups = "drop"
    ) %>%
    dplyr::mutate(
      section = section_name,
      characteristic = row_name,
      group = paste0(
        as.character(STIM_Class),
        "\n(n = ",
        as.integer(stim_counts[as.character(STIM_Class)]),
        ")"
      )
    ) %>%
    dplyr::select(section, characteristic, group, value)
  
  dplyr::bind_rows(all_cases, by_stim)
}

# -------------------------
# Categorical summary
# -------------------------

summarise_categorical <- function(
    data,
    variable,
    section_name,
    category_order = NULL,
    remove_na_level = FALSE
) {
  
  n_all <- nrow(data)
  stim_counts <- table(data$STIM_Class)
  
  data_cat <- data %>%
    dplyr::mutate(category = clean_category(.data[[variable]]))
  
  if (remove_na_level) {
    data_cat <- data_cat %>%
      dplyr::filter(category != "N.A.")
  }
  
  if (!is.null(category_order)) {
    data_cat <- data_cat %>%
      dplyr::mutate(category = factor(category, levels = category_order))
  }
  
  all_cases <- data_cat %>%
    dplyr::count(category, name = "n", .drop = FALSE) %>%
    dplyr::mutate(
      value = mapply(format_n_percent, n, n_all),
      section = section_name,
      characteristic = as.character(category),
      group = paste0("All cases\n(n = ", n_all, ")")
    ) %>%
    dplyr::filter(!is.na(characteristic)) %>%
    dplyr::select(section, characteristic, group, value)
  
  by_stim <- data_cat %>%
    dplyr::group_by(STIM_Class, category) %>%
    dplyr::summarise(n = dplyr::n(), .groups = "drop") %>%
    tidyr::complete(
      STIM_Class,
      category,
      fill = list(n = 0)
    ) %>%
    dplyr::group_by(STIM_Class) %>%
    dplyr::mutate(
      denom = as.integer(stim_counts[as.character(STIM_Class)]),
      value = mapply(format_n_percent, n, denom)
    ) %>%
    dplyr::ungroup() %>%
    dplyr::mutate(
      section = section_name,
      characteristic = as.character(category),
      group = paste0(
        as.character(STIM_Class),
        "\n(n = ",
        as.integer(stim_counts[as.character(STIM_Class)]),
        ")"
      )
    ) %>%
    dplyr::filter(!is.na(characteristic)) %>%
    dplyr::select(section, characteristic, group, value)
  
  dplyr::bind_rows(all_cases, by_stim)
}

# -------------------------
# Build table
# -------------------------

summary_table_long <- dplyr::bind_rows(
  
  summarise_continuous(
    Clinical,
    variable = "Age_at_diagnosis_years",
    section_name = "Age (years)",
    row_name = "Median (range)"
  ),
  
  summarise_categorical(
    Clinical,
    variable = "Gender",
    section_name = "Gender, n (%)",
    category_order = c("Male", "Female"),
    remove_na_level = TRUE
  ),
  
  summarise_continuous(
    Clinical,
    variable = "OS_exact",
    section_name = "Survival (month)",
    row_name = "Median (range)"
  ),
  
  summarise_categorical(
    Clinical,
    variable = "Tu_morphology",
    section_name = "Histology, n (%)"
  ),
  
  summarise_categorical(
    Clinical,
    variable = "Duct",
    section_name = "Duct type, n (%)"
  ),
  
  summarise_categorical(
    Clinical,
    variable = "Disease_stage_at_diagnosis",
    section_name = "Tumor Stage, n (%)"
  ),
  
  summarise_categorical(
    Clinical,
    variable = "Histological_Grading",
    section_name = "Tumor Grade, n (%)"
  ),
  
  summarise_categorical(
    Clinical,
    variable = "TLO",
    section_name = "TLO, n (%)"
  )
)

# -------------------------
# Wide table
# -------------------------

summary_table_wide <- summary_table_long %>%
  tidyr::pivot_wider(
    names_from = group,
    values_from = value
  )

summary_table_display <- summary_table_wide %>%
  dplyr::group_by(section) %>%
  dplyr::mutate(section = ifelse(dplyr::row_number() == 1, section, "")) %>%
  dplyr::ungroup()


# -------------------------
# Prepare plot table
# -------------------------

plot_table <- summary_table_display

colnames(plot_table)[1] <- "section"
colnames(plot_table)[2] <- ""

plot_table <- as.data.frame(plot_table)
plot_table[is.na(plot_table)] <- ""

# -------------------------
# Table theme
# -------------------------

blue <- "#4F93C5"
light_blue <- "#DDEAF5"
white <- "white"
black <- "black"

table_theme <- gridExtra::ttheme_minimal(
  base_size = 10,
  core = list(
    fg_params = list(
      hjust = 0.5,
      x = 0.5,
      fontsize = 9,
      col = black
    ),
    bg_params = list(
      fill = white,
      col = white
    )
  ),
  colhead = list(
    fg_params = list(
      hjust = 0.5,
      x = 0.5,
      fontsize = 9,
      fontface = "bold",
      col = white
    ),
    bg_params = list(
      fill = blue,
      col = white
    )
  )
)

table_grob <- gridExtra::tableGrob(
  plot_table,
  rows = NULL,
  theme = table_theme
)

# -------------------------
# Style body cells
# -------------------------

for (i in seq_along(table_grob$grobs)) {
  
  grob_name <- table_grob$layout$name[i]
  grob_row <- table_grob$layout$t[i]
  grob_col <- table_grob$layout$l[i]
  
  # Body background
  if (grepl("core-bg", grob_name)) {
    
    data_row <- grob_row - 1
    
    if (grob_col == 1 && plot_table[data_row, 1] != "") {
      table_grob$grobs[[i]]$gp$fill <- blue
      table_grob$grobs[[i]]$gp$col <- white
    }
    
    if (grob_col == 2) {
      table_grob$grobs[[i]]$gp$fill <- light_blue
      table_grob$grobs[[i]]$gp$col <- white
    }
    
    if (grob_col > 2) {
      table_grob$grobs[[i]]$gp$fill <- white
      table_grob$grobs[[i]]$gp$col <- white
    }
  }
  
  # Body text
  if (grepl("core-fg", grob_name)) {
    
    data_row <- grob_row - 1
    
    table_grob$grobs[[i]]$x <- grid::unit(0.5, "npc")
    table_grob$grobs[[i]]$hjust <- 0.5
    
    # Important fix: remove font if fontface is used internally
    table_grob$grobs[[i]]$gp$font <- NULL
    
    if (grob_col == 1 && plot_table[data_row, 1] != "") {
      table_grob$grobs[[i]]$gp$col <- white
    } else {
      table_grob$grobs[[i]]$gp$col <- black
    }
  }
  
  # Header text
  if (grepl("colhead-fg", grob_name)) {
    
    table_grob$grobs[[i]]$x <- grid::unit(0.5, "npc")
    table_grob$grobs[[i]]$hjust <- 0.5
    
    # Important fix: remove font before setting style
    table_grob$grobs[[i]]$gp$font <- NULL
    table_grob$grobs[[i]]$gp$col <- white
    table_grob$grobs[[i]]$gp$fontface <- "bold"
  }
}

# -------------------------
# Adjust column widths
# -------------------------

n_cols <- ncol(plot_table)

table_grob$widths <- grid::unit(
  c(
    1.4,
    1.25,
    rep(1.35, n_cols - 2)
  ),
  "in"
)

# -------------------------
# Save PNG
# -------------------------

png(
  filename = out_png,
  width = 3300,
  height = 2100,
  res = 300
)

grid::grid.newpage()
grid::grid.draw(table_grob)

dev.off()

# -------------------------
# Show table in R plotting window
# -------------------------

grid::grid.newpage()
grid::grid.draw(table_grob)

# -------------------------
# Save EPS
# -------------------------

out_eps <- sub("\\.png$", ".eps", out_png)

grDevices::cairo_ps(
  filename = out_eps,
  width = 11,
  height = 7,
  onefile = FALSE,
  fallback_resolution = 600
)

grid::grid.newpage()
grid::grid.draw(table_grob)

dev.off()

cat("Saved EPS:", out_eps, "\n")
################################################################################


library(dplyr)
library(survival)
library(survminer)

# ------------------------------------------------------------
# 1. Find patients with MTAP mutation
# ------------------------------------------------------------

mtap_patients <- maf_final %>%
  filter(Hugo_Symbol == "MTAP-loss") %>%
  pull(Tumor_Sample_Barcode) %>%
  unique()
mtap_patients <- na.omit(mtap_patients)
mtap_patients
# ------------------------------------------------------------
# 2. Prepare clinical survival dataframe
# ------------------------------------------------------------

km_df <- Clinical %>%
dplyr::  select(
    Tumor_Sample_Barcode,
    Status,
    OS_exact
  ) %>%
  dplyr::  mutate(
    Status = as.numeric(Status),
    OS_exact = as.numeric(OS_exact),
    MTAP_status = ifelse(
      Tumor_Sample_Barcode %in% mtap_patients,
      "MTAP mutated",
      "MTAP wildtype"
    ),
    MTAP_status = factor(MTAP_status, levels = c("MTAP wildtype", "MTAP mutated"))
  ) %>%
  dplyr::  filter(
    !is.na(OS_exact),
    !is.na(Status),
    Status %in% c(0, 1)
  )

# ------------------------------------------------------------
# 3. Check patient numbers
# ------------------------------------------------------------

table(km_df$MTAP_status)
table(km_df$MTAP_status, km_df$Status)

# ------------------------------------------------------------
# 4. Kaplan-Meier model
# ------------------------------------------------------------

fit_mtap <- survfit(
  Surv(OS_exact, Status) ~ MTAP_status,
  data = km_df
)

# ------------------------------------------------------------
# 5. Plot
# ------------------------------------------------------------
png("/mnt/8TB/Projects/PRECEDENCE/Anastasiia/code/fit_mtap.png")
ggsurvplot(
  fit_mtap,
  data = km_df,
  pval = TRUE,
  conf.int = FALSE,
  risk.table = TRUE,
  risk.table.height = 0.25,
  xlab = "Overall survival, months",
  ylab = "Overall survival probability",
  legend.title = "",
  legend.labs = c("MTAP wildtype", "MTAP mutated"),
  palette = c("#4D4D4D", "#D55E00"),
  ggtheme = theme_classic()
)
dev.off()


# ------------------------------------------------------------
# 6. Calculate median overall survival (mOS)
# ------------------------------------------------------------

mos_mtap <- surv_median(fit_mtap)

mos_mtap
