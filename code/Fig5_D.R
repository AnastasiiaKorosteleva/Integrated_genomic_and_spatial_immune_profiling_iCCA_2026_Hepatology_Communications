################################################################################
library(grid)
library(readxl)
STIM.df <- read_excel("/mnt/8TB/Projects/PRECEDENCE/Anastasiia/result_files/STIM_GSVA.xlsx")


#####################################
##**** MPC count ****##
#####################################
normalized_counts=readRDS("/mnt/8TB/Projects/PRECEDENCE/JZhao/outputs/normalized.counts.Rds")
dim(normalized_counts)
head(colnames(normalized_counts))

sub.info.df=readRDS("/mnt/8TB/Projects/PRECEDENCE/JZhao/R.objects/sub.info.df.Rds")
colnames(sub.info.df)
dim(sub.info.df)

sub.info.df=sub.info.df[order(sub.info.df$PatID),]
all(sub.info.df$PatID==colnames(normalized_counts))


library(MCPcounter)
ExampleEstimates=MCPcounter.estimate(normalized_counts, featuresType="HUGO_symbols")
dim(ExampleEstimates)  # only HUGO_symbols gives result, maybe because of the gene names.
rownames(ExampleEstimates)

scaled.estimate = t(apply(ExampleEstimates, 1, scale))
rownames(scaled.estimate) <- rownames(ExampleEstimates)
colnames(scaled.estimate) <- colnames(ExampleEstimates)


library(dplyr)
library(ComplexHeatmap)


STIM.df <- STIM.df %>%
  dplyr::rename(PatID = PatientID)


# Merge STIM clusters into sub.info.df
sub.info.df = sub.info.df %>%
  left_join(STIM.df, by = "PatID")



# Check that order of PatID still matches column names of normalized_counts
sub.info.df = sub.info.df[match(colnames(normalized_counts), sub.info.df$PatID),]
stopifnot(all(sub.info.df$PatID == colnames(normalized_counts)))

# MCPcounter estimates
ExampleEstimates = MCPcounter.estimate(normalized_counts, featuresType = "HUGO_symbols")

# Scale the estimates
scaled.estimate = t(apply(ExampleEstimates, 1, scale))
rownames(scaled.estimate) = rownames(ExampleEstimates)
colnames(scaled.estimate) = colnames(ExampleEstimates)
sub.info.df$STIM_Class[sub.info.df$STIM_Class == "N.a."] <- NA

#Fig1A
# Heatmap
#png("/mnt/8TB/Projects/PRECEDENCE/Anastasiia/plots/Fig1A.png", width = 22, height = 6, units = 'in', res = 600)
Heatmap(scaled.estimate,
        column_split = sub.info.df$STIM_Class,  # now split by STIM clusters
        heatmap_legend_param = list(title = "Normalized \n expression"),
        top_annotation = HeatmapAnnotation(
          cluster = anno_block(gp = gpar(fill = 2:4),
                               labels_gp = gpar(col = "white", fontsize = 10)),
         # STIM = sub.info.df$Cluster,
          TLO = ifelse(sub.info.df$TLO == 0, "No", "Yes"),
          Gender = ifelse(sub.info.df$Gender == 0, "F", "M"),
          Stroma = sub.info.df$Tu_morphology,
          Duct_size = sub.info.df$duct.size,
          annotation_name_gp = gpar(fontsize = 10)),
        column_names_gp = grid::gpar(fontsize = 10, fontface = "bold"),
        show_row_names = TRUE,
        show_column_names = TRUE,
        row_gap = unit(0, "mm"),
        column_gap = unit(1, "mm"),
        border = TRUE)
#dev.off()
###############################################################################


library(dplyr)
library(purrr)
library(stringr)

## =========================
## 1) Prepare data (samples × cell types) + merge STIM
## =========================

mcp_df <- as.data.frame(t(scaled.estimate), stringsAsFactors = FALSE)
mcp_df$PatID <- rownames(mcp_df)

df <- mcp_df %>%
 dplyr:: inner_join(sub.info.df %>%dplyr::  select(PatID, STIM_Class), by = "PatID")

# cell-type columns = all numeric features only (exclude IDs / class)
cell_types <- setdiff(colnames(df), c("PatID", "STIM_Class"))

# coerce to numeric safely (character -> numeric; non-numeric becomes NA)
df <- df %>%
  dplyr:: mutate(across(all_of(cell_types), ~ suppressWarnings(as.numeric(.x))))

# keep only truly numeric columns (after coercion)
cell_types <- cell_types[sapply(df[cell_types], is.numeric)]

## =========================
## 2) Function: class vs all others (Wilcoxon + BH-FDR)
## =========================

run_wilcox_vs_rest <- function(class_name) {
  
  res <- lapply(cell_types, function(cell) {
    
    x <- df %>% filter(STIM_Class == class_name) %>% pull(cell)
    y <- df %>% filter(STIM_Class != class_name) %>% pull(cell)
    
    x <- x[!is.na(x)]
    y <- y[!is.na(y)]
    
    if (length(x) < 3 || length(y) < 3) return(NULL)
    
    wt <- wilcox.test(x, y, exact = FALSE)
    
    data.frame(
      STIM_Class = class_name,
      Cell_Type  = cell,
      n_in       = length(x),
      n_out      = length(y),
      median_in  = median(x),
      median_out = median(y),
      p_value    = unname(wt$p.value)
    )
  })
  
  out <- bind_rows(res)
  if (nrow(out) == 0) return(out)
  
  out %>%dplyr::  mutate(FDR = p.adjust(p_value, method = "BH"))
}

## =========================
## 3) Run for all classes
## =========================

stim_classes <- unique(df$STIM_Class)

results_all <- map_dfr(stim_classes, run_wilcox_vs_rest)

## =========================
## 4) Add direction + sort
## =========================

results_all <- results_all %>%
  dplyr::mutate(
    direction = case_when(
      median_in > median_out ~ "Higher_in_class",
      median_in < median_out ~ "Lower_in_class",
      TRUE ~ "No_difference"
    )
  ) %>%
  dplyr:: arrange(STIM_Class, FDR)

results_sig <- results_all %>%  dplyr::filter(!is.na(FDR) & FDR < 0.05)

View(results_sig)



## =========================

results_sig <- results_all %>%
  dplyr::filter(FDR < 0.05)




library(dplyr)

# split into 4 separate tables (only classes that are present)
tables_by_class <- results_sig %>%
  group_split(STIM_Class) %>%
  setNames(results_sig %>% dplyr::distinct(STIM_Class) %>% pull(STIM_Class))

Hepatic_Stem_like   <- tables_by_class[["Hepatic_Stem_like"]]
Immune_Classical    <- tables_by_class[["Immune_Classical"]]
Inflammatory_Stroma <- tables_by_class[["Inflammatory_Stroma"]]
Tumor_Classical     <- tables_by_class[["Tumor_Classical"]]

# view them
View(Hepatic_Stem_like)
View(Immune_Classical)
View(Inflammatory_Stroma)
View(Tumor_Classical)

################################################################################




run_fisher <- function(df, variable, level_positive, test_name) {
  
  results <- list()
  
  for (stim in unique(df$STIM_Class)) {
    
    df$in_class <- ifelse(df$STIM_Class == stim, "in", "out")
    
    tab <- table(df[[variable]] == level_positive, df$in_class)
    
    if (!all(c("TRUE", "FALSE") %in% rownames(tab))) next
    if (!all(c("in", "out") %in% colnames(tab))) next
    
    tab <- tab[c("TRUE", "FALSE"), c("in", "out"), drop = FALSE]
    
    ft <- fisher.test(tab)
    
    results[[stim]] <- data.frame(
      STIM_Class = stim,
      Test = test_name,
      Variable = variable,
      Level = as.character(level_positive),
      Odds_Ratio = as.numeric(ft$estimate),
      P_value = ft$p.value,
      stringsAsFactors = FALSE
    )
  }
  
  bind_rows(results)
}

# ---- DUCT SIZE ----
df_duct <- sub.info.df %>%
  filter(duct.size %in% c("small", "large"))

res_duct <- bind_rows(
  run_fisher(df_duct, "duct.size", "small", "Duct_size"),
  run_fisher(df_duct, "duct.size", "large", "Duct_size")
)

# ---- GENDER ----
df_gender <- sub.info.df %>%
  filter(Gender %in% c(0, 1))

res_gender <- bind_rows(
  run_fisher(df_gender, "Gender", 1, "Gender"),
  run_fisher(df_gender, "Gender", 0, "Gender")
)

# ---- FINAL TABLE ----
final_results <- bind_rows(res_duct, res_gender) %>%
  dplyr::group_by(Test) %>%
  dplyr::mutate(FDR = p.adjust(P_value, method = "BH")) %>%
  dplyr::ungroup() %>%
  dplyr::mutate(Direction = dplyr::case_when(
    Odds_Ratio > 1 & FDR < 0.05 ~ "Enriched",
    Odds_Ratio < 1 & FDR < 0.05 ~ "Depleted",
    TRUE ~ "NS"
  )) %>%
  dplyr::arrange(Test, STIM_Class, Level)

View(final_results)
#################################################################################

