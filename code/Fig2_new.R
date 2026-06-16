library(dplyr)
library(tidyr)
library(readr)
library(ggplot2)


# Load density matrix
panel_data <- readRDS("/mnt/8TB/Projects/PRECEDENCE/Anastasiia/processed_data/panel_two_raw_data_prop.rds")

# Load STIM class annotations
stim_classes <- read_excel("/mnt/8TB/Projects/PRECEDENCE/Anastasiia/result_files/STIM_GSVA.xlsx")



merged_data <- merge(panel_data, stim_classes, by.x="PatID", by.y="PatientID", all=TRUE)

#delete samples without seq
merged_data <- merged_data[!is.na(merged_data$STIM_Class), ]
dim(merged_data)

# Set parameters
positions <- c("Core", "Stroma", "Margin", "Liver")
cell.types <- gsub(paste0("^", positions, collapse="|"), "", grep(paste(positions, collapse="|"), colnames(panel_data), value = TRUE))
cell.types <- unique(gsub("^[^_]+_", "", cell.types))  # remove Core_, Stroma_, etc
cell.types <- gsub("^_", "", cell.types)


#rename PROP!
# cell.types
# [1] "Total Cells"             "CD34+"                   "AE13+"                   "CD3+"                    "CD3-/AE13-/CD34-"       
# [6] "CD3-/AE13-/CD34-/TIGIT+" "CD3-/AE13-/CD34-/CTLA4+" "AE13_TIGIT_prop"         "CD3_IC_neg_prop"         "CD3_TIGIT_prop"         
# [11] "CD3_PD1_prop"            "CD3_LAG3_prop"           "CD3_CTLA4_prop"          "CD3_TIGIT_PD1_prop"      "CD3_TIGIT_LAG3_prop"    
# [16] "CD3_PD1_LAG3_prop"      
# > 



stim_levels <- unique(merged_data$STIM_Class)

# Initialize arrays
den.rs <- array(NA, dim = c(length(cell.types), length(positions), length(stim_levels)),
                dimnames = list(cell.types, positions, stim_levels))
median.in.rs <- den.rs
median.out.rs <- den.rs

# Loop through each STIM class
for (k in seq_along(stim_levels)) {
  current_class <- stim_levels[k]
  merged_data$stim_group <- ifelse(merged_data$STIM_Class == current_class, "in", "out")
  
  for (i in seq_along(cell.types)) {
    for (j in seq_along(positions)) {
      col_name <- paste0(positions[j], "_", cell.types[i])
      if (!col_name %in% colnames(merged_data)) next
      
      test.df <- merged_data %>%
        dplyr::select(stim_group, !!sym(col_name)) %>%
        filter(complete.cases(.))
      
      p_val <- tryCatch({
        wilcox.test(
          test.df[test.df$stim_group == "in", 2],
          test.df[test.df$stim_group == "out", 2]
        )$p.value
      }, error = function(e) NA)
      
      den.rs[i, j, k] <- p_val
      median.in.rs[i, j, k] <- median(test.df[test.df$stim_group == "in", 2])
      median.out.rs[i, j, k] <- median(test.df[test.df$stim_group == "out", 2])
    }
  }
}

# Adjust p-values with BH correction, keeping 3D structure
den.rs.adj <- array(NA, dim = dim(den.rs), dimnames = dimnames(den.rs))
for (k in seq_along(stim_levels)) {
  den.rs.adj[,,k] <- t(apply(den.rs[,,k], 1, p.adjust, method = "BH"))
}

# Directional significance (p <= 0.1 and direction)
up <- median.in.rs > median.out.rs & den.rs.adj <= 0.1
down <- median.in.rs < median.out.rs & den.rs.adj <= 0.1



# Categorize p-values
categorize_p <- function(p) {
  if (is.na(p)) "NA"
  else if (p <= 0.001) "***"
  else if (p <= 0.01) "**"
  else if (p <= 0.05) "*"
  else "NS"
}

# Generate result matrices for plotting
final_plot_matrices <- lapply(seq_along(stim_levels), function(k) {
  p.cat <- apply(den.rs.adj[,,k], c(1,2), categorize_p)
  dir.cat <- matrix("NS", nrow=nrow(p.cat), ncol=ncol(p.cat),
                    dimnames = list(rownames(p.cat), colnames(p.cat)))
  
  for (i in 1:nrow(p.cat)) {
    for (j in 1:ncol(p.cat)) {
      if (p.cat[i,j] != "NS") {
        dir.cat[i,j] <- ifelse(median.in.rs[i,j,k] > median.out.rs[i,j,k], paste0("⬆ ", p.cat[i,j]),
                               paste0("⬇ ", p.cat[i,j]))
      }
    }
  }
  return(dir.cat)
})
names(final_plot_matrices) <- stim_levels



final_plot_matrices <- lapply(final_plot_matrices, function(mat) {
  rownames(mat) <- gsub("_prop", "", rownames(mat))
  return(mat)
})




################################################################################
#Plot
################################################################################
# Define custom background colors for significance + direction
bg_colors <- c("NS" = "lightgrey",
               "⬆ *" = "#FFCC99",
               "⬆ **" = "#FFCC99",
               "⬆ ***" = "#FFCC99",
               "⬇ *" = "#99FF99",
               "⬇ **" = "#99FF99",
               "⬇ ***" = "#99FF99")
# Plotting function for a single STIM class

plot_stim_class <- function(stim_name, mat) {
  # Ensure input is a matrix
  mat <- as.matrix(mat)
  
  # Convert to data frame and add cell types
  df <- as.data.frame(mat)
  df$Cell_Type <- rownames(df)
  df <- df[, c("Cell_Type", setdiff(colnames(df), "Cell_Type"))]
  
  # Reshape to long format
  df <- df %>%
    pivot_longer(cols = -Cell_Type, names_to = "Tissue", values_to = "Pvalue") %>%
    mutate(text = ifelse(Pvalue == "NS" | is.na(Pvalue), "", Pvalue))
  
  # Set factor levels for consistent ordering
  df$Cell_Type <- factor(df$Cell_Type, levels = rev(unique(df$Cell_Type)))
  df$Tissue <- factor(df$Tissue, levels = c("Core", "Stroma", "Margin", "Liver"))
  
  # Plot
  ggplot(df, aes(x = Tissue, y = Cell_Type, fill = Pvalue)) +
    geom_tile(color = "black") +
    geom_text(aes(label = text), color = "black", size = 5) +
    scale_fill_manual(values = bg_colors, na.value = "white", guide = "none") +
    theme_minimal() +
    theme(
      axis.text.x = element_text(size = 11, face = "bold"),
      axis.text.y = element_text(size = 11, face = "bold"),
      panel.grid = element_blank()
    ) +
    labs(title = paste("STIM class:", stim_name), x = NULL, y = NULL)}




#################################################################################


plot_stim_class("Inflammatory_Stroma", final_plot_matrices[["Inflammatory_Stroma"]])
plot_stim_class("Hepatic_Stem_like", final_plot_matrices[["Hepatic_Stem_like"]])


plot_stim_class("Tumor_Classical" , final_plot_matrices[["Tumor_Classical" ]])
plot_stim_class("Immune_Classical", final_plot_matrices[["Immune_Classical"]])
plot_stim_class("Desert_like", final_plot_matrices[["Desert_like"]])




library(cowplot)

add_left_margin <- function(p) {
  p + theme(plot.margin = margin(t = 5.5, r = 5.5, b = 5.5, l = 20))  # left = 10 pt (~2mm)
}


p1 <- add_left_margin(plot_stim_class("Inflammatory_Stroma", final_plot_matrices[["Inflammatory_Stroma"]]))
p4 <- add_left_margin(plot_stim_class("Hepatic_Stem_like", final_plot_matrices[["Hepatic_Stem_like"]]))
p3 <- add_left_margin(plot_stim_class("Tumor_Classical", final_plot_matrices[["Tumor_Classical"]]))
p2 <- add_left_margin(plot_stim_class("Immune_Classical", final_plot_matrices[["Immune_Classical"]]))
p5 <- add_left_margin(plot_stim_class("Desert_like", final_plot_matrices[["Desert_like"]]))


combined <- plot_grid(p1, p2, p3, p4, p5, ncol = 2, labels = "AUTO")



ggsave(
  "/mnt/8TB/Projects/PRECEDENCE/Anastasiia/code/TIGIT_paper/plots/fig2-mIHC.png",
  combined,
  width = 16,
  height = 20,
  dpi = 300,
  bg = "white"
)


# Save as EPS
ggsave(
  filename = "/mnt/8TB/Projects/PRECEDENCE/Anastasiia/code/TIGIT_paper/plots/fig2-mIHC.eps",
  plot = combined,
  width = 16,
  height = 20,
  bg = "white",
  device = cairo_ps  # Use cairo_ps for better quality EPS
)


################################################################################
#Oncoplot for a poster:
# 1. Remove row 2 from every table
final_plot_matrices <- lapply(final_plot_matrices, function(tbl) {
  if (nrow(tbl) >= 2) {
    tbl <- tbl[-2, , drop = FALSE]
  }
  tbl
})

# 2. Identify rows that are entirely "NS" and common across all tables
# Find rownames (or indices) that are all "NS" in each table
all_ns_rows <- lapply(final_plot_matrices, function(tbl) {
  which(apply(tbl, 1, function(x) all(x == "NS")))
})

# Intersect to get rows that are "NS" in ALL tables
common_ns_rows <- Reduce(intersect, all_ns_rows)

# 3. Remove these common "NS" rows from all tables
final_plot_matrices <- lapply(final_plot_matrices, function(tbl) {
  tbl <- tbl[setdiff(seq_len(nrow(tbl)), common_ns_rows), , drop = FALSE]
  tbl
})

################################################################################



library(cowplot)

add_left_margin <- function(p) {
  p + theme(plot.margin = margin(t = 5.5, r = 5.5, b = 5.5, l = 20))  # left = 10 pt (~2mm)
}


p1 <- add_left_margin(plot_stim_class("Inflammatory_Stroma", final_plot_matrices[["Inflammatory_Stroma"]]))
p4 <- add_left_margin(plot_stim_class("Hepatic_Stem_like", final_plot_matrices[["Hepatic_Stem_like"]]))
p2 <- add_left_margin(plot_stim_class("Immune_Classical", final_plot_matrices[["Immune_Classical"]]))



combined <- plot_grid(p4, p2, p1, nrow = 1, labels = "AUTO")


png("/mnt/8TB/Projects/PRECEDENCE/Anastasiia/code/TIGIT_paper/plots/fig2-poster.png", width = 19, height = 3, units = 'in', res = 300)
combined
dev.off()
