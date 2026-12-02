
###Clusters with CIBERSORT_estimate_purity_ICP_immunegenes analysis

getwd()
setwd(dir = "/Users/wendw/Desktop/HNSCC/Immune_infiltration/cluster/")
library(tidyverse)
library(tidyr)
library(ggpubr)
library(ggplot2)

##cibersort and cluster

# ==========================================
# 1. Set the working directory and load R packages
# ==========================================

setwd(
  "/Users/wendw/Desktop/HNSCC/Immune_infiltration/cluster/cibersort/"
)

library(e1071)
library(parallel)
library(preprocessCore)
library(tidyverse)
library(ggplot2)

source("CIBERSORT.R")

# ==========================================
# 2. Read the expression matrix
# ==========================================

exp <- read.table(
  "tpms01A_log2.txt",
  sep = "\t",
  row.names = 1,
  check.names = FALSE,
  stringsAsFactors = FALSE,
  header = TRUE
)

dim(exp)

# Inspect the expression matrix
range(exp, na.rm = TRUE)

# Assume the original data are log2(TPM + 1)
# Convert back to linear TPM
exp_tpm <- 2^as.matrix(exp) - 1

# Inspect the back-transformed data
range(exp_tpm, na.rm = TRUE)

stopifnot(
  all(is.finite(exp_tpm)),
  all(exp_tpm >= 0)
)

# Save the linear TPM matrix
write.table(
  exp_tpm,
  "tpms01A_linear.txt",
  sep = "\t",
  row.names = TRUE,
  col.names = NA,
  quote = FALSE
)

# ==========================================
# 3. CIBERSORT immune cell infiltration analysis
# ==========================================

sig_matrix <- "LM22.txt"

mixture_file <- "tpms01A_linear.txt"

set.seed(123)

res_cibersort <- CIBERSORT(
  sig_matrix,
  mixture_file,
  perm = 100,
  QN = FALSE
)

# Convert to a data frame
res_cibersort <- as.data.frame(res_cibersort)

# Inspect the results
dim(res_cibersort)

head(res_cibersort)

colnames(res_cibersort)

# Save the complete results
write.table(
  res_cibersort,
  "CIBERSORT_LM22_full_results.txt",
  sep = "\t",
  row.names = TRUE,
  col.names = NA,
  quote = FALSE
)

# ==========================================
# 4. CIBERSORT quality control
# ==========================================

# Inspect the P-value distribution
summary(res_cibersort$`P-value`)

# Count samples
cat(
  "CIBERSORT samples:",
  nrow(res_cibersort), "\n"
)

cat(
  "P < 0.05 samples:",
  sum(res_cibersort$`P-value` < 0.05, na.rm = TRUE),
  "\n"
)
# Total CIBERSORT samples: 514

# Retain samples with P < 0.05
res_filtered <- res_cibersort %>%
  filter(`P-value` < 0.05)
# Number of samples with P < 0.05: 475

# Save the complete filtered results
write.table(
  res_filtered,
  "CIBERSORT_LM22_P005_results.txt",
  sep = "\t",
  row.names = TRUE,
  col.names = NA,
  quote = FALSE
)

# Extract the 22 immune cell types
ciber.res <- res_filtered[, 1:22, drop = FALSE]

# Retain immune cell types with all-zero abundance

dim(ciber.res)

# Save the immune cell abundance matrix
write.table(
  ciber.res,
  "ciber.res.txt",
  sep = "\t",
  row.names = TRUE,
  col.names = NA,
  quote = FALSE
)

# ==========================================
# 5. Read cluster assignments
# ==========================================

cluster <- read.table(
  "cluster.txt",
  sep = "\t",
  header = FALSE,
  stringsAsFactors = FALSE,
  check.names = FALSE
)

colnames(cluster) <- c("Sample", "Cluster")

# Inspect group assignments
head(cluster)

table(cluster$Cluster)

# Standardize group labels
cluster$group <- factor(
  as.character(cluster$Cluster),
  levels = c("1", "2"),
  labels = c("cluster A", "cluster B")
)

# Check group coding
stopifnot(!anyNA(cluster$group))

# ==========================================
# 6. Prepare CIBERSORT results
# ==========================================

ciber_data <- ciber.res %>%
  rownames_to_column("Sample")

# Standardize sample ID format
# Retain the first 16 characters (TCGA-XX-XXXX-01A)

ciber_data$Sample <- substr(
  gsub("\\.", "-", trimws(ciber_data$Sample)),
  1, 16
)

cluster$Sample <- substr(
  gsub("\\.", "-", trimws(cluster$Sample)),
  1, 16
)

# Check for duplicate samples
stopifnot(
  !anyDuplicated(ciber_data$Sample),
  !anyDuplicated(cluster$Sample)
)

# Check the number of matched samples
cat(
  "CIBERSORT and cluster matching samples",
  length(intersect(ciber_data$Sample, cluster$Sample)),
  "\n"
)

# Inspect unmatched samples
setdiff(ciber_data$Sample, cluster$Sample)

# ==========================================
# 7. Merge group assignments
# ==========================================

ciber_cluster <- inner_join(
  ciber_data,
  cluster[, c("Sample", "group")],
  by = "Sample"
)

# Inspect the merged results
dim(ciber_cluster)

head(ciber_cluster)

# Check sample counts in both groups
table(ciber_cluster$group)

# Ensure both groups are present
stopifnot(all(table(ciber_cluster$group) > 0))

# Save merged results
write.table(
  ciber_cluster,
  "TCGA_HNSCC_CIBERSORT_Cluster.txt",
  sep = "\t",
  row.names = FALSE,
  quote = FALSE
)

# ==========================================
# 8. Set a fixed order for the 22 immune cell types
# ==========================================

immune_order <- c(
  "B cells memory",
  "B cells naive",
  "Dendritic cells activated",
  "Dendritic cells resting",
  "Eosinophils",
  "Macrophages M0",
  "Macrophages M1",
  "Macrophages M2",
  "Mast cells activated",
  "Mast cells resting",
  "Monocytes",
  "Neutrophils",
  "NK cells activated",
  "NK cells resting",
  "Plasma cells",
  "T cells CD4 memory activated",
  "T cells CD4 memory resting",
  "T cells CD4 naive",
  "T cells CD8",
  "T cells follicular helper",
  "T cells gamma delta",
  "T cells regulatory (Tregs)"
)

# Check that all 22 immune cell types are present
missing_cells <- setdiff(
  immune_order,
  colnames(ciber_cluster)
)

print(missing_cells)

stopifnot(length(missing_cells) == 0)

# Arrange in the fixed order
ciber_cluster <- ciber_cluster[
  , c("Sample", "group", immune_order)
]

# ==========================================
# 9. Convert to long format
# ==========================================

ciber_long <- ciber_cluster %>%
  pivot_longer(
    cols = all_of(immune_order),
    names_to = "ImmuneCell",
    values_to = "Fraction"
  ) %>%
  mutate(
    ImmuneCell = factor(
      ImmuneCell,
      levels = immune_order
    ),
    group = factor(
      group,
      levels = c("cluster A", "cluster B")
    )
  )

head(ciber_long)

# Check missing values
sum(is.na(ciber_long$Fraction))

# Save long-format data
write.csv(
  ciber_long,
  "TCGA_HNSCC_CIBERSORT_Cluster_Long.csv",
  row.names = FALSE
)

# ==========================================
# 10. Define the significance annotation function
# ==========================================

p_to_star <- function(p) {
  
  case_when(
    is.na(p)   ~ "NA",
    p < 0.0001 ~ "****",
    p < 0.001  ~ "***",
    p < 0.01   ~ "**",
    p < 0.05   ~ "*",
    TRUE       ~ "ns"
  )
}

# ==========================================
# 11. Define a robust Wilcoxon test function
# ==========================================

safe_wilcox <- function(x, y) {
  
  x <- x[is.finite(x)]
  y <- y[is.finite(y)]
  
  if (length(x) == 0 || length(y) == 0) {
    return(NA_real_)
  }
  
  # If all values in both groups are identical
  if (length(unique(c(x, y))) == 1) {
    return(1)
  }
  
  wilcox.test(
    x,
    y,
    exact = FALSE
  )$p.value
}

# ==========================================
# 12. Compare the 22 immune cell types
# ==========================================

stat_result <- ciber_long %>%
  group_by(ImmuneCell) %>%
  summarise(
    
    N_A = sum(
      group == "cluster A" & is.finite(Fraction)
    ),
    
    N_B = sum(
      group == "cluster B" & is.finite(Fraction)
    ),
    
    Mean_A = mean(
      Fraction[group == "cluster A"],
      na.rm = TRUE
    ),
    
    Mean_B = mean(
      Fraction[group == "cluster B"],
      na.rm = TRUE
    ),
    
    Median_A = median(
      Fraction[group == "cluster A"],
      na.rm = TRUE
    ),
    
    Median_B = median(
      Fraction[group == "cluster B"],
      na.rm = TRUE
    ),
    
    raw_p = safe_wilcox(
      Fraction[group == "cluster A"],
      Fraction[group == "cluster B"]
    ),
    
    .groups = "drop"
  ) %>%
  mutate(
    
    # BH multiple-testing correction
    FDR = p.adjust(
      raw_p,
      method = "BH",
      n = length(immune_order)
    ),
    
    # Difference in medians
    Median_difference = Median_B - Median_A,
    
    # Determine the direction of differences based on medians
    Direction = case_when(
      Median_B > Median_A ~ "Higher in cluster B",
      Median_B < Median_A ~ "Higher in cluster A",
      TRUE ~ "Equal medians"
    ),
    
    # Raw P-value significance
    raw_p_signif = p_to_star(raw_p),
    
    # FDR significance
    FDR_signif = p_to_star(FDR)
    
  ) %>%
  arrange(ImmuneCell)

# Inspect statistical results for all 22 immune cell types
print(
  as.data.frame(stat_result),
  row.names = FALSE
)

# Save complete statistical results
write.csv(
  stat_result,
  "TCGA_HNSCC_CIBERSORT_Cluster_Wilcoxon_rawP_FDR.csv",
  row.names = FALSE
)

# ==========================================
# 13. Immune cell types significant by raw P-value
# ==========================================

sig_raw <- stat_result %>%
  filter(raw_p < 0.05) %>%
  arrange(raw_p)

print(
  as.data.frame(sig_raw),
  row.names = FALSE
)

# ==========================================
# 14. Immune cell types significant by FDR
# ==========================================

sig_FDR <- stat_result %>%
  filter(FDR < 0.05) %>%
  arrange(FDR)

print(
  as.data.frame(sig_FDR),
  row.names = FALSE
)

# Count significant immune cell types
cat(
  "raw P < 0.05：",
  nrow(sig_raw), "\n"
)

cat(
  "FDR < 0.05：",
  nrow(sig_FDR), "\n"
)

# Save significance results
write.csv(
  sig_raw,
  "TCGA_HNSCC_CIBERSORT_Cluster_rawP_significant.csv",
  row.names = FALSE
)

write.csv(
  sig_FDR,
  "TCGA_HNSCC_CIBERSORT_Cluster_FDR_significant.csv",
  row.names = FALSE
)

# ==========================================
# 15. Set plot colors
# ==========================================

cluster_colors <- c(
  "cluster A" = "#00A0C6",
  "cluster B" = "#E64B65"
)

# ==========================================
# 16. Set a common height for significance annotations
# ==========================================

y_max <- max(
  ciber_long$Fraction,
  na.rm = TRUE
)

# Extend the y-axis to at least 0.4
y_top <- max(
  0.4,
  ceiling(y_max * 1.12 / 0.1) * 0.1
)

# Place all significance stars at the top
stat_result$y_position <- y_top * 0.97

# ==========================================
# 17. Define a common plotting function
# ==========================================

plot_cibersort <- function(
    data,
    stats,
    signif_col,
    plot_title = NULL
) {
  
  stats$signif_label <- stats[[signif_col]]
  
  p <- ggplot(
    data,
    aes(
      x = ImmuneCell,
      y = Fraction,
      fill = group
    )
  ) +
    
    # Boxplot
    geom_boxplot(
      width = 0.75,
      position = position_dodge(width = 0.8),
      linewidth = 0.35,
      color = "black",
      outlier.shape = 16,
      outlier.size = 0.45,
      outlier.alpha = 0.8,
      outlier.colour = "black"
    ) +
    
    # Significance annotations at the top
    geom_text(
      data = stats,
      aes(
        x = ImmuneCell,
        y = y_position,
        label = signif_label
      ),
      inherit.aes = FALSE,
      size = 3.2,
      fontface = "bold",
      color = "black"
    ) +
    
    # Set group colors
    scale_fill_manual(
      values = cluster_colors,
      drop = FALSE
    ) +
    
    # Fix the order of immune cell types
    scale_x_discrete(
      limits = immune_order,
      drop = FALSE
    ) +
    
    # Configure the y-axis
    scale_y_continuous(
      breaks = seq(0, y_top, by = 0.1),
      expand = expansion(mult = c(0.01, 0.02))
    ) +
    
    coord_cartesian(
      ylim = c(0, y_top),
      clip = "off"
    ) +
    
    labs(
      x = NULL,
      y = "Fraction",
      fill = "group",
      title = plot_title
    ) +
    
    theme_classic(base_size = 12) +
    
    theme(
      
      axis.text.x = element_text(
        angle = 45,
        hjust = 1,
        vjust = 1,
        size = 10,
        color = "black"
      ),
      
      axis.text.y = element_text(
        size = 10,
        color = "black"
      ),
      
      axis.title.y = element_text(
        size = 12,
        color = "black"
      ),
      
      axis.line = element_line(
        linewidth = 0.5,
        color = "black"
      ),
      
      axis.ticks = element_line(
        linewidth = 0.4,
        color = "black"
      ),
      
      legend.position = "top",
      
      legend.direction = "horizontal",
      
      legend.title = element_text(
        size = 11
      ),
      
      legend.text = element_text(
        size = 11
      ),
      
      legend.key.size = grid::unit(
        0.4, "cm"
      ),
      
      plot.title = element_text(
        hjust = 0.5,
        size = 13,
        face = "bold"
      ),
      
      panel.grid = element_blank(),
      
      plot.margin = margin(
        10, 15, 10, 10
      )
    )
  
  return(p)
}

# ==========================================
# 18. Draw boxplots with raw P-value annotations
# ==========================================

p_raw <- plot_cibersort(
  data = ciber_long,
  stats = stat_result,
  signif_col = "raw_p_signif",
  plot_title = NULL
)

print(p_raw)

# Save PDF
ggsave(
  filename = "TCGA_HNSCC_CIBERSORT_Cluster_rawP.pdf",
  plot = p_raw,
  width = 15,
  height = 5.5,
  units = "in"
)

# Save high-resolution PNG
ggsave(
  filename = "TCGA_HNSCC_CIBERSORT_Cluster_rawP.png",
  plot = p_raw,
  width = 15,
  height = 5.5,
  units = "in",
  dpi = 600,
  bg = "white"
)

# ==========================================
# 19. Draw boxplots with FDR annotations
# ==========================================

p_FDR <- plot_cibersort(
  data = ciber_long,
  stats = stat_result,
  signif_col = "FDR_signif",
  plot_title = NULL
)

print(p_FDR)

# Save PDF
ggsave(
  filename = "TCGA_HNSCC_CIBERSORT_Cluster_FDR.pdf",
  plot = p_FDR,
  width = 15,
  height = 5.5,
  units = "in"
)

# Save high-resolution PNG
ggsave(
  filename = "TCGA_HNSCC_CIBERSORT_Cluster_FDR.png",
  plot = p_FDR,
  width = 15,
  height = 5.5,
  units = "in",
  dpi = 600,
  bg = "white"
)

####Benjamini–Hochberg BH of cluster of estimate and tumor purity

# ============================================================
# TCGA-HNSC molecular subtype analysis
# ESTIMATE Score + Tumor Purity
# Wilcoxon rank-sum test + BH-FDR
#
# cluster A: 384 patients
# cluster B: 130 patients
# ============================================================

# ============================================================
# 1. Set the working directory and load R packages
# ============================================================

setwd(
  "/Users/wendw/Desktop/HNSCC/Immune_infiltration/cluster/"
)

library(tidyverse)
library(tidyr)
library(ggpubr)
library(ggplot2)

# Create a new output directory
outdir <- "Cluster_ESTIMATE_TumorPurity_FDR"

dir.create(
  outdir,
  showWarnings = FALSE,
  recursive = TRUE
)

# ============================================================
# 2. Read the cluster assignment file
# ============================================================

cluster <- read.table(
  "cluster.txt",
  sep = "\t",
  row.names = NULL,
  check.names = FALSE,
  stringsAsFactors = FALSE,
  header = FALSE
)

colnames(cluster) <- c(
  "Sample_ID",
  "Cluster"
)

cluster$Sample_ID <- trimws(
  as.character(cluster$Sample_ID)
)

cluster$Cluster <- trimws(
  as.character(cluster$Cluster)
)

# Check group coding
stopifnot(
  !anyDuplicated(cluster$Sample_ID),
  all(cluster$Cluster %in% c("1", "2"))
)

cat("Cluster：\n")
print(table(cluster$Cluster))

# ============================================================
# 3. Read the ESTIMATE score file
# ============================================================

estimate <- read.table(
  "estimate.txt",
  sep = "\t",
  row.names = 1,
  check.names = FALSE,
  stringsAsFactors = FALSE,
  header = TRUE
)

# Transpose the matrix: samples in rows and scores in columns
estimate <- as.data.frame(t(estimate))

rownames(estimate) <- trimws(
  rownames(estimate)
)

cat("\nESTIMATE data：\n")
print(dim(estimate))

cat("\nESTIMATE cilnames：\n")
print(colnames(estimate))

# Check required columns
required_cols <- c(
  "StromalScore",
  "ImmuneScore",
  "ESTIMATEScore",
  "TumorPurity"
)

stopifnot(
  all(required_cols %in% colnames(estimate)),
  !anyDuplicated(rownames(estimate))
)

# ============================================================
# 4. Match cluster assignments by sample ID
# ============================================================

match_index <- match(
  rownames(estimate),
  cluster$Sample_ID
)

cat(
  "\n matched：",
  sum(!is.na(match_index)),
  "\n"
)

cat(
  "not matched：",
  sum(is.na(match_index)),
  "\n"
)

# Require successful matching of all 514 patients
stopifnot(
  nrow(estimate) == 514,
  nrow(cluster) == 514,
  !anyNA(match_index)
)

# Add original cluster assignments
estimate$group <- factor(
  cluster$Cluster[match_index],
  levels = c("1", "2"),
  labels = c("cluster A", "cluster B")
)

cat("\n Final Cluster group：\n")
print(table(estimate$group))

# Verify original group counts
stopifnot(
  !anyNA(estimate$group),
  sum(estimate$group == "cluster A") == 384,
  sum(estimate$group == "cluster B") == 130
)

# ============================================================
# 5. Standardize score names
# ============================================================

estimate <- estimate %>%
  dplyr::rename(
    "Stromal Score" = StromalScore,
    "Immune Score" = ImmuneScore,
    "ESTIMATE Score" = ESTIMATEScore,
    "Tumor Purity" = TumorPurity
  )

# Set the order of scores
variables <- c(
  "Immune Score",
  "Stromal Score",
  "ESTIMATE Score",
  "Tumor Purity"
)

# Convert to numeric values
for (v in variables) {
  
  estimate[[v]] <- as.numeric(
    as.character(estimate[[v]])
  )
}

# Inspect score distributions
cat("\n distribution：\n")
print(summary(estimate[, variables]))

# Check valid sample counts
cat("\n numbers of samples：\n")

print(
  sapply(
    estimate[, variables],
    function(x) sum(is.finite(x))
  )
)

# ============================================================
# 6. Convert to long-format plotting data
# ============================================================

estimate_long <- estimate %>%
  
  tibble::rownames_to_column("Sample_ID") %>%
  
  tidyr::pivot_longer(
    cols = all_of(variables),
    names_to = "es",
    values_to = "score"
  ) %>%
  
  dplyr::filter(
    is.finite(score),
    !is.na(group)
  )

estimate_long$es <- factor(
  estimate_long$es,
  levels = variables
)

# ============================================================
# 7. Wilcoxon rank-sum test
# Calculate raw P-values for the four measures
# ============================================================

stat_results <- dplyr::bind_rows(
  
  lapply(variables, function(v) {
    
    # cluster A
    x <- estimate[[v]][
      estimate$group == "cluster A"
    ]
    
    # cluster B
    y <- estimate[[v]][
      estimate$group == "cluster B"
    ]
    
    # Exclude missing and infinite values
    x <- x[is.finite(x)]
    y <- y[is.finite(y)]
    
    # Two-sided Wilcoxon rank-sum test
    p_value <- if (
      length(x) > 0 &&
      length(y) > 0 &&
      length(unique(c(x, y))) > 1
    ) {
      
      wilcox.test(
        x,
        y,
        alternative = "two.sided",
        exact = FALSE
      )$p.value
      
    } else {
      
      NA_real_
      
    }
    
    data.frame(
      
      Variable = v,
      
      Cluster_A_N = length(x),
      
      Cluster_B_N = length(y),
      
      Cluster_A_Median = if (
        length(x) > 0
      ) median(x) else NA_real_,
      
      Cluster_B_Median = if (
        length(y) > 0
      ) median(y) else NA_real_,
      
      Raw_P = p_value
    )
  })
)

# ============================================================
# 8. BH-FDR multiple-testing correction (key step)
# ============================================================

# Apply BH correction jointly to the following four measures:
# Immune Score
# Stromal Score
# ESTIMATE Score
# Tumor Purity

stat_results$FDR <- p.adjust(
  stat_results$Raw_P,
  method = "BH",
  n = length(variables)
)

# ============================================================
# 9. Generate significance stars for raw P-values and FDR
# ============================================================

p_to_star <- function(p) {
  
  dplyr::case_when(
    
    is.na(p)    ~ NA_character_,
    
    p <= 0.0001 ~ "****",
    
    p <= 0.001  ~ "***",
    
    p <= 0.01   ~ "**",
    
    p <= 0.05   ~ "*",
    
    TRUE        ~ "ns"
  )
}

stat_results <- stat_results %>%
  
  dplyr::mutate(
    
    Raw_signif = p_to_star(Raw_P),
    
    FDR_signif = p_to_star(FDR),
    
    Signif_changed = ifelse(
      Raw_signif == FDR_signif,
      "No",
      "Yes"
    ),
    
    Median_difference =
      Cluster_B_Median - Cluster_A_Median,
    
    Direction = dplyr::case_when(
      
      Cluster_A_Median > Cluster_B_Median ~
        "Higher in cluster A",
      
      Cluster_B_Median > Cluster_A_Median ~
        "Higher in cluster B",
      
      Cluster_A_Median == Cluster_B_Median ~
        "Equal",
      
      TRUE ~ NA_character_
    )
  )

# Inspect complete statistical results

print(
  as.data.frame(stat_results),
  row.names = FALSE
)

# Save statistical results
write.csv(
  stat_results,
  file.path(
    outdir,
    "Cluster_ESTIMATE_TumorPurity_FDR_Statistics.csv"
  ),
  row.names = FALSE
)

# ============================================================
# 10. Retain the original cluster colors
# ============================================================

group_colors <- c(
  "cluster A" = "#00A1D5",
  "cluster B" = "#E64B63"
)

# ============================================================
# 11. Retain the original plotting theme
# ============================================================

theme_original <- theme(
  
  text = element_text(
    size = 15
  ),
  
  axis.line = element_line(
    color = "black"
  ),
  
  axis.text.x = element_text(
    angle = 45,
    hjust = 1,
    color = "black"
  ),
  
  axis.text.y = element_text(
    size = 14,
    color = "black"
  ),
  
  axis.ticks.length = grid::unit(
    0.25, "cm"
  ),
  
  panel.background = element_rect(
    fill = "white",
    color = NA
  ),
  
  panel.grid.major = element_blank(),
  
  panel.grid.minor = element_blank(),
  
  legend.position = "top",
  
  legend.justification = "center",
  
  plot.background = element_rect(
    fill = "white",
    color = NA
  )
)

# ============================================================
# 12. Prepare plotting data for the three ESTIMATE scores
# ============================================================

estimate_variables <- c(
  "Immune Score",
  "Stromal Score",
  "ESTIMATE Score"
)

estimate_plot_data <- estimate_long %>%
  
  dplyr::filter(
    es %in% estimate_variables
  )

estimate_plot_data$es <- factor(
  estimate_plot_data$es,
  levels = estimate_variables
)

# ============================================================
# 13. Set positions of FDR significance stars for ESTIMATE
# ============================================================

# Place stars for all three measures at the same height
estimate_range <- range(
  estimate_plot_data$score,
  na.rm = TRUE
)

estimate_y <- max(estimate_range) +
  0.06 * max(diff(estimate_range), 1e-6)

estimate_label <- stat_results %>%
  
  dplyr::filter(
    Variable %in% estimate_variables,
    !is.na(FDR_signif)
  ) %>%
  
  dplyr::mutate(
    
    es = factor(
      Variable,
      levels = estimate_variables
    ),
    
    y.position = estimate_y
  )

# ============================================================
# 14. Draw ESTIMATE score boxplots
# Use FDR significance stars
# ============================================================

p_estimate_FDR <- ggplot(
  
  estimate_plot_data,
  
  aes(
    x = es,
    y = score,
    fill = group
  )
  
) +
  
  geom_boxplot(
    
    outlier.size = 0.5,
    
    position = position_dodge(0.8),
    
    outlier.colour = "black",
    
    outlier.fill = "black",
    
    outlier.shape = 16
  ) +
  
  scale_fill_manual(
    values = group_colors
  ) +
  
  labs(
    x = "",
    y = "Score"
  ) +
  
  # Use BH-FDR results directly
  # Do not use stat_compare_means() again
  geom_text(
    
    data = estimate_label,
    
    aes(
      x = es,
      y = y.position,
      label = FDR_signif
    ),
    
    inherit.aes = FALSE,
    
    size = 5,
    
    color = "black"
  ) +
  
  theme_original +
  
  scale_x_discrete(
    limits = estimate_variables
  ) +
  
  scale_y_continuous(
    
    expand = expansion(
      mult = c(0.05, 0.08)
    )
  )

# Display the ESTIMATE plot
print(p_estimate_FDR)

# ============================================================
# 15. Prepare tumor purity plotting data
# ============================================================

purity_plot_data <- estimate_long %>%
  
  dplyr::filter(
    es == "Tumor Purity"
  )

purity_plot_data$es <- factor(
  purity_plot_data$es,
  levels = "Tumor Purity"
)

# Check valid tumor purity data
stopifnot(
  nrow(purity_plot_data) > 0
)

# ============================================================
# 16. Set positions of FDR significance stars for tumor purity
# ============================================================

purity_range <- range(
  purity_plot_data$score,
  na.rm = TRUE
)

purity_y <- max(purity_range) +
  0.06 * max(diff(purity_range), 1e-6)

purity_label <- stat_results %>%
  
  dplyr::filter(
    Variable == "Tumor Purity",
    !is.na(FDR_signif)
  ) %>%
  
  dplyr::mutate(
    
    es = factor(
      Variable,
      levels = "Tumor Purity"
    ),
    
    y.position = purity_y
  )

# ============================================================
# 17. Draw tumor purity boxplots
# Use FDR significance stars
# ============================================================

p_purity_FDR <- ggplot(
  
  purity_plot_data,
  
  aes(
    x = es,
    y = score,
    fill = group
  )
  
) +
  
  geom_boxplot(
    
    outlier.size = 0.5,
    
    position = position_dodge(0.8),
    
    outlier.colour = "black",
    
    outlier.fill = "black",
    
    outlier.shape = 16
  ) +
  
  scale_fill_manual(
    values = group_colors
  ) +
  
  labs(
    x = "",
    y = "Fraction"
  ) +
  
  # Use BH-FDR-adjusted significance
  geom_text(
    
    data = purity_label,
    
    aes(
      x = es,
      y = y.position,
      label = FDR_signif
    ),
    
    inherit.aes = FALSE,
    
    size = 5,
    
    color = "black"
  ) +
  
  theme_original +
  
  theme(
    
    legend.direction = "horizontal",
    
    legend.title = element_text(
      size = 12
    ),
    
    legend.text = element_text(
      size = 12
    ),
    
    legend.background = element_rect(
      linetype = "solid",
      colour = "black"
    )
  ) +
  
  scale_y_continuous(
    
    expand = expansion(
      mult = c(0.05, 0.08)
    )
  )

# Display the tumor purity plot
print(p_purity_FDR)

# ============================================================
# 18. Save high-resolution PDF, PNG, and 600 dpi TIFF
# ============================================================

save_plot <- function(
    plot,
    filename,
    width,
    height
) {
  
  # Vector PDF
  ggsave(
    
    filename = file.path(
      outdir,
      paste0(filename, ".pdf")
    ),
    
    plot = plot,
    
    width = width,
    
    height = height,
    
    units = "in",
    
    bg = "white"
  )
  
  # High-resolution PNG
  ggsave(
    
    filename = file.path(
      outdir,
      paste0(filename, ".png")
    ),
    
    plot = plot,
    
    width = width,
    
    height = height,
    
    units = "in",
    
    dpi = 600,
    
    bg = "white"
  )
  
  # 600 dpi TIFF
  ggsave(
    
    filename = file.path(
      outdir,
      paste0(filename, "_600dpi.tiff")
    ),
    
    plot = plot,
    
    width = width,
    
    height = height,
    
    units = "in",
    
    dpi = 600,
    
    compression = "lzw",
    
    bg = "white"
  )
}

# Save the ESTIMATE plot
save_plot(
  
  plot = p_estimate_FDR,
  
  filename = "Cluster_ESTIMATE_FDR",
  
  width = 5,
  
  height = 5
)

# Save the tumor purity plot
save_plot(
  
  plot = p_purity_FDR,
  
  filename = "Cluster_TumorPurity_FDR",
  
  width = 4,
  
  height = 4
)

# ============================================================
# 19. Combine ESTIMATE and tumor purity plots
# ============================================================

p_combined_FDR <- ggpubr::ggarrange(
  
  p_estimate_FDR,
  
  p_purity_FDR,
  
  ncol = 2,
  
  nrow = 1,
  
  widths = c(1.3, 1),
  
  common.legend = TRUE,
  
  legend = "top",
  
  align = "h"
)

print(p_combined_FDR)

save_plot(
  
  plot = p_combined_FDR,
  
  filename = "Cluster_ESTIMATE_TumorPurity_Combined_FDR",
  
  width = 9,
  
  height = 5
)

# ============================================================
# 20. Save the original matched analysis data
# ============================================================

write.csv(
  
  estimate %>%
    tibble::rownames_to_column("Sample_ID"),
  
  file.path(
    outdir,
    "Cluster_ESTIMATE_TumorPurity_Matched_Data.csv"
  ),
  
  row.names = FALSE
)

# Save long-format plotting data
write.csv(
  
  estimate_long,
  
  file.path(
    outdir,
    "Cluster_ESTIMATE_TumorPurity_Plot_Data.csv"
  ),
  
  row.names = FALSE
)

# ============================================================
# 21. Save complete analysis objects
# ============================================================

saveRDS(
  
  list(
    
    Cluster = cluster,
    
    Estimate_data = estimate,
    
    Plot_data = estimate_long,
    
    Statistics = stat_results,
    
    Estimate_plot = p_estimate_FDR,
    
    TumorPurity_plot = p_purity_FDR,
    
    Combined_plot = p_combined_FDR,
    
    Adjustment_method = "BH",
    
    Adjustment_variables = variables
  ),
  
  file.path(
    outdir,
    "Cluster_ESTIMATE_TumorPurity_FDR_All_Results.rds"
  )
)

# ============================================================
# 22. Summarize final analysis results
# ============================================================

print(
  
  as.data.frame(
    
    stat_results %>%
      
      dplyr::select(
        
        Variable,
        
        Cluster_A_N,
        
        Cluster_B_N,
        
        Cluster_A_Median,
        
        Cluster_B_Median,
        
        Raw_P,
        
        FDR,
        
        Raw_signif,
        
        FDR_signif,
        
        Signif_changed,
        
        Direction
      )
  ),
  
  row.names = FALSE
)


print(
  
  stat_results %>%
    
    dplyr::filter(
      !is.na(FDR),
      FDR <= 0.05
    )
)


print(
  
  stat_results %>%
    
    dplyr::filter(
      Signif_changed == "Yes"
    )
)


cat(normalizePath(outdir), "\n")


#Benjamini–Hochberg BH of immune checkpoint-related genes
# ============================================================
# TCGA-HNSC molecular subtype analysis
# Differential expression of 11 immune checkpoint and immunoregulatory genes
# Wilcoxon rank-sum test + BH-FDR
#
# cluster A: 384 patients
# cluster B: 130 patients
# ============================================================

# ============================================================
# 1. Set the working directory and load R packages
# ============================================================

setwd(
  "/Users/wendw/Desktop/HNSCC/Immune_infiltration/cluster/"
)

library(tidyverse)
library(tidyr)
library(ggplot2)
library(ggpubr)

# Create the output directory
outdir <- "Cluster_Immune_Checkpoint_FDR"

dir.create(
  outdir,
  showWarnings = FALSE,
  recursive = TRUE
)

# ============================================================
# 2. Specify target genes
# Keep the order consistent with the reference figure
# ============================================================

immune_genes <- c(
  "CD160",
  "CD244",
  "CD274",
  "CTLA4",
  "HAVCR2",
  "IDO1",
  "IL10",
  "LAG3",
  "PDCD1",
  "TGFB1",
  "TIGIT"
)

cat("genes：", length(immune_genes), "\n")

print(immune_genes)

# ============================================================
# 3. Read TCGA-HNSC expression data
# ============================================================

expr_file <- "HNSC_tpms01A_survival.txt"

# Select the expression file manually if absent from the current directory
if (!file.exists(expr_file)) {
  
  expr_file <- file.choose()
}

expr_raw <- read.table(
  expr_file,
  sep = "\t",
  header = TRUE,
  row.names = 1,
  check.names = FALSE,
  stringsAsFactors = FALSE
)


print(dim(expr_raw))


print(head(rownames(expr_raw), 10))


print(head(colnames(expr_raw), 10))

# ============================================================
# 4. Automatically determine expression matrix orientation
# ============================================================

# Determine whether target genes are in rows or columns
n_gene_row <- sum(
  immune_genes %in% rownames(expr_raw)
)

n_gene_col <- sum(
  immune_genes %in% colnames(expr_raw)
)


# Standardize to samples in rows and genes in columns
if (n_gene_col > n_gene_row) {
  
  expr <- expr_raw
  
} else if (n_gene_row > n_gene_col) {
  
  expr <- as.data.frame(
    t(expr_raw),
    stringsAsFactors = FALSE
  )
  
} else {
  
  stop("check the genes")
}

print(dim(expr))

# ============================================================
# 5. Check that all 11 genes are present
# ============================================================

matched_genes <- intersect(
  immune_genes,
  colnames(expr)
)

missing_genes <- setdiff(
  immune_genes,
  colnames(expr)
)

cat(
  "\n matched_genes：",
  length(matched_genes),
  "/",
  length(immune_genes),
  "\n"
)

print(matched_genes)

cat("\n missing genes：\n")
print(missing_genes)

# Require all 11 genes to match
if (length(missing_genes) > 0) {
  
  stop(
    paste(
      "missing genes：",
      paste(missing_genes, collapse = ", ")
    )
  )
}

# Extract only target genes
# Automatically exclude clinical columns such as OS and OS.time
expr_immune <- expr[
  , immune_genes,
  drop = FALSE
]

# Convert to numeric values
for (g in immune_genes) {
  
  expr_immune[[g]] <- as.numeric(
    as.character(expr_immune[[g]])
  )
}

print(dim(expr_immune))

# ============================================================
# 6. Read the cluster assignment file
# ============================================================

cluster <- read.table(
  "cluster.txt",
  sep = "\t",
  header = FALSE,
  check.names = FALSE,
  stringsAsFactors = FALSE
)

colnames(cluster) <- c(
  "Sample_ID",
  "Cluster"
)

cluster$Sample_ID <- trimws(
  as.character(cluster$Sample_ID)
)

cluster$Cluster <- trimws(
  as.character(cluster$Cluster)
)

rownames(expr_immune) <- trimws(
  rownames(expr_immune)
)

# Check duplicate samples and group coding
stopifnot(
  !anyDuplicated(cluster$Sample_ID),
  !anyDuplicated(rownames(expr_immune)),
  all(cluster$Cluster %in% c("1", "2"))
)

print(table(cluster$Cluster))

# ============================================================
# 7. Match expression data and cluster assignments by sample ID
# ============================================================

match_index <- match(
  rownames(expr_immune),
  cluster$Sample_ID
)


# Report unmatched samples
if (anyNA(match_index)) {
  
  print(
    rownames(expr_immune)[is.na(match_index)]
  )
}

# Retain successfully matched samples
keep <- !is.na(match_index)

expr_immune <- expr_immune[
  keep, ,
  drop = FALSE
]

# Add cluster assignments
expr_immune$group <- factor(
  cluster$Cluster[match_index[keep]],
  levels = c("1", "2"),
  labels = c("cluster A", "cluster B")
)

print(table(expr_immune$group))

# Confirm consistency with the previous cluster analysis
stopifnot(
  nrow(expr_immune) == 514,
  !anyNA(expr_immune$group),
  sum(expr_immune$group == "cluster A") == 384,
  sum(expr_immune$group == "cluster B") == 130
)

# ============================================================
# 8. Check expression values and log2 transformation
# ============================================================

expr_values <- as.matrix(
  expr_immune[, immune_genes]
)

finite_values <- expr_values[
  is.finite(expr_values)
]

stopifnot(length(finite_values) > 0)


print(summary(finite_values))

print(
  quantile(
    finite_values,
    probs = c(
      0, 0.25, 0.5, 0.75, 0.99, 1
    )
  )
)

# ------------------------------------------------------------
# Important: configure according to the expression scale of the original file
#
# Original TPM data:
# input_is_log2 <- FALSE
#
# Data already transformed to log2(TPM+1):
# input_is_log2 <- TRUE
# ------------------------------------------------------------

input_is_log2 <- FALSE

if (!input_is_log2) {
  
  stopifnot(
    all(finite_values >= 0)
  )
  
  expr_immune[, immune_genes] <- log2(
    expr_immune[, immune_genes] + 1
  )
  
  cat("\nlog2(TPM+1)\n")
  
} else {
  
  cat("\n log2\n")
}



print(
  summary(
    as.vector(
      as.matrix(expr_immune[, immune_genes])
    )
  )
)

# ============================================================
# 9. Convert to long-format data
# ============================================================

plot_data <- expr_immune %>%
  
  tibble::rownames_to_column("Sample_ID") %>%
  
  tidyr::pivot_longer(
    cols = all_of(immune_genes),
    names_to = "Gene",
    values_to = "Expression"
  ) %>%
  
  dplyr::filter(
    is.finite(Expression),
    !is.na(group)
  )

# Fix gene order
plot_data$Gene <- factor(
  plot_data$Gene,
  levels = immune_genes
)

# Fix cluster order
plot_data$group <- factor(
  plot_data$group,
  levels = c("cluster A", "cluster B")
)

# Inspect plotting data
print(head(plot_data))

# ============================================================
# 10. Wilcoxon rank-sum test
# Calculate raw P-values for the 11 genes
# ============================================================

stat_results <- dplyr::bind_rows(
  
  lapply(immune_genes, function(g) {
    
    # Expression values in cluster A
    x <- expr_immune[[g]][
      expr_immune$group == "cluster A"
    ]
    
    # Expression values in cluster B
    y <- expr_immune[[g]][
      expr_immune$group == "cluster B"
    ]
    
    # Remove missing values
    x <- x[is.finite(x)]
    y <- y[is.finite(y)]
    
    # Wilcoxon rank-sum test
    p_value <- if (
      length(x) > 0 &&
      length(y) > 0 &&
      length(unique(c(x, y))) > 1
    ) {
      
      wilcox.test(
        x,
        y,
        alternative = "two.sided",
        exact = FALSE
      )$p.value
      
    } else {
      
      NA_real_
      
    }
    
    data.frame(
      
      Gene = g,
      
      Cluster_A_N = length(x),
      
      Cluster_B_N = length(y),
      
      Cluster_A_Median = if (
        length(x) > 0
      ) median(x) else NA_real_,
      
      Cluster_B_Median = if (
        length(y) > 0
      ) median(y) else NA_real_,
      
      Cluster_A_Mean = if (
        length(x) > 0
      ) mean(x) else NA_real_,
      
      Cluster_B_Mean = if (
        length(y) > 0
      ) mean(y) else NA_real_,
      
      Raw_P = p_value
    )
  })
)

# ============================================================
# 11. BH-FDR multiple-testing correction
# Key step: apply correction jointly to all 11 genes
# ============================================================

stat_results$FDR <- p.adjust(
  stat_results$Raw_P,
  method = "BH",
  n = length(immune_genes)
)

# ============================================================
# 12. Generate significance stars for raw P-values and FDR
# ============================================================

p_to_star <- function(p) {
  
  dplyr::case_when(
    
    is.na(p)    ~ NA_character_,
    
    p <= 0.0001 ~ "****",
    
    p <= 0.001  ~ "***",
    
    p <= 0.01   ~ "**",
    
    p <= 0.05   ~ "*",
    
    TRUE        ~ "ns"
  )
}

stat_results <- stat_results %>%
  
  dplyr::mutate(
    
    Raw_signif = p_to_star(Raw_P),
    
    FDR_signif = p_to_star(FDR),
    
    Signif_changed = ifelse(
      Raw_signif == FDR_signif,
      "No",
      "Yes"
    ),
    
    Median_difference =
      Cluster_B_Median - Cluster_A_Median,
    
    Direction = dplyr::case_when(
      
      Cluster_A_Median > Cluster_B_Median ~
        "Higher in cluster A",
      
      Cluster_B_Median > Cluster_A_Median ~
        "Higher in cluster B",
      
      Cluster_A_Median == Cluster_B_Median ~
        "Equal",
      
      TRUE ~ NA_character_
    ),
    
    FDR_significant = dplyr::case_when(
      
      is.na(FDR) ~ NA_character_,
      
      FDR <= 0.05 ~ "Yes",
      
      TRUE ~ "No"
    )
  )

# Inspect complete statistical results

print(
  as.data.frame(stat_results),
  row.names = FALSE
)

# ============================================================
# 13. Save complete statistical results
# ============================================================

write.csv(
  
  stat_results,
  
  file.path(
    outdir,
    "Cluster_Immune_Checkpoint_RawP_FDR_Statistics.csv"
  ),
  
  row.names = FALSE
)

# ============================================================
# 14. Set the original cluster colors
# ============================================================

group_colors <- c(
  
  "cluster A" = "#00A1D5",
  
  "cluster B" = "#E64B63"
)

# ============================================================
# 15. Set positions of significance stars
# Place stars for all genes at the same height
# ============================================================

expression_range <- range(
  plot_data$Expression,
  na.rm = TRUE
)

expression_span <- max(
  diff(expression_range),
  1e-6
)

# Place stars above all data points
label_y <- max(expression_range) +
  0.05 * expression_span

label_data <- stat_results %>%
  
  dplyr::mutate(
    
    Gene = factor(
      Gene,
      levels = immune_genes
    ),
    
    y.position = label_y
  ) %>%
  
  dplyr::filter(
    !is.na(FDR_signif)
  )

# ============================================================
# 16. Draw boxplots of immune-related gene expression
# Follow the original figure style
# ============================================================

p_immune_FDR <- ggplot(
  
  plot_data,
  
  aes(
    x = Gene,
    y = Expression,
    fill = group
  )
  
) +
  
  geom_boxplot(
    
    width = 0.7,
    
    linewidth = 0.55,
    
    position = position_dodge(
      width = 0.8
    ),
    
    color = "black",
    
    outlier.size = 0.6,
    
    outlier.shape = 16,
    
    outlier.colour = "black"
  ) +
  
  scale_fill_manual(
    values = group_colors
  ) +
  
  # Add BH-FDR-adjusted significance stars
  geom_text(
    
    data = label_data,
    
    aes(
      x = Gene,
      y = y.position,
      label = FDR_signif
    ),
    
    inherit.aes = FALSE,
    
    size = 4,
    
    fontface = "bold",
    
    color = "black"
  ) +
  
  scale_x_discrete(
    limits = immune_genes
  ) +
  
  scale_y_continuous(
    
    expand = expansion(
      mult = c(0.02, 0.06)
    )
  ) +
  
  labs(
    
    x = NULL,
    
    y = "Relative Expression",
    
    fill = "group"
  ) +
  
  theme_classic(
    base_size = 14
  ) +
  
  theme(
    
    # Axis titles
    axis.title.y = element_text(
      size = 15,
      face = "bold",
      color = "black"
    ),
    
    # Gene names
    axis.text.x = element_text(
      size = 12,
      angle = 45,
      hjust = 1,
      vjust = 1,
      face = "bold",
      color = "black"
    ),
    
    # Y-axis tick labels
    axis.text.y = element_text(
      size = 12,
      color = "black"
    ),
    
    # Axis lines
    axis.line = element_line(
      color = "black",
      linewidth = 0.8
    ),
    
    axis.ticks = element_line(
      color = "black",
      linewidth = 0.6
    ),
    
    axis.ticks.length = grid::unit(
      0.15, "cm"
    ),
    
    # Place the legend at the top
    legend.position = "top",
    
    legend.direction = "horizontal",
    
    legend.justification = "center",
    
    legend.title = element_text(
      size = 11
    ),
    
    legend.text = element_text(
      size = 11
    ),
    
    # Legend border
    legend.background = element_rect(
      fill = "white",
      color = "black",
      linewidth = 0.6
    ),
    
    legend.key = element_rect(
      fill = "white",
      color = NA
    ),
    
    legend.key.size = grid::unit(
      0.45, "cm"
    ),
    
    panel.background = element_rect(
      fill = "white",
      color = NA
    ),
    
    plot.background = element_rect(
      fill = "white",
      color = NA
    ),
    
    plot.margin = margin(
      10, 12, 10, 10
    )
  )

# Display the plot
print(p_immune_FDR)

# ============================================================
# 17. Save vector PDF
# ============================================================

ggsave(
  
  filename = file.path(
    outdir,
    "Cluster_Immune_Checkpoint_Boxplot_FDR.pdf"
  ),
  
  plot = p_immune_FDR,
  
  width = 9,
  
  height = 5.5,
  
  units = "in",
  
  bg = "white"
)

# ============================================================
# 18. Save 600 dpi PNG
# ============================================================

ggsave(
  
  filename = file.path(
    outdir,
    "Cluster_Immune_Checkpoint_Boxplot_FDR.png"
  ),
  
  plot = p_immune_FDR,
  
  width = 9,
  
  height = 5.5,
  
  units = "in",
  
  dpi = 600,
  
  bg = "white"
)

# ============================================================
# 19. Save 600 dpi TIFF
# ============================================================

ggsave(
  
  filename = file.path(
    outdir,
    "Cluster_Immune_Checkpoint_Boxplot_FDR_600dpi.tiff"
  ),
  
  plot = p_immune_FDR,
  
  width = 9,
  
  height = 5.5,
  
  units = "in",
  
  dpi = 600,
  
  compression = "lzw",
  
  bg = "white"
)

# ============================================================
# 20. Extract genes significant after FDR correction
# ============================================================

significant_genes <- stat_results %>%
  
  dplyr::filter(
    !is.na(FDR),
    FDR <= 0.05
  ) %>%
  
  dplyr::arrange(FDR)

cat("\n FDR genes\n")

print(
  as.data.frame(significant_genes),
  row.names = FALSE
)

write.csv(
  
  significant_genes,
  
  file.path(
    outdir,
    "Cluster_Immune_Checkpoint_Significant_Genes_FDR.csv"
  ),
  
  row.names = FALSE
)

# ============================================================
# 21. Extract genes with higher expression in each cluster separately
# ============================================================

higher_cluster_A <- significant_genes %>%
  
  dplyr::filter(
    Direction == "Higher in cluster A"
  )

higher_cluster_B <- significant_genes %>%
  
  dplyr::filter(
    Direction == "Higher in cluster B"
  )

cat("\n===== cluster A genes =====\n")

print(higher_cluster_A$Gene)

cat("\n===== cluster B genes =====\n")

print(higher_cluster_B$Gene)

write.csv(
  
  higher_cluster_A,
  
  file.path(
    outdir,
    "Immune_Checkpoint_Higher_in_Cluster_A_FDR.csv"
  ),
  
  row.names = FALSE
)

write.csv(
  
  higher_cluster_B,
  
  file.path(
    outdir,
    "Immune_Checkpoint_Higher_in_Cluster_B_FDR.csv"
  ),
  
  row.names = FALSE
)

# ============================================================
# 22. Save original plotting data
# ============================================================

write.csv(
  
  expr_immune %>%
    tibble::rownames_to_column("Sample_ID"),
  
  file.path(
    outdir,
    "Cluster_Immune_Checkpoint_Expression_Data.csv"
  ),
  
  row.names = FALSE
)

write.csv(
  
  plot_data,
  
  file.path(
    outdir,
    "Cluster_Immune_Checkpoint_Plot_Data.csv"
  ),
  
  row.names = FALSE
)

# ============================================================
# 23. Save complete analysis objects
# ============================================================

saveRDS(
  
  list(
    
    Genes = immune_genes,
    
    Cluster = cluster,
    
    Expression_data = expr_immune,
    
    Plot_data = plot_data,
    
    Statistics = stat_results,
    
    Significant_genes = significant_genes,
    
    Higher_in_cluster_A = higher_cluster_A,
    
    Higher_in_cluster_B = higher_cluster_B,
    
    Plot = p_immune_FDR,
    
    Adjustment_method = "BH",
    
    Number_of_tests = length(immune_genes),
    
    Input_is_log2 = input_is_log2
  ),
  
  file.path(
    outdir,
    "Cluster_Immune_Checkpoint_FDR_All_Results.rds"
  )
)



