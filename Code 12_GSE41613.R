


###GSE41613
setwd(dir = "/Users/wendw/Desktop/HNSCC/HNSC_4/indepedentcohort/GSE41613/")

# ============================================================
# GSE41613 11-gene model OS-KM analysis
# Use 11genecoxcoef.xlsx
# Use the GSE41613 cohort-specific median for risk stratification
# ============================================================

rm(list = ls())

library(GEOquery)
library(Biobase)
library(hgu133plus2.db)
library(AnnotationDbi)
library(limma)
library(readxl)
library(dplyr)
library(stringr)
library(survival)
library(survminer)
library(ggplot2)

setwd(
  "/Users/wendw/Desktop/HNSCC/HNSC_4/indepedentcohort/GSE41613/"
)

# =====================================================
# 1. Read the 11-gene Cox coefficients
# =====================================================

gene <- as.data.frame(
  read_excel("11genecoxcoef.xlsx")
)

stopifnot(ncol(gene) >= 2)

gene_name <- trimws(as.character(gene[[1]]))
gene_coef <- as.numeric(as.character(gene[[2]]))

stopifnot(
  length(gene_name) == 11,
  !anyNA(gene_name),
  !anyDuplicated(gene_name),
  all(is.finite(gene_coef))
)

coef11 <- setNames(gene_coef, gene_name)

cat("\n11-gene coefficients：\n")
print(coef11)


# =====================================================
# 2. Read the GSE41613 expression matrix
# =====================================================

expr_raw <- read.table(
  "GSE41613_series_matrix.txt",
  comment.char = "!",
  header = TRUE,
  row.names = 1,
  check.names = FALSE
)

# =====================================================
# 3. Probe annotation
# =====================================================

annotation <- AnnotationDbi::select(
  hgu133plus2.db,
  keys = rownames(expr_raw),
  columns = "SYMBOL",
  keytype = "PROBEID"
)

annotation <- annotation[
  !is.na(annotation$SYMBOL) &
    annotation$SYMBOL != "",
]

annotation <- unique(
  annotation[, c("PROBEID", "SYMBOL")]
)

# Remove ambiguous one-to-many annotations
dup <- duplicated(annotation$PROBEID) |
  duplicated(annotation$PROBEID, fromLast = TRUE)

annotation <- annotation[!dup, ]

common_probes <- intersect(
  rownames(expr_raw),
  annotation$PROBEID
)

expr_probe <- as.matrix(
  expr_raw[common_probes, , drop = FALSE]
)

storage.mode(expr_probe) <- "numeric"

annotation <- annotation[
  match(common_probes, annotation$PROBEID),
]

stopifnot(
  identical(
    rownames(expr_probe),
    annotation$PROBEID
  )
)

# =====================================================
# 4. Average multiple probes
# =====================================================

expr_gene <- limma::avereps(
  expr_probe,
  ID = annotation$SYMBOL
)

# =====================================================
# 5. Match aliases for the 11 genes
# =====================================================

original_genes <- names(coef11)
mapped_genes <- original_genes

if (
  "JCHAIN" %in% mapped_genes &&
  !("JCHAIN" %in% rownames(expr_gene)) &&
  "IGJ" %in% rownames(expr_gene)
) {
  mapped_genes[mapped_genes == "JCHAIN"] <- "IGJ"
}

gene_mapping <- data.frame(
  Model_gene = original_genes,
  Dataset_gene = mapped_genes,
  Coefficient = as.numeric(coef11)
)

print(gene_mapping)

missing_genes <- setdiff(
  mapped_genes,
  rownames(expr_gene)
)

if (length(missing_genes) > 0) {
  stop(
    "missing genes",
    paste(missing_genes, collapse = ", ")
  )
}

stopifnot(!anyDuplicated(mapped_genes))

# =====================================================
# 6. Calculate RiskScore11
# =====================================================

expr11 <- expr_gene[
  mapped_genes,
  ,
  drop = FALSE
]

rownames(expr11) <- original_genes

expr11_t <- t(expr11)

stopifnot(
  identical(
    colnames(expr11_t),
    names(coef11)
  ),
  all(is.finite(expr11_t))
)

RiskScore11 <- as.numeric(
  expr11_t %*% coef11
)

risk_df <- data.frame(
  Sample = rownames(expr11_t),
  RiskScore11 = RiskScore11
)

# =====================================================
# 7. Read clinical information
# =====================================================

gse <- GEOquery::getGEO(
  filename = "GSE41613_series_matrix.txt",
  GSEMatrix = TRUE,
  getGPL = FALSE
)

if (is.list(gse)) {
  gse <- gse[[1]]
}

clinical_raw <- Biobase::pData(gse)

required_cols <- c(
  "characteristics_ch1.4",
  "characteristics_ch1.5"
)

stopifnot(
  all(required_cols %in% colnames(clinical_raw))
)

clinical_df <- data.frame(
  Sample = rownames(clinical_raw),
  
  OS.time = suppressWarnings(
    as.numeric(
      str_remove(
        clinical_raw$characteristics_ch1.5,
        regex("^fu time:\\s*", ignore_case = TRUE)
      )
    )
  ),
  
  Vital = str_trim(
    str_remove(
      clinical_raw$characteristics_ch1.4,
      regex("^vital:\\s*", ignore_case = TRUE)
    )
  )
)

clinical_df$OS <- case_when(
  tolower(clinical_df$Vital) == "alive" ~ 0L,
  str_detect(tolower(clinical_df$Vital), "^dead") ~ 1L,
  TRUE ~ NA_integer_
)

# =====================================================
# 8. Match expression and clinical data
# =====================================================

stopifnot(
  !anyDuplicated(clinical_df$Sample),
  !anyDuplicated(risk_df$Sample)
)

data_gene <- inner_join(
  clinical_df,
  risk_df,
  by = "Sample"
) %>%
  filter(
    is.finite(OS.time),
    !is.na(OS),
    is.finite(RiskScore11),
    OS.time > 0
  )

cat("\n Final sample size:", nrow(data_gene), "\n")

if (nrow(data_gene) < 10 ||
    length(unique(data_gene$OS)) < 2) {
  stop("Insufficient valid samples or OS events")
}

# =====================================================
# 9. Median-based risk stratification
# =====================================================

cutoff11 <- median(data_gene$RiskScore11)

data_gene$RiskGroup11 <- factor(
  ifelse(
    data_gene$RiskScore11 > cutoff11,
    "High risk",
    "Low risk"
  ),
  levels = c("Low risk", "High risk")
)

cat("\n median cutoff:", cutoff11, "\n")
print(table(data_gene$RiskGroup11))

stopifnot(
  all(table(data_gene$RiskGroup11) > 0)
)

# =====================================================
# 10. Kaplan-Meier and log-rank analyses
# =====================================================

fit11 <- survfit(
  Surv(OS.time, OS) ~ RiskGroup11,
  data = data_gene
)

logrank11 <- survdiff(
  Surv(OS.time, OS) ~ RiskGroup11,
  data = data_gene
)

pvalue11 <- pchisq(
  logrank11$chisq,
  df = 1,
  lower.tail = FALSE
)

cat("\nLog-rank P =", pvalue11, "\n")

# =====================================================
# 11. Reference plot parameters
# =====================================================

# Blue for Low risk and red for High risk
my_colors <- c(
  "#2166AC",
  "#FF3030"
)

# The original unit is months
# plot_time <- data_gene$OS.time / 12

data_gene$OS.years <- data_gene$OS.time / 12

fit_plot <- survfit(
  Surv(OS.years, OS) ~ RiskGroup11,
  data = data_gene
)

# =====================================================
# 12. Plot Kaplan-Meier curves
# =====================================================

p_KM11 <- ggsurvplot(
  fit_plot,
  data = data_gene,
  
  # Median survival lines as in the reference plot
  surv.median.line = "hv",
  
  conf.int = FALSE,
  
  # Number at risk
  risk.table = TRUE,
  risk.table.title = "Number at risk",
  risk.table.height = 0.28,
  risk.table.col = "strata",
  risk.table.y.text.col = TRUE,
  
  # Censoring marks
  censor = TRUE,
  censor.shape = "|",
  censor.size = 3,
  
  # P-value
  pval = paste0(
    "Log-rank\np = ",
    format.pval(
      pvalue11,
      digits = 2,
      eps = 0.001
    )
  ),
  pval.method = FALSE,
  pval.coord = c(0.15, 0.25),
  
  # Blue and red color scheme
  palette = my_colors,
  
  # Axes
  xlab = "Years",
  xlim = c(0, 5),
  break.x.by = 1,
  
  ylab = "Overall Survival",
  ylim = c(0, 1),
  surv.scale = "percent",
  
  # Legend
  legend = "top",
  legend.title = "",
  legend.labs = c(
    "Low risk",
    "High risk"
  ),
  
  # Title
  title = "GSE41613",
  
  # White background
  ggtheme = theme_classic(base_size = 11)
)

# =====================================================
# 13. Adjust the main plot style
# =====================================================

p_KM11$plot <- p_KM11$plot +
  theme(
    plot.title = element_text(
      hjust = 0.5,
      size = 13
    ),
    legend.position = "top",
    legend.text = element_text(size = 9),
    axis.text = element_text(
      size = 10,
      color = "black"
    ),
    axis.title = element_text(
      size = 11,
      color = "black"
    ),
    panel.grid = element_blank()
  )

# =====================================================
# 14. Risk table
# Do not add theme_cleantable()
# Avoid axis.text.y theme conflicts
# =====================================================

# Retain the risk table automatically generated by ggsurvplot
# Do not modify axis.text.y in p_KM11$table

# =====================================================
# 15. Display the plot
# =====================================================

print(p_KM11)

# =====================================================
# 16. Save PDF
# =====================================================

pdf(
  "GSE41613_11gene_Median_KM_Final.pdf",
  width = 5,
  height = 5
)

print(p_KM11)
dev.off()

# =====================================================
# 17. Save 600 dpi PNG
# =====================================================

png(
  "GSE41613_11gene_Median_KM_Final.png",
  width = 5,
  height = 5,
  units = "in",
  res = 600
)

print(p_KM11)
dev.off()

# =====================================================
# 18. Save statistical results
# =====================================================

cox_group <- coxph(
  Surv(OS.time, OS) ~ RiskGroup11,
  data = data_gene
)

cox_summary <- summary(cox_group)

result_summary <- data.frame(
  Dataset = "GSE41613",
  Model = "11-gene",
  Method = "Median",
  Cutoff = cutoff11,
  N = nrow(data_gene),
  Low_N = sum(data_gene$RiskGroup11 == "Low risk"),
  High_N = sum(data_gene$RiskGroup11 == "High risk"),
  Logrank_P = pvalue11,
  HR = unname(cox_summary$conf.int[1, "exp(coef)"]),
  HR_lower95 = unname(cox_summary$conf.int[1, "lower .95"]),
  HR_upper95 = unname(cox_summary$conf.int[1, "upper .95"])
)

write.csv(
  result_summary,
  "GSE41613_11gene_Median_KM_statistics.csv",
  row.names = FALSE
)

write.csv(
  data_gene,
  "GSE41613_11gene_RiskScore.csv",
  row.names = FALSE
)

print(result_summary)



