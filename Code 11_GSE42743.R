

##Independent validation of the 11-gene prognostic signature in the GSE42743 cohort
setwd(dir = "/Users/wendw/Documents/HNSCC/GSE42743/")

# Check the current working directory
getwd()

# Check whether the downloaded file exists
file.exists("GSE42743_RAW.tar")

# List files contained in the archive
files <- untar(
  "GSE42743_RAW.tar",
  list = TRUE
)

length(files)
head(files, 10)

# Extract files into a separate directory
dir.create("GSE42743_RAW", showWarnings = FALSE)

untar(
  "GSE42743_RAW.tar",
  exdir = "GSE42743_RAW"
)

# List CEL files
list.files(
  "GSE42743_RAW",
  pattern = "\\.CEL(\\.gz)?$",
  ignore.case = TRUE
)

cel_files <- list.files(
  "GSE42743_RAW",
  pattern = "\\.CEL(\\.gz)?$",
  full.names = TRUE,
  ignore.case = TRUE
)

cat("CEL n：", length(cel_files), "\n")
head(basename(cel_files))

if (!requireNamespace("BiocManager", quietly = TRUE)) {
  install.packages("BiocManager")
}

BiocManager::install(
  c("affy", "hgu133plus2.db", "limma"),
  ask = FALSE,
  update = FALSE
)

library(affy)
library(hgu133plus2.db)
library(limma)
library(AnnotationDbi)

### Read CEL files and perform RMA normalization
# Read all CEL files
raw_data <- ReadAffy(
  filenames = cel_files
)

# Inspect raw data
raw_data

# RMA normalization
eset <- rma(raw_data)

# Extract the normalized expression matrix
expr_probe <- exprs(eset)

# Check dimensions
dim(expr_probe)

# Inspect the range of expression values
summary(as.vector(expr_probe))

# Save RMA normalization results
saveRDS(
  expr_probe,
  "GSE42743_RMA_probe_expression.rds"
)

# Map probes to gene symbols
probe_symbols <- AnnotationDbi::mapIds(
  hgu133plus2.db,
  keys = rownames(expr_probe),
  column = "SYMBOL",
  keytype = "PROBEID",
  multiVals = "first"
)

# Remove probes without gene symbols
keep <- !is.na(probe_symbols) & probe_symbols != ""

expr_filtered <- expr_probe[keep, , drop = FALSE]

symbols <- probe_symbols[keep]

# Average multiple probes corresponding to the same gene
expr_gene <- limma::avereps(
  expr_filtered,
  ID = symbols
)

# Inspect the gene expression matrix
dim(expr_gene)

head(rownames(expr_gene))

# Save the gene expression matrix
saveRDS(
  expr_gene,
  "GSE42743_RMA_gene_expression.rds"
)

write.csv(
  expr_gene,
  "GSE42743_RMA_gene_expression.csv"
)

target_genes <- c(
  "DKK1", "PTX3", "UTS2", "DHRS2",
  "FOXA2", "JCHAIN", "P2RY14",
  "SPINK6", "MASP1", "FCRL3", "FAIM2"
)

# Check genes
present_genes <- intersect(
  target_genes,
  rownames(expr_gene)
)

missing_genes <- setdiff(
  target_genes,
  rownames(expr_gene)
)

print(present_genes)

print(missing_genes)

## Clinical information
library(GEOquery)

# Retrieve GSE42743 clinical information
gse <- getGEO(
  "GSE42743",
  GSEMatrix = TRUE,
  getGPL = FALSE
)

# Extract sample metadata
clinical <- pData(gse[[1]])

# Check dimensions
dim(clinical)

# Inspect all clinical fields
colnames(clinical)

# Inspect complete information for the first three samples
print(
  clinical[1:3, ],
  width = 200
)

# Save clinical information
write.csv(
  clinical,
  "GSE42743_clinical_raw.csv",
  row.names = TRUE
)

gse <- getGEO(
  "GSE42743",
  GSEMatrix = FALSE
)

gsm_list <- GSMList(gse)

# Inspect metadata for the first sample
Meta(gsm_list[[1]])

# Check the number of samples
length(gsm_list)

# Inspect column names of the RMA expression matrix
head(colnames(expr_gene), 10)

# Extract GSM accession numbers
gsm_ids <- sub(
  "^(GSM[0-9]+).*",
  "\\1",
  colnames(expr_gene)
)

head(gsm_ids, 10)

# Check for duplicate accession numbers
sum(duplicated(gsm_ids))

library(dplyr)

# 1. Extract clinical data
clinical_df <- data.frame(
  Sample = as.character(clinical$geo_accession),
  Tissue = as.character(clinical[["tu-vs-nl:ch1"]]),
  Site = as.character(clinical[["oc vs. op:ch1"]]),
  OS.time = suppressWarnings(
    as.numeric(as.character(clinical[["futime:ch1"]]))
  ),
  OS = suppressWarnings(
    as.numeric(as.character(clinical[["alldeath:ch1"]]))
  ),
  Vital = as.character(clinical[["vital:ch1"]]),
  Age = suppressWarnings(
    as.numeric(as.character(clinical[["age@dx:ch1"]]))
  ),
  Stage = as.character(clinical[["ajcc4:ch1"]]),
  stringsAsFactors = FALSE
)

# 2. Check the numbers of tumor and normal tissue samples
table(clinical_df$Tissue, useNA = "ifany")

# 3. Retain tumor samples only
clinical_tumor <- clinical_df %>%
  filter(
    tolower(trimws(Tissue)) == "cancer"
  )

# 4. Inspect primary tumor sites
table(clinical_tumor$Site, useNA = "ifany")

# 5. Inspect OS death events
table(clinical_tumor$OS, useNA = "ifany")

# 6. Inspect OS follow-up times
summary(clinical_tumor$OS.time)

# 7. Retain valid OS data
clinical_surv <- clinical_tumor %>%
  filter(
    !is.na(OS.time),
    OS.time > 0,
    OS %in% c(0, 1)
  )

# 8. Extract GSM accession numbers from the expression matrix
expr_gsm <- sub(
  "^(GSM[0-9]+).*",
  "\\1",
  colnames(expr_gene)
)

# 9. Check for duplicate expression samples
stopifnot(!anyDuplicated(expr_gsm))

# 10. Standardize expression matrix column names
colnames(expr_gene) <- expr_gsm

# 11. Match expression and clinical data
common_samples <- intersect(
  clinical_surv$Sample,
  colnames(expr_gene)
)

# 12. Arrange samples in clinical sample order
clinical_matched <- clinical_surv[
  match(common_samples, clinical_surv$Sample),
  ,
  drop = FALSE
]

expr_matched <- expr_gene[
  ,
  common_samples,
  drop = FALSE
]

stopifnot(
  identical(
    clinical_matched$Sample,
    colnames(expr_matched)
  )
)

# 13. Save matching results
write.csv(
  clinical_matched,
  "GSE42743_clinical_OS_matched.csv",
  row.names = FALSE
)

saveRDS(
  expr_matched,
  "GSE42743_expression_OS_matched.rds"
)

coef11 <- c(
  DKK1   =  0.076646,
  PTX3   =  0.188128,
  UTS2   =  0.284250,
  DHRS2  =  0.107341,
  FOXA2  =  0.074343,
  JCHAIN = -0.016346,
  P2RY14 = -0.158901,
  SPINK6 = -0.125140,
  MASP1  = -0.288608,
  FCRL3  = -0.529318,
  FAIM2  = -0.463472
)

# Extract expression levels of the 11 genes
expr11 <- t(
  expr_matched[names(coef11), , drop = FALSE]
)

# Calculate risk scores
RiskScore11 <- as.numeric(
  expr11 %*% coef11
)

# Merge clinical information
validation_df <- clinical_matched

validation_df$RiskScore11 <- RiskScore11

# Median-based risk stratification
bestcut <- median(
  validation_df$RiskScore11,
  na.rm = TRUE
)

validation_df$RiskGroup <- ifelse(
  validation_df$RiskScore11 > bestcut,
  "High risk",
  "Low risk"
)

# Inspect results
summary(validation_df$RiskScore11)

table(validation_df$RiskGroup)

table(validation_df$RiskGroup, validation_df$OS)


table(clinical_df$Tissue)

table(clinical_tumor$Site)

table(clinical_tumor$OS)

length(common_samples)

library(survival)
library(survminer)
library(ggplot2)

# 1. Convert survival time from days to years
validation_df$OS.year <- validation_df$OS.time / 365

# 2. Set the risk group order
validation_df$RiskGroup <- factor(
  validation_df$RiskGroup,
  levels = c("Low risk", "High risk")
)

# 3. Check samples and death events
table(validation_df$RiskGroup, validation_df$OS)

# 4. Fit Kaplan-Meier survival curves
fit11 <- survfit(
  Surv(OS.year, OS) ~ RiskGroup,
  data = validation_df
)

# 5. Log-rank test
logrank <- survdiff(
  Surv(OS.year, OS) ~ RiskGroup,
  data = validation_df
)

pvalue <- pchisq(
  logrank$chisq,
  df = 1,
  lower.tail = FALSE
)

cat("Log-rank P =", pvalue, "\n")

# 6. Plot Kaplan-Meier curves
p_KM11 <- ggsurvplot(
  fit11,
  data = validation_df,
  
  conf.int = FALSE,
  risk.table = TRUE,
  tables.height = 0.28,
  tables.col = "strata",
  
  censor = TRUE,
  censor.shape = "|",
  censor.size = 3.5,
  
  pval = TRUE,
  pval.method = TRUE,
  
  palette = c("#2166AC", "#D7191C"),
  
  xlab = "Years",
  xlim = c(0, 5),
  break.time.by = 1,
  
  ylab = "Overall Survival",
  ylim = c(0, 1),
  surv.scale = "percent",
  
  legend = "top",
  legend.title = "",
  legend.labs = c("Low risk", "High risk"),
  
  title = "GSE42743",
  
  ggtheme = theme_classic(base_size = 14)
)

p_KM11$plot <- p_KM11$plot +
  theme(
    plot.title = element_text(hjust = 0.5)
  )

print(p_KM11)

# 7. Save PDF
pdf(
  "GSE42743_11Gene_Median_KM.pdf",
  width = 7,
  height = 7
)

print(p_KM11)
dev.off()

# Cox regression using risk groups
cox_group <- coxph(
  Surv(OS.year, OS) ~ RiskGroup,
  data = validation_df
)

summary(cox_group)

# Extract HR and 95% CI
exp(cbind(
  HR = coef(cox_group),
  confint(cox_group)
))

# Cox regression using continuous risk scores
cox_cont <- coxph(
  Surv(OS.year, OS) ~ RiskScore11,
  data = validation_df
)

summary(cox_cont)

# Check the proportional hazards assumption
cox.zph(cox_group)
cox.zph(cox_cont)

library(timeROC)

# OS time has already been converted to years
roc11 <- timeROC(
  T = validation_df$OS.year,
  delta = validation_df$OS,
  marker = validation_df$RiskScore11,
  cause = 1,
  weighting = "marginal",
  times = c(1, 3, 5),
  iid = TRUE
)

# Inspect AUC at each time point
data.frame(
  Time = roc11$times,
  AUC = roc11$AUC
)

# Save ROC curves
pdf(
  "GSE42743_11Gene_TimeROC.pdf",
  width = 6,
  height = 6
)

plot(
  roc11,
  time = 1,
  col = "#2166AC",
  lwd = 2,
  title = FALSE
)

plot(
  roc11,
  time = 3,
  add = TRUE,
  col = "#F4A259",
  lwd = 2
)

plot(
  roc11,
  time = 5,
  add = TRUE,
  col = "#B2182B",
  lwd = 2
)

legend(
  "bottomright",
  legend = paste0(
    c("1-year", "3-year", "5-year"),
    " AUC = ",
    round(roc11$AUC, 3)
  ),
  col = c("#2166AC", "#F4A259", "#B2182B"),
  lwd = 2,
  bty = "n"
)

dev.off()


#### Optimization


# ============================================================
# GSE42743: Independent validation of the 11-gene model
# Use local files without internet access
#
# Coefficients: 11genecoxcoef.xlsx
# Expression: GSE42743_RMA_gene_expression.rds
# Clinical data: GSE42743_clinical_raw.csv
# Grouping: GSE42743 cohort-specific median
# Outcome: Overall Survival
# Style: GSE65858 reference KM plot
# ============================================================

rm(list = ls())

library(readxl)
library(dplyr)
library(survival)
library(survminer)
library(ggplot2)

setwd(
  "/Users/wendw/Documents/HNSCC/GSE42743/"
)

# =====================================================
# 1. Check local files
# =====================================================

required_files <- c(
  "11genecoxcoef.xlsx",
  "GSE42743_RMA_gene_expression.rds",
  "GSE42743_clinical_raw.csv"
)

print(
  data.frame(
    File = required_files,
    Exists = file.exists(required_files)
  )
)

if (!all(file.exists(required_files))) {
  stop("missing")
}

# =====================================================
# 2. Read the 11-gene Cox coefficients
# =====================================================

gene <- as.data.frame(
  read_excel("11genecoxcoef.xlsx")
)

if (ncol(gene) < 2) {
  stop("Excel genes and coefs")
}

gene_names <- trimws(
  as.character(gene[[1]])
)

gene_coef <- suppressWarnings(
  as.numeric(as.character(gene[[2]]))
)

if (
  length(gene_names) != 11 ||
  anyNA(gene_names) ||
  any(gene_names == "") ||
  anyDuplicated(gene_names) ||
  any(!is.finite(gene_coef))
) {
  stop("error")
}

coef11 <- setNames(
  gene_coef,
  gene_names
)

print(coef11)

# =====================================================
# 3. Read the RMA-normalized expression matrix
# =====================================================

expr_gene <- readRDS(
  "GSE42743_RMA_gene_expression.rds"
)

expr_gene <- as.matrix(expr_gene)

storage.mode(expr_gene) <- "numeric"


print(dim(expr_gene))

if (anyDuplicated(rownames(expr_gene))) {
  stop("double genes")
}

# =====================================================
# 4. Automatically handle JCHAIN/IGJ aliases
# =====================================================

original_genes <- names(coef11)
mapped_genes <- original_genes

if (
  "JCHAIN" %in% mapped_genes &&
  !("JCHAIN" %in% rownames(expr_gene)) &&
  "IGJ" %in% rownames(expr_gene)
) {
  
  mapped_genes[
    mapped_genes == "JCHAIN"
  ] <- "IGJ"
  
  cat("\n matching JCHAIN -> IGJ\n")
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
    "missing genes：",
    paste(missing_genes, collapse = ", ")
  )
}

if (anyDuplicated(mapped_genes)) {
  stop("yes")
}

# =====================================================
# 5. Extract the 11-gene expression matrix
# =====================================================

expr11 <- expr_gene[
  mapped_genes,
  ,
  drop = FALSE
]

rownames(expr11) <- original_genes

stopifnot(
  identical(
    rownames(expr11),
    names(coef11)
  )
)

if (any(!is.finite(expr11))) {
  stop("NA")
}

# =====================================================
# 6. Calculate RiskScore11
# =====================================================

expr11_t <- t(expr11)

RiskScore11 <- as.numeric(
  expr11_t %*% coef11
)

# Extract GSM accession numbers from CEL sample names
sample_ids <- sub(
  "^(GSM[0-9]+).*",
  "\\1",
  rownames(expr11_t)
)

# Check whether GSM accession numbers were successfully extracted
if (any(!grepl("^GSM[0-9]+$", sample_ids))) {
  stop(
    "No GSM，",
    "check colnames(expr_gene)。"
  )
}

if (anyDuplicated(sample_ids)) {
  stop("Double GSM")
}

risk_df <- data.frame(
  Sample = sample_ids,
  RiskScore11 = RiskScore11,
  stringsAsFactors = FALSE
)

print(summary(risk_df$RiskScore11))

# =====================================================
# 7. Read local clinical data
# =====================================================

clinical <- read.csv(
  "GSE42743_clinical_raw.csv",
  row.names = 1,
  check.names = FALSE,
  stringsAsFactors = FALSE
)

print(dim(clinical))

print(colnames(clinical))

required_cols <- c(
  "geo_accession",
  "tu-vs-nl:ch1",
  "oc vs. op:ch1",
  "futime:ch1",
  "alldeath:ch1",
  "vital:ch1"
)

missing_cols <- setdiff(
  required_cols,
  colnames(clinical)
)

if (length(missing_cols) > 0) {
  stop(
    "missing cols",
    paste(missing_cols, collapse = ", ")
  )
}

# =====================================================
# 8. Extract clinical OS information
# =====================================================

clinical_df <- data.frame(
  Sample = as.character(
    clinical$geo_accession
  ),
  
  Tissue = as.character(
    clinical[["tu-vs-nl:ch1"]]
  ),
  
  Site = as.character(
    clinical[["oc vs. op:ch1"]]
  ),
  
  OS.time = suppressWarnings(
    as.numeric(
      as.character(
        clinical[["futime:ch1"]]
      )
    )
  ),
  
  OS = suppressWarnings(
    as.numeric(
      as.character(
        clinical[["alldeath:ch1"]]
      )
    )
  ),
  
  Vital = as.character(
    clinical[["vital:ch1"]]
  ),
  
  stringsAsFactors = FALSE
)

print(table(clinical_df$Tissue, useNA = "ifany"))

# =====================================================
# 9. Retain tumor samples only
# =====================================================

clinical_tumor <- clinical_df %>%
  filter(
    tolower(trimws(Tissue)) == "cancer"
  )

print(table(clinical_tumor$Site, useNA = "ifany"))

# =====================================================
# 10. Retain samples with valid OS data
# =====================================================

clinical_surv <- clinical_tumor %>%
  filter(
    is.finite(OS.time),
    OS.time > 0,
    OS %in% c(0, 1)
  )


if (anyDuplicated(clinical_surv$Sample)) {
  stop("ID Dup ")
}

# =====================================================
# 11. Strictly match expression and clinical data
# =====================================================

validation_df <- inner_join(
  clinical_surv,
  risk_df,
  by = "Sample"
)


if (nrow(validation_df) < 10) {
  stop("too small")
}

# =====================================================
# 12. Convert OS time from days to years
# =====================================================

validation_df$OS.year <- (
  validation_df$OS.time / 365
)


print(summary(validation_df$OS.year))

# =====================================================
# 13. Median-based RMScore stratification
# =====================================================

bestcut <- median(
  validation_df$RiskScore11,
  na.rm = TRUE
)

validation_df$RiskGroup <- factor(
  ifelse(
    validation_df$RiskScore11 > bestcut,
    "High risk",
    "Low risk"
  ),
  levels = c(
    "Low risk",
    "High risk"
  )
)


cat("Median cutoff：", bestcut, "\n")
print(table(validation_df$RiskGroup))

if (any(table(validation_df$RiskGroup) == 0)) {
  stop("NA")
}

# =====================================================
# 14. Kaplan-Meier survival analysis
# =====================================================

fit11 <- survfit(
  Surv(OS.year, OS) ~ RiskGroup,
  data = validation_df
)

logrank <- survdiff(
  Surv(OS.year, OS) ~ RiskGroup,
  data = validation_df
)

pvalue <- pchisq(
  logrank$chisq,
  df = 1,
  lower.tail = FALSE
)


# =====================================================
# 15. Cox regression
# =====================================================

cox_group <- coxph(
  Surv(OS.year, OS) ~ RiskGroup,
  data = validation_df
)

cox_summary <- summary(cox_group)

HR <- unname(
  cox_summary$conf.int[1, "exp(coef)"]
)

HR_low <- unname(
  cox_summary$conf.int[1, "lower .95"]
)

HR_high <- unname(
  cox_summary$conf.int[1, "upper .95"]
)

cat("\n========== Cox ==========\n")

cat(
  sprintf(
    "HR = %.3f (95%% CI %.3f-%.3f)\n",
    HR,
    HR_low,
    HR_high
  )
)

# =====================================================
# 16. Set KM plot style
# =====================================================

# Maintain consistency with the previous GSE65858 reference plot
my_colors <- c(
  "#2166AC",
  "#D7191C"
)

p_label <- paste0(
  "Log-rank\np = ",
  format.pval(
    pvalue,
    digits = 2,
    eps = 0.001
  )
)

# =====================================================
# 17. Plot Kaplan-Meier curves
# =====================================================

p_KM11 <- ggsurvplot(
  fit11,
  data = validation_df,
  
  # Dashed 50% survival line and median survival time line
  surv.median.line = "hv",
  
  conf.int = FALSE,
  
  # Number at risk
  risk.table = TRUE,
  risk.table.title = "Number at risk",
  tables.height = 0.28,
  tables.col = "strata",
  risk.table.y.text.col = TRUE,
  
  # Censoring marks
  censor = TRUE,
  censor.shape = "|",
  censor.size = 3.5,
  
  # Log-rank P
  pval = p_label,
  pval.method = FALSE,
  pval.coord = c(0.15, 0.25),
  
  # Blue and red color scheme
  palette = my_colors,
  
  # X-axis: 0-5 years
  xlab = "Years",
  xlim = c(0, 5),
  break.x.by = 1,
  
  # Y-axis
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
  title = "GSE42743",
  
  # White background
  ggtheme = theme_classic(
    base_size = 11
  )
)

# =====================================================
# 18. Adjust the main plot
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

# Retain the default risk table settings
# Avoid axis.text.y theme conflicts

# =====================================================
# 19. Display the KM plot
# =====================================================

print(p_KM11)

# =====================================================
# 20. Save PDF
# =====================================================

pdf(
  "GSE42743_11Gene_Median_KM_Final.pdf",
  width = 5,
  height = 5
)

print(p_KM11)

dev.off()

# =====================================================
# 21. Save 600 dpi PNG
# =====================================================

png(
  "GSE42743_11Gene_Median_KM_Final.png",
  width = 5,
  height = 5,
  units = "in",
  res = 600
)

print(p_KM11)

dev.off()

# =====================================================
# 22. Cox regression using continuous risk scores
# =====================================================

cox_cont <- coxph(
  Surv(OS.year, OS) ~ RiskScore11,
  data = validation_df
)


print(summary(cox_cont))

# =====================================================
# 23. Save results
# =====================================================

result_summary <- data.frame(
  Dataset = "GSE42743",
  Model = "11-gene",
  Cutoff_method = "Median",
  Cutoff_value = bestcut,
  
  Total_N = nrow(validation_df),
  
  Low_N = sum(
    validation_df$RiskGroup == "Low risk"
  ),
  
  High_N = sum(
    validation_df$RiskGroup == "High risk"
  ),
  
  Low_events = sum(
    validation_df$OS[
      validation_df$RiskGroup == "Low risk"
    ] == 1
  ),
  
  High_events = sum(
    validation_df$OS[
      validation_df$RiskGroup == "High risk"
    ] == 1
  ),
  
  Logrank_P = pvalue,
  
  HR = HR,
  HR_lower95 = HR_low,
  HR_upper95 = HR_high
)

write.csv(
  result_summary,
  "GSE42743_11Gene_Median_KM_statistics.csv",
  row.names = FALSE
)

write.csv(
  validation_df,
  "GSE42743_11Gene_RiskScore_validation.csv",
  row.names = FALSE
)

write.csv(
  gene_mapping,
  "GSE42743_11Gene_GeneMapping.csv",
  row.names = FALSE
)

save(
  coef11,
  gene_mapping,
  validation_df,
  fit11,
  cox_group,
  cox_cont,
  result_summary,
  file = "GSE42743_11Gene_Median_validation.RData"
)

cat(getwd(), "\n")



