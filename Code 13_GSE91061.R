


# GSE91061 (melanoma), positive, 51 PRE patients

setwd(dir = "/Users/wendw/Desktop/HNSCC/HNSC_4/indepedentcohort/GSE91061/")


# ============================================================
# GSE91061: 11-gene RMScore OS analysis
# 51 pretreatment patients -- complete corrected version
# ============================================================

# 0. Load R packages -----------------------------------------------

packages <- c(
  "dplyr", "readxl", "survival",
  "survminer", "ggplot2"
)

for (pkg in packages) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    install.packages(pkg)
  }
  library(pkg, character.only = TRUE)
}

outdir <- "GSE91061_11gene_PRE51_corrected"

dir.create(outdir, recursive = TRUE, showWarnings = FALSE)


# 1. Read expression matrix -------------------------------------------

expr_raw <- read.table(
  "Melanoma-GSE91061.Response.tsv",
  sep = "\t",
  row.names = 1,
  header = TRUE,
  check.names = FALSE,
  stringsAsFactors = FALSE,
  fill = TRUE
)

stopifnot("GENE_SYMBOL" %in% colnames(expr_raw))

# Clean gene names
expr_raw$GENE_SYMBOL <- trimws(
  as.character(expr_raw$GENE_SYMBOL)
)

expr_raw <- expr_raw %>%
  filter(
    !is.na(GENE_SYMBOL),
    GENE_SYMBOL != ""
  ) %>%
  distinct(GENE_SYMBOL, .keep_all = TRUE)

# ============================================================
# Key fix: clear existing row names and reset them using GENE_SYMBOL
# ============================================================

expr_raw <- as.data.frame(expr_raw)

rownames(expr_raw) <- NULL

gene_symbols <- expr_raw$GENE_SYMBOL

expr_raw$GENE_SYMBOL <- NULL

rownames(expr_raw) <- gene_symbols

expr_mat <- as.matrix(expr_raw)

storage.mode(expr_mat) <- "numeric"

cat("\nExpression matrix dimensions:\n")
print(dim(expr_mat))

cat("\nNumber of duplicate genes:")
print(sum(duplicated(rownames(expr_mat))))

cat("\nExpression value distribution:\n")
print(summary(as.vector(expr_mat)))

# Do not apply log2 transformation; retain the previous analysis scale
# expr_mat <- log2(expr_mat + 1)


# 2. Read 11-gene model coefficients -------------------------------------

gene_lasso <- as.data.frame(
  read_excel("11genecoxcoef.xlsx")
)

gene_lasso <- gene_lasso[, 1:2]

colnames(gene_lasso) <- c("Gene", "Coefficient")

gene_lasso$Gene <- trimws(
  as.character(gene_lasso$Gene)
)

gene_lasso$Coefficient <- as.numeric(
  as.character(gene_lasso$Coefficient)
)

stopifnot(
  nrow(gene_lasso) == 11,
  !anyNA(gene_lasso$Coefficient),
  !anyDuplicated(gene_lasso$Gene)
)

# JCHAIN/IGJ gene name compatibility
gene_lasso$OriginalGene <- gene_lasso$Gene

if (
  "JCHAIN" %in% gene_lasso$Gene &&
  !"JCHAIN" %in% rownames(expr_mat) &&
  "IGJ" %in% rownames(expr_mat)
) {
  gene_lasso$Gene[
    gene_lasso$Gene == "JCHAIN"
  ] <- "IGJ"
}

gene_names <- gene_lasso$Gene
gene_coef <- gene_lasso$Coefficient

missing_genes <- setdiff(
  gene_names,
  rownames(expr_mat)
)

if (length(missing_genes) > 0) {
  stop(
    "Genes missing from expression matrix:",
    paste(missing_genes, collapse = ", ")
  )
}

stopifnot(!anyDuplicated(gene_names))

cat("\n11-gene model coefficients:\n")
print(gene_lasso)


# 3. Calculate RMScore --------------------------------------------

expr_11 <- expr_mat[
  gene_names, , drop = FALSE
]

x <- t(expr_11)

storage.mode(x) <- "numeric"

stopifnot(
  identical(colnames(x), gene_names),
  all(is.finite(x))
)

risk_score <- as.vector(x %*% gene_coef)

names(risk_score) <- rownames(x)

risk_df <- data.frame(
  Sample = names(risk_score),
  RMScore = as.numeric(risk_score),
  row.names = NULL
)

cat("\nRMScore for all samples:\n")
print(summary(risk_df$RMScore))

write.csv(
  risk_df,
  file.path(outdir, "01_All_samples_RMScore.csv"),
  row.names = FALSE
)


# 4. Read clinical data -------------------------------------------

surv_raw <- read.table(
  "Melanoma-GSE9106_surv.tsv",
  sep = "\t",
  row.names = 1,
  header = TRUE,
  check.names = FALSE,
  stringsAsFactors = FALSE,
  fill = TRUE
)

required_cols <- c(
  "sample_id",
  "patient_name",
  "Treatment",
  "overall survival (days)",
  "vital status"
)

stopifnot(
  all(required_cols %in% colnames(surv_raw))
)

surv_df <- surv_raw %>%
  transmute(
    Sample = trimws(as.character(sample_id)),
    PatientID = trimws(as.character(patient_name)),
    Treatment = toupper(
      trimws(as.character(Treatment))
    ),
    OS.time.days = suppressWarnings(
      as.numeric(
        as.character(`overall survival (days)`)
      )
    ),
    vital_status = tolower(
      trimws(as.character(`vital status`))
    )
  ) %>%
  mutate(
    OS = case_when(
      vital_status == "dead" ~ 1,
      vital_status %in% c("alive", "living") ~ 0,
      TRUE ~ NA_real_
    ),
    OS.time = OS.time.days / 30
  )

cat("\nNumber of clinical samples:", nrow(surv_df), "\n")
print(table(surv_df$Treatment, useNA = "ifany"))


# 5. Match expression and clinical data -----------------------------------------

stopifnot(
  !anyDuplicated(risk_df$Sample),
  !anyDuplicated(surv_df$Sample)
)

data_matched <- inner_join(
  risk_df,
  surv_df,
  by = "Sample"
)

cat("\nNumber of successfully matched samples:", nrow(data_matched), "\n")


# 6. Select 51 PRE patients ----------------------------------------

data_pre <- data_matched %>%
  filter(
    Treatment == "PRE",
    !is.na(PatientID),
    PatientID != "",
    is.finite(RMScore),
    is.finite(OS.time),
    OS.time > 0,
    !is.na(OS)
  )

# Check whether any patient has multiple PRE samples
duplicate_check <- data_pre %>%
  count(PatientID, name = "n") %>%
  filter(n > 1)

if (nrow(duplicate_check) > 0) {
  print(duplicate_check)
  stop("Multiple PRE samples exist for the same patient. Please check first.")
}

data_pre51 <- data_pre %>%
  arrange(PatientID) %>%
  mutate(score = RMScore)

cat("\n===================================\n")
cat("PRE patient selection results\n")
cat("===================================\n")

cat("Number of patients:", nrow(data_pre51), "\n")
cat("Death events:", sum(data_pre51$OS == 1), "\n")
cat("Censored observations:", sum(data_pre51$OS == 0), "\n")

print(summary(data_pre51$score))

stopifnot(
  nrow(data_pre51) == 51,
  n_distinct(data_pre51$PatientID) == 51,
  sum(data_pre51$OS == 1) == 34,
  sum(data_pre51$OS == 0) == 17
)


# 7. Median-based grouping of 51 patients -------------------------------------

median_pre51 <- median(data_pre51$score)

data_pre51$group <- factor(
  ifelse(
    data_pre51$score > median_pre51,
    "High RMScore",
    "Low RMScore"
  ),
  levels = c("Low RMScore", "High RMScore")
)

cat("\nMedian for 51 PRE patients:", median_pre51, "\n")

cat("\nGroup sizes:\n")
print(table(data_pre51$group))

cat("\nGroups and OS events:\n")
print(table(data_pre51$group, data_pre51$OS))

stopifnot(
  sum(data_pre51$group == "Low RMScore") == 26,
  sum(data_pre51$group == "High RMScore") == 25
)

write.csv(
  data_pre51,
  file.path(outdir, "02_PRE51_patient_data.csv"),
  row.names = FALSE
)


# 8. Continuous RMScore Cox regression -------------------------------------

cox_pre51 <- coxph(
  Surv(OS.time, OS) ~ score,
  data = data_pre51
)

cat("\nContinuous RMScore Cox results:\n")
print(summary(cox_pre51))

continuous_result <- data.frame(
  Model = "Continuous RMScore",
  HR = as.numeric(exp(coef(cox_pre51))),
  Lower95CI = as.numeric(
    exp(confint(cox_pre51))[, 1]
  ),
  Upper95CI = as.numeric(
    exp(confint(cox_pre51))[, 2]
  ),
  P = as.numeric(
    summary(cox_pre51)$coefficients[1, 5]
  ),
  C_index = as.numeric(
    summary(cox_pre51)$concordance[1]
  )
)

write.csv(
  continuous_result,
  file.path(outdir, "03_PRE51_Continuous_Cox.csv"),
  row.names = FALSE
)


# 9. Median-based group Cox regression --------------------------------------

cox_pre51_group <- coxph(
  Surv(OS.time, OS) ~ group,
  data = data_pre51
)

cat("\nMedian-based group Cox results:\n")
print(summary(cox_pre51_group))

group_result <- data.frame(
  Comparison = "High vs Low RMScore",
  HR = as.numeric(
    exp(coef(cox_pre51_group))
  ),
  Lower95CI = as.numeric(
    exp(confint(cox_pre51_group))[, 1]
  ),
  Upper95CI = as.numeric(
    exp(confint(cox_pre51_group))[, 2]
  ),
  P = as.numeric(
    summary(cox_pre51_group)$coefficients[1, 5]
  )
)

write.csv(
  group_result,
  file.path(outdir, "04_PRE51_Group_Cox.csv"),
  row.names = FALSE
)


# 10. Kaplan-Meier survival analysis ----------------------------------

fit_pre51 <- survfit(
  Surv(OS.time, OS) ~ group,
  data = data_pre51
)

logrank_pre51 <- survdiff(
  Surv(OS.time, OS) ~ group,
  data = data_pre51
)

pvalue_pre51 <- pchisq(
  logrank_pre51$chisq,
  df = length(logrank_pre51$n) - 1,
  lower.tail = FALSE
)

cat("\nLog-rank P for 51 PRE patients:", pvalue_pre51, "\n")


# 11. Plot KM curves --------------------------------------------

p_pre51 <- ggsurvplot(
  fit_pre51,
  data = data_pre51,
  risk.table = TRUE,
  tables.height = 0.28,
  tables.col = "strata",
  conf.int = FALSE,
  censor = TRUE,
  censor.shape = "|",
  censor.size = 3,
  pval = TRUE,
  pval.method = FALSE,
  palette = c("#337fba", "#E64B63"),
  xlab = "Months",
  xlim = c(0, 39),
  break.x.by = 6,
  ylab = "Overall Survival",
  ylim = c(0, 1),
  legend = "top",
  legend.title = "",
  legend.labs = c(
    "Low RMScore",
    "High RMScore"
  ),
  title = "GSE91061 PRE-treatment (n = 51)",
  ggtheme = theme_classic(base_size = 13)
)

p_pre51$plot <- p_pre51$plot +
  theme(
    plot.title = element_text(
      hjust = 0.5,
      face = "bold",
      size = 14
    )
  )

print(p_pre51)


# 12. Save PDF -----------------------------------------------

pdf(
  file.path(outdir, "05_PRE51_OS_KM1.pdf"),
  width = 8,
  height = 7
)

print(p_pre51)

dev.off()

##Refine plot appearance


library(survival)
library(survminer)
library(ggplot2)
library(ggpubr)

# =====================================================
# 11. Regenerate KM survival curves
# =====================================================

# Ensure the output directory exists
if (!exists("outdir")) {
  outdir <- getwd()
}
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

# Set colors
km_colors <- c("#00529B", "#FF2020")

# Regenerate KM plot without inheriting the old theme
p_pre51 <- ggsurvplot(
  fit = fit_pre51,
  data = data_pre51,
  
  # Survival curves
  conf.int = FALSE,
  linewidth = 0.9,
  
  # Dashed median survival lines
  surv.median.line = "hv",
  
  # Censoring marks
  censor = TRUE,
  censor.shape = "|",
  censor.size = 3,
  
  # Log-rank P value
  pval = TRUE,
  pval.method = FALSE,
  pval.size = 3.6,
  pval.coord = c(0.5, 0.12),
  
  # Blue and red color scheme
  palette = km_colors,
  
  # Number-at-risk table
  risk.table = TRUE,
  risk.table.title = "Number at risk",
  risk.table.height = 0.25,
  risk.table.col = "strata",
  risk.table.y.text = TRUE,
  risk.table.y.text.col = TRUE,
  
  # X-axis
  xlab = "Months",
  xlim = c(0, 36),
  break.x.by = 6,
  
  # Y-axis
  ylab = "Overall Survival",
  ylim = c(0, 1),
  surv.scale = "percent",
  
  # Legend
  legend = "top",
  legend.title = "",
  legend.labs = c("Low RMScore", "High RMScore"),
  
  # Title
  title = "GSE91061",
  
  # Start axes at the origin
  axes.offset = FALSE,
  
  # Theme
  ggtheme = theme_classic(base_size = 11),
  tables.theme = theme_classic(base_size = 10)
)

# =====================================================
# 12. Refine main plot appearance
# =====================================================

p_pre51$plot <- p_pre51$plot +
  theme(
    plot.title = element_text(
      hjust = 0.5,
      face = "bold",
      size = 15,
      colour = "#4D4D4D",
      margin = margin(b = 8)
    ),
    
    legend.position = "top",
    legend.justification = "center",
    legend.direction = "horizontal",
    
    legend.text = element_text(
      size = 10,
      face = "bold"
    ),
    
    legend.key.width = grid::unit(1, "cm"),
    
    axis.title.x = element_text(
      size = 11,
      margin = margin(t = 8)
    ),
    
    axis.title.y = element_text(
      size = 11,
      margin = margin(r = 8)
    ),
    
    axis.text = element_text(
      size = 9,
      colour = "black"
    ),
    
    axis.line = element_line(
      colour = "black",
      linewidth = 0.5
    ),
    
    axis.ticks = element_line(
      colour = "black",
      linewidth = 0.4
    ),
    
    panel.grid = element_blank(),
    
    plot.margin = margin(
      t = 5, r = 12, b = 5, l = 8
    )
  )

# =====================================================
# 13. Do not modify the risk table theme separately
# =====================================================

# The risk table is already configured in ggsurvplot()
# Do not use theme_cleantable()
# Do not modify p_pre51$table$theme$axis.text.y

# =====================================================
# 14. Display the complete plot
# =====================================================

print(p_pre51)

# =====================================================
# 15. Save vector PDF
# =====================================================

pdf(
  file = file.path(
    outdir,
    "GSE91061_PRE51_OS_KM_Beautified.pdf"
  ),
  width = 7,
  height = 5.0,
  family = "Helvetica"
)

print(p_pre51)
dev.off()

# =====================================================
# 16. Save 600 dpi PNG
# =====================================================

png(
  filename = file.path(
    outdir,
    "GSE91061_PRE51_OS_KM_Beautified.png"
  ),
  width = 5.6,
  height = 5.0,
  units = "in",
  res = 600
)

# Display the modified plot
print(p_pre51)
print(p_pre51)
dev.off()

cat("KM survival curves completed!\n")
cat("File save location:", normalizePath(outdir), "\n")





# 13. Save 600 dpi TIFF ---------------------------------------

tiff(
  file.path(outdir, "06_PRE51_OS_KM_600dpi.tiff"),
  width = 8,
  height = 7,
  units = "in",
  res = 600,
  compression = "lzw"
)

print(p_pre51)

dev.off()


# 14. Save analysis summary ------------------------------------------

summary_result <- data.frame(
  Dataset = "GSE91061",
  Cohort = "PRE-treatment",
  N = nrow(data_pre51),
  Events = sum(data_pre51$OS == 1),
  Censored = sum(data_pre51$OS == 0),
  Cutoff_method = "Median",
  Median_cutoff = median_pre51,
  Low_N = sum(
    data_pre51$group == "Low RMScore"
  ),
  High_N = sum(
    data_pre51$group == "High RMScore"
  ),
  Logrank_P = pvalue_pre51,
  Continuous_HR = continuous_result$HR,
  Continuous_P = continuous_result$P,
  Group_HR = group_result$HR,
  Group_P = group_result$P,
  C_index = continuous_result$C_index
)

print(summary_result)

write.csv(
  summary_result,
  file.path(outdir, "07_PRE51_Analysis_Summary.csv"),
  row.names = FALSE
)


# 15. Save complete R objects -----------------------------------------

saveRDS(
  list(
    coefficients = gene_lasso,
    data = data_pre51,
    median_cutoff = median_pre51,
    cox_continuous = cox_pre51,
    cox_group = cox_pre51_group,
    km_fit = fit_pre51,
    km_plot = p_pre51,
    logrank_p = pvalue_pre51,
    summary = summary_result
  ),
  file.path(outdir, "GSE91061_PRE51_complete.rds")
)


# 16. Final output ----------------------------------------------

cat("\n===================================\n")
cat("GSE91061 PRE51 analysis completed\n")
cat("===================================\n")

cat("Number of patients:", nrow(data_pre51), "\n")
#Number of patients: 51 
cat("Death events:", sum(data_pre51$OS == 1), "\n")
#Death events: 34 
cat("Median cutoff:", median_pre51, "\n")
#Median cutoff: -0.6983755 
cat("Log-rank P:", pvalue_pre51, "\n")
#Log-rank P: 0.03765121 
cat("Continuous Cox P:", continuous_result$P, "\n")
#Continuous Cox P: 0.3192665 
cat("Group Cox HR:", group_result$HR, "\n")
#Group Cox HR: 2.036214 
cat("Group Cox P:", group_result$P, "\n")
#Group Cox P: 0.04182733 
cat("Results directory:", outdir, "\n")


# View current working directory
getwd()

# View current outdir
print(outdir)

# Search for GSE91061 RDS files
rds_files <- list.files(
  path = getwd(),
  pattern = "GSE91061_PRE51_complete\\.rds$",
  recursive = TRUE,
  full.names = TRUE
)

print(rds_files)

# Confirm that only one file was found
stopifnot(length(rds_files) == 1)

# Read RDS
result_pre51 <- readRDS(rds_files[1])

# Reset GSE91061 results directory
outdir_pre51 <- dirname(rds_files[1])

# Inspect objects
names(result_pre51)

# View analysis summary
print(result_pre51$summary)

