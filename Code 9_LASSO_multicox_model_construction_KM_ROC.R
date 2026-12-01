

# LASSO and multicox model construction 
# Km in training cohort and internal validation cohort
# C-index and time-dependent AUC of the 11-gene model

setwd(dir = "/Users/wendw/Desktop/HNSCC/HNSC_2/lasso/")
setwd("/Users/wendw/Desktop/HNSCC/HNSC_2/lasso/")

getwd()
library(tidyverse)
library(ggplot2)
library(glmnet)
library(survival)
library(survminer)
# Data preparation --------------------------------------------------------------------

# ==========================================================
# 1. Load R packages
# ==========================================================

library(glmnet)
packageVersion("glmnet")
#[1] 5.2
library(survival)
library(survminer)

# Set the random seed
set.seed(2)


# ==========================================================
# 2. Read the TCGA training cohort
# ==========================================================

train <- read.table(
  "train.txt",
  sep = "\t",
  row.names = 1,
  header = TRUE,
  check.names = FALSE,
  stringsAsFactors = FALSE
)

# Read candidate genes selected by univariate Cox regression
gene <- read.csv(
  "cox_cluster_deg_p0.05_med_p0.01.csv",
  header = TRUE,
  check.names = FALSE,
  stringsAsFactors = FALSE
)

# Extract gene names
candidate_genes <- unique(gsub("_", "-", gene[, 1]))

# Check for missing genes
missing_genes <- setdiff(candidate_genes, colnames(train))

if (length(missing_genes) > 0) {
  print(missing_genes)
  stop("Number of deleted genes in training cohort")
}

cat("Number of candidate genes:", length(candidate_genes), "\n")
# Number of candidate genes: 114

# ==========================================================
# 3. Prepare the expression matrix and survival data
# ==========================================================

# Extract candidate gene expression levels
expr <- train[, candidate_genes, drop = FALSE]

# Maintain consistency with the original code
# Prerequisite: original expression values are nonnegative and have not been log-transformed
expr <- log2(expr + 1)

# Extract OS information
surv_data <- data.frame(
  Sample = rownames(train),
  OS.time = train$OS.time / 365.25,
  OS = train$OS
)

# Remove samples with missing data
keep <- complete.cases(surv_data)

expr <- expr[keep, , drop = FALSE]
surv_data <- surv_data[keep, , drop = FALSE]

# Check survival event coding
stopifnot(all(surv_data$OS %in% c(0, 1)))

# Construct LASSO inputs
x <- as.matrix(expr)

y <- Surv(
  time = surv_data$OS.time,
  event = surv_data$OS
)

cat("Number of training samples:", nrow(x), "\n")
# Number of training samples: 257 
cat("Number of candidate genes:", ncol(x), "\n")
# Number of candidate genes: 114 

# ==========================================================
# 4. LASSO-Cox regression
# ==========================================================

set.seed(2)

cvfit <- cv.glmnet(
  x = x,
  y = y,
  family = "cox",
  alpha = 1,
  nfolds = 10,
  maxit = 10000
)

# Inspect the optimal lambda values
cat("lambda.min =", cvfit$lambda.min, "\n")
cat("lambda.1se =", cvfit$lambda.1se, "\n")


# ==========================================================
# 5. Save LASSO analysis plots
# ==========================================================

# 5.1 LASSO coefficient path plot
pdf(
  "LASSO_Coefficient_Path.pdf",
  width = 6,
  height = 5
)

plot(
  cvfit$glmnet.fit,
  xvar = "lambda",
  label = TRUE
)

dev.off()


# 5.2 Ten-fold cross-validation plot
pdf(
  "LASSO_Cross_Validation.pdf",
  width = 6,
  height = 5
)

plot(cvfit)

dev.off()


# ==========================================================
# 6. Extract genes selected by LASSO
# ==========================================================

# Extract regression coefficients at lambda.min
coef_matrix <- as.matrix(
  coef(cvfit, s = "lambda.min")
)

# Prepare the coefficient table
lasso_result <- data.frame(
  Gene = rownames(coef_matrix),
  Coefficient = as.numeric(coef_matrix[, 1])
)

# Retain only genes with nonzero coefficients
lasso_result <- lasso_result[
  lasso_result$Coefficient != 0,
  ,
  drop = FALSE
]

# Inspect the selection results
print(lasso_result)

cat(
  "Final selected genes:",
  nrow(lasso_result),
  "\n"
)

# Save genes and coefficients
write.csv(
  lasso_result,
  "LASSO_seed2_Selected_Genes.csv",
  row.names = FALSE
)


# ==========================================================
# Save the model and results
# ==========================================================

saveRDS(
  cvfit,
  "LASSO_Cox_Model_seed2.rds"
)


cat("LASSO Done \n")

# ================================================================
# 11-gene Cox model: Train + Test KM, unified publication style
# Run from top to bottom. Input: train.txt, test.txt
# ================================================================

# 0. Packages and paths
pkgs <- c('survival','survminer','ggplot2')
for (pkg in pkgs) {
  if (!requireNamespace(pkg, quietly=TRUE)) install.packages(pkg)
  library(pkg, character.only=TRUE)
}
# Uncomment and change this if your working directory is different:
# setwd('/Users/wendw/Desktop/HNSCC/HNSC_2/lasso/')
outdir <- '11Gene_Train_Test_KM_Final'
dir.create(outdir, showWarnings=FALSE, recursive=TRUE)

# 1. Read both cohorts; original files: rows = patients, columns = genes
train <- read.table('train.txt', sep='\t', header=TRUE, row.names=1,
                    check.names=FALSE, stringsAsFactors=FALSE)
test  <- read.table('test.txt', sep='\t', header=TRUE, row.names=1,
                    check.names=FALSE, stringsAsFactors=FALSE)

###KLRC4-KLRK1 was excluded because it represented a readthrough transcript, which posed challenges for reliable expression quantification and compromised cross-platform transferability 

genes11 <- c('DKK1','PTX3','UTS2','DHRS2','FOXA2','JCHAIN',
             'P2RY14','SPINK6','MASP1','FCRL3','FAIM2')

# 2. Same preprocessing for Train and Test
# IMPORTANT: The original script assumes nonnegative, unlogged expression.
# If the files are already log-transformed, set expression_is_raw <- FALSE.
expression_is_raw <- TRUE
prepare_data <- function(dat, cohort) {
  required <- c(genes11,'OS.time','OS')
  missing <- setdiff(required, colnames(dat))
  if (length(missing)) stop(cohort, ' missing columns: ', paste(missing,collapse=', '))
  dat <- dat[,required,drop=FALSE]
  dat[] <- lapply(dat, function(z) suppressWarnings(as.numeric(as.character(z))))
  dat <- dat[complete.cases(dat),,drop=FALSE]
  if (!nrow(dat)) stop(cohort, ': no complete samples')
  if (!all(dat$OS %in% c(0,1))) stop(cohort, ': OS must be 0/1')
  if (any(dat$OS.time <= 0)) dat <- dat[dat$OS.time > 0,,drop=FALSE]
  if (!nrow(dat)) stop(cohort, ': no positive survival time')
  if (expression_is_raw) {
    if (any(as.matrix(dat[,genes11,drop=FALSE]) < 0))
      stop(cohort, ': negative expression; verify preprocessing')
    dat[,genes11] <- log2(as.matrix(dat[,genes11,drop=FALSE]) + 1)
  }
  # Original OS.time unit is DAYS; convert to YEARS in both cohorts
  dat$OS.years <- dat$OS.time / 365.25
  cat(cohort, ': n=',nrow(dat),', events=',sum(dat$OS==1), '\n',sep='')
  dat
}
train_data <- prepare_data(train,'Train')
test_data  <- prepare_data(test,'Test')



# 3. Fit multivariable Cox ONLY on training cohort
cox_formula <- as.formula(paste('Surv(OS.years, OS) ~',paste(genes11,collapse=' + ')))
multi_cox <- coxph(cox_formula, data=train_data, ties='efron', x=TRUE)
print(summary(multi_cox))
coef11 <- coef(multi_cox)[genes11]
if (anyNA(coef11) || !all(is.finite(coef11))) stop('Cox coefficients not estimable')
coef_table <- data.frame(Gene=genes11, Coefficient=as.numeric(coef11),
                         HR=exp(as.numeric(coef11)))
write.csv(coef_table,file.path(outdir,'11Gene_Train_Cox_Coefficients.csv'),row.names=FALSE)
saveRDS(multi_cox,file.path(outdir,'11Gene_Train_Cox_Model.rds'))
cat('\nModel formula:\nRiskScore = ',
    paste(sprintf('(%.6f * %s)',coef11,genes11),collapse=' + '),'\n',sep='')



# ============================================================
# Multivariable Cox regression coefficient plot
# ============================================================

library(ggplot2)
library(dplyr)

plot_coef <- coef_table %>%
  arrange(Coefficient) %>%
  mutate(
    Gene = factor(Gene, levels = Gene),
    Direction = ifelse(
      Coefficient > 0,
      "Positive",
      "Negative"
    )
  )

p_coef <- ggplot(
  plot_coef,
  aes(x = Gene, y = Coefficient, fill = Direction)
) +
  geom_col(width = 0.7) +
  geom_hline(
    yintercept = 0,
    color = "black",
    linewidth = 0.5
  ) +
  scale_fill_manual(
    values = c(
      "Positive" = "#E64B35",
      "Negative" = "#2166AC"
    )
  ) +
  coord_flip() +
  labs(
    x = NULL,
    y = "Multivariable Cox coefficient"
  ) +
  theme_classic(base_size = 13) +
  theme(
    axis.text = element_text(
      color = "black",
      size = 12
    ),
    axis.title = element_text(
      face = "bold",
      size = 13
    ),
    legend.position = "none"
  )

print(p_coef)

# Save PDF
ggsave(
  file.path(outdir, "11Gene_Multivariable_Cox_Coefficients.pdf"),
  plot = p_coef,
  width = 6,
  height = 5
)

# Save 600 dpi TIFF
ggsave(
  file.path(outdir, "11Gene_Multivariable_Cox_Coefficients.tiff"),
  plot = p_coef,
  width = 6,
  height = 5,
  dpi = 600,
  compression = "lzw"
)



# 4. Apply SAME training coefficients to both cohorts
score_data <- function(dat) {
  dat$RiskScore <- as.numeric(as.matrix(dat[,genes11,drop=FALSE]) %*% coef11)
  dat
}
train_data <- score_data(train_data)
test_data  <- score_data(test_data)

# 5. Risk grouping: training median as primary fixed threshold
train_cutoff <- median(train_data$RiskScore)
test_cutoff  <- median(test_data$RiskScore)
make_group <- function(scores, cutoff) {
  factor(ifelse(scores > cutoff,'High','Low'),levels=c('Low','High'))
}
train_data$RiskGroup <- make_group(train_data$RiskScore,train_cutoff)
test_data$RiskGroup_trainCutoff <- make_group(test_data$RiskScore,train_cutoff)

cat('\nTraining median cutoff:',train_cutoff,'\n')
cat('Train groups:\n');print(table(train_data$RiskGroup))
cat('Test using train cutoff:\n');print(table(test_data$RiskGroup_trainCutoff))


### Refine plot appearance
library(survival)
library(survminer)
library(ggplot2)
library(dplyr)
library(grid)
library(ragg)

dir.create(
  outdir,
  recursive = TRUE,
  showWarnings = FALSE
)

# ============================================================
# 6. Unified KM plotter
# Publication-quality Kaplan-Meier survival curves
# ============================================================

plot_km <- function(
    dat,
    group_col,
    cohort_title,
    file_prefix,
    x_limit = NULL,
    x_break = 2
) {
  
  # ==========================================================
  # 6.1 Data validation and risk grouping
  # ==========================================================
  
  dat <- as.data.frame(dat)
  
  stopifnot(
    all(
      c("OS.years", "OS", group_col) %in%
        colnames(dat)
    )
  )
  
  dat$PlotGroup <- factor(
    as.character(dat[[group_col]]),
    levels = c("Low", "High"),
    labels = c("Low risk", "High risk")
  )
  
  # Remove records unsuitable for survival analysis
  dat <- dat[
    !is.na(dat$PlotGroup) &
      is.finite(dat$OS.years) &
      dat$OS.years >= 0 &
      dat$OS %in% c(0, 1),
    ,
    drop = FALSE
  ]
  
  cat("\n====================================\n")
  cat(cohort_title, "\n")
  cat("Number of samples:", nrow(dat), "\n")
  
  print(table(dat$PlotGroup))
  
  n_groups <- sum(
    table(dat$PlotGroup) > 0
  )
  
  if (n_groups < 2L) {
    
    warning(
      cohort_title,
      ": only one risk group; KM comparison not possible"
    )
    
    return(NULL)
  }
  
  # ==========================================================
  # 6.2 Kaplan-Meier survival analysis
  # ==========================================================
  
  fit <- survfit(
    Surv(OS.years, OS) ~ PlotGroup,
    data = dat
  )
  
  # Log-rank test
  lr <- survdiff(
    Surv(OS.years, OS) ~ PlotGroup,
    data = dat
  )
  
  p <- pchisq(
    lr$chisq,
    df = length(lr$n) - 1,
    lower.tail = FALSE
  )
  
  # P-value display format
  p_label <- if (p < 0.0001) {
    
    "p < 0.0001"
    
  } else {
    
    paste0(
      "p = ",
      formatC(
        p,
        format = "f",
        digits = 4
      )
    )
  }
  
  # ==========================================================
  # 6.3 X-axis range
  # ==========================================================
  
  if (is.null(x_limit)) {
    
    x_limit <- max(
      x_break,
      ceiling(
        max(dat$OS.years) / x_break
      ) * x_break
    )
  }
  
  # ==========================================================
  # 6.4 Consistent colors
  # ==========================================================
  
  risk_colors <- c(
    "#00529B",
    "#FF0000"
  )
  
  # ==========================================================
  # 6.5 Plot KM curves
  # ==========================================================
  
  g <- ggsurvplot(
    
    fit = fit,
    data = dat,
    
    # Survival curve colors and line width
    palette = risk_colors,
    size = 0.85,
    linetype = 1,
    
    # Censoring marks
    censor = TRUE,
    censor.shape = 3,
    censor.size = 2.5,
    
    # Hide confidence intervals
    conf.int = FALSE,
    
    # Manually add the log-rank P value
    pval = FALSE,
    pval.method = FALSE,
    
    # Dashed lines for median survival time
    surv.median.line = "hv",
    
    # Number at risk
    risk.table = TRUE,
    risk.table.title = "Number at risk",
    risk.table.height = 0.27,
    risk.table.fontsize = 3.8,
    
    risk.table.col = "strata",
    risk.table.y.text = TRUE,
    risk.table.y.text.col = TRUE,
    
    # Axes
    xlab = "Years",
    ylab = "Overall Survival",
    
    xlim = c(0, x_limit),
    break.time.by = x_break,
    
    ylim = c(0, 1),
    break.y.by = 0.25,
    surv.scale = "percent",
    
    # Legend
    legend = "top",
    legend.title = "",
    legend.labs = c(
      "Low risk",
      "High risk"
    ),
    
    # Theme
    ggtheme = theme_classic(
      base_size = 12
    ),
    
    tables.theme = theme_classic(
      base_size = 11
    ),
    
    axes.offset = FALSE
  )
  
  # ==========================================================
  # 6.6 Main plot styling
  # ==========================================================
  
  g$plot <- g$plot +
    
    # Add the log-rank P value in the lower-left corner
    annotate(
      "text",
      x = x_limit * 0.035,
      y = 0.16,
      label = paste0(
        "Log-rank\n",
        p_label
      ),
      hjust = 0,
      vjust = 0,
      size = 4.0,
      colour = "black",
      lineheight = 0.95
    ) +
    
    labs(
      title = cohort_title,
      x = "Years",
      y = "Overall Survival"
    ) +
    
    theme(
      
      # Title: centered, regular font
      plot.title = element_text(
        hjust = 0.5,
        face = "plain",
        size = 14,
        colour = "black",
        margin = margin(b = 5)
      ),
      
      # X-axis title
      axis.title.x = element_text(
        size = 12,
        face = "plain",
        colour = "black",
        margin = margin(t = 3)
      ),
      
      # Y-axis title
      axis.title.y = element_text(
        size = 12,
        face = "plain",
        colour = "black",
        margin = margin(r = 5)
      ),
      
      # Axis tick labels
      axis.text.x = element_text(
        size = 11,
        colour = "black"
      ),
      
      axis.text.y = element_text(
        size = 11,
        colour = "black"
      ),
      
      # Axis lines
      axis.line = element_line(
        linewidth = 0.6,
        colour = "black"
      ),
      
      axis.ticks = element_line(
        linewidth = 0.5,
        colour = "black"
      ),
      
      axis.ticks.length = unit(
        1.5,
        "mm"
      ),
      
      # Legend settings
      legend.position = "top",
      
      legend.justification = "center",
      
      legend.title = element_blank(),
      
      legend.text = element_text(
        size = 10,
        colour = "black"
      ),
      
      legend.key.width = unit(
        0.65,
        "cm"
      ),
      
      legend.key.height = unit(
        0.35,
        "cm"
      ),
      
      legend.spacing.x = unit(
        0.15,
        "cm"
      ),
      
      legend.margin = margin(
        0, 0, 0, 0
      ),
      
      legend.box.margin = margin(
        0, 0, 2, 0
      ),
      
      # Remove background grid lines
      panel.grid = element_blank(),
      
      panel.background = element_rect(
        fill = "white",
        colour = NA
      ),
      
      plot.background = element_rect(
        fill = "white",
        colour = NA
      ),
      
      plot.margin = margin(
        5, 10, 2, 10
      )
    )
  
  # ==========================================================
  # 6.7 Number-at-risk table styling
  # ==========================================================
  
  g$table <- g$table +
    
    labs(
      title = "Number at risk",
      x = "Years",
      y = NULL
    ) +
    
    theme_classic(
      base_size = 11
    ) +
    
    theme(
      
      # Left-align the number-at-risk title
      plot.title = element_text(
        size = 13,
        face = "plain",
        hjust = 0,
        colour = "black",
        margin = margin(b = 5)
      ),
      
      # X-axis title
      axis.title.x = element_text(
        size = 12,
        face = "plain",
        colour = "black",
        margin = margin(t = 2)
      ),
      
      axis.title.y = element_blank(),
      
      # X-axis tick labels
      axis.text.x = element_text(
        size = 10,
        colour = "black"
      ),
      
      # Preserve the original colors of risk group labels
      axis.text.y = ggtext::element_markdown(
        size = 10,
        face = "plain"
      ),
      
      # X and Y axes
      axis.line.x = element_line(
        colour = "black",
        linewidth = 0.6
      ),
      
      axis.line.y = element_line(
        colour = "black",
        linewidth = 0.6
      ),
      
      axis.ticks.x = element_line(
        colour = "black",
        linewidth = 0.4
      ),
      
      axis.ticks.y = element_blank(),
      
      axis.ticks.length = unit(
        1.5,
        "mm"
      ),
      
      legend.position = "none",
      
      panel.grid = element_blank(),
      
      plot.margin = margin(
        0, 10, 5, 10
      )
    )
  
  # ==========================================================
  # 6.8 Display KM curves
  # ==========================================================
  
  print(g)
  
  # ==========================================================
  # 6.9 Save vector PDF plots
  # ==========================================================
  
  pdf(
    file.path(
      outdir,
      paste0(file_prefix, ".pdf")
    ),
    width = 5.5,
    height = 5.5,
    useDingbats = FALSE
  )
  
  print(g)
  
  dev.off()
  
  # ==========================================================
  # 6.10 Save 600 dpi TIFF
  # ==========================================================
  
  ragg::agg_tiff(
    filename = file.path(
      outdir,
      paste0(file_prefix, ".tiff")
    ),
    width = 5.5,
    height = 5.5,
    units = "in",
    res = 600,
    compression = "lzw",
    background = "white"
  )
  
  print(g)
  
  dev.off()
  
  # ==========================================================
  # 6.11 Save 600 dpi PNG
  # ==========================================================
  
  ragg::agg_png(
    filename = file.path(
      outdir,
      paste0(file_prefix, ".png")
    ),
    width = 5.5,
    height = 5.5,
    units = "in",
    res = 600,
    background = "white"
  )
  
  print(g)
  
  dev.off()
  
  # ==========================================================
  # 6.12 Output analysis results
  # ==========================================================
  
  cat(
    cohort_title,
    ": Log-rank p =",
    signif(p, 5),
    "\n"
  )
  
  return(
    list(
      plot = g,
      fit = fit,
      logrank_p = p,
      group_counts = table(dat$PlotGroup),
      median_survival = surv_median(fit)
    )
  )
}

# ============================================================
# 7. Generate training and validation KM plots
# ============================================================

# Use a consistent X-axis range
common_x_limit <- 10

common_x_break <- 2

# ============================================================
# 7.1 TCGA training cohort
# ============================================================

p_km_train <- plot_km(
  
  dat = train_data,
  
  group_col = "RiskGroup",
  
  cohort_title = "TCGA training cohort",
  
  file_prefix = "TCGA_Training_11Gene_KM_Final",
  
  x_limit = common_x_limit,
  
  x_break = common_x_break
)

# ============================================================
# 7.2 TCGA validation cohort
# Use the training cohort cutoff
# ============================================================

p_km_test <- plot_km(
  
  dat = test_data,
  
  group_col = "RiskGroup_trainCutoff",
  
  cohort_title = "TCGA validation cohort",
  
  file_prefix = "TCGA_Validation_11Gene_KM_TrainCutoff_Final",
  
  x_limit = common_x_limit,
  
  x_break = common_x_break
)


# Training cohort
cat("\nTCGA training cohort:\n")

print(
  p_km_train$median_survival
)

# Validation cohort: training cutoff
cat("\nTCGA validation cohort (training cutoff):\n")

print(
  p_km_test$median_survival
)

# Summarize median survival times
median_survival_summary <- bind_rows(
  
  p_km_train$median_survival %>%
    mutate(Cohort = "Training cohort"),
  
  p_km_test$median_survival %>%
    mutate(Cohort = "Validation cohort (training cutoff)")
  
)

write.csv(
  
  median_survival_summary,
  
  file.path(
    outdir,
    "TCGA_11Gene_Median_Survival_Summary.csv"
  ),
  
  row.names = FALSE
)

# ============================================================
# 9. Additional analyses and save
# ============================================================

cox_test_continuous <- coxph(
  Surv(OS.years, OS) ~ RiskScore,
  data = test_data
)

print(summary(cox_test_continuous))

ph_test <- cox.zph(multi_cox)

print(ph_test)

write.csv(
  as.data.frame(ph_test$table),
  file.path(
    outdir,
    "Train_Cox_PH_Assumption.csv"
  )
)

train_data$Sample_ID <- rownames(train_data)

test_data$Sample_ID <- rownames(test_data)

write.csv(
  train_data,
  file.path(
    outdir,
    "Train_11Gene_RiskScore.csv"
  ),
  row.names = FALSE
)

write.csv(
  test_data,
  file.path(
    outdir,
    "Test_11Gene_RiskScore.csv"
  ),
  row.names = FALSE
)

cat(
  "\nFinished. Outputs in: ",
  normalizePath(outdir),
  "\n",
  sep = ""
)


### C-index and time-dependent AUC of the 11-gene model and original 12-gene model


# ============================================================
# Performance evaluation of the revised 11-gene and original
# 12-gene RMScore models. Run after Cox fitting and scoring.
# Required objects: train_data, test_data, multi_cox, coef11,
# genes11. Required files: train.txt, test.txt, original coefficients.
# ============================================================

library(survival)
library(timeROC)
stopifnot(requireNamespace('ragg', quietly = TRUE))

required_objects <- c('train_data', 'test_data', 'multi_cox', 'coef11', 'genes11')
stopifnot(all(vapply(required_objects, exists, logical(1), inherits = TRUE)))

# 1. Verify cohorts and fixed 11-gene scores
train_ids <- substr(rownames(train_data), 1, 12)
test_ids <- substr(rownames(test_data), 1, 12)
stopifnot(nrow(train_data) == 257, nrow(test_data) == 257,
          all(grepl('^TCGA-', c(train_ids, test_ids))),
          !anyDuplicated(train_ids), !anyDuplicated(test_ids),
          length(intersect(train_ids, test_ids)) == 0,
          length(genes11) == 11, !anyDuplicated(genes11),
          setequal(names(coef11), genes11), all(is.finite(coef11)))
if (exists('lasso_result')) {
  stopifnot(nrow(lasso_result) == 12,
            setequal(lasso_result$Gene, c(genes11, 'KLRC4-KLRK1')))
}
stopifnot(isTRUE(all.equal(coef11[genes11], coef(multi_cox)[genes11])))
make_eval <- function(dat, scores) {
  stopifnot(length(scores) == nrow(dat))
  result <- data.frame(OS.years = dat$OS.years, OS = dat$OS,
                       RiskScore = as.numeric(scores), row.names = rownames(dat))
  stopifnot(all(complete.cases(result)), all(is.finite(result$RiskScore)),
            all(is.finite(result$OS.years)), all(result$OS.years > 0),
            all(result$OS %in% c(0, 1)))
  result
}
score11 <- function(dat) {
  scores <- as.numeric(as.matrix(dat[, genes11, drop = FALSE]) %*% coef11[genes11])
  stopifnot(isTRUE(all.equal(scores, as.numeric(dat$RiskScore), tolerance = 1e-8)))
  scores
}
train_eval <- make_eval(train_data, score11(train_data))
test_eval <- make_eval(test_data, score11(test_data))
stopifnot(sum(train_eval$OS == 1) == 105, sum(test_eval$OS == 1) == 111)
all_eval <- rbind(train_eval, test_eval)

# 2. Shared performance functions
calculate_cindex <- function(dat, cohort) {
  fit <- survival::concordance(Surv(OS.years, OS) ~ RiskScore,
                               data = dat, reverse = TRUE)
  cindex <- as.numeric(fit$concordance)
  se <- sqrt(as.numeric(fit$var))
  data.frame(Cohort = cohort, N = nrow(dat), Events = sum(dat$OS == 1),
             C_index = cindex, SE = se,
             Lower_95CI = max(0, cindex - 1.96 * se),
             Upper_95CI = min(1, cindex + 1.96 * se))
}
calculate_auc <- function(dat, cohort) {
  roc <- timeROC::timeROC(T = dat$OS.years, delta = dat$OS,
                          marker = dat$RiskScore, cause = 1,
                          weighting = 'marginal', times = c(1, 3, 5), iid = TRUE)
  idx <- match(c(1, 3, 5), roc$times)
  stopifnot(!anyNA(idx), all(is.finite(roc$AUC[idx])))
  list(ROC = roc, Result = data.frame(Cohort = cohort, N = nrow(dat),
                                      Events = sum(dat$OS == 1), Time_years = roc$times[idx],
                                      AUC = as.numeric(roc$AUC[idx])))
}

# 3. Revised 11-gene model
cindex_train <- calculate_cindex(train_eval, 'Training cohort')
cindex_test <- calculate_cindex(test_eval, 'Validation cohort')
cindex_all <- calculate_cindex(all_eval, 'Entire TCGA-HNSCC cohort')
cindex_result <- rbind(cindex_train, cindex_test)
cindex_comparison <- rbind(cindex_result, cindex_all)
stopifnot(isTRUE(all.equal(as.numeric(summary(multi_cox)$concordance[1]),
                           cindex_train$C_index, tolerance = 1e-8)))
roc_train_correct <- calculate_auc(train_eval, 'Training cohort')
roc_test_correct <- calculate_auc(test_eval, 'Validation cohort')
roc_all_correct <- calculate_auc(all_eval, 'Entire TCGA-HNSCC cohort')
auc_result <- rbind(roc_train_correct$Result, roc_test_correct$Result)
auc11_all <- rbind(auc_result, roc_all_correct$Result)

# 4. Original 12-gene model: use fixed historical coefficients
coef12_table <- read.csv('p0.01_median_12gene.csv', check.names = FALSE,
                         stringsAsFactors = FALSE)
stopifnot(all(c('gene', 'coef') %in% names(coef12_table)))
genes12 <- coef12_table$gene
coef12 <- setNames(coef12_table$coef, genes12)
stopifnot(length(genes12) == 12, !anyDuplicated(genes12),
          setequal(genes12, c(genes11, 'KLRC4-KLRK1')),
          is.numeric(coef12), all(is.finite(coef12)))

# Input files must contain unlogged linear TPM.
# The historical 12-gene coefficients must have been fitted on log2(TPM+1).
read_raw <- function(path) {
  read.table(path, sep = '\t', header = TRUE, row.names = 1,
             check.names = FALSE, stringsAsFactors = FALSE)
}
train12_raw <- read_raw('train.txt')
test12_raw <- read_raw('test.txt')
prepare12 <- function(raw, dat) {
  stopifnot(!anyDuplicated(rownames(raw)), !anyDuplicated(colnames(raw)),
            all(rownames(dat) %in% rownames(raw)),
            all(genes12 %in% colnames(raw)))
  raw <- raw[rownames(dat), , drop = FALSE]
  stopifnot(identical(rownames(raw), rownames(dat)))
  expr <- as.matrix(raw[, genes12, drop = FALSE])
  stopifnot(is.numeric(expr), all(is.finite(expr)), all(expr >= 0))
  expr <- log2(expr + 1)
  stopifnot(identical(colnames(expr), names(coef12)),
            isTRUE(all.equal(expr[, genes11, drop = FALSE],
                             as.matrix(dat[, genes11, drop = FALSE]),
                             tolerance = 1e-8, check.attributes = FALSE)))
  expr
}
expr12_train <- prepare12(train12_raw, train_data)
expr12_test <- prepare12(test12_raw, test_data)
RMScore12_train <- as.numeric(expr12_train %*% coef12)
RMScore12_test <- as.numeric(expr12_test %*% coef12)
train12_eval <- make_eval(train_data, RMScore12_train)
test12_eval <- make_eval(test_data, RMScore12_test)
all12_eval <- rbind(train12_eval, test12_eval)
stopifnot(identical(train_eval[, 1:2], train12_eval[, 1:2]),
          identical(test_eval[, 1:2], test12_eval[, 1:2]))
cindex12_train <- calculate_cindex(train12_eval, 'Training cohort')
cindex12_test <- calculate_cindex(test12_eval, 'Validation cohort')
cindex12_all <- calculate_cindex(all12_eval, 'Entire TCGA-HNSCC cohort')
cindex12_result <- rbind(cindex12_train, cindex12_test, cindex12_all)
roc12_train <- calculate_auc(train12_eval, 'Training cohort')
roc12_test <- calculate_auc(test12_eval, 'Validation cohort')
roc12_all <- calculate_auc(all12_eval, 'Entire TCGA-HNSCC cohort')
auc12_result <- rbind(roc12_train$Result, roc12_test$Result, roc12_all$Result)

# 5. Descriptive comparisons (not statistical equivalence tests)
add_model <- function(dat, model) data.frame(Model = model, dat)
cindex11_result <- add_model(cindex_comparison, '11-gene model')
cindex12_result <- add_model(cindex12_result, '12-gene model')
auc11_result <- add_model(auc11_all, '11-gene model')
auc12_result <- add_model(auc12_result, '12-gene model')
cindex_model_comparison <- rbind(cindex11_result, cindex12_result)
auc_model_comparison <- rbind(auc11_result, auc12_result)
cindex_difference <- merge(cindex11_result[, c('Cohort', 'C_index')],
                           cindex12_result[, c('Cohort', 'C_index')],
                           by = 'Cohort', suffixes = c('_11gene', '_12gene'))
cindex_difference$Difference_11_minus_12 <- with(cindex_difference, C_index_11gene - C_index_12gene)
auc_difference <- merge(auc11_result[, c('Cohort', 'Time_years', 'AUC')],
                        auc12_result[, c('Cohort', 'Time_years', 'AUC')],
                        by = c('Cohort', 'Time_years'), suffixes = c('_11gene', '_12gene'))
auc_difference$Difference_11_minus_12 <- with(auc_difference, AUC_11gene - AUC_12gene)
print(cindex_model_comparison, digits = 8)
print(auc_model_comparison, digits = 8)
print(cindex_difference, digits = 8)
print(auc_difference, digits = 8)

# 6. Save tables and reproducible evaluation objects
outdir_compare <- '11Gene_vs_12Gene_Performance_Final'
dir.create(outdir_compare, recursive = TRUE, showWarnings = FALSE)
results_to_save <- list('11Gene_Cindex' = cindex11_result,
                        '11Gene_AUC' = auc11_result, '12Gene_Cindex' = cindex12_result,
                        '12Gene_AUC' = auc12_result, '11Gene_vs_12Gene_Cindex' = cindex_model_comparison,
                        '11Gene_vs_12Gene_AUC' = auc_model_comparison,
                        'Cindex_Difference' = cindex_difference, 'AUC_Difference' = auc_difference)
for (nm in names(results_to_save)) {
  write.csv(results_to_save[[nm]], file.path(outdir_compare, paste0(nm, '.csv')), row.names = FALSE)
}
write.csv(data.frame(Sample_ID = rownames(all_eval), OS.years = all_eval$OS.years,
                     OS = all_eval$OS, Cohort = rep(c('Training', 'Validation'), c(nrow(train_eval), nrow(test_eval))),
                     RMScore11 = all_eval$RiskScore, RMScore12 = all12_eval$RiskScore),
          file.path(outdir_compare, 'Matched_Patient_RMScores.csv'), row.names = FALSE)
saveRDS(list(coef11 = coef11, coef12 = coef12, train_eval = train_eval,
             test_eval = test_eval, all_eval = all_eval, train12_eval = train12_eval,
             test12_eval = test12_eval, all12_eval = all12_eval,
             roc11_train = roc_train_correct, roc11_test = roc_test_correct,
             roc11_all = roc_all_correct, roc12_train = roc12_train,
             roc12_test = roc12_test, roc12_all = roc12_all, results = results_to_save),
        file.path(outdir_compare, '11Gene_vs_12Gene_All_Results.rds'))
writeLines(capture.output(sessionInfo()), file.path(outdir_compare, 'SessionInfo.txt'))

# 7. Unified ROC plotting function
plot_timeROC <- function(roc, cohort_title) {
  time_points <- c(1, 3, 5)
  roc_colors <- c('#4F79A7', '#CD3E38', '#59A087')
  idx <- match(time_points, roc$times)
  stopifnot(!anyNA(idx), all(is.finite(roc$AUC[idx])))
  par(mar = c(4.2, 4.2, 1.2, 1.2), mgp = c(2.4, 0.7, 0),
      las = 1, family = 'sans', font = 2, font.lab = 2,
      cex.axis = 0.9, cex.lab = 1.1, lwd = 1.2, xaxs = 'i', yaxs = 'i', pty = 's')
  plot(NA, NA, xlim = c(0, 1), ylim = c(0, 1), xlab = '1 - Specificity',
       ylab = 'Sensitivity', axes = FALSE, asp = 1)
  ticks <- seq(0, 1, 0.2)
  axis(1, at = ticks, labels = sprintf('%.1f', ticks))
  axis(2, at = ticks, labels = sprintf('%.1f', ticks))
  box(bty = 'l')
  abline(a = 0, b = 1, col = 'grey65', lty = 2, lwd = 1.2)
  for (i in seq_along(idx)) {
    lines(roc$FP[, idx[i]], roc$TP[, idx[i]], col = roc_colors[i], lwd = 2)
  }
  text(0.03, 0.98, labels = cohort_title, adj = c(0, 1), font = 2, cex = 1.05)
  legend('bottomright', legend = sprintf('%d-year AUC = %.3f', time_points, roc$AUC[idx]),
         col = roc_colors, lwd = 2, lty = 1, bty = 'n', cex = 0.85,
         text.font = 2, seg.len = 1.2, x.intersp = 0.5, y.intersp = 0.85, inset = 0.02)
}

# 8. Save PDF and 600 dpi TIFF plots for each model and cohort
save_roc <- function(roc, title, prefix) {
  pdf(file.path(outdir_compare, paste0(prefix, '.pdf')), width = 4, height = 4)
  tryCatch(plot_timeROC(roc, title), finally = dev.off())
  ragg::agg_tiff(file.path(outdir_compare, paste0(prefix, '.tiff')),
                 width = 4, height = 4, units = 'in', res = 600,
                 compression = 'lzw', background = 'white')
  tryCatch(plot_timeROC(roc, title), finally = dev.off())
}
save_roc(roc_train_correct$ROC, 'Training cohort', '11Gene_Training_TimeROC')
save_roc(roc_test_correct$ROC, 'Validation cohort', '11Gene_Validation_TimeROC')
save_roc(roc_all_correct$ROC, 'Entire cohort', '11Gene_Entire_TimeROC')
save_roc(roc12_train$ROC, 'Training cohort', '12Gene_Training_TimeROC')
save_roc(roc12_test$ROC, 'Validation cohort', '12Gene_Validation_TimeROC')
save_roc(roc12_all$ROC, 'Entire cohort', '12Gene_Entire_TimeROC')
save_combined <- function(train_roc, test_roc, prefix) {
  pdf(file.path(outdir_compare, paste0(prefix, '.pdf')), width = 8, height = 4)
  tryCatch({
    par(mfrow = c(1, 2))
    plot_timeROC(train_roc, 'Training cohort')
    plot_timeROC(test_roc, 'Validation cohort')
  }, finally = dev.off())
}
save_combined(roc_train_correct$ROC, roc_test_correct$ROC, '11Gene_Training_Validation_TimeROC')
save_combined(roc12_train$ROC, roc12_test$ROC, '12Gene_Training_Validation_TimeROC')
cat('\nPerformance evaluation completed. Outputs: ', normalizePath(outdir_compare), '\n', sep = '')
print(list.files(outdir_compare))













