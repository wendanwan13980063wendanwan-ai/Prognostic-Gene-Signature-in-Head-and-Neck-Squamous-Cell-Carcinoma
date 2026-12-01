
####Three-category HPV classification → Univariate Cox analysis of 10 factors → Select factors with P < 0.05 → Multivariable Cox analysis (Model 1)
# ============================================================
# TCGA-HNSCC: 11-Gene RMScore and Three-Category HPV Analysis
#
# 1. Classify HPV p16 status into Negative, Positive, and Unknown.
# Patients were classified into three categories according to HPV p16 status: negative, positive, and unknown. Patients with unavailable or unevaluated HPV p16 information were assigned to the unknown category.
# 2. Perform univariate Cox regression for 10 clinical and
#    pathological factors.
# 3. Select significant variables using predefined P-value criteria.
# 4. Construct three multivariable Cox regression models.
# 5. Evaluate the independent prognostic contribution of RMScore.
# 6. Assess the proportional hazards assumption and model performance.
# 7. Generate Supplementary Table S1.
# ============================================================

##STEP 1: Read the original Cox analysis data

library(survival)
library(dplyr)

setwd(
  "/Users/wendw/Desktop/HNSCC/HNSC_2/COX/riskscore_cox/"
)

# Original analysis data
input_file <- file.path(
  "TCGA_HNSCC_514_11gene_Cox",
  "TCGA_HNSCC_11gene_Cox_Final.rds"
)

stopifnot(file.exists(input_file))

cox_analysis <- readRDS(input_file)

# Create a new output directory without overwriting previous results
outdir <- "TCGA_HNSCC_514_11gene_Cox_HPV_3Groups"

dir.create(
  outdir,
  showWarnings = FALSE,
  recursive = TRUE
)

# Check the original data
cat("orinial samples：", nrow(cox_analysis), "\n")

cat("Death：",
    sum(cox_analysis$OS == 1), "\n")

cat("\nHPV p16：\n")

print(
  table(
    cox_analysis$hpv_status_p16,
    useNA = "always"
  )
)


print(table(cox_analysis$RiskGroup))


# Retain original HPV information
cox_analysis$HPV_original <- 
  cox_analysis$hpv_status_p16

# Three-category HPV classification
cox_analysis <- cox_analysis %>%
  mutate(
    
    HPV_raw = toupper(
      trimws(
        as.character(hpv_status_p16)
      )
    ),
    
    HPV = case_when(
      
      HPV_raw == "NEGATIVE" ~ "Negative",
      
      HPV_raw == "POSITIVE" ~ "Positive",
      
      TRUE ~ "Unknown"
    ),
    
    # Use Negative as the reference group
    HPV = factor(
      HPV,
      levels = c(
        "Negative",
        "Positive",
        "Unknown"
      )
    )
  )

# Check HPV groups
cat("\nHPV three category：\n")

print(
  table(
    cox_analysis$HPV,
    useNA = "always"
  )
)

# Inspect the proportions of each group
print(
  round(
    prop.table(
      table(cox_analysis$HPV)
    ) * 100,
    2
  )
)

# Check correspondence between original codes and new groups
print(
  table(
    cox_analysis$HPV_original,
    cox_analysis$HPV,
    useNA = "always"
  )
)

# Ensure HPV contains no remaining NA values
stopifnot(!anyNA(cox_analysis$HPV))

# Inspect the cross-tabulation of HPV and RMScore
table(
  cox_analysis$HPV,
  cox_analysis$RiskGroup
)

# Inspect death events in each HPV group
table(
  cox_analysis$HPV,
  cox_analysis$OS
)

cox_analysis <- cox_analysis %>%
  mutate(
    
    RiskGroup = factor(
      RiskGroup,
      levels = c("Low", "High")
    ),
    
    AgeGroup = factor(
      AgeGroup,
      levels = c("<=60", ">60")
    ),
    
    Gender = factor(
      Gender,
      levels = c("Male", "Female")
    ),
    
    HPV = factor(
      HPV,
      levels = c("Negative", "Positive", "Unknown")
    ),
    
    StageGroup = factor(
      StageGroup,
      levels = c("I-II", "III-IV")
    ),
    
    SiteGroup = factor(
      SiteGroup,
      levels = c("Other sites", "Oral Tongue")
    ),
    
    LVI = factor(
      LVI,
      levels = c("NO", "YES")
    ),
    
    PNI = factor(
      PNI,
      levels = c("NO", "YES")
    ),
    
    Alcohol = factor(
      Alcohol,
      levels = c("NO", "YES")
    ),
    
    Radiation = factor(
      Radiation,
      levels = c("NO", "YES")
    )
  )

# Define 10 variables
cox_vars <- c(
  "RiskGroup",
  "AgeGroup",
  "Gender",
  "HPV",
  "StageGroup",
  "SiteGroup",
  "LVI",
  "PNI",
  "Alcohol",
  "Radiation"
)

# Check required columns
stopifnot(
  all(
    c("OS", "OS.time", cox_vars) %in%
      colnames(cox_analysis)
  )
)

# Ensure survival information is valid
cox_analysis <- cox_analysis %>%
  filter(
    OS %in% c(0, 1),
    is.finite(OS.time),
    OS.time > 0
  )

# Check the distribution of each variable
for (v in cox_vars) {
  

  
  print(
    table(
      cox_analysis[[v]],
      useNA = "always"
    )
  )
}

sample_summary <- bind_rows(
  
  lapply(cox_vars, function(v) {
    
    data.frame(
      
      Variable = v,
      
      Total_N = nrow(cox_analysis),
      
      Available_N = sum(
        !is.na(cox_analysis[[v]])
      ),
      
      Missing_N = sum(
        is.na(cox_analysis[[v]])
      ),
      
      Missing_Percent = round(
        mean(is.na(cox_analysis[[v]])) * 100,
        2
      )
    )
  })
)

print(
  sample_summary,
  row.names = FALSE
)

write.csv(
  sample_summary,
  file.path(
    outdir,
    "01_Cox_Variable_Sample_Summary.csv"
  ),
  row.names = FALSE
)

extract_cox_results <- function(fit, variable = NULL) {
  
  s <- summary(fit)
  
  result <- data.frame(
    
    Comparison = rownames(s$coefficients),
    
    N = fit$n,
    
    Events = fit$nevent,
    
    HR = s$conf.int[, "exp(coef)"],
    
    Lower95CI = s$conf.int[, "lower .95"],
    
    Upper95CI = s$conf.int[, "upper .95"],
    
    P_value = s$coefficients[, "Pr(>|z|)"],
    
    row.names = NULL
  )
  
  if (!is.null(variable)) {
    
    result$Variable <- variable
    
    result <- result %>%
      relocate(Variable)
  }
  
  result <- result %>%
    mutate(
      
      HR_95CI = sprintf(
        "%.3f (%.3f–%.3f)",
        HR,
        Lower95CI,
        Upper95CI
      ),
      
      P_display = ifelse(
        P_value < 0.001,
        "<0.001",
        sprintf("%.3f", P_value)
      )
    )
  
  return(result)
}

run_univariate <- function(var) {
  
  dat <- cox_analysis %>%
    select(
      OS.time,
      OS,
      all_of(var)
    ) %>%
    filter(
      complete.cases(.)
    ) %>%
    droplevels()
  
  # Check valid groups and death events
  if (
    nlevels(dat[[var]]) < 2 ||
    sum(dat$OS == 1) == 0
  ) {
    
    warning(
      var,
      "：not enough"
    )
    
    return(NULL)
  }
  
  # Cox regression
  fit <- coxph(
    
    reformulate(
      var,
      response = "Surv(OS.time, OS)"
    ),
    
    data = dat,
    
    x = TRUE
  )
  
  # Extract HR, 95% CI, and P values
  result <- extract_cox_results(
    fit,
    variable = var
  )
  
  # Overall likelihood ratio test P value
  result$Overall_P <- unname(
    summary(fit)$logtest["pvalue"]
  )
  
  return(result)
}

# Analyze all 10 factors
uni_results <- bind_rows(
  
  lapply(
    cox_vars,
    run_univariate
  )
)

# Inspect results
print(
  uni_results,
  row.names = FALSE
)

# Inspect HPV results separately
print(
  uni_results %>%
    filter(Variable == "HPV"),
  row.names = FALSE
)

# Save univariate analysis results
write.csv(
  
  uni_results,
  
  file.path(
    outdir,
    "02_TCGA_HNSCC_10Variables_Univariate_Cox_HPV3.csv"
  ),
  
  row.names = FALSE
)


library(survival)
library(dplyr)

# ==================================================
# STEP 1: Set a new output directory
# ==================================================

outdir_multi <- "TCGA_HNSCC_11Gene_Cox_HPV3_Selected_Models"

dir.create(
  outdir_multi,
  showWarnings = FALSE,
  recursive = TRUE
)

# Check required objects
stopifnot(
  exists("cox_analysis"),
  exists("uni_results")
)

# Check patient count
cat("original：", nrow(cox_analysis), "\n")

# Three-category HPV classification
cox_analysis$HPV <- factor(
  cox_analysis$HPV,
  levels = c("Negative", "Positive", "Unknown")
)

# Check HPV groups
print(table(cox_analysis$HPV, useNA = "always"))

# Check death events in each HPV group
print(table(cox_analysis$HPV, cox_analysis$OS))

# Check RMScore groups
print(table(cox_analysis$RiskGroup))

# Check survival information
stopifnot(
  all(cox_analysis$OS %in% c(0, 1)),
  all(is.finite(cox_analysis$OS.time)),
  all(cox_analysis$OS.time > 0)
)

##Model 1: Select factors with P < 0.05 in univariate analysis N = 309 Events 120
# ==================================================
# STEP 2: Select significant univariate variables
# ==================================================

# Select using overall likelihood ratio test P values
uni_significant <- uni_results %>%
  select(
    Variable,
    Overall_P
  ) %>%
  distinct() %>%
  filter(
    !is.na(Overall_P),
    Overall_P < 0.05
  ) %>%
  arrange(Overall_P)

cat("\n uni-cox：\n")

print(
  uni_significant,
  row.names = FALSE
)

# Variables included in Model 1
selected_vars1 <- uni_significant$Variable

cat("\nModel 1：\n")
print(selected_vars1)

cat(
  "Model 1：",
  length(selected_vars1),
  "\n"
)

# For comparison: select using Wald P values
uni_significant_wald <- uni_results %>%
  filter(
    !is.na(P_value),
    P_value < 0.05
  )

print(
  uni_significant_wald,
  row.names = FALSE
)

# Save selection results
write.csv(
  uni_significant,
  file.path(
    outdir_multi,
    "01_Univariate_Significant_Variables.csv"
  ),
  row.names = FALSE
)

###To use the overall P value for HPV, replace selected_vars1 with the following code.
selected_vars1 <- uni_results %>%
  filter(
    (Variable != "HPV" & P_value < 0.05) |
      (Variable == "HPV" & Overall_P < 0.05)
  ) %>%
  pull(Variable) %>%
  unique()

print(selected_vars1)

# ==================================================
# STEP 3: Define variables for the three models
# ==================================================

# Model 1
# Factors with P < 0.05 in univariate analysis
model1_vars <- selected_vars1

# Model 2
# RMScore + HPV
model2_vars <- c(
  "RiskGroup",
  "HPV"
)

# Model 3
# RMScore + HPV + Site + Stage
model3_vars <- c(
  "RiskGroup",
  "HPV",
  "SiteGroup",
  "StageGroup"
)

# Summarize
model_list <- list(
  Model1 = model1_vars,
  Model2 = model2_vars,
  Model3 = model3_vars
)

print(model_list)

# ==================================================
# STEP 4: Unified multivariable Cox analysis function
# ==================================================

run_multivariate <- function(vars, model_name) {
  
  cat("\n========================================\n")
  cat(model_name, "\n")
  cat("========================================\n")
  
  if (length(vars) == 0) {
    stop("no factors involved")
  }
  
  # ------------------------------------------------
  # 1. Extract complete cases for the current model
  # ------------------------------------------------
  
  dat <- cox_analysis %>%
    select(
      PatientID,
      SampleID,
      OS.time,
      OS,
      all_of(vars)
    ) %>%
    filter(
      complete.cases(.),
      is.finite(OS.time),
      OS.time > 0,
      OS %in% c(0, 1)
    ) %>%
    droplevels()
  
  # ------------------------------------------------
  # 2. Check sample size
  # ------------------------------------------------
  
  
  # ------------------------------------------------
  # 3. Check groups and death events for each variable
  # ------------------------------------------------
  
  for (v in vars) {
    
    cat("\n变量：", v, "\n")
    
    event_table <- table(
      dat[[v]],
      factor(dat$OS, levels = c(0, 1))
    )
    
    print(event_table)
    
    # Check for groups with zero death events
    if (any(event_table[, "1"] == 0)) {
      
      warning(
        model_name, "：", v,
        " Cox not stable"
      )
    }
  }
  
  # ------------------------------------------------
  # 4. Check variable levels
  # ------------------------------------------------
  
  expected_levels <- sapply(
    cox_analysis[vars],
    nlevels
  )
  
  actual_levels <- sapply(
    dat[vars],
    nlevels
  )
  
  if (any(actual_levels != expected_levels)) {
    
    stop(
      "missing：",
      paste(
        names(actual_levels)[
          actual_levels != expected_levels
        ],
        collapse = ", "
      )
    )
  }
  
  stopifnot(sum(dat$OS == 1) > 0)
  
  # ------------------------------------------------
  # 5. Calculate EPV
  # ------------------------------------------------
  
  n_parameters <- sum(actual_levels - 1)
  
  EPV <- sum(dat$OS == 1) / n_parameters
  
  
  cat("EPV：", round(EPV, 3), "\n")
  
  if (EPV < 10) {
    warning(
      model_name,
      "：EPV<10"
    )
  }
  
  # ------------------------------------------------
  # 6. Construct the Cox formula
  # ------------------------------------------------
  
  cox_formula <- reformulate(
    vars,
    response = "Surv(OS.time, OS)"
  )
  
  print(cox_formula)
  
  # ------------------------------------------------
  # 7. Multivariable Cox regression
  # ------------------------------------------------
  
  fit <- coxph(
    formula = cox_formula,
    data = dat,
    x = TRUE,
    y = TRUE,
    model = TRUE,
    singular.ok = FALSE
  )
  
  s <- summary(fit)
  
  print(s)
  
  # ------------------------------------------------
  # 8. Extract HR, 95% CI, and P values
  # ------------------------------------------------
  
  result <- data.frame(
    
    Model = model_name,
    
    Variable = rownames(s$coefficients),
    
    N = fit$n,
    
    Events = fit$nevent,
    
    HR = s$conf.int[, "exp(coef)"],
    
    Lower95CI = s$conf.int[, "lower .95"],
    
    Upper95CI = s$conf.int[, "upper .95"],
    
    P_value = s$coefficients[, "Pr(>|z|)"],
    
    row.names = NULL
    
  ) %>%
    
    mutate(
      
      HR_95CI = sprintf(
        "%.3f (%.3f–%.3f)",
        HR,
        Lower95CI,
        Upper95CI
      ),
      
      P_display = ifelse(
        P_value < 0.001,
        "<0.001",
        sprintf("%.3f", P_value)
      )
    )
  
  # ------------------------------------------------
  # 9. Overall P value for each variable
  # ------------------------------------------------
  
  overall <- drop1(
    fit,
    test = "Chisq"
  )
  
  overall_result <- data.frame(
    Variable = rownames(overall),
    overall,
    row.names = NULL,
    check.names = FALSE
  )
  
  # ------------------------------------------------
  # 10. Test the proportional hazards assumption
  # ------------------------------------------------
  
  ph_test <- tryCatch(
    cox.zph(fit, terms = TRUE),
    error = function(e) {
      warning(conditionMessage(e))
      NULL
    }
  )
  
  ph_result <- NULL
  
  if (!is.null(ph_test)) {
    
    print(ph_test)
    
    ph_result <- data.frame(
      
      Model = model_name,
      
      Variable = rownames(ph_test$table),
      
      Chi_square = ph_test$table[, "chisq"],
      
      DF = ph_test$table[, "df"],
      
      P_value = ph_test$table[, "p"],
      
      row.names = NULL
    )
  }
  
  # ------------------------------------------------
  # 11. Model summary information
  # ------------------------------------------------
  
  model_summary <- data.frame(
    
    Model = model_name,
    
    Variables = paste(vars, collapse = " + "),
    
    N = fit$n,
    
    Events = fit$nevent,
    
    Censored = fit$n - fit$nevent,
    
    Parameters = n_parameters,
    
    EPV = EPV,
    
    C_index = unname(s$concordance[1]),
    
    C_index_SE = unname(s$concordance[2]),
    
    Model_LRT_P = unname(s$logtest["pvalue"])
  )
  
  # ------------------------------------------------
  # 12. Save results
  # ------------------------------------------------
  
  write.csv(
    result,
    file.path(
      outdir_multi,
      paste0(model_name, "_Cox_Results.csv")
    ),
    row.names = FALSE
  )
  
  write.csv(
    dat,
    file.path(
      outdir_multi,
      paste0(model_name, "_Analysis_Data.csv")
    ),
    row.names = FALSE
  )
  
  write.csv(
    overall_result,
    file.path(
      outdir_multi,
      paste0(model_name, "_Overall_Pvalues.csv")
    ),
    row.names = FALSE
  )
  
  if (!is.null(ph_result)) {
    
    write.csv(
      ph_result,
      file.path(
        outdir_multi,
        paste0(model_name, "_PH_Test.csv")
      ),
      row.names = FALSE
    )
  }
  
  # Return all analysis results
  return(
    list(
      data = dat,
      fit = fit,
      result = result,
      overall = overall_result,
      ph_test = ph_test,
      ph_result = ph_result,
      model_summary = model_summary
    )
  )
}

# ==================================================
# Model 1
# ==================================================

multi_model1 <- run_multivariate(
  vars = model1_vars,
  model_name = "Model1_Univariate_Significant"
)

print(
  multi_model1$result,
  row.names = FALSE
)

print(
  multi_model1$model_summary,
  row.names = FALSE
)


###model 2:RMScore + HPV   N = 514 Events = 216
# ==================================================
# Model 2
# ==================================================

multi_model2 <- run_multivariate(
  vars = model2_vars,
  model_name = "Model2_RMScore_HPV"
)

print(
  multi_model2$result,
  row.names = FALSE
)

print(
  multi_model2$model_summary,
  row.names = FALSE
)

# ==================================================
# Model 3
# ==================================================

multi_model3 <- run_multivariate(
  vars = model3_vars,
  model_name = "Model3_RMScore_HPV_Site_Stage"
)

print(
  multi_model3$result,
  row.names = FALSE
)

print(
  multi_model3$model_summary,
  row.names = FALSE
)

# ==================================================
# STEP 5: Summarize the three models
# ==================================================

multi_all_results <- bind_rows(
  
  multi_model1$result,
  
  multi_model2$result,
  
  multi_model3$result
)

print(
  multi_all_results,
  row.names = FALSE
)

# Save all multivariable results
write.csv(
  
  multi_all_results,
  
  file.path(
    outdir_multi,
    "02_Three_Multivariate_Cox_Models_All_Results.csv"
  ),
  
  row.names = FALSE
)

# ==================================================
# Summarize model sample sizes, death events, EPV, and C-index
# ==================================================

model_comparison <- bind_rows(
  
  multi_model1$model_summary,
  
  multi_model2$model_summary,
  
  multi_model3$model_summary
)

print(
  model_comparison,
  row.names = FALSE
)

write.csv(
  
  model_comparison,
  
  file.path(
    outdir_multi,
    "03_Three_Models_Comparison.csv"
  ),
  
  row.names = FALSE
)

# ==================================================
# STEP 6: Compare RMScore HRs and P values across models
# ==================================================

# Univariate RMScore analysis
risk_uni <- uni_results %>%
  
  filter(Variable == "RiskGroup") %>%
  
  transmute(
    
    Model = "Univariate",
    
    N,
    
    Events,
    
    HR,
    
    Lower95CI,
    
    Upper95CI,
    
    P_value,
    
    HR_95CI
  )

# RMScore in the three multivariable models
risk_multi <- multi_all_results %>%
  
  filter(Variable == "RiskGroupHigh") %>%
  
  select(
    Model,
    N,
    Events,
    HR,
    Lower95CI,
    Upper95CI,
    P_value,
    HR_95CI
  )

# Combine
risk_comparison <- bind_rows(
  risk_uni,
  risk_multi
)

print(
  risk_comparison,
  row.names = FALSE
)

# Save
write.csv(
  
  risk_comparison,
  
  file.path(
    outdir_multi,
    "04_RMScore_Univariate_Multivariate_Comparison.csv"
  ),
  
  row.names = FALSE
)

ph_all_results <- bind_rows(
  
  multi_model1$ph_result,
  
  multi_model2$ph_result,
  
  multi_model3$ph_result
)

print(
  ph_all_results,
  row.names = FALSE
)

write.csv(
  
  ph_all_results,
  
  file.path(
    outdir_multi,
    "05_Three_Models_PH_Test.csv"
  ),
  
  row.names = FALSE
)

# ==================================================
# Save univariate Cox analysis results for all 10 factors
# ==================================================

library(dplyr)

# Set the output directory
outdir_uni <- "TCGA_HNSCC_11Gene_Univariate_Cox_HPV3"

dir.create(
  outdir_uni,
  showWarnings = FALSE,
  recursive = TRUE
)

# Organize complete univariate analysis results
uni_results_final <- uni_results %>%
  select(
    Variable,
    Comparison,
    N,
    Events,
    HR,
    Lower95CI,
    Upper95CI,
    HR_95CI,
    P_value,
    Overall_P,
    P_display
  )

# Inspect complete results
print(
  uni_results_final,
  row.names = FALSE
)

# Save CSV
write.csv(
  uni_results_final,
  file.path(
    outdir_uni,
    "01_All_10Variables_Univariate_Cox_HPV3.csv"
  ),
  row.names = FALSE
)

# Save RDS
saveRDS(
  uni_results_final,
  file.path(
    outdir_uni,
    "01_All_10Variables_Univariate_Cox_HPV3.rds"
  )
)
hpv_uni_result <- uni_results_final %>%
  filter(Variable == "HPV")

print(
  hpv_uni_result,
  row.names = FALSE
)

write.csv(
  hpv_uni_result,
  file.path(
    outdir_uni,
    "02_HPV3_Univariate_Cox.csv"
  ),
  row.names = FALSE
)

uni_significant_results <- uni_results_final %>%
  filter(Variable %in% selected_vars1)

print(
  uni_significant_results,
  row.names = FALSE
)

write.csv(
  uni_significant_results,
  file.path(
    outdir_uni,
    "03_Significant_Variables_Univariate_Cox.csv"
  ),
  row.names = FALSE
)

# Save analysis data for 514 patients
write.csv(
  cox_analysis,
  file.path(
    outdir_uni,
    "04_TCGA_HNSCC_514_Cox_Analysis_Data.csv"
  ),
  row.names = FALSE
)

# Save all univariate analysis objects
saveRDS(
  list(
    cox_analysis = cox_analysis,
    cox_vars = cox_vars,
    sample_summary = sample_summary,
    uni_results = uni_results_final,
    hpv_uni_result = hpv_uni_result,
    selected_vars1 = selected_vars1,
    uni_significant_results = uni_significant_results,
    session_info = sessionInfo()
  ),
  file.path(
    outdir_uni,
    "TCGA_HNSCC_Univariate_Cox_HPV3_All_Results.rds"
  )
)

# Inspect the output path

list.files(outdir_uni)




# ============================================================
# TCGA-HNSCC 11-gene RMScore Cox regression analysis
#
# HPV: Negative / Positive / Unknown
#
# Univariate selection criteria:
# Binary variables: Wald P < 0.05
# Three-category HPV: Overall LRT P < 0.05
#
# Model 1: Significant univariate variables
# Model 2：RMScore + HPV
# Model 3：RMScore + HPV + Site + Stage
# ============================================================


# ============================================================
# STEP 1. Load R packages and read original data
# ============================================================

library(survival)
library(dplyr)

setwd(
  "/Users/wendw/Desktop/HNSCC/HNSC_2/COX/riskscore_cox/"
)

input_file <- file.path(
  "TCGA_HNSCC_514_11gene_Cox",
  "TCGA_HNSCC_11gene_Cox_Final.rds"
)

stopifnot(file.exists(input_file))

cox_analysis <- readRDS(input_file)

# Create a new output directory
outdir <- "TCGA_HNSCC_11Gene_HPV3_Cox_Final"

dir.create(
  outdir,
  showWarnings = FALSE,
  recursive = TRUE
)

# Check data
stopifnot(is.data.frame(cox_analysis))


print(
  table(
    cox_analysis$hpv_status_p16,
    useNA = "always"
  )
)

print(table(cox_analysis$RiskGroup))


# ============================================================
# STEP 2. Define 10 clinical factors
# ============================================================

cox_vars <- c(
  "RiskGroup",
  "AgeGroup",
  "Gender",
  "HPV",
  "StageGroup",
  "SiteGroup",
  "LVI",
  "PNI",
  "Alcohol",
  "Radiation"
)

required_cols <- c(
  "PatientID",
  "SampleID",
  "OS",
  "OS.time",
  "hpv_status_p16",
  setdiff(cox_vars, "HPV")
)

stopifnot(
  all(required_cols %in% colnames(cox_analysis))
)

# Check for duplicate patients
stopifnot(
  !anyNA(cox_analysis$PatientID),
  !anyDuplicated(cox_analysis$PatientID)
)


# ============================================================
# STEP 3. Reclassify HPV into three categories
# ============================================================

cox_analysis <- cox_analysis %>%
  mutate(
    
    # Retain original HPV information
    HPV_original = hpv_status_p16,
    
    HPV_raw = toupper(
      trimws(as.character(hpv_status_p16))
    ),
    
    HPV = case_when(
      HPV_raw == "NEGATIVE" ~ "Negative",
      HPV_raw == "POSITIVE" ~ "Positive",
      TRUE ~ "Unknown"
    ),
    
    HPV = factor(
      HPV,
      levels = c(
        "Negative",
        "Positive",
        "Unknown"
      )
    )
  )

# Check original codes against new groups
print(
  table(
    cox_analysis$HPV_original,
    cox_analysis$HPV,
    useNA = "always"
  )
)

stopifnot(!anyNA(cox_analysis$HPV))


# ============================================================
# STEP 4. Standardize reference groups for all variables
# ============================================================

# Explicitly use reference-group coding
options(
  contrasts = c("contr.treatment", "contr.poly")
)

factor_levels <- list(
  
  RiskGroup = c("Low", "High"),
  
  AgeGroup = c("<=60", ">60"),
  
  Gender = c("Male", "Female"),
  
  HPV = c("Negative", "Positive", "Unknown"),
  
  StageGroup = c("I-II", "III-IV"),
  
  SiteGroup = c("Other sites", "Oral Tongue"),
  
  LVI = c("NO", "YES"),
  
  PNI = c("NO", "YES"),
  
  Alcohol = c("NO", "YES"),
  
  Radiation = c("NO", "YES")
)

# Prevent unintended NA values during recoding
for (v in cox_vars) {
  
  old_value <- as.character(cox_analysis[[v]])
  
  invalid_value <- setdiff(
    unique(old_value[!is.na(old_value)]),
    factor_levels[[v]]
  )
  
  if (length(invalid_value) > 0) {
    
    stop(
      v,
      "no",
      paste(invalid_value, collapse = ", ")
    )
  }
  
  cox_analysis[[v]] <- factor(
    old_value,
    levels = factor_levels[[v]]
  )
}


# ============================================================
# STEP 5. Check survival data and variable distributions
# ============================================================

cox_analysis <- cox_analysis %>%
  filter(
    OS %in% c(0, 1),
    is.finite(OS.time),
    OS.time > 0
  )


# Check RMScore groups
print(table(cox_analysis$RiskGroup))

# Check three-category HPV classification
print(table(cox_analysis$HPV))

# Cross-tabulation of HPV and RMScore
print(
  table(
    cox_analysis$HPV,
    cox_analysis$RiskGroup
  )
)

# Death events in each HPV group
print(
  table(
    cox_analysis$HPV,
    cox_analysis$OS
  )
)

# Check the distribution of each variable
for (v in cox_vars) {
  
  cat("\n============================\n")
  cat("Variable:", v, "\n")
  
  print(
    table(
      cox_analysis[[v]],
      useNA = "always"
    )
  )
}


# ============================================================
# STEP 6. Summarize available and missing clinical data counts
# ============================================================

sample_summary <- bind_rows(
  
  lapply(cox_vars, function(v) {
    
    data.frame(
      
      Variable = v,
      
      Total_N = nrow(cox_analysis),
      
      Available_N = sum(
        !is.na(cox_analysis[[v]])
      ),
      
      Missing_N = sum(
        is.na(cox_analysis[[v]])
      ),
      
      Missing_Percent = round(
        mean(is.na(cox_analysis[[v]])) * 100,
        2
      )
    )
  })
)

print(sample_summary, row.names = FALSE)

write.csv(
  sample_summary,
  file.path(
    outdir,
    "01_Clinical_Variables_Sample_Summary.csv"
  ),
  row.names = FALSE
)

# Completeness of documented HPV information
hpv_summary <- data.frame(
  
  Total_N = nrow(cox_analysis),
  
  Negative_N = sum(
    cox_analysis$HPV == "Negative"
  ),
  
  Positive_N = sum(
    cox_analysis$HPV == "Positive"
  ),
  
  Unknown_N = sum(
    cox_analysis$HPV == "Unknown"
  ),
  
  Known_N = sum(
    cox_analysis$HPV != "Unknown"
  ),
  
  Unknown_Percent = round(
    mean(cox_analysis$HPV == "Unknown") * 100,
    2
  )
)

print(hpv_summary, row.names = FALSE)

write.csv(
  hpv_summary,
  file.path(outdir, "02_HPV_Information_Summary.csv"),
  row.names = FALSE
)


# ============================================================
# STEP 7. Define a unified Cox result extraction function
# ============================================================

extract_cox_results <- function(fit) {
  
  s <- summary(fit)
  
  data.frame(
    
    Comparison = rownames(s$coefficients),
    
    N = fit$n,
    
    Events = fit$nevent,
    
    HR = s$conf.int[, "exp(coef)"],
    
    Lower95CI = s$conf.int[, "lower .95"],
    
    Upper95CI = s$conf.int[, "upper .95"],
    
    P_value = s$coefficients[, "Pr(>|z|)"],
    
    row.names = NULL
    
  ) %>%
    
    mutate(
      
      HR_95CI = sprintf(
        "%.3f (%.3f–%.3f)",
        HR,
        Lower95CI,
        Upper95CI
      ),
      
      P_display = ifelse(
        P_value < 0.001,
        "<0.001",
        sprintf("%.3f", P_value)
      )
    )
}


# ============================================================
# STEP 8. Define a unified Cox fitting and warning logging function
# ============================================================

fit_cox_checked <- function(
    vars,
    dat,
    model_name
) {
  
  # Check variable levels
  for (v in vars) {
    
    if (!identical(
      levels(dat[[v]]),
      factor_levels[[v]]
    )) {
      
      stop(
        model_name,
        "：",
        v,
        "no"
      )
    }
  }
  
  stopifnot(sum(dat$OS == 1) > 0)
  
  # Check groups with zero death events
  zero_event_groups <- character(0)
  
  for (v in vars) {
    
    event_table <- table(
      dat[[v]],
      factor(dat$OS, levels = c(0, 1))
    )
    
    zero_groups <- rownames(event_table)[
      event_table[, "1"] == 0
    ]
    
    if (length(zero_groups) > 0) {
      
      zero_event_groups <- c(
        zero_event_groups,
        paste(v, zero_groups, sep = ": ")
      )
    }
  }
  
  # Construct the formula
  cox_formula <- reformulate(
    vars,
    response = "Surv(OS.time, OS)"
  )
  
  fit_warnings <- character(0)
  
  fit <- withCallingHandlers(
    
    coxph(
      formula = cox_formula,
      data = dat,
      ties = "efron",
      x = TRUE,
      y = TRUE,
      model = TRUE,
      singular.ok = FALSE
    ),
    
    warning = function(w) {
      
      fit_warnings <<- c(
        fit_warnings,
        conditionMessage(w)
      )
    }
  )
  
  # Check regression results
  fit_result <- extract_cox_results(fit)
  
  finite_estimates <- all(
    is.finite(
      as.matrix(
        fit_result[, c(
          "HR",
          "Lower95CI",
          "Upper95CI",
          "P_value"
        )]
      )
    )
  )
  
  valid_ci <- all(
    fit_result$Lower95CI > 0 &
      fit_result$Upper95CI >= fit_result$Lower95CI
  )
  
  fit_ok <- length(fit_warnings) == 0 &&
    length(zero_event_groups) == 0 &&
    finite_estimates &&
    valid_ci
  
  if (!fit_ok) {
    
    warning(
      model_name,
      "no"
    )
  }
  
  list(
    
    fit = fit,
    
    fit_warnings = unique(fit_warnings),
    
    zero_event_groups = zero_event_groups,
    
    fit_ok = fit_ok
  )
}


# ============================================================
# STEP 9. Define the univariate Cox regression function
# ============================================================

run_univariate <- function(var) {
  
  dat <- cox_analysis %>%
    
    select(
      PatientID,
      SampleID,
      OS.time,
      OS,
      all_of(var)
    ) %>%
    
    filter(
      complete.cases(
        across(all_of(c("OS.time", "OS", var)))
      )
    ) %>%
    
    droplevels()
  
  fit_obj <- fit_cox_checked(
    vars = var,
    dat = dat,
    model_name = paste0("Univariate_", var)
  )
  
  fit <- fit_obj$fit
  
  result <- extract_cox_results(fit) %>%
    
    mutate(
      
      Variable = var,
      
      # Overall likelihood ratio test
      Overall_P = unname(
        summary(fit)$logtest["pvalue"]
      ),
      
      Overall_DF = unname(
        summary(fit)$logtest["df"]
      ),
      
      Fit_OK = fit_obj$fit_ok
      
    ) %>%
    
    relocate(Variable)
  
  list(
    
    data = dat,
    
    fit = fit,
    
    result = result,
    
    fit_warnings = fit_obj$fit_warnings,
    
    zero_event_groups = fit_obj$zero_event_groups,
    
    fit_ok = fit_obj$fit_ok
  )
}


# ============================================================
# STEP 10. Run univariate Cox analysis for all 10 factors
# ============================================================

uni_models <- setNames(
  
  lapply(
    cox_vars,
    run_univariate
  ),
  
  cox_vars
)

uni_results <- bind_rows(
  
  lapply(
    uni_models,
    function(x) x$result
  )
)

print(
  uni_results,
  row.names = FALSE
)


# 9 binary factors + 2 regression coefficients for HPV
stopifnot(
  n_distinct(uni_results$Variable) == 10,
  nrow(uni_results) == 11
)

# Save complete univariate results
write.csv(
  uni_results,
  file.path(
    outdir,
    "03_All_10Variables_Univariate_Cox_HPV3.csv"
  ),
  row.names = FALSE
)

# Save HPV results separately
hpv_uni_result <- uni_results %>%
  filter(Variable == "HPV")

print(
  hpv_uni_result,
  row.names = FALSE
)

write.csv(
  hpv_uni_result,
  file.path(
    outdir,
    "04_HPV3_Univariate_Cox.csv"
  ),
  row.names = FALSE
)

# Halt variable selection if univariate fitting problems occur
if (any(!uni_results$Fit_OK)) {
  
  print(
    uni_results %>%
      filter(!Fit_OK)
  )
  
  stop(
    "no",
    "uni_modelscheck"
  )
}


# ============================================================
# STEP 11. Select variables with univariate P < 0.05
#
# Binary variables: Wald P
# Three-category HPV: Overall LRT P
#
# This is the only variable selection step for Model 1
# ============================================================

uni_selection <- uni_results %>%
  
  mutate(
    
    Selection_Method = ifelse(
      Variable == "HPV",
      "Likelihood ratio test",
      "Wald test"
    ),
    
    Selection_P = ifelse(
      Variable == "HPV",
      Overall_P,
      P_value
    )
    
  ) %>%
  
  select(
    Variable,
    Selection_Method,
    Selection_P
  ) %>%
  
  distinct() %>%
  
  mutate(
    
    Selected = !is.na(Selection_P) &
      Selection_P < 0.05
    
  ) %>%
  
  arrange(Selection_P)

stopifnot(nrow(uni_selection) == 10)

# Inspect selection results for all variables
print(
  uni_selection,
  row.names = FALSE
)

# Extract significant variables
uni_significant <- uni_selection %>%
  filter(Selected)

# Determine Model 1 variables
selected_vars1 <- uni_significant$Variable



print(selected_vars1)


# Save all variable selection results
write.csv(
  uni_selection,
  file.path(
    outdir,
    "05_All_Univariate_Variable_Selection.csv"
  ),
  row.names = FALSE
)

# Save the list of significant variables
write.csv(
  uni_significant,
  file.path(
    outdir,
    "06_Univariate_Significant_Variables.csv"
  ),
  row.names = FALSE
)

# Save complete regression coefficient results for significant variables
uni_significant_results <- uni_results %>%
  
  filter(
    Variable %in% selected_vars1
  ) %>%
  
  left_join(
    uni_significant,
    by = "Variable"
  )

print(
  uni_significant_results,
  row.names = FALSE
)

write.csv(
  uni_significant_results,
  file.path(
    outdir,
    "07_Univariate_Significant_Full_Results.csv"
  ),
  row.names = FALSE
)


# ============================================================
# STEP 12. Define three multivariable Cox models
# ============================================================

# Model 1: Significant univariate variables
model1_vars <- selected_vars1

# Model 2：RMScore + HPV
model2_vars <- c(
  "RiskGroup",
  "HPV"
)

# Model 3：RMScore + HPV + Site + Stage
model3_vars <- c(
  "RiskGroup",
  "HPV",
  "SiteGroup",
  "StageGroup"
)

model_list <- list(
  
  Model1 = model1_vars,
  
  Model2 = model2_vars,
  
  Model3 = model3_vars
)

print(model_list)


# ============================================================
# STEP 13. Define the multivariable Cox regression function
# ============================================================

run_multivariate <- function(
    vars,
    model_name
) {
  
  cat("\n====================================\n")
  cat(model_name, "\n")
  cat("====================================\n")
  
  if (length(vars) == 0) {
    stop("no")
  }
  
  # Select complete cases independently for each model
  dat <- cox_analysis %>%
    
    select(
      PatientID,
      SampleID,
      OS.time,
      OS,
      all_of(vars)
    ) %>%
    
    filter(
      complete.cases(
        across(all_of(c("OS.time", "OS", vars)))
      )
    ) %>%
    
    droplevels()
  

  # Distribution of death events for each variable
  event_tables <- setNames(
    
    lapply(vars, function(v) {
      
      table(
        dat[[v]],
        factor(dat$OS, levels = c(0, 1))
      )
    }),
    
    vars
  )
  
  print(event_tables)
  
  # Calculate the number of regression parameters
  n_parameters <- sum(
    sapply(dat[vars], nlevels) - 1
  )
  
  stopifnot(n_parameters > 0)
  
  EPV <- sum(dat$OS == 1) / n_parameters
  
  cat("N：", n_parameters, "\n")
  cat("EPV：", round(EPV, 3), "\n")
  
  if (EPV < 10) {
    
    warning(
      model_name,
      "：EPV<10"
    )
  }
  
  # Fit the Cox model
  fit_obj <- fit_cox_checked(
    vars = vars,
    dat = dat,
    model_name = model_name
  )
  
  fit <- fit_obj$fit
  
  s <- summary(fit)
  
  print(s)
  
  # Extract HR, 95% CI, and Wald P values
  result <- extract_cox_results(fit) %>%
    
    mutate(
      
      Model = model_name,
      
      Fit_OK = fit_obj$fit_ok
      
    ) %>%
    
    relocate(Model)
  
  # Overall likelihood ratio test for each variable
  overall <- tryCatch(
    
    drop1(
      fit,
      test = "Chisq"
    ),
    
    error = function(e) {
      
      warning(conditionMessage(e))
      
      NULL
    }
  )
  
  overall_result <- NULL
  
  if (!is.null(overall)) {
    
    overall_result <- data.frame(
      
      Model = model_name,
      
      Variable = rownames(overall),
      
      overall,
      
      row.names = NULL,
      
      check.names = FALSE
    )
    
    print(overall_result)
  }
  
  # Test the proportional hazards assumption
  ph_test <- tryCatch(
    
    cox.zph(
      fit,
      terms = TRUE
    ),
    
    error = function(e) {
      
      warning(conditionMessage(e))
      
      NULL
    }
  )
  
  ph_result <- NULL
  
  if (!is.null(ph_test)) {
    
    print(ph_test)
    
    ph_result <- data.frame(
      
      Model = model_name,
      
      Variable = rownames(ph_test$table),
      
      Chi_square = ph_test$table[, "chisq"],
      
      DF = ph_test$table[, "df"],
      
      P_value = ph_test$table[, "p"],
      
      row.names = NULL
    )
  }
  
  # Model summary
  model_summary <- data.frame(
    
    Model = model_name,
    
    Variables = paste(vars, collapse = " + "),
    
    N = fit$n,
    
    Events = fit$nevent,
    
    Censored = fit$n - fit$nevent,
    
    Parameters = n_parameters,
    
    EPV = EPV,
    
    C_index = unname(s$concordance[1]),
    
    C_index_SE = unname(s$concordance[2]),
    
    AIC = AIC(fit),
    
    Model_LRT_P = unname(
      s$logtest["pvalue"]
    ),
    
    Fit_OK = fit_obj$fit_ok,
    
    PH_Test_Available = !is.null(ph_test),
    
    PH_Global_P = if (
      !is.null(ph_test)
    ) {
      ph_test$table["GLOBAL", "p"]
    } else {
      NA_real_
    }
  )
  
  # Save results for each model
  write.csv(
    result,
    file.path(
      outdir,
      paste0(model_name, "_Cox_Results.csv")
    ),
    row.names = FALSE
  )
  
  # Save patients actually included in the analysis
  write.csv(
    dat,
    file.path(
      outdir,
      paste0(model_name, "_Analysis_Data.csv")
    ),
    row.names = FALSE
  )
  
  # Save overall LRT results
  if (!is.null(overall_result)) {
    
    write.csv(
      overall_result,
      file.path(
        outdir,
        paste0(model_name, "_Overall_LRT.csv")
      ),
      row.names = FALSE
    )
  }
  
  # Save PH test results
  if (!is.null(ph_result)) {
    
    write.csv(
      ph_result,
      file.path(
        outdir,
        paste0(model_name, "_PH_Test.csv")
      ),
      row.names = FALSE
    )
  }
  
  # Save model summary
  write.csv(
    model_summary,
    file.path(
      outdir,
      paste0(model_name, "_Summary.csv")
    ),
    row.names = FALSE
  )
  
  # Save fitting diagnostics
  diagnostic_text <- c(
    
    paste("Fit_OK:", fit_obj$fit_ok),
    
    paste("EPV:", round(EPV, 3)),
    
    "Zero-event groups:",
    
    if (length(fit_obj$zero_event_groups) > 0) {
      fit_obj$zero_event_groups
    } else {
      "None"
    },
    
    "Cox fitting warnings:",
    
    if (length(fit_obj$fit_warnings) > 0) {
      fit_obj$fit_warnings
    } else {
      "None"
    }
  )
  
  writeLines(
    diagnostic_text,
    file.path(
      outdir,
      paste0(model_name, "_Diagnostics.txt")
    )
  )
  
  return(
    
    list(
      
      data = dat,
      
      fit = fit,
      
      result = result,
      
      overall = overall_result,
      
      ph_test = ph_test,
      
      ph_result = ph_result,
      
      model_summary = model_summary,
      
      event_tables = event_tables,
      
      fit_warnings = fit_obj$fit_warnings,
      
      zero_event_groups = fit_obj$zero_event_groups,
      
      fit_ok = fit_obj$fit_ok
    )
  )
}


# ============================================================
# STEP 14. Run Model 1
# Significant variables in univariate analysis
# ============================================================

multi_model1 <- run_multivariate(
  
  vars = model1_vars,
  
  model_name = "Model1_Univariate_Significant"
)

# Check the actual model formula
print(formula(multi_model1$fit))

# Multivariable results
print(
  multi_model1$result,
  row.names = FALSE
)

# Overall model information
print(
  multi_model1$model_summary,
  row.names = FALSE
)

# Overall LRT
print(multi_model1$overall)

# PH test
print(multi_model1$ph_test)

# Save the Model 1 object separately
saveRDS(
  multi_model1,
  file.path(outdir, "Model1_Full_Results.rds")
)


# ============================================================
# STEP 15. Run Model 2
# RMScore + HPV
# ============================================================

multi_model2 <- run_multivariate(
  
  vars = model2_vars,
  
  model_name = "Model2_RMScore_HPV"
)

print(
  multi_model2$result,
  row.names = FALSE
)

print(
  multi_model2$model_summary,
  row.names = FALSE
)

print(multi_model2$overall)

print(multi_model2$ph_test)


# ============================================================
# STEP 16. Run Model 3
# RMScore + HPV + Site + Stage
# ============================================================

multi_model3 <- run_multivariate(
  
  vars = model3_vars,
  
  model_name = "Model3_RMScore_HPV_Site_Stage"
)

print(
  multi_model3$result,
  row.names = FALSE
)

print(
  multi_model3$model_summary,
  row.names = FALSE
)

print(multi_model3$overall)

print(multi_model3$ph_test)


# ============================================================
# STEP 17. Summarize the three multivariable models
# ============================================================

multi_all_results <- bind_rows(
  
  multi_model1$result,
  
  multi_model2$result,
  
  multi_model3$result
)

print(
  multi_all_results,
  row.names = FALSE
)

write.csv(
  multi_all_results,
  file.path(
    outdir,
    "08_Three_Multivariate_Cox_Models.csv"
  ),
  row.names = FALSE
)

# Summarize model sample sizes and performance
model_comparison <- bind_rows(
  
  multi_model1$model_summary,
  
  multi_model2$model_summary,
  
  multi_model3$model_summary
)

print(
  model_comparison,
  row.names = FALSE
)

write.csv(
  model_comparison,
  file.path(
    outdir,
    "09_Three_Models_Comparison.csv"
  ),
  row.names = FALSE
)

# Summarize overall LRT results
overall_all_results <- bind_rows(
  
  multi_model1$overall,
  
  multi_model2$overall,
  
  multi_model3$overall
)

write.csv(
  overall_all_results,
  file.path(
    outdir,
    "10_Three_Models_Overall_LRT.csv"
  ),
  row.names = FALSE
)

# Summarize proportional hazards assumption tests
ph_all_results <- bind_rows(
  
  multi_model1$ph_result,
  
  multi_model2$ph_result,
  
  multi_model3$ph_result
)

print(
  ph_all_results,
  row.names = FALSE
)

write.csv(
  ph_all_results,
  file.path(
    outdir,
    "11_Three_Models_PH_Test.csv"
  ),
  row.names = FALSE
)


# ============================================================
# STEP 18. Generate a combined univariate and multivariable results table for Model 1
# ============================================================

uni_model1_table <- uni_results %>%
  
  transmute(
    
    Variable,
    
    Comparison,
    
    Uni_N = N,
    
    Uni_Events = Events,
    
    Uni_HR = HR,
    
    Uni_Lower95CI = Lower95CI,
    
    Uni_Upper95CI = Upper95CI,
    
    Uni_HR_95CI = HR_95CI,
    
    Uni_P = P_value,
    
    Uni_Overall_P = Overall_P
  )

multi_model1_table <- multi_model1$result %>%
  
  transmute(
    
    Comparison,
    
    Multi_N = N,
    
    Multi_Events = Events,
    
    Multi_HR = HR,
    
    Multi_Lower95CI = Lower95CI,
    
    Multi_Upper95CI = Upper95CI,
    
    Multi_HR_95CI = HR_95CI,
    
    Multi_P = P_value,
    
    Multi_Fit_OK = Fit_OK
  )

# Retain univariate results for all 10 factors
# Display NA for multivariable results of factors not included in Model 1

model1_final_table <- uni_model1_table %>%
  
  left_join(
    multi_model1_table,
    by = "Comparison"
  ) %>%
  
  left_join(
    uni_selection,
    by = "Variable"
  )

# Add overall multivariable LRT P values
if (!is.null(multi_model1$overall)) {
  
  multi_overall_p <- multi_model1$overall %>%
    
    filter(Variable != "<none>") %>%
    
    transmute(
      
      Variable,
      
      Multi_Overall_P = `Pr(>Chi)`
    )
  
  model1_final_table <- model1_final_table %>%
    
    left_join(
      multi_overall_p,
      by = "Variable"
    )
}

print(
  model1_final_table,
  row.names = FALSE
)

write.csv(
  model1_final_table,
  file.path(
    outdir,
    "12_Model1_Univariate_Multivariate_Combined.csv"
  ),
  row.names = FALSE
)


# ============================================================
# STEP 19. Compare the prognostic value of RMScore across models
# ============================================================

risk_uni <- uni_results %>%
  
  filter(
    Comparison == "RiskGroupHigh"
  ) %>%
  
  transmute(
    
    Model = "Univariate",
    
    N,
    
    Events,
    
    HR,
    
    Lower95CI,
    
    Upper95CI,
    
    P_value,
    
    HR_95CI
  )

risk_multi <- multi_all_results %>%
  
  filter(
    Comparison == "RiskGroupHigh"
  ) %>%
  
  select(
    
    Model,
    
    N,
    
    Events,
    
    HR,
    
    Lower95CI,
    
    Upper95CI,
    
    P_value,
    
    HR_95CI
  )

risk_comparison <- bind_rows(
  risk_uni,
  risk_multi
)

print(
  risk_comparison,
  row.names = FALSE
)

write.csv(
  risk_comparison,
  file.path(
    outdir,
    "13_RMScore_Univariate_Multivariate_Comparison.csv"
  ),
  row.names = FALSE
)


# ============================================================
# STEP 20. Univariate Cox analysis of RMScore in the same analysis cohorts
# Eliminate HR comparison bias due to differences in patients analyzed
# ============================================================

run_matched_univariate <- function(
    model_obj,
    model_name
) {
  
  dat <- model_obj$data
  
  if (!"RiskGroup" %in% names(dat)) {
    return(NULL)
  }
  
  fit_obj <- fit_cox_checked(
    vars = "RiskGroup",
    dat = dat,
    model_name = paste0(model_name, "_Matched_Univariate")
  )
  
  extract_cox_results(fit_obj$fit) %>%
    
    mutate(
      
      Model = model_name,
      
      Analysis = "Matched cohort univariate",
      
      Fit_OK = fit_obj$fit_ok
      
    ) %>%
    
    relocate(Model, Analysis)
}

matched_uni_results <- bind_rows(
  
  run_matched_univariate(
    multi_model1,
    "Model1"
  ),
  
  run_matched_univariate(
    multi_model2,
    "Model2"
  ),
  
  run_matched_univariate(
    multi_model3,
    "Model3"
  )
)

print(
  matched_uni_results,
  row.names = FALSE
)

write.csv(
  matched_uni_results,
  file.path(
    outdir,
    "14_Matched_Cohort_Univariate_RMScore.csv"
  ),
  row.names = FALSE
)


# ============================================================
# STEP 21. Save original analysis data
# ============================================================

write.csv(
  cox_analysis,
  file.path(
    outdir,
    "15_TCGA_HNSCC_HPV3_Cox_Analysis_Data.csv"
  ),
  row.names = FALSE
)


# ============================================================
# STEP 22. Save all analysis objects
# ============================================================

saveRDS(
  
  list(
    
    # Analysis data
    cox_analysis = cox_analysis,
    
    cox_vars = cox_vars,
    
    factor_levels = factor_levels,
    
    sample_summary = sample_summary,
    
    hpv_summary = hpv_summary,
    
    # Univariate analysis
    uni_models = uni_models,
    
    uni_results = uni_results,
    
    hpv_uni_result = hpv_uni_result,
    
    uni_selection = uni_selection,
    
    uni_significant = uni_significant,
    
    selected_vars1 = selected_vars1,
    
    uni_significant_results = uni_significant_results,
    
    # Multivariable models
    model_list = model_list,
    
    multi_model1 = multi_model1,
    
    multi_model2 = multi_model2,
    
    multi_model3 = multi_model3,
    
    # Summary results
    multi_all_results = multi_all_results,
    
    model_comparison = model_comparison,
    
    overall_all_results = overall_all_results,
    
    ph_all_results = ph_all_results,
    
    model1_final_table = model1_final_table,
    
    risk_comparison = risk_comparison,
    
    matched_uni_results = matched_uni_results,
    
    # R environment
    session_info = sessionInfo()
  ),
  
  file.path(
    outdir,
    "TCGA_HNSCC_11Gene_HPV3_Cox_All_Results.rds"
  )
)

# Save R environment information
capture.output(
  sessionInfo(),
  file = file.path(outdir, "Session_Info.txt")
)



# ============================================================
# Table S1
# TCGA-HNSCC clinical characteristics and data availability
# Three-category HPV: Negative / Positive / Unknown
# ============================================================

library(dplyr)
library(openxlsx)

# ============================================================
# STEP 1. Set the working directory
# ============================================================

setwd(
  "/Users/wendw/Desktop/HNSCC/HNSC_2/COX/riskscore_cox/"
)

# ============================================================
# STEP 2. Read final Cox analysis data
# ============================================================

input_file <- file.path(
  "TCGA_HNSCC_11Gene_HPV3_Cox_Final",
  "TCGA_HNSCC_11Gene_HPV3_Cox_All_Results.rds"
)

stopifnot(file.exists(input_file))

cox_all <- readRDS(input_file)

cox_analysis <- cox_all$cox_analysis

uni_results <- cox_all$uni_results

model_comparison <- cox_all$model_comparison

uni_selection <- cox_all$uni_selection

# Check patient count
total_n <- nrow(cox_analysis)

cat("N：", total_n, "\n")

cat(
  "D：",
  sum(cox_analysis$OS == 1),
  "\n"
)

stopifnot(
  total_n == 514,
  !anyDuplicated(cox_analysis$PatientID)
)

# ============================================================
# STEP 3. Create the output directory
# ============================================================

outdir_table <- "TCGA_HNSCC_Table_S1_HPV3"

dir.create(
  outdir_table,
  showWarnings = FALSE,
  recursive = TRUE
)

# ============================================================
# STEP 4. Define clinical characteristics and display order
# ============================================================

variable_info <- list(
  
  AgeGroup = list(
    label = "Age (years)",
    levels = c("<=60", ">60"),
    display = c("≤60", ">60")
  ),
  
  Gender = list(
    label = "Sex",
    levels = c("Female", "Male"),
    display = c("Female", "Male")
  ),
  
  SiteGroup = list(
    label = "Primary Tumor Site",
    levels = c("Other sites", "Oral Tongue"),
    display = c("Other Sites", "Oral Tongue")
  ),
  
  HPV = list(
    label = "HPV p16 Status",
    levels = c("Negative", "Positive", "Unknown"),
    display = c("Negative", "Positive", "Unknown")
  ),
  
  LVI = list(
    label = "Lymphovascular Invasion (LVI)",
    levels = c("NO", "YES"),
    display = c("No", "Yes")
  ),
  
  PNI = list(
    label = "Perineural Invasion (PNI)",
    levels = c("NO", "YES"),
    display = c("No", "Yes")
  ),
  
  StageGroup = list(
    label = "Pathological Stage",
    levels = c("I-II", "III-IV"),
    display = c("I–II", "III–IV")
  ),
  
  Alcohol = list(
    label = "Alcohol History",
    levels = c("NO", "YES"),
    display = c("No", "Yes")
  ),
  
  Radiation = list(
    label = "Adjuvant Radiotherapy",
    levels = c("NO", "YES"),
    display = c("No", "Yes")
  ),
  
  RiskGroup = list(
    label = "RMScore",
    levels = c("Low", "High"),
    display = c("Low", "High")
  )
)

stopifnot(
  all(
    names(variable_info) %in%
      colnames(cox_analysis)
  )
)

# ============================================================
# STEP 5. Define the clinical characteristics summary function
# ============================================================

summarize_variable <- function(var) {
  
  info <- variable_info[[var]]
  
  x <- as.character(cox_analysis[[var]])
  
  # Check for unrecognized categories
  invalid_values <- setdiff(
    unique(x[!is.na(x)]),
    info$levels
  )
  
  if (length(invalid_values) > 0) {
    
    stop(
      var,
      "No",
      paste(invalid_values, collapse = ", ")
    )
  }
  
  # Count patients in the specified order
  counts <- table(
    factor(
      x,
      levels = info$levels
    )
  )
  
  # Handle HPV separately:
  # Unknown is included in Cox analysis but still represents missing original information
  if (var == "HPV") {
    
    available_n <- sum(
      x %in% c("Negative", "Positive")
    )
    
    missing_n <- sum(
      is.na(x) | x == "Unknown"
    )
    
  } else {
    
    available_n <- sum(!is.na(x))
    
    missing_n <- sum(is.na(x))
  }
  
  # Extract included patient counts from actual univariate Cox results
  analysis_n <- unique(
    uni_results$N[
      uni_results$Variable == var
    ]
  )
  
  stopifnot(length(analysis_n) == 1)
  
  # Verify patient counts
  stopifnot(
    available_n + missing_n == total_n,
    sum(counts) + sum(is.na(x)) == total_n,
    analysis_n <= total_n
  )
  
  data.frame(
    
    Clinical_Characteristic = info$label,
    
    Category = paste(
      info$display,
      collapse = " / "
    ),
    
    Number_of_Patients = paste(
      as.integer(counts),
      collapse = " / "
    ),
    
    Available_Data = available_n,
    
    Missing_Data = missing_n,
    
    Available_for_Analysis = analysis_n,
    
    check.names = FALSE
  )
}

# ============================================================
# STEP 6. Generate Table S1
# ============================================================

table_s1 <- bind_rows(
  
  lapply(
    names(variable_info),
    summarize_variable
  )
)

# Rename columns for manuscript formatting
colnames(table_s1) <- c(
  
  "Clinical Characteristic",
  
  "Category",
  
  "Number of Patients (n)",
  
  "Available Data (n)",
  
  "Missing Data (n)",
  
  "Available for Analysis (n)"
)

print(
  table_s1,
  row.names = FALSE
)

# ============================================================
# STEP 7. Generate detailed counts and percentages
# ============================================================

table_s1_detail <- bind_rows(
  
  lapply(names(variable_info), function(var) {
    
    info <- variable_info[[var]]
    
    x <- as.character(cox_analysis[[var]])
    
    counts <- table(
      factor(
        x,
        levels = info$levels
      )
    )
    
    data.frame(
      
      Variable = var,
      
      Clinical_Characteristic = info$label,
      
      Category = info$display,
      
      N = as.integer(counts),
      
      Percentage_of_Total = round(
        as.integer(counts) / total_n * 100,
        2
      ),
      
      Total_N = total_n
    )
  })
)

print(
  table_s1_detail,
  row.names = FALSE
)

# ============================================================
# STEP 8. Summarize HPV information completeness
# ============================================================

hpv_summary <- data.frame(
  
  Total_N = total_n,
  
  Negative_N = sum(
    cox_analysis$HPV == "Negative",
    na.rm = TRUE
  ),
  
  Positive_N = sum(
    cox_analysis$HPV == "Positive",
    na.rm = TRUE
  ),
  
  Unknown_N = sum(
    cox_analysis$HPV == "Unknown",
    na.rm = TRUE
  ),
  
  Known_N = sum(
    cox_analysis$HPV %in%
      c("Negative", "Positive")
  ),
  
  Known_Percent = round(
    mean(
      cox_analysis$HPV %in%
        c("Negative", "Positive")
    ) * 100,
    2
  ),
  
  Unknown_Percent = round(
    mean(
      cox_analysis$HPV == "Unknown",
      na.rm = TRUE
    ) * 100,
    2
  )
)

print(hpv_summary, row.names = FALSE)

# ============================================================
# STEP 9. Save death events for each HPV group
# ============================================================

hpv_event_summary <- cox_analysis %>%
  
  group_by(HPV) %>%
  
  summarise(
    
    N = n(),
    
    Events = sum(OS == 1),
    
    Censored = sum(OS == 0),
    
    Event_Percent = round(
      Events / N * 100,
      2
    ),
    
    .groups = "drop"
  )

print(
  hpv_event_summary,
  row.names = FALSE
)

# ============================================================
# STEP 10. Verify the data source for pathological stage
# ============================================================

stage_check <- data.frame(
  
  StageGroup = as.character(
    cox_analysis$StageGroup
  )
)

stage_cols <- intersect(
  
  c(
    "ajcc_pathologic_tumor_stage",
    "ajcc_clinical_tumor_stage"
  ),
  
  names(cox_analysis)
)

for (v in stage_cols) {
  
  stage_check[[v]] <- cox_analysis[[v]]
}

stage_check <- stage_check %>%
  count(across(everything()), name = "N")

print(stage_check)

# ============================================================
# STEP 11. Create an Excel workbook
# ============================================================

wb <- createWorkbook()

addWorksheet(wb, "Table S1", gridLines = FALSE)

addWorksheet(wb, "Category Details")

addWorksheet(wb, "HPV Summary")

addWorksheet(wb, "HPV Events")

addWorksheet(wb, "Stage Check")

addWorksheet(wb, "Univariate Cox")

addWorksheet(wb, "Variable Selection")

addWorksheet(wb, "Model Summary")

# ============================================================
# STEP 12. Set the Table S1 title
# ============================================================

table_title <- paste0(
  
  "Table S1. Clinical characteristics and data availability ",
  
  "in the TCGA-HNSCC cohort (N = ",
  
  total_n,
  
  ")"
)

writeData(
  wb,
  sheet = "Table S1",
  x = table_title,
  startRow = 1,
  startCol = 1
)

mergeCells(
  wb,
  sheet = "Table S1",
  cols = 1:6,
  rows = 1
)

# Write the table
writeData(
  wb,
  sheet = "Table S1",
  x = table_s1,
  startRow = 3,
  startCol = 1
)

# ============================================================
# STEP 13. Apply three-line table formatting
# ============================================================

title_style <- createStyle(
  
  fontName = "Times New Roman",
  
  fontSize = 13,
  
  textDecoration = "bold",
  
  halign = "center",
  
  valign = "center",
  
  wrapText = TRUE
)

header_style <- createStyle(
  
  fontName = "Times New Roman",
  
  fontSize = 11,
  
  textDecoration = "bold",
  
  halign = "center",
  
  valign = "center",
  
  wrapText = TRUE,
  
  border = c("top", "bottom"),
  
  borderStyle = c("medium", "thin"),
  
  borderColour = "black"
)

body_left_style <- createStyle(
  
  fontName = "Times New Roman",
  
  fontSize = 11,
  
  halign = "left",
  
  valign = "center",
  
  wrapText = TRUE
)

body_center_style <- createStyle(
  
  fontName = "Times New Roman",
  
  fontSize = 11,
  
  halign = "center",
  
  valign = "center",
  
  wrapText = TRUE
)

bottom_style <- createStyle(
  
  border = "bottom",
  
  borderStyle = "medium",
  
  borderColour = "black"
)

note_style <- createStyle(
  
  fontName = "Times New Roman",
  
  fontSize = 10,
  
  halign = "left",
  
  valign = "center",
  
  wrapText = TRUE
)

last_row <- 3 + nrow(table_s1)

# Title
addStyle(
  wb,
  "Table S1",
  title_style,
  rows = 1,
  cols = 1:6,
  gridExpand = TRUE
)

# Table header: first and second horizontal rules
addStyle(
  wb,
  "Table S1",
  header_style,
  rows = 3,
  cols = 1:6,
  gridExpand = TRUE
)

# Table body
addStyle(
  wb,
  "Table S1",
  body_left_style,
  rows = 4:last_row,
  cols = 1:2,
  gridExpand = TRUE
)

addStyle(
  wb,
  "Table S1",
  body_center_style,
  rows = 4:last_row,
  cols = 3:6,
  gridExpand = TRUE
)

# Third horizontal rule
addStyle(
  wb,
  "Table S1",
  bottom_style,
  rows = last_row,
  cols = 1:6,
  gridExpand = TRUE,
  stack = TRUE
)

# Set column widths
setColWidths(
  wb,
  "Table S1",
  cols = 1:6,
  widths = c(43, 36, 25, 20, 20, 24)
)

# Set row heights
setRowHeights(
  wb,
  "Table S1",
  rows = 1,
  heights = 36
)

setRowHeights(
  wb,
  "Table S1",
  rows = 3,
  heights = 35
)

setRowHeights(
  wb,
  "Table S1",
  rows = 4:last_row,
  heights = 26
)

# ============================================================
# STEP 14. Add table notes
# ============================================================

table_note <- paste0(
  
  "Note: Values are patient counts. Group counts correspond ",
  
  "to the categories listed in order. Patients with missing ",
  
  "HPV p16 information were categorized as Unknown and retained ",
  
  "in the Cox regression analyses when otherwise eligible. ",
  
  "Available Data refers to documented clinical information, ",
  
  "whereas Available for Analysis refers to the number of ",
  
  "patients included in the corresponding univariate Cox analysis. ",
  
  "HPV, human papillomavirus; LVI, lymphovascular invasion; ",
  
  "PNI, perineural invasion."
)

note_row <- last_row + 2

writeData(
  wb,
  "Table S1",
  table_note,
  startRow = note_row,
  startCol = 1
)

mergeCells(
  wb,
  "Table S1",
  cols = 1:6,
  rows = note_row
)

addStyle(
  wb,
  "Table S1",
  note_style,
  rows = note_row,
  cols = 1:6,
  gridExpand = TRUE
)

setRowHeights(
  wb,
  "Table S1",
  rows = note_row,
  heights = 70
)

# ============================================================
# STEP 15. Save other summary statistics
# ============================================================

other_sheets <- list(
  
  "Category Details" = table_s1_detail,
  
  "HPV Summary" = hpv_summary,
  
  "HPV Events" = hpv_event_summary,
  
  "Stage Check" = stage_check,
  
  "Univariate Cox" = uni_results,
  
  "Variable Selection" = uni_selection,
  
  "Model Summary" = model_comparison
)

for (sheet_name in names(other_sheets)) {
  
  dat <- other_sheets[[sheet_name]]
  
  writeData(
    wb,
    sheet = sheet_name,
    x = dat
  )
  
  setColWidths(
    wb,
    sheet = sheet_name,
    cols = seq_len(ncol(dat)),
    widths = "auto"
  )
  
  freezePane(
    wb,
    sheet = sheet_name,
    firstRow = TRUE
  )
}

# ============================================================
# STEP 16. Save the Excel file
# ============================================================

excel_file <- file.path(
  
  outdir_table,
  
  "TCGA_HNSCC_Table_S1_Clinical_Characteristics_HPV3.xlsx"
)

saveWorkbook(
  wb,
  file = excel_file,
  overwrite = TRUE
)

# ============================================================
# STEP 17. Also save CSV files
# ============================================================

write.csv(
  table_s1,
  file.path(
    outdir_table,
    "Table_S1_Clinical_Characteristics_HPV3.csv"
  ),
  row.names = FALSE
)

write.csv(
  table_s1_detail,
  file.path(
    outdir_table,
    "Table_S1_Category_Details.csv"
  ),
  row.names = FALSE
)

# ============================================================
# STEP 18. Inspect final results
# ============================================================

cat("\nTable S1！\n")

print(
  table_s1,
  row.names = FALSE
)

cat(
  "\nExcel：",
  normalizePath(excel_file),
  "\n"
)

print(list.files(outdir_table))



##### Model4:significant uni-cox+tumor site

# ============================================================
# Model 4：Model 1 + Tumor site
# TCGA-HNSCC 11-gene RMScore
# HPV Negative / Positive / Unknown
# ============================================================

library(survival)
library(dplyr)

# ============================================================
# STEP 1. Original analysis
# ============================================================

stopifnot(
  exists("cox_analysis"),
  exists("model1_vars"),
  exists("multi_model1"),
  exists("run_multivariate"),
  exists("uni_results"),
  exists("outdir")
)

print(model1_vars)

# ============================================================
# STEP 2. Model 4
# Model 1 + Tumor site
# ============================================================

model4_vars <- unique(
  c(model1_vars, "SiteGroup")
)

cat("\nModel 4 variates：\n")
print(model4_vars)

cat(
  "Model 4 variates：",
  length(model4_vars),
  "\n"
)

stopifnot(
  all(model1_vars %in% model4_vars),
  "SiteGroup" %in% model4_vars,
  all(model4_vars %in% names(cox_analysis))
)

print(
  table(
    cox_analysis$SiteGroup,
    useNA = "always"
  )
)

print(
  table(
    cox_analysis$HPV,
    cox_analysis$SiteGroup,
    useNA = "always"
  )
)

# ============================================================
# STEP 3. Run Model 4 multivariate Cox
# ============================================================

multi_model4 <- run_multivariate(
  
  vars = model4_vars,
  
  model_name = "Model4_Model1_Plus_Site"
)

print(
  formula(multi_model4$fit)
)

# ============================================================
# STEP 4. Model 4 multivariate Cox
# ============================================================

cat("\nModel 4 Cox regression results:\n")

print(
  multi_model4$result,
  row.names = FALSE
)

summary(multi_model4$fit)

# ============================================================
# STEP 5. Samples
# ============================================================

cat("\nModel 4 summary:\n")

print(
  multi_model4$model_summary,
  row.names = FALSE
)

# HPV
print(
  table(
    multi_model4$data$HPV,
    multi_model4$data$OS
  )
)

# Tumor site 
print(
  table(
    multi_model4$data$SiteGroup,
    multi_model4$data$OS
  )
)

# ============================================================
# STEP 6.  Overall likelihood ratio
# ============================================================

cat("\nModel 4 overall likelihood ratio tests:\n")

print(
  multi_model4$overall
)

# ============================================================
# STEP 7. Proportional hazards test
# ============================================================

cat("\nModel 4 proportional hazards test:\n")

print(
  multi_model4$ph_test
)

# ============================================================
# STEP 8. Model 
# ============================================================

cat("\nModel 4 fitting status:\n")

print(multi_model4$fit_ok)

cat("\nCox fitting warnings:\n")

print(multi_model4$fit_warnings)

cat("\nZero-event groups:\n")

print(multi_model4$zero_event_groups)

# ============================================================
# STEP 9. Save Model 4 results
# ============================================================

uni_model4_table <- uni_results %>%
  
  transmute(
    
    Variable,
    
    Comparison,
    
    Uni_N = N,
    
    Uni_Events = Events,
    
    Uni_HR = HR,
    
    Uni_Lower95CI = Lower95CI,
    
    Uni_Upper95CI = Upper95CI,
    
    Uni_HR_95CI = HR_95CI,
    
    Uni_P = P_value,
    
    Uni_Overall_P = Overall_P
  )

multi_model4_table <- multi_model4$result %>%
  
  transmute(
    
    Comparison,
    
    Multi_N = N,
    
    Multi_Events = Events,
    
    Multi_HR = HR,
    
    Multi_Lower95CI = Lower95CI,
    
    Multi_Upper95CI = Upper95CI,
    
    Multi_HR_95CI = HR_95CI,
    
    Multi_P = P_value,
    
    Multi_Fit_OK = Fit_OK
  )


model4_final_table <- uni_model4_table %>%
  
  left_join(
    multi_model4_table,
    by = "Comparison"
  ) %>%
  
  mutate(
    Included_in_Model4 = Variable %in% model4_vars
  )

if (!is.null(multi_model4$overall)) {
  
  multi4_overall_p <- multi_model4$overall %>%
    
    filter(Variable != "<none>") %>%
    
    transmute(
      Variable,
      Multi_Overall_P = `Pr(>Chi)`
    )
  
  model4_final_table <- model4_final_table %>%
    
    left_join(
      multi4_overall_p,
      by = "Variable"
    )
}

print(
  model4_final_table,
  row.names = FALSE
)

write.csv(
  
  model4_final_table,
  
  file.path(
    outdir,
    "Model4_Univariate_Multivariate_Combined.csv"
  ),
  
  row.names = FALSE
)

# ============================================================
# STEP 10. Compare Model 1 and Model 4
# ============================================================

model1_model4_comparison <- bind_rows(
  
  multi_model1$model_summary,
  
  multi_model4$model_summary
)

print(
  model1_model4_comparison,
  row.names = FALSE
)

write.csv(
  
  model1_model4_comparison,
  
  file.path(
    outdir,
    "Model1_vs_Model4_Comparison.csv"
  ),
  
  row.names = FALSE
)

# ============================================================
# STEP 11. Compare Model 1 and Model 4
# ============================================================

data_model4_matched <- multi_model4$data

fit_model1_matched <- coxph(
  
  reformulate(
    model1_vars,
    response = "Surv(OS.time, OS)"
  ),
  
  data = data_model4_matched,
  
  ties = "efron",
  
  x = TRUE,
  
  y = TRUE,
  
  model = TRUE,
  
  singular.ok = FALSE
)

fit_model4_matched <- multi_model4$fit

stopifnot(
  
  fit_model1_matched$n ==
    fit_model4_matched$n,
  
  fit_model1_matched$nevent ==
    fit_model4_matched$nevent
)

stopifnot(
  identical(
    rownames(model.frame(fit_model1_matched)),
    rownames(model.frame(fit_model4_matched))
  )
)

# ============================================================
# STEP 12. LRT test Tumor site
# ============================================================

model1_model4_lrt <- NULL

if (isTRUE(multi_model4$fit_ok)) {
  
  model1_model4_lrt <- anova(
    
    fit_model1_matched,
    
    fit_model4_matched,
    
    test = "Chisq"
  )
  
  print(model1_model4_lrt)
  
  write.csv(
    
    as.data.frame(model1_model4_lrt),
    
    file.path(
      outdir,
      "Model1_vs_Model4_Matched_LRT.csv"
    )
  )
  
} else {
  
  warning(
    "Model 4 showed potential model-fitting issues"
  )
}

# 相同患者队列AIC比较
matched_aic <- AIC(
  
  fit_model1_matched,
  
  fit_model4_matched
)

print(matched_aic)

write.csv(
  
  matched_aic,
  
  file.path(
    outdir,
    "Model1_vs_Model4_Matched_AIC.csv"
  )
)

# ============================================================
# STEP 13. Summary
# ============================================================

model_list$Model4 <- model4_vars

multi_all_results_4models <- bind_rows(
  
  multi_model1$result,
  
  multi_model2$result,
  
  multi_model3$result,
  
  multi_model4$result
)

write.csv(
  
  multi_all_results_4models,
  
  file.path(
    outdir,
    "Four_Multivariate_Cox_Models_All_Results.csv"
  ),
  
  row.names = FALSE
)

model_comparison_4models <- bind_rows(
  
  multi_model1$model_summary,
  
  multi_model2$model_summary,
  
  multi_model3$model_summary,
  
  multi_model4$model_summary
)

print(
  model_comparison_4models,
  row.names = FALSE
)

write.csv(
  
  model_comparison_4models,
  
  file.path(
    outdir,
    "Four_Models_Comparison.csv"
  ),
  
  row.names = FALSE
)

# ============================================================
# STEP 14. RMScore prognositc values
# ============================================================

risk_uni <- uni_results %>%
  
  filter(Comparison == "RiskGroupHigh") %>%
  
  transmute(
    
    Model = "Univariate",
    
    N,
    
    Events,
    
    HR,
    
    Lower95CI,
    
    Upper95CI,
    
    P_value,
    
    HR_95CI
  )

risk_multi_4models <- multi_all_results_4models %>%
  
  filter(Comparison == "RiskGroupHigh") %>%
  
  select(
    
    Model,
    
    N,
    
    Events,
    
    HR,
    
    Lower95CI,
    
    Upper95CI,
    
    P_value,
    
    HR_95CI
  )

risk_comparison_4models <- bind_rows(
  
  risk_uni,
  
  risk_multi_4models
)

print(
  risk_comparison_4models,
  row.names = FALSE
)

write.csv(
  
  risk_comparison_4models,
  
  file.path(
    outdir,
    "RMScore_Univariate_Four_Multivariate_Models.csv"
  ),
  
  row.names = FALSE
)

# ============================================================
# STEP 15. PH
# ============================================================

ph_all_results_4models <- bind_rows(
  
  multi_model1$ph_result,
  
  multi_model2$ph_result,
  
  multi_model3$ph_result,
  
  multi_model4$ph_result
)

print(
  ph_all_results_4models,
  row.names = FALSE
)

write.csv(
  
  ph_all_results_4models,
  
  file.path(
    outdir,
    "Four_Models_PH_Test.csv"
  ),
  
  row.names = FALSE
)

# ============================================================
# STEP 16. Save Model 4
# ============================================================

saveRDS(
  
  list(
    
    model4_vars = model4_vars,
    
    multi_model4 = multi_model4,
    
    model4_final_table = model4_final_table,
    
    fit_model1_matched = fit_model1_matched,
    
    fit_model4_matched = fit_model4_matched,
    
    model1_model4_lrt = model1_model4_lrt,
    
    matched_aic = matched_aic,
    
    session_info = sessionInfo()
  ),
  
  file.path(
    outdir,
    "Model4_Full_Results.rds"
  )
)

# ============================================================
# STEP 17. save
# 
# ============================================================

saveRDS(
  
  list(
    
    cox_analysis = cox_analysis,
    
    uni_results = uni_results,
    
    uni_selection = uni_selection,
    
    model_list = model_list,
    
    multi_model1 = multi_model1,
    
    multi_model2 = multi_model2,
    
    multi_model3 = multi_model3,
    
    multi_model4 = multi_model4,
    
    model4_final_table = model4_final_table,
    
    multi_all_results = multi_all_results_4models,
    
    model_comparison = model_comparison_4models,
    
    risk_comparison = risk_comparison_4models,
    
    ph_all_results = ph_all_results_4models,
    
    model1_model4_lrt = model1_model4_lrt,
    
    matched_aic = matched_aic,
    
    session_info = sessionInfo()
  ),
  
  file.path(
    outdir,
    "TCGA_HNSCC_11Gene_HPV3_Four_Cox_Models.rds"
  )
)



