

##Univariate Cox in training set with DEGs of clusters

getwd()

setwd(dir = "/Users/wendw/Desktop/HNSCC/HNSC_2/COX/train_unicox")

library(tidyverse)
gene_deg <- read.table("significant_genes_cluster_p0.05.txt",sep = "\t",row.names = 1,check.names = F,stringsAsFactors = F,header = T)
data <- read.table("train.txt",sep = "\t",row.names = 1,check.names = F,stringsAsFactors = F,header = T)

data_deg <- data[,row.names(gene_deg)]

for(i in 1:ncol(data_deg)) { 
  data_deg[,i] <- ifelse(data_deg[,i]>median(data_deg[,i], na.rm = TRUE), "High", "Low")}

num_missing_values <- sum(is.na(data_deg))

identical(row.names(data_deg),row.names(data))
data_deg$OS.time <- data$OS.time
data_deg$OS <- data$OS

library(survival)
library(survminer)
library(future.apply)

packageVersion("survival")
#[1] ‘3.8.13’
packageVersion("tidyverse")
#[1] ‘2.0.0’
packageVersion("dplyr")
#[1] ‘1.2.1’
packageVersion("survminer")
#[1] ‘0.5.2’
packageVersion("future.apply")
#[1] ‘1.21.0’

R.version.string
#[1] "R version 4.6.1 (2026-06-24)"


colnames(data_deg) <- gsub("-", "_", colnames(data_deg))

covariates <- colnames(data_deg[,1:c(ncol(data_deg)-2)])
results <- data.frame(covariate = character(0),
                      beta = numeric(0),
                      HR.confint.lower=numeric(0),
                      HR.confint.upper=numeric(0),
                      wald.test = numeric(0),
                      p.value = numeric(0))
for (covariate in covariates) {
  tryCatch({
    formula <- as.formula(paste("Surv(OS.time, OS) ~", covariate))
    model <- coxph(formula, data_deg)
    summary <- summary(model)
    p.value <- signif(summary$wald["pvalue"], digits = 2)
    wald.test <- signif(summary$wald["test"], digits = 2)
    beta <- signif(summary$coef[1], digits = 2)
    HR.confint.lower <- signif(summary$conf.int[,"lower .95"], 2)
    HR.confint.upper <- signif(summary$conf.int[,"upper .95"], 2)
    results <- rbind(results, data.frame(covariate = covariate,
                                         beta = beta,
                                         HR.confint.lower=HR.confint.lower,
                                         HR.confint.upper=HR.confint.upper,
                                         wald.test= wald.test,
                                         p.value = p.value))},
    
    warning = function(w) {return('warning') },
    error = function(e) {return('error') }
  )
}
significant_gene <- filter(results,p.value<0.01)
write.csv(significant_gene, file = "unicox_train_med_p0.01.csv",row.names = F)
write.csv(results, file = "unicox_train_med.csv",row.names = F)

