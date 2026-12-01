


## Consensus clustering
## KM curve of clusters
## GSVA analysis of clusters
## GO and KEGG of clusters

getwd()

setwd(dir = "/Users/wendw/Desktop/HNSCC/HNSC_2/cluster/")

data<- read.table("HNSC_tpms01A_survival.txt",sep = "\t",row.names = 1,check.names = F,stringsAsFactors = F,header = T)
gene<-read.csv("44 writers.csv",sep=",",header=T, row.names=NULL,encoding="UTF-8")
cluster <- data[,gene[,1]]
cluster <- data.matrix(t(cluster))
#Check gene matching
genes <- unique(as.character(gene[, 1]))

matched_genes <- intersect(genes, colnames(data))
missing_genes <- setdiff(genes, colnames(data))

cat("Original number of genes:", length(genes), "\n")
#Original number of genes: 44 
cat("Number of matched genes:", length(matched_genes), "\n")
#Number of matched genes: 44 
cat("Number of deleted genes:", length(missing_genes), "\n")

print(missing_genes)

library(ConsensusClusterPlus)
maxK=10
title="44"  #Unsupervised clustering output files are saved in a newly created result folder under the working directory
results <-  ConsensusClusterPlus(
	cluster, #Input matrix
  maxK=maxK,  # Maximum number of clusters
  reps=100,  # Number of resampling iterations
  pItem=0.8,  # Resample 80% of samples in each iteration
  pFeature=1,  # Use 100% of genes in each resampling iteration
  title=title,  # Title
  clusterAlg="km",  # Clustering algorithm options include "hc", "km", and "pam"
  distance="euclidean",  # Distance metric
  seed=123456,  # Set the random seed
  plot="pdf",
	writeTable=TRUE)  
#For distance="pearson", clusterAlg can be pam or hc; for distance="euclidean", clusterAlg="km".


# ==========================================
# Determine the optimal K using the PAC method
# ==========================================

Kvec <- 2:maxK

# Define the ambiguous consensus interval
x1 <- 0.1
x2 <- 0.9

PAC <- rep(NA_real_, length(Kvec))

names(PAC) <- paste0("K=", Kvec)

# Calculate PAC for each K
for (i in Kvec) {
  
  M <- results[[i]]$consensusMatrix
  
  Fn <- ecdf(M[lower.tri(M)])
  
  PAC[i - 1] <- Fn(x2) - Fn(x1)
}

# Display PAC values
print(PAC)

# Identify the optimal K
optK <- Kvec[which.min(PAC)]

cat("Optimal K:", optK, "\n")

# Display the optimal number of clusters
print(optK)

# Extract the optimal clustering assignments
optimal_cluster <- results[[optK]]$consensusClass

# Display the sample size of each cluster
print(table(optimal_cluster))

# Display the total sample size
print(length(optimal_cluster))

# Inspect the first six samples
head(optimal_cluster)

print(optK)
#[1] 2

table(optimal_cluster)
#1   2
#384 130


# Create a summary table
PAC_result <- data.frame(
  K = Kvec,
  PAC = as.numeric(PAC)
)

print(PAC_result)

# Save PAC results
write.csv(
  PAC_result,
  "Consensus_clustering_PAC_results.csv",
  row.names = FALSE
)
library(ggplot2)

p_PAC <- ggplot(
  PAC_result,
  aes(x = K, y = PAC)
) +
  geom_line(
    linewidth = 0.8,
    color = "black"
  ) +
  geom_point(
    size = 3,
    color = "#00529B"
  ) +
  geom_point(
    data = subset(PAC_result, K == optK),
    color = "#FF2020",
    size = 4
  ) +
  geom_vline(
    xintercept = optK,
    linetype = "dashed",
    color = "#FF2020"
  ) +
  scale_x_continuous(
    breaks = Kvec
  ) +
  labs(
    x = "Number of clusters (K)",
    y = "PAC",
    title = paste0("Optimal K = ", optK)
  ) +
  theme_classic(base_size = 14)

print(p_PAC)

ggsave(
  filename = "Consensus_clustering_PAC.pdf",
  plot = p_PAC,
  width = 6,
  height = 5
)
#Select the optimal number of clusters k using the PAC algorithm
Kvec = 2:maxK
x1 = 0.1; x2 = 0.9 # threshold defining the intermediate sub-interval
PAC = rep(NA,length(Kvec)) 
names(PAC) = paste("K=",Kvec,sep="") # from 2 to maxK
for(i in Kvec){
  M = results[[i]]$consensusMatrix
  Fn = ecdf(M[lower.tri(M)])
  PAC[i-1] = Fn(x2) - Fn(x1)
}   

# Optimal k
optK = Kvec[which.min(PAC)]
print(optK)

#Extract and save clustering results for the specified k; use the optimal k by default (assigned to clusterNum), which can be adjusted as needed
clusterNum=optK        
cluster=results[[clusterNum]][["consensusClass"]]
write.csv(cluster, "cluster.csv", row.names = TRUE)



##KM curve of clusters

cluster<-read.csv("cluster.csv",sep=",",header=T, row.names=1,encoding="UTF-8")
data <- read.table("HNSC_tpms01A_survival.txt",sep = "\t",row.names = 1,check.names = F,stringsAsFactors = F,header = T)

data <- data[rownames(cluster),]
identical(rownames(cluster),rownames(data))
data$group <- cluster[,1]
class(data$group)
data$group <- as.factor(data$group)
data$OS.time <- data$OS.time/365

library(survival)
library(survminer)

fit<- survfit(Surv(OS.time, OS)~ group, # Create a survival object
              data = data )# Source dataset
fit # Inspect the fitted survival curve

surv_plot =ggsurvplot(
  fit, # Fitted survival object
  data = data, # Specify the source dataset
  surv.median.line = "hv",# Add median survival lines
  conf.int = F,# Add confidence intervals    
  
  risk.table = T,# Add the risk table  
  tables.height = 0.28,# Height of all survival tables below the plot, between 0 and 1
  tables.col="strata",
  
  censor=TRUE ,# Logical value; defaults to TRUE to display censoring marks.
  censor.shape="|",# Numeric or character value specifying censoring mark shape; default is "+" (3), with "|" (124) as an alternative.
  censor.size=4,# Specify the size of censoring marks; default is 4.5.
  
  pval = T, # Display the P value; set to TRUE to calculate it
  pval.method=T,# Whether to display the statistical method used to calculate the P value
  palette = "lancet",
  xlab = "Years", # Specify the x-axis label
  xlim = c(0,10),# Specify the x-axis range
  break.x.by = 2, # Set the x-axis tick interval
  ylab = "Overall Survival", # Specify the y-axis label
  ylim = c(0,1),# Specify the y-axis range
  surv.scale="percent",
  
  legend = "top",
  legend.title = "", 
  legend.labs = c("cluster A", "cluster B"), # Specify group labels in the legend
  title="",# Plot title
  axes.offset=TRUE #Whether the survival plot axes start at the origin.
)

surv_plot$plot <- surv_plot$plot + theme(legend.text = element_text(size = 15))#Set the legend font size

pdf("KM_clusters.pdf",width=5,height=5,)
surv_plot
dev.off()

###GSVA analysis of clusters

setwd(dir = "/Users/wendw/Desktop/HNSCC/HNSC_2/GSVA/")

library(org.Hs.eg.db) #The org.Hs.eg.db package provides gene annotations and converts IDs between databases
library(clusterProfiler)
library(tidyverse)
library(GSVA)
packageVersion("GSVA")
#[1] 2.6.15
library(limma)
packageVersion("limma")
#[1] 3.68.5
library(pheatmap)
packageVersion("pheatmap")
#[1] 1.0.13

library(stringr)
library(RColorBrewer)

msigdb_GMTs <- "msigdb_v7.0_GMTs"
msigdb <- "c5.mf.v7.0.symbols.gmt"    

#Read the GMT file specified above
kegmt <- read.gmt(file.path(msigdb_GMTs,msigdb))
kegmt <- split(kegmt$gene, kegmt$term)
tpms<- read.table("HNSC_tpms01A_survival.txt",sep = "\t",row.names = 1,check.names = F,stringsAsFactors = F,header = T)
tpms <- tpms[,c(1:17298)]
tpms <- log2(tpms+1)
gsva <- t(tpms)


#Create a parameter object
params <- gsvaParam(as.matrix(gsva), 
                    kegmt, 
                    minSize = 1, 
                    maxSize = Inf, 
                    kcdf = "Gaussian", 
                    tau = 1, 
                    maxDiff = TRUE, 
                    absRanking = FALSE)
#Perform GSVA analysis
gsva_result <- gsva(params, 
                    verbose = TRUE, 
                    BPPARAM = BiocParallel::SerialParam(progressbar = TRUE))


rownames(gsva_result) <- sub("^...", "", rownames(gsva_result))



cluster <- read.table("cluster.txt",
                      sep = "\t",
                      row.names =1,
                      check.names = F,
                      stringsAsFactors = F,
                      header = F)
identical(colnames(gsva_result),rownames(cluster))

cluster[,1] <- ifelse(cluster[,1]=="1","clusterA","clusterB")
table(cluster)
class(cluster[,1])
cluster[,1] <- as.factor(cluster[,1] )
colnames(cluster) <- c("group")
cluster <- as.matrix(cluster)

design <- model.matrix(~0 + factor(cluster))
colnames(design) = levels(factor(cluster))
rownames(design) = colnames(gsva_result)
contrast.matrix <- makeContrasts("clusterA-clusterB",levels = design)

fit <- lmFit(gsva_result, design)
fit2 <- contrasts.fit(fit, contrast.matrix)
fit2 <- eBayes(fit2)

tempOutput <- topTable(fit2, coef=1, n=Inf)# Obtain differential expression results
colnames(tempOutput)
nrDEG <- na.omit(tempOutput) 
nrDEG_sig <- nrDEG[nrDEG$adj.P.Val<0.001,]

xianzhu <- arrange(nrDEG_sig, desc(abs(logFC)))
xianzhu <- xianzhu[c(1:20),]



###Heatmap

data <- gsva_result[match(rownames(xianzhu),rownames(gsva_result)),]
cluster <- as.data.frame(cluster)
shunxu <- arrange(cluster, group)
data <- data[,row.names(shunxu)]
identical(row.names(shunxu),colnames(data))


replace_nth_underscore <- function(name, n) {
  parts <- unlist(strsplit(name, "_"))  # Split by underscores
  if (length(parts) >= n) {
    parts[n] <- "\n"  # Replace the nth component with a newline character
    return(paste(parts, collapse = "_"))  # Join the components again
  } else {
    return(name)  # Return the original name
  }
}

# Apply the function to replace the fifth underscore in row names
rownames(data)<- sapply(rownames(data), replace_nth_underscore, n = 7)

p <- pheatmap(data, 
              #annotation_row,#Parameter for adding row annotations
              annotation_col = shunxu,#Add column annotations
              cluster_cols = F,#Whether to cluster columns
              cluster_rows=T,#Whether to cluster rows
              show_colnames = F,#Whether to display column names
              show_rownames=T,#Whether to display row names
              fontsize_row = 8,#Font size of row names
              #fontsize_col,#Font size of column names
              # height = 7,#Heatmap height
              # width=20,#Heatmap width
              color = rev(brewer.pal(11,"RdYlBu")),
              legend=T,
              scale = "none"#Specify whether to scale rows or columns: "row", "column", or "none".
)
ggsave( p, filename = "gsva.pdf", width =10, height =6 )

##GO and KEGG of clusters
setwd(dir = "/Users/wendw/Desktop/HNSCC/HNSC_2/GO/")
library(tidyverse)
library(org.Hs.eg.db)
library(clusterProfiler)
library(DOSE)
library(ggplot2)
library(RColorBrewer)

data <- read.table("cluster_DEG_130vs384.txt",sep = "\t",row.names =1,check.names = F,stringsAsFactors = F,header = T)
data <- rownames_to_column(data,"SYMBOL")
genelist <- bitr(data[,1], fromType="SYMBOL",
                 toType="ENTREZID", OrgDb='org.Hs.eg.db')
data <- inner_join(data,genelist,by="SYMBOL")
dim(data)


DEG <- subset(data, padj <= 0.05)
DEG= DEG %>% subset(log2FoldChange>0)

# GO ----------------------------------------------------------------------
ego <- enrichGO(gene = DEG$ENTREZID,#Entrez IDs of genes to be analyzed
                OrgDb = org.Hs.eg.db, #Human gene annotation database
                ont = "all",#Select the enrichment ontology: BP, MF, CC, or all
                pAdjustMethod = "fdr",# Specify the multiple-testing correction method: "holm", "hochberg", "hommel", "bonferroni", "BH", "BY", "fdr", "none"
                minGSSize = 10,#Minimum gene set size for testing
                maxGSSize=500,#Maximum gene set size for testing
                pvalueCutoff =0.05,#Set the P-value cutoff 
                qvalueCutoff =0.2,#Set the q-value cutoff (FDR-adjusted P value)
                readable = TRUE # Whether to convert gene IDs to gene symbols
)

ego_res <- ego@result


p=dotplot(ego ,
          showCategory = 6,
          split="ONTOLOGY",
          orderBy = "GeneRatio") + 
  facet_grid(ONTOLOGY~., scale='free')

ggsave( p, filename = "GO_clusters.pdf", width = 6, height = 8 )


# KEGG --------------------------------------------------------------------
kk <- enrichKEGG(gene= DEG$ENTREZID, 
                 keyType = "kegg",
                 organism     = 'hsa',
                 pAdjustMethod = "fdr", # Specify the multiple-testing correction method; options include "holm", "hochberg", "hommel", "bonferroni", "BH", "BY", "fdr", "none"
                 pvalueCutoff = 0.05, #Default: 0.05
                 qvalueCutoff =0.2    #Default: 0.2
)
kk_res <- kk@result

p=dotplot(kk, showCategory = 10,orderBy = "GeneRatio")

ggsave( p, filename = "KEGG_clusters.pdf", width = 6, height = 6 )

