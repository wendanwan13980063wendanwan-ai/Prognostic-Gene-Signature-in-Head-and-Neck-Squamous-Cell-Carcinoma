

###DEGs of clusters

getwd()
setwd(dir = "/Users/wendw/Desktop/HNSCC/HNSC/Expressiondifference/clusters")
library(tidyverse)
library(future)
library(DESeq2)
packageVersion("DESeq2")
##[1] ‘1.52.0’

options(future.globals.maxSize = 1 * 1024^3) 

counts01A<- read.table("counts01A.txt",sep = "\t",row.name=1,check.names = F,stringsAsFactors = F,header = T)
cluster <- read.table("cluster.txt",sep = "\t",row.names = NULL,check.names = F,stringsAsFactors = F,header = F)
identical(cluster[,1],colnames(counts01A))
##True
table(cluster[,2])

cluster[,2] <- ifelse(cluster[,2]=="1","0","1")

table(cluster[,2])
class(cluster[,2])
cluster[,2] <- as.factor(cluster[,2] )
colnames(cluster) <- c("sample","group")

rownames(cluster) <- cluster$sample

stopifnot(
  identical(
    rownames(cluster),
    colnames(counts01A)
  )
)

# Create a DESeq2 data object
dds <- DESeqDataSetFromMatrix(
	countData = counts01A, 
	colData = cluster, 
	design = ~group)

# Perform differential expression analysis
dds <- DESeq(dds)

resultsNames(dds)

# Extract differential expression results
res <- results(dds)


resOrdered <- res[order(res$padj), ]


DEG <- as.data.frame(resOrdered)

write.table(DEG,"cluster_DEG_130vs384.txt",sep = "\t",row.names = T,col.names = NA,quote = F)



# Plotting ----------------------------------------------------------------------


DEG <- read.table("cluster_DEG_130vs384.txt",
                   sep = "\t",
                   check.names=FALSE,
                   header =T,
                   row.names = 1
                    )

logFC = 1
P.Value = 0.01

k1 <- (DEG$pvalue < P.Value) & (DEG$log2FoldChange < -logFC)
k2 <- (DEG$pvalue < P.Value) & (DEG$log2FoldChange > logFC)

DEG <- mutate(DEG, change = ifelse(k1, "down", ifelse(k2, "up", "stable")))
table(DEG$change)

# Volcano plot
p <- ggplot(data = DEG, 
            aes(x = log2FoldChange, 
                y = -log10(pvalue))) +
  geom_point(alpha = 0.7, 
  					 size = 1, 
             aes(color = change)) +
  ylab("-log10(Pvalue)")+
  scale_color_manual(values = c("blue4", "grey", "red3"))+
  geom_vline(xintercept = c(-logFC, logFC), lty = 4, col = "black", lwd = 0.8) +
  geom_hline(yintercept = -log10(P.Value), lty = 4, col = "black", lwd = 0.8) +
  theme_bw()

p

ggsave(
  filename = "Volcano.pdf",
  plot = p,
  width = 6,
  height = 5
)


# Filter genes --------------------------------------------------------------------

DEG <- read.table("cluster_DEG_130vs384.txt",sep = "\t",row.names = 1,check.names = F,stringsAsFactors = F,header = T)
DEG <- DEG %>% rownames_to_column("Gene")

# Select differentially expressed genes with fold change ≥ 2 and adjusted P value ≤ 0.05
significant_genes_p0.05 <- subset(DEG, abs(log2FoldChange) >= 1 & padj <= 0.05)

# Export differentially expressed genes
write.table(significant_genes_p0.05,"significant_genes_cluster_p0.05.txt",sep = "\t",
						row.names = F,
						col.names = T,
						quote = F)
