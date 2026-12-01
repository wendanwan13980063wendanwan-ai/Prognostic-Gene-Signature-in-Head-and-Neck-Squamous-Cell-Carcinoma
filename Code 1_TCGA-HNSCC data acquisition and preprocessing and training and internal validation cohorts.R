
#  Code1
## TCGA-HNSCC data acquisition and preprocessing 
## Delete < 50% gene expression 
## Separate 514 patients into training and internal validation set (1:1)


setwd(dir = "/Users/wendw/Desktop/HNSCC/HNSC_2/TCGAdata/")

library(tidyverse)
library(TCGAbiolinks)
project <- getGDCprojects()$project_id
project <- project[grep("TCGA-",project)]
project
cancer_type = "TCGA-HNSC"  

expquery <- GDCquery(project = cancer_type,
                     data.category = "Transcriptome Profiling",
                     data.type = "Gene Expression Quantification",
                     workflow.type = "STAR - Counts"
)

#Download data; directory specifies the download location
GDCdownload(expquery,directory = "GDCdata")

expquery2 <- GDCprepare(expquery,directory = "GDCdata",summarizedExperiment = T)

#save(expquery2,file = "luad.rda") # Save in RDA format

#Extract counts; the following three lines do not require detailed understanding (TPM)
counts <- expquery2@assays@data@listData[["unstranded"]]
colnames(counts) <- expquery2@colData@rownames
rownames(counts) <- expquery2@rowRanges@ranges@NAMES


load("gene_annotation_2022.rda")#Load the gene annotation file

counts <- counts %>% 
  as.data.frame() %>% 
  rownames_to_column("ENSEMBL") %>% 
  inner_join(gene_annotation_2022,"ENSEMBL") %>% 
  .[!duplicated(.$symbol),]

rownames(counts) <- NULL#Reset row names to NULL
counts <- counts %>% column_to_rownames("symbol") 

#Retain mRNA 
table(counts$type)
counts <- counts[counts$type == "protein_coding",]
counts <- counts[,-c(1,ncol(counts))]

colnames(counts) <- substring(colnames(counts),1,16)
counts <- counts[,!duplicated(colnames(counts))]
table(substring(colnames(counts),14,16))

# Retain 01A samples
counts01A <- counts[,substring(colnames(counts),14,16) == c("01A")]
# Retain 11A samples
counts11A <- counts[,substring(colnames(counts),14,16) == c("11A")]

tpm <- expquery2@assays@data@listData[["tpm_unstrand"]]
colnames(tpm) <- expquery2@colData@rownames
rownames(tpm) <- expquery2@rowRanges@ranges@NAMES
tpm <- tpm %>% 
  as.data.frame() %>% 
  rownames_to_column("ENSEMBL") %>% 
  inner_join(gene_annotation_2022,"ENSEMBL") %>% 
  .[!duplicated(.$symbol),]
rownames(tpm) <- NULL
tpm <- tpm %>% column_to_rownames("symbol") 

# Retain mRNA 
tpm <- tpm[tpm$type == "protein_coding",]
tpm <- tpm[,-c(1,ncol(tpm))]


colnames(tpm) <- substring(colnames(tpm),1,16)
tpm <- tpm[,!duplicated(colnames(tpm))]
# Retain 01A samples  
tpm01A <- tpm[,substring(colnames(tpm),14,16) == c("01A")]
# Retain 11A samples
tpm11A <- tpm[,substring(colnames(tpm),14,16) == c("11A")]

identical(rownames(counts01A),rownames(counts11A))
identical(rownames(tpm01A),rownames(tpm11A))
identical(rownames(counts01A),rownames(tpm01A))
identical(colnames(counts01A),colnames(tpm01A))
identical(colnames(counts11A),colnames(tpm11A))

#Save counts and TPM data
write.table(counts01A,"counts01A.txt",sep = "\t",row.names = T,col.names = NA,quote = F)
write.table(counts11A,"counts11A.txt",sep = "\t",row.names = T,col.names = NA,quote = F)
write.table(tpm01A,"tpm01A.txt",sep = "\t",row.names = T,col.names = NA,quote = F)
write.table(tpm11A,"tpm11A.txt",sep = "\t",row.names = T,col.names = NA,quote = F)

counts <- cbind(counts01A,counts11A)
tpm <- cbind(tpm01A,tpm11A)
write.table(counts,"counts.txt",sep = "\t",row.names = T,col.names = NA,quote = F)
write.table(tpm,"tpm.txt",sep = "\t",row.names = T,col.names = NA,quote = F)


####tpm_log2####
range(tpm)
range(tpm01A)
range(tpm11A)
tpm_log2 <- log2(tpm+1)#Log2 transformation: why add 1?
range(tpm_log2)
tpm01A_log2 <- log2(tpm01A+1)
range(tpm01A_log2)
tpm11A_log2 <- log2(tpm11A+1)
range(tpm11A_log2)
#Save log2-transformed data
write.table(tpm_log2,"tpm_log2.txt",sep = "\t",row.names = T,col.names = NA,quote = F)
write.table(tpm01A_log2,"tpm01A_log2.txt",sep = "\t",row.names = T,col.names = NA,quote = F)
write.table(tpm11A_log2,"tpm11A_log2.txt",sep = "\t",row.names = T,col.names = NA,quote = F)
#Expression profile preprocessing completed

###TGCAHNSC_deleted_genes_less_than_50%expression
library(tidyverse)
data <- read.table("HNSC_tpms01A_survival.txt",sep = "\t",row.names = 1,check.names = F,stringsAsFactors = F,header = T)

# Calculate the proportion of values greater than zero in each column
zero_percentage <- as.data.frame(colMeans(data>0))

# Set the threshold to 50%
threshold <-0.5 

# Select the columns to retain
selected_columns <- data[, zero_percentage >= 0.5]

zero_percentage <- mean(data[["AL391628.1"]] == 0)
selected_columns$OS <- data$OS
write.table(selected_columns,"HNSC_tpms01A_survival.txt",sep = "\t",row.names = T,col.names = NA,quote = F)



##Grouping into training and internal validation groups 1:1
tpms <- read.table("HNSC_tpms01A_survival.txt",sep = "\t",row.names = 1,check.names = F,stringsAsFactors = F,header = T)
data <-tpms[,1:c(ncol(tpms)-2)] 
set.seed(12345)
index <-  sort(sample(nrow(data), nrow(data)*.5))
train <- data[index,]
test <-  data[-index,]

train <- tpms[rownames(train),]
test <-  tpms[rownames(test),]

write.table(train,"train.txt",sep = "\t",row.names = T,col.names = NA,quote = F)
write.table(test,"test.txt",sep = "\t",row.names = T,col.names = NA,quote = F)



