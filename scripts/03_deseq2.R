#Differential gene expression using DESeq2

BiocManager::install("DESeq2")
install.packages("ggplot2")
library(DESeq2)
library(ggplot2)

count_matrix <- readRDS(
  "data/processed/count_matrix.rds"
)
sample_info <- readRDS(
  "data/processed/sample_info.rds"
)
#Construct the DESeqDataSet object 
levels(sample_info$condition) <- c("old", "young", "Alzheimers")
dds <-DESeqDataSetFromMatrix(
  countData = count_matrix,
  colData = sample_info,
  design = ~ condition
)


