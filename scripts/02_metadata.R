#install+load packages
install.packages("BiocManager")
BiocManager::install(c(
  "GEOquery",
  "DESeq2",
  "apeglm",
  "EnhancedVolcano",
  "ComplexHeatmap",
  "clusterProfiler",
  "org.Hs.eg.db",
  "fgsea",
  "tximport",
  "rtracklayer"
))
install.packages(c(
  "tidyverse",
  "pheatmap",
  "msigdbr",
  "matrixStats"
))

library(GEOquery)
library(tidyverse)
#Load the data 
count_matrix <- read.delim(
  "data/processed/GSE153873_counts.txt.gz",
  row.names = 1,
  check.names = FALSE
)
count_matrix <- as.matrix(count_matrix)

#Perform basic quality checks
sum(is.na(count_matrix))
sum(count_matrix < 0)
anyDuplicated(colnames(count_matrix))
summary(colSums(count_matrix))
stopifnot(
  is.numeric(count_matrix),
  all(is.finite(count_matrix)),
  all(count_matrix >= 0),
  all(count_matrix == round(count_matrix))
)

#Download sample metadata
gse <- getGEO(
  "GSE153873",
  GSEMatrix = TRUE
)
class(gse)
library(SummarizedExperiment)
se <- gse[[1]]
meta <- as.data.frame(colData(se))
class(meta)
View(meta)


table(meta[["disease.state.ch1"]])

 #create sample info data frame
sample_info <-  data.frame(
  geo_id = rownames(meta),
  sample = meta$title,
  condition = meta[["disease.state.ch1"]],
  tissue = meta[["tissue.ch1"]]
)

unique(sample_info$condition)
sample_info$condition <- factor(
  sample_info$condition,
  levels = c("old", "young", "Alzheimer's disease")
)
#matching metadata to expression data 
colnames(count_matrix)
sample_info$sample 
setequal(colnames(count_matrix),sample_info$sample)
idx <- match(
colnames(count_matrix),
sample_info$sample
)
idx  
anyNA(idx)  
sample_info <- sample_info[idx, , drop = FALSE]
identical(
  colnames(count_matrix),
  sample_info$sample
)
#assign stable sample identifiers 

rownames(sample_info) <- colnames(count_matrix)
head(sample_info)
identical(
  rownames(sample_info),
  colnames(count_matrix)
)
saveRDS(count_matrix, "data/processed/count_matrix.rds")
saveRDS(sample_info, "data/processed/sample_info.rds")
