library(Seurat)
library(Matrix)
library(tidyverse)


path <- "/public/home/lcq/rgzn/yuzhengmin/keti/topic/comparison_result/scATAC/GSE147672"

output_path <- paste0(path, "/meta")
data <- readRDS(paste0(path, "/GSE147672_200324_Brain_scATAC_SummarizedExperiment_forGEO.rds"))

if (!dir.exists(output_path)) {
  dir.create(output_path, recursive=TRUE)
}

# get counts matrix
counts <- data@assays$data$counts

# output
writeMM(obj = counts, file=paste0(output_path, "/matrix.mtx"))

# get column information
write(x = colnames(counts), file = paste0(output_path, "/barcodes.tsv"))

# get row information
peaks <- data.frame(names=rownames(data))
peaks <- separate(data = peaks, col = names, into = c("chr", "start", "end"), sep = "_", remove = T)
write.table(peaks, file = paste0(output_path, "/peaks.bed"), sep = '\t', row.names=F, col.names=F, quote = F)
