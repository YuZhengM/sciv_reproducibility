library(Seurat)
library(Matrix)
library(tidyverse)
library(SummarizedExperiment)


base_path <- "/public/home/lcq/yuzhengmin/data/keti/scATAC/GSE174367/data/GSE174367_AD"
result_path <- "/public/home/lcq/yuzhengmin/data/keti/topic/comparison_result/scATAC/GSE174367"

# Load the scATAC-seq dataset
path <- paste0(base_path, "/meta")
data <- readMM(file = paste0(path, "/matrix.mtx"))
barcodes <- read.table(file = paste0(path, "/barcodes.tsv"), header = FALSE, sep = "\t", row.names = NULL)
peaks <- read.table(file =  paste0(path, "/peaks.bed"), header = FALSE, sep = "\t", row.names = NULL)

colnames(data) = barcodes$V1
rownames(data) = paste0(peaks$V1, ":", peaks$V2, "-", peaks$V3)
# Seurat
AD <- CreateSeuratObject(counts = data, assay = "ATAC", min.cells = 1)
metadata <- AD@meta.data
metadata$barcodes <- barcodes$V1

# anno
anno <- read.table(file = paste0(path, "/annotation.txt"), header = TRUE, sep = "\t", row.names = NULL)
new_metadata <- plyr::join(x = metadata, y = anno, by = "barcodes", type = "left", match = "first")
new_metadata$Celltype <- new_metadata$cell_type
AD@meta.data <- new_metadata

# save
saveRDS(AD, file = paste0(result_path, "/GSE174367_alzheimer_ATAC.rds"))
