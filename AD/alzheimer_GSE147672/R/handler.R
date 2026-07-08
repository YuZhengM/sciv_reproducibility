# Download files
# https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE147672

library(ArchR)
library(Matrix)
library(tidyverse)
library(SummarizedExperiment)
library(Seurat)

path <- "/public/home/lcq/rgzn/yuzhengmin/keti/topic/comparison_result/scATAC/GSE147672"
read_path <- paste0(path, "/Turner_2022_ATAC_NEW")

proj <- loadArchRProject(read_path)

# getAvailableMatrices(proj)

# get counts matrix
proj_PeakMatrix <- getMatrixFromProject(
  ArchRProj = proj,
  useMatrix = "PeakMatrix",
  threads = 1
)

# peak information
peaks = data.frame(rowRanges(proj_PeakMatrix))
# cell annotation information
cell_anno = data.frame(colData(proj_PeakMatrix))
cell_anno$barcodes = rownames(cell_anno)
# UMAP
UMAP <- data.frame(proj@embeddings$UMAP$df)
UMAP$barcodes = rownames(UMAP)
metadata <- plyr::join(x = cell_anno, y = UMAP, by = "barcodes", type = "left", match = "first")

# save cell information
write.table(metadata, file = paste0(read_path, "/cell_anno.txt"), sep="\t", row.names = F, col.names = T, quote = F)

# counts matrix
counts <- assay(proj_PeakMatrix)

colnames(counts) = metadata$barcodes
rownames(counts) = paste0(peaks$seqnames, ":", peaks$start, "-", peaks$end)
# Seurat
pbmc <- CreateSeuratObject(counts = counts, assay = "ATAC", min.cells = 1)
pbmc@meta.data <- metadata

# save
saveRDS(pbmc, file = paste0(path, "/coronary_artery_disease_ATAC.rds"))
