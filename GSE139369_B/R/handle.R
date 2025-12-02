library(Seurat)
library(Matrix)
library(tidyverse)

label <- "GSE139369_B"

input_path <- paste0("/public/home/lcq/rgzn/yuzhengmin/keti/topic/comparison_result/scATAC/GSE139369_B")
base_path <- paste0("/public/home/lcq/rgzn/yuzhengmin/keti/scATAC/GSE139369")
output_path <- paste0(base_path, "/data/", label, "/meta")
# https://github.com/GreenleafLab/10x-scATAC-2019
data <- readRDS(paste0(input_path, "/scATAC_Heme_B_Seurat.rds"))

if (!dir.exists(output_path)) {
  dir.create(output_path, recursive=TRUE)
}

# get counts matrix
counts <- data@assays$ATAC@counts

# output
writeMM(obj = counts, file=paste0(output_path, "/matrix.mtx"))

# cell type annotation
colData <- data@meta.data
anno_info <- data.frame(
  barcode=colData$Barcodes,
  barcodes=rownames(colData),
  UMAP1=colData$UMAP1,
  UMAP2=colData$UMAP2,
  cell_type=colData$Celltype
)

write.table(colData, file = paste0(base_path, "/GSE139369_B_metadata.txt"), sep = '\t', row.names=F, col.names=T, quote = F)
write.table(anno_info, file = paste0(output_path, "/annotation.txt"), sep = '\t', row.names=F, col.names=T, quote = F)

# get column information
write(x = rownames(colData), file = paste0(output_path, "/barcodes.tsv"))

# get row information
peaks <- data.frame(names=rownames(data))
peaks <- separate(data = peaks, col = names, into = c("chr", "start_end"), sep = ":", remove = T)
peaks <- separate(data = peaks, col = start_end, into = c("start", "end"), sep = "-", remove = T)
write.table(peaks, file = paste0(output_path, "/peaks.bed"), sep = '\t', row.names=F, col.names=F, quote = F)

# format seurat file
colnames(counts) = rownames(colData)
rownames(counts) = paste0(peaks$chr, ":", peaks$start, "-", peaks$end)
# Seurat
atac <- CreateSeuratObject(counts = counts, assay = "ATAC", min.cells = 1)
# anno
rownames(anno_info) <- anno_info$barcodes
atac@meta.data <- anno_info

# save
saveRDS(atac, file = paste0(base_path, "/GSE139369_B_ATAC.rds"))
