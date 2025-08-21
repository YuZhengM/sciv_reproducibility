library(Seurat)
library(Matrix)
library(tidyverse)
library(SummarizedExperiment)


base_path <- "/public/home/ac1dyrvmyl/keti/scATAC/GSE184462/data"

part_names <- c("Adipose_Omentum", "Body_of_Pancreas", "Breast", "Ductless_gland", "Heart", "Liver", "Lower_Gastrointestinal_Tract", "Lower_Limb_Functional_Unit", "Lung", "Reproductive_System", "Skin", "Upper_Gastrointestinal_Tract")

result_path <- "/public/home/ac1dyrvmyl/keti/topic/comparison_result/scATAC/GSE184462"

for (part_name in part_names) {

    folder_path <- paste0(base_path, "/", part_name)

    # Load the scATAC-seq dataset
    path <- paste0(folder_path, "/meta")
    data <- readMM(file = paste0(path, "/matrix.mtx"))
    barcodes <- read.table(file = paste0(path, "/barcodes.tsv"), header = FALSE, sep = "\t", row.names = NULL)
    peaks <- read.table(file =  paste0(path, "/peaks.bed"), header = FALSE, sep = "\t", row.names = NULL)

    colnames(data) = barcodes$V1
    rownames(data) = paste0(peaks$V1, ":", peaks$V2, "-", peaks$V3)
    # Seurat
    sc_atac <- CreateSeuratObject(counts = data, assay = "ATAC", min.cells = floor(0.005 * ncol(data)))
    metadata <- sc_atac@meta.data
    metadata$barcodes <- barcodes$V1

    # anno
    anno <- read.table(file = paste0(path, "/annotation.txt"), header = TRUE, sep = "\t", row.names = NULL)
    new_metadata <- plyr::join(x = metadata, y = anno, by = "barcodes", type = "left", match = "first")
#     new_metadata$Celltype <- new_metadata$cell_type
    new_metadata$Celltype <- new_metadata[["cell.type"]]
    sc_atac@meta.data <- new_metadata

    # save
    saveRDS(sc_atac, file = paste0(result_path, "/", part_name, "_ATAC.rds"))

}
