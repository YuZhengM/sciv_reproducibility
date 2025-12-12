library(Seurat)
library(Matrix)
library(tidyverse)


for (label in c("adrenal", "cerebellum", "cerebrum", "eye", "heart", "intestine", "kidney", "liver", "lung", "muscle",
                "pancreas", "placenta", "spleen", "stomach", "thymus")) {

  base_path <- paste0("/public/home/lcq/rgzn/yuzhengmin/keti/scATAC/33184180/data/", label)
  path <- "/public/home/lcq/rgzn/yuzhengmin/keti/topic/comparison_result/scATAC/33184180"

  output_path <- paste0(base_path, "/meta")

  if (!dir.exists(output_path)) {
    dir.create(output_path, recursive=TRUE)
  }

  data <- readRDS(paste0(path, "/", label, "_peak_matrix.RDS"))

  # output
  writeMM(obj = data, file=paste0(output_path, "/matrix.mtx"))

  # get column information
  write(x = colnames(data), file = paste0(output_path, "/barcodes.tsv"))

  # get row information
  peaks <- data.frame(names=rownames(data))
  peaks <- separate(data = peaks, col = names, into = c("chr", "start", "end"), sep = "-", remove = T)
  write.table(peaks, file = paste0(output_path, "/peaks.bed"), sep = '\t', row.names=F, col.names=F, quote = F)

}
