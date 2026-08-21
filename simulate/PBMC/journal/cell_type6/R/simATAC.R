# Install simATAC R package (R >= 3.5.0)
# library(devtools)
# install.packages("https://cran.r-project.org/src/contrib/Archive/imguR/imguR_1.0.3.tar.gz", repos = NULL, type = "source")
# install_github("bowang-lab/simATAC")

library(simATAC)
library(Matrix)
library(SingleCellExperiment)
library(tidyverse)

# set information
genome <- "hg19"
# base_path <- "/public/home/lcq/yuzhengmin/data/keti/scATAC/GSE139369/simulate_6"
# base_path <- "/root/private_data/keti/scATAC/GSE139369/simulate_6"
base_path <- "/work/home/ac1dyrvmyl/keti/scATAC/GSE139369/simulate_6"
cell_types <- c('Mono', 'Ery', 'CD4', 'CD8', 'B', 'NK')
cell_count <- c(1500, 500, 2000, 900, 800, 300)

noises <- c(0:9) / 10

for (noise in noises) {

    noise_path <- paste0(base_path, "/noise_", noise)

    for (cell_type in cell_types) {

      message(paste0("Start.... noise: ", noise, ", cell_type: ", cell_type))

      label <- paste0("GSE139369_", cell_type)
      sim_label <- paste0("GSE139369_", cell_type, "_sim")

      # set path
      sim_path <- paste0(noise_path, "/", sim_label)
      sim_meta_path <- paste0(sim_path, "/meta")

      if (!dir.exists(sim_meta_path)) {
        dir.create(sim_meta_path, recursive=TRUE)
      }

      # Load the scATAC-seq dataset
      path <- paste0(base_path, "/", label, "/meta")
      data <- readMM(file = paste0(path, "/matrix.mtx"))
      barcodes <- read.table(file = paste0(path, "/barcodes.tsv"), header = FALSE, sep = "\t", row.names = NULL)
      peaks <- read.table(file =  paste0(path, "/peaks.bed"), header = FALSE, sep = "\t", row.names = NULL)
      # set row/col names
      colnames(data) <- barcodes$V1
      rownames(data) <- paste0(peaks$V1, ":", peaks$V2, "-", peaks$V3)
      # write peaks
      colnames(peaks) = c("chr", "start", "end")
      write.table(peaks, file = paste0(sim_path, "/peaks_sim.bed"), sep = "\t", row.names = F, col.names = T, quote = F)

      # simATAC
      object <- newsimATACCount()
      object <- simATACEstimate(as(data, "CsparseMatrix"))
      sim <- simATACSimulate(
        object,
        nCells = cell_count[match(cell_type, cell_types)],
        noise.mean = -noise, noise.sd = noise,
        species = genome,
        bin.coordinate.file = paste0(sim_path, "/peaks_sim.bed")
      )

      # output
      counts <- counts(sim)
      writeMM(obj = counts, file=paste0(sim_meta_path, "/matrix.mtx"))

      # get column information
      write(x = colnames(counts), file = paste0(sim_meta_path, "/barcodes.tsv"))

      # get row information
      peaks <- data.frame(names=rownames(counts))
      peaks <- separate(data = peaks, col = names, into = c("chr", "start_end"), sep = ":", remove = T)
      peaks <- separate(data = peaks, col = start_end, into = c("start", "end"), sep = "-", remove = T)
      write.table(peaks, file = paste0(sim_meta_path, "/peaks.bed"), sep = '\t', row.names=F, col.names=F, quote = F)

      # annotation
      annotation <- data.frame(
        barcodes=colnames(counts),
        cell_type=cell_type
      )

      write.table(annotation, file = paste0(sim_path, "/annotation.txt"), sep = '\t', row.names=F, col.names=T, quote = F)

    }

}
