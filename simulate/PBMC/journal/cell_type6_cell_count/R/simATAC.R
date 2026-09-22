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

# scenario: number of cells simulated per cell type
cell_counts <- c(100, 500, 1000, 1500, 2000, 2500, 3000, 4000, 5000)

for (cell_type in cell_types) {

    message(paste0("Load & estimate.... cell_type: ", cell_type))

    label <- paste0("GSE139369_", cell_type)
    sim_label <- paste0("GSE139369_", cell_type, "_sim")

    # ---- Load the scATAC-seq dataset (once per cell type) ----
    path <- paste0(base_path, "/", label, "/meta")
    data <- readMM(file = paste0(path, "/matrix.mtx"))
    barcodes <- read.table(file = paste0(path, "/barcodes.tsv"), header = FALSE, sep = "\t", row.names = NULL)
    peaks <- read.table(file = paste0(path, "/peaks.bed"), header = FALSE, sep = "\t", row.names = NULL)
    colnames(data) <- barcodes$V1
    rownames(data) <- paste0(peaks$V1, ":", peaks$V2, "-", peaks$V3)

    # ---- simATAC estimate (once per cell type) ----
    object <- newsimATACCount()
    object <- simATACEstimate(as(data, "CsparseMatrix"))

    # ---- loop over cell-number scenarios ----
    for (n in cell_counts) {

        message(paste0("  Simulating.... cell_type: ", cell_type, ", nCells: ", n))

        n_path <- paste0(base_path, "/ncells_", n)
        sim_path <- paste0(n_path, "/", sim_label)
        sim_meta_path <- paste0(sim_path, "/meta")

        if (!dir.exists(sim_meta_path)) {
            dir.create(sim_meta_path, recursive = TRUE)
        }

        # write peaks (input peak set is identical across scenarios)
        peaks_out <- peaks
        colnames(peaks_out) <- c("chr", "start", "end")
        write.table(peaks_out, file = paste0(sim_path, "/peaks_sim.bed"),
                    sep = "\t", row.names = FALSE, col.names = TRUE, quote = FALSE)

        # simATAC simulate: no extra noise, vary nCells only
        sim <- simATACSimulate(
            object,
            nCells = n,
            noise.mean = 0, noise.sd = 0,
            species = genome,
            bin.coordinate.file = paste0(sim_path, "/peaks_sim.bed")
        )

        # output (rename to sim_counts to avoid shadowing the counts() function)
        sim_counts <- counts(sim)
        writeMM(obj = sim_counts, file = paste0(sim_meta_path, "/matrix.mtx"))

        # barcodes
        write(x = colnames(sim_counts), file = paste0(sim_meta_path, "/barcodes.tsv"))

        # peaks
        peaks_df <- data.frame(names = rownames(sim_counts)) %>%
            separate(names, into = c("chr", "start_end"), sep = ":", remove = TRUE) %>%
            separate(start_end, into = c("start", "end"), sep = "-", remove = TRUE)
        write.table(peaks_df, file = paste0(sim_meta_path, "/peaks.bed"),
                    sep = "\t", row.names = FALSE, col.names = FALSE, quote = FALSE)

        # annotation
        annotation <- data.frame(
            barcodes = colnames(sim_counts),
            cell_type = cell_type
        )
        write.table(annotation, file = paste0(sim_path, "/annotation.txt"),
                    sep = "\t", row.names = FALSE, col.names = TRUE, quote = FALSE)
    }
}
