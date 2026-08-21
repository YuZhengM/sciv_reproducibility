# Load Package
library(BiocParallel)
library(chromVAR)
library(motifmatchr)
library(BSgenome.Hsapiens.UCSC.hg38)
library(BSgenome.Hsapiens.UCSC.hg19)
library(SparseArray)
library(SummarizedExperiment)
library(Matrix)
library(ggplot2)
library(JASPAR2016)
library(TFBSTools)
library(tidyverse)

register(MulticoreParam(16)) # Use 16 cores

# set information
genome <- "hg19"
label <- "GSE139369_B"

# set path
set_path <- "/public/home/lcq/yuzhengmin/data/keti/scATAC/GSE139369"
setwd(set_path)

data = readRDS(paste0(label, "_ATAC.rds"))

# Load the scATAC-seq dataset
counts <- data@assays$ATAC@counts
cell_anno <- data@meta.data
peaks <- data.frame(names=rownames(counts))
peaks <- separate(data = peaks, col = names, into = c("chr", "start_end"), sep = ":", remove = T)
peaks <- separate(data = peaks, col = start_end, into = c("start", "end"), sep = "-", remove = T)
peaks$start <- as.numeric(as.character(peaks$start))
peaks$end <- as.numeric(as.character(peaks$end))
# counts
counts_se <- SummarizedExperiment(
  assays = list(counts = counts),
  rowRanges = GRanges(
    seqnames = peaks$chr,
    ranges = IRanges(start = peaks$start, end = peaks$end)
  ),
  colData = cell_anno
)

### Using counts ------------------------------------------
if (genome == "hg19") {
    genome_packages = BSgenome.Hsapiens.UCSC.hg19
} else {
    genome_packages = BSgenome.Hsapiens.UCSC.hg38
}

counts_GCBias <- addGCBias(counts_se, genome = genome_packages)
# sample_depths <- colSums(assay(counts_GCBias, "counts"))
# counts_GCBias$depth <- sample_depths
# counts_filtered <- filterSamples(counts_GCBias, min_in_peaks = 0.15)
counts_filtered <- filterPeaks(counts_GCBias)
motifs <- getJasparMotifs()
motif_ix <- matchMotifs(motifs, counts_filtered, genome = genome_packages)

# computing deviations
dev <- computeDeviations(object = counts_GCBias, annotations = motif_ix)
dev_row_data = rowData(dev)
dev_row_data$motif = rownames(rowData(dev))
write.table(dev_row_data, file=paste0(label, '_chromVAR_activities_row.txt'), sep="\t", row.names = F, col.names = T, quote = F)
write.table(colData(dev), file=paste0(label, '_chromVAR_activities_col.txt'), sep="\t", row.names = F, col.names = T, quote = F)
write.table(data.frame(dev@assays@data$z), file=paste0(label, '_chromVAR_activities_data.txt'), sep="\t", row.names = T, col.names = T, quote = F)
write.table(data.frame(dev@assays@data$deviations), file=paste0(label, '_chromVAR_activities_deviations_data.txt'), sep="\t", row.names = T, col.names = T, quote = F)
