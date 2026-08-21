library(ArchR)
library(tidyverse)
library(BSgenome.Hsapiens.UCSC.hg19)
library(BSgenome.Hsapiens.UCSC.hg38)

addArchRGenome("hg19")
addArchRThreads(threads = 8)

label <- "GSE129785_TME"

# path
# path <- "/public/home/lcq/yuzhengmin/data/keti/topic/comparison_result/scATAC/GSE129785/ArchR"
path <- "/mnt/h/keti/topic/comparison_result/scATAC/GSE129785/ArchR"
setwd(path)

# fragments file
inputFiles <- c(paste0(path, "/GSE129785_TME_symbol_fragments.tsv.gz"))
names(inputFiles) <- label

ArrowFiles <- createArrowFiles(
  inputFiles = inputFiles,
  sampleNames = names(inputFiles),
  filterTSS = 4, #Dont set this too high because you can always increase later
  filterFrags = 1000,
  addTileMat = TRUE,
  addGeneScoreMat = TRUE
)

# Doublet scores
doubletScores <- addDoubletScores(
  input = ArrowFiles,
  k = 10, #Refers to how many cells near a "pseudo-doublet" to count.
  knnMethod = "UMAP", #Refers to the embedding to use for nearest neighbor search with doublet projection.
  LSIMethod = 1
)

# Project
proj_info <- ArchRProject(
  ArrowFiles = ArrowFiles,
  outputDirectory = label,
  copyArrows = TRUE
)

saveArchRProject(ArchRProj = proj_info, outputDirectory = label, load = FALSE)
# proj_info <- loadArchRProject(label)

# Remove doublets
proj_info <- filterDoublets(proj_info)

# Dimension reduction
proj_info <- addIterativeLSI(
  ArchRProj = proj_info,
  useMatrix = "TileMatrix",
  name = "IterativeLSI",
  iterations = 2,
  clusterParams = list(
    resolution = c(0.2),
    sampleCells = 10000,
    n.start = 10
  ),
  varFeatures = 25000,
  dimsToUse = 1:30
)

proj_info <- addClusters(
  input = proj_info,
  reducedDims = "IterativeLSI",
  method = "Seurat",
  name = "SeuratClusters",
  resolution = 0.8
)

proj_info <- addUMAP(
  ArchRProj = proj_info,
  reducedDims = "IterativeLSI",
  name = "UMAP",
  nNeighbors = 30,
  minDist = 0.5,
  metric = "cosine"
)

proj_info <- addTSNE(
  ArchRProj = proj_info,
  reducedDims = "IterativeLSI",
  name = "TSNE",
  perplexity = 30,
  check_duplicates = FALSE
)

# Get ArchR project barcodes
cellNames <- data.frame(names=proj_info$cellNames)
samplesBarcodes <- separate(data = cellNames, col = names, into = c("sample", "barcode"), sep = "#", remove = F)
head(samplesBarcodes)

# barcodes file
barcodesFile <- read.table(paste0(path, "/annotation_stdn.txt"), sep="\t", quote="\"", header = TRUE, comment.char = "")
head(barcodesFile)
barcodesFile$barcodes <- gsub("#", "_", barcodesFile$barcodes)
barcodesFile <- separate(data = barcodesFile, col = "barcodes", into = c("barcode", "batch"), sep = "-", remove = F)
head(barcodesFile)

# Merge information
barcodesInfo <- plyr::join(x = samplesBarcodes, y = barcodesFile, by = "barcode", type = "left", match = "first")
head(barcodesInfo)

proj_info$cell_type <- barcodesInfo$cell_type
proj_info$UMAP1 <- barcodesInfo$UMAP1
proj_info$UMAP2 <- barcodesInfo$UMAP2

proj_info <- addGroupCoverages(ArchRProj = proj_info, groupBy = "cell_type")

saveArchRProject(ArchRProj = proj_info, outputDirectory = label, load = FALSE)
# proj_info <- loadArchRProject(label)

# Add gene score weights MAGIC weights
proj_info <- addImputeWeights(proj_info)

# MACS2 software for Peak calling
pathToMacs2 <- findMacs2()

# MACS2
proj_info <- addReproduciblePeakSet(
  ArchRProj = proj_info,
  groupBy = "cell_type",
  pathToMacs2 = pathToMacs2
)

proj_info <- addPeakMatrix(proj_info)

saveArchRProject(ArchRProj = proj_info, outputDirectory = label, load = FALSE)
# proj_info <- loadArchRProject(label)

# Gene score calculation
markersGS <- getMarkerFeatures(
  ArchRProj = proj_info,
  useMatrix = "GeneScoreMatrix",
  groupBy = "cell_type",
  bias = c("TSSEnrichment", "log10(nFrags)"),
  testMethod = "wilcoxon"
)

getAvailableMatrices(proj_info)

markerList <- getMarkers(markersGS, cutOff = "FDR <= 0.01 & Log2FC >= 1.25")

# save
save(markersGS, markerList, file=paste0(path, "/", label, "_gene_data.rda"))

# Marker Peaks/Different Peaks
markerPeaks <- getMarkerFeatures(
  ArchRProj = proj_info,
  useMatrix = "PeakMatrix",
  groupBy = "cell_type",
  bias = c("TSSEnrichment", "log10(nFrags)"),
  testMethod = "wilcoxon"
)

markerListPeaks <- getMarkers(markerPeaks, cutOff = "FDR <= 0.01 & Log2FC >= 1")

saveArchRProject(ArchRProj = proj_info, outputDirectory = label, load = FALSE)
# proj_info <- loadArchRProject(label)

save(markerPeaks, markerListPeaks, file=paste0(path, "/", label, "_peak_data.rda"))



# Add Motif Enrichment Motif Enrichment in Differential Peaks
if("Motif" %ni% names(proj_info@peakAnnotation)){
    proj_info <- addMotifAnnotations(ArchRProj = proj_info, motifSet = "cisbp", name = "Motif")
}

# chromVAR::getBackgroundPeaks()
proj_info <- addBgdPeaks(proj_info, force = TRUE)

# ChromVAR
proj_info <- addDeviationsMatrix(
  ArchRProj = proj_info,
  peakAnnotation = "Motif",
  force = TRUE
)

saveArchRProject(ArchRProj = proj_info, outputDirectory = label, load = FALSE)
# proj_info <- loadArchRProject(label)


# Motif Footprinting
######################

# Co-accessibility
proj_info <- addCoAccessibility(
    ArchRProj = proj_info,
    reducedDims = "IterativeLSI"
)

cA <- getCoAccessibility(
    ArchRProj = proj_info,
    corCutOff = 0.5,
    resolution = 1,
    returnLoops = TRUE
)

seGroupMotif <- getGroupSE(ArchRProj = proj_info, useMatrix = "MotifMatrix", groupBy = "cell_type")

saveArchRProject(ArchRProj = proj_info, outputDirectory = label, load = FALSE)
# proj_info <- loadArchRProject(label)


