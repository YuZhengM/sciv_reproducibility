library(ArchR)
library(tidyverse)
library(BSgenome.Hsapiens.UCSC.hg19)
library(BSgenome.Hsapiens.UCSC.hg38)

addArchRGenome("hg38")
addArchRThreads(threads = 32)

label <- "coronary_artery_disease"

# path
# path <- "/public/home/lcq/yuzhengmin/data/keti/topic/comparison_result/scATAC/GSE175621/ArchR"
path <- "/mnt/l/keti/topic/comparison_result/scATAC/GSE175621/ArchR"
setwd(path)

# fragments file
inputFiles <- c(paste0(path, "/coronary_artery_disease_fragments.tsv.gz"))
names(inputFiles) <- label

ArrowFiles <- createArrowFiles(
  inputFiles = inputFiles,
  sampleNames = names(inputFiles),
  filterTSS = 0.25,
  filterFrags = 100,
  minTSS = 0.25,
  minFrags = 100,
  minFragSize = 10,
  addTileMat = TRUE,
  addGeneScoreMat = TRUE
)

# 双峰得分
doubletScores <- addDoubletScores(
  input = ArrowFiles,
  k = 10, #Refers to how many cells near a "pseudo-doublet" to count.
  knnMethod = "UMAP", #Refers to the embedding to use for nearest neighbor search with doublet projection.
  LSIMethod = 1
)

# 形成项目文件
proj_info <- ArchRProject(
  ArrowFiles = ArrowFiles,
  outputDirectory = label,
  copyArrows = TRUE
)

saveArchRProject(ArchRProj = proj_info, outputDirectory = label, load = FALSE)
# proj_info <- loadArchRProject(label)

# 去除双峰
proj_info <- filterDoublets(proj_info)

# 降维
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

saveArchRProject(ArchRProj = proj_info, outputDirectory = label, load = FALSE)
# proj_info <- loadArchRProject(label)

# 得到 ArchR 项目中的 barcodes
cellNames <- data.frame(names=proj_info$cellNames)
samplesBarcodes <- separate(data = cellNames, col = names, into = c("sample", "barcode"), sep = "#", remove = F)
head(samplesBarcodes)

# barcodes file
barcodesFile <- read.table(paste0(path, "/annotation_stdn.txt"), sep="\t", quote="\"", header = TRUE, comment.char = "")
head(barcodesFile)

# 合并信息
barcodesInfo <- plyr::join(x = samplesBarcodes, y = barcodesFile, by = "barcode", type = "left", match = "first")
barcodesInfo <- barcodesInfo[!is.na(barcodesInfo$cell_type),] # delete
head(barcodesInfo)

# 22566, 22497
idxCellNames <- BiocGenerics::which(proj_info$cellNames %in% barcodesInfo$names)
projSubset <- subsetArchRProject(
  ArchRProj = proj_info,
  cells = proj_info$cellNames[idxCellNames],
  outputDirectory = "ArchRSubset",
  dropCells = TRUE,
  force = TRUE
)

projSubset$sub_cell_type <- barcodesInfo$cluster
projSubset$cell_type <- barcodesInfo$cell_type
projSubset$UMAP1 <- barcodesInfo$latent_umap1
projSubset$UMAP2 <- barcodesInfo$latent_umap2

saveArchRProject(ArchRProj = projSubset, outputDirectory = "ArchRSubset", load = FALSE)
# projSubset <- loadArchRProject("ArchRSubset")

projSubset <- addGroupCoverages(ArchRProj = projSubset, groupBy = "cell_type")
projSubset <- addGroupCoverages(ArchRProj = projSubset, groupBy = "sub_cell_type")

saveArchRProject(ArchRProj = projSubset, outputDirectory = "ArchRSubset", load = FALSE)
# projSubset <- loadArchRProject("ArchRSubset")

# 添加基因得分权重 MAGIC
projSubset <- addImputeWeights(projSubset)

# MACS2 软件进行 Peak calling
pathToMacs2 <- findMacs2()

# MACS2
projSubset <- addReproduciblePeakSet(
  ArchRProj = projSubset,
  groupBy = "cell_type",
  pathToMacs2 = pathToMacs2
)

projSubset <- addPeakMatrix(projSubset)

saveArchRProject(ArchRProj = projSubset, outputDirectory = "ArchRSubset", load = FALSE)
# projSubset <- loadArchRProject("ArchRSubset")

getAvailableMatrices(projSubset)

# 基因得分计算
markersGS <- getMarkerFeatures(
  ArchRProj = projSubset,
  useMatrix = "GeneScoreMatrix",
  groupBy = "cell_type",
  bias = c("TSSEnrichment", "log10(nFrags)"),
  testMethod = "wilcoxon"
)

markerList <- getMarkers(markersGS, cutOff = "FDR <= 0.01 & Log2FC >= 1.25")

# save
save(markersGS, markerList, file=paste0(path, "/", label, "_gene_data.rda"))

# Marker Peaks/Different Peaks
markerPeaks <- getMarkerFeatures(
  ArchRProj = projSubset,
  useMatrix = "PeakMatrix",
  groupBy = "cell_type",
  bias = c("TSSEnrichment", "log10(nFrags)"),
  testMethod = "wilcoxon"
)

markerListPeaks <- getMarkers(markerPeaks, cutOff = "FDR <= 0.01 & Log2FC >= 1")

saveArchRProject(ArchRProj = projSubset, outputDirectory = "ArchRSubset", load = FALSE)
# projSubset <- loadArchRProject("ArchRSubset")

save(markerPeaks, markerListPeaks, file=paste0(path, "/", label, "_peak_data.rda"))



# 添加 Motif 富集 Motif Enrichment in Differential Peaks
if("Motif" %ni% names(projSubset@peakAnnotation)){
    projSubset <- addMotifAnnotations(ArchRProj = projSubset, motifSet = "cisbp", name = "Motif")
}

# chromVAR::getBackgroundPeaks()
projSubset <- addBgdPeaks(projSubset, force = TRUE)

# ChromVAR
projSubset <- addDeviationsMatrix(
  ArchRProj = projSubset,
  peakAnnotation = "Motif",
  force = TRUE
)

saveArchRProject(ArchRProj = projSubset, outputDirectory = "ArchRSubset", load = FALSE)
# projSubset <- loadArchRProject("ArchRSubset")


# Motif Footprinting
######################

# Co-accessibility
projSubset <- addCoAccessibility(
    ArchRProj = projSubset,
    reducedDims = "IterativeLSI"
)

cA <- getCoAccessibility(
    ArchRProj = projSubset,
    corCutOff = 0.5,
    resolution = 1,
    returnLoops = TRUE
)

seGroupMotif <- getGroupSE(ArchRProj = projSubset, useMatrix = "MotifMatrix", groupBy = "cell_type")

saveArchRProject(ArchRProj = projSubset, outputDirectory = "ArchRSubset", load = FALSE)
# projSubset <- loadArchRProject("ArchRSubset")


