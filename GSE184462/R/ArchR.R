library(ArchR)
library(tidyverse)
library(BSgenome.Hsapiens.UCSC.hg19)
library(BSgenome.Hsapiens.UCSC.hg38)
library(readxl)

addArchRGenome("hg38")
addArchRThreads(threads = 32)

label <- "GSE184462"

# path
# path <- "/public/home/lcq/rgzn/yuzhengmin/keti/topic/comparison_result/scATAC/GSE184462"
# path <- "/mnt/l/keti/topic/comparison_result/scATAC/GSE184462"
path <- "/root/private_data/keti/topic/comparison_result/scATAC/GSE184462"
setwd(path)

sample_info <- read_excel("/public/home/ac1dyrvmyl/keti/project_code/sciv_reproducibility/GSE184462/scATAC/data/sample_info.xlsx")
sample_info <- sample_info[!is.na(sample_info$sample) & sample_info$sample != "", ]

inputFiles <- paste0("/root/private_data/keti/topic/comparison_result/scATAC/GSE184462/", sample_info$filename)
names(inputFiles) <- sample_info$sample

ArrowFiles <- createArrowFiles(
  inputFiles = inputFiles,
  sampleNames = names(inputFiles),
  filterTSS = 5,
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
barcodesInfo <- barcodesInfo[!is.na(barcodesInfo$cell_type),]
colNames = c("barcode", "names", "sample", "n_fragment", "frac_dup", "frac_mito", "tsse", "doublet_probability", "doublet_score", "barcodes", "batch_id", "batch", "age", "sex", "pmi", "tangle_stage", "plaque_stage", "diagnosis", "rin", "cluster", "cell_type", "n_genes", "n_counts", "X_scvi_batch", "X_scvi_labels", "clusters", "latent_umap1", "latent_umap2", "latent_tsne1", "latent_tsne2")
barcodesInfo <- barcodesInfo[, colNames]
head(barcodesInfo)

# 22566, 22497
idxCellNames <- BiocGenerics::which(proj_info$cellNames %in% barcodesInfo$names)

archr_exec <- function(projSubset, groupBy = "cell_type") {

  savePath <- paste0("ArchRSubset_", groupBy)

  projSubset <- addGroupCoverages(ArchRProj = projSubset, groupBy = groupBy)

  saveArchRProject(ArchRProj = projSubset, outputDirectory = savePath, load = FALSE)
  # projSubset <- loadArchRProject(savePath)

  # 添加基因得分权重 MAGIC
  projSubset <- addImputeWeights(projSubset)

  # MACS2 软件进行 Peak calling
  pathToMacs2 <- findMacs2()

  # MACS2
  projSubset <- addReproduciblePeakSet(
    ArchRProj = projSubset,
    groupBy = groupBy,
    pathToMacs2 = pathToMacs2
  )

  projSubset <- addPeakMatrix(projSubset)

  saveArchRProject(ArchRProj = projSubset, outputDirectory = savePath, load = FALSE)
  # projSubset <- loadArchRProject(savePath)

  getAvailableMatrices(projSubset)

  # 基因得分计算
  markersGS <- getMarkerFeatures(
    ArchRProj = projSubset,
    useMatrix = "GeneScoreMatrix",
    groupBy = groupBy,
    bias = c("TSSEnrichment", "log10(nFrags)"),
    testMethod = "wilcoxon"
  )

  markerList <- getMarkers(markersGS, cutOff = "FDR <= 0.01 & Log2FC >= 1.25")

  # save
  save(markersGS, markerList, file=paste0(path, "/", label, "_gene_data_", groupBy, ".rda"))

  # Marker Peaks/Different Peaks
  markerPeaks <- getMarkerFeatures(
    ArchRProj = projSubset,
    useMatrix = "PeakMatrix",
    groupBy = groupBy,
    bias = c("TSSEnrichment", "log10(nFrags)"),
    testMethod = "wilcoxon"
  )

  markerListPeaks <- getMarkers(markerPeaks, cutOff = "FDR <= 0.01 & Log2FC >= 1")

  saveArchRProject(ArchRProj = projSubset, outputDirectory = savePath, load = FALSE)
  # projSubset <- loadArchRProject(savePath)

  save(markerPeaks, markerListPeaks, file=paste0(path, "/", label, "_peak_data_", groupBy, ".rda"))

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

  saveArchRProject(ArchRProj = projSubset, outputDirectory = savePath, load = FALSE)
  # projSubset <- loadArchRProject(savePath)

  # Motif Footprinting
  ######################

  # Co-accessibility
  projSubset <- addCoAccessibility(
    ArchRProj = projSubset,
    reducedDims = "IterativeLSI"
  )

  saveArchRProject(ArchRProj = projSubset, outputDirectory = savePath, load = FALSE)
  # projSubset <- loadArchRProject(savePath)

}

############################################# cell_type #######################################################

projSubsetCellType <- subsetArchRProject(
  ArchRProj = proj_info,
  cells = proj_info$cellNames[idxCellNames],
  outputDirectory = "ArchRSubset_cell_type",
  dropCells = TRUE,
  force = TRUE
)

projSubsetCellType$sub_cell_type <- barcodesInfo$cluster
projSubsetCellType$cell_type <- barcodesInfo$cell_type
projSubsetCellType$UMAP1 <- barcodesInfo$latent_umap1
projSubsetCellType$UMAP2 <- barcodesInfo$latent_umap2

saveArchRProject(ArchRProj = projSubsetCellType, outputDirectory = "ArchRSubset_cell_type", load = FALSE)
# projSubsetCellType <- loadArchRProject("ArchRSubset_cell_type")

archr_exec(projSubsetCellType, "cell_type")

############################################# sub_cell_type #######################################################

barcodesInfoSub <- barcodesInfo %>% group_by(!!as.symbol("cluster")) %>% filter(n() > 1)
idxCellNamesSub <- BiocGenerics::which(proj_info$cellNames %in% barcodesInfoSub$names)

projSubsetSubCellType <- subsetArchRProject(
  ArchRProj = proj_info,
  cells = proj_info$cellNames[idxCellNamesSub],
  outputDirectory = "ArchRSubset_sub_cell_type",
  dropCells = TRUE,
  force = TRUE
)

projSubsetSubCellType$sub_cell_type <- barcodesInfoSub$cluster
projSubsetSubCellType$cell_type <- barcodesInfoSub$cell_type
projSubsetSubCellType$UMAP1 <- barcodesInfoSub$latent_umap1
projSubsetSubCellType$UMAP2 <- barcodesInfoSub$latent_umap2

saveArchRProject(ArchRProj = projSubsetSubCellType, outputDirectory = "ArchRSubset_sub_cell_type", load = FALSE)
# projSubset <- loadArchRProject("ArchRSubset_sub_cell_type")

archr_exec(projSubsetSubCellType, "sub_cell_type")
