library(ArchR)
library(anndata)
library(tidyverse)
library(BSgenome.Hsapiens.UCSC.hg19)
library(BSgenome.Hsapiens.UCSC.hg38)

addArchRGenome("hg38")
addArchRThreads(threads = 32)

label <- "GSE238242"

# mkdir -p /public/home/lcq/yuzhengmin/data/keti/topic/comparison_result/scATAC/GSE238242/ArchR
# cp /public/home/lcq/yuzhengmin/data/keti/scATAC/GSE238242/data/GSE238242/*.tsv.gz /public/home/lcq/yuzhengmin/data/keti/topic/comparison_result/scATAC/GSE238242/ArchR/

# path
path <- "/public/home/lcq/yuzhengmin/data/keti/topic/comparison_result/scATAC/GSE238242/ArchR"
# path <- "/mnt/h/keti/topic/comparison_result/scATAC/GSE238242/ArchR"
# path <- "/work/home/ac1dyrvmyl/keti/topic/comparison_result/scATAC/GSE238242/ArchR"
setwd(path)

frag_files <- list.files(path = path, pattern = "\\.tsv\\.gz$", full.names = TRUE, recursive = TRUE)
sample_names <- sub("^GSE238242_", "", sub("\\.tsv\\.gz$", "", basename(frag_files)))
names(frag_files) <- sample_names

ArrowFiles <- createArrowFiles(
  inputFiles = frag_files,
  sampleNames = names(frag_files),
  filterTSS = 0.01,
  filterFrags = 100,
  minTSS = 0.01,
  minFrags = 100,
  minFragSize = 10,
  addTileMat = TRUE,
  addGeneScoreMat = TRUE
)

doubletScores <- addDoubletScores(
  input = ArrowFiles,
  k = 10, #Refers to how many cells near a "pseudo-doublet" to count.
  knnMethod = "UMAP", #Refers to the embedding to use for nearest neighbor search with doublet projection.
  LSIMethod = 1
)

proj_info <- ArchRProject(
  ArrowFiles = ArrowFiles,
  outputDirectory = label,
  copyArrows = TRUE
)

saveArchRProject(ArchRProj = proj_info, outputDirectory = label, load = FALSE)
# proj_info <- loadArchRProject(label)

# proj_info <- filterDoublets(proj_info)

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

# Add cell type annotation
cellNames <- data.frame(names=proj_info$cellNames)
samplesBarcodes <- separate(data = cellNames, col = names, into = c("sample", "barcodes"), sep = "#", remove = F)
head(samplesBarcodes)

# path=/public/home/lcq/yuzhengmin/data/keti/topic/comparison_result/scATAC/GSE238242
# cp $path/cell_annotation.txt $path/ArchR/annotation_stdn.txt

barcodesFile <- read.table(paste0(path, "/annotation_stdn.txt"), sep="\t", quote="\"", header = TRUE, comment.char = "")
head(barcodesFile)

barcodesInfo <- plyr::join(
  x = samplesBarcodes,
  y = barcodesFile,
  by = c("sample", "barcodes"),
  type = "left",
  match = "first"
)

head(barcodesInfo)
nrow(barcodesInfo)

proj_info$cell_type <- barcodesInfo$cell_type
proj_info$sex <- barcodesInfo$sex
proj_info$Rhythm <- barcodesInfo$Rhythm

proj_info <- addGroupCoverages(ArchRProj = proj_info, groupBy = "Rhythm")

saveArchRProject(ArchRProj = proj_info, outputDirectory = label, load = FALSE)
# proj_info <- loadArchRProject(label)

# Add gene score weights MAGIC weights
proj_info <- addImputeWeights(proj_info)

# MACS2 software for Peak calling
pathToMacs2 <- findMacs2()

# MACS2
proj_info <- addReproduciblePeakSet(
  ArchRProj = proj_info,
  groupBy = "Rhythm",
  pathToMacs2 = pathToMacs2
)

proj_info <- addPeakMatrix(proj_info)

saveArchRProject(ArchRProj = proj_info, outputDirectory = label, load = FALSE)
# proj_info <- loadArchRProject(label)

# Gene score calculation
markersGS <- getMarkerFeatures(
  ArchRProj = proj_info,
  useMatrix = "GeneScoreMatrix",
  groupBy = "Rhythm",
  bias = c("TSSEnrichment", "log10(nFrags)"),
  testMethod = "wilcoxon"
)

getAvailableMatrices(proj_info)

markerList <- getMarkers(markersGS, cutOff = "FDR <= 0.01 & Log2FC >= 1.25")

# save
save(markersGS, markerList, file=paste0(path, "/", label, "_gene_rhythm_data.rda"))

# Marker Peaks/Different Peaks
markerPeaks <- getMarkerFeatures(
  ArchRProj = proj_info,
  useMatrix = "PeakMatrix",
  groupBy = "Rhythm",
  bias = c("TSSEnrichment", "log10(nFrags)"),
  testMethod = "wilcoxon"
)

markerListPeaks <- getMarkers(markerPeaks, cutOff = "FDR <= 0.05 & Log2FC >= 1")

saveArchRProject(ArchRProj = proj_info, outputDirectory = label, load = FALSE)
# proj_info <- loadArchRProject(label)

save(markerPeaks, markerListPeaks, file=paste0(path, "/", label, "_peak_rhythm_data.rda"))

# save gene activity
gene_score_matrix <- getMatrixFromProject(
    ArchRProj = proj_info,
    useMatrix = "GeneScoreMatrix"
)
gene_matrix <- as.matrix(assays(gene_score_matrix)[[1]])
impute_weights <- getImputeWeights(proj_info)
gene_matrix_enhanced <- imputeMatrix(
  mat = gene_matrix,
  imputeWeights = impute_weights
)
cell_meta <- getCellColData(proj_info)
rownames(cell_meta) <- separate(data = data.frame(names=rownames(cell_meta)), col = names, into = c("sample", "barcodes"), sep = "#", remove = F)$barcodes
gene_meta <- rowData(gene_score_matrix)
rownames(gene_meta) <- gene_meta$name
reticulate::use_condaenv("sciv", required = TRUE)
gene_adata <- AnnData(
    X = t(gene_matrix),
    obs = as.data.frame(cell_meta),
    var = as.data.frame(gene_meta),
    layers = list(
        impute = t(gene_matrix_enhanced)
    ),
    dtype = "float32"
)
gene_adata$write_h5ad("GSE238242_gene_activity_matrix_archr.h5ad")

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

tf_matrix <- getMatrixFromProject(
    ArchRProj = proj_info,
    useMatrix = "MotifMatrix"
)
tf_mat <- as.matrix(assay(tf_matrix, "z"))
tf_matrix_enhanced <- imputeMatrix(
  mat = tf_mat,
  imputeWeights = impute_weights
)
tf_adata <- AnnData(
    X = t(tf_mat),
    obs = as.data.frame(cell_meta),
    var = as.data.frame(rowData(tf_matrix)),
    layers = list(
        impute = t(tf_matrix_enhanced)
    ),
    dtype = "float32"
)
tf_adata$write_h5ad("GSE238242_tf_activity_matrix_archr.h5ad")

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

seGroupMotif <- getGroupSE(ArchRProj = proj_info, useMatrix = "MotifMatrix", groupBy = "Rhythm")

saveArchRProject(ArchRProj = proj_info, outputDirectory = label, load = FALSE)
# proj_info <- loadArchRProject(label)

#########################################################################################################
## Cell type
#########################################################################################################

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
markersGSCellType <- getMarkerFeatures(
  ArchRProj = proj_info,
  useMatrix = "GeneScoreMatrix",
  groupBy = "cell_type",
  bias = c("TSSEnrichment", "log10(nFrags)"),
  testMethod = "wilcoxon"
)

getAvailableMatrices(proj_info)

markerListCellType <- getMarkers(markersGSCellType, cutOff = "FDR <= 0.01 & Log2FC >= 1.25")

# save
save(markersGSCellType, markerListCellType, file=paste0(path, "/", label, "_gene_cell_type_data.rda"))

# Marker Peaks/Different Peaks
markerPeaksCellType <- getMarkerFeatures(
  ArchRProj = proj_info,
  useMatrix = "PeakMatrix",
  groupBy = "cell_type",
  bias = c("TSSEnrichment", "log10(nFrags)"),
  testMethod = "wilcoxon"
)

markerListPeaksCellType <- getMarkers(markerPeaksCellType, cutOff = "FDR <= 0.01 & Log2FC >= 1")

saveArchRProject(ArchRProj = proj_info, outputDirectory = label, load = FALSE)
# proj_info <- loadArchRProject(label)

save(markerPeaksCellType, markerListPeaksCellType, file=paste0(path, "/", label, "_peak_cell_type_data.rda"))
