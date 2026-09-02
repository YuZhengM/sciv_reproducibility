library(ArchR)
library(anndata)
library(tidyverse)
library(BSgenome.Hsapiens.UCSC.hg19)
library(BSgenome.Hsapiens.UCSC.hg38)

addArchRGenome("hg38")
addArchRThreads(threads = 50)

label <- "TCGA"

# path
path <- "/public/home/lcq/yuzhengmin/data/keti/topic/comparison_result/scATAC/TCGA/ArchR"
# path <- "/mnt/h/keti/topic/comparison_result/scATAC/TCGA/ArchR"
# path <- "/work/home/ac1dyrvmyl/keti/topic/comparison_result/scATAC/TCGA/ArchR"
setwd(path)

# 获取所有 fragments.tsv.gz 文件
# cancer_path <- "/public/home/lcq/yuzhengmin/data/keti/scATAC/TCGA/data"
# frag_files <- list.files(path = cancer_path, pattern = "fragments\\.tsv\\.gz$", full.names = TRUE, recursive = TRUE)
# reformatFragmentFiles(frag_files)

# cp /public/home/lcq/yuzhengmin/data/keti/scATAC/TCGA/data/TCGA/*fragments-Reformat.tsv.gz /public/home/lcq/yuzhengmin/data/keti/topic/comparison_result/scATAC/TCGA/ArchR/
fixed_frag_files <- list.files(path = path, pattern = "fragments-Reformat\\.tsv\\.gz$", full.names = TRUE, recursive = TRUE)
sample_names <- sub("_fragments-Reformat\\.tsv\\.gz$", "", basename(fixed_frag_files))
names(fixed_frag_files) <- sample_names

ArrowFiles <- createArrowFiles(
  inputFiles = fixed_frag_files,
  sampleNames = names(fixed_frag_files),
  minTSS = 5,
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

proj_info <- filterDoublets(proj_info)

# path=/public/home/lcq/yuzhengmin/data/keti
# cp $path/scATAC/TCGA/data/TCGA/cell_annotation.txt $path/topic/comparison_result/scATAC/TCGA/ArchR/

# Add cell type annotation
cellNames <- data.frame(names=proj_info$cellNames)
samplesBarcodes <- separate(data = cellNames, col = names, into = c("sample", "barcodes"), sep = "#", remove = F)
head(samplesBarcodes)

barcodesFile <- read.table(paste0(path, "/cell_annotation.txt"), sep="\t", quote="\"", header = TRUE, comment.char = "")
barcodesFile$barcodes = paste0(barcodesFile$sample, "_", barcodesFile$barcode)
head(barcodesFile)

barcodesInfo <- plyr::join(x = samplesBarcodes, y = barcodesFile, by = "barcodes", type = "left", match = "first")
head(barcodesInfo)
nrow(barcodesInfo)

proj_info$cancer_type <- barcodesInfo$cancer_type
proj_info$cell_type <- barcodesInfo$cell_type
proj_info$source_UMAP1 <- barcodesInfo$source_UMAP1
proj_info$source_UMAP2 <- barcodesInfo$source_UMAP2
proj_info$UMAP1 <- barcodesInfo$UMAP1
proj_info$UMAP2 <- barcodesInfo$UMAP2
proj_info$TSNE1 <- barcodesInfo$TSNE1
proj_info$TSNE2 <- barcodesInfo$TSNE2

saveArchRProject(ArchRProj = proj_info, outputDirectory = label, load = FALSE)
# proj_info <- loadArchRProject(label)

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

saveArchRProject(ArchRProj = proj_info, outputDirectory = label, load = FALSE)
# proj_info <- loadArchRProject(label)

proj_info <- addGroupCoverages(ArchRProj = proj_info, groupBy = "cancer_type")
proj_info <- addImputeWeights(proj_info)
# MACS2 software for Peak calling
pathToMacs2 <- findMacs2()

# MACS2
proj_info <- addReproduciblePeakSet(
  ArchRProj = proj_info,
  groupBy = "cancer_type",
  pathToMacs2 = pathToMacs2
)

proj_info <- addPeakMatrix(proj_info)

getAvailableMatrices(proj_info)

saveArchRProject(ArchRProj = proj_info, outputDirectory = label, load = FALSE)
# proj_info <- loadArchRProject(label)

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

# Co-accessibility
proj_info <- addCoAccessibility(
  ArchRProj = proj_info,
  reducedDims = "IterativeLSI"
)

saveArchRProject(ArchRProj = proj_info, outputDirectory = label, load = FALSE)
# proj_info <- loadArchRProject(label)

projSubsetTCGA <- subsetArchRProject(
  ArchRProj = proj_info,
  cells = proj_info$cellNames[!is.na(proj_info$cancer_type)],
  outputDirectory = "TCGA_anno",
  dropCells = TRUE,
  force = TRUE
)
# projSubsetTCGA <- loadArchRProject("TCGA_anno")

getAvailableMatrices(projSubsetTCGA)

# Gene score calculation
markersGS <- getMarkerFeatures(
  ArchRProj = projSubsetTCGA,
  useMatrix = "GeneScoreMatrix",
  groupBy = "cancer_type",
  bias = c("TSSEnrichment", "log10(nFrags)"),
  testMethod = "wilcoxon"
)

markerList <- getMarkers(markersGS, cutOff = "FDR <= 0.01 & Log2FC >= 1.25")

# save
save(markersGS, markerList, file=paste0(path, "/TCGA_anno_gene_data.rda"))

# Marker Peaks/Different Peaks
markerPeaks <- getMarkerFeatures(
  ArchRProj = projSubsetTCGA,
  useMatrix = "PeakMatrix",
  groupBy = "cancer_type",
  bias = c("TSSEnrichment", "log10(nFrags)"),
  testMethod = "wilcoxon"
)

markerListPeaks <- getMarkers(markerPeaks, cutOff = "FDR <= 0.05 & Log2FC >= 1")

save(markerPeaks, markerListPeaks, file=paste0(path, "/TCGA_anno_peak_data.rda"))

# projSubsetTCGA <- addImputeWeights(projSubsetTCGA)
impute_weights <- getImputeWeights(projSubsetTCGA)
cell_meta <- getCellColData(projSubsetTCGA)

# save gene activity
gene_score_matrix <- getMatrixFromProject(
    ArchRProj = projSubsetTCGA,
    useMatrix = "GeneScoreMatrix"
)
gene_matrix <- as.matrix(assays(gene_score_matrix)[[1]])
gene_matrix_enhanced <- imputeMatrix(
  mat = gene_matrix,
  imputeWeights = impute_weights
)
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
gene_adata$write_h5ad("TCGA_gene_activity_matrix_archr.h5ad")

tf_matrix <- getMatrixFromProject(
    ArchRProj = projSubsetTCGA,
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
tf_adata$write_h5ad("TCGA_tf_activity_matrix_archr.h5ad")





















projSubsetTCGA <- addIterativeLSI(
  ArchRProj = projSubsetTCGA,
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

projSubsetTCGA <- addClusters(
  input = projSubsetTCGA,
  reducedDims = "IterativeLSI",
  method = "Seurat",
  name = "SeuratClusters",
  resolution = 0.8
)

projSubsetTCGA <- addUMAP(
  ArchRProj = projSubsetTCGA,
  reducedDims = "IterativeLSI",
  name = "UMAP",
  nNeighbors = 30,
  minDist = 0.5,
  metric = "cosine"
)

saveArchRProject(ArchRProj = projSubsetTCGA, outputDirectory = "TCGA_anno", load = FALSE)
# projSubsetTCGA <- loadArchRProject("TCGA_anno")

projSubsetTCGA <- addGroupCoverages(ArchRProj = projSubsetTCGA, groupBy = "cancer_type")

saveArchRProject(ArchRProj = projSubsetTCGA, outputDirectory = "TCGA_anno", load = FALSE)
# projSubsetTCGA <- loadArchRProject("TCGA_anno")

# Add gene score weights MAGIC weights
projSubsetTCGA <- addImputeWeights(projSubsetTCGA)

# MACS2 software for Peak calling
pathToMacs2 <- findMacs2()

# MACS2
projSubsetTCGA <- addReproduciblePeakSet(
  ArchRProj = projSubsetTCGA,
  groupBy = "cancer_type",
  pathToMacs2 = pathToMacs2
)

projSubsetTCGA <- addPeakMatrix(projSubsetTCGA)

getAvailableMatrices(projSubsetTCGA)

saveArchRProject(ArchRProj = projSubsetTCGA, outputDirectory = "TCGA_anno", load = FALSE)
# projSubsetTCGA <- loadArchRProject("TCGA_anno")

# Add Motif Enrichment Motif Enrichment in Differential Peaks
if("Motif" %ni% names(projSubsetTCGA@peakAnnotation)){
    projSubsetTCGA <- addMotifAnnotations(ArchRProj = projSubsetTCGA, motifSet = "cisbp", name = "Motif")
}

# chromVAR::getBackgroundPeaks()
projSubsetTCGA <- addBgdPeaks(projSubsetTCGA, force = TRUE)

# ChromVAR
projSubsetTCGA <- addDeviationsMatrix(
  ArchRProj = projSubsetTCGA,
  peakAnnotation = "Motif",
  force = TRUE
)

saveArchRProject(ArchRProj = projSubsetTCGA, outputDirectory = "TCGA_anno", load = FALSE)
# projSubsetTCGA <- loadArchRProject("TCGA_anno")

tf_matrix <- getMatrixFromProject(
    ArchRProj = projSubsetTCGA,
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
tf_adata$write_h5ad("TCGA_tf_activity_matrix_archr.h5ad")

# Motif Footprinting
######################

# Co-accessibility
projSubsetTCGA <- addCoAccessibility(
  ArchRProj = projSubsetTCGA,
  reducedDims = "IterativeLSI"
)

cA <- getCoAccessibility(
  ArchRProj = projSubsetTCGA,
  corCutOff = 0.5,
  resolution = 1,
  returnLoops = TRUE
)

seGroupMotif <- getGroupSE(ArchRProj = projSubsetTCGA, useMatrix = "MotifMatrix", groupBy = "cell_state")

saveArchRProject(ArchRProj = projSubsetTCGA, outputDirectory = "TCGA_anno", load = FALSE)
# projSubsetTCGA <- loadArchRProject("TCGA_anno")
