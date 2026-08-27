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

cancer_path <- "/public/home/lcq/yuzhengmin/data/keti/topic/comparison_result/scATAC/TCGA/Cancer_scATACseq_data"

# 获取所有 fragments.tsv.gz 文件
frag_files <- list.files(path = cancer_path, pattern = "\\.fragments\\.tsv\\.gz$", full.names = TRUE, recursive = TRUE)

# 提取样本名 (与 python 中 split('.')[0] 等价)
sample_names <- basename(frag_files)
sample_names <- sapply(strsplit(sample_names, "\\."), function(x) x[1])
names(frag_files) <- sample_names

ArrowFiles <- createArrowFiles(
  inputFiles = frag_files,
  sampleNames = names(frag_files),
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
cellNames <- data.frame(barcodes=proj_info$cellNames)
head(cellNames)

barcodesFile <- read.table(paste0(path, "/cell_annotation.txt"), sep="\t", quote="\"", header = TRUE, comment.char = "")
head(barcodesFile)

barcodesInfo <- plyr::join(x = cellNames, y = barcodesFile, by = "barcodes", type = "left", match = "first")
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

barcodesInfoSub <- barcodesInfo %>% group_by(!!as.symbol("cancer_type")) %>% filter(n() > 1)
idxCellNamesSub <- BiocGenerics::which(proj_info$cellNames %in% barcodesInfoSub$names)

projSubsetSubTCGA <- subsetArchRProject(
  ArchRProj = proj_info,
  cells = proj_info$cellNames[!is.na(barcodesInfo$cell_type)],
  outputDirectory = "ArchRSubset_sub_TCGA",
  dropCells = TRUE,
  force = TRUE
)

projSubsetSubTCGA <- addIterativeLSI(
  ArchRProj = projSubsetSubTCGA,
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

projSubsetSubTCGA <- addClusters(
  input = projSubsetSubTCGA,
  reducedDims = "IterativeLSI",
  method = "Seurat",
  name = "SeuratClusters",
  resolution = 0.8
)

projSubsetSubTCGA <- addUMAP(
  ArchRProj = projSubsetSubTCGA,
  reducedDims = "IterativeLSI",
  name = "UMAP",
  nNeighbors = 30,
  minDist = 0.5,
  metric = "cosine"
)

projSubsetSubTCGA <- addTSNE(
  ArchRProj = projSubsetSubTCGA,
  reducedDims = "IterativeLSI",
  name = "TSNE",
  perplexity = 30,
  check_duplicates = FALSE
)

# Add cell type annotation
cellNames <- data.frame(barcodes=projSubsetSubTCGA$cellNames)
head(cellNames)

barcodesFile <- read.table(paste0(path, "/cell_annotation.txt"), sep="\t", quote="\"", header = TRUE, comment.char = "")
head(barcodesFile)

barcodesInfo <- plyr::join(x = cellNames, y = barcodesFile, by = "barcodes", type = "left", match = "first")
head(barcodesInfo)
nrow(barcodesInfo)

projSubsetSubTCGA$cancer_type <- barcodesInfo$cancer_type
projSubsetSubTCGA$cell_type <- barcodesInfo$cell_type
projSubsetSubTCGA$source_UMAP1 <- barcodesInfo$source_UMAP1
projSubsetSubTCGA$source_UMAP2 <- barcodesInfo$source_UMAP2
projSubsetSubTCGA$UMAP1 <- barcodesInfo$UMAP1
projSubsetSubTCGA$UMAP2 <- barcodesInfo$UMAP2
projSubsetSubTCGA$TSNE1 <- barcodesInfo$TSNE1
projSubsetSubTCGA$TSNE2 <- barcodesInfo$TSNE2

saveArchRProject(ArchRProj = projSubsetSubTCGA, outputDirectory = label, load = FALSE)
# projSubsetSubTCGA <- loadArchRProject("ArchRSubset_sub_TCGA")

frags <- getGroupFragments(ArchRProj = projSubsetSubTCGA, groupBy = "cancer_type")

# 1. 获取当前所有 Arrow 文件
ArrowFiles <- getArrowFiles(projSubsetSubTCGA)

# 2. 重新计算每个 Arrow 文件的染色体数量
chr_counts <- sapply(ArrowFiles, function(af) {
  seqs <- h5ls(af) %>% filter(group == "/Fragments") %>% pull(name) %>% .[!grepl("Info", .)]
  length(seqs)
})

# 3. 定义合格的 Arrow 文件标准
valid_ArrowFiles <- ArrowFiles[chr_counts >= 23]
invalid_ArrowFiles <- ArrowFiles[chr_counts < 23]

cat("发现", length(invalid_ArrowFiles), "个有问题的 Arrow 文件，已剔除。\n")
print(basename(invalid_ArrowFiles))

# 4. 使用合格的 Arrow 文件重新构建 ArchR 项目对象
# (不需要重新 createArrowFiles，只需用保留的文件重新建项目)
projSubsetSubTCGA_clean <- ArchRProject(
  ArrowFiles = valid_ArrowFiles,
  outputDirectory = "TCGA_Clean_Output", # 建议新建一个输出目录
  copyArrows = TRUE # 推荐复制一份干净的 Arrow 到新目录
)

# Add cell type annotation
cellNames <- data.frame(barcodes=projSubsetSubTCGA_clean$cellNames)
head(cellNames)

barcodesFile <- read.table(paste0(path, "/cell_annotation.txt"), sep="\t", quote="\"", header = TRUE, comment.char = "")
head(barcodesFile)

barcodesInfo <- plyr::join(x = cellNames, y = barcodesFile, by = "barcodes", type = "left", match = "first")
head(barcodesInfo)
nrow(barcodesInfo)

projSubsetSubTCGA_clean$cancer_type <- barcodesInfo$cancer_type
projSubsetSubTCGA_clean$cell_type <- barcodesInfo$cell_type
projSubsetSubTCGA_clean$source_UMAP1 <- barcodesInfo$source_UMAP1
projSubsetSubTCGA_clean$source_UMAP2 <- barcodesInfo$source_UMAP2
projSubsetSubTCGA_clean$UMAP1 <- barcodesInfo$UMAP1
projSubsetSubTCGA_clean$UMAP2 <- barcodesInfo$UMAP2
projSubsetSubTCGA_clean$TSNE1 <- barcodesInfo$TSNE1
projSubsetSubTCGA_clean$TSNE2 <- barcodesInfo$TSNE2

projSubsetSubTCGA_clean <- addGroupCoverages(ArchRProj = projSubsetSubTCGA_clean, groupBy = "cancer_type")

saveArchRProject(ArchRProj = projSubsetSubTCGA_clean, outputDirectory = label, load = FALSE)
# projSubsetSubTCGA_clean <- loadArchRProject("TCGA_Clean_Output")

# Add gene score weights MAGIC weights
proj_info <- addImputeWeights(proj_info)

# MACS2 software for Peak calling
pathToMacs2 <- findMacs2()

# MACS2
proj_info <- addReproduciblePeakSet(
  ArchRProj = proj_info,
  groupBy = "cell_state",
  pathToMacs2 = pathToMacs2
)

proj_info <- addPeakMatrix(proj_info)

saveArchRProject(ArchRProj = proj_info, outputDirectory = label, load = FALSE)
# proj_info <- loadArchRProject(label)

# Gene score calculation
markersGS <- getMarkerFeatures(
  ArchRProj = proj_info,
  useMatrix = "GeneScoreMatrix",
  groupBy = "cell_state",
  bias = c("TSSEnrichment", "log10(nFrags)"),
  testMethod = "wilcoxon"
)

getAvailableMatrices(proj_info)

markerList <- getMarkers(markersGS, cutOff = "FDR <= 0.01 & Log2FC >= 1")

# save
save(markersGS, markerList, file=paste0(path, "/", label, "_gene_data.rda"))

# Marker Peaks/Different Peaks
markerPeaks <- getMarkerFeatures(
  ArchRProj = proj_info,
  useMatrix = "PeakMatrix",
  groupBy = "cell_state",
  bias = c("TSSEnrichment", "log10(nFrags)"),
  testMethod = "wilcoxon"
)

markerListPeaks <- getMarkers(markerPeaks, cutOff = "FDR <= 0.05 & Log2FC >= 1")

saveArchRProject(ArchRProj = proj_info, outputDirectory = label, load = FALSE)
# proj_info <- loadArchRProject(label)

save(markerPeaks, markerListPeaks, file=paste0(path, "/", label, "_peak_data.rda"))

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
reticulate::use_condaenv("sciv_py312", required = TRUE)
gene_adata <- AnnData(
    X = t(gene_matrix),
    obs = as.data.frame(cell_meta),
    var = as.data.frame(gene_meta),
    layers = list(
        impute = t(gene_matrix_enhanced)
    ),
    dtype = "float32"
)
gene_adata$write_h5ad("E-MTAB-12919_gene_activity_matrix_archr.h5ad")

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
tf_adata$write_h5ad("E-MTAB-12919_tf_activity_matrix_archr.h5ad")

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

seGroupMotif <- getGroupSE(ArchRProj = proj_info, useMatrix = "MotifMatrix", groupBy = "cell_state")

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
