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

# saveArchRProject(ArchRProj = projSubsetTCGA, outputDirectory = "TCGA_anno", load = FALSE)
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

# 合并所有基因集，加 cancer_type 列
gene_big_df <- do.call(rbind, lapply(names(markerList), function(nm) {
  df <- as.data.frame(markerList[[nm]])
  df$cancer_type <- nm
  df$row_name <- rownames(df) # 若行名有信息则保留
  df
}))
write.table(gene_big_df, "TCGA_anno_markerGeneList.txt", sep = "\t", row.names = FALSE, quote = FALSE)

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
gene_adata$write_h5ad("TCGA_anno_gene_activity_matrix_archr.h5ad")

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
tf_adata$write_h5ad("TCGA_anno_tf_activity_matrix_archr.h5ad")


########################################################################################################################
## cancer
########################################################################################################################

cancers = rownames(getSampleColData(proj_info))

for (cancer in cancers) {
    cell_ids = proj_info$cellNames[(proj_info$cell_type == paste0(cancer, " cells")) & (!is.na(proj_info$cancer_type))]
    projSubsetTCGACancer <- subsetArchRProject(
      ArchRProj = proj_info,
      cells = cell_ids,
      outputDirectory = paste0("TCGA_anno_", cancer),
      dropCells = TRUE,
      force = TRUE
    )

    # saveArchRProject(ArchRProj = projSubsetTCGACancer, outputDirectory = paste0("TCGA_anno_", cancer), load = FALSE)
    # projSubsetTCGACancer <- loadArchRProject(paste0("TCGA_anno_", cancer))

    projSubsetTCGACancer <- addIterativeLSI(
      ArchRProj = projSubsetTCGACancer,
      useMatrix = "TileMatrix",
      name = "IterativeLSI",
      iterations = 2,
      clusterParams = list(
        resolution = c(0.2),
        sampleCells = 10000,
        n.start = 10
      ),
      varFeatures = 25000,
      dimsToUse = 1:30,
	  force = TRUE
    )

    projSubsetTCGACancer <- addClusters(
      input = projSubsetTCGACancer,
      reducedDims = "IterativeLSI",
      method = "Seurat",
      name = "SeuratCancerClusters",
      resolution = 0.8
    )

    projSubsetTCGACancer <- addUMAP(
      ArchRProj = projSubsetTCGACancer,
      reducedDims = "IterativeLSI",
      name = "CancerUMAP",
      nNeighbors = 30,
      minDist = 0.5,
      metric = "cosine"
    )

    # saveArchRProject(ArchRProj = projSubsetTCGACancer, outputDirectory = paste0("TCGA_anno_", cancer), load = FALSE)
    # projSubsetTCGACancer <- loadArchRProject(paste0("TCGA_anno_", cancer))

    projSubsetTCGACancer <- addGroupCoverages(ArchRProj = projSubsetTCGACancer, groupBy = "SeuratCancerClusters")
    projSubsetTCGACancer <- addImputeWeights(projSubsetTCGACancer)
    # MACS2 software for Peak calling
    pathToMacs2 <- findMacs2()

    # MACS2
    projSubsetTCGACancer <- addReproduciblePeakSet(
      ArchRProj = projSubsetTCGACancer,
      groupBy = "SeuratCancerClusters",
      pathToMacs2 = pathToMacs2
    )

    projSubsetTCGACancer <- addPeakMatrix(projSubsetTCGACancer)

    getAvailableMatrices(projSubsetTCGACancer)

    saveArchRProject(ArchRProj = projSubsetTCGACancer, outputDirectory = paste0("TCGA_anno_", cancer), load = FALSE)
    # projSubsetTCGACancer <- loadArchRProject(paste0("TCGA_anno_", cancer))

    # 导出文件
    umapDF <- projSubsetTCGACancer@embeddings$CancerUMAP$df
    colnames(umapDF) <- c("UMAP_Dimension_1", "UMAP_Dimension_2")
    mergedDF <- cbind(
      as.data.frame(projSubsetTCGACancer@cellColData),
      umapDF[rownames(projSubsetTCGACancer@cellColData), , drop = FALSE]
    )
    write.table(mergedDF, file = paste0("cellColData_with_UMAP_", cancer, ".txt"), sep = "\t", quote = FALSE, row.names = TRUE, col.names = NA)

    # Add Motif Enrichment Motif Enrichment in Differential Peaks
    if("Motif" %ni% names(projSubsetTCGACancer@peakAnnotation)) {
        projSubsetTCGACancer <- addMotifAnnotations(ArchRProj = projSubsetTCGACancer, motifSet = "cisbp", name = "Motif")
    }

    # chromVAR::getBackgroundPeaks()
    projSubsetTCGACancer <- addBgdPeaks(projSubsetTCGACancer, force = TRUE)

    # ChromVAR
    projSubsetTCGACancer <- addDeviationsMatrix(
      ArchRProj = projSubsetTCGACancer,
      peakAnnotation = "Motif",
      force = TRUE
    )

    saveArchRProject(ArchRProj = projSubsetTCGACancer, outputDirectory = paste0("TCGA_anno_", cancer), load = FALSE)
    # projSubsetTCGACancer <- loadArchRProject(paste0("TCGA_anno_", cancer))

    # Co-accessibility
    projSubsetTCGACancer <- addCoAccessibility(
      ArchRProj = projSubsetTCGACancer,
      reducedDims = "IterativeLSI"
    )

    saveArchRProject(ArchRProj = projSubsetTCGACancer, outputDirectory = paste0("TCGA_anno_", cancer), load = FALSE)
    # projSubsetTCGACancer <- loadArchRProject(paste0("TCGA_anno_", cancer))

}

########################################################################################################################
## SKCM cancer, MIS, CAUSALdb_MISCEAC_F900364_1489
########################################################################################################################

projSubsetTCGASKCM <- loadArchRProject("TCGA_anno_SKCM")

# 读入注释文件
cell_anno_skcm <- fread("cell_annotation_SKCM_CAUSALdb_MISCEAC_F900364_1489.txt")
colnames(cell_anno_skcm)

cell_names <- getCellNames(projSubsetTCGASKCM)

valueRaw <- cell_anno_skcm$value[match(cell_names, paste0("SKCM#", cell_anno_skcm$x_index))]

# 检查匹配率
message("匹配到的细胞数: ", sum(!is.na(valueRaw)), " / ", nrow(cell_anno_skcm))

# 数值转标签：1 -> Enriched, 0 -> Depleted
valueLab <- ifelse(valueRaw == 1, "Enriched",
            ifelse(valueRaw == 0, "Depleted", NA))

# 检查转换结果
table(valueLab, useNA = "ifany")

# 添加到 cellColData
projSubsetTCGASKCM <- addCellColData(
  ArchRProj = projSubsetTCGASKCM,
  data      = valueLab,
  name      = "valueLab",
  cells     = cell_names
)

projSubsetTCGASKCM <- addGroupCoverages(ArchRProj = projSubsetTCGASKCM, groupBy = "valueLab")

projSubsetTCGASKCM <- addImputeWeights(projSubsetTCGASKCM)
# MACS2 software for Peak calling
pathToMacs2 <- findMacs2()

# MACS2
projSubsetTCGASKCM <- addReproduciblePeakSet(
  ArchRProj = projSubsetTCGASKCM,
  groupBy = "SeuratCancerClusters",
  pathToMacs2 = pathToMacs2
)

projSubsetTCGASKCM <- addPeakMatrix(projSubsetTCGASKCM)

getAvailableMatrices(projSubsetTCGASKCM)

saveArchRProject(ArchRProj = projSubsetTCGASKCM, outputDirectory = paste0("TCGA_anno_", cancer), load = FALSE)
# projSubsetTCGASKCM <- loadArchRProject(paste0("TCGA_anno_", cancer))

# 导出文件
umapDF <- projSubsetTCGASKCM@embeddings$CancerUMAP$df
colnames(umapDF) <- c("UMAP_Dimension_1", "UMAP_Dimension_2")
mergedDF <- cbind(
  as.data.frame(projSubsetTCGASKCM@cellColData),
  umapDF[rownames(projSubsetTCGASKCM@cellColData), , drop = FALSE]
)
write.table(mergedDF, file = paste0("cellColData_with_UMAP_", cancer, ".txt"), sep = "\t", quote = FALSE, row.names = TRUE, col.names = NA)

# Add Motif Enrichment Motif Enrichment in Differential Peaks
if("Motif" %ni% names(projSubsetTCGASKCM@peakAnnotation)) {
    projSubsetTCGASKCM <- addMotifAnnotations(ArchRProj = projSubsetTCGASKCM, motifSet = "cisbp", name = "Motif")
}

# chromVAR::getBackgroundPeaks()
projSubsetTCGASKCM <- addBgdPeaks(projSubsetTCGASKCM, force = TRUE)

# ChromVAR
projSubsetTCGASKCM <- addDeviationsMatrix(
  ArchRProj = projSubsetTCGASKCM,
  peakAnnotation = "Motif",
  force = TRUE
)

saveArchRProject(ArchRProj = projSubsetTCGASKCM, outputDirectory = paste0("TCGA_anno_", cancer), load = FALSE)
# projSubsetTCGASKCM <- loadArchRProject(paste0("TCGA_anno_", cancer))

# Co-accessibility
projSubsetTCGASKCM <- addCoAccessibility(
  ArchRProj = projSubsetTCGASKCM,
  reducedDims = "IterativeLSI"
)

saveArchRProject(ArchRProj = projSubsetTCGASKCM, outputDirectory = paste0("TCGA_anno_", cancer), load = FALSE)
# projSubsetTCGASKCM <- loadArchRProject(paste0("TCGA_anno_", cancer))














