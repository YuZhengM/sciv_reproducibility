library(ArchR)

label <- "GSE174367_alzheimer"
subLabel <- "ArchRSubset_cell_type"

# path <- "/public/home/lcq/rgzn/yuzhengmin/keti/topic/comparison_result/scATAC/GSE174367/ArchR"
path <- "/mnt/l/keti/topic/comparison_result/scATAC/GSE174367/ArchR"
setwd(path)

# project
proj_info <- loadArchRProject(subLabel)

# 这里将 UMAP 坐标进行替换为已有的坐标信息
proj_info@embeddings$UMAP$df[["IterativeLSI#UMAP_Dimension_1"]] = proj_info@cellColData$UMAP1@values
proj_info@embeddings$UMAP$df[["IterativeLSI#UMAP_Dimension_2"]] = proj_info@cellColData$UMAP2@values

magmaGenes <- c(
  'SPOCK3',
  'ARID3A',
  'TOMM40',
  'CEACAM22P',
  'MS4A4A',
  'GPATCH8',
  'QPCTL',
  'FAM171A2',
  'ITGA2B',
  'SYMPK',
  'HIF3A',
  'ENSG00000269124',
  'ZNF234',
  'SLC24A4',
  'ENSG00000289428',
  'ZNF227',
  'PRKD2',
  'MS4A6A',
  'ZNF225',
  'ZNF235',
  'ZNF226',
  'ENSG00000231412',
  'PSG6',
  'ENSG00000282943',
  'ENSG00000236911',
  'CR1',
  'CATSPERB',
  'PSG2',
  'ANO5',
  'MS4A4E',
  'GIPR',
  'PSG4',
  'PSG8',
  'ENSG00000287962',
  'SHARPIN',
  'OPLAH',
  'EML2',
  'GRN',
  'R3HDM4',
  'LIPE-AS1',
  'CEACAM1',
  'ENSG00000268833',
  'CLPTM1',
  'ENSG00000227606',
  'NECTIN2',
  'CR1L',
  'PSG11',
  'ZNF225-AS1',
  'ZNF224',
  'RUNDC3A',
  'MROH1',
  'MED16',
  'AZU1',
  'DACT3',
  'CEACAMP7',
  'PALM',
  'APOC1P1',
  'NPAS1',
  'EML2-AS1',
  'FOSB',
  'ERCC1',
  'HNRNPMP2',
  'ENSG00000275862',
  'MISP',
  'STRN4',
  'APOE',
  'BCAM',
  'ENSG00000280087'
)

# Gene
load(paste0(path, "/", label, "_gene_data_cell_type.rda"))

markerGenes <- markerList[["MG"]][markerList[["MG"]]$name %in% magmaGenes, ]$name
# [1] "ERCC1"   "MS4A4A"  "CEACAM1" "SLC24A4" "MS4A6A"  "APOE"    "NECTIN2"
# [8] "ARID3A"  "STRN4"   "BCAM"

markerGenesTop8 <- c()

for (cellType in names(markerList)) {
    tmpMarkerGenes <- markerList[[cellType]][order(markerList[[cellType]]$MeanDiff, decreasing = TRUE), ]
    markerGenesTop8 <- c(markerGenesTop8, tmpMarkerGenes$name[1:8])
}

markerGenesTop8 <- c(markerGenesTop8, markerGenes)
markerGenesTop8 <- unique(markerGenesTop8)

# 热图
heatmapGS8 <- plotMarkerHeatmap(
  seMarker = markersGS,
  cutOff = "FDR <= 0.01 & Log2FC >= 1.25",
  labelMarkers = markerGenesTop8,
  transpose = TRUE
)

heatmapGS8@row_order <- c(6, 1, 7, 5, 3, 2, 4)

plotPDF(heatmapGS8, name = "GeneScores-Marker-Heatmap-Top8", width = 10, height = 6, ArchRProj = proj_info, addDOC = FALSE)


proj_info <- addImputeWeights(proj_info)

# 散点图
p <- plotEmbedding(
    ArchRProj = proj_info,
    colorBy = "GeneScoreMatrix",
    name = markerGenes,
    embedding = "UMAP",
    quantCut = c(0.01, 0.95),
    imputeWeights = getImputeWeights(proj_info)
)

plotPDF(plotList = p, name = "Plot-UMAP-Marker-Genes-W-Imputation.pdf", ArchRProj = proj_info, addDOC = FALSE, width = 5, height = 5)

##################################################### sub_cell_type #########################################################

# Gene
load(paste0(path, "/", label, "_gene_data_sub_cell_type.rda"))

markerGenes <- markerList[["MG"]][markerList[["MG"]]$name %in% magmaGenes, ]$name
#[1] "MS4A6A"  "SLC24A4" "CEACAM1" "MS4A4A"  "APOE"    "ARID3A"  "BCAM"

markerGenesTop8 <- c()

for (cellType in names(markerList)) {
    tmpMarkerGenes <- markerList[[cellType]][order(markerList[[cellType]]$MeanDiff, decreasing = TRUE), ]
    markerGenesTop8 <- c(markerGenesTop8, tmpMarkerGenes$name[1:8])
}

markerGenesTop8 <- c(markerGenesTop8, markerGenes)
markerGenesTop8 <- unique(markerGenesTop8)

# 热图
heatmapGS8 <- plotMarkerHeatmap(
  seMarker = markersGS,
  cutOff = "FDR <= 0.01 & Log2FC >= 1.25",
  labelMarkers = markerGenesTop8,
  transpose = TRUE
)

heatmapGS8@row_order <- c(6, 1, 7, 5, 3, 2, 4)

plotPDF(heatmapGS8, name = "GeneScores-Marker-Heatmap-Top8", width = 10, height = 6, ArchRProj = proj_info, addDOC = FALSE)


proj_info <- addImputeWeights(proj_info)

# 散点图
p <- plotEmbedding(
    ArchRProj = proj_info,
    colorBy = "GeneScoreMatrix",
    name = markerGenes,
    embedding = "UMAP",
    quantCut = c(0.01, 0.95),
    imputeWeights = getImputeWeights(proj_info)
)

plotPDF(plotList = p, name = "Plot-UMAP-Marker-Genes-W-Imputation.pdf", ArchRProj = proj_info, addDOC = FALSE, width = 5, height = 5)

# Trajectory
trajectory <- c('MG.a', 'MG.b', 'MG.c', 'MG.d', 'MG.e')

proj_info <- addTrajectory(
    ArchRProj = proj_info,
    name = "MG",
    groupBy = "sub_cell_type",
    trajectory = trajectory,
    embedding = "UMAP",
    force = TRUE
)

# each cell has a unique pseudotime value between 0 and 100
head(proj_info$Tumor[!is.na(proj_info$MG)])

p <- plotTrajectory(proj_info, trajectory = "MG", colorBy = "cellColData", name = "MG")
plotPDF(p, name = "Plot-Tumor-Traj-UMAP.pdf", ArchRProj = proj_info, addDOC = FALSE, width = 5, height = 5)



# cellType <- "Tumor 4"
for (cellType in trajectory) {
    genes = c(markerList[[cellType]][order(markerList[[cellType]]$MeanDiff, decreasing = TRUE), ]$name[1:8])
    for (gene in genes) {
        p1 <- plotTrajectory(proj_info, trajectory = "Tumor", colorBy = "GeneScoreMatrix", name = gene, continuousSet = "horizonExtra")
        plotPDF(p1, name = paste0("Plot-Tumor-Traj-GeneScoreMatrix-UMAP-", cellType, "-", gene,".pdf"), ArchRProj = proj_info, addDOC = FALSE, width = 5, height = 5)
    }
}


trajMM  <- getTrajectory(ArchRProj = proj_info, name = "Tumor", useMatrix = "MotifMatrix", log2Norm = FALSE, trajectoryLabel = "cell_type")
p1 <- plotTrajectoryHeatmap(trajMM, pal = paletteContinuous(set = "solarExtra"), colorColumns = TRUE, columnPal = paletteDiscrete(values = unique(colData(trajMM)$label)))

trajGSM <- getTrajectory(ArchRProj = proj_info, name = "Tumor", useMatrix = "GeneScoreMatrix", log2Norm = TRUE, trajectoryLabel = "cell_type")
p2 <- plotTrajectoryHeatmap(trajGSM,  pal = paletteContinuous(set = "horizonExtra"), colorColumns = TRUE, columnPal = paletteDiscrete(values = unique(colData(trajGSM)$label)))

trajPM  <- getTrajectory(ArchRProj = proj_info, name = "Tumor", useMatrix = "PeakMatrix", log2Norm = TRUE, trajectoryLabel = "cell_type")
p4 <- plotTrajectoryHeatmap(trajPM, pal = paletteContinuous(set = "solarExtra"), colorColumns = TRUE, columnPal = paletteDiscrete(values = unique(colData(trajPM)$label)))
plotPDF(p1, p2, p4, name = "Plot-Tumor-Traj-Heatmaps.pdf", ArchRProj = proj_info, addDOC = FALSE, width = 6, height = 8)



