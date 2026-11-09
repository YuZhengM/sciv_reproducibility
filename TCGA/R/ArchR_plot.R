library(ArchR)

label <- "TCGA_anno"

path <- "/public/home/lcq/yuzhengmin/data/keti/topic/comparison_result/scATAC/TCGA/ArchR"
# path <- "/mnt/h/keti/topic/comparison_result/scATAC/TCGA/ArchR"
setwd(path)

# project
projSubsetTCGA <- loadArchRProject(label)

# Gene
load(paste0(path, "/", label, "_gene_data.rda"))

# 这里将 UMAP 坐标进行替换为已有的坐标信息
projSubsetTCGA@embeddings$UMAP$df[["IterativeLSI#UMAP_Dimension_1"]] = projSubsetTCGA@cellColData$UMAP1@values
projSubsetTCGA@embeddings$UMAP$df[["IterativeLSI#UMAP_Dimension_2"]] = projSubsetTCGA@cellColData$UMAP2@values

# Peak
load(paste0(path, "/", label, "_peak_data.rda"))

markerGenes <- c(
    "KRT20", "KRT12", "KRT14",
    "AR", "AZGP1", "IL24", "USP22",
    "AXIN2", "RNF43", "EPCAM", "HOXB9", "VIL1", "PHGR1",
    "CEACAM18", "MUC17",
    "GRIA2", "GRIK1", "MIR124-2HG", "NLGN4X", "GABRB1",
    "METRN",
    "PKD2", "PKHD1", "HNF1B", "PAX2", "ABCC6",
    "EPHA7", "NR1H4", "MIR10B",
    "NKX2-1", "NKX2-8", "SFTPA2", "SFTA3", "FOXA1", "IGF1", "MTDH",
    "TRPM1", "CYSLTR2", "SLC45A2", "SLC24A5", "OCA2", "BANCR", "POU3F1",
    "PRAME", "SNAI2", "DLC1",
    "SLC17A1", "SLC17A3", "SLC17A2", "CYS1",
    "UGT1A9", "UGT1A7", "COL4A3"
)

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

load(paste0(path, "/", label, "_peak_data.rda"))

projSubsetTCGA <- addPeakSet(
    ArchRProj = projSubsetTCGA,
    peakSet = markerListPeaks
)

# Co-accessibility
projSubsetTCGA <- addCoAccessibility(
    ArchRProj = projSubsetTCGA,
    reducedDims = "IterativeLSI"
)

p <- plotBrowserTrack(
    ArchRProj = projSubsetTCGA,
    groupBy = "cell_type",
    geneSymbol = markerGenes,
    upstream = 25000,
    downstream = 25000,
    loops = getCoAccessibility(projSubsetTCGA)
)

plotPDF(p, name = paste0("Plot-Tracks-With-CoAccessibility"), width = 5, height = 5, ArchRProj = projSubsetTCGA, addDOC = FALSE)

############# Additional Params: Group Metadata ###############################
##
##############################################################################

projSubsetTCGACancerSKCM <- loadArchRProject("TCGA_anno_SKCM")
p <- plotBrowserTrack(
    ArchRProj = projSubsetTCGACancerSKCM,
    groupBy = "SeuratCancerClusters",
    geneSymbol = c("SLC45A2", "PRAME"),
    upstream = 25000,
    downstream = 25000
)
plotPDF(p, name = paste0("Plot-Tracks-With-CoAccessibility-SKCM"), width = 5, height = 5, ArchRProj = projSubsetTCGACancerSKCM, addDOC = FALSE)

projSubsetTCGACancerKIRC <- loadArchRProject("TCGA_anno_KIRC")
p <- plotBrowserTrack(
    ArchRProj = projSubsetTCGACancerKIRC,
    groupBy = "SeuratCancerClusters",
    geneSymbol = c("PAX2", "EPHA7"),
    upstream = 25000,
    downstream = 25000
)
plotPDF(p, name = paste0("Plot-Tracks-With-CoAccessibility-KIRC"), width = 5, height = 5, ArchRProj = projSubsetTCGACancerKIRC, addDOC = FALSE)

projSubsetTCGACancerKIRP <- loadArchRProject("TCGA_anno_KIRP")
p <- plotBrowserTrack(
    ArchRProj = projSubsetTCGACancerKIRP,
    groupBy = "SeuratCancerClusters",
    geneSymbol = c("SLC17A1", "UGT1A9"),
    upstream = 25000,
    downstream = 25000
)
plotPDF(p, name = paste0("Plot-Tracks-With-CoAccessibility-KIRP"), width = 5, height = 5, ArchRProj = projSubsetTCGACancerKIRP, addDOC = FALSE)

############# Additional Params: Group Metadata ###############################
## SKCM, MIS
##############################################################################

projSubsetTCGACancerSKCM <- loadArchRProject("TCGA_anno_SKCM")
p <- plotBrowserTrack(
    ArchRProj = projSubsetTCGACancerSKCM,
    groupBy = "SeuratCancerClusters",
    geneSymbol = c("SLC45A2", "BRAF", "PRAME", "NRAS", "NF1", "KIT", "CDKN2A", "MITF", "BAP1", "TERT", "PTPN1", "CTNNB1",
                   "DROSHA", "MLLT10", "RAC1", "TP53", "HERC2", "OCA2", "AXL"),
    upstream = 25000,
    downstream = 25000
)
plotPDF(p, name = paste0("Plot-Tracks-With-CoAccessibility-SKCM"), width = 5, height = 5, ArchRProj = projSubsetTCGACancerSKCM, addDOC = FALSE)

projSubsetTCGACancerSKCMMIS <- loadArchRProject("TCGA_anno_SKCM_MIS")
p <- plotBrowserTrack(
    ArchRProj = projSubsetTCGACancerSKCMMIS,
    groupBy = "valueLab",
    geneSymbol = c("SLC45A2", "BRAF", "PRAME", "NRAS", "NF1", "KIT", "CDKN2A", "MITF", "BAP1", "TERT", "PTPN1", "CTNNB1",
                   "DROSHA", "MLLT10", "RAC1", "TP53", "HERC2", "OCA2", "AXL"),
    upstream = 25000,
    downstream = 25000
)
plotPDF(p, name = paste0("Plot-Tracks-With-CoAccessibility-SKCM_MIS"), width = 5, height = 5, ArchRProj = projSubsetTCGACancerSKCMMIS, addDOC = FALSE)



############# Additional Params: Group Metadata ###############################
## SKCM, trajectory
##############################################################################

p <- plotEmbedding(ArchRProj = projSubsetTCGACancerSKCM, colorBy = "cellColData", name = "SeuratCancerClusters", embedding = "CancerUMAP")
plotPDF(p, name = "Plot-UMAP.pdf", ArchRProj = projSubsetTCGACancerSKCM, addDOC = FALSE, width = 5, height = 5)

projSubsetTCGACancerSKCM <- addTrajectory(
    ArchRProj = projSubsetTCGACancerSKCM,
    name = "SKCM_cells_trajectory",
    groupBy = "SeuratCancerClusters",
    trajectory = unique(projSubsetTCGACancerSKCM$SeuratCancerClusters), # tmp, no true
    embedding = "CancerUMAP",
    force = TRUE
)

# each cell has a unique pseudotime value between 0 and 100
head(projSubsetTCGACancerSKCM$SKCM_cells_trajectory[!is.na(projSubsetTCGACancerSKCM$SKCM_cells_trajectory)])

p <- plotTrajectory(projSubsetTCGACancerSKCM, trajectory = "SKCM_cells_trajectory", colorBy = "cellColData", name = "SKCM_cells_trajectory", embedding = "CancerUMAP")
plotPDF(p, name = "Plot-SKCM_cells_trajectory-Traj-UMAP.pdf", ArchRProj = projSubsetTCGACancerSKCM, addDOC = FALSE, width = 5, height = 5)

# proj_info <- addImputeWeights(proj_info)

# cellType <- "Tumor 4"
for (gene in markerGenes) {
    p1 <- plotTrajectory(proj_info, trajectory = "Tumor", colorBy = "GeneScoreMatrix", name = gene, continuousSet = "horizonExtra")
    plotPDF(p1, name = paste0("Plot-Tumor-Traj-GeneScoreMatrix-UMAP-", gene,".pdf"), ArchRProj = proj_info, addDOC = FALSE, width = 5, height = 5)
}

trajMM  <- getTrajectory(ArchRProj = proj_info, name = "Tumor", useMatrix = "MotifMatrix", log2Norm = FALSE, trajectoryLabel = "cell_type")
p1 <- plotTrajectoryHeatmap(trajMM, pal = paletteContinuous(set = "solarExtra"), labelTop = 50, colorColumns = TRUE, columnPal = paletteDiscrete(values = unique(colData(trajMM)$label)))

geneLabelMarkers <- rownames(trajGSM)[grep(paste(markerGenes, collapse = "|"), rownames(trajGSM))]
trajGSM <- getTrajectory(ArchRProj = proj_info, name = "Tumor", useMatrix = "GeneScoreMatrix", log2Norm = TRUE, trajectoryLabel = "cell_type")
p2 <- plotTrajectoryHeatmap(trajGSM,  pal = paletteContinuous(set = "horizonExtra"), labelMarkers =  geneLabelMarkers, labelTop = 50, colorColumns = TRUE, columnPal = paletteDiscrete(values = unique(colData(trajGSM)$label)))

trajPM  <- getTrajectory(ArchRProj = proj_info, name = "Tumor", useMatrix = "PeakMatrix", log2Norm = TRUE, trajectoryLabel = "cell_type")
p4 <- plotTrajectoryHeatmap(trajPM, pal = paletteContinuous(set = "solarExtra"), labelTop = 50, colorColumns = TRUE, columnPal = paletteDiscrete(values = unique(colData(trajPM)$label)))
plotPDF(p1, p2, p4, name = "Plot-Tumor-Traj-Heatmaps.pdf", ArchRProj = proj_info, addDOC = FALSE, width = 6, height = 10)

plotPDF(p2, name = "Plot-Tumor-Traj-Heatmaps-GeneScoreMatrix.pdf", ArchRProj = proj_info, addDOC = FALSE, width = 6, height = 10)

