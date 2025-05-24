library(ArchR)

label <- "GSE139369"

# path
path <- "/public/home/lcq/rgzn/yuzhengmin/keti/topic/comparison_result/scATAC/GSE139369/ArchR"
setwd(path)

# project
proj_info <- loadArchRProject(label)

# Gene
load(paste0(path, "/", label, "_gene_data.rda"))

# 这里将 UMAP 坐标进行替换为已有的坐标信息
proj_info@embeddings$UMAP$df[["IterativeLSI#UMAP_Dimension_1"]] = proj_info@cellColData$UMAP1@values
proj_info@embeddings$UMAP$df[["IterativeLSI#UMAP_Dimension_2"]] = proj_info@cellColData$UMAP2@values

markerGenesTop2 <- c()
markerGenesTop8 <- c()

for (cellType in names(markerList)) {
    tmpMarkerGenes <- markerList[[cellType]][order(markerList[[cellType]]$MeanDiff, decreasing = TRUE), ]
    if (nrow(tmpMarkerGenes) > 1) {
        markerGenesTop2 <- c(markerGenesTop2, tmpMarkerGenes$name[1:2])
    }
    if (nrow(tmpMarkerGenes) > 7) {
        markerGenesTop8 <- c(markerGenesTop8, tmpMarkerGenes$name[1:8])
    }
}

markerGenesTop2 <- unique(markerGenesTop2)
markerGenesTop8 <- unique(markerGenesTop8)

# 热图
heatmapGS2 <- plotMarkerHeatmap(
  seMarker = markersGS,
  cutOff = "FDR <= 0.01 & Log2FC >= 1.25",
  labelMarkers = markerGenesTop2,
  transpose = TRUE
)

# 热图
heatmapGS8 <- plotMarkerHeatmap(
  seMarker = markersGS,
  cutOff = "FDR <= 0.01 & Log2FC >= 1.25",
  labelMarkers = markerGenesTop8,
  transpose = TRUE
)

# heatmapGS2@row_order <- c(1,2,3,4,5,6,7,8,9,10,11,12,13,14,15,16,17,18,19,20,21,22,23,24,25,26)
# heatmapGS8@row_order <- c(1,2,3,4,5,6,7,8,9,10,11,12,13,14,15,16,17,18,19,20,21,22,23,24,25,26)

plotPDF(heatmapGS2, name = "GeneScores-Marker-Heatmap-Top2", width = 10, height = 7, ArchRProj = proj_info, addDOC = FALSE)
plotPDF(heatmapGS8, name = "GeneScores-Marker-Heatmap-Top8", width = 50, height = 7, ArchRProj = proj_info, addDOC = FALSE)


# 散点图
p <- plotEmbedding(
    ArchRProj = proj_info,
    colorBy = "GeneScoreMatrix",
    name = markerGenesTop2,
    embedding = "UMAP",
    quantCut = c(0.01, 0.95),
    imputeWeights = NULL
)


plotPDF(plotList = p, name = "Plot-UMAP-Marker-Genes-WO-Imputation.pdf", ArchRProj = proj_info, addDOC = FALSE, width = 5, height = 5)






# Peak
load(paste0(path, "/", label, "_peak_data.rda"))

markerPeaksTop3 <- c()
markerPeaksTop8 <- c()

for (cellType in names(markerListPeaks)) {
    tmpMarkerPeaks <- markerListPeaks[[cellType]][order(markerListPeaks[[cellType]]$MeanDiff, decreasing = TRUE), ]
    markerPeaksTop3 <- c(markerPeaksTop3, paste0(tmpMarkerPeaks$seqnames[1:3], ":", tmpMarkerPeaks$start[1:3], "-", tmpMarkerPeaks$end[1:3]))
    markerPeaksTop8 <- c(markerPeaksTop8, paste0(tmpMarkerPeaks$seqnames[1:8], ":", tmpMarkerPeaks$start[1:8], "-", tmpMarkerPeaks$end[1:8]))
}

markerPeaksTop3 <- unique(markerPeaksTop3)
markerPeaksTop8 <- unique(markerPeaksTop8)

heatmapPeaksTop3 <- plotMarkerHeatmap(
  seMarker = markerPeaks,
  cutOff = "FDR <= 0.01 & Log2FC >= 1",
  labelMarkers = markerPeaksTop3,
  transpose = TRUE
)

heatmapPeaksTop8 <- plotMarkerHeatmap(
  seMarker = markerPeaks,
  cutOff = "FDR <= 0.01 & Log2FC >= 1",
  labelMarkers = markerPeaksTop8,
  transpose = TRUE
)

# heatmapPeaksTop2@row_order <- c(7, 10, 11, 3, 6, 14, 9, 2, 13, 16, 8, 15, 1, 12, 5, 4, 17, 18, 19, 20)
# heatmapPeaksTop8@row_order <- c(7, 10, 11, 3, 6, 14, 9, 2, 13, 16, 8, 15, 1, 12, 5, 4, 17, 18, 19, 20)

plotPDF(heatmapPeaksTop3, name = "Peak-Marker-Heatmap-Top3", width = 10, height = 7, ArchRProj = proj_info, addDOC = FALSE)
plotPDF(heatmapPeaksTop8, name = "Peak-Marker-Heatmap-Top8", width = 50, height = 7, ArchRProj = proj_info, addDOC = FALSE)


# cellType <- "Tumor 4"
for (cellType in names(markerList)) {
    tmpMarkerList <- markerList[[cellType]][order(markerList[[cellType]]$MeanDiff, decreasing = TRUE), ]
    if (nrow(tmpMarkerList) > 0) {
        p <- plotBrowserTrack(
            ArchRProj = proj_info,
            groupBy = "cell_type",
            geneSymbol = c(tmpMarkerList$name[1:5]),
            features =  getMarkers(markerPeaks, cutOff = "FDR <= 0.01 & Log2FC >= 1", returnGR = TRUE)[cellType],
            upstream = 50000,
            downstream = 50000
        )

        plotPDF(p, name = paste0("Plot-Tracks-With-Features-", cellType), width = 5, height = 5, ArchRProj = proj_info, addDOC = FALSE)
    }
}


# plot Motif
plotVarDev <- getVarDeviations(proj_info, name = "MotifMatrix", plot = TRUE)
plotPDF(plotVarDev, name = "Variable-Motif-Deviation-Scores", width = 5, height = 5, ArchRProj = proj_info, addDOC = FALSE)


motifs <- c("SPIB", "SPI1", "CEBPA", "CEBPB", "JUNB", "FOSL1")
markerMotifs <- getFeatures(proj_info, select = paste(motifs, collapse="|"), useMatrix = "MotifMatrix")

markerMotifs <- grep("z:", markerMotifs, value = TRUE)
markerMotifs

p <- plotGroups(ArchRProj = proj_info,
  groupBy = "cell_type",
  colorBy = "MotifMatrix",
  name = markerMotifs,
  imputeWeights = getImputeWeights(proj_info)
)

p2 <- lapply(seq_along(p), function(x){
  if(x != 1){
    p[[x]] + guides(color = "none", fill = "none") +
    theme_ArchR(baseSize = 6) +
    theme(plot.margin = unit(c(0.1, 0.1, 0.1, 0.1), "cm")) +
    theme(
        axis.text.y=element_blank(),
        axis.ticks.y=element_blank(),
        axis.title.y=element_blank()
    ) + ylab("")
  }else{
    p[[x]] + guides(color = "none", fill = "none") +
    theme_ArchR(baseSize = 6) +
    theme(plot.margin = unit(c(0.1, 0.1, 0.1, 0.1), "cm")) +
    theme(
        axis.ticks.y=element_blank(),
        axis.title.y=element_blank()
    ) + ylab("")
  }
})
do.call(cowplot::plot_grid, c(list(nrow = 1, rel_widths = c(2, rep(1, length(p2) - 1))),p2))

plotPDF(p, name = "Plot-Groups-Deviations-w-Imputation", width = 5, height = 5, ArchRProj = proj_info, addDOC = FALSE)



# Motif Footprinting
motifPositions <- getPositions(proj_info)
markerMotifs <- unlist(lapply(motifs, function(x) grep(x, names(motifPositions), value = TRUE)))
markerMotifs

if(is.null(proj_info@projectMetadata$GroupCoverages$cell_type)){
  proj_info <- addGroupCoverages(ArchRProj = proj_info, groupBy = "cell_type")
}

seFoot <- getFootprints(
  ArchRProj = proj_info,
  positions = motifPositions[markerMotifs],
  groupBy = "cell_type"
)


plotFootprints(
  seFoot = seFoot,
  ArchRProj = proj_info,
  normMethod = "Subtract",
  plotName = "Footprints-Subtract-Bias",
  addDOC = FALSE,
  smoothWindow = 5
)

plotFootprints(
  seFoot = seFoot,
  ArchRProj = proj_info,
  normMethod = "Divide",
  plotName = "Footprints-Divide-Bias",
  addDOC = FALSE,
  smoothWindow = 5
)

plotFootprints(
  seFoot = seFoot,
  ArchRProj = proj_info,
  normMethod = "None",
  plotName = "Footprints-No-Normalization",
  addDOC = FALSE,
  smoothWindow = 5
)

seTSS <- getFootprints(
  ArchRProj = proj_info,
  positions = GRangesList(TSS = getTSS(proj_info)),
  groupBy = "cell_type",
  flank = 2000
)

plotFootprints(
  seFoot = seTSS,
  ArchRProj = proj_info,
  normMethod = "None",
  plotName = "TSS-No-Normalization",
  addDOC = FALSE,
  flank = 2000,
  flankNorm = 100
)


p <- plotBrowserTrack(
    ArchRProj = proj_info,
    groupBy = "cell_type",
    geneSymbol = markerGenesTop8,
    upstream = 50000,
    downstream = 50000,
    loops = getCoAccessibility(proj_info)
)

plotPDF(plotList = p, name = "Plot-Tracks-Marker-Genes-with-CoAccessibility.pdf", ArchRProj = proj_info, addDOC = FALSE, width = 5, height = 5)


# Trajectory

type_colors <- c("#1f77b4", "#aec7e8", "#ff7f0e", "#ffbb78", "#2ca02c", "#98df8a", "#d62728", "#ff9896",
                 "#9467bd", "#c5b0d5", "#8c564b", "#c49c94", "#e377c1", "#f7b6d2", "#7f7f7f", "#c7c7c7",
                 "#bcbd22", "#dbdb8d", "#17becf", "#9edae5")
cell_types <- c('B', 'CD8 TEx', 'Effector CD8 T', 'Endothelial', 'Fibroblasts', 'Memory CD8 T', 'Myeloid',
                'NK1', 'NK2', 'Naive CD4 T', 'Naive CD8 T', 'Plasma B', 'Tfh', 'Th1', 'Th17',
                'Treg', 'Tumor 1', 'Tumor 2', 'Tumor 3', 'Tumor 4')
disc_pal <- setNames(type_colors, cell_types)

p <- plotEmbedding(ArchRProj = proj_info, colorBy = "cellColData", pal = disc_pal, name = "cell_type", embedding = "UMAP")
plotPDF(p, name = "Plot-UMAP.pdf", ArchRProj = proj_info, addDOC = FALSE, width = 5, height = 5)

trajectory <- c("Endothelial", "Fibroblasts", "Tumor 1", "Tumor 2", "Tumor 3", "Tumor 4")

proj_info <- addTrajectory(
    ArchRProj = proj_info,
    name = "Tumor",
    groupBy = "cell_type",
    trajectory = trajectory,
    embedding = "UMAP",
    force = TRUE
)

# each cell has a unique pseudotime value between 0 and 100
head(proj_info$Tumor[!is.na(proj_info$Tumor)])

p <- plotTrajectory(proj_info, trajectory = "Tumor", colorBy = "cellColData", name = "Tumor")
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



