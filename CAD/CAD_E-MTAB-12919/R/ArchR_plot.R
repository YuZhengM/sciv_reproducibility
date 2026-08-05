library(ArchR)

label <- "E-MTAB-12919"

# path <- "/public/home/lcq/rgzn/yuzhengmin/keti/topic/comparison_result/scATAC/E-MTAB-12919/ArchR"
path <- "/mnt/h/keti/topic/comparison_result/scATAC/E-MTAB-12919/ArchR"
setwd(path)

# project
proj_info <- loadArchRProject(label)

# Gene
load(paste0(path, "/", label, "_gene_data.rda"))

# 这里将 UMAP 坐标进行替换为已有的坐标信息
proj_info@embeddings$UMAP$df[["IterativeLSI#UMAP_Dimension_1"]] = proj_info@cellColData$UMAP1@values
proj_info@embeddings$UMAP$df[["IterativeLSI#UMAP_Dimension_2"]] = proj_info@cellColData$UMAP2@values

magmaGenes <- c(
  'PPP2R3A',
  'MSL2',
  'PCCB',
  'STAG1',
  'NOS3',
  'ABCA1',
  'SH2B3',
  'ATXN2',
  'FURIN',
  'FES',
  'PLCB1'
)

markerGenes <- c()

for (cellType in c(
    "vCM4",
    "vCM1",
    "vCM2",
    "vCM3_stressed",
    "Purkinje_cell",
    "aCM2",
    "aCM1",
    "aCM3",
    "aCM4",
    "AVN_bundle_cell",
    "AVN_P_cell",
    "SAN_P_cell",
    "EC7_endocardial",
    "EC4_immune",
    "EC1_cap",
    "EC2_cap",
    "EC6_ven",
    "EC5_art",
    "EC3_cap",
    "EC10_CMC-like",
    "EC8_ln"
)) {
    tmpMarkerGenes <- markerList[[cellType]][markerList[[cellType]]$name %in% magmaGenes, ]
    markerGenes <- c(markerGenes, tmpMarkerGenes$name)
}

markerGenes <- unique(markerGenes)
# [1] "NOS3"  "FURIN"

# 热图
heatmapGS <- plotMarkerHeatmap(
  seMarker = markersGS,
  cutOff = "FDR <= 0.01 & Log2FC >= 1.25",
#   labelMarkers = markerGenes,
  transpose = TRUE
)

heatmapGS@row_order <- c(12, 1, 7, 15, 8, 16, 13, 2, 9, 14, 6, 3, 11, 10, 19, 18, 17, 20, 5, 4)

plotPDF(heatmapGS, name = "GeneScores-Marker-Heatmap", width = 10, height = 10, ArchRProj = proj_info, addDOC = FALSE)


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


# Peak
load(paste0(path, "/", label, "_peak_data.rda"))

for (cellType in c("Tumor 1", "Tumor 2", "Tumor 3", "Tumor 4")) {
    p <- plotBrowserTrack(
        ArchRProj = proj_info,
        groupBy = "cell_type",
        geneSymbol = markerGenes,
        features =  getMarkers(markerPeaks, cutOff = "FDR <= 0.01 & Log2FC >= 1", returnGR = TRUE)[cellType],
        upstream = 50000,
        downstream = 50000
    )

    plotPDF(p, name = paste0("Plot-Tracks-With-Features-", cellType), width = 5, height = 5, ArchRProj = proj_info, addDOC = FALSE)
}

ArchRBrowser(proj_info)


############# Additional Params: Group Metadata ###############################
#cell_type	true	Myeloid	#d62728	559	4.824	4367
#cell_type	true	B	#1f77b4	374	5.543	4055.5
#cell_type	true	Plasma B	#c49c94	305	5.5	7101
#cell_type	true	Tfh	#e377c1	4157	5.438	7834
#cell_type	true	Th1	#f7b6d2	312	5.439	5892
#cell_type	true	Th17	#7f7f7f	1804	5.7825	6287
#cell_type	true	Treg	#c7c7c7	4038	6.0135	6279
#cell_type	true	Naive CD4 T	#c5b0d5	3973	5.547	6234
#cell_type	true	Naive CD8 T	#8c564b	2783	5.396	6466
#cell_type	true	CD8 TEx	#aec7e8	4000	5.3385	7486.5
#cell_type	true	Effector CD8 T	#ff7f0e	1162	5.71	6915.5
#cell_type	true	Memory CD8 T	#98df8a	4999	5.618	5931
#cell_type	true	NK1	#ff9896	349	5.897	4448
#cell_type	true	NK2	#9467bd	1181	5.693	4537
#cell_type	true	Endothelial	#ffbb78	512	5.5075	6722
#cell_type	true	Fibroblasts	#2ca02c	1100	4.9645	9976.5
#cell_type	true	Tumor 1	#bcbd22	399	4.445	8076
#cell_type	true	Tumor 2	#dbdb8d	466	4.701	8058.5
#cell_type	true	Tumor 3	#17becf	473	4.39	8763
#cell_type	true	Tumor 4	#9edae5	759	4.651	15678
##############################################################################


# KRT5
# Distance From Center (kb): -150, 20
# chr12:52839242-52934243

# KRT5
# Distance From Center (kb): -9, 5
# chr12:52905242−52919243

# CASC15
# Distance From Center (kb): -20, 550
# chr6:21645002-22215003

# plot Motif
plotVarDev <- getVarDeviations(proj_info, name = "MotifMatrix", plot = TRUE)
plotPDF(plotVarDev, name = "Variable-Motif-Deviation-Scores", width = 5, height = 5, ArchRProj = proj_info, addDOC = FALSE)

# Motif Footprinting
motifPositions <- getPositions(proj_info)
markerMotifs <- unlist(lapply(motifs, function(x) grep(x, names(motifPositions), value = TRUE)))
markerMotifs
#  [1] "JUNB_139"    "FOSL2_105"   "FOSL2_105"   "FOSB_121"    "FOS_137"
#  [6] "FOSL1_142"   "FOSL1_142"   "JUND_124"    "JUNB_139"    "JUN_143"
# [11] "SMARCC1_651" "JUND_124"    "BACH1_130"   "BACH2_113"   "FOSB_121"
# [16] "JDP2_125"
markerMotifsInfo <- getFeatures(proj_info, select = paste(markerMotifs, collapse="|"), useMatrix = "MotifMatrix")

markerMotifsInfo <- grep("z:", markerMotifsInfo, value = TRUE)
markerMotifsInfo

p <- plotGroups(ArchRProj = proj_info,
  groupBy = "cell_type",
  colorBy = "MotifMatrix",
  name = markerMotifsInfo,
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


