library(ArchR)

label <- "GSE139369_B"

# path <- "/public/home/lcq/rgzn/yuzhengmin/keti/topic/comparison_result/scATAC/GSE139369_B/ArchR"
path <- "/mnt/h/keti/topic/comparison_result/scATAC/GSE139369_B/ArchR"
setwd(path)

# project
proj_info <- loadArchRProject(label)

# Gene
load(paste0(path, "/", label, "_gene_data.rda"))

# 这里将 UMAP 坐标进行替换为已有的坐标信息
proj_info@embeddings$UMAP$df[["IterativeLSI#UMAP_Dimension_1"]] = proj_info@cellColData$UMAP1@values
proj_info@embeddings$UMAP$df[["IterativeLSI#UMAP_Dimension_2"]] = proj_info@cellColData$UMAP2@values

magmaGenes <- c(
  'MECOM', 'LINC02299', 'TRIM31-AS1', 'Y_RNA', 'HLA-F-AS1', 'ENSG00000259309', 'ENSG00000230499', 'ENSG00000259222',
  'ENSG00000271727', 'LINC01622', 'CEP164', 'HCP5B', 'HLA-DQA1', 'IRX2', 'ACOXL-AS1', 'MICE', 'TRIP12',
  'ENSG00000288805', 'BCL2', 'PADI4', 'LINC01924', 'ENSG00000286388', 'ENSG00000285799', 'SP140', 'LRRIQ4', 'PITPNB',
  'DUSP22', 'AMD1', 'LRRC34', 'LINC01538', 'HLA-V', 'EXOC2', 'RNF214', 'ZNRF3-IT1', 'DDX6', 'EWSAT1', 'SYNE3',
  'ENSG00000289525', 'LARP6', 'HEPACAM', 'PKD1L1', 'LRRC49', 'KPNA7', 'FERMT2', 'ENSG00000269984', 'ENSG00000278376',
  'ENSG00000288520', 'BCL2L11', 'HLA-DQB1-AS1', 'CHEK2', 'ZFP57', 'DRAIC', 'TRIM10', 'SP140L', 'PAQR5', 'LINC01911',
  'ENSG00000286301', 'PSMD1', 'LARGE1', 'ENSG00000269889', 'TCN2', 'TSBP1-AS1', 'HLA-DQB1', 'DNER', 'TRIM26', 'TERC',
  'CDK19', 'ENSG00000287772', 'LINC01511', 'TERT', 'SEC62', 'MICC', 'SP110', 'TRIM15', 'MYNN', 'IRF4', 'TRIM31',
  'HLA-F', 'ENSG00000285016', 'TMPOP1', 'ACOXL', 'ENSG00000285761', 'CECR2', 'GRAMD1B', 'CLPTM1L', 'ENSG00000229118',
  'HLA-DRB6', 'ENSG00000137808', 'ANAPC1', 'HCG17', 'CNTN4', 'HLA-DRB9', 'HORMAD2', 'BACE1', 'RCC2', 'NOX5', 'BMF',
  'FGGY', 'ENSG00000219150', 'CCDC117', 'MIR4435-2HG', 'PAIP1P1', 'ZNRF3', 'ENSG00000286364', 'ACTRT3', 'MOG',
  'HLA-DRB1', 'DZIP3', 'SMURF1', 'SAMD7', 'IPCEF1', 'HORMAD2-AS1', 'TTC28'
)

markerGenes <- c()

for (cellType in c("HSC", "LMPP", "CLP", "Pro-B", "Pre-B", "Naive B", "Memory B", "Plasma B")) {
    tmpMarkerGenes <- markerList[[cellType]][markerList[[cellType]]$name %in% magmaGenes, ]
    markerGenes <- c(markerGenes, tmpMarkerGenes$name)
}

markerGenes <- unique(markerGenes)
#  [1] "MECOM"       "TRIM10"      "IRX2"        "PADI4"       "TCN2"
#  [6] "TERT"        "PKD1L1"      "HLA-DQA1"    "LARGE1"      "HLA-DQB1"
# [11] "SP140"       "SAMD7"       "LRRIQ4"      "CHEK2"       "SP140L"
# [16] "MIR4435-2HG"

markerGenesTop2 <- c()

for (cellType in names(markerList)) {
    tmpMarkerGenes <- markerList[[cellType]][order(markerList[[cellType]]$MeanDiff, decreasing = TRUE), ]
    markerGenesTop2 <- c(markerGenesTop2, tmpMarkerGenes$name[1])
}

markerGenes <- unique(c(markerGenesTop2, markerGenes))

# 热图
heatmapGS <- plotMarkerHeatmap(
  seMarker = markersGS,
  cutOff = "FDR <= 0.01 & Log2FC >= 1.25",
  labelMarkers = markerGenes,
  transpose = TRUE
)

heatmapGS@row_order <- c(2, 3, 1, 8, 7, 5, 4, 6)

plotPDF(heatmapGS, name = "GeneScores-Marker-Heatmap", width = 10, height = 5, ArchRProj = proj_info, addDOC = FALSE)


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

for (cellType in c("Pro-B", "Pre-B", "Naive B", "Memory B", "Plasma B")) {

    tmpMarkerGenes <- markerList[[cellType]][order(markerList[[cellType]]$MeanDiff, decreasing = TRUE), ]

    p <- plotBrowserTrack(
        ArchRProj = proj_info,
        groupBy = "cell_type",
        geneSymbol = tmpMarkerGenes$name[1:5],
        features =  getMarkers(markerPeaks, cutOff = "FDR <= 0.01 & Log2FC >= 1", returnGR = TRUE)[cellType],
        upstream = 50000,
        downstream = 50000
    )

    plotPDF(p, name = paste0("Plot-Tracks-With-Features-", cellType), width = 5, height = 5, ArchRProj = proj_info, addDOC = FALSE)
}

ArchRBrowser(proj_info)


############# Additional Params: Group Metadata ###############################
#cell_type	true	HSC	#272E6A	2740	2.783	3907.5
#cell_type	true	LMPP	#208A42	2173	2.604	5192
#cell_type	true	CLP	#D51F26	461	2.577	4672
#cell_type	true	Pro-B	#C06CAB	2099	2.859	4477
#cell_type	true	Pre-B	#8A9FD1	229	2.698	6041
#cell_type	true	Memory B	#89288F	1410	2.535	5464
#cell_type	true	Naive B	#F47D2B	3224	2.725	4785
#cell_type	true	Plasma B	#FEE500	237	2.788	7295
##############################################################################



################################## no-exec-start ######################################

# plot Motif
plotVarDev <- getVarDeviations(proj_info, name = "MotifMatrix", plot = TRUE)
plotPDF(plotVarDev, name = "Variable-Motif-Deviation-Scores", width = 5, height = 5, ArchRProj = proj_info, addDOC = FALSE)

# Motif Footprinting
motifPositions <- getPositions(proj_info)
motifs <- c("FOSL1", "FOSL2", "JUN", "SMARCC1", "JUND")
markerMotifs <- unlist(lapply(motifs, function(x) grep(x, names(motifPositions), value = TRUE)))
markerMotifs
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
type_colors <- c("#1f77b4", "#aec7e8", "#ff7f0e", "#ffbb78", "#2ca02c", "#98df8a", "#d62728", "#ff9896")
cell_types <- c("HSC", "LMPP", "CLP", "Pro-B", "Pre-B", "Naive B", "Memory B", "Plasma B")
disc_pal <- setNames(type_colors, cell_types)

p <- plotEmbedding(ArchRProj = proj_info, colorBy = "cellColData", pal = disc_pal, name = "cell_type", embedding = "UMAP")
plotPDF(p, name = "Plot-UMAP.pdf", ArchRProj = proj_info, addDOC = FALSE, width = 5, height = 5)

################################## no-exec-end ######################################

trajectory <- c("HSC", "LMPP", "CLP", "Pro-B", "Pre-B", "Naive B", "Memory B", "Plasma B")

proj_info <- addTrajectory(
    ArchRProj = proj_info,
    name = "B",
    groupBy = "cell_type",
    trajectory = trajectory,
    embedding = "UMAP",
    force = TRUE
)

# each cell has a unique pseudotime value between 0 and 100
head(proj_info$B[!is.na(proj_info$B)])

p <- plotTrajectory(proj_info, trajectory = "B", colorBy = "cellColData", name = "B")
plotPDF(p, name = "Plot-B-Traj-UMAP.pdf", ArchRProj = proj_info, addDOC = FALSE, width = 5, height = 5)

monocle_B_solo <- getMonocleTrajectories(
    ArchRProj = proj_info,
    name = "Monocle_B",
    useGroups = trajectory,
    groupBy = "cell_type",
    principalGroup = "HSC",
    embedding = "UMAP",
    clusterParams = list(k = 100),
    seed = 4
)

proj_info <- addMonocleTrajectory(
    ArchRProj = proj_info,
    name = "Monocle_B_solo",
    useGroups = trajectory,
    groupBy = "cell_type",
    monocleCDS = monocle_B_solo,
    force = TRUE
)

# each cell has a unique pseudotime value between 0 and 100
head(proj_info$Monocle_B_solo)

p_B_solo <- plotTrajectory(proj_info, trajectory = "Monocle_B_solo", colorBy = "cellColData", name = "Monocle_B_solo", addArrow = FALSE)
plotPDF(p_B_solo, name = "Plot-B-Traj-Monocle_B_solo-UMAP.pdf", ArchRProj = proj_info, addDOC = FALSE, width = 5, height = 5)

write.table(proj_info@cellColData, file = paste0(path, "/cell_anno_with_pseudo_time.txt"), sep = '\t', row.names=T, col.names=T, quote = F)

# proj_info <- addImputeWeights(proj_info)

# cellType <- "Pre-B"
for (gene in markerGenes) {
    p1 <- plotTrajectory(proj_info, trajectory = "Monocle_B_solo", colorBy = "GeneScoreMatrix", name = gene, continuousSet = "horizonExtra")
    plotPDF(p1, name = paste0("Plot-Monocle_B_solo-Traj-GeneScoreMatrix-UMAP-", gene,".pdf"), ArchRProj = proj_info, addDOC = FALSE, width = 5, height = 5)
}

trajMM <- getTrajectory(ArchRProj = proj_info, name = "B", useMatrix = "MotifMatrix", log2Norm = FALSE, trajectoryLabel = "cell_type")
p1 <- plotTrajectoryHeatmap(trajMM, pal = paletteContinuous(set = "solarExtra"), labelTop = 50, colorColumns = TRUE, columnPal = paletteDiscrete(values = unique(colData(trajMM)$label)))
plotPDF(p1, name = "Plot-B-Traj-MotifMatrix-Heatmaps.pdf", ArchRProj = proj_info, addDOC = FALSE, width = 6, height = 10)

trajGSM <- getTrajectory(ArchRProj = proj_info, name = "B", useMatrix = "GeneScoreMatrix", log2Norm = TRUE, trajectoryLabel = "cell_type")
geneLabelMarkers <- rownames(trajGSM)[grep(paste(markerGenes, collapse = "|"), rownames(trajGSM))]
p2 <- plotTrajectoryHeatmap(trajGSM,  pal = paletteContinuous(set = "horizonExtra"), labelMarkers =  geneLabelMarkers, labelTop = 50, colorColumns = TRUE, columnPal = paletteDiscrete(values = unique(colData(trajGSM)$label)))
plotPDF(p2, name = "Plot-B-Traj-GeneScoreMatrix-Heatmaps.pdf", ArchRProj = proj_info, addDOC = FALSE, width = 6, height = 10)

trajPM <- getTrajectory(ArchRProj = proj_info, name = "B", useMatrix = "PeakMatrix", log2Norm = TRUE, trajectoryLabel = "cell_type")
p4 <- plotTrajectoryHeatmap(trajPM, pal = paletteContinuous(set = "solarExtra"), colorColumns = TRUE, columnPal = paletteDiscrete(values = unique(colData(trajPM)$label)))
plotPDF(p4, name = "Plot-B-Traj-PeakMatrix-Heatmaps.pdf", ArchRProj = proj_info, addDOC = FALSE, width = 6, height = 10)


trajMM  <- getTrajectory(ArchRProj = proj_info, name = "Monocle_B_solo", useMatrix = "MotifMatrix", log2Norm = FALSE, trajectoryLabel = "cell_type")
p1 <- plotTrajectoryHeatmap(trajMM, pal = paletteContinuous(set = "solarExtra"), labelTop = 50, colorColumns = TRUE, columnPal = paletteDiscrete(values = unique(colData(trajMM)$label)))
plotPDF(p1, name = "Plot-Monocle_B_solo-Traj-MotifMatrix-Heatmaps.pdf", ArchRProj = proj_info, addDOC = FALSE, width = 6, height = 10)

trajGSM <- getTrajectory(ArchRProj = proj_info, name = "Monocle_B_solo", useMatrix = "GeneScoreMatrix", log2Norm = TRUE, trajectoryLabel = "cell_type")
geneLabelMarkers <- rownames(trajGSM)[grep(paste(markerGenes, collapse = "|"), rownames(trajGSM))]
p2 <- plotTrajectoryHeatmap(trajGSM,  pal = paletteContinuous(set = "horizonExtra"), labelMarkers =  geneLabelMarkers, labelTop = 50, colorColumns = TRUE, columnPal = paletteDiscrete(values = unique(colData(trajGSM)$label)))
plotPDF(p2, name = "Plot-Monocle_B_solo-Traj-GeneScoreMatrix-Heatmaps.pdf", ArchRProj = proj_info, addDOC = FALSE, width = 6, height = 10)

trajPM <- getTrajectory(ArchRProj = proj_info, name = "Monocle_B_solo", useMatrix = "PeakMatrix", log2Norm = TRUE, trajectoryLabel = "cell_type")
p4 <- plotTrajectoryHeatmap(trajPM, pal = paletteContinuous(set = "solarExtra"), labelTop = 100, colorColumns = TRUE, columnPal = paletteDiscrete(values = unique(colData(trajPM)$label)))
plotPDF(p4, name = "Plot-Monocle_B_solo-Traj-PeakMatrix-Heatmaps.pdf", ArchRProj = proj_info, addDOC = FALSE, width = 6, height = 10)
