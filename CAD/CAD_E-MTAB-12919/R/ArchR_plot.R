library(ArchR)

label <- "E-MTAB-12919"

# path <- "/public/home/lcq/rgzn/yuzhengmin/keti/topic/comparison_result/scATAC/E-MTAB-12919/ArchR"
# path <- "/mnt/h/keti/topic/comparison_result/scATAC/E-MTAB-12919/ArchR"
path <- "/work/home/ac1dyrvmyl/keti/topic/comparison_result/scATAC/E-MTAB-12919/ArchR"
setwd(path)

# project
proj_info <- loadArchRProject(label)

# Gene
load(paste0(path, "/", label, "_gene_data.rda"))

# 这里将 UMAP 坐标进行替换为已有的坐标信息
proj_info@embeddings$UMAP$df[["IterativeLSI#UMAP_Dimension_1"]] = proj_info@cellColData$UMAP1@values
proj_info@embeddings$UMAP$df[["IterativeLSI#UMAP_Dimension_2"]] = proj_info@cellColData$UMAP2@values

ramiprilMagmaGenes <- c(
  "KCNA2",
  "KCNK3",
  "MRAS",
  "ESYT3",
  "CEP70",
  "FAIM",
  "PREP",
  "LPA",
  "NOS3",
  "ENSG00000264545",
  "CDKN2B-AS1",
  "CUBN",
  "OR5B2",
  "OR5B12",
  "LPXN",
  "ZFP91",
  "ZFP91-CNTF",
  "ENSG00000269570",
  "ENSG00000280010",
  "GLYAT",
  "ARHGAP42",
  "LINC02356",
  "SH2B3",
  "ATXN2",
  "CYP1A2",
  "CSK",
  "MIR4513",
  "FURIN",
  "FES",
  "RGL3"
)

HFHCMMagmaGenes <- c(
  "LINC02687",
  "ENSG00000255041",
  "ENSG00000255314",
  "LINC02489",
  "CREB3L1",
  "DGKZ",
  "AMBRA1",
  "ENSG00000285658",
  "ATG13",
  "ARHGAP1",
  "CSTPP1",
  "PTPRJ",
  "SLC43A1",
  "SMTNL1",
  "UBE2L6",
  "GLYAT",
  "GLYATL1",
  "ENSG00000255240",
  "PATL1",
  "MS4A4A",
  "SLC15A3",
  "AHNAK",
  "HNRNPUL2-BSCL2",
  "HNRNPUL2",
  "WDR74",
  "RNU2-2P",
  "PPP2R5B",
  "ENSG00000254447",
  "EVA1CP4",
  "ENSG00000255230",
  "UNC93B1"
)

cellStates <- c(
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
)

ramiprilMarkerGenes <- c()

for (cellType in cellStates) {
    tmpMarkerGenes <- markerList[[cellType]][markerList[[cellType]]$name %in% ramiprilMagmaGenes, ]
    ramiprilMarkerGenes <- c(ramiprilMarkerGenes, tmpMarkerGenes$name)
}

ramiprilMarkerGenes <- unique(ramiprilMarkerGenes)
# [1] "CEP70"  "MRAS"   "KCNK3"  "NOS3"   "CYP1A2" "FURIN"  "FES"

HFHCMMarkerGenes <- c()

for (cellType in cellStates) {
    tmpMarkerGenes <- markerList[[cellType]][markerList[[cellType]]$name %in% HFHCMMagmaGenes, ]
    HFHCMMarkerGenes <- c(HFHCMMarkerGenes, tmpMarkerGenes$name)
}

HFHCMMarkerGenes <- unique(HFHCMMarkerGenes)
# [1] "SMTNL1"  "SLC15A3"

magmaGenes <- c(ramiprilMagmaGenes, HFHCMMagmaGenes)

markerGenes <- c(
  "MYH6", "ACTN2", "OBSCN", "LDB3", "FABP3", "ATP1A4", "KCNJ3", "KCNJ10",
  "KCNMA1", "HCN4", "CACNA2D2", "SCN2B", "SLC26A9", "NEXN-AS1", "MYOM3",
  "VIM", "TMEM233", "ALPL", "TACSTD2", "ITGA10", "RAC2", "VAV1", "TNFRSF13C",
  "TNFRSF4", "TNFRSF18", "TNFRSF25", "IL24", "PLCG2", "PRDM1", "FCGR2B",
  "GDF2", "COL9A2", "KIF1BP", "COLCA1", "COL9A2", "MIR200B", "MIR200A",
  "MIR4753", "MIR3158-1", "MIR5189", "MIR6068", "MIR6820", "MIR4534",
  "MIR3122", "MIR8087", "MIR6077", "MIR6746", "MIR556", "MIR3659",
  c(ramiprilMarkerGenes), c(HFHCMMarkerGenes)
)

# 热图
heatmapGS <- plotMarkerHeatmap(
  seMarker = markersGS,
  cutOff = "FDR <= 0.01 & Log2FC >= 1.25",
  labelMarkers = markerGenes,
  transpose = TRUE
)

heatmapGS@row_order <- c(
    # 成纤维细胞 (Fibroblast)
    30, 31, 32, 33, 34, 35,
    # 脂肪细胞 (Adipocyte)
    5, 6, 7,
    # 神经细胞 (Neural cell)
    44, 45,
    # 心室心肌细胞 (Ventricular Cardiomyocyte)
    52, 57, 58, 59, 60,
    # 心房心肌细胞 (Atrial Cardiomyocyte)
    1, 2, 3, 4, 8, 9, 53,
    # 内皮细胞 (Endothelial cell)
    21, 22, 23, 24, 25, 26, 27, 29,
    # 淋巴内皮细胞 (Lymphatic Endothelial cell)
    28,
    # 壁细胞 (Mural cell)
    48, 49, 50, 51, 54, 55,
    # 淋巴系细胞 (Lymphoid)
    10, 11, 12, 13, 14, 15, 16, 17, 36, 40, 46, 47, 56,
    # 肥大细胞 (Mast cell)
    41,
    # 间皮细胞 (Mesothelial cell)
    42,
    # 髓系细胞 (Myeloid)
    18, 19, 20, 37, 38, 39, 43
)

plotPDF(heatmapGS, name = "GeneScores-Marker-Heatmap", width = 10, height = 10, ArchRProj = proj_info, addDOC = FALSE)

proj_info <- addImputeWeights(proj_info)

# 散点图
p <- plotEmbedding(
    ArchRProj = proj_info,
    colorBy = "GeneScoreMatrix",
    name = magmaGenes,
    embedding = "UMAP",
    quantCut = c(0.01, 0.95),
    imputeWeights = getImputeWeights(proj_info)
)

plotPDF(plotList = p, name = "Plot-UMAP-Marker-Genes-W-Imputation.pdf", ArchRProj = proj_info, addDOC = FALSE, width = 5, height = 5)


# Peak
load(paste0(path, "/", label, "_peak_data.rda"))

for (cellState in cellStates) {
    p <- plotBrowserTrack(
        ArchRProj = proj_info,
        groupBy = "cell_state",
        geneSymbol = magmaGenes,
        features =  getMarkers(markerPeaks, cutOff = "FDR <= 0.01 & Log2FC >= 1", returnGR = TRUE)[cellState],
        upstream = 50000,
        downstream = 50000
    )

    plotPDF(p, name = paste0("Plot-Tracks-With-Features-", cellState), width = 5, height = 10, ArchRProj = proj_info, addDOC = FALSE)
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

# 定义细胞类型颜色映射
cell_type_base_colors <- c(
   "Ventricular Cardiomyocyte" = "#bf6161",  # 心室肌
   "Atrial Cardiomyocyte" = "#bf61b8",       # 心房肌
   "Fibroblast" = "#6e61bf",               # 成纤维细胞
   "Adipocyte" = "#61afbf",                # 脂肪
   "Myeloid" = "#61bf77",                  # 髓系
   "Endothelial cell" = "#a1bf61",          # 内皮
   "Neural cell" = "#bf8761",              # 神经
   "Lymphatic Endothelial cell" = "#bfb161", # 淋巴内皮
   "Mural cell" = "#9961bf",               # 壁细胞
   "Lymphoid" = "#6185bf",                 # 淋巴
   "Mast cell" = "#bf89a9",                # 肥大细胞
   "Mesothelial cell" = "#89bfa5"           # 间皮
)

# 创建离散调色板
disc_pal <- setNames(cell_type_base_colors, names(cell_type_base_colors))

p <- plotEmbedding(ArchRProj = proj_info, colorBy = "cellColData", pal = disc_pal, name = "cell_type", embedding = "UMAP")
plotPDF(p, name = "Plot-UMAP.pdf", ArchRProj = proj_info, addDOC = FALSE, width = 5, height = 5)

# 定义细胞类型颜色映射
cell_type_base_colors <- c(
  "Purkinje_cell" = "#e31919",           # (0.7268323996265172, 0.3614028944911297, 0.3614028944911297)
  "vCM1" = "#c4a0a0",                    # (0.7787366946778711, 0.500395406162465, 0.4624397759103642)
  "vCM2" = "#d1b8b8",                    # (0.828189075630252, 0.6288710924369748, 0.5659285714285714)
  "vCM3_stressed" = "#e0d0d0",           # (0.87518954248366, 0.7450645751633986, 0.6718692810457516)
  "vCM4" = "#e9e0e0",                    # (0.9197380952380954, 0.8472104761904762, 0.7802619047619046)
  "AVN_P_cell" = "#b873b8",              # (0.7268323996265172, 0.3614028944911297, 0.7015056022408961)
  "AVN_bundle_cell" = "#c287c2",         # (0.762016806722689, 0.42817927170868353, 0.7102649059623848)
  "SAN_P_cell" = "#cc9bcc",              # (0.7960336356764928, 0.4961232270686051, 0.7238345528687664)
  "aCM1" = "#d2a9d2",                   # (0.8288828864879284, 0.5652347605708951, 0.7428150117189734)
  "aCM2" = "#d9b9d9",                   # (0.8605645591569961, 0.6355138722155529, 0.7678067512719371)
  "aCM3" = "#e0c9e0",                   # (0.8910786536836957, 0.706960562002579, 0.7994102402865908)
  "aCM4" = "#e7d9e7",                   # (0.9204251700680273, 0.7795748299319727, 0.8382259475218659)
  "FB1" = "#6a5b9a",                    # (0.4102474323062558, 0.3614028944911297, 0.7268323996265172)
  "FB2" = "#7a6eaa",                    # (0.5182186585745407, 0.44182531901649535, 0.7687629162776222)
  "FB3" = "#8a81bb",                    # (0.6190352941176469, 0.5238823529411765, 0.8090588235294118)
  "FB4_activated" = "#9a94cc",          # (0.711716573295985, 0.6075739962651726, 0.847720121381886)
  "FB5" = "#aaa7dd",                    # (0.7952817304699658, 0.6929002489884842, 0.8847468098350452)
  "FB6" = "#babadd",                    # (0.8687499999999999, 0.7798611111111111, 0.9201388888888888)
  "Adip1" = "#5b9aa5",                  # (0.3614028944911297, 0.6653244631185805, 0.7268323996265172)
  "Adip2" = "#7ab3c1",                  # (0.5675474634298164, 0.7311677559912853, 0.826570183629007)
  "Adip3" = "#9acdde",                  # (0.7818650793650794, 0.8406904761904761, 0.9181349206349205)
  "CD14+Mo" = "#5b9a6c",                # (0.3614028944911297, 0.7268323996265172, 0.4464285714285714)
  "CD16+Mo" = "#6ba784",                # (0.42817927170868353, 0.762016806722689, 0.534468987595038)
  "DC" = "#7cb39c",                    # (0.4961232270686051, 0.7960336356764928, 0.6173175746489071)
  "LYVE1+IGF1+MP" = "#8ccdb4",          # (0.5652347605708951, 0.8288828864879284, 0.6943738638312468)
  "LYVE1+MP_cycling" = "#9ce0cc",       # (0.6355138722155529, 0.8605645591569961, 0.7650373863831247)
  "LYVE1+TIMD4+MP" = "#ace4e4",         # (0.706960562002579, 0.8910786536836957, 0.8287076735456087)
  "MoMP" = "#c0e8ec",                  # (0.7795748299319727, 0.9204251700680273, 0.8847842565597668)
  "EC10_CMC-like" = "#7aa95b",          # (0.6110527544351073, 0.7268323996265172, 0.3614028944911297)
  "EC1_cap" = "#7fb27f",               # (0.6244476478091237, 0.7571462334933973, 0.4184840186074429)
  "EC2_cap" = "#84b995",               # (0.6417995448179272, 0.7865843837535014, 0.4764408263305322)
  "EC3_cap" = "#89c0ab",               # (0.6635025030845672, 0.8151468504068293, 0.5352733176603974)
  "EC4_immune" = "#8ec7c1",            # (0.6899505802320928, 0.8428336334533815, 0.5949814925970387)
  "EC5_art" = "#93cec7",               # (0.7215378338835533, 0.8696447328931574, 0.655565351140456)
  "EC6_ven" = "#98d5cd",               # (0.7586583216619982, 0.8955801487261571, 0.7170248932906497)
  "EC7_endocardial" = "#9dd4d3",        # (0.8017061011904761, 0.920639880952381, 0.7793601190476189)
  "NC1_glial" = "#9a7a5b",             # (0.7268323996265172, 0.5079365079365079, 0.3614028944911297)
  "NC2_glial_NGF+" = "#e0c9c9",         # (0.9161309523809524, 0.8765833333333334, 0.7838690476190475)
  "EC8_ln" = "#9a8a5b",                # (0.7268323996265172, 0.6725606909430439, 0.3614028944911297)
  "PC1_vent" = "#8a5b9a",              # (0.5802987861811391, 0.3614028944911297, 0.7268323996265172)
  "PC2_atria" = "#9a6eaa",             # (0.6703579365079364, 0.44182531901649535, 0.7687629162776222)
  "PC3_str" = "#aa81bb",               # (0.7517411764705881, 0.5238823529411765, 0.8090588235294118)
  "PC4_CMC-like" = "#b494cc",          # (0.8234677404295052, 0.6075739962651726, 0.847720121381886)
  "SMC1_basic" = "#aa94dd",            # (0.884556862745098, 0.6929002489884842, 0.8847468098350452)
  "SMC2_art" = "#babadd",              # (0.9201388888888888, 0.7798611111111111, 0.9062499999999999)
  "B" = "#5b7a9a",                    # (0.3614028944911297, 0.5007002801120446, 0.7268323996265172)
  "B_plasma" = "#617baa",              # (0.3944555771026359, 0.5118196012132662, 0.7447601091718739)
  "CD4+T_act" = "#677baa",             # (0.4278226076755489, 0.5244678036895228, 0.7623734707558236)
  "CD4+T_naive" = "#6e7cbb",           # (0.46150398620986854, 0.5387319377455122, 0.7796724843783668)
  "CD8+T_cytox" = "#757dbb",           # (0.4954997127055949, 0.5546990535859311, 0.796657150039503)
  "CD8+T_em" = "#7c7ecb",              # (0.5298097871627281, 0.5724562014154772, 0.8133274677392326)
  "CD8+T_te" = "#837fcb",              # (0.5644342095812684, 0.5920904314388477, 0.829683437477555)
  "CD8+T_trans" = "#8a80cb",           # (0.5993729799612152, 0.6136887938607394, 0.8457250592544711)
  "ILC" = "#9181cb",                  # (0.6346260983025689, 0.6373383388858501, 0.8614523330699801)
  "MAIT-like" = "#9882cb",             # (0.6772610124917817, 0.6701935646053292, 0.8768652589240824)
  "NK_CD16hi" = "#9f83cb",             # (0.7210115801744763, 0.7060753788694967, 0.8919638368167779)
  "NK_CD56hi" = "#a684cb",             # (0.7630785105626734, 0.7422715410950704, 0.9067480667480667)
  "T/NK_cycling" = "#ad85cb",          # (0.8033747534516765, 0.7787820512820514, 0.9212179487179486)
  "Mast" = "#775b5b",                  # (0.46621732026143786, 0.19848856209150328, 0.3600490196078431)
  "Meso" = "#5b5b7a"                   # (0.19848856209150328, 0.46621732026143786, 0.33696895424836604)
)

# 创建离散调色板
disc_pal <- setNames(cell_type_base_colors, names(cell_type_base_colors))

p <- plotEmbedding(ArchRProj = proj_info, colorBy = "cellColData", pal = disc_pal, name = "cell_state", embedding = "UMAP")
plotPDF(p, name = "Plot-UMAP-cell-state.pdf", ArchRProj = proj_info, addDOC = FALSE, width = 5, height = 5)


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


