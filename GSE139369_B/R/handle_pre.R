setwd("/public/home/lcq/rgzn/yuzhengmin/keti/topic/comparison_result/scATAC/GSE139369_B")

Heme_All <- readRDS("scATAC_Heme_All_SummarizedExperiment.final.rds")
umap_data <- as.data.frame(Heme_All@colData)
clus <- c("Cluster1","Cluster4","Cluster5","Cluster6","Cluster7","Cluster14","Cluster15","Cluster16")
umap_data2 <- umap_data[umap_data$Clusters%in%clus,]
remain_barcode <- rownames(umap_data2)
Heme_subset <- subset(Heme_All, , colnames(Heme_All) %in% remain_barcode)

library(dplyr)
library(S4Vectors)

Heme_subset@colData <- Heme_subset@colData %>%
  as.data.frame() %>%
  mutate(Celltype = case_when(
    Clusters == "Cluster1" ~ "HSC",
    Clusters == "Cluster4" ~ "LMPP",
    Clusters == "Cluster5" ~ "CLP",
    Clusters == "Cluster6" ~ "Pro-B",
    Clusters == "Cluster7" ~ "Pre-B",
    Clusters == "Cluster14" ~ "Naive B",
    Clusters == "Cluster15" ~ "Memory B",
    Clusters == "Cluster16" ~ "Plasma B",
    TRUE ~ as.character(Clusters)
  )) %>%
  DataFrame()

p <- ggplot(Heme_subset@colData, aes(x = UMAP1, y = UMAP2, color = Celltype)) +
  geom_point(size = 1.2, alpha = 0.8) +  # 点大小和透明度
  scale_color_manual(
    values = c(
      "HSC" = "#E41A1C",
      "LMPP" = "#377EB8",
      "CLP" = "#4DAF4A",
      "Pro-B" = "#984EA3",
      "Pre-B" = "#FF7F00",
      "Naive B" = "#FFFF33",
      "Memory B" = "#A65628",
      "Plasma B" = "#F781BF"
    )
  ) +
  labs(
    x = "UMAP1",
    y = "UMAP2",
    color = "Cell Type",
    title = "CD34+ Bone Marrow UMAP Projection",
    subtitle = "Colored by Cell Types"
  ) +
  theme_bw() +
  theme(
    plot.title = element_text(hjust = 0.5, size = 14, face = "bold"),
    plot.subtitle = element_text(hjust = 0.5, size = 12),
    legend.position = "right",
    legend.key.size = unit(1.2, "lines"),
    legend.text = element_text(size = 10),
    legend.title = element_text(size = 12, face = "bold"),
    panel.grid = element_blank()
  ) +
  guides(color = guide_legend(override.aes = list(size = 4)))

ggsave("UMAP_Celltype.png", plot = p, width = 8, height = 6, dpi = 300)

count <- Heme_subset@assays$data@listData$counts
colnames(count) <- colnames(Heme_subset)
peak_regions <- Heme_subset@rowRanges

library(GenomicRanges)

matrix_rownames <- paste0(
  seqnames(peak_regions), ":",
  start(peak_regions), "-",
  end(peak_regions)
)
rownames(count) <- matrix_rownames

seurat_obj <- CreateSeuratObject(
  counts = count,
  project = "scATAC_B",
  assay = "ATAC",
  meta.data = as.data.frame(Heme_subset@colData)
)
saveRDS(seurat_obj, file = "scATAC_Heme_B_Seurat.rds")
