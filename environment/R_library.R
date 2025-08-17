
require("remotes")

if(!require("remotes"))
  install.packages("remotes")

remotes::install_version("Matrix", version = "1.6.4", repos = "https://mirrors.tuna.tsinghua.edu.cn/CRAN/")

if (!requireNamespace("SCAVENGE", quietly = TRUE))
  options(download.file.method = "wget")
  remotes::install_github("https://github.com/sankaranlab/SCAVENGE")

if (!requireNamespace("Seurat", quietly = TRUE))
  remotes::install_version("Seurat")

if (!requireNamespace("BiocManager", quietly = TRUE))
  install.packages("BiocManager")

if (!requireNamespace("filesstrings", quietly = TRUE))
  BiocManager::install("filesstrings")

if (!requireNamespace("Metrics", quietly = TRUE))
  BiocManager::install("Metrics")

if (!requireNamespace("magick", quietly = TRUE))
  BiocManager::install("magick")

if (!requireNamespace("ggplot2", quietly = TRUE))
  BiocManager::install("ggplot2")

if (!requireNamespace("tidyverse", quietly = TRUE))
  BiocManager::install("tidyverse")

if (!requireNamespace("data.table", quietly = TRUE))
  BiocManager::install("data.table")

if (!requireNamespace("chromVAR", quietly = TRUE))
  BiocManager::install("chromVAR")

if (!requireNamespace("gchromVAR", quietly = TRUE))
  BiocManager::install("gchromVAR")

if (!requireNamespace("SummarizedExperiment", quietly = TRUE))
  BiocManager::install("SummarizedExperiment")

if (!requireNamespace("pheatmap", quietly = TRUE))
  BiocManager::install("pheatmap")

if (!requireNamespace("BSgenome.Hsapiens.UCSC.hg38", quietly = TRUE)) {
  BiocManager::install("BSgenome.Hsapiens.UCSC.hg38")
}

if (!requireNamespace("BSgenome.Hsapiens.UCSC.hg19", quietly = TRUE)) {
  BiocManager::install("BSgenome.Hsapiens.UCSC.hg19")
}

if (!requireNamespace("JASPAR2016", quietly = TRUE)) {
  BiocManager::install("JASPAR2016")
}

if (!requireNamespace("Cairo", quietly = TRUE)) {
  BiocManager::install("Cairo")
}

if (!requireNamespace("hexbin", quietly = TRUE)) {
  install.packages("hexbin")
}

if (!requireNamespace("hdf5r", quietly = TRUE))
  install.packages("hdf5r")

if (!requireNamespace("devtools", quietly = TRUE))
  install.packages("devtools")

library(devtools)

if (!requireNamespace("BuenColors", quietly = TRUE))
  devtools::install_github("caleblareau/BuenColors")

if (!requireNamespace("chromVARmotifs", quietly = TRUE))
  devtools::install_github("GreenleafLab/chromVARmotifs")

devtools::install_github("GreenleafLab/ArchR", ref="master", repos = BiocManager::repositories())
library(ArchR)
ArchR::installExtraPackages()
