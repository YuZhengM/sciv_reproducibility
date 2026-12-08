
##########################################################
# 加载所需要的包
##########################################################

library(Matrix)
library(SCAVENGE)
library(chromVAR)
library(chromVARmotifs)
library(gchromVAR)
library(BuenColors)
library(SummarizedExperiment)
library(data.table)
library(dplyr)
library(BiocParallel)
library(BSgenome.Hsapiens.UCSC.hg38)
library(BSgenome.Hsapiens.UCSC.hg19)
library(igraph)
library(Seurat)
library(tidyverse)
library(stringr)
library(magick)
library(Metrics)
library(circlize)
library(filesstrings)
library(Cairo)
library(parallel)
library(doParallel)

set.seed(3568)
register(MulticoreParam(2))

#set.seed(9527)

#sessionInfo()
