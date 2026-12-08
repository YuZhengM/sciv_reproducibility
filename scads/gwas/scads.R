
# conda activate polyfun
# R

library(scads)
library(ggplot2)

library(data.table)



# Peak-by-cell count matrix
readRDS("GSE139369_ELM_sim_6_0_ATAC.rds")

data("demo_count_matrix")
cat("Count matrix:", nrow(demo_count_matrix), "peaks x",
    ncol(demo_count_matrix), "cells\n")
demo_count_matrix[1:5, 1:5]

# GWAS summary statistics
data_file <- system.file("extdata", "SIM_sumstats_chr10.txt.gz", package = "scads")
sumstats <- fread(data_file, header = TRUE)
cat("\nSummary statistics:", nrow(sumstats), "SNPs\n")
head(sumstats)



