# conda activate polyfun
# R
# install.packages("SeuratObject")
# BiocManager::install("BSgenome.Hsapiens.UCSC.hg19")

library(scads)
library(SeuratObject)
library(ggplot2)

library(data.table)

base_path <- "/public/home/lcq/yuzhengmin/data/keti/topic/comparison_result"
# base_path <- "/mnt/h/keti/topic/comparison_result"
gwas_path <- paste0(base_path, "/scads/GWAS/GSE139369_ELM_sim_6/result_hg19")

# Peak-by-cell count matrix
data("demo_count_matrix")
dim(demo_count_matrix)
cat("Count matrix:", nrow(demo_count_matrix), "peaks x", ncol(demo_count_matrix), "cells\n")

# GWAS summary statistics
data_file <- system.file("extdata", "SIM_sumstats_chr10.txt.gz", package = "scads")
sumstats <- fread(data_file, header = TRUE)
cat("\nSummary statistics:", nrow(sumstats), "SNPs\n")
# Summary statistics: 292171 SNPs
head(sumstats)

polyfun_d    <- path.expand("/public/home/lcq/yuzhengmin/data/software/scads/polyfun/")
ldsc_d       <- path.expand("/public/home/lcq/yuzhengmin/data/software/scads/ldsc/")
ldscore_dir  <- path.expand("/public/home/lcq/yuzhengmin/data/software/scads/LDSCORE/")

onekg_pref    <- file.path(ldscore_dir, "1000G_EUR_Phase3_plink", "1000G.EUR.QC.") # LD 参考面板
baseline_pref <- file.path(ldscore_dir, "1000G_Phase3_baselineLD_v2.2_ldscores", "baselineLD.") # baseline 注释与 LD score
frq_pref      <- file.path(ldscore_dir, "1000G_Phase3_frq", "1000G.EUR.QC.") # 等位基因频率（用于等位基因比对）
hm3_file      <- file.path(ldscore_dir, "hm3_no_MHC.list.txt")
weights_pref  <- file.path(ldscore_dir, "1000G_Phase3_weights_hm3_no_MHC", "weights.hm3_noMHC.") # 回归权重

gwas_label <- "test"

output_dir   <- path.expand(paste0(base_path, "/scads/result/GSE139369_ELM_sim_6/", gwas_label))

set.seed(1234)
t_start <- Sys.time()
scads_res <- scads(
  demo_count_matrix,
  nTopics             = 5,
  n_s                 = 1000,
  n_c                 = 8,
  baseline_method     = "gc",
  sumstats_dir        = dirname(data_file),
  gwas_nsamps         = 45087,
  gwas_trait          = gwas_label,
  outdir              = output_dir,
  polyfun_code_dir    = polyfun_d,
  ldsc_code_dir       = ldsc_d,
  onekg_path          = onekg_pref,
  baseline_dir        = baseline_pref,
  frqfile_pref        = frq_pref,
  hm3_snps            = hm3_file,
  weights_pref        = weights_pref,
  chrs                = 10,
  n_cores_ldsc        = 1,
  genome              = "hg19",
  save_intermediates  = TRUE,
  verbose             = TRUE
)
t_end <- Sys.time()
cat("Total runtime:", round(difftime(t_end, t_start, units = "mins"), 1), "minutes\n")
cell_data <- data.frame(scads_res$cs_res)
cell_data$barcodes <- rownames(cell_data)
write.table(cell_data, file = paste0(output_dir, "/", gwas_label, "_", "scads.txt"), sep = "\t", row.names = F, col.names = T, quote = F)
