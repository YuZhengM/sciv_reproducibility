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
sc_atac_data <- readRDS(paste0(base_path, "/scATAC/GSE139369/GSE139369_ELM_sim_6_0_ATAC.rds"))
# sc_atac_data <- readRDS("/mnt/i/keti/topic/comparison_result/scATAC/GSE139369/GSE139369_ELM_sim_6_0_ATAC.rds")
demo_count_matrix <- sc_atac_data@assays$ATAC$counts
rm(sc_atac_data)
cat("Count matrix:", nrow(demo_count_matrix), "peaks x", ncol(demo_count_matrix), "cells\n")

polyfun_d    <- path.expand("/public/home/lcq/yuzhengmin/data/software/scads/polyfun/")
ldsc_d       <- path.expand("/public/home/lcq/yuzhengmin/data/software/scads/ldsc/")
ldscore_dir  <- path.expand("/public/home/lcq/yuzhengmin/data/software/scads/LDSCORE/")

onekg_pref    <- file.path(ldscore_dir, "1000G_EUR_Phase3_plink", "1000G.EUR.QC.") # LD 参考面板
baseline_pref <- file.path(ldscore_dir, "1000G_Phase3_baselineLD_v2.2_ldscores", "baselineLD.") # baseline 注释与 LD score
frq_pref      <- file.path(ldscore_dir, "1000G_Phase3_frq", "1000G.EUR.QC.") # 等位基因频率（用于等位基因比对）
hm3_file      <- file.path(ldscore_dir, "hm3_no_MHC.list.txt")
weights_pref  <- file.path(ldscore_dir, "1000G_Phase3_weights_hm3_no_MHC", "weights.hm3_noMHC.") # 回归权重

gwas_label <- "CAUSALdb_LC_CA110_4408"

# GWAS summary statistics
data_file <- paste0(gwas_path, "/", gwas_label, "_sumstats.txt.gz")

output_dir <- path.expand(paste0(base_path, "/scads/result/GSE139369_ELM_sim_6/", gwas_label))

count_matrix <- demo_count_matrix
n_topics     <- 5       # number of topics to fit
n_sims       <- 1000    # Monte Carlo samples for DE analysis
n_cores      <- 8       # cores for fastTopics (Step 1 only)
bl_method    <- "gc"    # GC-content baseline correction (recommended)
bl_ct        <- NULL    # cell type for "estimate" baseline (not used here)
bl_peaks     <- NULL    # cell type peaks for "estimate" baseline (not used here)

# Transpose: scads expects peaks-by-cells, but fastTopics needs cells-by-peaks
count_matrix_t <- Matrix::t(count_matrix)
cat("Input dimensions (cells x peaks):", dim(count_matrix_t), "\n")

run_fastTopics_res_file <- paste0(output_dir, "/run_fastTopics_res.rds")

cat("Running step 1\n")
if (file.exists(run_fastTopics_res_file)) {
  out1 <- readRDS(run_fastTopics_res_file)
  message("已读取: ", run_fastTopics_res_file)
} else {
  # Run fastTopics
  out1 <- run_fastTopics(
    count_matrix  = count_matrix_t,
    nTopics       = n_topics,
    n_s           = n_sims,
    n_c           = n_cores,
    baseline_method = bl_method,
    bl_celltype_cells = bl_ct,
    bl_celltype_peak_file = bl_peaks,
    fdr_cutoff    = 0.05,
    lfc.method    = "mcmc",   # default; use "laplace" for a fast approximation (see above)
    outdir        = output_dir,
    genome        = "hg19"
  )
}

cat("Running step 2\n")
beddir_list <- get_annot_beds(topics_res = out1, output_dir = output_dir)

cat("Running step 3\n")
sumstats_d   <- dirname(data_file)
gwas_n       <- 6015   # GWAS sample size
trait        <- gwas_label
cont_topics  <- FALSE   # use binary (not continuous) topic annotations

# sumstats <- fread(data_file, header = TRUE)

for (i in seq_along(beddir_list)) {
  res_file <- file.path(beddir_list[[i]], "results", paste0(trait, ".results"))
  if (file.exists(res_file)) {
    cat(sprintf("--- Topic %d already done, skipping ---\n", i))
    next
  }
  cat(sprintf("\n--- Running S-LDSC for topic %d of %d ---\n", i, length(beddir_list)))

  run_sldsc(
    chrs          = unique(sumstats$chr),                    # chr10 only for this tutorial
    polyfun_path  = polyfun_d,
    ldsc_path     = ldsc_d,
    sumstats_path = sumstats_d,
    n             = gwas_n,
    trait         = trait,
    onekg_path    = onekg_pref,
    bed_dir       = beddir_list[[i]],
    baseline_dir  = baseline_pref,
    frqfile_pref  = frq_pref,
    hm3_snps      = hm3_file,
    weights_pref  = weights_pref,
    out_dir       = beddir_list[[i]]
  )
}

cat("Running step 4\n")
cs_res <- get_cs(
  topic_res       = out1,
  ldsc_res_dir    = output_dir,
  trait           = trait,
  nTopics         = n_topics,
  baseline_prefix = baseline_pref,   # jackknife covariance and block coverage
  frq_prefix      = frq_pref,
  chrs            = unique(sumstats$chr)   # the chromosomes S-LDSC was run on
)

cell_data <- data.frame(cs_res)
cell_data$barcodes <- rownames(cell_data)
write.table(cell_data, file = paste0(output_dir, "/", gwas_label, "_", "scads.txt"), sep = "\t", row.names = F, col.names = T, quote = F)




library(readxl)

# 1. 读取 xlsx
scads_df <- read_excel("./gwas/trait_scads/scads.xlsx")

# 2. 提取三列，并把 f_gwas_filename 为空的行去掉
gwas_info <- scads_df[, c("f_gwas_filename", "f_sample_size", "f_trait_code")]
gwas_info <- gwas_info[!is.na(gwas_info$f_gwas_filename) & gwas_info$f_gwas_filename != "", ]

# 3. for 循环
for (i in seq_len(nrow(gwas_info))) {
    gwas_filename <- gwas_info$f_gwas_filename[i]
    sample_size   <- gwas_info$f_sample_size[i]
    trait_code    <- gwas_info$f_trait_code[i]

    print(paste0("Processing: ", trait_code, " (", gwas_filename, "), N = ", sample_size))

    result_file <- paste0(output_dir, "/", gwas_label, "_", "scads.txt")
    if (file.exists(result_file)) {
        print("Result already exists, skipping")
        next
    }

    # GWAS summary statistics
    data_file <- paste0(gwas_path, "/", gwas_label, "_sumstats.txt.gz")
    output_dir <- path.expand(paste0(base_path, "/scads/result/GSE139369_ELM_sim_6/", gwas_label))

    cat("Running step 3\n")
    sumstats_d   <- dirname(data_file)
    gwas_n       <- sample_size   # GWAS sample size
    trait        <- gwas_label

    for (i in seq_along(beddir_list)) {
      res_file <- file.path(beddir_list[[i]], "results", paste0(trait, ".results"))
      if (file.exists(res_file)) {
        cat(sprintf("--- Topic %d already done, skipping ---\n", i))
        next
      }
      cat(sprintf("\n--- Running S-LDSC for topic %d of %d ---\n", i, length(beddir_list)))

      run_sldsc(
        chrs          = unique(sumstats$chr),                    # chr10 only for this tutorial
        polyfun_path  = polyfun_d,
        ldsc_path     = ldsc_d,
        sumstats_path = sumstats_d,
        n             = gwas_n,
        trait         = trait,
        onekg_path    = onekg_pref,
        bed_dir       = beddir_list[[i]],
        baseline_dir  = baseline_pref,
        frqfile_pref  = frq_pref,
        hm3_snps      = hm3_file,
        weights_pref  = weights_pref,
        out_dir       = beddir_list[[i]]
      )
    }

    cat("Running step 4\n")
    cs_res <- get_cs(
      topic_res       = out1,
      ldsc_res_dir    = output_dir,
      trait           = trait,
      nTopics         = n_topics,
      baseline_prefix = baseline_pref,   # jackknife covariance and block coverage
      frq_prefix      = frq_pref,
      chrs            = unique(sumstats$chr)   # the chromosomes S-LDSC was run on
    )

    cell_data <- data.frame(cs_res)
    cell_data$barcodes <- rownames(cell_data)
    write.table(cell_data, file = result_file, sep = "\t", row.names = F, col.names = T, quote = F)

}
