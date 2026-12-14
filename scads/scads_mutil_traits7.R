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

n_topics     <- 5       # number of topics to fit
n_sims       <- 1000    # Monte Carlo samples for DE analysis
n_cores      <- 8       # cores for fastTopics (Step 1 only)
bl_method    <- "gc"    # GC-content baseline correction (recommended)
bl_ct        <- NULL    # cell type for "estimate" baseline (not used here)
bl_peaks     <- NULL    # cell type peaks for "estimate" baseline (not used here)

gwas_label <- "CAUSALdb_LC_CA110_4408"
output_dir <- path.expand(paste0(base_path, "/scads/result/GSE139369_ELM_sim_6/", gwas_label))

cat("Running step 1\n")
run_fastTopics_res_file <- paste0(output_dir, "/run_fastTopics_res.rds")
out1 <- readRDS(run_fastTopics_res_file)

cat("Running step 2\n")
beddir_list_file <- paste0(output_dir, "/beddir_list.rds")
beddir_list <- readRDS(beddir_list_file)

gwas_nsamps_dict <- c(
    "CAUSALdb_WBCC_MR16913_13741" = 18251,
    "CAUSALdb_WBCC_GD01077_13143" = 562243,
    "CAUSALdb_RCDW_GD01071_3550" = 13519,
    "CAUSALdb_RCDW_GCST90029001_10974" = 514929,
    "CAUSALdb_RBCEDW_FG01805_13815" = 442726,
    "CAUSALdb_RBCEC_FG01798_13809" = 442728,
    "CAUSALdb_RBCDW_GD01107_10939" = 408112
)

for (trait_label in names(gwas_nsamps_dict)) {

    # GWAS summary statistics
    data_file <- paste0(gwas_path, "/", trait_label, "_sumstats.txt.gz")
    output_dir <- path.expand(paste0(base_path, "/scads/result/GSE139369_ELM_sim_6/", trait_label))

    result_file <- paste0(output_dir, "/", trait_label, "_", "scads.txt")
    if (file.exists(result_file)) {
        print(paste0(trait_label, ": result already exists, skipping"))
        next
    }

    sample_size <- gwas_nsamps_dict[[trait_label]]

    print(paste0("Processing: ", trait_label, ", N = ", sample_size))

    cat("Running step 3\n")
    sumstats_d   <- dirname(data_file)
    gwas_n       <- sample_size   # GWAS sample size
    trait        <- trait_label

    sumstats <- fread(data_file, header = TRUE)

    for (i in seq_along(beddir_list)) {
      new_beddirs <- file.path(output_dir, basename(beddir_list[[i]]))
      res_file <- file.path(new_beddirs, "results", paste0(trait, ".results"))
      if (file.exists(res_file)) {
        cat(sprintf("--- Topic %d already done, skipping ---\n", i))
        next
      }
      cat(sprintf("\n--- Running S-LDSC for topic %d of %d ---\n", i, length(beddir_list)))

      dir.create(new_beddirs, recursive = TRUE, showWarnings = FALSE)
      file.copy(list.files(beddir_list[[i]], pattern = "\\.bed", full.names = TRUE), new_beddirs)

      run_sldsc(
        chrs          = unique(sumstats$chr),                    # chr10 only for this tutorial
        polyfun_path  = polyfun_d,
        ldsc_path     = ldsc_d,
        sumstats_path = sumstats_d,
        n             = gwas_n,
        trait         = trait,
        onekg_path    = onekg_pref,
        bed_dir       = new_beddirs,
        baseline_dir  = baseline_pref,
        frqfile_pref  = frq_pref,
        hm3_snps      = hm3_file,
        weights_pref  = weights_pref,
        out_dir       = new_beddirs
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

    cell_data <- data.frame(
      barcodes  = names(cs_res$var_cell),
      score     = as.numeric(cs_res$cs),
      z_score   = as.numeric(cs_res$z_cell),
      p_value   = as.numeric(cs_res$p_cell),
      var_cell  = as.numeric(cs_res$var_cell),
      sig_cells = cs_res$rank_fdr$sig,
      stringsAsFactors = FALSE
    )

    write.table(cell_data, file = result_file, sep = "\t", row.names = F, col.names = T, quote = F)

}
