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

beddir_list_file <- paste0(output_dir, "/beddir_list.rds")

cat("Running step 2\n")
if (file.exists(beddir_list_file)) {
  beddir_list <- readRDS(beddir_list_file)
} else {
  beddir_list <- get_annot_beds(topics_res = out1, output_dir = output_dir)
}

cat("Running step 3\n")
sumstats_d   <- dirname(data_file)
gwas_n       <- 6015   # GWAS sample size
trait        <- gwas_label
cont_topics  <- FALSE   # use binary (not continuous) topic annotations

sumstats <- fread(data_file, header = TRUE)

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

cell_data <- data.frame(
  barcodes  = names(cs_res$var_cell),
  score     = as.numeric(cs_res$cs),
  z_score   = as.numeric(cs_res$z_cell),
  p_value   = as.numeric(cs_res$p_cell),
  var_cell  = as.numeric(cs_res$var_cell),
  sig_cells = cs_res$rank_fdr$sig,
  stringsAsFactors = FALSE
)

write.table(cell_data, file = paste0(output_dir, "/", gwas_label, "_", "scads.txt"), sep = "\t", row.names = F, col.names = T, quote = F)


gwas_nsamps_dict <- c(
    "CAUSALdb_LC_CA110_4408" = 6015,
    "CAUSALdb_LC_PH027_13790" = 173480,
    "CAUSALdb_LPOWC_PH028_13071" = 173480,
    "CAUSALdb_RBCC_PH043_13715" = 173480,
    "CAUSALdb_RCDW_PH044_13030" = 173480,
    "CAUSALdb_MC_PH032_12519" = 173480,
    "CAUSALdb_MPOWC_PH033_13791" = 173480,
    "CAUSALdb_RFORC_PH046_13806" = 173480,
    "CAUSALdb_RBCDW_GD00130_12523" = 116666,
    "CAUSALdb_WBCCL_GCST90028994_10989" = 509277,
    "CAUSALdb_RBCC_GCST90029002_11911" = 526540,
    "CAUSALdb_RCDW_GCST90029001_10974" = 514929,
    "CAUSALdb_WBCC_MR16913_13741" = 18251,
    "CAUSALdb_LC_FG01810_13092" = 441938,
    "CAUSALdb_LP_FG01816_12426" = 441944,
    "CAUSALdb_RBCEC_FG01798_13809" = 442728,
    "CAUSALdb_RBCEDW_FG01805_13815" = 442726,
    "CAUSALdb_MC_FG01811_13124" = 441938,
    "CAUSALdb_MP_FG01817_13175" = 441944,
    "CAUSALdb_LC_GD01044_12036" = 524923,
    "CAUSALdb_LC_GD01045_11043" = 89266,
    "CAUSALdb_RBCC_GD01040_4276" = 14222,
    "CAUSALdb_RBCC_GD01041_13033" = 545203,
    "CAUSALdb_RCDW_GD01071_3550" = 13519,
    "CAUSALdb_MC_GD01019_12481" = 88929,
    "CAUSALdb_MC_GD01021_8786" = 7043,
    "CAUSALdb_MC_GD01067_12425" = 13471,
    "CAUSALdb_MC_GD01068_12065" = 521594,
    "CAUSALdb_WBCC_GD01077_13143" = 562243,
    "CAUSALdb_LC_GD01120_13280" = 408112,
    "CAUSALdb_LPOL_GD01121_11402" = 408112,
    "CAUSALdb_EC_GD01135_13655" = 408112,
    "CAUSALdb_RBCDW_GD01107_10939" = 408112,
    "CAUSALdb_MC_GD01125_10836" = 408112,
    "CAUSALdb_MPOL_GD01126_13713" = 408112,
    "CAUSALdb_CONCTC_GD01640_606" = 2910,
    "CAUSALdb_COCCTC_GD01513_8894" = 2920,
    "CAUSALdb_COCTC_GD01498_4452" = 2920,
    "CAUSALdb_COCCTC_GD01480_8574" = 2920,
    "CAUSALdb_COCTC_GD01484_5571" = 2920,
    "CAUSALdb_COCRCTC_GD01476_2432" = 2920,
    "CAUSALdb_COCCTC_GD01447_7880" = 2919,
    "CAUSALdb_COCCTC_GD01446_7283" = 2919,
    "CAUSALdb_COCTC_GD01453_8282" = 2919,
    "CAUSALdb_COCRCTC_GD01534_6926" = 2911,
    "CAUSALdb_COCRCTC_GD01444_467" = 2919,
    "CAUSALdb_COCMCTC_GD01530_8698" = 2912,
    "CAUSALdb_COEMCTC_GD01532_8422" = 2912,
    "CAUSALdb_CONCTC_GD01531_1400" = 2910,
    "CAUSALdb_COCCTC_GD01412_10909" = 2920,
    "CAUSALdb_COCCTC_GD01392_1844" = 2920,
    "CAUSALdb_COCTC_GD01908_5262" = 2912,
    "CAUSALdb_HOCMCTC_GD01462_5758" = 1247,
    "CAUSALdb_CCDTCL_GD01322_11200" = 3668,
    "CAUSALdb_CCDTCL_GD01321_12285" = 3668,
    "CAUSALdb_LAC_GD01312_7924" = 3653,
    "CAUSALdb_CCTCCTC_GD01222_11299" = 3440,
    "CAUSALdb_CCTCAC_GD01223_12720" = 3408,
    "CAUSALdb_CCRCTCAC_GD01226_12601" = 3408,
    "CAUSALdb_COCMCTC_GD01535_3427" = 2910,
    "CAUSALdb_COEMCTC_GD01528_2" = 2912,
    "CAUSALdb_CRCTCTC_GD01823_5960" = 3427,
    "CAUSALdb_CRCTCAC_GD01821_7616" = 3395,
    "CAUSALdb_COCCTC_GD01700_1066" = 2920,
    "CAUSALdb_COCCRCTC_GD01698_11785" = 2920,
    "CAUSALdb_COCCTC_GD01701_12462" = 2915,
    "CAUSALdb_COCTC_GD01413_2449" = 3113,
    "CAUSALdb_COEMCTC_GD01436_12571" = 2912,
    "CAUSALdb_COHDCTC_GD01390_1619" = 3060,
    "CAUSALdb_CONCTC_GD01435_7120" = 2910,
    "CAUSALdb_CACDTCL_GD01325_8236" = 3668,
    "CAUSALdb_EMCTCCTC_GD01816_8052" = 3427,
    "CAUSALdb_HDCTCAC_GD01337_4509" = 3579,
    "CAUSALdb_NCTCTC_GD01814_12234" = 3427,
    "CAUSALdb_NCTCAC_GD01812_13698" = 3395,
    "CAUSALdb_CCDTCTC_GD01297_1641" = 3440,
    "CAUSALdb_CCRCDTCCDTC_GD01301_5775" = 3440,
    "CAUSALdb_CCRCDTCTC_GD01300_2724" = 3440,
    "CAUSALdb_CCRCDTCAC_GD01302_8604" = 3408,
    "CAUSALdb_CDTCAC_GD01381_3826" = 3652,
    "CAUSALdb_CCOCCM_GD01933_6016" = 3590,
    "CAUSALdb_COCCM_GD01919_4219" = 3618,
    "CAUSALdb_COCCM_GD01890_5472" = 3629,
    "CAUSALdb_COCCM_GD01928_2644" = 3618,
    "CAUSALdb_CCMM_GD01371_819" = 3629,
    "CAUSALdb_CCMAC_GD01367_2803" = 3629,
    "CAUSALdb_CCMM_GD01370_7491" = 3629,
    "CAUSALdb_CCMAC_GD01365_4494" = 3629,
    "CAUSALdb_COCCM_GD01916_4253" = 3629,
    "CAUSALdb_COCCM_GD01917_2265" = 3618,
    "CAUSALdb_HDOCCM_GD01924_4883" = 3629,
    "CAUSALdb_HDOCCM_GD01893_13132" = 3618,
    "CAUSALdb_HDOCM_GD01927_12287" = 3629,
    "CAUSALdb_POCCM_GD01929_1354" = 3629,
    "CAUSALdb_SAOCM_GD01404_2504" = 3112,
    "CAUSALdb_BROICBC_GD01265_11223" = 3657,
    "CAUSALdb_BROICBC_GD01274_6881" = 3659,
    "CAUSALdb_COBC_GD01254_9122" = 3660,
    "CAUSALdb_COBC_GD01499_5181" = 3112,
    "CAUSALdb_COBC_GD01639_6762" = 3660,
    "CAUSALdb_COCCBC_GD01256_11623" = 3657,
    "CAUSALdb_COCCBC_GD01591_12774" = 3657,
    "CAUSALdb_COCCBC_GD01612_10017" = 3657,
    "CAUSALdb_COIBC_GD01626_5051" = 3658,
    "CAUSALdb_COICBC_GD01257_5425" = 3657,
    "CAUSALdb_COICBC_GD01258_834" = 3657,
    "CAUSALdb_COICBC_GD01259_8884" = 3645,
    "CAUSALdb_COICBC_GD01593_6405" = 3657,
    "CAUSALdb_COICBC_GD01594_193" = 3642,
    "CAUSALdb_COICBC_GD01614_2830" = 3656,
    "CAUSALdb_COICBC_GD01615_832" = 3657,
    "CAUSALdb_COICBC_GD01632_5345" = 3655,
    "CAUSALdb_COICDBC_GD01241_443" = 3657,
    "CAUSALdb_COICDBC_GD01568_9606" = 3657,
    "CAUSALdb_COICDBC_GD01603_10503" = 3657,
    "CAUSALdb_COICDBC_GD01616_11354" = 3657,
    "CAUSALdb_COICNBC_GD01260_1518" = 1834,
    "CAUSALdb_COICUMBC_GD01565_2531" = 1836,
    "CAUSALdb_COMBC_GD01569_4842" = 3657,
    "CAUSALdb_COMBC_GD01604_5225" = 3657,
    "CAUSALdb_CONMBC_GD01605_997" = 3657,
    "CAUSALdb_CONMBC_GD01623_566" = 3657,
    "CAUSALdb_COSMBC_GD01572_5835" = 3657,
    "CAUSALdb_COSMBC_GD01625_3671" = 3657,
    "CAUSALdb_COTBC_GD01627_163" = 3657,
    "CAUSALdb_COTBC_GD01638_2322" = 3656,
    "CAUSALdb_COUMBC_GD01570_7639" = 3656,
    "CAUSALdb_COUMBC_GD01606_6780" = 3657,
    "CAUSALdb_COUMBC_GD01624_11100" = 3657,
    "CAUSALdb_HDOBC_GD01696_12569" = 3060,
    "CAUSALdb_ICBCAC_GD01703_2618" = 3656,
    "CAUSALdb_IOICBC_GD01584_11136" = 3656,
    "CAUSALdb_IOICBC_GD01588_11969" = 3656,
    "CAUSALdb_IOICDBC_GD01589_12768" = 3656,
    "CAUSALdb_IOICUMBC_GD01587_730" = 1834,
    "CAUSALdb_IOTBC_GD01517_11964" = 3657,
    "CAUSALdb_IOUMBC_GD01515_11164" = 3636,
    "CAUSALdb_TBCAC_GD01362_10650" = 3656,
    "CAUSALdb_CCOHDNK_GD01471_1994" = 2971,
    "CAUSALdb_CCONKT_GD01469_5127" = 3113,
    "CAUSALdb_CONK_GD01644_4759" = 3113,
    "CAUSALdb_FAONK_GD01558_1686" = 3113,
    "CAUSALdb_COG_GD01493_2731" = 2920,
    "CAUSALdb_FAOG_GD01555_10183" = 2850,
    "CAUSALdb_HDML_GD01737_8233" = 3595,
    "CAUSALdb_HDMM_GD01811_11150" = 3595,
    "CAUSALdb_POCCM_GD01934_10326" = 3618,
    "CAUSALdb_COCCM_GD01922_2816" = 3629,
    "CAUSALdb_COICDBC_GD01598_8811" = 3657,
    "CAUSALdb_COIBC_GD01608_3447" = 3658,
    "CAUSALdb_COICBC_GD01592_8261" = 3657,
    "CAUSALdb_ICBCAC_GD01873_11669" = 3656,
    "CAUSALdb_CCBCAC_GD01879_6962" = 3656,
    "CAUSALdb_CCBCL_GD01853_2942" = 3656,
    "CAUSALdb_IOICBC_GD01585_12307" = 3656,
    "CAUSALdb_ICBCL_GD01850_1768" = 3656,
    "CAUSALdb_IOIBC_GD01516_7465" = 3657,
    "CAUSALdb_IBCL_GD01885_4725" = 3657,
    "CAUSALdb_IOICBC_GD01586_1728" = 3642,
    "CAUSALdb_ICBCBC_GD01706_1742" = 3657,
    "CAUSALdb_ICBCAC_GD01707_10214" = 3656,
    "CAUSALdb_ICBCL_GD01886_3657" = 3656,
    "CAUSALdb_ICBCL_GD01842_1416" = 3656,
    "CAUSALdb_CMCTCCTC_GD01774_8297" = 3427,
    "CAUSALdb_CMCTCTC_GD01775_255" = 3427,
    "CAUSALdb_CCTCAC_GD01296_11130" = 3408,
    "CAUSALdb_COCCTC_GD01550_12735" = 2920,
    "CAUSALdb_COCCTC_GD01551_2312" = 2920,
    "CAUSALdb_CCTCTC_GD01380_2078" = 3668,
    "CAUSALdb_CCTCAC_GD01379_2907" = 3652,
    "CAUSALdb_CCTC_GD01374_4487" = 3652,
    "CAUSALdb_LL_GD01313_6854" = 3669,
    "CAUSALdb_COCMCTC_GD01434_12293" = 2910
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
