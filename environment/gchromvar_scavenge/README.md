
## Operational dependencies

> https://sankaranlab.github.io/SCAVENGE/

### R

```shell
R
```

```R
sessionInfo()
```

```R
R version 4.5.3 (2026-03-11)
Platform: x86_64-conda-linux-gnu
Running under: Ubuntu 24.04.4 LTS

Matrix products: default
BLAS/LAPACK: /mnt/f/software/Miniconda/envs/R/lib/libopenblasp-r0.3.32.so;  LAPACK version 3.12.0

locale:
 [1] LC_CTYPE=C.UTF-8       LC_NUMERIC=C           LC_TIME=C.UTF-8
 [4] LC_COLLATE=C.UTF-8     LC_MONETARY=C.UTF-8    LC_MESSAGES=C.UTF-8
 [7] LC_PAPER=C.UTF-8       LC_NAME=C              LC_ADDRESS=C
[10] LC_TELEPHONE=C         LC_MEASUREMENT=C.UTF-8 LC_IDENTIFICATION=C

time zone: Asia/Shanghai
tzcode source: system (glibc)

attached base packages:
[1] parallel  stats4    stats     graphics  grDevices utils     datasets
[8] methods   base

other attached packages:
 [1] doParallel_1.0.17                 iterators_1.0.14
 [3] foreach_1.5.2                     filesstrings_3.4.0
 [5] circlize_0.4.18                   Metrics_0.1.4
 [7] magick_2.9.1                      lubridate_1.9.5
 [9] forcats_1.0.1                     stringr_1.6.0
[11] purrr_1.2.2                       readr_2.2.0
[13] tidyr_1.3.2                       tibble_3.3.1
[15] ggplot2_4.0.2                     tidyverse_2.0.0
[17] Seurat_5.4.0                      SeuratObject_5.4.0
[19] sp_2.2-1                          igraph_2.2.3
[21] BSgenome.Hsapiens.UCSC.hg19_1.4.3 BSgenome.Hsapiens.UCSC.hg38_1.4.5
[23] BSgenome_1.78.0                   rtracklayer_1.70.1
[25] BiocIO_1.20.0                     Biostrings_2.78.0
[27] XVector_0.50.0                    GenomeInfoDb_1.46.2
[29] dplyr_1.2.1                       data.table_1.18.2.1
[31] SummarizedExperiment_1.40.0       Biobase_2.70.0
[33] GenomicRanges_1.62.1              Seqinfo_1.0.0
[35] IRanges_2.44.0                    S4Vectors_0.49.1-1
[37] BiocGenerics_0.56.0               generics_0.1.4
[39] MatrixGenerics_1.22.0             matrixStats_1.5.0
[41] gchromVAR_0.3.2                   chromVAR_1.32.0
[43] SCAVENGE_1.0.2                    Matrix_1.7-5
[45] hdf5r_1.3.12

loaded via a namespace (and not attached):
  [1] RcppAnnoy_0.0.23            splines_4.5.3
  [3] later_1.4.8                 bitops_1.0-9
  [5] polyclip_1.10-7             XML_3.99-0.23
  [7] DirichletMultinomial_1.52.0 fastDummies_1.7.5
  [9] lifecycle_1.0.5             pwalign_1.6.0
 [11] globals_0.19.1              lattice_0.22-9
 [13] MASS_7.3-65                 magrittr_2.0.5
 [15] plotly_4.12.0               yaml_2.3.12
 [17] httpuv_1.6.17               otel_0.2.0
 [19] sctransform_0.4.3           spam_2.11-3
 [21] spatstat.sparse_3.1-0       reticulate_1.46.0
 [23] cowplot_1.2.0               pbapply_1.7-4
 [25] DBI_1.3.0                   RColorBrewer_1.1-3
 [27] abind_1.4-8                 Rtsne_0.17
 [29] RCurl_1.98-1.18             ggrepel_0.9.8
 [31] irlba_2.3.7                 listenv_0.10.1
 [33] spatstat.utils_3.2-2        seqLogo_1.76.0
 [35] goftest_1.2-3               RSpectra_0.16-2
 [37] spatstat.random_3.4-5       fitdistrplus_1.2-6
 [39] parallelly_1.47.0           codetools_0.2-20
 [41] DelayedArray_0.36.1         DT_0.34.0
 [43] shape_1.4.6.1               tidyselect_1.2.1
 [45] UCSC.utils_1.6.1            farver_2.1.2
 [47] spatstat.explore_3.8-0      GenomicAlignments_1.46.0
 [49] jsonlite_2.0.0              progressr_0.19.0
 [51] ggridges_0.5.7              survival_3.8-6
 [53] tools_4.5.3                 TFMPvalue_1.0.0
 [55] ica_1.0-3                   Rcpp_1.1.1-1
 [57] glue_1.8.0                  gridExtra_2.3
 [59] SparseArray_1.10.10         withr_3.0.2
 [61] fastmap_1.2.0               caTools_1.18.3
 [63] digest_0.6.39               timechange_0.4.0
 [65] R6_2.6.1                    mime_0.13
 [67] colorspace_2.1-2            scattermore_1.2
 [69] gtools_3.9.5                tensor_1.5.1
 [71] spatstat.data_3.1-9         RSQLite_2.4.6
 [73] cigarillo_1.0.0             httr_1.4.8
 [75] htmlwidgets_1.6.4           S4Arrays_1.10.1
 [77] TFBSTools_1.48.0            uwot_0.2.4
 [79] pkgconfig_2.0.3             gtable_0.3.6
 [81] blob_1.3.0                  lmtest_0.9-40
 [83] S7_0.2.1-1                  htmltools_0.5.9
 [85] dotCall64_1.2               strex_2.0.1
 [87] scales_1.4.0                png_0.1-9
 [89] spatstat.univar_3.1-7       tzdb_0.5.0
 [91] reshape2_1.4.5              rjson_0.2.23
 [93] nlme_3.1-169                curl_7.0.0
 [95] GlobalOptions_0.1.4         cachem_1.1.0
 [97] zoo_1.8-15                  KernSmooth_2.23-26
 [99] miniUI_0.1.2                restfulr_0.0.16
[101] pillar_1.11.1               grid_4.5.3
[103] vctrs_0.7.3                 RANN_2.6.2
[105] promises_1.5.0              xtable_1.8-8
[107] cluster_2.1.8.2             cli_3.6.6
[109] compiler_4.5.3              Rsamtools_2.26.0
[111] rlang_1.2.0                 crayon_1.5.3
[113] future.apply_1.20.2         plyr_1.8.9
[115] stringi_1.8.7               deldir_2.0-4
[117] viridisLite_0.4.3           BiocParallel_1.44.0
[119] lazyeval_0.2.3              spatstat.geom_3.7-3
[121] RcppHNSW_0.6.0              hms_1.1.4
[123] patchwork_1.3.2             bit64_4.6.0-1
[125] future_1.70.0               shiny_1.13.0
[127] ROCR_1.0-12                 memoise_2.0.1
[129] bit_4.6.0
```
