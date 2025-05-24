# scATAC-seq data simulation

## 1. Raw data download

> Use GSE139369 data to run software `simATAC` to simulate scATAC-seq data,
> and download the data from [https://github.com/GreenleafLab/MPAL-Single-Cell-2019](https://github.com/GreenleafLab/MPAL-Single-Cell-2019)

## 2. Processed data can access the entrance


## 3. Executable Codes

> [_simulate_.py](_simulate_.py)
> 
> [simATAC.R](R/simATAC.R)

## 4. Operational dependencies

```shell
R
```

```R
sessionInfo()
```

```R
R version 4.3.2 (2023-10-31)
Platform: x86_64-pc-linux-gnu (64-bit)
Running under: CentOS Linux 7 (Core)

Matrix products: default
BLAS:   /public/home/lcq/rgzn/yuzhengmin/software/R/lib64/R/lib/libRblas.so
LAPACK: /public/home/lcq/rgzn/yuzhengmin/software/R/lib64/R/lib/libRlapack.so;  LAPACK version 3.11.0

locale:
 [1] LC_CTYPE=en_US.UTF-8       LC_NUMERIC=C
 [3] LC_TIME=en_US.UTF-8        LC_COLLATE=en_US.UTF-8
 [5] LC_MONETARY=en_US.UTF-8    LC_MESSAGES=en_US.UTF-8
 [7] LC_PAPER=en_US.UTF-8       LC_NAME=C
 [9] LC_ADDRESS=C               LC_TELEPHONE=C
[11] LC_MEASUREMENT=en_US.UTF-8 LC_IDENTIFICATION=C

time zone: Asia/Shanghai
tzcode source: system (glibc)

attached base packages:
[1] stats4    stats     graphics  grDevices utils     datasets  methods
[8] base

other attached packages:
 [1] lubridate_1.9.3             forcats_1.0.0
 [3] stringr_1.5.1               dplyr_1.1.4
 [5] purrr_1.0.2                 readr_2.1.5
 [7] tidyr_1.3.1                 tibble_3.2.1
 [9] ggplot2_3.5.1               tidyverse_2.0.0
[11] Matrix_1.6-5                simATAC_1.0.0
[13] SingleCellExperiment_1.24.0 SummarizedExperiment_1.32.0
[15] Biobase_2.62.0              GenomicRanges_1.54.1
[17] GenomeInfoDb_1.38.8         IRanges_2.36.0
[19] S4Vectors_0.40.2            BiocGenerics_0.48.1
[21] MatrixGenerics_1.14.0       matrixStats_1.4.1

loaded via a namespace (and not attached):
 [1] tidyselect_1.2.1        viridisLite_0.4.2       mixtools_2.0.0
 [4] bitops_1.0-9            fastmap_1.2.0           lazyeval_0.2.2
 [7] RCurl_1.98-1.16         digest_0.6.37           timechange_0.3.0
[10] lifecycle_1.0.4         survival_3.7-0          magrittr_2.0.3
[13] kernlab_0.9-33          compiler_4.3.2          rlang_1.1.4
[16] tools_4.3.2             utf8_1.2.4              data.table_1.16.2
[19] ggsignif_0.6.4          S4Arrays_1.2.1          htmlwidgets_1.6.4
[22] DelayedArray_0.28.0     abind_1.4-8             withr_3.0.1
[25] grid_4.3.2              fansi_1.0.6             ggpubr_0.6.0
[28] colorspace_2.1-1        Rhdf5lib_1.22.1         scales_1.3.0
[31] MASS_7.3-60             cli_3.6.3               crayon_1.5.3
[34] generics_0.1.3          httr_1.4.7              tzdb_0.4.0
[37] rhdf5_2.44.0            zlibbioc_1.48.2         splines_4.3.2
[40] XVector_0.42.0          vctrs_0.6.5             jsonlite_1.8.9
[43] carData_3.0-5           car_3.1-3               hms_1.1.3
[46] rstatix_0.7.2           Formula_1.2-5           plotly_4.10.4
[49] glue_1.8.0              stringi_1.8.4           gtable_0.3.5
[52] munsell_0.5.1           pillar_1.9.0            htmltools_0.5.8.1
[55] rhdf5filters_1.12.1     GenomeInfoDbData_1.2.11 R6_2.5.1
[58] lattice_0.22-6          backports_1.5.0         segmented_2.1-3
[61] broom_1.0.7             SparseArray_1.2.4       nlme_3.1-166
[64] checkmate_2.3.2         pkgconfig_2.0.3
```

