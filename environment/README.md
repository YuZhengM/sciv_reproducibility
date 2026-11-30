
## Operational dependencies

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

### Python

```shell
pip list
```

```shell
Package                 Version
----------------------- ------------
absl-py                 2.5.0
adjustText              1.4.0
aiofiles                25.1.0
aiohappyeyeballs        2.7.1
aiohttp                 3.14.3
aiosignal               1.4.0
anndata                 0.11.0
annotated-types         0.8.0
array-api-compat        1.15.0
asciitree               0.3.3
attrs                   26.1.0
certifi                 2026.7.22
charset-normalizer      3.5.1
choreographer           1.3.0
colorama                0.4.6
coloredlogs             15.0.1
colorlog                6.12.0
colormap                1.0.4
contourpy               1.3.3
cuda-bindings           13.3.1
cuda-pathfinder         1.6.1
cuda-toolkit            13.0.3.0
cycler                  0.12.1
cykhash                 2.0.1
decorator               5.3.1
Deprecated              1.3.1
dill                    0.4.1
docrep                  0.3.2
donfig                  0.8.1.post1
easydev                 0.13.2
et_xmlfile              2.0.0
etils                   1.14.0
fa2_modified            0.4
fasteners               0.20
filelock                3.32.3
flax                    0.11.2
fonttools               4.63.0
forceatlas2-python      1.1
frozenlist              1.8.0
fsspec                  2026.7.0
future                  1.0.0
google-crc32c           1.8.0
graphtools              2.1.0
grpcio                  1.83.0
gseapy                  1.1.9
h5py                    3.15.1
harmonypy               0.0.10
hdf5plugin              6.0.0
hmmlearn                0.3.3
humanfriendly           10.0
humanize                4.16.0
idna                    3.19
igraph                  0.11.9
jax                     0.6.2
jaxlib                  0.6.2
Jinja2                  3.1.6
joblib                  1.5.3
kaleido                 1.3.0
kiwisolver              1.5.0
legacy-api-wrap         1.5
leidenalg               0.10.2
lightning               2.6.5
lightning-utilities     0.15.3
line_profiler           4.2.0
llvmlite                0.45.1
logistro                2.0.1
louvain                 0.8.2
MACS3                   3.0.4
magic-impute            3.0.0
Markdown                3.10.3
markdown-it-py          4.2.0
MarkupSafe              3.0.3
matplotlib              3.9.2
matplotlib-venn         1.1.2
mdurl                   0.1.2
ml_collections          1.1.0
ml_dtypes               0.6.0
mpmath                  1.3.0
msgpack                 1.2.1
mudata                  0.3.2
multidict               6.7.1
multipledispatch        1.0.0
multiprocess            0.70.19
narwhals                2.25.0
natsort                 8.4.0
networkx                3.3
numba                   0.62.0
numcodecs               0.15.1
numpy                   2.2.6
numpyro                 0.19.0
nvidia-cublas           13.1.1.3
nvidia-cuda-cupti       13.0.85
nvidia-cuda-nvrtc       13.0.88
nvidia-cuda-runtime     13.0.96
nvidia-cudnn-cu13       9.20.0.48
nvidia-cufft            12.0.0.61
nvidia-cufile           1.15.1.6
nvidia-curand           10.4.0.35
nvidia-cusolver         12.0.4.66
nvidia-cusparse         12.6.3.3
nvidia-cusparselt-cu13  0.8.1
nvidia-nccl-cu13        2.29.7
nvidia-nvjitlink        13.3.33
nvidia-nvshmem-cu13     3.4.5
nvidia-nvtx             13.0.85
openpyxl                3.1.5
opt_einsum              3.4.0
optax                   0.2.8
orbax-checkpoint        0.12.4
orjson                  3.12.0
packaging               26.2
palettable              3.3.3
pandas                  2.3.3
patsy                   1.0.2
pexpect                 4.9.0
pillow                  12.3.0
pip                     26.1.2
platformdirs            4.11.3
plotly                  6.9.0
polars                  1.43.2
polars-runtime-32       1.43.2
pooch                   1.9.0
prometheus_client       0.26.0
propcache               0.5.2
protobuf                7.35.1
psutil                  7.2.1
ptyprocess              0.7.0
pyarrow                 25.0.1
PyComplexHeatmap        1.8.5
pydantic                2.13.4
pydantic_core           2.46.4
pydantic-settings       2.15.0
pyfaidx                 0.8.2
Pygments                2.21.0
PyGSP                   0.6.1
pynndescent             0.5.13
pyparsing               3.3.2
pyro-api                0.1.2
pyro-ppl                1.9.1
pysam                   0.24.0
python-dateutil         2.9.0.post0
python-dotenv           1.2.3
pytorch-lightning       2.6.5
pytz                    2026.3.post1
PyYAML                  6.0.3
requests                2.32.3
rich                    15.0.0
rustworkx               0.18.1
scanpy                  1.11.5
scikit-learn            1.5.2
scipy                   1.15.3
sciv                    0.0.213
scprep                  1.1.0
scverse-misc            0.1.3
scvi-tools              1.3.3
seaborn                 0.13.2
session-info2           0.4.2
setuptools              83.0.0
simplejson              4.1.1
six                     1.17.0
snapatac2               2.9.0
sparse                  0.19.2
statannotations         0.7.2
statsmodels             0.14.6
sympy                   1.14.0
tasklogger              1.2.0
tensorboard             2.21.0
tensorboard-data-server 0.7.2
tensorstore             0.1.85
texttable               1.7.0
threadpoolctl           3.6.0
torch                   2.13.0
torchmetrics            1.9.0
tqdm                    4.70.0
treescope               0.1.10
triton                  3.7.1
typeguard               4.6.0
typing_extensions       4.16.0
typing-inspection       0.4.4
tzdata                  2026.3
umap-learn              0.5.7
urllib3                 2.7.0
uvloop                  0.22.1
Werkzeug                3.1.8
wheel                   0.47.0
wrapt                   2.3.0
xarray                  2026.7.0
yarl                    1.24.5
yzm_file                0.0.3
yzm_log                 0.0.2
zarr                    2.18.7
zipp                    4.1.0

```
