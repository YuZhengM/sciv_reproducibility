# https://github.com/szhaolab/scads
# First, follow the tutorial to complete the scads, and then run the following command
conda activate polyfun
pip install "setuptools<81"
conda install -n polyfun -c bioconda bedtools -y
pip install "pandas<3"
pip install "numpy<2"
pip install "pyarrow==18.1.0"
pip install "bitarray==2.9.3"

# R
# install.packages("SeuratObject")
# BiocManager::install("BSgenome.Hsapiens.UCSC.hg19")
# install.packages('R.utils')
