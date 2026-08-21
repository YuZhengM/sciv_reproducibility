`ArchR tutorial` https://www.archrproject.com/bookdown/index.html

```shell
cd /public/home/lcq/yuzhengmin/data/keti/scATAC/GSE129785/data/GSE129785_TME
cp GSE129785_TME_fragments.tsv.gz GSE129785_TME_symbol_fragments.tsv.gz
gzip -d GSE129785_TME_symbol_fragments.tsv.gz
head GSE129785_TME_symbol_fragments.tsv
# Delete comment line
sed -i '1,3d' GSE129785_TME_symbol_fragments.tsv
# Convert the `#` symbol in barcodes to a `_` symbol, otherwise ArchR will report an error when reading
sed -i 's/#/_/g' GSE129785_TME_symbol_fragments.tsv
head GSE129785_TME_symbol_fragments.tsv
bgzip GSE129785_TME_symbol_fragments.tsv
mkdir /public/home/lcq/yuzhengmin/data/keti/topic/comparison_result/scATAC/GSE129785/ArchR
cp GSE129785_TME_symbol_fragments.tsv.gz /public/home/lcq/yuzhengmin/data/keti/topic/comparison_result/scATAC/GSE129785/ArchR/
cp annotation_stdn.txt /public/home/lcq/yuzhengmin/data/keti/topic/comparison_result/scATAC/GSE129785/ArchR/
```
