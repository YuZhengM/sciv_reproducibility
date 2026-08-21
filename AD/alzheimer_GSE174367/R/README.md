`ArchR tutorial` https://www.archrproject.com/bookdown/index.html

> Execute the following command first before executing the R code.

```shell
#path="/public/home/lcq/yuzhengmin/data/keti/topic/comparison_result/scATAC/GSE174367/ArchR"
path="/mnt/h/keti/topic/comparison_result/scATAC/GSE174367/ArchR"
mkdir "$path"
cd /public/home/lcq/yuzhengmin/data/keti/scATAC/GSE174367/data/GSE174367_AD
cp GSE174367_AD_fragments.tsv.gz "$path"
cp annotation_stdn.txt annotation_stdn_old.txt
```

```python
import anndata as ad

# path = "/public/home/lcq/yuzhengmin/data/keti/topic/result/GSE174367_alzheimer/data"
path = "/mnt/h/keti/topic/result/GSE174367_alzheimer/data"

adata = ad.read_h5ad(f"{path}/trs.h5ad")
# adata.obs.to_csv(f"/public/home/lcq/yuzhengmin/data/keti/scATAC/GSE174367/data/GSE174367_AD/annotation_stdn.txt", sep="\t", index=False, encoding="utf-8", lineterminator="\n")
adata.obs.to_csv(f"/mnt/j/keti/scATAC/GSE174367/data/GSE174367_AD/annotation_stdn.txt", sep="\t", index=False, encoding="utf-8", lineterminator="\n")
# adata.obs.to_csv(f"/public/home/lcq/yuzhengmin/data/keti/topic/comparison_result/scATAC/GSE174367/ArchR/annotation_stdn.txt", sep="\t", index=False, encoding="utf-8", lineterminator="\n")
adata.obs.to_csv(f"/mnt/h/keti/topic/comparison_result/scATAC/GSE174367/ArchR/annotation_stdn.txt", sep="\t", index=False, encoding="utf-8", lineterminator="\n")

```
