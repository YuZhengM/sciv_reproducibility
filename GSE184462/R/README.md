`ArchR tutorial` https://www.archrproject.com/bookdown/index.html

> Execute the following command first before executing the R code.

```shell
path="/public/home/lcq/rgzn/yuzhengmin/keti/topic/comparison_result/scATAC/GSE184462/ArchR"
mkdir "$path"

```

```python
import anndata as ad

path = "/public/home/lcq/rgzn/yuzhengmin/keti/topic/result/GSE174367_alzheimer/data"

adata = ad.read_h5ad(f"{path}/trs.h5ad")
adata.obs.to_csv(f"/public/home/lcq/rgzn/yuzhengmin/keti/scATAC/GSE174367/data/GSE174367_AD/annotation_stdn.txt", sep="\t", index=False, encoding="utf-8", lineterminator="\n")
adata.obs.to_csv(f"/public/home/lcq/rgzn/yuzhengmin/keti/topic/comparison_result/scATAC/GSE174367/ArchR/annotation_stdn.txt", sep="\t", index=False, encoding="utf-8", lineterminator="\n")

```


