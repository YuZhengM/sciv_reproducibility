`ArchR tutorial` https://www.archrproject.com/bookdown/index.html

> Execute the following command first before executing the R code.

```shell
#path="/public/home/lcq/rgzn/yuzhengmin/keti/topic/comparison_result/scATAC/GSE174367/ArchR"
path="/work/home/ac1dyrvmyl/keti/topic/comparison_result/scATAC/E-MTAB-12919/ArchR"
mkdir "$path"
cd /work/home/ac1dyrvmyl/keti/scATAC/E-MTAB-12919/data/E-MTAB-12919
cp E-MTAB-12919_fragments.tsv.gz "$path"
cp meta/annotation.txt "$path"/annotation.txt
```

```python
import anndata as ad

# path = "/public/home/lcq/rgzn/yuzhengmin/keti/topic/result/E-MTAB-12919/data"
path="/work/home/ac1dyrvmyl/keti/topic/comparison_result/scATAC/E-MTAB-12919/ArchR"

adata = ad.read_h5ad(f"{path}/trs.h5ad")
# adata.obs.to_csv(f"/public/home/lcq/rgzn/yuzhengmin/keti/scATAC/E-MTAB-12919/data/E-MTAB-12919/annotation_stdn.txt", sep="\t", index=False, encoding="utf-8", lineterminator="\n")
adata.obs.to_csv(f"/work/home/ac1dyrvmyl/keti/scATAC/E-MTAB-12919/data/E-MTAB-12919/annotation_stdn.txt", sep="\t", index=False, encoding="utf-8", lineterminator="\n")
# adata.obs.to_csv(f"/public/home/lcq/rgzn/yuzhengmin/keti/topic/comparison_result/scATAC/E-MTAB-12919/ArchR/annotation_stdn.txt", sep="\t", index=False, encoding="utf-8", lineterminator="\n")
adata.obs.to_csv(f"/work/home/ac1dyrvmyl/keti/topic/comparison_result/scATAC/E-MTAB-12919/ArchR/annotation_stdn.txt", sep="\t", index=False, encoding="utf-8", lineterminator="\n")

```

