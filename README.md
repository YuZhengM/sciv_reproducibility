
# Reproduction of SCIV experimental results

> SCIV: Unveiling the pivotal cell types involved in variant function regulation at a single-cell resolution

![overview.png](record/img/overview.png)

## 1. SCIV process

SCIV tutorial: https://sciv.readthedocs.io/en/latest/

### 1.1 Install SCIV

```shell
conda create --name sciv python=3.12
conda activate sciv
pip install sciv
```

`pip list` information: [README.md](environment/README.md)

### 1.2 Use SCIV

> Simple code execution: [run](run)

```python
import sciv

sc_atac = sciv.fl.read_h5ad(file="/path/sc_atac_file.h5ad")
variant_column_map: dict = {0: "chr", 1: "position", 3: "rsId", 4: "pp"}
variants, trait_info = sciv.fl.read_variants("/path/variant_base_path", column_map=variant_column_map)

# run
trs = sciv.ml.trs(
    adata=sc_atac,
    variants=variants,
    trait_info=trait_info,
    save_path="./result",
    model_dir="./result/poisson_vi",
    is_file_exist_loading=True
)

print(trs)

```

## 2. Result data

### 2.1 Simulate data

1. scATAC-seq data download: [GSE139369_ELM_sim.h5ad](https://bio.liclab.net/scvmap_static/sciv/case_data/simulate/GSE139369_ELM_sim.h5ad)

2. Trait data download: [GSE139369_ELM_sim_trait.tar.gz](https://bio.liclab.net/scvmap_static/sciv/case_data/simulate/GSE139369_ELM_sim_trait.tar.gz)

3. TRS data download: [GSE139369_ELM_sim_trs.h5ad](https://bio.liclab.net/scvmap_static/sciv/case_data/simulate/GSE139369_ELM_sim_trs.h5ad)

### 2.2 PBMC data

1. scATAC-seq data download: [GSE139369_sc_atac_snapATAC2.h5ad](https://bio.liclab.net/scvmap_static/sciv/case_data/pbmc/GSE139369_sc_atac_snapATAC2.h5ad)

2. Trait data download: [GSE139369_sc_atac_snapATAC2_trait.tar.gz](https://bio.liclab.net/scvmap_static/sciv/case_data/pbmc/GSE139369_sc_atac_snapATAC2_trait.tar.gz)

3. TRS data download: [GSE139369_sc_atac_snapATAC2_trs.h5ad](https://bio.liclab.net/scvmap_static/sciv/case_data/pbmc/GSE139369_sc_atac_snapATAC2_trs.h5ad)

### 2.3 TCGA data

1. scATAC-seq data download: [TCGA_sc_atac_finish.h5ad](https://bio.liclab.net/scvmap_static/sciv/case_data/tcga/TCGA_sc_atac_finish.h5ad)

2. Trait data download: [TCGA_sc_atac_finish_trait.tar.gz](https://bio.liclab.net/scvmap_static/sciv/case_data/tcga/TCGA_sc_atac_finish_trait.tar.gz)

3. TRS data download: [TCGA_sc_atac_finish_trs.h5ad](https://bio.liclab.net/scvmap_static/sciv/case_data/tcga/TCGA_sc_atac_finish_trs.h5ad)

### 2.4 Fetal organ data

1. scATAC-seq data download: [33184180_sc_atac_finish.h5ad](https://bio.liclab.net/scvmap_static/sciv/case_data/organ/33184180_sc_atac_finish.h5ad)

2. Trait data download: [33184180_sc_atac_finish_trait.tar.gz](https://bio.liclab.net/scvmap_static/sciv/case_data/organ/33184180_sc_atac_finish_trait.tar.gz)

3. TRS data download: [33184180_sc_atac_finish_trs.h5ad](https://bio.liclab.net/scvmap_static/sciv/case_data/organ/33184180_sc_atac_finish_trs.h5ad)

### 2.5 Alzheimer’s disease data

1. scATAC-seq data download: [GSE174367_AD_snapATAC2.h5ad](https://bio.liclab.net/scvmap_static/sciv/case_data/ad/GSE174367_AD_snapATAC2.h5ad)

2. Trait data download: [GSE174367_AD_snapATAC2_trait.tar.gz](https://bio.liclab.net/scvmap_static/sciv/case_data/ad/GSE174367_AD_snapATAC2_trait.tar.gz)

3. TRS data download: [GSE174367_AD_snapATAC2_trs.h5ad](https://bio.liclab.net/scvmap_static/sciv/case_data/ad/GSE174367_AD_snapATAC2_trs.h5ad)

### 2.6 Basal cell carcinoma data

1. scATAC-seq data download: [GSE129785_TME_sc_atac_snapATAC2.h5ad](https://bio.liclab.net/scvmap_static/sciv/case_data/bcc/GSE129785_TME_sc_atac_snapATAC2.h5ad)

2. Trait data download: [GSE129785_TME_sc_atac_snapATAC2_trait.tar.gz](https://bio.liclab.net/scvmap_static/sciv/case_data/bcc/GSE129785_TME_sc_atac_snapATAC2_trait.tar.gz)

3. TRS data download: [GSE129785_TME_sc_atac_snapATAC2_trs.h5ad](https://bio.liclab.net/scvmap_static/sciv/case_data/bcc/GSE129785_TME_sc_atac_snapATAC2_trs.h5ad)

### 2.7 Heart data

1. scATAC-seq data download: [E-MTAB-12919_sc_atac.h5ad](https://bio.liclab.net/scvmap_static/sciv/case_data/heart/E-MTAB-12919_sc_atac.h5ad)

2. Trait data download: [E-MTAB-12919_sc_atac_trait.tar.gz](https://bio.liclab.net/scvmap_static/sciv/case_data/heart/E-MTAB-12919_sc_atac_trait.tar.gz)

3. TRS data download: [E-MTAB-12919_sc_atac_trs.h5ad](https://bio.liclab.net/scvmap_static/sciv/case_data/heart/E-MTAB-12919_sc_atac_trs.h5ad)

### 2.8 scVMAP platform data

Download website: https://bio.liclab.net/scvmap/download
