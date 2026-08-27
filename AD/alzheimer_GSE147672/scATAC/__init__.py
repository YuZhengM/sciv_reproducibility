# -*- coding: UTF-8 -*-

import os

import sciv
from yzm_file import StaticMethod

if __name__ == '__main__':
    print("run...")

    file = StaticMethod("TME")

    label: str = "GSE147672_alzheimer"
    base_path: str = "/public/home/lcq/yuzhengmin/data/keti/topic/comparison_result/scATAC/GSE147672"

    sc_atac_h5ad: str = os.path.join(base_path, f"{label}_sc_atac.h5ad")

    # read scATAC-seq data (70631 × 444747)
    adata = sciv.fl.read_sc_atac(os.path.join(base_path, "meta"))
    sciv.pp.filter_data(adata)
    sciv.fl.save_h5ad(adata, sc_atac_h5ad)

    # export fragments file
    sciv.fl.to_pseudo_fragments(adata, os.path.join(base_path, "ArchR", "GSE147672_AD_fragments.tsv"), is_sort=True)

