# -*- coding: UTF-8 -*-

import os.path
from typing import Union

import numpy as np
import pandas as pd
from anndata import AnnData
import sciv

file = sciv.ul.file_method("coronary_artery_disease_plot")


# noinspection DuplicatedCode
def add_trs_anno(adata: AnnData) -> AnnData:
    adata = adata[:, trait_info["trait_code"]]
    adata.obs = adata.obs[need_columns]
    adata.obs['color'] = adata.obs[clusters].map(cell_type_color_map)
    adata.var.rename_axis("index", inplace=True)
    adata.var = pd.merge(adata.var, trait_info, left_on="id", right_on="trait_code", how="inner")
    adata.var["id"] = adata.var["trait_abbr"].astype(str) + ", " + adata.var["author"].astype(str)
    adata.var.index = adata.var["id"]
    return adata

# base_path: str = "/public/home/lcq/yuzhengmin/data/keti"
base_path: str = "/mnt/h/keti"

# read trait information
file_path: str = f"{base_path}/project_code/sciv_reproducibility"
trait_anno_file: str = f"{file_path}/heart/CAD_plaqview/data/traits.xlsx"
trait_info = pd.read_excel(trait_anno_file, sheet_name="Loop5")

clusters = "cell_type"
columns = ("UMAP1", "UMAP2")

"""
# 'Endothelial', 'Fibroblast', 'Macrophage', 'Mast', 'Pericyte', 'Plasma', 'SMC1', 'SMC2', 'T'
# Endothelial: 内皮细胞
# Fibroblast: 成纤维细胞
# Macrophage: 巨噬细胞
# Mast: 肥大细胞
# Pericyte: 外周细胞
# Plasma: 浆细胞
# SMC1: 平滑肌细胞
# SMC2: 平滑肌细胞
# T: T 细胞
"""

type_colors = ["#1f77b4", "#ff7f0e", "#2ca02c", "#d62727", "#9467bd", "#8b564a", "#e377c2", "#7f7f7f", "#bcbd22"]

cell_types = ['Endothelial', 'Fibroblast', 'Macrophage', 'Mast', 'Pericyte', 'Plasma', 'SMC1', 'SMC2', 'T']

cell_type_color_map: dict = dict(zip(cell_types, type_colors))

data_path: str = f"{base_path}/topic/result/coronary_artery_disease/data"
plot_output = f"{base_path}/topic/plot/coronary_artery_disease/feat"

trs = sciv.fl.read_h5ad(os.path.join(data_path, "trs.h5ad"))
need_columns = ['barcodes', 'cell_type', 'clusters', 'UMAP1', 'UMAP2', 'latent_umap1', 'latent_umap2', 'latent_tsne1', 'latent_tsne2']
trs = add_trs_anno(trs)
trs.layers["trs"] = trs.X
sciv.ml.association_score(trs)

trait_cluster_map: dict = dict(zip(trs.var.index, [t.split(",") if len(t.split(",")) > 1 else t for t in trait_info["f_cell_type_map"]]))

trait_label_sort = ['Basal cell carcinoma', 'Fibroblastic disorders', 'B cell', 'CD4+', 'Lymphocyte', 'CD8+', 'Natural killer', 'Other tumor']

df_trait = trs.var.copy()
df_trait["f_trait_label"] = pd.Categorical(df_trait["f_trait_label"], categories=trait_label_sort, ordered=True)
df_trait_sort = df_trait.sort_values(by="f_trait_label")

cell_type_sort = [
    "Tumor 1", "Tumor 2", "Tumor 3", "Tumor 4", "Fibroblasts",
    "Endothelial", "Myeloid", "B", "Plasma B", "Tfh", "Th1", "Th17", "Treg",
    "Naive CD4 T", "Naive CD8 T", "CD8 TEx", "Effector CD8 T", "Memory CD8 T",
    "NK1", "NK2"
]








