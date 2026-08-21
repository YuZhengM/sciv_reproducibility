# -*- coding: UTF-8 -*-

import os.path

import pandas as pd
from matplotlib import pyplot as plt
from yzm_file import StaticMethod
import sciv

file = StaticMethod("TME")

# base_path: str = "/public/home/lcq/yuzhengmin/data/keti"
base_path: str = "/mnt/h/keti"

# read trait information
file_path: str = f"{base_path}/project_code/sciv_reproducibility"
trait_anno_file: str = f"{file_path}/TME/data/traits.xlsx"
trait_info = pd.read_excel(trait_anno_file)

clusters = "cell_type"
columns = ("UMAP1", "UMAP2")

type_colors = ["#1f77b4", "#aec7e8", "#ff7f0e", "#ffbb78", "#2ca02c", "#98df8a", "#d62728", "#ff9896",
               "#9467bd", "#c5b0d5", "#8c564b", "#c49c94", "#e377c1", "#f7b6d2", "#7f7f7f", "#c7c7c7",
               "#bcbd22", "#dbdb8d", "#17becf", "#9edae5"]

cell_types = ['B', 'CD8 TEx', 'Effector CD8 T', 'Endothelial', 'Fibroblasts', 'Memory CD8 T', 'Myeloid',
              'NK1', 'NK2', 'Naive CD4 T', 'Naive CD8 T', 'Plasma B', 'Tfh', 'Th1', 'Th17',
              'Treg', 'Tumor 1', 'Tumor 2', 'Tumor 3', 'Tumor 4']

cell_type_color_map: dict = dict(zip(cell_types, type_colors))

data_path: str = f"{base_path}/topic/result/GSE129785_TME/data"
plot_output = f"{base_path}/topic/plot/GSE129785_TME/feat/knock"

vrs = sciv.fl.read_h5ad(os.path.join(data_path, "vrs_CAUSALdb_CCSRBCC_PE00176_12236.h5ad"))
need_columns = ['barcodes', 'cell_type', 'clusters', 'UMAP1', 'UMAP2', 'latent_umap1', 'latent_umap2', 'latent_tsne1', 'latent_tsne2']
vrs.obs = vrs.obs[need_columns]
vrs.obs['color'] = vrs.obs[clusters].map(cell_type_color_map)

trait_cluster_map: dict = {trait: ['Tumor 1', 'Tumor 2', 'Tumor 3', 'Tumor 4'] for trait in vrs.var.index}

cell_type_sort = [
    "Tumor 1", "Tumor 2", "Tumor 3", "Tumor 4", "Fibroblasts",
    "Endothelial", "Myeloid", "B", "Plasma B", "Tfh", "Th1", "Th17", "Treg",
    "Naive CD4 T", "Naive CD8 T", "CD8 TEx", "Effector CD8 T", "Memory CD8 T",
    "NK1", "NK2"
]

cell_type_sort2 = [
    "Myeloid", "B", "Plasma B", "Tfh", "Th1", "Th17", "Treg",
    "Naive CD4 T", "Naive CD8 T", "CD8 TEx", "Effector CD8 T", "Memory CD8 T",
    "NK1", "NK2", "Endothelial", "Fibroblasts",
    "Tumor 1", "Tumor 2", "Tumor 3", "Tumor 4"
]

cell_type_map_group = [
    "Tumor", "Tumor", "Tumor", "Tumor", "other",
    "other", "other", "other", "other", "other", "other", "other", "other",
    "other", "other", "other", "other", "other",
    "other", "other"
]

vrs.obs["cell_type2"] = vrs.obs["cell_type"].map(dict(zip(cell_type_sort, cell_type_map_group)))

# variant difference
vrs_diff = sciv.pp.get_difference_genes(vrs, "cell_type2")
name = "rank_index"
rank_index = vrs_diff[:, "Tumor"].layers[name].astype(int).ravel().tolist()
vrs_diff.obs[name] = rank_index
variants_anno = vrs_diff.obs.sort_values(name)
id_to_rank = dict(zip(variants_anno["id"], vrs_diff.shape[0] - variants_anno[name]))
vrs.var["top_score"] = vrs.var.index.map(id_to_rank)

_output_: str = f"{plot_output}/heatmap"
file.makedirs(_output_)
_trs_cluster_ = sciv.pp.adata_group(vrs, clusters, axis=1, method="mean")
_trs_cluster_ = _trs_cluster_[cell_type_sort, variants_anno["id"]].copy()
sciv.ul.fig, sciv.ul.ax = plt.subplots(figsize=(4, 3))
sciv.pl.heatmap_annotation(
    adata=_trs_cluster_.T,
    title="VRS",
    label="Mean VRS",
    is_sort=False,
    row_legend=True,
    col_legend=True,
    x_name="Cell type",
    y_name="Variant",
    cluster_method="median",
    cluster_metric="euclidean",
    row_score_name="top_score",
    anno_specific_labels=variants_anno["id"][0:20],
    row_cluster=True,
    cmap="viridis",
    col_show_names=True,
    output=f"{_output_}/heatmap_vrs_mean.pdf"
)
