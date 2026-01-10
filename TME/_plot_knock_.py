# -*- coding: UTF-8 -*-

import os.path

import pandas as pd
from yzm_file import StaticMethod
import sciv

file = StaticMethod("TME")

# read trait information
# file_path: str = "/public/home/lcq/rgzn/yuzhengmin/keti/project_code/sciv_reproducibility"
file_path: str = "E:/software/JetBrains/JetBrains/PyCharm/PyCharmwp/sciv_reproducibility"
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

# base_path: str = "/public/home/lcq/rgzn/yuzhengmin/keti/topic/result/GSE129785_TME/data"
base_path: str = "L:/keti/topic/result/GSE129785_TME/data"
# plot_output = "/public/home/lcq/rgzn/yuzhengmin/keti/topic/plot/GSE129785_TME/feat_knock"
plot_output = "L:/keti/topic/plot/GSE129785_TME/feat_knock"

trs_knock = sciv.fl.read_h5ad(os.path.join(base_path, "knock_trs_CAUSALdb_CCSRBCC_PE00176_12236.h5ad"))
need_columns = ['barcodes', 'cell_type', 'clusters', 'UMAP1', 'UMAP2', 'latent_umap1', 'latent_umap2', 'latent_tsne1', 'latent_tsne2']
trs_knock.obs = trs_knock.obs[need_columns]
trs_knock.obs['color'] = trs_knock.obs[clusters].map(cell_type_color_map)

trait_cluster_map: dict = {trait: ['Tumor 1', 'Tumor 2', 'Tumor 3', 'Tumor 4'] for trait in trs_knock.var.index}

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

for layer in ["knock_effect", "knock_effect_control"]:

    _output_: str = f"{plot_output}/heatmap/{layer}"
    file.makedirs(_output_)
    _trs_cluster_ = sciv.pp.adata_group(trs_knock, clusters, layer=layer, axis=1, method="mean")
    _trs_cluster_ = _trs_cluster_[cell_type_sort, :].copy()
    sciv.pl.heatmap_annotation(
        adata=_trs_cluster_.T,
        width=4,
        height=3,
        title="TRS",
        label="Mean TRS",
        is_sort=False,
        row_legend=True,
        col_legend=True,
        x_name="Cell type",
        y_name="Trait",
        # row_names="names",
        cluster_method="median",
        cluster_metric="euclidean",
        row_cluster=True,
        # col_cluster=True,
        cmap="viridis",
        # cmap="Oranges",
        # x_label_rotation=0,
        # y_label_rotation=0,
        row_show_names=True,
        col_show_names=True,
        output=f"{_output_}/heatmap_{layer}_mean.pdf"
    )

    _output_: str = f"{plot_output}/box/{layer}"
    file.makedirs(_output_)
    _adata_df_ = sciv.pp.adata_map_df(trs_knock, column="value", layer=layer)
    sciv.pl.box_trait(
        _adata_df_,
        x_name="Cell type",
        y_name="TRS",
        value="value",
        title="TRS",
        clusters=clusters,
        rotation=65,
        width=5,
        height=1.5,
        bottom=0,
        line_width=0.3,
        whis=10000,
        order_names=cell_type_sort,
        is_sort=False,
        output=_output_
    )
