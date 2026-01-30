# -*- coding: UTF-8 -*-

import os.path

import pandas as pd
from anndata import AnnData
from yzm_file import StaticMethod
import sciv

file = StaticMethod("33184180")

base_path: str = "/mnt/l/keti/topic/result/33184180/data"
plot_output = "/mnt/l/keti/topic/plot/33184180/feat"

trait_data = pd.read_excel(
    "/mnt/e/software/JetBrains/JetBrains/PyCharm/PyCharmwp/sciv_reproducibility/33184180/data/traits.xlsx",
    # sheet_name="Loop2"
    sheet_name="Loop3"
)

trs_consistent_finish = sciv.fl.read_h5ad(f"{base_path}/trs_consistent_finish.h5ad")
tissue_type_trs_consistent = sciv.fl.read_h5ad(f"{base_path}/tissue_type_trs_consistent_finish.h5ad")
cell_type_trs_consistent = sciv.fl.read_h5ad(f"{base_path}/cell_type_trs_consistent_finish.h5ad")

trait_data = trait_data[trait_data["f_trait_code"].isin(trs_consistent_finish.var["id"])]
trait_data.to_excel(
    "/mnt/e/software/JetBrains/JetBrains/PyCharm/PyCharmwp/sciv_reproducibility/33184180/data/trs_traits.xlsx",
    index=False
)

reference_order = trait_data["f_trait_code"]
trs_consistent_finish = trs_consistent_finish[:, reference_order].copy()
tissue_type_trs_consistent = tissue_type_trs_consistent[:, reference_order].copy()
cell_type_trs_consistent = cell_type_trs_consistent[:, reference_order].copy()

tissue_type_trs_consistent.var["f_tissue_type"] = trait_data["f_tissue_type"].tolist()
cell_type_trs_consistent.var["f_tissue_type"] = trait_data["f_tissue_type"].tolist()

tissue_type_sort = [
    "adrenal",
    "cerebellum",
    "cerebrum",
    "eye",
    "heart",
    "intestine",
    "kidney",
    "liver",
    "lung",
    "muscle",
    "pancreas",
    "placenta",
    "spleen",
    "stomach",
    "thymus",
]

_output_: str = f"{plot_output}/cluster"
file.makedirs(_output_)

cell_anno = trs_consistent_finish.obs.copy()

sciv.pl.scatter_3d(
    cell_anno,
    "umap3d_1",
    "umap3d_2",
    "umap3d_3",
    "tissue",
    "UMAP1",
    "UMAP2",
    "UMAP3",
    "scATAC-seq tissue type 3D",
    size=0.001,
    output=f"{_output_}/sc_atac_tissue_umap.png"
)


import matplotlib.colors as mcolors
colors = sciv.ul.generate_hex_colors(cell_anno["tissue_cell_type"].unique().size)
combined_cmap = mcolors.ListedColormap(colors, name='combined_tab20')

sciv.pl.scatter_3d(
    cell_anno,
    "umap3d_1",
    "umap3d_2",
    "umap3d_3",
    "tissue_cell_type",
    "UMAP1",
    "UMAP2",
    "UMAP3",
    "scATAC-seq cell type 3D",
    cmap=combined_cmap,
    is_add_legend=False,
    size=0.0005,
    output=f"{_output_}/sc_atac_cell_type_umap.png"
)



layer = "trs"
_output_: str = f"{plot_output}/heatmap/{layer}"
file.makedirs(_output_)

sciv.pl.heatmap_annotation(
    adata=tissue_type_trs_consistent.T,
    width=5,
    height=7,
    title="TRS",
    label="Mean TRS",
    is_sort=False,
    row_legend=True,
    col_legend=True,
    row_anno_label=True,
    col_anno_label=True,
    x_name="Tissue type",
    y_name="Trait",
    row_name="f_tissue_type",
    col_name="tissue",
    # category_height=1.5,
    # row_split=3,
    # row_split_gap=0.6,
    x_label_rotation=65,
    cluster_method="median",
    cluster_metric="euclidean",
    # row_cluster=True,
    # col_cluster=True,
    label_size=9,
    fontsize=9,
    # cmap="viridis",
    cmap="Oranges",
    # x_label_rotation=0,
    # y_label_rotation=0,
    row_show_names=True,
    col_show_names=True,
    output=f"{_output_}/heatmap_{layer}_mean.pdf"
)

sciv.pl.heatmap_annotation(
    adata=tissue_type_trs_consistent.T,
    layer="median",
    width=5,
    height=7,
    title="TRS",
    label="Mean TRS",
    is_sort=False,
    row_legend=True,
    col_legend=True,
    col_anno_label=True,
    x_name="Tissue type",
    y_name="Trait",
    col_name="tissue",
    # category_height=1.5,
    # row_split=3,
    # row_split_gap=0.6,
    x_label_rotation=65,
    cluster_method="median",
    cluster_metric="euclidean",
    # row_cluster=True,
    # col_cluster=True,
    label_size=9,
    fontsize=9,
    # cmap="viridis",
    cmap="Oranges",
    # x_label_rotation=0,
    # y_label_rotation=0,
    row_show_names=True,
    col_show_names=True,
    output=f"{_output_}/heatmap_{layer}_median.pdf"
)


cell_type_trs_consistent.obs["tissue_type"] = cell_type_trs_consistent.obs["tissue_cell_type"].str.split("__", expand=True)[0]
cell_type_trs_consistent.obs["cell_type"] = cell_type_trs_consistent.obs["tissue_cell_type"].str.split("__", expand=True)[1]

sciv.pl.heatmap_annotation(
    adata=cell_type_trs_consistent.T,
    width=7,
    height=10,
    title="TRS",
    label="Mean TRS",
    is_sort=False,
    row_legend=True,
    col_legend=True,
    row_anno_label=True,
    col_anno_label=True,
    x_name="Cell type",
    y_name="Trait",
    row_name="f_tissue_type",
    col_name="tissue_type",
    # category_height=1.5,
    # row_split=3,
    # row_split_gap=0.6,
    x_label_rotation=-45,
    cluster_method="median",
    cluster_metric="euclidean",
    # row_cluster=True,
    # col_cluster=True,
    label_size=9,
    fontsize=9,
    # cmap="viridis",
    cmap="Oranges",
    # x_label_rotation=0,
    # y_label_rotation=0,
    row_show_names=True,
    col_show_names=True,
    output=f"{_output_}/heatmap_{layer}_cell_type_mean_info.pdf"
)

