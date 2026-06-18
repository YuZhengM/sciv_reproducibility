# -*- coding: UTF-8 -*-

import os.path

import pandas as pd
from anndata import AnnData
from yzm_file import StaticMethod
import sciv

file = StaticMethod("GSE139369_B")


# noinspection DuplicatedCode
def add_trs_anno(adata: AnnData) -> AnnData:
    adata = adata[:, trait_info["f_trait_code"]]
    adata.obs = adata.obs[need_columns]
    adata.var.rename_axis("index", inplace=True)
    adata.var = pd.merge(adata.var, trait_info, left_on="id", right_on="f_trait_code", how="inner")
    adata.var["id"] = adata.var["f_trait_abbr"].astype(str) + ", " + adata.var["f_author"].astype(str)
    adata.var.index = adata.var["id"]
    return adata


# read trait information
file_path: str = "/public/home/lcq/rgzn/yuzhengmin/keti/project_code/sciv_reproducibility"
trait_anno_file: str = f"{file_path}/GSE139369_B/data/traits.xlsx"
trait_info = pd.read_excel(trait_anno_file, sheet_name="Loop1")

clusters = "cell_type"
columns = ("UMAP1", "UMAP2")

base_path: str = "/public/home/lcq/rgzn/yuzhengmin/keti/topic/result/GSE139369_B/data"
plot_output = "/public/home/lcq/rgzn/yuzhengmin/keti/topic/plot/GSE139369_B/feat"

trs = sciv.fl.read_h5ad(os.path.join(base_path, "trs.h5ad"))

need_columns = ['barcodes', 'cell_type', 'clusters', 'UMAP1', 'UMAP2', 'latent_umap1', 'latent_umap2', 'latent_tsne1', 'latent_tsne2']
trs = add_trs_anno(trs)

trs.layers["trs"] = trs.X
sciv.ml.association_score(trs)

_output_: str = f"{plot_output}/cluster"
file.makedirs(_output_)
sciv.pl.scatter_atac(
    trs,
    clusters=clusters,
    columns=columns,
    is_text=True,
    size=0.5,
    text_fontsize=3,
    output=f"{_output_}/atac_umap_text_{clusters}.pdf"
)

_output_: str = f"{plot_output}/cluster"
file.makedirs(_output_)
sciv.pl.scatter_atac(
    trs,
    clusters=clusters,
    columns=("latent_tsne1", "latent_tsne2"),
    is_text=True,
    size=0.5,
    text_fontsize=3,
    output=f"{_output_}/atac_latent_tsne_text_{clusters}.pdf"
)

cell_type_sort = ['HSC', 'LMPP', 'CLP', 'Pro-B', 'Pre-B', 'Naive B', 'Memory B', 'Plasma B']

layer = "trs"
_output_: str = f"{plot_output}/heatmap/{layer}"
file.makedirs(_output_)
_trs_cluster_ = sciv.pp.adata_group(trs, clusters, layer=layer, axis=1, method="mean")
sciv.pl.heatmap_annotation(
    adata=_trs_cluster_.T[:, cell_type_sort].copy(),
    width=3.5,
    height=3,
    title="TRS",
    label="Mean TRS",
    is_sort=False,
    row_legend=True,
    col_legend=True,
    x_name="Cell type",
    y_name="Trait",
    # row_name="f_trait_code",
    category_height=1.5,
    # row_names="names",
    # cluster_method="median",
    # cluster_metric="euclidean",
    # row_cluster=True,
    # col_cluster=True,
    # cmap="viridis",
    cmap="Oranges",
    # x_label_rotation=0,
    # y_label_rotation=0,
    row_show_names=True,
    col_show_names=True,
    label_size=7,
    fontsize=7,
    output=f"{_output_}/heatmap_{layer}_mean.pdf"
)


_output_: str = f"{plot_output}/kde"
file.makedirs(_output_)
sciv.pl.kde(trs, layer="trs_source", axis=0, title="TRS (source)", output=f"{_output_}/kde_trs_source.pdf", is_legend=False)
sciv.pl.kde(trs, layer="trs", axis=0, title="TRS (scale)", output=f"{_output_}/kde_trs.pdf", is_legend=False)
sciv.pl.kde(trs, layer="trs_source", axis=0, title="TRS (source)", output=f"{_output_}/kde_trs_source_legend.pdf")
sciv.pl.kde(trs, layer="trs", axis=0, title="TRS (scale)", output=f"{_output_}/kde_trs_legend.pdf")


trait = "ALL, Fulong Yu. et al"

_layer_ = "trs"
_output_: str = f"{plot_output}/{trait}/sciv"
file.makedirs(_output_)
_adata_df_ = sciv.pp.adata_map_df(trs, column="value", layer=_layer_)
sciv.pl.scatter_element(
    trs,
    columns=columns,
    right=0.8,
    size=1,
    layers=[_layer_],
    title="TRS",
    trait_name=trait,
    output=_output_
)

palette = [
    "#3C4E99",  # HSC - 深蓝
    "#44519B",  # LMPP - 蓝紫
    "#4E5AA0",  # CLP - 浅蓝
    "#5E6DAD",  # Pro-B - 淡蓝
    "#7288BE",  # Pre-B - 天蓝
    "#80A6C6",  # Naive B - 浅蓝
    "#8AC4C5",  # Memory B - 青蓝
    "#A0D2BB"   # Plasma B - 淡青
]

sciv.pl.box_trait(
    _adata_df_,
    trait_name=trait,
    x_name="Cell type",
    y_name="TRS",
    value="value",
    title="TRS",
    clusters=clusters,
    order_names=cell_type_sort,
    palette=palette,
    rotation=65,
    width=8,
    height=2.5,
    bottom=0,
    line_width=0.3,
    whis=10000,
    is_sort=False,
    output=_output_
)


_adata_df_ = _adata_df_[_adata_df_["id"] == trait]
sciv.pl.pseudo_time_score(_adata_df_, "", "value", output=f"{_output_}/heatmap_{layer}_mean.pdf")
