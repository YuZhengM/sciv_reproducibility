# -*- coding: UTF-8 -*-

import os.path

import numpy as np
import pandas as pd
from anndata import AnnData
from matplotlib import pyplot as plt
import sciv

file = sciv.ul.file_method("alzheimer_GSE174367")

# base_path: str = "/public/home/lcq/rgzn/yuzhengmin/keti"
base_path: str = "/mnt/h/keti"

# noinspection DuplicatedCode
def add_trs_anno(adata: AnnData) -> AnnData:
    adata = adata[:, trait_info["f_trait_code"]]
    adata.obs = adata.obs[need_columns]
    adata.obs['color'] = adata.obs[clusters].map(cell_type_color_map)
    adata.var.rename_axis("index", inplace=True)
    adata.var = pd.merge(adata.var, trait_info, left_on="id", right_on="f_trait_code", how="inner")
    adata.var["id"] = adata.var["f_trait_abbr"].astype(str) + ", " + adata.var["f_author"].astype(str)
    adata.var.index = adata.var["id"]
    return adata


# read trait information
file_path: str = f"{base_path}/project_code/sciv_reproducibility"
trait_anno_file: str = f"{file_path}/AD/alzheimer_GSE174367/data/traits.xlsx"
trait_info = pd.read_excel(trait_anno_file, sheet_name="Loop3")

clusters = "cell_type"
columns = ("latent_umap1", "latent_umap2")

type_colors = ['#1f77b4', '#ff7f0e', '#2ca02c', '#d62727', '#9467bd', '#8b564a', '#e377c2']
cell_types = ['ASC', 'EX', 'INH', 'MG', 'ODC', 'OPC', 'PER.END']
cell_type_color_map: dict = dict(zip(cell_types, type_colors))

data_path: str = f"{base_path}/topic/result/GSE174367_alzheimer/data"
plot_output = f"{base_path}/topic/plot/GSE174367_alzheimer/feat"

trs = sciv.fl.read_h5ad(os.path.join(data_path, "trs.h5ad"))
need_columns = ['barcodes', 'cluster', 'cell_type', 'clusters', 'latent_umap1', 'latent_umap2', 'latent_tsne1', 'latent_tsne2']
trs = add_trs_anno(trs)
trs.layers["trs"] = trs.X
sciv.ml.association_score(trs)

trait_cluster_map: dict = dict(zip(trs.var.index, [t.split(",") if len(t.split(",")) > 1 else t for t in trait_info["f_cell_type_map"]]))

cell_type_sort = ['MG', 'PER.END', 'ASC', 'ODC', 'OPC', 'EX', 'INH']

_output_: str = f"{plot_output}/cluster"
file.makedirs(_output_)

sciv.ul.fig, sciv.ul.ax = plt.subplots(figsize=(2, 2))
sciv.pl.scatter(
    trs.obs,
    x=columns[0],
    y=columns[1],
    hue=clusters,
    is_text=True,
    size=0.5,
    text_fontsize=3,
    text_lw=0.3,
    type_colors=type_colors,
    close=False
)
plt.legend(title='cell type', fontsize=4, title_fontsize=5, bbox_to_anchor=(1.05, 1), markerscale=4)
sciv.ul.plot_end(x_name="UMAP1", y_name="UMAP2", output=f"{_output_}/atac_umap_text_{clusters}.pdf")

traits = [
    "AD_F900750, Kurki MI. et al",
    "AD_early, Kurki, M.I. et al",
    "AD_F900095, Kurki MI. et al",
    "AD_CA231, Marioni RE. et al",
    "AD_CA184, IGAP. et al",
    "AD_CA183, IGAP. et al",
    "AD_OT344, Jansen IE. et al",
    "AD_dementia, Kurki, M.I. et al",
    "AD_CA230, Marioni RE. et al",
    "AD_GD00445, Kunkle BW. et al",
    "AD_PE01453, Pan-UKB team",
    "AD_F900094, Kurki MI. et al",
    "AD_late, Kurki, M.I. et al",
    "AD_wide, Kurki, M.I. et al",
    "AD_FinnGen, Kurki, M.I. et al",
    "AD_F900653, Kurki MI. et al",
    "MS_F900819, Kurki MI. et al",
    "MS, Kurki, M.I. et al",
    "MS_CA318, Sawcer S. et al",
    "MS_FG02484, Longda Jiang. et al",
    "MS_GCST003566, Andlauer TF. et al",
    "MS_MR11759, Ben Elsworth. et al",
    "MS_PE00263, Pan-UKB team",
    "MS_MR10952, Patsopoulos NA. et al",
    "MS_PE05836, Pan-UKB team",
    "Depression_CA425, Wray NR. et al",
    "Depression_GA468, CTGLAB. et al",
    "Depression_GA585, CTGLAB. et al",
    "Depression_PE01646, Pan-UKB team",
    "Depression_GA596, CTGLAB. et al",
    "Depression_PA00645, Pan-UKB team",
    "DM, Kurki, M.I. et al",
    "DM_F900108, Kurki MI. et al",
    "Depression_CA143, Howard DM. et al",
    "Depression, Kurki, M.I. et al",
    "Epilepsy, Kurki, M.I. et al",
    "Schizophrenia_OT310, PGC. et al"
]

layer = "trs"
_output_: str = f"{plot_output}/heatmap/{layer}"
file.makedirs(_output_)

_trs_cluster_ = sciv.pp.adata_group(trs, clusters, layer=layer, axis=1, method="mean")
_trs_cluster_ = _trs_cluster_[cell_type_sort, :].copy()
sciv.ul.fig, sciv.ul.ax = plt.subplots(figsize=(2.5, 3))
sciv.pl.heatmap_annotation(
    adata=_trs_cluster_.T,
    title="TRS",
    label="Mean TRS",
    is_sort=False,
    row_legend=True,
    col_legend=True,
    x_name="Cell type",
    y_name="Trait",
    row_name="f_trait_label",
    anno_specific_labels=traits,
    category_height=1.5,
    cmap="Oranges",
    col_show_names=True,
    output=f"{_output_}/heatmap_{clusters}_{layer}_mean.pdf"
)

cell_anno = trs.obs.copy()
cell_anno_sorted = cell_anno.iloc[
    cell_anno['cell_type'].astype(
        pd.CategoricalDtype(categories=cell_type_sort, ordered=True)
    ).argsort()
]

# sciv.ul.fig, sciv.ul.ax = plt.subplots(figsize=(3.5, 3))
sciv.ul.fig, sciv.ul.ax = plt.subplots(figsize=(10, 3))
sciv.pl.heatmap_annotation(
    adata=trs[cell_anno_sorted.index].copy().T,
    title="TRS",
    label="TRS",
    is_sort=False,
    row_legend=True,
    col_legend=True,
    x_name="Cell",
    y_name="Trait",
    col_anno_label=True,
    col_name=clusters,
    col_colors=cell_type_color_map,
    row_name="f_trait_label",
    anno_specific_labels=traits,
    category_height=1.5,
    cmap="Oranges",
    output=f"{_output_}/heatmap_cell_{layer}_mean.pdf"
)

for trait in np.array(traits)[[str(t).startswith("AD") for t in traits]]:
    _layer_ = "trs"
    _output_: str = os.path.join(plot_output, trait, "sciv")
    file.makedirs(_output_)
    _adata_df_ = sciv.pp.adata_map_df(trs[:, trait], column="value", layer=_layer_)
    sciv.ul.fig, sciv.ul.ax = plt.subplots(figsize=(3, 2))
    ax = sciv.pl.box(
        _adata_df_,
        x=clusters,
        y="value",
        rotation=65,
        line_width=0.3,
        order_names=cell_type_sort,
        whis=10000,
        is_sort=False,
        close=False
    )

    for spine in ax.spines.values():
        spine.set_visible(True)
        spine.set_color('#333333')

    ax.yaxis.grid(True, linestyle='--', alpha=0.9)
    ax.set_axisbelow(True)
    sciv.ul.plot_end(x_name="Cell type", y_name="TRS", title=trait, output=f"{_output_}/{trait}_trs_box.pdf")

    _adata_df_ = sciv.pp.adata_map_df(trs[:, trait], column="value", layer="tre")
    _adata_df_complete_ = sciv.ul.complete_ratio(df=_adata_df_, value="value", extra_columns=['color'], groupby=clusters)
    sciv.ul.fig, sciv.ul.ax = plt.subplots(figsize=(3, 1.2))
    sciv.pl.bar_class(
        df=_adata_df_complete_,
        title="Enrichment",
        color=(
            cell_type_color_map[
                trait_cluster_map[trait] if isinstance(trait_cluster_map[trait], str)
                else trait_cluster_map[trait][0]
            ],
            "#d7d7d7"
        ),
        groupby=clusters,
        groupby_sort=cell_type_sort,
        text_left_move=0.15,
        output=f"{_output_}/{trait}_trs_bar_class.pdf",
        **{"edgecolor": 'none', "linewidth": 0}
    )

    _adata_df_complete_ = _adata_df_complete_[_adata_df_complete_["value"] == 1].copy()
    _adata_df_complete_ = _adata_df_complete_.sort_values(["rate"], ascending=False)
    sciv.ul.fig, sciv.ul.ax = plt.subplots(figsize=(4, 4), subplot_kw={'projection': 'polar'})
    sciv.pl.radar(
        ax_x=_adata_df_complete_[clusters].tolist(),
        ax_y=_adata_df_complete_["rate"].tolist(),
        center_text=trait,
        y_limit=(-1, 1),
        rotation=30,
        colors=_adata_df_complete_['color'],
        output=f"{_output_}/{trait}_trs_radar_enrichment.pdf"
    )

for trait in np.array(traits)[[str(t).startswith("AD") for t in traits]]:
    _layer_ = "trs"
    _output_: str = f"{plot_output}/{trait}/sciv"
    file.makedirs(_output_)
    _adata_df_ = sciv.pp.adata_map_df(trs[:, trait], column="value", layer=_layer_)
    sciv.ul.fig, sciv.ul.ax = plt.subplots(figsize=(2, 2))
    sciv.pl.pie_label(
        df=_adata_df_,
        map_groupby=trait_cluster_map[trait],
        value="value",
        groupby=clusters,
        fontsize=15,
        colors=[
            cell_type_color_map[
                trait_cluster_map[trait] if isinstance(trait_cluster_map[trait], str) else trait_cluster_map[trait][0]
            ],
            "#DDDDDD"
        ],
        output=f"{_output_}/{trait}_trs_pie.pdf"
    )
    sciv.pl.barcode(
        df=_adata_df_,
        groupby=clusters,
        sort_column="value",
        is_ticks=False,
        ground_true=trait_cluster_map[trait],
        colors=[
            "#DDDDDD",
            cell_type_color_map[
                trait_cluster_map[trait] if isinstance(trait_cluster_map[trait], str) else trait_cluster_map[trait][0]
            ]
        ],
        title=trait,
        output=os.path.join(_output_, f"{trait}_score_rank.svg")
    )

    sciv.ul.fig, sciv.ul.ax = plt.subplots(figsize=(4, 3))
    sciv.pl.scatter_element(
        trs,
        element_name=trait,
        coordinates=columns,
        size=1,
        layers=[_layer_],
        title="TRS",
        bar_title="TRS" if _layer_ != "gchromvar" else "Z score",
        x_name="UMAP1",
        y_name="UMAP2",
        output=_output_
    )

    del _adata_df_
