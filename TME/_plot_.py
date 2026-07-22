# -*- coding: UTF-8 -*-

import os.path

import pandas as pd
from anndata import AnnData
import sciv
from matplotlib import pyplot as plt

file = sciv.ul.file_method("TME")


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

# base_path: str = "/public/home/lcq/rgzn/yuzhengmin/keti"
base_path: str = "/mnt/h/keti"

# read trait information
file_path: str = f"{base_path}/project_code/sciv_reproducibility"
trait_anno_file: str = f"{file_path}/TME/data/traits.xlsx"
trait_info = pd.read_excel(trait_anno_file, sheet_name="Loop5")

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
plot_output = f"{base_path}/topic/plot/GSE129785_TME/feat"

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

cell_type_sort2 = [
    "Myeloid", "B", "Plasma B", "Tfh", "Th1", "Th17", "Treg",
    "Naive CD4 T", "Naive CD8 T", "CD8 TEx", "Effector CD8 T", "Memory CD8 T",
    "NK1", "NK2", "Endothelial", "Fibroblasts",
    "Tumor 1", "Tumor 2", "Tumor 3", "Tumor 4"
]

scavenge_path: str = f"{base_path}/topic/comparison_result/sc_variant/scATAC/GSE129785_TME"
scavenge_trs = sciv.fl.read_h5ad(os.path.join(scavenge_path, "GSE129785_TME_trs.h5ad"))
# noinspection DuplicatedCode
scavenge_trs = scavenge_trs[:, trait_info["f_trait_code"]]
scavenge_trs.obs.rename_axis("index", inplace=True)
scavenge_trs.obs.index = scavenge_trs.obs["barcodes"].str.split("-", expand=True)[0].values
scavenge_trs.obs = pd.merge(scavenge_trs.obs, trs.obs[['latent_umap1', 'latent_umap2', 'latent_tsne1', 'latent_tsne2']], how="left", left_index=True, right_index=True)
scavenge_trs = add_trs_anno(scavenge_trs)

scavenge_trs.layers["scavenge"] = scavenge_trs.X
scavenge_trs.layers["scavenge_z_score"] = sciv.tl.z_score_normalize(scavenge_trs.X, is_sklearn=True)
scavenge_trs.layers["gchromvar_z_score"] = sciv.tl.z_score_normalize(scavenge_trs.layers["gchromvar"], is_sklearn=True)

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
plt.legend(title='Cell type', fontsize=4, title_fontsize=5, bbox_to_anchor=(1.05, 1), markerscale=4)
sciv.ul.plot_end(x_name="UMAP1", y_name="UMAP2", output=f"{_output_}/atac_umap_text_{clusters}.pdf")

layer = "trs"
_output_: str = f"{plot_output}/heatmap/{layer}"
file.makedirs(_output_)
_trs_cluster_ = sciv.pp.adata_group(trs, clusters, layer=layer, axis=1, method="mean")
_trs_cluster_ = _trs_cluster_[cell_type_sort, :][:, df_trait_sort.index].copy()
sciv.ul.fig, sciv.ul.ax = plt.subplots(figsize=(3.5, 2.4))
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
    anno_specific_labels=df_trait_sort.index,
    category_height=1.5,
    row_split=_trs_cluster_.var["f_trait_label"],
    row_split_order=_trs_cluster_.var["f_trait_label"].unique().tolist(),
    row_split_gap=0.6,
    cmap="Oranges",
    col_show_names=True,
    label_size=7,
    fontsize=7,
    output=f"{_output_}/heatmap_{layer}_mean.pdf"
)

for layer in ["gchromvar", "scavenge", "gchromvar_z_score", "scavenge_z_score"]:
    _output_: str = f"{plot_output}/heatmap/{layer}"
    file.makedirs(_output_)
    _trs_cluster_ = sciv.pp.adata_group(scavenge_trs, clusters, layer=layer, axis=1, method="mean")
    _trs_cluster_ = _trs_cluster_[cell_type_sort, :][:, df_trait_sort.index].copy()
    sciv.ul.fig, sciv.ul.ax = plt.subplots(figsize=(3.5, 2.4))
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
        anno_specific_labels=df_trait_sort.index,
        category_height=1.5,
        row_split=_trs_cluster_.var["f_trait_label"],
        row_split_order=_trs_cluster_.var["f_trait_label"].unique().tolist(),
        row_split_gap=0.6,
        cmap="Oranges",
        col_show_names=True,
        label_size=7,
        fontsize=7,
        output=f"{_output_}/heatmap_{layer}_mean.pdf"
    )

for trait in df_trait_sort.index:
    _layer_ = "trs"
    _output_: str = os.path.join(plot_output, trait, "sciv")
    file.makedirs(_output_)
    _adata_df_ = sciv.pp.adata_map_df(trs[:, trait], column="value", layer=_layer_)
    sciv.ul.fig, sciv.ul.ax = plt.subplots(figsize=(5, 1.2))
    ax = sciv.pl.box(
        _adata_df_,
        x=clusters,
        y="value",
        rotation=65,
        line_width=0.3,
        whis=10000,
        order_names=cell_type_sort2,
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
    sciv.ul.fig, sciv.ul.ax = plt.subplots(figsize=(5, 1.2))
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
        text_fontsize=8,
        y_limit=(-1, 1),
        rotation=30,
        colors=_adata_df_complete_['color'],
        output=f"{_output_}/{trait}_trs_radar_enrichment.pdf"
    )

    for _layer_ in ["gchromvar", "scavenge"]:
        _output_: str = f"{plot_output}/{trait}/{_layer_}"
        file.makedirs(_output_)
        _adata_df_ = sciv.pp.adata_map_df(scavenge_trs[:, trait], column="value", layer=_layer_)
        sciv.ul.fig, sciv.ul.ax = plt.subplots(figsize=(5, 1.2))
        ax = sciv.pl.box(
            _adata_df_,
            x=clusters,
            y="value",
            rotation=65,
            line_width=0.3,
            whis=10000,
            order_names=cell_type_sort2,
            is_sort=False,
            close=False
        )

        for spine in ax.spines.values():
            spine.set_visible(True)
            spine.set_color('#333333')

        ax.yaxis.grid(True, linestyle='--', alpha=0.9)
        ax.set_axisbelow(True)
        sciv.ul.plot_end(x_name="Cell type", y_name="TRS", title=trait, output=f"{_output_}/{trait}_trs_box.pdf")

        if _layer_ == "scavenge":
            _adata_df_ = sciv.pp.adata_map_df(scavenge_trs[:, trait], column="value", layer="scavenge_enrichment")
            _adata_df_complete_ = sciv.ul.complete_ratio(
                df=_adata_df_, value="value", extra_columns=['color'], groupby=clusters
            )
            sciv.ul.fig, sciv.ul.ax = plt.subplots(figsize=(5, 1.2))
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
                text_fontsize=8,
                y_limit=(-1, 1),
                rotation=30,
                colors=_adata_df_complete_['color'],
                output=f"{_output_}/{trait}_trs_radar_enrichment.pdf"
            )

for trait in df_trait_sort.index:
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

    for _layer_ in ["gchromvar", "scavenge"]:
        _output_: str = f"{plot_output}/{trait}/{_layer_}"
        file.makedirs(_output_)
        _adata_df_ = sciv.pp.adata_map_df(scavenge_trs[:, trait], column="value", layer=_layer_)
        sciv.ul.fig, sciv.ul.ax = plt.subplots(figsize=(2, 2))
        sciv.pl.pie_label(
            df=_adata_df_,
            map_groupby=trait_cluster_map[trait],
            value="value",
            groupby=clusters,
            fontsize=15,
            colors=[
                cell_type_color_map[
                    trait_cluster_map[trait] if isinstance(trait_cluster_map[trait], str)
                    else trait_cluster_map[trait][0]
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
                    trait_cluster_map[trait] if isinstance(trait_cluster_map[trait], str)
                    else trait_cluster_map[trait][0]
                ]
            ],
            title=trait,
            output=os.path.join(_output_, f"{trait}_score_rank.svg")
        )

        sciv.ul.fig, sciv.ul.ax = plt.subplots(figsize=(4, 3))
        sciv.pl.scatter_element(
            scavenge_trs,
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
