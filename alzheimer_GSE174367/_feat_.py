# -*- coding: UTF-8 -*-

import os.path

import numpy as np
import pandas as pd
from anndata import AnnData
from yzm_file import StaticMethod
import sciv

file = StaticMethod("alzheimer_GSE174367")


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
file_path: str = "/public/home/lcq/rgzn/yuzhengmin/keti/project_code/sciv_reproducibility"
# file_path: str = "E:/software/JetBrains/JetBrains/PyCharm/PyCharmwp/sciv_reproducibility"
trait_anno_file: str = f"{file_path}/alzheimer_GSE174367/data/traits.xlsx"
trait_info = pd.read_excel(trait_anno_file, sheet_name="Loop3")

clusters = "cell_type"
sub_clusters = "cluster"
columns = ("latent_umap1", "latent_umap2")

type_colors = ['#1f77b4', '#ff7f0e', '#2ca02c', '#d62727', '#9467bd', '#8b564a', '#e377c2']

cell_types = ['ASC', 'EX', 'INH', 'MG', 'ODC', 'OPC', 'PER.END']

cell_type_color_map: dict = dict(zip(cell_types, type_colors))

base_path: str = "/public/home/lcq/rgzn/yuzhengmin/keti/topic/result/GSE174367_alzheimer/data"
# base_path: str = "L:\\keti\\topic\\result\\GSE174367_alzheimer\\data"
plot_output = "/public/home/lcq/rgzn/yuzhengmin/keti/topic/plot/GSE174367_alzheimer/feat"
# plot_output = "L:\\keti\\topic\\plot\\GSE174367_alzheimer\\feat"

trs = sciv.fl.read_h5ad(os.path.join(base_path, "trs.h5ad"))
need_columns = ['barcodes', 'cluster', 'cell_type', 'clusters', 'latent_umap1', 'latent_umap2', 'latent_tsne1', 'latent_tsne2']
trs = add_trs_anno(trs)
trs.layers["trs"] = trs.X
sciv.ml.association_score(trs)

trait_cluster_map: dict = dict(zip(trs.var.index, [t.split(",") if len(t.split(",")) > 1 else t for t in trait_info["f_cell_type_map"]]))

trait_label_sort = ["Alzheimer's disease", 'Multiple sclerosis',
                    'Epilepsy', 'Depression', 'Schizophrenia',
                    'Cirrhosis of liver',
                    'Colon cancer']

df_trait = trs.var.copy()
df_trait["f_trait_label"] = pd.Categorical(df_trait["f_trait_label"], categories=trait_label_sort, ordered=True)
df_trait_sort = df_trait.sort_values(by="f_trait_label")

cell_type_sort = ['MG', 'PER.END', 'ASC', 'ODC', 'OPC', 'EX', 'INH']
sub_cell_type_sort = [
    'MG.a', 'MG.b', 'MG.c', 'MG.d', 'MG.e',
    'PER.END.a',
    'ASC.a', 'ASC.b', 'ASC.c', 'ASC.d', 'ASC.e', 'ASC.f',
    'ODC.a', 'ODC.c', 'ODC.d', 'ODC.e', 'ODC.f', 'ODC.g', 'ODC.h', 'ODC.i', 'ODC.j', 'ODC.l',
    'OPC.a',
    'EX.a', 'EX.b', 'EX.c', 'EX.d', 'EX.e',
    'INH.a', 'INH.b', 'INH.d'
]

scavenge_path: str = "/public/home/lcq/rgzn/yuzhengmin/keti/topic/comparison_result/sc_variant/scATAC/GSE174367_alzheimer"
# scavenge_path: str = "L:\\keti\\topic\\comparison_result\\sc_variant\\scATAC\\GSE174367_alzheimer"
scavenge_trs = sciv.fl.read_h5ad(os.path.join(scavenge_path, "GSE174367_alzheimer_trs.h5ad"))
scavenge_trs.obs.rename_axis("barcode", inplace=True)
# Add the obs cell annotation information in SCIV to the cell annotations of the SCAVENGE method
scavenge_trs.obs = pd.merge(scavenge_trs.obs[['sample']], trs.obs, left_index=True, right_index=True, how='left')
scavenge_trs = add_trs_anno(scavenge_trs)

scavenge_trs.layers["scavenge"] = scavenge_trs.X
scavenge_trs.layers["scavenge_z_score"] = sciv.tl.z_score_normalize(scavenge_trs.X, is_sklearn=True)
scavenge_trs.layers["gchromvar_z_score"] = sciv.tl.z_score_normalize(scavenge_trs.layers["gchromvar"], is_sklearn=True)

traits = []

for _tl_ in trs.var["f_trait_label"].unique():
    top_count: int = 10 if _tl_ == "Alzheimer's disease" else 3
    _tl_data_ = trs.var[trs.var["f_trait_label"] == _tl_]
    if _tl_data_.size <= top_count or _tl_.startswith("Basal"):
        traits.extend(_tl_data_.index.tolist())
    else:
        traits.extend(_tl_data_.index[np.argsort(_tl_data_["association_score"])][-top_count:].tolist())
    del _tl_data_, _tl_

_output_: str = f"{plot_output}/cluster"
file.makedirs(_output_)
sciv.pl.scatter_atac(
    trs,
    clusters=clusters,
    columns=columns,
    is_text=True,
    size=0.5,
    text_fontsize=3,
    type_colors=type_colors,
    output=f"{_output_}/atac_umap_text_{clusters}.pdf"
)

sciv.pl.scatter_atac(
    trs,
    clusters=sub_clusters,
    columns=columns,
    size=0.5,
    text_fontsize=3,
    output=f"{_output_}/atac_umap_text_{sub_clusters}.pdf"
)

layer = "trs"
_output_: str = f"{plot_output}/heatmap/{layer}"
file.makedirs(_output_)
_trs_cluster_ = sciv.pp.adata_group(trs, clusters, layer=layer, axis=1, method="mean")
_trs_cluster_ = _trs_cluster_[cell_type_sort, :][:, df_trait_sort.index].copy()
sciv.pl.heatmap_annotation(
    adata=_trs_cluster_.T,
    width=2.5,
    height=3,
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
    row_split=_trs_cluster_.var["f_trait_label"],
    row_split_order=_trs_cluster_.var["f_trait_label"].unique().tolist(),
    row_split_gap=0.6,
    # row_names="names",
    # cluster_method="median",
    # cluster_metric="euclidean",
    row_cluster=True,
    # col_cluster=True,
    # cmap="viridis",
    cmap="Oranges",
    # x_label_rotation=0,
    # y_label_rotation=0,
    # row_show_names=True,
    col_show_names=True,
    label_size=7,
    fontsize=7,
    output=f"{_output_}/heatmap_{clusters}_{layer}_mean.pdf"
)

_trs_cluster_ = sciv.pp.adata_group(trs, sub_clusters, extra_column=clusters, layer=layer, axis=1, method="mean")
_trs_cluster_ = _trs_cluster_[sub_cell_type_sort, :][:, df_trait_sort.index].copy()
sciv.pl.heatmap_annotation(
    adata=_trs_cluster_.T,
    width=6.5,
    height=3,
    title="TRS",
    label="Mean TRS",
    is_sort=False,
    row_legend=True,
    col_legend=True,
    x_name="Cell type",
    y_name="Trait",
    row_name="f_trait_label",
    col_name=clusters,
    anno_specific_labels=traits,
    category_height=1.5,
    row_split=_trs_cluster_.var["f_trait_label"],
    row_split_order=_trs_cluster_.var["f_trait_label"].unique().tolist(),
    row_split_gap=0.6,
    # row_names="names",
    # cluster_method="median",
    # cluster_metric="euclidean",
    row_cluster=True,
    # col_cluster=True,
    # cmap="viridis",
    cmap="Oranges",
    # x_label_rotation=0,
    # y_label_rotation=0,
    # row_show_names=True,
    col_show_names=True,
    label_size=7,
    fontsize=7,
    output=f"{_output_}/heatmap_{sub_clusters}_{layer}_mean.pdf"
)

for layer in ["gchromvar", "scavenge", "gchromvar_z_score", "scavenge_z_score"]:
    _output_: str = f"{plot_output}/heatmap/{layer}"
    file.makedirs(_output_)
    _trs_cluster_ = sciv.pp.adata_group(scavenge_trs, clusters, layer=layer, axis=1, method="mean")
    _trs_cluster_ = _trs_cluster_[cell_type_sort, :][:, df_trait_sort.index].copy()
    sciv.pl.heatmap_annotation(
        adata=_trs_cluster_.T,
        width=2,
        height=3,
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
        row_split=_trs_cluster_.var["f_trait_label"],
        row_split_order=_trs_cluster_.var["f_trait_label"].unique().tolist(),
        row_split_gap=0.6,
        # row_names="names",
        # cluster_method="median",
        # cluster_metric="euclidean",
        row_cluster=True,
        # col_cluster=True,
        # cmap="viridis",
        cmap="Oranges",
        # x_label_rotation=0,
        # y_label_rotation=0,
        row_show_names=True,
        col_show_names=True,
        label_size=7,
        fontsize=7,
        output=f"{_output_}/heatmap_{clusters}_{layer}_mean.pdf"
    )
    _trs_cluster_ = sciv.pp.adata_group(scavenge_trs, sub_clusters, extra_column=clusters, layer=layer, axis=1, method="mean")
    _trs_cluster_ = _trs_cluster_[sub_cell_type_sort, :][:, df_trait_sort.index].copy()
    sciv.pl.heatmap_annotation(
        adata=_trs_cluster_.T,
        width=6.5,
        height=3,
        title="TRS",
        label="Mean TRS",
        is_sort=False,
        row_legend=True,
        col_legend=True,
        x_name="Cell type",
        y_name="Trait",
        row_name="f_trait_label",
        col_name=clusters,
        anno_specific_labels=traits,
        category_height=1.5,
        row_split=_trs_cluster_.var["f_trait_label"],
        row_split_order=_trs_cluster_.var["f_trait_label"].unique().tolist(),
        row_split_gap=0.6,
        # row_names="names",
        # cluster_method="median",
        # cluster_metric="euclidean",
        row_cluster=True,
        # col_cluster=True,
        # cmap="viridis",
        cmap="Oranges",
        # x_label_rotation=0,
        # y_label_rotation=0,
        # row_show_names=True,
        col_show_names=True,
        label_size=7,
        fontsize=7,
        output=f"{_output_}/heatmap_{sub_clusters}_{layer}_mean.pdf"
    )

_output_: str = f"{plot_output}/kde"
file.makedirs(_output_)
sciv.pl.kde(trs, layer="trs_source", axis=0, title="TRS (source)", output=f"{_output_}/kde_trs_source.pdf", is_legend=False)
sciv.pl.kde(trs, layer="trs", axis=0, title="TRS (scale)", output=f"{_output_}/kde_trs.pdf", is_legend=False)
sciv.pl.kde(trs, layer="trs_source", axis=0, title="TRS (source)", output=f"{_output_}/kde_trs_source_legend.pdf")
sciv.pl.kde(trs, layer="trs", axis=0, title="TRS (scale)", output=f"{_output_}/kde_trs_legend.pdf")
del _output_

for trait in np.array(traits)[[str(t).startswith("AD") for t in traits]]:
    _layer_ = "trs"
    _output_: str = os.path.join(plot_output, trait, "sciv")
    file.makedirs(_output_)
    _adata_df_ = sciv.pp.adata_map_df(trs, column="value", layer=_layer_)
    sciv.pl.box_trait(
        _adata_df_,
        trait_name=trait,
        x_name="Cell type",
        y_name="TRS",
        value="value",
        title="TRS",
        clusters=clusters,
        rotation=65,
        width=7,
        height=3,
        bottom=0,
        line_width=0.3,
        whis=10000,
        order_names=cell_type_sort,
        is_sort=False,
        output=_output_
    )

    sciv.pl.rate_circular_bar_plot(
        adata=trs,
        layer="tre",
        title="Enrichment",
        trait_name=trait,
        dir_name="enrichment",
        color='color',
        clusters=clusters,
        width=4,
        height=4,
        rotation=0,
        is_angle=False,
        y_limit=(-1, 1),
        plot_output=_output_
    )
    sciv.pl.rate_bar_plot(
        adata=trs,
        layer="tre",
        title="Enrichment",
        trait_name=trait,
        dir_name="enrichment",
        color=(cell_type_color_map[trait_cluster_map[trait][0] if isinstance(trait_cluster_map[trait], list) else trait_cluster_map[trait]], "#d7d7d7"),
        clusters=clusters,
        width=4,
        height=1.2,
        text_left_move=0.25,
        column="value",
        clusters_sort=cell_type_sort,
        plot_output=_output_
    )

    for _layer_ in ["gchromvar", "scavenge"]:
        _output_: str = f"{plot_output}/{trait}/{_layer_}"
        file.makedirs(_output_)
        _adata_df_ = sciv.pp.adata_map_df(scavenge_trs, column="value", layer=_layer_)
        sciv.pl.box_trait(
            _adata_df_,
            trait_name=trait,
            x_name="Cell type",
            y_name="TRS",
            value="value",
            title="TRS",
            clusters=clusters,
            rotation=65,
            width=7,
            height=3,
            bottom=0,
            line_width=0.3,
            whis=10000,
            order_names=cell_type_sort,
            is_sort=False,
            output=_output_
        )

        if _layer_ == "scavenge":
            sciv.pl.rate_circular_bar_plot(
                adata=scavenge_trs,
                layer="scavenge_enrichment",
                title="Enrichment",
                trait_name=trait,
                dir_name="enrichment",
                color='color',
                clusters=clusters,
                width=4,
                height=4,
                rotation=0,
                is_angle=False,
                y_limit=(-1, 1),
                plot_output=_output_
            )
            sciv.pl.rate_bar_plot(
                adata=scavenge_trs,
                layer="scavenge_enrichment",
                title="Enrichment",
                trait_name=trait,
                dir_name="enrichment",
                color=(cell_type_color_map[trait_cluster_map[trait][0] if isinstance(trait_cluster_map[trait], list) else trait_cluster_map[trait]], "#d7d7d7"),
                clusters=clusters,
                width=4,
                height=1.2,
                text_left_move=0.15,
                column="value",
                clusters_sort=cell_type_sort,
                plot_output=_output_
            )

for trait in np.array(traits)[[str(t).startswith("AD") for t in traits]]:
    _layer_ = "trs"
    _output_: str = f"{plot_output}/{trait}/sciv"
    file.makedirs(_output_)
    _adata_df_ = sciv.pp.adata_map_df(trs, column="value", layer=_layer_)
    sciv.pl.pie_trait(
        _adata_df_,
        trait_cluster_map=trait_cluster_map,
        trait_name=trait,
        clusters=clusters,
        colors=[cell_type_color_map[trait_cluster_map[trait] if isinstance(trait_cluster_map[trait], str) else trait_cluster_map[trait][0]], "#DDDDDD"],
        fontsize=15,
        output=_output_
    )
    sciv.pl.barcode_trait(
        _adata_df_,
        trait_name=trait,
        title="TRS",
        sort_column="value",
        clusters=clusters,
        is_ticks=False,
        ground_true=trait_cluster_map[trait],
        colors=["#DDDDDD", cell_type_color_map[trait_cluster_map[trait] if isinstance(trait_cluster_map[trait], str) else trait_cluster_map[trait][0]]],
        output=_output_
    )
    sciv.pl.scatter_trait(
        trs,
        columns=columns,
        right=0.8,
        size=0.3,
        layers=[_layer_],
        title="TRS",
        start_color_index=0,
        color_step_size=0,
        trait_name=trait,
        output=_output_
    )

    for _layer_ in ["gchromvar", "scavenge"]:
        _output_: str = f"{plot_output}/{trait}/{_layer_}"
        file.makedirs(_output_)
        _adata_df_ = sciv.pp.adata_map_df(scavenge_trs, column="value", layer=_layer_)
        sciv.pl.pie_trait(
            _adata_df_,
            trait_cluster_map=trait_cluster_map,
            trait_name=trait,
            clusters=clusters,
            colors=[cell_type_color_map[trait_cluster_map[trait] if isinstance(trait_cluster_map[trait], str) else trait_cluster_map[trait][0]], "#DDDDDD"],
            fontsize=15,
            output=_output_
        )
        sciv.pl.barcode_trait(
            _adata_df_,
            trait_name=trait,
            title="TRS",
            sort_column="value",
            clusters=clusters,
            is_ticks=False,
            ground_true=trait_cluster_map[trait],
            colors=["#DDDDDD", cell_type_color_map[trait_cluster_map[trait] if isinstance(trait_cluster_map[trait], str) else trait_cluster_map[trait][0]]],
            output=_output_
        )
        sciv.pl.scatter_trait(
            scavenge_trs,
            columns=columns,
            right=0.8,
            size=0.3,
            layers=[_layer_],
            title="TRS",
            start_color_index=0,
            color_step_size=0,
            trait_name=trait,
            output=_output_
        )
