# -*- coding: UTF-8 -*-

import os.path
from typing import Union

import numpy as np
import pandas as pd
from anndata import AnnData
from yzm_file import StaticMethod
import sciv

file = StaticMethod("TME")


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


# noinspection DuplicatedCode
def create_plot_path(name: str, _plot_output_: str, is_more: bool = False) -> str:
    name_output = os.path.join(_plot_output_, name)
    if is_more:
        file.makedirs(f"{name_output}/graph")
    file.makedirs(f"{name_output}/cluster")
    file.makedirs(f"{name_output}/scatter_trait")
    file.makedirs(f"{name_output}/rate_bar")
    file.makedirs(f"{name_output}/box")
    file.makedirs(f"{name_output}/pie")
    file.makedirs(f"{name_output}/barcode")
    return name_output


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
# plot_output = "/public/home/lcq/rgzn/yuzhengmin/keti/topic/plot/GSE129785_TME"
base_path: str = "L:/keti/topic/result/GSE129785_TME/data"
plot_output = "L:/keti/topic/plot/GSE129785_TME"

trs = sciv.fl.read_h5ad(os.path.join(base_path, "trs.h5ad"))
need_columns = ['barcodes', 'cell_type', 'clusters', 'UMAP1', 'UMAP2', 'latent_umap1', 'latent_umap2', 'latent_tsne1', 'latent_tsne2']
trs = add_trs_anno(trs)
trs.layers["trs"] = trs.X

trait_cluster_map: dict = dict(zip(trs.var.index, [t.split(",") if len(t.split(",")) > 1 else t for t in trait_info["cell_type_map"]]))

output = create_plot_path("sciv", plot_output)

"""
自己的方法
"""


# noinspection DuplicatedCode
def draw_plot(adata: AnnData, _base_plot_path_):

    sciv.pl.scatter_atac(
        adata,
        height=3,
        clusters=clusters,
        columns=columns,
        size=0.3,
        type_colors=type_colors,
        output=f"{_base_plot_path_}/cluster/atac_umap_{clusters}.pdf"
    )

    sciv.pl.scatter_atac(
        adata,
        height=3,
        clusters=clusters,
        columns=columns,
        is_text=True,
        size=0.3,
        type_colors=type_colors,
        output=f"{_base_plot_path_}/cluster/atac_umap_text_{clusters}.pdf"
    )

    for _layer_ in adata.layers:
        _output_: str = f"{output}/heatmap/{_layer_}"
        file.makedirs(_output_)
        _adata_cluster_ = sciv.pp.adata_group(adata, clusters, layer=_layer_, axis=1)
        _adata_cluster_ = _adata_cluster_[cell_types, :].copy()
        _adata_cluster_ = _adata_cluster_[:, _adata_cluster_.var.sort_values(["trait_label", "trait_abbr"]).index].copy()
        _layers_: list[Union[str, None]] = list(_adata_cluster_.layers)
        _layers_.append(None)
        for __layer__ in _layers_:
            sciv.pl.heatmap_annotation(
                adata=_adata_cluster_.T,
                layer=__layer__,
                width=15,
                height=50,
                title="TRS",
                label=f"{'Mean' if __layer__ is None else __layer__.capitalize()} TRS",
                is_sort=False,
                row_legend=True,
                col_legend=True,
                x_name="Cell type",
                y_name="Trait/Disease",
                row_name="trait_label",
                # row_cluster=True,
                # col_cluster=True,
                # cluster_method="median",
                # cluster_metric="euclidean",
                # cmap="viridis",
                cmap="Oranges",
                x_label_rotation=225,
                y_label_rotation=0,
                row_show_names=True,
                col_show_names=True,
                output=f"{_output_}/heatmap_{_layer_}_{'mean' if __layer__ is None else __layer__}.pdf"
            )

    for _layer_ in adata.layers:
        _output_: str = f"{_base_plot_path_}/scatter_trait/{_layer_}"
        _size_ = np.ones(adata.shape[0]) * 0.01
        file.makedirs(_output_)
        if _layer_.startswith("tre") or _layer_.startswith("scavenge_en"):
            for k, v in trait_cluster_map.items():
                sciv.pl.scatter_trait(
                    adata,
                    columns=columns,
                    number=False,
                    height=3,
                    right=0.8,
                    size=_size_,
                    layers=[_layer_],
                    title="Enrichment",
                    start_color_index=0,
                    color_step_size=0,
                    trait_name=k,
                    type_colors=("#c7c7c7", cell_type_color_map[v[0] if isinstance(v, list) else v]),
                    legend={1: "Enrichment", 0: "Conservative"},
                    output=_output_
                )
        else:
            for k, v in trait_cluster_map.items():
                sciv.pl.scatter_trait(
                    adata,
                    columns=columns,
                    height=3,
                    right=0.8,
                    size=_size_,
                    layers=[_layer_],
                    title="TRS",
                    start_color_index=0,
                    color_step_size=0,
                    trait_name=k,
                    output=_output_
                )

    for _layer_ in adata.layers:
        if _layer_.startswith("tre") or _layer_.startswith("scavenge_en"):
            for k, v in trait_cluster_map.items():
                sciv.pl.rate_bar_plot(
                    adata=adata,
                    title="Enrichment",
                    trait_name=k,
                    dir_name="enrichment",
                    color=(cell_type_color_map[v[0] if isinstance(v, list) else v], "#d7d7d7"),
                    clusters=clusters,
                    layer=_layer_,
                    width=15,
                    height=3,
                    text_left_move=0.25,
                    column="value",
                    plot_output=f"{_base_plot_path_}/rate_bar"
                )

    for _layer_ in adata.layers:
        _output_: str = f"{_base_plot_path_}/box/{_layer_}"
        file.makedirs(_output_)
        _adata_df_ = sciv.pp.adata_map_df(adata, column="value", layer=_layer_)
        # box plot
        sciv.pl.box_trait(
            _adata_df_,
            x_name="Cell type",
            y_name="TRS",
            value="value",
            title="TRS",
            clusters=clusters,
            rotation=90,
            width=15,
            height=3.5,
            bottom=0,
            line_width=0.3,
            output=_output_
        )

    for _layer_ in adata.layers:
        _output_: str = f"{_base_plot_path_}/barcode/{_layer_}"
        file.makedirs(_output_)
        _adata_df_ = sciv.pp.adata_map_df(adata, column="value", layer=_layer_)
        for k, v in trait_cluster_map.items():
            sciv.pl.barcode_trait(
                _adata_df_,
                trait_name=k,
                title="TRS",
                sort_column="value",
                clusters=clusters,
                is_ticks=False,
                ground_true=v,
                colors=["#DDDDDD", cell_type_color_map[v[0] if isinstance(v, list) else v]],
                height=5.5,
                output=_output_
            )

    for _layer_ in adata.layers:
        _output_: str = f"{_base_plot_path_}/pie/{_layer_}"
        file.makedirs(_output_)
        _adata_df_ = sciv.pp.adata_map_df(adata, column="value", layer=_layer_)
        for k, v in trait_cluster_map.items():
            sciv.pl.pie_trait(
                _adata_df_,
                trait_cluster_map=trait_cluster_map,
                trait_name=k,
                clusters=clusters,
                colors=[cell_type_color_map[v[0] if isinstance(v, list) else v], "#DDDDDD"],
                width=3,
                height=3,
                fontsize=20,
                output=_output_
            )


draw_plot(adata=trs, _base_plot_path_=output)

"""
比较的方法
"""

# scavenge_path: str = "/public/home/lcq/rgzn/yuzhengmin/keti/topic/comparison_result/sc_variant/scATAC/GSE129785_TME"
# plot_output = "/public/home/lcq/rgzn/yuzhengmin/keti/topic/plot/GSE129785_TME"
scavenge_path: str = "L:/keti/topic/comparison_result/sc_variant/scATAC/GSE129785_TME"
plot_output = "L:/keti/topic/plot/GSE129785_TME"

output = create_plot_path("scavenge", plot_output, is_more=False)

scavenge_trs = sciv.fl.read_h5ad(os.path.join(scavenge_path, "GSE129785_TME_trs.h5ad"))
# noinspection DuplicatedCode
scavenge_trs = scavenge_trs[:, trait_info["trait_code"]]
scavenge_trs.obs.rename_axis("index", inplace=True)
scavenge_trs.obs.index = scavenge_trs.obs["barcodes"].str.split("-", expand=True)[0].values
scavenge_trs.obs = pd.merge(scavenge_trs.obs, trs.obs[['latent_umap1', 'latent_umap2', 'latent_tsne1', 'latent_tsne2']], how="left", left_index=True, right_index=True)
scavenge_trs = add_trs_anno(scavenge_trs)

scavenge_trs.layers["scavenge"] = scavenge_trs.X

"""
到这里比较方法的画图代码和 trs 是一样的
"""
draw_plot(scavenge_trs, output)
