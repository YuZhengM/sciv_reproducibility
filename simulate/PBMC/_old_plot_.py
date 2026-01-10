# -*- coding: UTF-8 -*-

import os.path
from typing import Union

import numpy as np
import pandas as pd
from anndata import AnnData
from yzm_file import StaticMethod
import sciv

# noinspection DuplicatedCode
file = StaticMethod("simulate_plot")


def add_trs_anno(adata: AnnData) -> AnnData:
    adata = adata[:, trait_info["f_trait_code"]]
    adata.obs = adata.obs[need_columns]
    adata.obs['color'] = adata.obs[clusters].map(cell_type_color_map)
    adata.obs['cell_type2'] = adata.obs[clusters].map(cell_type_cell_type2_map)
    adata.var.rename_axis("index", inplace=True)
    adata.var = pd.merge(adata.var, trait_info, left_on="id", right_on="f_trait_code", how="inner")
    adata.var["id"] = adata.var["f_trait_abbr"].astype(str) + ", " + adata.var["f_author"].astype(str)
    adata.var.index = adata.var["id"]
    return adata


# read trait information
# file_path: str = "/public/home/lcq/rgzn/yuzhengmin/keti/project_code/sciv_reproducibility"
# file_path: str = "/mnt/e/software/JetBrains/JetBrains/PyCharm/PyCharmwp/sciv_reproducibility"
file_path: str = "E:/software/JetBrains/JetBrains/PyCharm/PyCharmwp/sciv_reproducibility"
# noinspection DuplicatedCode
trait_anno_file: str = f"{file_path}/simulate/PBMC/data/traits.xlsx"
trait_info = pd.read_excel(trait_anno_file, sheet_name="Loop5")

clusters = "cell_type"
columns = ("latent_umap1", "latent_umap2")

# Draw the color according to method `sciv.pl.scatter_atac` and obtain the color
# noinspection DuplicatedCode
lymph_color = "#EF7C21"
cd4_color = "#1f77b4"
cd8_color = "#ff7f0e"
ery_color = "#2ca02c"
mono_color = "#d62728"

cell_type_color_map: dict = {
    "CD4": cd4_color,
    "CD8": cd8_color,
    "Ery": ery_color,
    "Mono": mono_color,
    "Lymph": lymph_color
}

cell_type_cell_type2_map: dict = {
    "CD4": "Lymph",
    "CD8": "Lymph",
    "Ery": "Ery",
    "Mono": "Mono"
}

# base_path: str = "/public/home/lcq/rgzn/yuzhengmin/keti/topic/result/GSE139369_ELM_sim/data"
# base_path: str = "/mnt/l/keti/topic/result/GSE139369_ELM_sim/data"
base_path: str = "L:/keti/topic/result/GSE139369_ELM_sim/data"
# plot_output = "/public/home/lcq/rgzn/yuzhengmin/keti/topic/plot/GSE139369_ELM_sim/feat"
# plot_output = "/mnt/l/keti/topic/plot/GSE139369_ELM_sim/feat"
plot_output = "L:/keti/topic/plot/GSE139369_ELM_sim/feat"
file.makedirs(plot_output)

resolution = 0.4

# noinspection DuplicatedCode
trs = sciv.fl.read_h5ad(os.path.join(base_path, f"trs_{resolution}.h5ad"))
need_columns = ['barcodes', 'barcode', 'cell_type', 'clusters', 'latent_umap1', 'latent_umap2', 'latent_tsne1', 'latent_tsne2']
trs = add_trs_anno(trs)
trs.layers["trs"] = trs.X

# ['CD4', 'CD8', 'Ery', 'Mono']
trait_cluster_map: dict = dict(zip(trs.var.index, [t.split(",") if len(t.split(",")) > 1 else t for t in trait_info["f_cell_type_map"]]))
trait_cluster2_map: dict = dict(zip(trs.var.index, trait_info["f_cell_type2_map"]))

cell_type_sort = ["CD4", "CD8", "Mono", "Ery"]


# noinspection DuplicatedCode
def create_plot_path(name: str, _plot_output_: str, is_more: bool = True) -> str:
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


cc_data = sciv.fl.read_h5ad(os.path.join(base_path, "cc_data.h5ad"))
cc_data.obs = cc_data.obs[need_columns]
cc_data.var = cc_data.var[need_columns]

output = create_plot_path("sciv", plot_output)

"""
模拟数据画图-自己的方法
"""


# noinspection DuplicatedCode
def draw_plot(adata: AnnData, _base_plot_path_, cc_adata: AnnData = None, is_exec_more: bool = True):

    if is_exec_more:
        if cc_adata is not None:
            for i in range(2):
                sciv.pl.communities_graph(
                    adata=cc_adata, title="SM-kNN", clusters=clusters, node_size=5, labels=cc_adata.obs[clusters],
                    start_color_index=0, color_step_size=1, output=f"{_base_plot_path_}/graph/cc_weight_graph_{i}.pdf"
                )
                sciv.pl.communities_graph(
                    adata=cc_adata, title="M-kNN", layer="cell_mutual_knn", node_size=5, clusters=clusters,
                    labels=cc_adata.obs[clusters], start_color_index=0, color_step_size=1,
                    output=f"{_base_plot_path_}/graph/cc_graph_{i}.pdf"
                )

    sciv.pl.scatter_atac(
        adata,
        height=3,
        clusters=clusters,
        columns=("latent_tsne1", "latent_tsne2"),
        start_color_index=0,
        color_step_size=1,
        output=f"{_base_plot_path_}/cluster/atac_tsne_{clusters}.pdf"
    )

    sciv.pl.scatter_atac(
        adata,
        height=3,
        clusters=clusters,
        columns=("latent_tsne1", "latent_tsne2"),
        is_text=True,
        start_color_index=0,
        color_step_size=1,
        output=f"{_base_plot_path_}/cluster/atac_tsne_text_{clusters}.pdf"
    )

    sciv.pl.scatter_atac(
        adata,
        height=3,
        clusters=clusters,
        columns=("latent_umap1", "latent_umap2"),
        start_color_index=0,
        color_step_size=1,
        output=f"{_base_plot_path_}/cluster/atac_umap_{clusters}.pdf"
    )

    sciv.pl.scatter_atac(
        adata,
        height=3,
        clusters=clusters,
        columns=("latent_umap1", "latent_umap2"),
        is_text=True,
        start_color_index=0,
        color_step_size=1,
        output=f"{_base_plot_path_}/cluster/atac_umap_text_{clusters}.pdf"
    )

    if is_exec_more:
        for layer in adata.layers:
            _output_: str = f"{_base_plot_path_}/scatter_trait/{layer}"
            file.makedirs(_output_)
            _size_ = np.ones(adata.shape[0]) * 0.02
            if layer.startswith("tre") or layer.startswith("scavenge_en"):
                for k, v in trait_cluster_map.items():
                    sciv.pl.scatter_trait(
                        adata,
                        columns=columns,
                        number=False,
                        height=3,
                        right=0.8,
                        size=_size_,
                        layers=[layer],
                        title="Enrichment",
                        start_color_index=0,
                        color_step_size=0,
                        trait_name=k,
                        type_colors=("#c7c7c7", cell_type_color_map[v if isinstance(v, list) else v[1]]),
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
                        layers=[layer],
                        title="TRS",
                        start_color_index=0,
                        color_step_size=0,
                        trait_name=k,
                        output=_output_
                    )

    if is_exec_more:
        for layer in adata.layers:
            if layer.startswith("tre") or layer.startswith("scavenge_en"):
                for k, v in trait_cluster_map.items():
                    sciv.pl.rate_bar_plot(
                        adata=adata,
                        title="Enrichment",
                        trait_name=k,
                        dir_name="enrichment",
                        color=(cell_type_color_map[v if isinstance(v, list) else v[1]], "#d7d7d7"),
                        clusters=clusters,
                        layer=layer,
                        width=3,
                        height=3,
                        text_left_move=0.25,
                        column="value",
                        plot_output=f"{_base_plot_path_}/rate_bar"
                    )

    for layer in adata.layers:
        _output_: str = f"{_base_plot_path_}/heatmap/{layer}"
        file.makedirs(_output_)
        _adata_cluster_ = sciv.pp.adata_group(adata, clusters, layer=layer, axis=1)
        _layers_: list[Union[str, None]] = list(_adata_cluster_.layers)
        _layers_.append(None)
        for _layer_ in _layers_:
            try:
                sciv.pl.heatmap_annotation(
                    adata=_adata_cluster_.T,
                    layer=_layer_,
                    width=5,
                    height=50,
                    title="TRS",
                    label=f"{'Mean' if _layer_ is None else _layer_.capitalize()} TRS",
                    is_sort=False,
                    row_legend=True,
                    col_legend=True,
                    x_name="Cell type",
                    y_name="Trait/Disease",
                    row_name="f_trait_label",
                    col_name="cell_type",
                    # row_names="names",
                    # row_cluster=True,
                    # col_cluster=True,
                    # cmap="viridis",
                    cmap="Oranges",
                    x_label_rotation=0,
                    y_label_rotation=0,
                    row_show_names=True,
                    col_show_names=True,
                    output=f"{_output_}/heatmap_{layer}_{'mean' if _layer_ is None else _layer_}.pdf"
                )
            except Exception as e:
                sciv.pl.heatmap_annotation(
                    adata=_adata_cluster_.T,
                    layer=_layer_,
                    width=5,
                    height=50,
                    title="TRS",
                    label=f"{'Mean' if _layer_ is None else _layer_.capitalize()} TRS",
                    is_sort=False,
                    row_legend=True,
                    col_legend=True,
                    x_name="Cell type",
                    y_name="Trait/Disease",
                    row_name="f_trait_label",
                    col_name="cell_type",
                    # row_names="names",
                    row_cluster=True,
                    col_cluster=True,
                    cluster_method="median",
                    cluster_metric="euclidean",
                    # cmap="viridis",
                    cmap="Oranges",
                    x_label_rotation=0,
                    y_label_rotation=0,
                    row_show_names=True,
                    col_show_names=True,
                    output=f"{_output_}/heatmap_{layer}_{'mean' if _layer_ is None else _layer_}.pdf"
                )

    if is_exec_more:
        for layer in adata.layers:
            _output_: str = f"{_base_plot_path_}/box/{layer}"
            file.makedirs(_output_)
            _adata_df_ = sciv.pp.adata_map_df(adata, column="value", layer=layer)
            # box plot
            sciv.pl.box_trait(
                _adata_df_,
                x_name="Cell type",
                y_name="TRS",
                value="value",
                title="TRS",
                clusters=clusters,
                width=3,
                height=3.5,
                bottom=0,
                line_width=0.3,
                output=_output_
            )

    if is_exec_more:
        for layer in adata.layers:
            _output_: str = f"{_base_plot_path_}/barcode/{layer}"
            file.makedirs(_output_)
            _adata_df_ = sciv.pp.adata_map_df(adata, column="value", layer=layer)
            for k, v in trait_cluster2_map.items():
                sciv.pl.barcode_trait(
                    _adata_df_,
                    trait_name=k,
                    title="TRS",
                    sort_column="value",
                    clusters="cell_type",
                    is_ticks=False,
                    ground_true=trait_cluster_map[k],
                    colors=["#DDDDDD", cell_type_color_map[v]],
                    height=5.5,
                    output=_output_
                )

    if is_exec_more:
        for layer in adata.layers:
            _output_: str = f"{_base_plot_path_}/pie/{layer}"
            file.makedirs(_output_)
            _adata_df_ = sciv.pp.adata_map_df(adata, column="value", layer=layer)
            for k, v in trait_cluster2_map.items():
                sciv.pl.pie_trait(
                    _adata_df_,
                    trait_cluster_map=trait_cluster_map,
                    trait_name=k,
                    clusters=clusters,
                    colors=[cell_type_color_map[v], "#DDDDDD"],
                    width=3,
                    height=3,
                    fontsize=20,
                    output=_output_
                )


draw_plot(adata=trs, _base_plot_path_=output, cc_adata=cc_data)

"""
模拟数据画图-比较的方法
"""

# scavenge_path: str = "/public/home/lcq/rgzn/yuzhengmin/keti/topic/comparison_result/sc_variant/scATAC/GSE139369_ELM_sim"
# plot_output = "/public/home/lcq/rgzn/yuzhengmin/keti/topic/plot/GSE139369_ELM_sim"
scavenge_path: str = "L:/keti/topic/comparison_result/sc_variant/scATAC/GSE139369_ELM_sim"
plot_output = "L:/keti/topic/plot/GSE139369_ELM_sim"

output = create_plot_path("scavenge", plot_output, is_more=False)

# noinspection DuplicatedCode
scavenge_trs = sciv.fl.read_h5ad(os.path.join(scavenge_path, "GSE139369_ELM_sim_trs.h5ad"))
# noinspection DuplicatedCode
scavenge_trs = scavenge_trs[:, trait_info["trait_code"]]
scavenge_trs.obs.rename_axis("index", inplace=True)
scavenge_trs.obs = pd.merge(scavenge_trs.obs, trs.obs[['clusters', 'latent_umap1', 'latent_umap2', 'latent_tsne1', 'latent_tsne2']], how="left", left_index=True, right_index=True)
scavenge_trs.obs.index = scavenge_trs.obs["barcodes"].astype(str)
scavenge_trs = add_trs_anno(scavenge_trs)

scavenge_trs.layers["scavenge"] = scavenge_trs.X
draw_plot(scavenge_trs, output)

"""
到这里比较方法的画图代码和 trs 是一样的
"""

"""
noise
"""

noise_rates = np.array(range(1, 20)) / 20

for noise in noise_rates:

    # base_path: str = f"/public/home/lcq/rgzn/yuzhengmin/keti/topic/result/GSE139369_ELM_sim/data_{noise}"
    # plot_output = f"/public/home/lcq/rgzn/yuzhengmin/keti/topic/plot/GSE139369_ELM_sim_{noise}"
    base_path: str = f"L:/keti/topic/result/GSE139369_ELM_sim/data_{noise}"
    plot_output = f"L:/keti/topic/plot/GSE139369_ELM_sim_{noise}"

    trs = sciv.fl.read_h5ad(os.path.join(base_path, "trs.h5ad"))
    trs = add_trs_anno(trs)
    trs.layers["trs"] = trs.X

    cc_data = sciv.fl.read_h5ad(os.path.join(base_path, "cc_data.h5ad"))
    cc_data.obs = cc_data.obs[need_columns]
    cc_data.var = cc_data.var[need_columns]

    output = create_plot_path("sciv", plot_output)

    draw_plot(trs, output, cc_data, False)

    scavenge_path: str = f"/public/home/lcq/rgzn/yuzhengmin/keti/topic/comparison_result/sc_variant/scATAC/GSE139369_ELM_sim_{noise}"
    plot_output = f"/public/home/lcq/rgzn/yuzhengmin/keti/topic/plot/GSE139369_ELM_sim_{noise}"

    output = create_plot_path("scavenge", plot_output, is_more=False)

    scavenge_trs = sciv.fl.read_h5ad(os.path.join(scavenge_path, f"GSE139369_ELM_sim_trs_{noise}.h5ad"))
    # noinspection DuplicatedCode
    scavenge_trs = scavenge_trs[:, trait_info["trait_code"]]
    scavenge_trs.obs.rename_axis("index", inplace=True)
    scavenge_trs.obs = pd.merge(scavenge_trs.obs, trs.obs[['clusters', 'latent_umap1', 'latent_umap2', 'latent_tsne1', 'latent_tsne2']], how="left", left_index=True, right_index=True)
    scavenge_trs.obs.index = scavenge_trs.obs["barcodes"].astype(str)
    scavenge_trs = add_trs_anno(scavenge_trs)

    scavenge_trs.layers["scavenge"] = scavenge_trs.X
    draw_plot(scavenge_trs, output, is_exec_more=False)
