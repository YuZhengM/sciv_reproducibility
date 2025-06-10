# -*- coding: UTF-8 -*-

import os.path
from typing import Union

import numpy as np
import pandas as pd
from anndata import AnnData
from yzm_file import StaticMethod
import sciv

file = StaticMethod("alzheimer_plot")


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
def create_plot_path(name: str, _plot_output_: str, is_more: bool = True) -> str:
    name_output = os.path.join(_plot_output_, name)
    if is_more:
        file.makedirs(f"{name_output}/graph")
    file.makedirs(f"{name_output}/cluster")
    file.makedirs(f"{name_output}/scatter_trait")
    file.makedirs(f"{name_output}/rate_bar")
    file.makedirs(f"{name_output}/rate_bar2")
    file.makedirs(f"{name_output}/box")
    file.makedirs(f"{name_output}/box2")
    file.makedirs(f"{name_output}/pie")
    file.makedirs(f"{name_output}/pie2")
    file.makedirs(f"{name_output}/barcode")
    file.makedirs(f"{name_output}/barcode2")
    return name_output


# read trait information
file_path: str = "/public/home/lcq/rgzn/yuzhengmin/keti/project_code/sciv_reproducibility"
# file_path: str = "E:/software/JetBrains/JetBrains/PyCharm/PyCharmwp/sciv_reproducibility"
trait_anno_file: str = f"{file_path}/alzheimer/data/traits.xlsx"
trait_info = pd.read_excel(trait_anno_file)

clusters = "cell_type"
clusters2 = "cluster"
columns = ("latent_umap1", "latent_umap2")

# 'ASC', 'EX', 'INH', 'MG', 'ODC', 'OPC', 'PER.END'
cell_type_sort = ['MG', 'PER.END', 'ASC', 'ODC', 'OPC', 'EX', 'INH']
cell_type2_sort = [
    'MG.a', 'MG.b', 'MG.c', 'MG.d', 'MG.e',
    'PER.END.a',
    'ASC.a', 'ASC.b', 'ASC.c', 'ASC.d', 'ASC.e', 'ASC.f',
    'ODC.a', 'ODC.c', 'ODC.d', 'ODC.e', 'ODC.f', 'ODC.g', 'ODC.h', 'ODC.i', 'ODC.j', 'ODC.l',
    'OPC.a',
    'EX.a', 'EX.b', 'EX.c', 'EX.d', 'EX.e',
    'INH.a', 'INH.b', 'INH.d'
]

# noinspection DuplicatedCode
ASC_color = "#1f77b4"
EX_color = "#ff7f0e"
INH_color = "#2ca02c"
MG_color = "#d62727"
ODC_color = "#9467bd"
OPC_color = "#8b564a"
per_end_color = "#e377c2"

cell_type_color_map: dict = {
    "ASC": ASC_color,
    "EX": EX_color,
    "INH": INH_color,
    "MG": MG_color,
    "ODC": ODC_color,
    "OPC": OPC_color,
    "PER.END": per_end_color
}

base_path: str = "/public/home/lcq/rgzn/yuzhengmin/keti/topic/result/GSE174367_alzheimer/data"
plot_output = "/public/home/lcq/rgzn/yuzhengmin/keti/topic/plot/GSE174367_alzheimer"
# base_path: str = "L:/keti/topic/result/GSE174367_alzheimer/data"
# plot_output = "L:/keti/topic/plot/GSE174367_alzheimer"

trs = sciv.fl.read_h5ad(os.path.join(base_path, "trs.h5ad"))
need_columns = ['barcodes', 'barcode', 'cell_type', 'cluster', 'clusters', 'latent_umap1', 'latent_umap2', 'latent_tsne1', 'latent_tsne2']
trs = add_trs_anno(trs)
trs.layers["trs"] = trs.X

trait_cluster_map: dict = {trait: "MG" for trait in trs.var.index}
trait_cluster2_map: dict = {trait: ['MG.a', 'MG.b'] for trait in trs.var.index}

output = create_plot_path("sciv", plot_output)

"""
自己的方法
"""


# noinspection DuplicatedCode
def draw_plot(adata: AnnData, _base_plot_path_: str):

    sciv.pl.scatter_atac(
        adata,
        height=3,
        clusters=clusters,
        columns=("latent_tsne1", "latent_tsne2"),
        size=0.3,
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
        size=0.3,
        start_color_index=0,
        color_step_size=1,
        output=f"{_base_plot_path_}/cluster/atac_tsne_text_{clusters}.pdf"
    )

    sciv.pl.scatter_atac(
        adata,
        height=3,
        clusters=clusters,
        columns=("latent_umap1", "latent_umap2"),
        size=0.3,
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
        size=0.3,
        start_color_index=0,
        color_step_size=1,
        output=f"{_base_plot_path_}/cluster/atac_umap_text_{clusters}.pdf"
    )

    sciv.pl.scatter_atac(
        adata,
        height=3,
        clusters=clusters2,
        columns=("latent_tsne1", "latent_tsne2"),
        size=0.3,
        start_color_index=1,
        color_step_size=1,
        output=f"{_base_plot_path_}/cluster/atac_tsne_subtype.pdf"
    )

    sciv.pl.scatter_atac(
        adata,
        height=3,
        clusters=clusters2,
        columns=("latent_tsne1", "latent_tsne2"),
        is_text=True,
        size=0.3,
        start_color_index=1,
        color_step_size=1,
        output=f"{_base_plot_path_}/cluster/atac_tsne_text_subtype.pdf"
    )

    sciv.pl.scatter_atac(
        adata,
        height=3,
        clusters=clusters2,
        columns=("latent_umap1", "latent_umap2"),
        size=0.1,
        start_color_index=1,
        color_step_size=1,
        output=f"{_base_plot_path_}/cluster/atac_umap_subtype.pdf"
    )

    sciv.pl.scatter_atac(
        adata,
        height=3,
        clusters=clusters2,
        columns=("latent_umap1", "latent_umap2"),
        is_text=True,
        size=0.3,
        start_color_index=1,
        color_step_size=1,
        output=f"{_base_plot_path_}/cluster/atac_umap_text_subtype.pdf"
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
                    type_colors=("#c7c7c7", cell_type_color_map[v]),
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
                    color=(cell_type_color_map[v], "#d7d7d7"),
                    clusters=clusters,
                    layer=_layer_,
                    width=3,
                    height=3,
                    text_left_move=0.25,
                    column="value",
                    plot_output=f"{_base_plot_path_}/rate_bar"
                )

    for _layer_ in adata.layers:
        if _layer_.startswith("tre") or _layer_.startswith("scavenge_en"):
            for k, v in trait_cluster_map.items():
                sciv.pl.rate_bar_plot(
                    adata=adata,
                    title="Enrichment",
                    trait_name=k,
                    dir_name="enrichment",
                    color=(cell_type_color_map[v], "#d7d7d7"),
                    clusters=clusters2,
                    layer=_layer_,
                    width=12,
                    height=3,
                    rotation=90,
                    text_left_move=0.25,
                    column="value",
                    plot_output=f"{_base_plot_path_}/rate_bar2"
                )

    for _layer_ in adata.layers:
        _output_: str = f"{output}/heatmap/{_layer_}"
        file.makedirs(_output_)
        _adata_cluster_ = sciv.pp.adata_group(adata, clusters, layer=_layer_, axis=1)
        _adata_cluster_ = _adata_cluster_[cell_type_sort, :].copy()
        _adata_cluster_ = _adata_cluster_[:, _adata_cluster_.var.sort_values(["trait_label", "trait_abbr"]).index].copy()
        _layers_: list[Union[str, None]] = list(_adata_cluster_.layers)
        _layers_.append(None)
        for __layer__ in _layers_:
            sciv.pl.heatmap_annotation(
                adata=_adata_cluster_.T,
                layer=__layer__,
                width=3.5,
                height=4.5,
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
                cluster_method="median",
                cluster_metric="euclidean",
                # cmap="viridis",
                cmap="Oranges",
                x_label_rotation=225,
                y_label_rotation=0,
                row_show_names=True,
                col_show_names=True,
                output=f"{_output_}/heatmap_{_layer_}_{'mean' if __layer__ is None else __layer__}.pdf"
            )

    for _layer_ in adata.layers:
        _output_: str = f"{_base_plot_path_}/heatmap/{_layer_}"
        file.makedirs(_output_)
        _adata_cluster_ = sciv.pp.adata_group(adata, clusters2, extra_column=clusters, layer=_layer_, axis=1)
        _adata_cluster_ = _adata_cluster_[cell_type2_sort, :].copy()
        _adata_cluster_ = _adata_cluster_[:, _adata_cluster_.var.sort_values(["trait_label", "trait_abbr"]).index].copy()
        _layers_: list[Union[str, None]] = list(_adata_cluster_.layers)
        _layers_.append(None)
        for __layer__ in _layers_:
            sciv.pl.heatmap_annotation(
                adata=_adata_cluster_.T,
                layer=__layer__,
                width=12,
                height=4.5,
                title="TRS",
                label=f"{'Mean' if __layer__ is None else __layer__.capitalize()} TRS",
                is_sort=False,
                row_legend=True,
                col_legend=True,
                x_name="Cell type",
                y_name="Trait/Disease",
                row_name="trait_label",
                col_name=clusters,
                # row_cluster=True,
                # col_cluster=True,
                cluster_method="median",
                cluster_metric="euclidean",
                # cmap="viridis",
                cmap="Oranges",
                x_label_rotation=90,
                y_label_rotation=0,
                row_show_names=True,
                col_show_names=True,
                output=f"{_output_}/heatmap_{_layer_}_{'mean' if __layer__ is None else __layer__}_subtype.pdf"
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
            width=3,
            height=3.5,
            bottom=0,
            line_width=0.5,
            output=_output_
        )

    for _layer_ in adata.layers:
        _output_: str = f"{_base_plot_path_}/box2/{_layer_}"
        file.makedirs(_output_)
        _adata_df_ = sciv.pp.adata_map_df(adata, column="value", layer=_layer_)
        # box plot
        sciv.pl.box_trait(
            _adata_df_,
            x_name="Cell type",
            y_name="TRS",
            value="value",
            title="TRS",
            clusters=clusters2,
            width=10,
            height=3.5,
            rotation=90,
            bottom=0,
            line_width=0.5,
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
                colors=["#DDDDDD", cell_type_color_map[v]],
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
                colors=[cell_type_color_map[v], "#DDDDDD"],
                width=3,
                height=3,
                fontsize=20,
                output=_output_
            )

    for _layer_ in adata.layers:
        _output_: str = f"{_base_plot_path_}/barcode2/{_layer_}"
        file.makedirs(_output_)
        _adata_df_ = sciv.pp.adata_map_df(adata, column="value", layer=_layer_)
        for k, v in trait_cluster2_map.items():
            sciv.pl.barcode_trait(
                _adata_df_,
                trait_name=k,
                title="TRS",
                sort_column="value",
                clusters=clusters2,
                is_ticks=False,
                ground_true=v,
                colors=["#DDDDDD", MG_color],
                height=5.5,
                output=_output_
            )

    for _layer_ in adata.layers:
        _output_: str = f"{_base_plot_path_}/pie2/{_layer_}"
        file.makedirs(_output_)
        _adata_df_ = sciv.pp.adata_map_df(adata, column="value", layer=_layer_)
        for k, v in trait_cluster2_map.items():
            sciv.pl.pie_trait(
                _adata_df_,
                trait_cluster_map=trait_cluster2_map,
                trait_name=k,
                clusters=clusters2,
                colors=[MG_color, "#DDDDDD"],
                width=3,
                height=3,
                fontsize=20,
                output=_output_
            )


draw_plot(adata=trs, _base_plot_path_=output)

"""
比较的方法
"""

# scavenge_path: str = "/public/home/lcq/rgzn/yuzhengmin/keti/topic/comparison_result/sc_variant/scATAC/GSE174367_alzheimer"
# plot_output = "/public/home/lcq/rgzn/yuzhengmin/keti/topic/plot/GSE174367_alzheimer"
scavenge_path: str = "L:/keti/topic/comparison_result/sc_variant/scATAC/GSE174367_alzheimer"
plot_output = "L:/keti/topic/plot/GSE174367_alzheimer"

output = create_plot_path("scavenge", plot_output, is_more=False)

scavenge_trs = sciv.fl.read_h5ad(os.path.join(scavenge_path, "GSE174367_alzheimer_trs.h5ad"))
# noinspection DuplicatedCode
scavenge_trs = scavenge_trs[:, trait_info["trait_code"]]
scavenge_trs.obs.rename_axis("index", inplace=True)
scavenge_trs.obs = pd.merge(scavenge_trs.obs, trs.obs[['clusters', 'latent_umap1', 'latent_umap2', 'latent_tsne1', 'latent_tsne2']], how="left", left_index=True, right_index=True)
scavenge_trs.obs.index = scavenge_trs.obs["barcodes"].astype(str)
scavenge_trs = add_trs_anno(scavenge_trs)

scavenge_trs.layers["scavenge"] = scavenge_trs.X

"""
到这里比较方法的画图代码和 trs 是一样的
"""
draw_plot(scavenge_trs, output)

# '''
# `cell_type` 字段中细胞类型信息
# ASC = astrocytes (星形胶质细胞)
# EX = excitatory neurons (兴奋性神经元)
# INH = inhibitory neurons (抑制性神经元)
# MG = microglia (小胶质细胞)
# ODC = oligodendrocytes (少突胶质细胞)
# OPC = oligodendrocyte progenitor cells (少突胶质祖细胞)
# PER/END = pericytes/endothelial cells (周细胞/内皮细胞)
# '''
#
# # analysis
# read_path: str = "/public/home/lcq/rgzn/yuzhengmin/keti/scATAC/GSE174367/data/GSE174367_AD"
#
# gene_output: str = os.path.join(plot_output, "gene")
# tf_output: str = os.path.join(plot_output, "tf")
# file.makedirs(gene_output)
# file.makedirs(tf_output)
#
# # read files
# gene_enrichment = pd.read_table(os.path.join(read_path, "GSE174367_AD_gene_enrichment.txt"))
# gene_expression = sciv.fl.read_h5ad(os.path.join(read_path, "GSE174367_AD_gene_expression_data.h5ad"))
# difference_gene = sciv.fl.read_h5ad(os.path.join(read_path, "GSE174367_AD_difference_gene.h5ad"))
# difference_peak = sciv.fl.read_h5ad(os.path.join(read_path, "GSE174367_AD_difference_peak.h5ad"))
# difference_tf = sciv.fl.read_h5ad(os.path.join(read_path, "GSE174367_AD_tf_activity_data.h5ad"))
#
# cell_type_order = {t: cell_type_sort.index(t) for t in cell_type_sort}
# reference_obs = trs.obs[['cell_type', 'clusters', 'latent_umap1', 'latent_umap2', 'latent_tsne1', 'latent_tsne2', 'color']]
# gene_expression.obs = pd.merge(gene_expression.obs, reference_obs, how="left", left_index=True, right_index=True)
# sort_obs = gene_expression.obs.copy()
# sort_obs[clusters] = sort_obs[clusters].astype(str)
#
# # cell type sort
# gene_expression.var["gene"] = gene_expression.var.index
# gene_expression.var["name"] = "gene"
# is_start: list = []
# for i in gene_expression.var["gene"].values:
#     is_start.append("ENSG" not in i)
# gene_expression_sort = gene_expression[:, is_start][sort_obs.sort_values(clusters, key=lambda x: x.map(cell_type_order)).index, :].copy()
#
# # get difference gene data
# difference_gene_df = sciv.pp.adata_map_df(difference_gene, "score")
# difference_gene_df["Log2(Fold change)"] = sciv.pp.adata_map_df(difference_gene, "Log2(Fold change)", layer="log2_fold_change")["Log2(Fold change)"]
#
# difference_gene.layers["p_value"][difference_gene.layers["p_value"] == 0] = np.min(difference_gene.layers["p_value"][difference_gene.layers["p_value"] != 0]) / 10
# difference_gene.layers["need_p_value"] = -np.log10(difference_gene.layers["p_value"])
# difference_gene_df["-Log10(P value)"] = sciv.pp.adata_map_df(difference_gene, "need_p_value", layer="need_p_value")["need_p_value"]
#
# difference_gene.layers["adjusted_p_value"][difference_gene.layers["adjusted_p_value"] == 0] = np.min(difference_gene.layers["adjusted_p_value"][difference_gene.layers["adjusted_p_value"] != 0]) / 2
# difference_gene.layers["need_adjusted_p_value"] = -np.log(difference_gene.layers["adjusted_p_value"])
# difference_gene_df["-Log(Adjusted P value)"] = sciv.pp.adata_map_df(difference_gene, "need_adjusted_p_value", layer="need_adjusted_p_value")["need_adjusted_p_value"]
# # up, down, no
# difference_gene_df.loc[(difference_gene_df["Log2(Fold change)"] > 1) & (difference_gene_df["score"] > 100), "type"] = "Up"
# difference_gene_df.loc[(difference_gene_df["Log2(Fold change)"] < -1) & (difference_gene_df["score"] < -100), "type"] = "Down"
# difference_gene_df.loc[(difference_gene_df["type"] != "Up") & (difference_gene_df["type"] != "Down"), "type"] = "No significance"
# difference_gene_df = difference_gene_df[difference_gene_df["x_index"].isin(gene_expression_sort.var.index)]
#
# cell_type_diff_gene_dict: dict = {}
# for cell_type in difference_gene.var.index:
#     cell_type_diff_gene = difference_gene_df[difference_gene_df["cell_type"] == cell_type]
#     cell_type_diff_gene.sort_values("score", ascending=False, inplace=True)
#     cell_type_genes = cell_type_diff_gene["x_index"].values[0:1000]
#     cell_type_diff_gene_dict.update({cell_type: cell_type_genes})
#
# diff_gene_list = []
# intersection_gene_up_list = []
# for i1 in range(difference_gene.var.index.size):
#     i1_genes = cell_type_diff_gene_dict[difference_gene.var.index[i1]]
#     diff_gene_list.extend(list(i1_genes))
#     for i2 in range(difference_gene.var.index.size):
#         if i2 > i1:
#             i2_genes = cell_type_diff_gene_dict[difference_gene.var.index[i2]]
#             intersection_gene_up_list.extend(list(set(i1_genes).intersection(set(i2_genes))))
#
# diff_gene_list = list(set(diff_gene_list).difference(set(intersection_gene_up_list)))
#
# selected_gene_list = ["TJAP1", "ACOT1", "ACOT2", "TRMT61B", "FASTKD2", "NDUFA4L2", "CLU", "C3", "CD74", "FERMT2", "APOE", "MYO6", "IGF1R", "PIK3R1", "MAP3K12", "KIF21A"]
# diff_gene_list.extend(selected_gene_list)
# diff_gene_list = list(set(diff_gene_list))
# len(diff_gene_list)
#
# # gene expression plot
# # for g in selected_gene_list:
# #     sciv.pl.scatter_trait(gene_expression, trait_name=g, bar_label="Gene activity", size=np.ones(gene_expression.shape[0]) * 0.01, title="Gene:", columns=columns, output=f"{gene_output}")
#
# # gene-cell heatmap
# need_gene_expression = gene_expression_sort.T[diff_gene_list, :].copy()
# need_gene_expression.layers["min_max"] = sciv.tl.min_max_norm(need_gene_expression.X, axis=1)
#
# sciv.pl.heatmap_annotation(
#     adata=need_gene_expression,
#     layer="min_max",
#     width=6,
#     height=8,
#     label="Gene activity",
#     is_sort=False,
#     row_legend=True,
#     col_legend=True,
#     x_name="Cell type",
#     y_name="Gene",
#     anno_specific_labels=selected_gene_list,
#     row_name="name",
#     col_name="cell_type",
#     col_anno_label=True,
#     row_cluster=True,
#     # cmap="Oranges",
#     cmap="viridis",
#     output=f"{gene_output}/heatmap_gene_expression.pdf"
# )
#
# for gene in difference_gene.var.index:
#     cell_type_diff_gene = difference_gene_df[difference_gene_df["cell_type"] == gene]
#     cell_type_diff_gene.sort_values(["type"], inplace=True)
#     sciv.pl.volcano_base(cell_type_diff_gene, x="Log2(Fold change)", y="-Log10(P value)", axh_value=1, output=os.path.join(gene_output, f"{gene}_diff_gene_volcano.pdf"))
