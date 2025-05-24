# -*- coding: UTF-8 -*-

import os.path

import numpy as np
import pandas as pd
from anndata import AnnData
from yzm_file import StaticMethod
import sciv

file = StaticMethod("PBMC")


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
# file_path: str = "/public/home/lcq/rgzn/yuzhengmin/keti/project_code/scvdb_handler/sciv"
# file_path: str = "/mnt/e/software/JetBrains/JetBrains/PyCharm/PyCharmwp/scvdb_handler/sciv"
file_path: str = "E:/software/JetBrains/JetBrains/PyCharm/PyCharmwp/scvdb_handler/sciv"
trait_anno_file: str = f"{file_path}/PBMC/data/traits.xlsx"
trait_info = pd.read_excel(trait_anno_file, sheet_name="Loop5")

clusters = "cell_type"
columns = ("UMAP1", "UMAP2")

type_colors: list = ["#2685c9", "#50aa4b", "#ffc17f", "#cf9f88", "#6fb3a8",
                     "#b3e19b", "#aea53d", "#ff9d9f", "#f36569", "#a2d2e7",
                     "#704ba3", "#cdb6da", "#9a7fbd", "#dba9a8", "#e43030",
                     "#5cc4d6", "#ff8831", "#90ee90", "#008000", "#deb887",
                     "#0f0f8e", "#40e0d0", "#800000", "#6096cb", "#20b2aa",
                     "#696969"]

cell_types = ['01_HSC', '02_Early.Eryth', '03_Late.Eryth', '04_Early.Baso', '05_CMP.LMPP', '06_CLP.1', '07_GMP',
              '08_GMP.Neut', '09_pDC', '10_cDC', '11_CD14.Mono.1', '12_CD14.Mono.2', '13_Unk', '14_Unk', '15_CLP.2',
              '16_Pre.B', '17_B', '18_Plasma', '19_CD8.N', '20_CD4.N1', '21_CD4.N2', '22_CD4.M', '23_CD8.EM', '24_CD8.CM',
              '25_NK', '26_Unk']

cell_type_color_map: dict = dict(zip(cell_types, type_colors))

# base_path: str = "/public/home/lcq/rgzn/yuzhengmin/keti/topic/result/GSE139369/data"
base_path: str = "L:/keti/topic/result/GSE139369/data"
# plot_output = "/public/home/lcq/rgzn/yuzhengmin/keti/topic/plot/GSE139369/feat"
plot_output = "L:/keti/topic/plot/GSE139369/feat"

trs = sciv.fl.read_h5ad(os.path.join(base_path, "trs.h5ad"))
need_columns = ['barcodes', 'cell_type', 'clusters', 'UMAP1', 'UMAP2', 'latent_umap1', 'latent_umap2', 'latent_tsne1', 'latent_tsne2']
trs = add_trs_anno(trs)
trs.layers["trs"] = trs.X
sciv.ml.relevance_level(trs, layer="trs_source", axis=0)

trait_cluster_map: dict = dict(zip(trs.var.index, [t.split(",") if len(t.split(",")) > 1 else t for t in trait_info["f_cell_type_map"]]))

cell_type_sort = ['01_HSC', '02_Early.Eryth', '03_Late.Eryth', '04_Early.Baso', '05_CMP.LMPP', '07_GMP',
                  '08_GMP.Neut', '10_cDC', '11_CD14.Mono.1', '12_CD14.Mono.2', '14_Unk', '13_Unk', '06_CLP.1', '15_CLP.2', '09_pDC',
                  '16_Pre.B', '17_B', '18_Plasma', '20_CD4.N1', '21_CD4.N2', '22_CD4.M', '19_CD8.N', '23_CD8.EM', '24_CD8.CM',
                  '25_NK', '26_Unk']

trait_label_sort = ['Red blood cell', 'Granulocyte', 'White blood cell', 'CD14+', 'Monocyte', 'B cell', 'CD4+', 'CD4+, CD8+', 'Lymphocyte', 'CD8+', 'Natural killer']

df_trait = trs.var.copy()
df_trait["f_trait_label"] = pd.Categorical(df_trait["f_trait_label"], categories=trait_label_sort, ordered=True)
df_trait_sort = df_trait.sort_values(by="f_trait_label")

# base_path: str = "/public/home/lcq/rgzn/yuzhengmin/keti/topic/comparison_result/sc_variant/scATAC/GSE139369"
base_path = "L:/keti/topic/comparison_result/sc_variant/scATAC/GSE139369"
# noinspection DuplicatedCode
scavenge_trs = sciv.fl.read_h5ad(os.path.join(base_path, "GSE139369_trs.h5ad"))
# noinspection DuplicatedCode
scavenge_trs = scavenge_trs[:, trait_info["f_trait_code"]]
# scavenge_trs.obs.columns = ['sample_id', 'barcodes', 'cell_type', 'sample', 'umap_x', 'umap_y', 'tsse', 'index', 'cell_type_index']
scavenge_trs.obs.rename_axis("index", inplace=True)
scavenge_trs.obs = pd.merge(scavenge_trs.obs, trs.obs[['clusters', 'UMAP1', 'UMAP2', 'latent_umap1', 'latent_umap2', 'latent_tsne1', 'latent_tsne2']], how="left", left_index=True, right_index=True)
scavenge_trs.obs["barcodes"] = scavenge_trs.obs["f_barcodes"].astype(str)
scavenge_trs.obs["cell_type"] = scavenge_trs.obs["f_cell_type"].astype(str)
scavenge_trs.obs.index = scavenge_trs.obs["barcodes"].astype(str)
scavenge_trs = add_trs_anno(scavenge_trs)

traits = []

for _tl_ in trs.var["f_trait_label"].unique():
    _tl_data_ = trs.var[trs.var["f_trait_label"] == _tl_]
    if _tl_data_.size <= 3:
        traits.extend(_tl_data_.index.tolist())
    else:
        traits.extend(_tl_data_.index[np.argsort(_tl_data_["relevance_level"])][-3:].tolist())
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

layer = "trs"
_output_: str = f"{plot_output}/heatmap/{layer}"
file.makedirs(_output_)
_trs_cluster_ = sciv.pp.adata_group(trs, clusters, layer=layer, axis=1, method="mean")
_trs_cluster_ = _trs_cluster_[cell_type_sort, :][:, df_trait_sort.index].copy()
sciv.pl.heatmap_annotation(
    adata=_trs_cluster_.T,
    width=10,
    height=5,
    title="TRS",
    label="Mean TRS",
    is_sort=False,
    row_legend=True,
    col_legend=True,
    x_name="Cell type",
    y_name="Trait",
    row_name="f_trait_label",
    anno_specific_labels=traits,
    row_split=_trs_cluster_.var["f_trait_label"],
    row_split_order=_trs_cluster_.var["f_trait_label"].unique().tolist(),
    row_split_gap=0.6,
    # row_names="names",
    # cluster_method="median",
    # cluster_metric="euclidean",
    # row_cluster=True,
    # col_cluster=True,
    # cmap="viridis",
    cmap="Oranges",
    # x_label_rotation=0,
    # y_label_rotation=0,
    # row_show_names=True,
    col_show_names=True,
    output=f"{_output_}/heatmap_{layer}_mean.pdf"
)

del layer, _output_, _trs_cluster_

scavenge_trs.layers["scavenge"] = scavenge_trs.X
scavenge_trs.layers["scavenge_z_score"] = sciv.tl.z_score_marginal(scavenge_trs.X, axis=0)[0]
scavenge_trs.layers["gchromvar_z_score"] = sciv.tl.z_score_marginal(scavenge_trs.layers["gchromvar"], axis=0)[0]
# scavenge_trs.layers["scavenge_z_score"] = sciv.tl.z_score_normalize(scavenge_trs.X, is_sklearn=True)
# scavenge_trs.layers["gchromvar_z_score"] = sciv.tl.z_score_normalize(scavenge_trs.layers["gchromvar"], is_sklearn=True)
# scavenge_trs.layers["scavenge_z_score"] = sciv.tl.min_max_norm(scavenge_trs.X, axis=0)
# scavenge_trs.layers["gchromvar_z_score"] = sciv.tl.min_max_norm(scavenge_trs.layers["gchromvar"], axis=0)

for layer in ["gchromvar_z_score", "scavenge_z_score", "gchromvar", "scavenge"]:
    _output_: str = f"{plot_output}/heatmap/{layer}"
    file.makedirs(_output_)
    _trs_cluster_ = sciv.pp.adata_group(scavenge_trs, clusters, layer=layer, axis=1, method="mean")
    _trs_cluster_ = _trs_cluster_[cell_type_sort, :][:, df_trait_sort.index].copy()
    sciv.pl.heatmap_annotation(
        adata=_trs_cluster_.T,
        width=10,
        height=5,
        title="TRS",
        label=f"Mean TRS",
        is_sort=False,
        row_legend=True,
        col_legend=True,
        x_name="Cell type",
        y_name="Trait",
        row_name="f_trait_label",
        anno_specific_labels=traits,
        row_split=_trs_cluster_.var["f_trait_label"],
        row_split_order=_trs_cluster_.var["f_trait_label"].unique().tolist(),
        row_split_gap=0.6,
        # row_names="names",
        # cluster_method="median",
        # cluster_metric="euclidean",
        # row_cluster=True,
        # col_cluster=True,
        # cmap="viridis",
        cmap="Oranges",
        # x_label_rotation=0,
        # y_label_rotation=0,
        # row_show_names=True,
        col_show_names=True,
        output=f"{_output_}/heatmap_{layer}_mean.pdf"
    )

    del layer, _output_, _trs_cluster_

for trait in traits:
    _layer_ = "trs"
    _output_: str = f"{plot_output}/{trait}/sciv"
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
        order_names=cell_type_sort,
        rotation=65,
        width=7,
        height=3,
        bottom=0,
        line_width=0.3,
        whis=10000,
        is_sort=False,
        output=_output_
    )
    del _adata_df_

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
            order_names=cell_type_sort,
            rotation=65,
            width=7,
            height=3,
            bottom=0,
            line_width=0.3,
            whis=10000,
            is_sort=False,
            output=_output_
        )
        del _adata_df_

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

for trait in traits:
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
        size=1,
        layers=[_layer_],
        title="TRS",
        start_color_index=0,
        color_step_size=0,
        trait_name=trait,
        output=_output_
    )
    del _adata_df_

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
        del _adata_df_

        sciv.pl.scatter_trait(
            scavenge_trs,
            columns=columns,
            right=0.8,
            size=1,
            layers=[_layer_],
            title="TRS",
            start_color_index=0,
            color_step_size=0,
            trait_name=trait,
            output=_output_
        )
