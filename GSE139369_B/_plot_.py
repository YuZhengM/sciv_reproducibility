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
# file_path: str = "E:/software/JetBrains/JetBrains/PyCharm/PyCharmwp/sciv_reproducibility"
trait_anno_file: str = f"{file_path}/GSE139369_B/data/traits.xlsx"
trait_info = pd.read_excel(trait_anno_file, sheet_name="Loop1")

clusters = "cell_type"
columns = ("UMAP1", "UMAP2")

base_path: str = "/public/home/lcq/rgzn/yuzhengmin/keti/topic/result/GSE139369_B/data"
# base_path: str = "L:/keti/topic/result/GSE139369_B/data"
plot_output = "/public/home/lcq/rgzn/yuzhengmin/keti/topic/plot/GSE139369_B/feat"
# plot_output = "L:/keti/topic/plot/GSE139369_B/feat"

trs = sciv.fl.read_h5ad(os.path.join(base_path, "trs.h5ad"))

trs.obs = sciv.fl.barcodes_add_anno(
    "/public/home/lcq/rgzn/yuzhengmin/keti/scATAC/GSE139369/data/GSE139369_B/annotation.txt",
    trs.obs, "cell_type"
)

need_columns = ['barcodes', 'cell_type', 'clusters', 'UMAP1', 'UMAP2', 'latent_umap1', 'latent_umap2', 'latent_tsne1', 'latent_tsne2']
trs = add_trs_anno(trs)

# trs.var = trs.var.drop(columns=["f_url", "f_pmid"], axis=0)
# sciv.fl.save_h5ad(trs, os.path.join(base_path, "trs_finish.h5ad"))
# trs = sciv.fl.read_h5ad(os.path.join(base_path, "trs_finish.h5ad"))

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

layer = "trs"
_output_: str = f"{plot_output}/heatmap/{layer}"
file.makedirs(_output_)
_trs_cluster_ = sciv.pp.adata_group(trs, clusters, layer=layer, axis=1, method="mean")
sciv.pl.heatmap_annotation(
    adata=_trs_cluster_.T,
    width=3.5,
    height=2.4,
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


trait = "CAUSALdb_Leukaemia_MR40745_8059"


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
        rotation=65,
        width=7,
        height=3,
        bottom=0,
        line_width=0.3,
        whis=10000,
        order_names=cell_type_sort2,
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
        color=(cell_type_color_map[
                   trait_cluster_map[trait][0] if isinstance(trait_cluster_map[trait], list) else trait_cluster_map[
                       trait]], "#d7d7d7"),
        clusters=clusters,
        width=4,
        height=1.2,
        text_left_move=0.25,
        column="value",
        clusters_sort=cell_type_sort2,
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
            order_names=cell_type_sort2,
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
                color=(cell_type_color_map[
                           trait_cluster_map[trait][0] if isinstance(trait_cluster_map[trait], list) else
                           trait_cluster_map[trait]], "#d7d7d7"),
                clusters=clusters,
                width=4,
                height=1.2,
                text_left_move=0.15,
                column="value",
                clusters_sort=cell_type_sort2,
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
        colors=[cell_type_color_map[
                    trait_cluster_map[trait] if isinstance(trait_cluster_map[trait], str) else trait_cluster_map[trait][
                        0]], "#DDDDDD"],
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
        colors=["#DDDDDD", cell_type_color_map[
            trait_cluster_map[trait] if isinstance(trait_cluster_map[trait], str) else trait_cluster_map[trait][0]]],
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
            colors=[cell_type_color_map[trait_cluster_map[trait] if isinstance(trait_cluster_map[trait], str) else
            trait_cluster_map[trait][0]], "#DDDDDD"],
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
            colors=["#DDDDDD", cell_type_color_map[
                trait_cluster_map[trait] if isinstance(trait_cluster_map[trait], str) else trait_cluster_map[trait][
                    0]]],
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
