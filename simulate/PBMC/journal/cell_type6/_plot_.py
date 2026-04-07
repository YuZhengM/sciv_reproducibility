# -*- coding: UTF-8 -*-

import os.path

import numpy as np
import pandas as pd
from anndata import AnnData
from yzm_file import StaticMethod
import sciv

# noinspection DuplicatedCode
file = StaticMethod("simulate_cell_type6_plot")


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
file_path: str = "/public/home/lcq/rgzn/yuzhengmin/keti/project_code/sciv_reproducibility"
trait_info = pd.read_excel(f"{file_path}/simulate/PBMC/journal/cell_type6/data/traits_0.5_50.xlsx")

clusters = "cell_type"
columns = ("latent_umap1", "latent_umap2")

# Draw the color according to method `sciv.pl.scatter_atac` and obtain the color
# noinspection DuplicatedCode
lymph_color = "#EF7C21"
cd4_color = "#FF7F0E"
cd8_color = "#2CA02C"
ery_color = "#D62728"
mono_color = "#9467BD"
b_color = "#1F77B4"
nk_color = "#8C564B"

cell_type_color_map: dict = {
    "CD4": cd4_color,
    "CD8": cd8_color,
    "Ery": ery_color,
    "Mono": mono_color,
    "B": b_color,
    "NK": nk_color,
    "Lymph": lymph_color
}

cell_type_cell_type2_map: dict = {
    "CD4": "Lymph",
    "CD8": "Lymph",
    "B": "Lymph",
    "NK": "Lymph",
    "Ery": "Ery",
    "Mono": "Mono"
}

base_path: str = "/public/home/lcq/rgzn/yuzhengmin/keti/topic/result/GSE139369_ELM_sim_6/data"
# base_path: str = "/mnt/l/keti/topic/result/GSE139369_ELM_sim_6/data"
# base_path: str = "L:/keti/topic/result/GSE139369_ELM_sim_6/data"
plot_output = "/public/home/lcq/rgzn/yuzhengmin/keti/topic/plot/GSE139369_ELM_sim_6/feat"
# plot_output = "/mnt/l/keti/topic/plot/GSE139369_ELM_sim_6/feat"
# plot_output = "L:/keti/topic/plot/GSE139369_ELM_sim_6/feat"
file.makedirs(plot_output)

# noinspection DuplicatedCode
trs = sciv.fl.read_h5ad(os.path.join(base_path, f"trs.h5ad"))
need_columns = ['barcodes', 'barcode', 'cell_type', 'clusters', 'latent_umap1', 'latent_umap2', 'latent_tsne1', 'latent_tsne2']
trs = add_trs_anno(trs)
trs.layers["trs"] = trs.X
sciv.ml.association_score(trs, layer="trs_source", axis=0)

# ['CD4', 'CD8', 'Ery', 'Mono']
trait_cluster_map: dict = dict(zip(trs.var.index, [t.split(",") if len(t.split(",")) > 1 else t for t in trait_info["f_cell_type_map"]]))
trait_cluster2_map: dict = dict(zip(trs.var.index, trait_info["f_cell_type2_map"]))

cell_type_sort = ["B", "CD4", "CD8", "NK", "Mono", "Ery"]

base_path: str = "/public/home/lcq/rgzn/yuzhengmin/keti/topic/comparison_result/sc_variant/scATAC/GSE139369_ELM_sim_6"
# base_path: str = "/mnt/l/keti/topic/comparison_result/sc_variant/scATAC/GSE139369_ELM_sim_6"
# base_path: str = "L:/keti/topic/comparison_result/sc_variant/scATAC/GSE139369_ELM_sim_6"
# noinspection DuplicatedCode
scavenge_trs = sciv.fl.read_h5ad(os.path.join(base_path, "GSE139369_ELM_sim_6_trs.h5ad"))
# noinspection DuplicatedCode
scavenge_trs = scavenge_trs[:, trait_info["f_trait_code"]]
scavenge_trs.obs.rename_axis("index", inplace=True)
scavenge_trs.obs = pd.merge(scavenge_trs.obs, trs.obs[['clusters', 'latent_umap1', 'latent_umap2', 'latent_tsne1', 'latent_tsne2']], how="left", left_index=True, right_index=True)
scavenge_trs.obs.index = scavenge_trs.obs["barcodes"].astype(str)
scavenge_trs = add_trs_anno(scavenge_trs)

scavenge_trs.layers["scavenge"] = scavenge_trs.X
scavenge_trs.layers["scavenge_z_score"] = sciv.tl.z_score_marginal(scavenge_trs.X, axis=0)[0]
scavenge_trs.layers["gchromvar_z_score"] = sciv.tl.z_score_marginal(scavenge_trs.layers["gchromvar"], axis=0)[0]

traits = []

for _tl_ in trs.var["f_trait_label2"].unique():
    _tl_data_ = trs.var[trs.var["f_trait_label2"] == _tl_]
    if _tl_data_.size <= 4:
        traits.extend(_tl_data_.index.tolist())
    else:
        traits.extend(_tl_data_.index[np.argsort(_tl_data_["association_score"])][-3:].tolist())
    del _tl_data_, _tl_

trait_list = [
    "CD14+_GD01927, Orrù V. et al",
    "RDW_GD01071, Chen MH. et al",
    "LC_GD01045, Chen MH. et al",
    "CD8+_GD01821, Orrù V. et al",
    "CD4+_GD01513, Orrù V. et al",
    "NK_GD01471, Orrù V. et al",
    "B_GD01625, Orrù V. et al"
]

traits.extend(trait_list)

traits = list(set(traits))

_output_: str = f"{plot_output}/cluster"
file.makedirs(_output_)
sciv.pl.scatter_atac(
    trs,
    clusters=clusters,
    columns=("latent_umap1", "latent_umap2"),
    is_text=True,
    size=0.5,
    start_color_index=0,
    color_step_size=1,
    output=f"{_output_}/atac_umap_text_{clusters}.pdf"
)

sciv.pl.scatter_atac(
    trs,
    clusters=clusters,
    columns=("latent_tsne1", "latent_tsne2"),
    is_text=True,
    size=0.5,
    start_color_index=0,
    color_step_size=1,
    output=f"{_output_}/atac_tsne_text_{clusters}.pdf"
)

layer = "trs"
_output_: str = f"{plot_output}/heatmap/{layer}"
file.makedirs(_output_)
_trs_cluster_ = sciv.pp.adata_group(trs, clusters, extra_column="cell_type2", layer=layer, axis=1, method="mean")
_trs_cluster_ = _trs_cluster_[cell_type_sort, :].copy()
sciv.pl.heatmap_annotation(
    adata=_trs_cluster_.T,
    width=3,
    height=15,
    title="TRS",
    label="Mean TRS",
    is_sort=False,
    row_legend=True,
    col_legend=True,
    x_name="Cell type",
    y_name="Trait",
    row_name="f_trait_label2",
    col_name="cell_type2",
    category_height=1.5,
    anno_specific_labels=traits,
    row_split=3,
    # row_split=_trs_cluster_.var["f_trait_label2"],
    row_split_gap=0.6,
    x_label_rotation=65,
    # cluster_method="median",
    # cluster_method="ward",
    # cluster_metric="euclidean",
    # cluster_metric="cityblock",
    # cluster_metric="jaccard",
    row_cluster=True,
    col_cluster=True,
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

del layer, _output_, _trs_cluster_

for layer in ["gchromvar_z_score", "scavenge_z_score", "gchromvar", "scavenge"]:
    _output_: str = f"{plot_output}/heatmap/{layer}"
    file.makedirs(_output_)
    _trs_cluster_ = sciv.pp.adata_group(scavenge_trs, clusters, extra_column="cell_type2", layer=layer, axis=1)
    _trs_cluster_ = _trs_cluster_[cell_type_sort, :].copy()
    sciv.pl.heatmap_annotation(
        adata=_trs_cluster_.T,
        width=3,
        height=15,
        title="TRS",
        label="Mean TRS",
        is_sort=False,
        row_legend=True,
        col_legend=True,
        x_name="Cell type",
        y_name="Trait",
        row_name="f_trait_label2",
        col_name="cell_type2",
        category_height=1.5,
        anno_specific_labels=traits,
        row_split=3,
        # row_split=_trs_cluster_.var["f_trait_label2"],
        row_split_gap=0.6,
        x_label_rotation=65,
        # cluster_method="median",
        # cluster_method="ward",
        # cluster_metric="euclidean",
        # cluster_metric="cityblock",
        # cluster_metric="jaccard",
        # row_cluster=True,
        # col_cluster=True,
        label_size=9,
        fontsize=9,
        # cmap="viridis",
        cmap="Oranges",
        # x_label_rotation=0,
        # y_label_rotation=0,
        # row_show_names=True,
        col_show_names=True,
        output=f"{_output_}/heatmap_{layer}_mean.pdf"
    )
    del layer, _output_, _trs_cluster_

_output_: str = f"{plot_output}/kde"
file.makedirs(_output_)
sciv.pl.kde(trs, layer="trs_source", axis=0, title="TRS (source)", output=f"{_output_}/kde_trs_source.pdf", is_legend=False)
sciv.pl.kde(trs, layer="trs", axis=0, title="TRS (scale)", output=f"{_output_}/kde_trs.pdf", is_legend=False)
sciv.pl.kde(trs, layer="trs_source", axis=0, title="TRS (source)", output=f"{_output_}/kde_trs_source_legend.pdf")
sciv.pl.kde(trs, layer="trs", axis=0, title="TRS (scale)", output=f"{_output_}/kde_trs_legend.pdf")

trait_list = [
    "CD14+_GD01933, Orrù V. et al",
    "RDW_GD01071, Chen MH. et al",
    "LC_GD01045, Chen MH. et al",
    "CD8+_GD01821, Orrù V. et al"
]

for trait in trait_list:
    _output_: str = f"{plot_output}/box/sciv"
    file.makedirs(_output_)
    _adata_df_ = sciv.pp.adata_map_df(trs, column="value", layer="trs")
    sciv.pl.box_trait(
        _adata_df_,
        trait_name=trait,
        x_name="Cell type",
        y_name="TRS",
        value="value",
        title="TRS",
        clusters=clusters,
        rotation=0,
        width=2,
        height=1.5,
        bottom=0,
        line_width=0.3,
        whis=1000,
        is_sort=False,
        show=False,
        close=True,
        output=_output_
    )

    _output_: str = f"{plot_output}/pie/sciv"
    file.makedirs(_output_)
    sciv.pl.pie_trait(
        _adata_df_,
        trait_cluster_map=trait_cluster_map,
        trait_name=trait,
        clusters=clusters,
        colors=[cell_type_color_map[trait_cluster_map[trait] if isinstance(trait_cluster_map[trait], str) else trait_cluster_map[trait][0]], "#DDDDDD"],
        fontsize=14,
        show=False,
        close=True,
        output=_output_
    )

    _output_: str = f"{plot_output}/rate_bar/sciv"
    file.makedirs(_output_)
    sciv.pl.rate_bar_plot(
        adata=trs,
        title="Enrichment",
        trait_name=trait,
        dir_name="enrichment",
        color=(cell_type_color_map[trait_cluster_map[trait] if isinstance(trait_cluster_map[trait], str) else trait_cluster_map[trait][0]], "#d7d7d7"),
        clusters=clusters,
        clusters_sort=cell_type_sort,
        layer="tre",
        width=1.5,
        height=1.5,
        text_left_move=0.15,
        column="value",
        show=False,
        close=True,
        plot_output=_output_,
        **{"edgecolor": 'none', "linewidth": 0}
    )

    _output_: str = f"{plot_output}/scatter_trait/sciv"
    file.makedirs(_output_)
    sciv.pl.scatter_trait(
        trs,
        columns=columns,
        height=1.5,
        right=0.8,
        size=1.0,
        layers=["trs"],
        title="TRS",
        start_color_index=0,
        color_step_size=0,
        trait_name=trait,
        show=False,
        close=True,
        output=_output_
    )

    for _layer_ in ["gchromvar", "scavenge"]:
        _output_: str = f"{plot_output}/box/{_layer_}"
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
            rotation=0,
            width=2,
            height=1.5,
            bottom=0,
            line_width=0.3,
            whis=1000,
            is_sort=False,
            show=False,
            close=True,
            output=_output_
        )

        _output_: str = f"{plot_output}/pie/{_layer_}"
        file.makedirs(_output_)
        sciv.pl.pie_trait(
            _adata_df_,
            trait_cluster_map=trait_cluster_map,
            trait_name=trait,
            clusters=clusters,
            colors=[cell_type_color_map[trait_cluster_map[trait] if isinstance(trait_cluster_map[trait], str) else trait_cluster_map[trait][0]], "#DDDDDD"],
            fontsize=14,
            show=False,
            close=True,
            output=_output_
        )

        if _layer_ == "scavenge":
            _output_: str = f"{plot_output}/rate_bar/{_layer_}"
            file.makedirs(_output_)
            sciv.pl.rate_bar_plot(
                adata=scavenge_trs,
                title="Enrichment",
                trait_name=trait,
                dir_name="enrichment",
                color=(cell_type_color_map[trait_cluster_map[trait] if isinstance(trait_cluster_map[trait], str) else trait_cluster_map[trait][0]], "#d7d7d7"),
                clusters=clusters,
                clusters_sort=cell_type_sort,
                layer="scavenge_enrichment",
                width=1.5,
                height=1.5,
                text_left_move=0.15,
                column="value",
                show=False,
                close=True,
                plot_output=_output_,
                **{"edgecolor": 'none', "linewidth": 0}
            )

        _output_: str = f"{plot_output}/scatter_trait/{_layer_}"
        file.makedirs(_output_)
        sciv.pl.scatter_trait(
            scavenge_trs,
            columns=columns,
            height=1.5,
            right=0.8,
            size=1.0,
            layers=[_layer_],
            title="TRS",
            start_color_index=0,
            color_step_size=0,
            trait_name=trait,
            show=False,
            close=True,
            output=_output_
        )

for trait in trait_list:
    _adata_df_ = sciv.pp.adata_map_df(trs, column="value", layer="trs")
    _output_: str = f"{plot_output}/barcode/sciv"
    file.makedirs(_output_)
    sciv.pl.barcode_trait(
        _adata_df_,
        trait_name=trait,
        title="TRS",
        sort_column="value",
        clusters="cell_type",
        is_ticks=False,
        ground_true=trait_cluster_map[trait],
        colors=["#DDDDDD", cell_type_color_map[trait_cluster_map[trait] if isinstance(trait_cluster_map[trait], str) else trait_cluster_map[trait][0]]],
        suffix="svg",
        output=_output_
    )

    for _layer_ in ["gchromvar", "scavenge"]:
        _adata_df_ = sciv.pp.adata_map_df(scavenge_trs, column="value", layer=_layer_)
        _output_: str = f"{plot_output}/barcode/{_layer_}"
        file.makedirs(_output_)
        sciv.pl.barcode_trait(
            _adata_df_,
            trait_name=trait,
            title="TRS",
            sort_column="value",
            clusters="cell_type",
            is_ticks=False,
            ground_true=trait_cluster_map[trait],
            colors=["#DDDDDD", cell_type_color_map[trait_cluster_map[trait] if isinstance(trait_cluster_map[trait], str) else trait_cluster_map[trait][0]]],
            suffix="svg",
            output=_output_
        )

_trait_: str = trait_list[1]
sciv.pl.scatter_base(
    sciv.pp.adata_map_df(scavenge_trs[:,_trait_].copy(), column="value", layer="scavenge_seed_cell").sort_values("value"),
    x=columns[0],
    y=columns[1],
    hue="value",
    right=0.8,
    size=1.0,
    cmap="OrRd",
    title="Seed cells",
    number=True,
    show=False,
    close=True,
    output=f"{plot_output}/{_trait_}/scavenge/scavenge_seed_cell/scavenge_seed_cell.pdf"
)
sciv.pl.scatter_base(
    sciv.pp.adata_map_df(trs[:,_trait_].copy(), column="value", layer="seed_cell_weight").sort_values("value"),
    x=columns[0],
    y=columns[1],
    hue="value",
    right=0.8,
    size=1.0,
    cmap="OrRd",
    title="Seed cells",
    number=True,
    show=False,
    close=True,
    output=f"{plot_output}/{_trait_}/sciv/seed_cell_weight/sciv_seed_cell_weight.pdf"
)

for layer in trs.layers:
    _adata_df_ = sciv.pp.adata_map_df(trs, column="value", layer=layer)
    _output_: str = f"{plot_output}/{_trait_}/sciv/{layer}"
    file.makedirs(_output_)
    if layer.startswith("tre"):
        sciv.pl.scatter_trait(
            trs,
            trait_name=_trait_,
            columns=columns,
            number=False,
            right=0.8,
            size=1.0,
            layers=[layer],
            title="Enrichment",
            start_color_index=0,
            color_step_size=0,
            type_colors=("#c7c7c7", cell_type_color_map[trait_cluster_map[_trait_] if isinstance(trait_cluster_map[_trait_], str) else trait_cluster_map[_trait_][0]]),
            legend={1: "Enrichment", 0: "Conservative"},
            show=False,
            close=True,
            output=_output_
        )

        sciv.pl.rate_bar_plot(
            adata=trs,
            title="Enrichment",
            trait_name=_trait_,
            dir_name="enrichment",
            color=(cell_type_color_map[trait_cluster_map[_trait_] if isinstance(trait_cluster_map[_trait_], str) else trait_cluster_map[_trait_][0]], "#d7d7d7"),
            clusters=clusters,
            layer=layer,
            width=1.5,
            height=1.5,
            text_left_move=0.15,
            column="value",
            show=False,
            close=True,
            plot_output=_output_,
            **{"edgecolor": 'none', "linewidth": 0}
        )

    else:
        sciv.pl.scatter_trait(
            trs,
            trait_name=_trait_,
            columns=columns,
            right=0.8,
            size=1.0,
            layers=[layer],
            title="TRS", # Depending on the situation, due to batch size, TRS is written here
            start_color_index=0,
            color_step_size=0,
            show=False,
            close=True,
            output=_output_
        )

        sciv.pl.pie_trait(
            _adata_df_,
            trait_cluster_map=trait_cluster_map,
            trait_name=_trait_,
            clusters=clusters,
            colors=[cell_type_color_map[trait_cluster_map[_trait_] if isinstance(trait_cluster_map[_trait_], str) else trait_cluster_map[_trait_][0]], "#DDDDDD"],
            fontsize=14,
            show=False,
            close=True,
            output=_output_
        )

    sciv.pl.box_trait(
        _adata_df_,
        trait_name=_trait_,
        x_name="Cell type",
        y_name="TRS",
        value="value",
        title="TRS",
        clusters=clusters,
        rotation=0,
        width=2,
        height=1.5,
        bottom=0,
        line_width=0.3,
        whis=1000,
        is_sort=False,
        show=False,
        close=True,
        output=_output_
    )

for layer in scavenge_trs.layers:
    _adata_df_ = sciv.pp.adata_map_df(scavenge_trs, column="value", layer=layer)
    _output_: str = f"{plot_output}/{_trait_}/scavenge/{layer}"
    file.makedirs(_output_)
    if layer.startswith("scavenge_en"):
        sciv.pl.scatter_trait(
            scavenge_trs,
            trait_name=_trait_,
            columns=columns,
            number=False,
            right=0.8,
            size=1.0,
            layers=[layer],
            title="Enrichment",
            start_color_index=0,
            color_step_size=0,
            type_colors=("#c7c7c7", cell_type_color_map[trait_cluster_map[_trait_] if isinstance(trait_cluster_map[_trait_], str) else trait_cluster_map[_trait_][0]]),
            legend={1: "Enrichment", 0: "Conservative"},
            show=False,
            close=True,
            output=_output_
        )

        sciv.pl.rate_bar_plot(
            adata=scavenge_trs,
            title="Enrichment",
            trait_name=_trait_,
            dir_name="enrichment",
            color=(cell_type_color_map[trait_cluster_map[_trait_] if isinstance(trait_cluster_map[_trait_], str) else trait_cluster_map[_trait_][0]], "#d7d7d7"),
            clusters=clusters,
            layer=layer,
            width=1.5,
            height=1.5,
            text_left_move=0.15,
            column="value",
            show=False,
            close=True,
            plot_output=_output_,
            **{"edgecolor": 'none', "linewidth": 0}
        )

    else:
        sciv.pl.scatter_trait(
            scavenge_trs,
            trait_name=_trait_,
            columns=columns,
            right=0.8,
            size=1.0,
            layers=[layer],
            title="TRS", # Depending on the situation, due to batch size, TRS is written here
            start_color_index=0,
            color_step_size=0,
            show=False,
            close=True,
            output=_output_
        )

        sciv.pl.pie_trait(
            _adata_df_,
            trait_cluster_map=trait_cluster_map,
            trait_name=_trait_,
            clusters=clusters,
            colors=[cell_type_color_map[trait_cluster_map[_trait_] if isinstance(trait_cluster_map[_trait_], str) else trait_cluster_map[_trait_][0]], "#DDDDDD"],
            fontsize=14,
            show=False,
            close=True,
            output=_output_
        )

    sciv.pl.box_trait(
        _adata_df_,
        trait_name=_trait_,
        x_name="Cell type",
        y_name="TRS",
        value="value",
        title="TRS",
        clusters=clusters,
        rotation=0,
        width=2,
        height=1.5,
        bottom=0,
        line_width=0.3,
        whis=1000,
        is_sort=False,
        show=False,
        close=True,
        output=_output_
    )

del _trait_

base_path: str = "/public/home/lcq/rgzn/yuzhengmin/keti/topic/result/GSE139369_ELM_sim_graduation/data"
# base_path: str = "L:/keti/topic/result/GSE139369_ELM_sim_graduation/data"
cc_data = sciv.fl.read_h5ad(os.path.join(base_path, "cc_data.h5ad"))

_output_: str = f"{plot_output}/graph"
file.makedirs(_output_)

for i in range(5):
    sciv.pl.communities_graph(
        adata=cc_data, title="SM-kNN", node_size=4, clusters=clusters,
        labels=cc_data.obs[clusters], start_color_index=0, color_step_size=1,
        output=f"{_output_}/cc_weight_graph_{i}.pdf"
    )
    sciv.pl.communities_graph(
        adata=cc_data, layer="cell_mutual_knn", title="M-kNN", node_size=4, clusters=clusters,
        labels=cc_data.obs[clusters], start_color_index=0, color_step_size=1,
        output=f"{_output_}/cc_graph_{i}.pdf"
    )
