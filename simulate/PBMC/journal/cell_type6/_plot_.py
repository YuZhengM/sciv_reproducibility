# -*- coding: UTF-8 -*-

import os.path

import numpy as np
import pandas as pd
from anndata import AnnData
from matplotlib import pyplot as plt
import sciv

# noinspection DuplicatedCode
file = sciv.ul.file_method("simulate_cell_type6_plot")

# base_path: str = "/public/home/lcq/yuzhengmin/data/keti"
# base_path: str = "/work/home/ac1dyrvmyl/keti"
base_path: str = "/mnt/h/keti"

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
file_path: str = f"{base_path}/project_code/sciv_reproducibility"
trait_info = pd.read_excel(f"{file_path}/simulate/PBMC/journal/cell_type6/data/traits_0.5_50.xlsx")

clusters = "cell_type"
columns = ("latent_umap1", "latent_umap2")

# Draw the color according to method `sciv.pl.scatter` and obtain the color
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

data_path: str = f"{base_path}/topic/result/GSE139369_ELM_sim_6/noise_0/data"
plot_output = f"{base_path}/topic/plot/GSE139369_ELM_sim_6/feat"
file.makedirs(plot_output)

# noinspection DuplicatedCode
trs = sciv.fl.read_h5ad(os.path.join(data_path, f"trs.h5ad"))
need_columns = ['barcodes', 'barcode', 'cell_type', 'clusters', 'latent_umap1', 'latent_umap2', 'latent_tsne1', 'latent_tsne2']
trs = add_trs_anno(trs)
trs.layers["trs"] = trs.X
sciv.ml.association_score(trs, layer="trs_source", axis=0)

trs.layers["sciv_z_score"] = sciv.tl.z_score_marginal(trs.layers["trs_source"], axis=0)[0]

# ['CD4', 'CD8', 'Ery', 'Mono']
trait_cluster_map: dict = dict(zip(trs.var.index, [t.split(",") if len(t.split(",")) > 1 else t for t in trait_info["f_cell_type_map"]]))
trait_cluster2_map: dict = dict(zip(trs.var.index, trait_info["f_cell_type2_map"]))

cell_type_sort = ["B", "CD4", "CD8", "NK", "Mono", "Ery"]

data_path: str = f"{base_path}/topic/comparison_result/sc_variant/scATAC/GSE139369_ELM_sim_6_0"
scavenge_trs = sciv.fl.read_h5ad(os.path.join(data_path, "GSE139369_ELM_sim_6_trs_0.h5ad"))
scavenge_trs = scavenge_trs[:, trait_info["f_trait_code"]]
scavenge_trs.obs.rename_axis("index", inplace=True)
scavenge_trs.obs = pd.merge(scavenge_trs.obs, trs.obs[['clusters', 'latent_umap1', 'latent_umap2', 'latent_tsne1', 'latent_tsne2']], how="left", left_index=True, right_index=True)
scavenge_trs.obs.index = scavenge_trs.obs["barcodes"].astype(str)
scavenge_trs = add_trs_anno(scavenge_trs)

scavenge_trs.layers["scavenge"] = scavenge_trs.X
scavenge_trs.layers["scavenge_z_score"] = sciv.tl.z_score_marginal(scavenge_trs.X, axis=0)[0]
scavenge_trs.layers["gchromvar_z_score"] = sciv.tl.z_score_marginal(scavenge_trs.layers["gchromvar"], axis=0)[0]

trait_list = [
    "CD14+_GD01927, Orrù V. et al",
    "RBC, Wang, Q.S. et al.",
    "CD8+_GD01821, Orrù V. et al",
    "CD4+_GD01640, Orrù V. et al",
    "B_GD01625, Orrù V. et al"
]

score_group_file = f"{base_path}/topic/result/GSE139369_ELM_sim_6/noise_0/data/trs_method_score_group.h5ad"
score_group_data = sciv.fl.read_h5ad(score_group_file)
score_group_data = score_group_data[trs.var.index, ]
score_group_data.obs = pd.merge(score_group_data.obs, trs.var, how="left", left_index=True, right_index=True)

score_group_data_df = sciv.pp.adata_map_df(score_group_data[:, "sciv"], "value")

traits = []

for _tl_ in score_group_data_df['f_trait_label2'].unique():
    _tl_data_ = score_group_data_df[score_group_data_df['f_trait_label'] == _tl_]
    traits.extend(_tl_data_['id_x'].iloc[np.argsort(_tl_data_["value"])[-5:]].tolist())
    del _tl_data_, _tl_

traits.extend(trait_list)
traits = list(set(traits))

_output_: str = f"{plot_output}/cluster"
file.makedirs(_output_)
sciv.ul.fig, sciv.ul.ax = plt.subplots(figsize=(2, 2))
sciv.pl.scatter(
    df=trs.obs,
    x="latent_umap1",
    y="latent_umap2",
    hue=clusters,
    is_text=True,
    size=0.5,
    text_fontsize=5,
    text_lw=0.8,
    start_color_index=0,
    color_step_size=1,
    close=False
)
plt.legend(title='Cell type', fontsize=4, title_fontsize=5, bbox_to_anchor=(1.05, 1), markerscale=5)
sciv.ul.plot_end(x_name="UMAP1", y_name="UMAP2", output=f"{_output_}/atac_umap_text_{clusters}.pdf")

sciv.ul.fig, sciv.ul.ax = plt.subplots(figsize=(2, 2))
sciv.pl.scatter(
    df=trs.obs,
    x="latent_tsne1",
    y="latent_tsne2",
    hue=clusters,
    is_text=True,
    size=0.5,
    text_fontsize=5,
    text_lw=0.8,
    start_color_index=0,
    color_step_size=1,
    close=False
)
plt.legend(title='Cell type', fontsize=4, title_fontsize=5, bbox_to_anchor=(1.05, 1), markerscale=5)
sciv.ul.plot_end(x_name="UMAP1", y_name="UMAP2", output=f"{_output_}/atac_tsne_text_{clusters}.pdf")

trait_label_sort = [
    "B cell",
    "CD4+",
    "CD4+, CD8+",
    "CD4+, CD8dim",
    "Lymphocyte",
    "CD8dim",
    "CD8+",
    "Natural killer",
    "Monocyte",
    "CD14+",
    "Red blood cell"
]

# 获取 trait_label 列
trait_labels = trs.var['f_trait_label']
sort_mapping = {label: i for i, label in enumerate(trait_label_sort)}
sort_values = trait_labels.map(lambda x: sort_mapping.get(x, len(trait_label_sort)))
sorted_indices = sort_values.sort_values().index
trs = trs[:, sorted_indices]

for layer in ["trs", "sciv_z_score"]:
    _output_: str = f"{plot_output}/heatmap/{layer}"
    file.makedirs(_output_)
    # "B", "CD4", "CD8", "NK", "Mono", "Ery"
    _trs_cluster_ = sciv.pp.adata_group(trs, clusters, extra_column="cell_type2", layer=layer, axis=1, method="mean")
    _trs_cluster_ = _trs_cluster_[cell_type_sort, :].copy()
    sciv.ul.fig, sciv.ul.ax = plt.subplots(figsize=(3, 5))
    sciv.pl.heatmap_annotation(
        adata=_trs_cluster_.T,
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
        row_score_name="association_score",
        x_label_rotation=65,
        label_size=9,
        fontsize=9,
        cmap="Oranges",
        row_show_names=True,
        col_show_names=True,
        rasterized=True,
        antialiased=False,
        output=f"{_output_}/heatmap_{layer}_mean.pdf"
    )
    del layer, _output_, _trs_cluster_

for layer in ["gchromvar_z_score", "scavenge_z_score", "gchromvar", "scavenge"]:
    _output_: str = f"{plot_output}/heatmap/{layer}"
    file.makedirs(_output_)
    _trs_cluster_ = sciv.pp.adata_group(scavenge_trs, clusters, extra_column="cell_type2", layer=layer, axis=1)
    _trs_cluster_ = _trs_cluster_[cell_type_sort, trs.var.index].copy()
    sciv.ul.fig, sciv.ul.ax = plt.subplots(figsize=(2.5, 5))
    sciv.pl.heatmap_annotation(
        adata=_trs_cluster_.T,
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
        x_label_rotation=65,
        label_size=9,
        fontsize=9,
        cmap="Oranges",
        col_show_names=True,
        rasterized=True,
        antialiased=False,
        output=f"{_output_}/heatmap_{layer}_mean.pdf"
    )
    del layer, _output_, _trs_cluster_

_output_: str = f"{plot_output}/kde"
file.makedirs(_output_)

sciv.ul.fig, sciv.ul.ax = plt.subplots(figsize=(2, 2))
ax = sciv.pl.kde(trs, layer="trs_source", axis=0, is_legend=False, close=False)
ax.locator_params(axis='x', nbins=6)

for spine in ax.spines.values():
    spine.set_edgecolor('black')

ax.tick_params(axis='x', rotation=65)
sciv.ul.plot_end(title="NPS", output=f"{_output_}/kde_nps.pdf")

sciv.ul.fig, sciv.ul.ax = plt.subplots(figsize=(2, 2))
ax = sciv.pl.kde(trs, layer="trs", axis=0, is_legend=False, close=False)
ax.locator_params(axis='x', nbins=6)

for spine in ax.spines.values():
    spine.set_edgecolor('black')

ax.tick_params(axis='x', rotation=65)
sciv.ul.plot_end(title="TRS", output=f"{_output_}/kde_trs.pdf")

sciv.ul.fig, sciv.ul.ax = plt.subplots(figsize=(2, 2))
sciv.pl.kde(trs, layer="trs_source", axis=0, title="NPS", output=f"{_output_}/kde_nps_legend.pdf")
sciv.ul.fig, sciv.ul.ax = plt.subplots(figsize=(2, 2))
sciv.pl.kde(trs, layer="trs", axis=0, title="TRS", output=f"{_output_}/kde_trs_legend.pdf")

for trait in trait_list:
    _output_: str = f"{plot_output}/box/sciv"
    file.makedirs(_output_)
    _adata_df_ = sciv.pp.adata_map_df(trs[:, trait], column="value", layer="trs")
    sciv.ul.fig, sciv.ul.ax = plt.subplots(figsize=(2.5, 1.5))
    ax = sciv.pl.box(
        _adata_df_,
        x=clusters,
        y="value",
        rotation=0,
        line_width=0.3,
        whis=1000,
        is_sort=False,
        close=False
    )

    for spine in ax.spines.values():
        spine.set_visible(True)
        spine.set_color('#333333')

    ax.yaxis.grid(True, linestyle='--', alpha=0.9)
    ax.set_axisbelow(True)
    sciv.ul.plot_end(x_name="Cell type", y_name="TRS", title=trait, output=f"{_output_}/{trait}_trs_box.pdf")

    _output_: str = f"{plot_output}/pie/sciv"
    file.makedirs(_output_)
    sciv.ul.fig, sciv.ul.ax = plt.subplots(figsize=(2, 2))
    sciv.pl.pie_label(
        df=_adata_df_,
        map_groupby=trait_cluster_map[trait],
        value="value",
        groupby=clusters,
        fontsize=14,
        colors=[
            cell_type_color_map[
                trait_cluster_map[trait] if isinstance(trait_cluster_map[trait], str) else trait_cluster_map[trait][0]
            ],
            "#DDDDDD"
        ],
        close=False
    )
    plt.title(trait, fontsize=9)
    sciv.ul.plot_end(output=f"{_output_}/{trait}_trs_pie.pdf")

    _output_: str = f"{plot_output}/bar_class/sciv"
    file.makedirs(_output_)
    sciv.ul.fig, sciv.ul.ax = plt.subplots(figsize=(1.5, 1.5))
    _adata_tre_df_ = sciv.pp.adata_map_df(trs[:, trait], column="value", layer="tre")
    _adata_df_complete_ = sciv.ul.complete_ratio(df=_adata_tre_df_, value="value", groupby=clusters)
    sciv.pl.bar_class(
        df=_adata_df_complete_,
        title="Enrichment",
        color=(
            cell_type_color_map[
                trait_cluster_map[trait] if isinstance(trait_cluster_map[trait], str) else trait_cluster_map[trait][0]
            ],
            "#d7d7d7"
        ),
        groupby=clusters,
        groupby_sort=cell_type_sort,
        text_left_move=0.15,
        output=f"{_output_}/{trait}_trs_bar_class.pdf",
        **{"edgecolor": 'none', "linewidth": 0}
    )

    _output_: str = f"{plot_output}/scatter_trait/sciv"
    file.makedirs(_output_)
    sciv.ul.fig, sciv.ul.ax = plt.subplots(figsize=(2, 1.5))
    sciv.pl.scatter_element(
        trs,
        element_name=trait,
        coordinates=columns,
        size=1.0,
        layers=["trs"],
        title="TRS",
        bar_title="TRS",
        x_name="UMAP1",
        y_name="UMAP2",
        rasterized=True,
        antialiased=False,
        output=_output_
    )

    for _layer_ in ["gchromvar", "scavenge"]:
        _output_: str = f"{plot_output}/box/{_layer_}"
        file.makedirs(_output_)
        _adata_df_ = sciv.pp.adata_map_df(scavenge_trs[:, trait], column="value", layer=_layer_)
        sciv.ul.fig, sciv.ul.ax = plt.subplots(figsize=(2.5, 1.5))
        ax = sciv.pl.box(
            _adata_df_,
            x=clusters,
            y="value",
            rotation=0,
            line_width=0.3,
            whis=1000,
            is_sort=False,
            close=False
        )

        for spine in ax.spines.values():
            spine.set_visible(True)
            spine.set_color('#333333')

        ax.yaxis.grid(True, linestyle='--', alpha=0.9)
        ax.set_axisbelow(True)
        sciv.ul.plot_end(x_name="Cell type", y_name="Z-score" if _layer_ == "gchromvar" else "TRS",
                         title=trait, output=f"{_output_}/{trait}_trs_box.pdf")

        _output_: str = f"{plot_output}/pie/{_layer_}"
        file.makedirs(_output_)
        sciv.ul.fig, sciv.ul.ax = plt.subplots(figsize=(2, 2))
        sciv.pl.pie_label(
            df=_adata_df_,
            map_groupby=trait_cluster_map[trait],
            value="value",
            groupby=clusters,
            fontsize=14,
            colors=[
                cell_type_color_map[
                    trait_cluster_map[trait] if isinstance(trait_cluster_map[trait], str)
                    else trait_cluster_map[trait][0]
                ],
                "#DDDDDD"
            ],
            close=False
        )
        plt.title(trait, fontsize=9)
        sciv.ul.plot_end(output=f"{_output_}/{trait}_trs_pie.pdf")

        if _layer_ == "scavenge":
            _output_: str = f"{plot_output}/bar_class/{_layer_}"
            file.makedirs(_output_)
            sciv.ul.fig, sciv.ul.ax = plt.subplots(figsize=(1.5, 1.5))
            _adata_en_df_ = sciv.pp.adata_map_df(scavenge_trs[:, trait], column="value", layer="scavenge_enrichment")
            _adata_df_complete_ = sciv.ul.complete_ratio(df=_adata_en_df_, value="value", groupby=clusters)
            sciv.pl.bar_class(
                df=_adata_df_complete_,
                title="Enrichment",
                color=(
                    cell_type_color_map[
                        trait_cluster_map[trait] if isinstance(trait_cluster_map[trait], str) else trait_cluster_map[trait][
                            0]
                    ],
                    "#d7d7d7"
                ),
                groupby=clusters,
                groupby_sort=cell_type_sort,
                text_left_move=0.15,
                output=f"{_output_}/{trait}_trs_bar_class.pdf",
                **{"edgecolor": 'none', "linewidth": 0}
            )

        _output_: str = f"{plot_output}/scatter_trait/{_layer_}"
        file.makedirs(_output_)
        sciv.ul.fig, sciv.ul.ax = plt.subplots(figsize=(2, 1.5))
        sciv.pl.scatter_element(
            scavenge_trs,
            element_name=trait,
            coordinates=columns,
            size=1.0,
            layers=[_layer_],
            title="TRS",
            bar_title="TRS" if _layer_ != "gchromvar" else "Z score",
            x_name="UMAP1",
            y_name="UMAP2",
            start_color_index=0,
            color_step_size=0,
            rasterized=True,
            antialiased=False,
            output=_output_
        )

for trait in trait_list:
    _adata_df_ = sciv.pp.adata_map_df(trs[:, trait], column="value", layer="trs")
    _output_: str = f"{plot_output}/barcode/sciv"
    file.makedirs(_output_)
    sciv.pl.barcode(
        df=_adata_df_,
        groupby=clusters,
        sort_column="value",
        is_ticks=False,
        colors=[
            "#DDDDDD",
            cell_type_color_map[
                trait_cluster_map[trait] if isinstance(trait_cluster_map[trait], str) else trait_cluster_map[trait][0]
            ]
        ],
        ground_true=trait_cluster_map[trait],
        title=trait,
        output=os.path.join(_output_, f"{trait}_score_rank.pdf")
    )

    for _layer_ in ["gchromvar", "scavenge"]:
        _adata_df_ = sciv.pp.adata_map_df(scavenge_trs[:, trait], column="value", layer=_layer_)
        _output_: str = f"{plot_output}/barcode/{_layer_}"
        file.makedirs(_output_)
        sciv.pl.barcode(
            df=_adata_df_,
            groupby=clusters,
            sort_column="value",
            is_ticks=False,
            colors=[
                "#DDDDDD",
                cell_type_color_map[
                    trait_cluster_map[trait] if isinstance(trait_cluster_map[trait], str)
                    else trait_cluster_map[trait][0]
                ]
            ],
            ground_true=trait_cluster_map[trait],
            title=trait,
            output=os.path.join(_output_, f"{trait}_score_rank.pdf")
        )

_trait_: str = trait_list[1]
sciv.ul.fig, sciv.ul.ax = plt.subplots(figsize=(2, 2))
file.makedirs(f"{plot_output}/{_trait_}/scavenge/scavenge_seed_cell")
sciv.pl.scatter(
    sciv.pp.adata_map_df(scavenge_trs[:,_trait_].copy(), column="value", layer="scavenge_seed_cell").sort_values("value"),
    x=columns[0],
    y=columns[1],
    hue="value",
    size=1.0,
    cmap="OrRd",
    title="Seed cells",
    number=True,
    rasterized=True,
    antialiased=False,
    output=f"{plot_output}/{_trait_}/scavenge/scavenge_seed_cell/scavenge_seed_cell.pdf"
)
sciv.ul.fig, sciv.ul.ax = plt.subplots(figsize=(2, 2))
file.makedirs(f"{plot_output}/{_trait_}/sciv/seed_cell_weight")
sciv.pl.scatter(
    sciv.pp.adata_map_df(trs[:,_trait_].copy(), column="value", layer="seed_cell_weight").sort_values("value"),
    x=columns[0],
    y=columns[1],
    hue="value",
    size=1.0,
    cmap="OrRd",
    title="Seed cells",
    number=True,
    rasterized=True,
    antialiased=False,
    output=f"{plot_output}/{_trait_}/sciv/seed_cell_weight/sciv_seed_cell_weight.pdf"
)

trs_layers = [
    "cell_type_weight",
    "init_trs_ncw",
    "seed_cell_weight",
    "tre",
    "trs"
]

for layer in trs_layers:
    _adata_df_ = sciv.pp.adata_map_df(trs[:,_trait_], column="value", layer=layer)
    _output_: str = f"{plot_output}/{_trait_}/sciv/{layer}"
    file.makedirs(_output_)

    if layer.startswith("tre"):
        sciv.ul.fig, sciv.ul.ax = plt.subplots(figsize=(2, 2))
        sciv.pl.scatter_element(
            trs,
            element_name=_trait_,
            coordinates=columns,
            number=False,
            size=1.0,
            layers=[layer],
            x_name="UMAP1",
            y_name="UMAP2",
            bar_title="TRS",
            title="Enrichment",
            start_color_index=0,
            color_step_size=0,
            type_colors=(
                "#c7c7c7",
                cell_type_color_map[
                    trait_cluster_map[_trait_] if isinstance(trait_cluster_map[_trait_], str)
                    else trait_cluster_map[_trait_][0]
                ]
            ),
            rasterized=True,
            antialiased=False,
            legend={1: "Enrichment", 0: "Conservative"},
            output=_output_
        )

        sciv.ul.fig, sciv.ul.ax = plt.subplots(figsize=(1.5, 1.5))
        _adata_en_df_ = sciv.pp.adata_map_df(trs[:, _trait_], column="value", layer="tre")
        _adata_df_complete_ = sciv.ul.complete_ratio(df=_adata_en_df_, value="value", groupby=clusters)
        sciv.pl.bar_class(
            df=_adata_df_complete_,
            title="Enrichment",
            color=(
                cell_type_color_map[
                    trait_cluster_map[_trait_] if isinstance(trait_cluster_map[_trait_], str)
                    else trait_cluster_map[_trait_][0]
                ],
                "#d7d7d7"
            ),
            groupby=clusters,
            groupby_sort=cell_type_sort,
            text_left_move=0.15,
            output=f"{_output_}/{_trait_}_trs_bar_class.pdf",
            **{"edgecolor": 'none', "linewidth": 0}
        )

    else:
        sciv.ul.fig, sciv.ul.ax = plt.subplots(figsize=(2, 2))
        sciv.pl.scatter_element(
            trs,
            element_name=_trait_,
            coordinates=columns,
            size=1.0,
            layers=[layer],
            x_name="UMAP1",
            y_name="UMAP2",
            title="TRS",
            bar_title="TRS",
            start_color_index=0,
            color_step_size=0,
            rasterized=True,
            antialiased=False,
            output=_output_
        )

        sciv.ul.fig, sciv.ul.ax = plt.subplots(figsize=(2, 2))
        sciv.pl.pie_label(
            df=_adata_df_,
            map_groupby=trait_cluster_map[_trait_],
            value="value",
            groupby=clusters,
            fontsize=14,
            colors=[
                cell_type_color_map[
                    trait_cluster_map[_trait_] if isinstance(trait_cluster_map[_trait_], str)
                    else trait_cluster_map[_trait_][0]
                ],
                "#DDDDDD"
            ],
            close=False
        )
        plt.title(_trait_, fontsize=9)
        sciv.ul.plot_end(output=f"{_output_}/{_trait_}_trs_pie.pdf")

    sciv.ul.fig, sciv.ul.ax = plt.subplots(figsize=(2.5, 1.5))
    ax = sciv.pl.box(
        _adata_df_,
        x=clusters,
        y="value",
        rotation=0,
        line_width=0.3,
        whis=1000,
        is_sort=False,
        close=False
    )

    for spine in ax.spines.values():
        spine.set_visible(True)
        spine.set_color('#333333')

    ax.yaxis.grid(True, linestyle='--', alpha=0.9)
    ax.set_axisbelow(True)
    sciv.ul.plot_end(x_name="Cell type", y_name="TRS", title=_trait_, output=f"{_output_}/{_trait_}_trs_box.pdf")

scavenge_trs_layers = [
    "gchromvar",
    "scavenge",
    "scavenge_enrichment",
    "scavenge_seed_cell"
]

for layer in scavenge_trs_layers:
    _adata_df_ = sciv.pp.adata_map_df(scavenge_trs[:, _trait_], column="value", layer=layer)
    _output_: str = f"{plot_output}/{_trait_}/scavenge/{layer}"
    file.makedirs(_output_)

    if layer.startswith("scavenge_en"):
        sciv.ul.fig, sciv.ul.ax = plt.subplots(figsize=(2, 2))
        sciv.pl.scatter_element(
            scavenge_trs,
            element_name=_trait_,
            coordinates=columns,
            number=False,
            size=1.0,
            layers=[layer],
            bar_title="TRS" if layer != "gchromvar" else "Z score",
            title="Enrichment",
            start_color_index=0,
            color_step_size=0,
            type_colors=(
                "#c7c7c7",
                cell_type_color_map[
                    trait_cluster_map[_trait_] if isinstance(trait_cluster_map[_trait_], str)
                    else trait_cluster_map[_trait_][0]
                ]
            ),
            x_name="UMAP1",
            y_name="UMAP2",
            legend={1: "Enrichment", 0: "Conservative"},
            output=_output_
        )

        sciv.ul.fig, sciv.ul.ax = plt.subplots(figsize=(1.5, 1.5))
        _adata_en_df_ = sciv.pp.adata_map_df(scavenge_trs[:, _trait_], column="value", layer="scavenge_enrichment")
        _adata_df_complete_ = sciv.ul.complete_ratio(df=_adata_en_df_, value="value", groupby=clusters)
        print(_adata_df_complete_)
        sciv.pl.bar_class(
            df=_adata_df_complete_,
            title="Enrichment",
            color=(
                cell_type_color_map[
                    trait_cluster_map[_trait_] if isinstance(trait_cluster_map[_trait_], str)
                    else trait_cluster_map[_trait_][0]
                ],
                "#d7d7d7"
            ),
            groupby=clusters,
            groupby_sort=cell_type_sort,
            text_left_move=0.15,
            output=f"{_output_}/{_trait_}_trs_bar_class.pdf",
            **{"edgecolor": 'none', "linewidth": 0}
        )

    else:
        sciv.ul.fig, sciv.ul.ax = plt.subplots(figsize=(2, 2))
        sciv.pl.scatter_element(
            scavenge_trs,
            element_name=_trait_,
            coordinates=columns,
            size=1.0,
            layers=[layer],
            x_name="UMAP1",
            y_name="UMAP2",
            bar_title="TRS" if layer != "gchromvar" else "Z score",
            title="TRS" if layer != "gchromvar" else "Z score",
            rasterized=True,
            antialiased=False,
            output=_output_
        )

        sciv.ul.fig, sciv.ul.ax = plt.subplots(figsize=(2, 2))
        sciv.pl.pie_label(
            df=_adata_df_,
            map_groupby=trait_cluster_map[_trait_],
            value="value",
            groupby=clusters,
            fontsize=14,
            colors=[
                cell_type_color_map[
                    trait_cluster_map[_trait_] if isinstance(trait_cluster_map[_trait_], str)
                    else trait_cluster_map[_trait_][0]
                ],
                "#DDDDDD"
            ],
            close=False
        )
        plt.title(_trait_, fontsize=9)
        sciv.ul.plot_end(output=f"{_output_}/{_trait_}_trs_pie.pdf")

    sciv.ul.fig, sciv.ul.ax = plt.subplots(figsize=(2.5, 1.5))
    ax = sciv.pl.box(
        _adata_df_,
        x=clusters,
        y="value",
        rotation=0,
        line_width=0.3,
        whis=1000,
        is_sort=False,
        close=False
    )

    for spine in ax.spines.values():
        spine.set_visible(True)
        spine.set_color('#333333')

    ax.yaxis.grid(True, linestyle='--', alpha=0.9)
    ax.set_axisbelow(True)
    sciv.ul.plot_end(x_name="Cell type", y_name="TRS", title=_trait_, output=f"{_output_}/{_trait_}_trs_box.pdf")

del _trait_

data_path: str = f"{base_path}/topic/result/GSE139369_ELM_sim_6/noise_0/data"
cc_data = sciv.fl.read_h5ad(os.path.join(data_path, "cc_data.h5ad"))

_output_: str = f"{plot_output}/graph"
file.makedirs(_output_)

plt.tight_layout()
plt.subplots_adjust(left=0.1, right=0.9, top=0.9, bottom=0.1)

for i in range(5):
    sciv.ul.fig, sciv.ul.ax = plt.subplots(figsize=(2, 2))
    sciv.pl.communities_graph(
        adata=cc_data,
        title="SM-kNN",
        node_size=1,
        groupby=clusters,
        labels=cc_data.obs[clusters],
        start_color_index=0,
        color_step_size=1,
        output=f"{_output_}/cc_weight_graph_{i}.pdf"
    )
    sciv.ul.fig, sciv.ul.ax = plt.subplots(figsize=(2, 2))
    sciv.pl.communities_graph(
        adata=cc_data,
        layer="cell_mutual_knn",
        title="M-kNN",
        node_size=1,
        groupby=clusters,
        labels=cc_data.obs[clusters],
        start_color_index=0,
        color_step_size=1,
        output=f"{_output_}/cc_graph_{i}.pdf"
    )
