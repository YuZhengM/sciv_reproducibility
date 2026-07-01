# -*- coding: UTF-8 -*-

import os.path

import numpy as np
import pandas as pd
from anndata import AnnData
import sciv
from matplotlib import pyplot as plt

file = sciv.ul.file_method("PBMC")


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
# base_path: str = "/mnt/l/keti"
# base_path: str = "L:/keti"
base_path: str = "/work/home/ac1dyrvmyl/keti"

file_path: str = f"{base_path}/project_code/sciv_reproducibility"
# trait_anno_file: str = f"{file_path}/PBMC/journal/data/traits_0.7_50_False.xlsx"
# trait_info = pd.read_excel(trait_anno_file)
trait_anno_file: str = f"{file_path}/PBMC/journal/data/traits.xlsx"
trait_info = pd.read_excel(trait_anno_file, sheet_name="Loop5")

scavenge_poor_file: str = f"{file_path}/PBMC/journal/data/traits_0.7_50_True_scavenge_poor.xlsx"
scavenge_poor_info = pd.read_excel(scavenge_poor_file)
scavenge_poor_info["id"] = scavenge_poor_info["f_trait_abbr"].astype(str) + ", " + scavenge_poor_info["f_author"].astype(str)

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

data_path: str = f"{base_path}/topic/result/GSE139369/data"
plot_output = f"{base_path}/topic/plot/GSE139369/feat"

trs = sciv.fl.read_h5ad(os.path.join(data_path, "trs.h5ad"))
need_columns = ['barcodes', 'cell_type', 'clusters', 'UMAP1', 'UMAP2', 'latent_umap1', 'latent_umap2', 'latent_tsne1', 'latent_tsne2']
trs = add_trs_anno(trs)
trs.layers["trs"] = trs.X
sciv.ml.association_score(trs, layer="trs_source", axis=0)

# trs.obs.groupby("cell_type").size() / trs.shape[0]
# cell_type
# 01_HSC            0.046709
# 02_Early.Eryth    0.052860
# 03_Late.Eryth     0.003267
# 04_Early.Baso     0.018141
# 05_CMP.LMPP       0.079412
# 06_CLP.1          0.022277
# 07_GMP            0.050879
# 08_GMP.Neut       0.039723
# 09_pDC            0.020088
# 10_cDC            0.007437
# 11_CD14.Mono.1    0.067770
# 12_CD14.Mono.2    0.106728
# 13_Unk            0.003058
# 14_Unk            0.000626
# 15_CLP.2          0.025509
# 16_Pre.B          0.026691
# 17_B              0.058699
# 18_Plasma         0.003163
# 19_CD8.N          0.023459
# 20_CD4.N1         0.065093
# 21_CD4.N2         0.056023
# 22_CD4.M          0.108883
# 23_CD8.EM         0.018211
# 24_CD8.CM         0.056683
# 25_NK             0.031904
# 26_Unk            0.006707
# dtype: float64

trait_cluster_map: dict = dict(zip(trs.var.index, [t.split(",") if len(t.split(",")) > 1 else t for t in trait_info["f_cell_type_map"]]))

cell_type_sort = ['01_HSC', '02_Early.Eryth', '03_Late.Eryth', '04_Early.Baso', '05_CMP.LMPP', '07_GMP',
                  '08_GMP.Neut', '10_cDC', '11_CD14.Mono.1', '12_CD14.Mono.2', '14_Unk', '13_Unk', '06_CLP.1',
                  '15_CLP.2', '09_pDC', '16_Pre.B', '17_B', '18_Plasma', '20_CD4.N1', '21_CD4.N2', '22_CD4.M',
                  '19_CD8.N', '23_CD8.EM', '24_CD8.CM', '25_NK', '26_Unk']

trait_label_sort = ['Red blood cell', 'Granulocyte', 'White blood cell', 'CD14+', 'Monocyte',
                    'Plasmacytoid Dendritic cell', 'B cell', 'CD4+', 'CD4+, CD8+', 'Lymphocyte', 'CD8+',
                    'Natural killer']

scavenge_data_path = f"{base_path}/topic/comparison_result/sc_variant/scATAC/GSE139369"
scavenge_trs = sciv.fl.read_h5ad(os.path.join(scavenge_data_path, "GSE139369_trs.h5ad"))
scavenge_trs = scavenge_trs[:, trait_info["f_trait_code"]]
# scavenge_trs.obs.columns = ['sample_id', 'barcodes', 'cell_type', 'sample', 'umap_x', 'umap_y', 'tsse', 'index', 'cell_type_index']
scavenge_trs.obs.rename_axis("index", inplace=True)
scavenge_trs.obs = pd.merge(scavenge_trs.obs, trs.obs[
    ['clusters', 'UMAP1', 'UMAP2', 'latent_umap1', 'latent_umap2', 'latent_tsne1', 'latent_tsne2']
], how="left", left_index=True, right_index=True)
scavenge_trs.obs["barcodes"] = scavenge_trs.obs["f_barcodes"].astype(str)
scavenge_trs.obs["cell_type"] = scavenge_trs.obs["f_cell_type"].astype(str)
scavenge_trs.obs.index = scavenge_trs.obs["barcodes"].astype(str)
scavenge_trs = add_trs_anno(scavenge_trs)

# Remove traits where the TRS results obtained from the removal method are all zero
trs_no_0_index = (trs.X.sum(axis=0) != 0) & (scavenge_trs.X.sum(axis=0) != 0)

trs = trs[:, trs_no_0_index]
df_trait = trs.var.copy()
df_trait["f_trait_label"] = pd.Categorical(df_trait["f_trait_label"], categories=trait_label_sort, ordered=True)
# df_trait_sort = df_trait.sort_values(by=["f_trait_label", "association_score"])
df_trait_sort = df_trait

scavenge_trs = scavenge_trs[:, trs_no_0_index]
scavenge_poor_info = scavenge_poor_info[scavenge_poor_info["id"].isin(trs.var.index)]

traits = scavenge_poor_info["id"].tolist()

score_group_file = f"{base_path}/topic/result/GSE139369/data/trs_method_score_group.h5ad"
score_group_data = sciv.fl.read_h5ad(score_group_file)
score_group_data = score_group_data[trs.var.index, ]
score_group_data.obs = pd.merge(score_group_data.obs, trs.var, how="left", left_index=True, right_index=True)

score_group_data_df = sciv.pp.adata_map_df(score_group_data[:, "sciv"], "value")

for _tl_ in score_group_data_df['f_trait_label'].unique():
    _tl_data_ = score_group_data_df[score_group_data_df['f_trait_label'] == _tl_]
    traits.extend(_tl_data_['id_x'].iloc[np.argsort(_tl_data_["value"])[-3:]].tolist())
    del _tl_data_, _tl_

traits = list(set(traits))

_output_: str = f"{plot_output}/cluster"
file.makedirs(_output_)
sciv.ul.fig, sciv.ul.ax = plt.subplots(figsize=(2, 2))
fig, ax = sciv.pl.scatter(
    df=trs.obs,
    x=columns[0],
    y=columns[1],
    hue=clusters,
    is_text=True,
    size=0.5,
    text_fontsize=2,
    text_lw=0.3,
    type_colors=type_colors,
    close=False
)
plt.legend(title='cell type', fontsize=4, title_fontsize=5, bbox_to_anchor=(1.05, 1), loc='upper left')
sciv.ul.plot_end(fig, x_name="UMAP1", y_name="UMAP2", output=f"{_output_}/atac_umap_text_{clusters}.pdf")

layer = "trs"
_output_: str = f"{plot_output}/heatmap/{layer}"
file.makedirs(_output_)
_trs_cluster_ = sciv.pp.adata_group(trs, clusters, layer=layer, axis=1, method="mean")
_trs_cluster_ = _trs_cluster_[cell_type_sort, :][:, df_trait_sort.index].copy()
sciv.ul.fig, sciv.ul.ax = plt.subplots(figsize=(5, 4))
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
    row_split=_trs_cluster_.var["f_trait_label"],
    row_split_order=_trs_cluster_.var["f_trait_label"].unique().tolist(),
    row_split_gap=0.6,
    category_height=1.5,
    # row_names="names",
    # cluster_method="median",
    # cluster_metric="euclidean",
    # row_cluster=True,
    # col_cluster=True,
    # cmap="viridis",
    cmap="Oranges",
    x_label_rotation=65,
    # y_label_rotation=0,
    # row_show_names=True,
    col_show_names=True,
    output=f"{_output_}/heatmap_{layer}_mean.pdf"
)

del layer, _output_, _trs_cluster_

scavenge_trs.layers["scavenge"] = scavenge_trs.X
scavenge_trs.layers["scavenge_z_score"] = sciv.tl.z_score_marginal(scavenge_trs.X, axis=0)[0]
scavenge_trs.layers["gchromvar_z_score"] = sciv.tl.z_score_marginal(scavenge_trs.layers["gchromvar"], axis=0)[0]

for layer in ["gchromvar_z_score", "scavenge_z_score", "gchromvar", "scavenge"]:
    _output_: str = f"{plot_output}/heatmap/{layer}"
    file.makedirs(_output_)
    _trs_cluster_ = sciv.pp.adata_group(scavenge_trs, clusters, layer=layer, axis=1, method="mean")
    _trs_cluster_ = _trs_cluster_[cell_type_sort, :][:, df_trait_sort.index].copy()
    sciv.ul.fig, sciv.ul.ax = plt.subplots(figsize=(5, 4))
    sciv.pl.heatmap_annotation(
        adata=_trs_cluster_.T,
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
        category_height=1.5,
        cmap="Oranges",
        x_label_rotation=65,
        col_show_names=True,
        output=f"{_output_}/heatmap_{layer}_mean.pdf"
    )

    del layer, _output_, _trs_cluster_


"""

"""

_subset_cell_type_list_ = ['20_CD4.N1', '21_CD4.N2', '22_CD4.M', '19_CD8.N', '23_CD8.EM', '24_CD8.CM', '25_NK']
# df_trait_sort.index.tolist()
_subset_trait_list_ = [
    'CD4+_GD01550, Orrù V. et al', 'CD4+_GD01296, Orrù V. et al', 'CD4+_GD01446, Orrù V. et al',
    'CD4+_GD01498, Orrù V. et al', 'CD4+_GD01531, Orrù V. et al', 'CD4+_GD01444, Orrù V. et al',
    'CD4+_GD01412, Orrù V. et al', 'CD4+_GD01513, Orrù V. et al', 'CD4+_GD01774, Orrù V. et al',
    'CD4+_GD01775, Orrù V. et al', 'CD4+_GD01640, Orrù V. et al', 'CD4+_GD01476, Orrù V. et al',
    'CD4+_GD01480, Orrù V. et al', 'CD4+_GD01484, Orrù V. et al', 'CD4+_GD01722, Orrù V. et al',
    'CD4+_GD01551, Orrù V. et al', 'CD4+_GD01716, Orrù V. et al', 'CD4+_GD01717, Orrù V. et al',
    'CD4+_GD01549, Orrù V. et al', 'CD4+_GD01715, Orrù V. et al', 'CD4+_GD01723, Orrù V. et al',
    'CD4+_GD01721, Orrù V. et al', 'CD4+CD8+_GD01380, Orrù V. et al', 'CD4+CD8+_GD01374, Orrù V. et al',
    'CD4+CD8+_GD01379, Orrù V. et al', 'CD4+CD8+_GD01319, Orrù V. et al', 'CD4+CD8+_GD01320, Orrù V. et al',
    'CD4+CD8+_GD01321, Orrù V. et al', 'LC_GD01044, Chen MH. et al', 'LP_GD01121, Vuckovic D. et al',
    'LC_GD01120, Vuckovic D. et al', 'LP_PH028, Astle WJ. et al', 'LP_PA00897, Pan-UKB team',
    'LC_FG01810, Longda Jiang. et al', 'LC_GD01045, Chen MH. et al', 'Lym, Kanai, M. et al.', 'Lym, Wang, Q.S. et al.',
    'LC_PA00893, Pan-UKB team', 'LC_PH027, Astle WJ. et al', 'LP_FG01816, Longda Jiang. et al',
    'LC_CA110, Ferreira MA. et al', 'LP_AT694, Roslin Institute. et al', 'LC_AT689, Roslin Institute. et al',
    'LC_GD01047, Chen MH. et al', 'LC_OT270, Kanai M. et al', 'Lym, Orrù V. et al', 'CD8+_GD01821, Orrù V. et al',
    'CD8+_GD01822, Orrù V. et al', 'CD8+_GD01226, Orrù V. et al', 'CD8+_GD01700, Orrù V. et al',
    'CD8+_GD01434, Orrù V. et al', 'CD8+_GD01390, Orrù V. et al',
    'CD8+_GD01337, Orrù V. et al', 'CD8+_GD01302, Orrù V. et al',
    'NK_GD01664, Orrù V. et al', 'NK_GD01644, Orrù V. et al', 'NK_GD01469, Orrù V. et al',
    'NK_GD01471, Orrù V. et al', 'NK_GD01406, Orrù V. et al'
]

layer = "trs"
_output_: str = f"{plot_output}/heatmap_subset/{layer}"
file.makedirs(_output_)
_trs_cluster_ = sciv.pp.adata_group(trs, clusters, layer=layer, axis=1, method="mean")
_trs_cluster_ = _trs_cluster_[:, _trs_cluster_.var["f_trait_label"].isin(["CD4+", "CD4+, CD8+", "Lymphocyte", "CD8+", "Natural killer"])].copy()
# _trs_cluster_ = _trs_cluster_[cell_type_sort, :][:, _subset_trait_list_].copy()
_trs_cluster_ = _trs_cluster_[_subset_cell_type_list_, :].copy()

sciv.ul.fig, sciv.ul.ax = plt.subplots(figsize=(1.8, 2))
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
    row_split=_trs_cluster_.var["f_trait_label"],
    row_split_order=_trs_cluster_.var["f_trait_label"].unique().tolist(),
    row_split_gap=0.6,
    category_height=1.5,
    cmap="Oranges",
    col_show_names=True,
    output=f"{_output_}/heatmap_{layer}_mean.pdf"
)

del layer, _output_, _trs_cluster_

for layer in ["gchromvar_z_score", "scavenge_z_score", "gchromvar", "scavenge"]:
    _output_: str = f"{plot_output}/heatmap_subset/{layer}"
    file.makedirs(_output_)
    _trs_cluster_ = sciv.pp.adata_group(scavenge_trs, clusters, layer=layer, axis=1, method="mean")
    _trs_cluster_ = _trs_cluster_[:, _trs_cluster_.var["f_trait_label"].isin(["CD4+", "CD4+, CD8+", "Lymphocyte", "CD8+", "Natural killer"])].copy()
    # _trs_cluster_ = _trs_cluster_[cell_type_sort, :][:, _subset_trait_list_].copy()
    _trs_cluster_ = _trs_cluster_[_subset_cell_type_list_, :].copy()
    sciv.ul.fig, sciv.ul.ax = plt.subplots(figsize=(1.4, 2))
    sciv.pl.heatmap_annotation(
        adata=_trs_cluster_.T,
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
        category_height=1.5,
        cmap="Oranges",
        col_show_names=True,
        output=f"{_output_}/heatmap_{layer}_mean.pdf"
    )

    del layer, _output_, _trs_cluster_

"""

"""

for trait in traits:
    _layer_ = "trs"
    _output_: str = f"{plot_output}/{trait}/sciv"
    file.makedirs(_output_)
    _adata_df_ = sciv.pp.adata_map_df(trs[:, trait], column="value", layer=_layer_)
    sciv.ul.fig, sciv.ul.ax = plt.subplots(figsize=(8, 2.5))
    fig, ax = sciv.pl.box(
        _adata_df_,
        x=clusters,
        y="value",
        rotation=65,
        line_width=0.3,
        order_names=cell_type_sort,
        whis=1000,
        is_sort=False,
        close=False
    )

    for spine in ax.spines.values():
        spine.set_visible(True)
        spine.set_color('#333333')

    ax.yaxis.grid(True, linestyle='--', alpha=0.9)
    ax.set_axisbelow(True)
    sciv.ul.plot_end(fig, x_name="Cell type", y_name="TRS", title=trait, output=f"{_output_}/{trait}_trs_box.pdf")

    _adata_df_ = sciv.pp.adata_map_df(trs[:, trait], column="value", layer="tre")
    _adata_df_complete_ = sciv.ul.complete_ratio(df=_adata_df_, value="value", extra_columns=['color'], groupby=clusters)
    _adata_df_complete_ = _adata_df_complete_[_adata_df_complete_["value"] == 1].copy()
    _adata_df_complete_ = _adata_df_complete_.sort_values(["value"], ascending=False)
    sciv.ul.fig, sciv.ul.ax = plt.subplots(figsize=(4, 4), subplot_kw={'projection': 'polar'})
    sciv.pl.radar(
        ax_x=_adata_df_complete_[clusters].tolist(),
        ax_y=_adata_df_complete_["value"].tolist(),
        title=f"Enrichment {trait}",
        center_text=trait,
        y_limit=(-1, 1),
        rotation=0,
        colors=_adata_df_complete_['color'],
        output=f"{_output_}/{trait}_trs_radar_enrichment.pdf"
    )

    for _layer_ in ["gchromvar", "scavenge"]:
        _output_: str = f"{plot_output}/{trait}/{_layer_}"
        file.makedirs(_output_)
        _adata_df_ = sciv.pp.adata_map_df(scavenge_trs[:, trait], column="value", layer=_layer_)
        sciv.ul.fig, sciv.ul.ax = plt.subplots(figsize=(8, 2.5))
        fig, ax = sciv.pl.box(
            _adata_df_,
            x=clusters,
            y="value",
            rotation=65,
            line_width=0.3,
            order_names=cell_type_sort,
            whis=1000,
            is_sort=False,
            close=False
        )

        for spine in ax.spines.values():
            spine.set_visible(True)
            spine.set_color('#333333')

        ax.yaxis.grid(True, linestyle='--', alpha=0.9)
        ax.set_axisbelow(True)
        sciv.ul.plot_end(fig, x_name="Cell type", y_name="TRS", title=trait, output=f"{_output_}/{trait}_trs_box.pdf")

    _adata_df_ = sciv.pp.adata_map_df(scavenge_trs[:, trait], column="value", layer="scavenge_enrichment")
    _adata_df_complete_ = sciv.ul.complete_ratio(df=_adata_df_, value="value", extra_columns=['color'], groupby=clusters)
    _adata_df_complete_ = _adata_df_complete_[_adata_df_complete_["value"] == 1].copy()
    _adata_df_complete_ = _adata_df_complete_.sort_values(["value"], ascending=False)
    sciv.ul.fig, sciv.ul.ax = plt.subplots(figsize=(4, 4), subplot_kw={'projection': 'polar'})
    sciv.pl.radar(
        ax_x=_adata_df_complete_[clusters].tolist(),
        ax_y=_adata_df_complete_["value"].tolist(),
        title=f"Enrichment {trait}",
        center_text=trait,
        y_limit=(-1, 1),
        rotation=0,
        colors=_adata_df_complete_['color'],
        output=f"{_output_}/{trait}_trs_radar_enrichment.pdf"
    )

for trait in traits:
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
        output=os.path.join(_output_, f"{trait}_score_rank.pdf")
    )

    sciv.ul.fig, sciv.ul.ax = plt.subplots(figsize=(4, 3))
    sciv.pl.scatter_element(
        trs,
        element_name=trait,
        coordinates=columns,
        size=1,
        layers=[_layer_],
        title="TRS",
        bar_title="TRS" if _layer_ == "scavenge" else "Z score",
        x_name="UMAP1",
        y_name="UMAP2",
        output=_output_
    )

    del _adata_df_

    for _layer_ in ["gchromvar", "scavenge"]:
        _output_: str = f"{plot_output}/{trait}/{_layer_}"
        file.makedirs(_output_)
        _adata_df_ = sciv.pp.adata_map_df(scavenge_trs, column="value", layer=_layer_)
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
            output=os.path.join(_output_, f"{trait}_score_rank.pdf")
        )

        sciv.ul.fig, sciv.ul.ax = plt.subplots(figsize=(4, 3))
        sciv.pl.scatter_element(
            scavenge_trs,
            element_name=trait,
            coordinates=columns,
            size=1,
            layers=[_layer_],
            title="TRS",
            bar_title="TRS" if _layer_ == "scavenge" else "Z score",
            x_name="UMAP1",
            y_name="UMAP2",
            output=_output_
        )

        del _adata_df_

for _trait_, _color_ in {
    "CD4+_GD01774, Orrù V. et al": "#EB9C23",
    "CD8+_GD01822, Orrù V. et al": "#DF6047",
    "NK_GD01469, Orrù V. et al": "#2FA2AF"
}.items():
    _layer_ = "trs"
    _output_: str = f"{plot_output}/{_trait_}/sciv"
    file.makedirs(_output_)
    _adata_df_ = sciv.pp.adata_map_df(trs, column="value", layer=_layer_)
    sciv.ul.fig, sciv.ul.ax = plt.subplots(figsize=(2, 2))
    sciv.pl.pie_label(
        df=_adata_df_,
        map_groupby=trait_cluster_map[_trait_],
        value="value",
        groupby=clusters,
        fontsize=15,
        colors=[_color_, "#DDDDDD"],
        output=f"{_output_}/{_trait_}_trs_pie.pdf"
    )
    sciv.pl.barcode(
        df=_adata_df_,
        groupby=clusters,
        sort_column="value",
        is_ticks=False,
        ground_true=trait_cluster_map[_trait_],
        colors=["#DDDDDD", _color_],
        title=_trait_,
        output=os.path.join(_output_, f"{_trait_}_score_rank.pdf")
    )

    del _adata_df_
    for _layer_ in ["gchromvar", "scavenge"]:
        _output_: str = f"{plot_output}/{_trait_}/{_layer_}"
        file.makedirs(_output_)
        _adata_df_ = sciv.pp.adata_map_df(scavenge_trs, column="value", layer=_layer_)
        sciv.ul.fig, sciv.ul.ax = plt.subplots(figsize=(2, 2))
        sciv.pl.pie_label(
            df=_adata_df_,
            map_groupby=trait_cluster_map[_trait_],
            value="value",
            groupby=clusters,
            fontsize=15,
            colors=[_color_, "#DDDDDD"],
            output=f"{_output_}/{_trait_}_trs_pie.pdf"
        )
        sciv.pl.barcode(
            df=_adata_df_,
            groupby=clusters,
            sort_column="value",
            is_ticks=False,
            ground_true=trait_cluster_map[_trait_],
            colors=["#DDDDDD", _color_],
            title=_trait_,
            output=os.path.join(_output_, f"{_trait_}_score_rank.pdf")
        )
        del _adata_df_
