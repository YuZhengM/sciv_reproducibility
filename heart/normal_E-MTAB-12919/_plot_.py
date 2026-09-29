# -*- coding: UTF-8 -*-

import colorsys
import os.path

import numpy as np
import pandas as pd
from PyComplexHeatmap import HeatmapAnnotation, anno_simple, anno_label, ClusterMapPlotter
from anndata import AnnData
import sciv
from matplotlib import pyplot as plt
import matplotlib.colors as mcolors
from pandas import DataFrame

file = sciv.ul.file_method("CAD_E-MTAB-12919")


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


base_path: str = "/public/home/lcq/yuzhengmin/data/keti"
# base_path: str = "/mnt/h/keti"
# base_path: str = "L:/keti"
# base_path: str = "/work/home/ac1dyrvmyl/keti"

file_path: str = f"{base_path}/project_code/sciv_reproducibility"
trait_anno_file: str = f"{file_path}/heart/normal_E-MTAB-12919/data/traits.xlsx"
trait_info = pd.read_excel(trait_anno_file, sheet_name="result")
trait_info.index = trait_info["f_trait_abbr"].astype(str) + ", " + trait_info["f_author"].astype(str)

clusters = "cell_type"
columns = ("UMAP1", "UMAP2")

cell_type_color_map = {
    'Ventricular Cardiomyocyte': '#bf6161',
    'Atrial Cardiomyocyte': '#bf61b8',
    'Fibroblast': '#6e61bf',
    'Adipocyte': '#61afbf',
    'Myeloid': '#61bf77',
    'Endothelial cell': '#a1bf61',
    'Neural cell': '#bf8761',
    'Lymphatic Endothelial cell': '#bfb161',
    'Mural cell': '#9961bf',
    'Lymphoid': '#6185bf',
    'Mast cell': '#bf89a9',
    'Mesothelial cell': '#89bfa5',
}

cell_type_sort = [
    "Ventricular Cardiomyocyte",
    "Atrial Cardiomyocyte",
    "Endothelial cell",
    "Mural cell",
    "Lymphatic Endothelial cell",
    "Fibroblast",
    "Adipocyte",
    "Mesothelial cell",
    "Neural cell",
    "Myeloid",
    "Lymphoid",
    "Mast cell"
]

data_path: str = f"{base_path}/topic/result/E-MTAB-12919/data"
plot_output = f"{base_path}/topic/plot/E-MTAB-12919/feat"

trs = sciv.fl.read_h5ad(os.path.join(data_path, "trs_with_cell_type_3d.h5ad"))
need_columns = ["barcodes", "region", "age", "gender", "cell_type", "cell_state", "clusters", "latent_umap1", "latent_umap2"]
trs_filter = add_trs_anno(trs)
trs_filter.var = trs_filter.var[
    ['id', 'pp_sum', 'pp_mean', 'count', 'filename', 'labels', 'seed_cell_count', 'seed_cell_threshold', 'f_trait_id',
     'f_trait_index', 'f_trait_code', 'f_trait_abbr', 'f_trait_label', 'f_trait_name', 'f_trait',
     'f_trait_type', 'f_type', 'f_icd10', 'f_category', 'f_sub_category', 'f_three_category', 'f_source_id',
     'f_source_name', 'f_source_genome', 'f_variant_count', 'f_variant_pp_sum', 'f_hg38_count', 'f_hg38_pp_sum',
     'f_cohort', 'f_author', 'f_popu', 'f_sample_size', 'cell_type', 'rank_index', 'cell_state']
]
sciv.fl.save_h5ad(trs_filter, os.path.join(data_path, "trs_use_result.h5ad"))
# trs_filter = sciv.fl.read_h5ad(os.path.join(data_path, "trs_use_result.h5ad"))
trs_filter.layers["trs"] = trs_filter.X

trait_names = [
    'Ramipril_FG00241, Longda Jiang. et al',
    'Amlodipine_FG00257, Longda Jiang. et al',
    'Aspirin_FG02045, Longda Jiang. et al',
    'Aspirin_PE00589, Pan-UKB team',
    'Thiazide, Pan-UKB team',
    'Bendroflumethiazide_FG00277, Longda Jiang. et al',
    'Bendroflumethiazide_PA01103, Pan-UKB team',
    'Flecainide_FG04449, Longda Jiang. et al',
    'Sotalol_FG04458, Longda Jiang. et al',
    'Fludrocortisone_PE00756, Pan-UKB team',
    'Palmitoleic acid, Wu JH. et al',
    'TG_VLDL, Davyson E. et al',
    'DBP_PE04474, Pan-UKB team',
    'Resistin, Folkersen L. et al',
    'Pulse rate, Ben Elsworth. et al',
    'P duration, Pan-UKB team',
    'Cardioversion, Pan-UKB team',
    'Ablation, Pan-UKB team',
    'Artery_Biopsy, Pan-UKB team',
    "HBP_FG02030, Longda Jiang. et al",
    "HBP_FG03158, Longda Jiang. et al",
    "HBP_GA366, CTGLAB. et al",
    "HBP_MR41561, Ben Elsworth. et al",
    'HTN_RD, Kurki, M.I. et al',
    'Angina_PA01050, Pan-UKB team',
    'IHD_AT623, Roslin Institute. et al',
    'Chronic IHD_PA01004, Pan-UKB team',
    'MI_PA01049, Pan-UKB team',
    'MI_GD03524, Hartiala JA. et al',
    'CAD_PH369, Nelson CP . et al',
    'AVD, Roslin Institute. et al',
    'HVD, Pan-UKB team',
    'PAD_F900742, Kurki MI. et al',
    'VTE, Roslin Institute. et al',
    'DVT, Roslin Institute. et al',
    'HV replaced, Pan-UKB team',
    'SLE_842, Kurki, M.I. et al',
    'Other RA, Pan-UKB team',
    'EGPA_GD00718, Lyons PA. et al',
    'Vasculitis_PE05009, Pan-UKB team',
    'GCA, Pan-UKB team',
    'SSc_F902222, Kurki MI. et al',
    'AID_58, Kurki, M.I. et al',
    'CCA_PE06634, Pan-UKB team',
    'Valve_CM_1155, Kurki, M.I. et al',
    'CP, Pan-UKB team',
    'Allergy, Pan-UKB team',
    'Cardiomyopathy, Kurki, M.I. et al',
    'Brugada syndrome, Barc J. et al',
    'HF & HCM, Kurki, M.I. et al',
    'CES, Mishra A. et al',
    'CVD, Kurki MI. et al'
]

cell_anno = trs_filter.obs.copy()
cell_anno["cell_type"] = pd.Categorical(cell_anno["cell_type"], categories=cell_type_sort, ordered=True)
cell_anno["cell_state"] = cell_anno["cell_state"].astype(str)
cell_anno.sort_values(['cell_type', 'cell_state'], inplace=True)
cell_anno["cell_type__cell_state"] = cell_anno["cell_type"].astype(str) + "__" + cell_anno["cell_state"].astype(str)

categories = cell_anno["cell_type__cell_state"].unique()

def generate_distinct_colors(base_colors, categories_):
    color_dict_ = {}
    l_min, l_max = 0.25, 0.85
    for cell_type, base_hex in base_colors.items():
        cell_type_cells = sorted(
            [c for c in categories_ if c.startswith(cell_type + '__')],
            key=lambda x: x.split('__')[1]
        )
        n = len(cell_type_cells)
        if n == 0:
            continue
        rgb = mcolors.to_rgb(base_hex)
        _, l_base, _ = colorsys.rgb_to_hls(*rgb)
        l_base = max(l_min, min(l_max, l_base))
        l_first = min(l_max, l_base + 0.05)
        for i, cc in enumerate(cell_type_cells):
            if n == 1:
                new_l = l_first
            else:
                new_l = l_first + (i / (n - 1)) * (l_max - l_first)
            rgb = mcolors.to_rgb(base_hex)
            h, _, s = colorsys.rgb_to_hls(*rgb)
            h_shift = (i / max(n, 1)) * 0.1
            new_h = (h + h_shift) % 1.0
            new_s = s * (0.5 + 0.1 * (i / max(n, 1)))
            color_dict_[cc.split('__')[1]] = colorsys.hls_to_rgb(new_h, new_l, new_s)
    return color_dict_

cell_type_base_colors = {
    'Ventricular Cardiomyocyte':  '#e31919', # (心室肌)
    'Atrial Cardiomyocyte':       '#e319d5', # (心房肌)
    'Fibroblast':                 '#3419e3', # (成纤维细胞)
    'Adipocyte':                  '#19c1e3', # (脂肪)
    'Myeloid':                    '#19e348', # (髓系)
    'Endothelial cell':           '#a3e319', # (内皮)
    'Neural cell':                '#e36a19', # (神经)
    'Lymphatic Endothelial cell': '#e3c519', # (淋巴内皮)
    'Mural cell':                 '#9219e3', # (壁细胞)
    'Lymphoid':                   '#1966e3', # (淋巴)
    'Mast cell':                  '#820e54', # (肥大细胞)
    'Mesothelial cell':           '#0e824a'  # (间皮)
}

color_dict = generate_distinct_colors(cell_type_base_colors, categories)

layer = "trs"
_output_: str = f"{plot_output}/heatmap/{layer}"
file.makedirs(_output_)

# DataFrame
trs_filter.var["f_trait_type"] = trs_filter.var["f_trait_type"].astype(str)
trs_filter.var["f_trait_label"] = trs_filter.var["f_trait_label"].astype(str)

for _trait_type_, _trait_type_content_ in {
    "chemical": ['chemical compound', 'indicator', 'therapy'],
    "disease": ['disease'],
    "drug": ['drug']
}.items():
    _trait_type_trs_ = trs_filter[cell_anno.index][:, trs_filter.var["f_type"].isin(_trait_type_content_)].copy()
    df: DataFrame = _trait_type_trs_.T.to_df()
    col_anno: DataFrame = trs_filter.obs.copy()
    plt.subplots(figsize=(3, 4))
    col_ha = HeatmapAnnotation(
        label=anno_label(
            col_anno["cell_type"],
            merge=True,
            extend=True,
            frac=0.2,
            relpos=(0.5, 0),
            colors=cell_type_color_map
        ),
        CellType=anno_simple(
            col_anno["cell_type"],
            colors=cell_type_color_map,
            legend=False,
            text_kws={'fontsize': 8},
            height=1.5
        ),
        CellState=anno_simple(
            col_anno["cell_state"],
            colors=color_dict,
            legend=True,
            height=1.5
        ),
        axis=1,
        verbose=0,
        label_side='right',
        label_kws=dict(color="black", rotation=0, horizontalalignment="left", fontsize=8)
    )
    df_rows = df.apply(lambda x: x.name if x.name in trait_names else None, axis=1)
    df_rows.name = "Selected"
    row_ha_left = HeatmapAnnotation(
        TraitType=anno_simple(
            _trait_type_trs_.var["f_trait_type"],
            cmap="Set2",
            height=1.5
        ),
        TraitLabel=anno_simple(
            _trait_type_trs_.var["f_trait_label"],
            height=1.5
        ),
        axis=0,
        verbose=0
    )
    row_ha_right = HeatmapAnnotation(
        Score=None,
        selected=anno_label(
            df_rows,
            merge=True,
            extend=True,
            frac=0.2,
            relpos=(0, 0.5),
            height=2.5,
            **dict(fontsize=6)
        ),
        axis=0,
        verbose=0
    )
    ClusterMapPlotter(
        data=df,
        top_annotation=col_ha,
        right_annotation=row_ha_right,
        left_annotation=row_ha_left,
        label="TRS",
        xticklabels=False,
        yticklabels=False,
        cmap="Oranges",
        xlabel="Cell",
        ylabel="Trait",
        xlabel_kws=dict(color='black', fontsize=9),
        ylabel_kws=dict(color='black', fontsize=9),
        col_cluster=False,
        row_cluster=False,
        col_dendrogram=False,
        row_dendrogram=False
    )
    plt.savefig(f"{_output_}/heatmap_trs_cell_{_trait_type_}.png", bbox_inches='tight', pad_inches=0.1)
    plt.savefig(f"{_output_}/heatmap_trs_cell_{_trait_type_}.pdf", bbox_inches='tight', pad_inches=0.1)
    plt.close('all')

trait_list: list = [
    'LV mass, Aung N. et al',
    'LVED mass, Schmidt AF. et al',
    'LVSF measurement, Aung N. et al',
    'LVEF measurement, Aung N. et al',
    'HF & HCM, Kurki, M.I. et al',
    'HBP_FG02030, Longda Jiang. et al',
    'HBP_FG03158, Longda Jiang. et al',
    'HBP_GA366, CTGLAB. et al',
    'HBP_MR41561, Ben Elsworth. et al',
    "ACE inhibitor, Pan-UKB team",
    "ARB, Pan-UKB team",
    "Ramipril_FG00241, Longda Jiang. et al",
    "Ramipril_FG03491, Longda Jiang. et al",
    "Ramipril_MR19121, Ben Elsworth. et al",
    "Ramipril_PE00484, Pan-UKB team",
    "Ramipril_PE07149, Pan-UKB team"
]

trs_use = trs_filter[cell_anno.index, trait_list].copy()

trs_cell_type_use = trs_use[trs_use.obs[
    trs_use.obs["cell_type"].isin(["Ventricular Cardiomyocyte", "Atrial Cardiomyocyte", "Endothelial cell", "Lymphatic Endothelial cell"])
].index].copy()

# 将 "Other heart disease" 替换为 "HF & HCM"
trs_cell_type_use.var["f_trait_label"] = trs_cell_type_use.var["f_trait_label"].replace("Other heart disease", "HF & HCM")

# DataFrame
df: DataFrame = trs_cell_type_use.T.to_df()
col_anno: DataFrame = trs_cell_type_use.obs.copy()

plt.subplots(figsize=(2.5, 2.5))

col_ha = HeatmapAnnotation(
    label=anno_label(
        col_anno["cell_type"],
        merge=True,
        extend=True,
        frac=0.2,
        relpos=(0.5, 0),
        colors=cell_type_color_map
    ),
    CellType=anno_simple(
        col_anno["cell_type"],
        colors=cell_type_color_map,
        legend=False,
        text_kws={'fontsize': 8},
        height=1.5
    ),
    CellState=anno_simple(
        col_anno["cell_state"],
        colors=color_dict,
        legend=True,
        height=1.5
    ),
    axis=1,
    verbose=0,
    label_side='right',
    label_kws=dict(color="black", rotation=0, horizontalalignment="left", fontsize=8)
)

df_rows = df.apply(lambda x: x.name if x.name in trait_list else None, axis=1)
df_rows.name = "Selected"

trs_cell_type_use.var["f_trait_type"] = trs_cell_type_use.var["f_trait_type"].astype(str)
trs_cell_type_use.var["f_trait_label"] = trs_cell_type_use.var["f_trait_label"].astype(str)

row_ha_left = HeatmapAnnotation(
    TraitType=anno_simple(
        trs_cell_type_use.var["f_trait_type"],
        cmap="Set2",
        height=1.5
    ),
    TraitLabel=anno_simple(
        trs_cell_type_use.var["f_trait_label"],
        cmap="tab10",
        height=1.5
    ),
    axis=0,
    verbose=0
)

row_ha_right = HeatmapAnnotation(
    Score=None,
    selected=anno_label(
        df_rows,
        merge=True,
        extend=True,
        frac=0.2,
        relpos=(0, 0.5),
        height=2.5,
        **dict(fontsize=6)
    ),
    axis=0,
    verbose=0
)

ClusterMapPlotter(
    data=df,
    top_annotation=col_ha,
    right_annotation=row_ha_right,
    left_annotation=row_ha_left,
    label="TRS",
    xticklabels=False,
    yticklabels=False,
    cmap="Oranges",
    xlabel="Cell",
    ylabel="Trait",
    xlabel_kws=dict(color='black', fontsize=9),
    ylabel_kws=dict(color='black', fontsize=9),
    col_cluster=False,
    row_cluster=False,
    col_dendrogram=False,
    row_dendrogram=False
)

plt.savefig(f"{_output_}/heatmap_trs_cell_use.png", bbox_inches='tight', pad_inches=0.1)
plt.savefig(f"{_output_}/heatmap_trs_cell_use.pdf", bbox_inches='tight', pad_inches=0.1)
plt.close('all')

trait_anno = trs_filter.var.copy()
trs_filter.var = trs_filter.var[["id", "f_trait_id", "f_trait_code"]]

trait_output: str = f"{plot_output}/trait"

trs_diff_cell_state_adata = sciv.pp.adata_group(trs_filter, "cell_state", "cell_type", axis=1, method="mean")

for _trait_id_ in trait_list:
    df = sciv.pp.adata_map_df(trs_diff_cell_state_adata[:, _trait_id_], "value")
    _output_ = f"{trait_output}/violin_cell_type"
    file.makedirs(_output_)
    sciv.ul.fig, sciv.ul.ax = plt.subplots(figsize=(3.5, 1.5))
    sciv.pl.violin_significance(
        df=df,
        value="value",
        groupby="cell_type",
        palette=cell_type_color_map,
        legend=False,
        line_width=0.2,
        marker_size=1.5,
        strip_alpha=0.6,
        strip_line_width=0.2,
        inner_kws={
            'box_width': 7,
            'color': '#000000',
            'linewidth': 0.1,
            'alpha': 0.35
        },
        title=_trait_id_,
        x_name="Cell type",
        y_name="TRS",
        output=f"{_output_}/trs_cell_type_violin_{_trait_id_}.pdf"
    )
    _output_ = f"{trait_output}/manhattan_cell_state"
    file.makedirs(_output_)
    df["cell_type"] = pd.Categorical(df["cell_type"], categories=cell_type_color_map.keys(), ordered=True)
    sciv.ul.fig, sciv.ul.ax = plt.subplots(figsize=(3.5, 1.5))
    ax = sciv.pl.manhattan(
        df=df,
        y="value",
        groupby="cell_type",
        label="cell_state",
        colors=list(cell_type_color_map.values()),
        y_limit=(0, df["value"].values.max() + 0.1),
        size=5,
        close=False
    )
    ax.set_xticklabels(ax.get_xticklabels(), rotation=65, ha='right')
    sciv.ul.plot_end(title=_trait_id_, x_name="Cell state", y_name="Mean TRS", output=f"{_output_}/trs_cell_type_manhattan_{_trait_id_}.pdf")

for _trait_id_ in trait_list:
    df = sciv.pp.adata_map_df(trs_filter[:, _trait_id_], "value")
    _output_ = f"{trait_output}/violin_cell"
    file.makedirs(_output_)
    sciv.ul.fig, sciv.ul.ax = plt.subplots(figsize=(3.5, 1.5))
    sciv.pl.violin_significance(
        df=df,
        value="value",
        groupby="cell_type",
        palette=cell_type_color_map,
        legend=False,
        line_width=0.1,
        marker_size=0.3,
        strip_alpha=0.2,
        strip_line_width=0,
        inner_kws={
            'box_width': 7,
            'color': '#000000',
            'linewidth': 0.1,
            'alpha': 0.35
        },
        title=_trait_id_,
        x_name="Cell type",
        y_name="TRS",
        output=f"{_output_}/trs_cell_type_violin_{_trait_id_}.pdf"
    )
    _trait_cell_type_ = trait_anno[trait_anno.index == _trait_id_]["cell_type"].values[0]
    df_cell_type = df[df["cell_type"] == _trait_cell_type_]
    df_cell_type["cell_state"] = df_cell_type["cell_state"].astype(str)
    sciv.ul.fig, sciv.ul.ax = plt.subplots(figsize=(3.5 if _trait_cell_type_ == "Endothelial cell" else 2, 1.5))
    ax = sciv.pl.violin_significance(
        df=df_cell_type,
        value="value",
        groupby="cell_state",
        legend=False,
        palette="Set2",
        line_width=0.1,
        marker_size=0.3,
        strip_alpha=0.2,
        strip_line_width=0,
        inner_kws={
            'box_width': 7,
            'color': '#000000',
            'linewidth': 0.1,
            'alpha': 0.35
        },
        title=_trait_id_ + " " + _trait_cell_type_,
        x_name="Cell state",
        y_name="TRS",
        output=f"{_output_}/trs_cell_type_state_violin_{_trait_id_}.pdf"
    )


example_trait_list: list = [
    "HF & HCM, Kurki, M.I. et al",
    "Ramipril_FG03491, Longda Jiang. et al"
]

archr_path: str = f"{base_path}/topic/comparison_result/scATAC/E-MTAB-12919/ArchR"
tf_activity = sciv.fl.read_h5ad(f"{archr_path}/E-MTAB-12919_tf_activity_matrix_archr.h5ad")
gene_activity = sciv.fl.read_h5ad(f"{archr_path}/E-MTAB-12919_gene_activity_matrix_archr.h5ad")

tf_activity.var["tf_name"] = tf_activity.var["name"].str.split("_", expand=True)[0].astype(str)
tf_activity.var.index = tf_activity.var["tf_name"].astype(str)
tf_activity.var.rename_axis("index", inplace=True)

_output_ = f"{plot_output}/element"
file.makedirs(_output_)

_trait_ = "Ramipril_FG03491, Longda Jiang. et al"
sciv.ul.log().info(f"Start {_trait_}, TF...")
trait_trs = trs_filter[tf_activity.obs.index, _trait_]
trait_trs_value = sciv.ul.to_dense(trait_trs.X, is_array=True).ravel()
trait_trs.obs["value"] = trait_trs_value
trait_trs = trait_trs[trait_trs.obs.sort_values("value", ascending=False).index]

tf_activity_sort = tf_activity[trait_trs.obs.index]
tf_corr, _ = sciv.tl.pearsonr(trait_trs.obs["value"].values, tf_activity_sort.layers["impute"], axis=0)

tf_activity_sort.var["tf_corr"] = tf_corr
tf_anno = tf_activity_sort.var.copy()
tf_anno.sort_values("tf_corr", ascending=False, inplace=True)
tf_selected_data = tf_anno[(tf_anno["tf_corr"] >= 0.5) | (tf_anno["tf_corr"] <= -0.5)]
print(tf_selected_data["tf_name"].values.size) # 83

tf_selected_list = pd.concat([tf_anno.head(10), tf_anno.tail(10)])["tf_name"].values.tolist()
print(tf_selected_list)

"""
>>> tf_selected_list
['SOX9', 'SOX4', 'SOX13', 'SOX12', 'SOX5', 'SOX6', 'SOX30', 'SOX11', 'SOX15', 'SOX7', 'HOXB1', 'ASCL1', 'NEUROD6',
 'NEUROD4', 'NEUROG3', 'MSC', 'ASCL2', 'NHLH2', 'TFAP4', 'MAFA']
>>> 
"""

ramipril_tf_data = pd.read_table(f"{data_path}/variant/ramipril_tf_enrichment.txt")

"""
>>> ramipril_tf_data["name"].unique().size
451
>>> 
"""

ramipril_inter_tf = list(set(tf_selected_data["tf_name"].values).intersection(ramipril_tf_data["name"].values))
ramipril_inter_tf.sort()
print(ramipril_inter_tf)

"""
>>> len(ramipril_inter_tf)
37
>>> ramipril_inter_tf
['BARX1', 'BARX2', 'CTCF', 'FOXA3', 'FOXD1', 'FOXE3', 'FOXF1', 'FOXI2', 'FOXJ2', 'FOXM1', 'FOXN3', 'FOXO1', 'FOXO3',
 'FOXP1', 'FOXP2', 'FOXP4', 'FOXQ1', 'KLF1', 'LEF1', 'MEOX2', 'NHLH2', 'ONECUT3', 'SOX11', 'SOX13', 'SOX15', 'SOX17',
 'SOX2', 'SOX21', 'SOX3', 'SOX30', 'SOX4', 'SOX5', 'SOX6', 'SOX7', 'SOX9', 'SRY', 'TFAP4']
"""

sciv.pl.bar_correlation(
    df=tf_anno,
    x="tf_name",
    y="tf_corr",
    label="Pearson correlation",
    text_labels=ramipril_inter_tf,
    y_limit=(tf_corr.min() - 0.1, tf_corr.max() + 0.1),
    title=f"Correlation between TF motif activities and {_trait_} across cells",
    x_name="TF",
    y_name="Pearson correlation",
    output=f"{_output_}/{_trait_}_tf_trs_pearson_correlation.pdf"
)

tf_activity_sort.layers["impute_normalize"] = sciv.tl.z_score_marginal(tf_activity_sort.layers["impute"], axis=0)[0]

sciv.ul.fig, sciv.ul.ax = plt.subplots(figsize=(5, 2.5))
sciv.pl.heatmap_annotation(
    adata=tf_activity_sort[:, tf_selected_data.index].copy().T,
    layer="impute_normalize",
    label="Row Z−Scores, TF activities",
    is_sort=False,
    row_legend=True,
    col_legend=True,
    x_name="Cell",
    y_name="TF",
    col_name="cell_type",
    anno_specific_labels=ramipril_inter_tf,
    row_score_name="tf_corr",
    label_size=9,
    fontsize=9,
    cmap="coolwarm",
    output=f"{_output_}/{_trait_}_cell_tf_activity_pearson_heatmap.pdf"
)

sciv.ul.fig, sciv.ul.ax = plt.subplots(figsize=(2, 2))
sciv.pl.venn_two(
    set1=tf_selected_data["tf_name"].values,
    set2=ramipril_tf_data["name"].values,
    name1="TF with high similarity",
    name2="TF with enriched the trait",
    output=f"{_output_}/{_trait_}_tf_venn.pdf"
)

gene_activity_sort = gene_activity[trait_trs.obs.index]
gene_corr, _ = sciv.tl.pearsonr(trait_trs.obs["value"].values, gene_activity_sort.layers["impute"], axis=0)
gene_activity_sort.var["gene_corr"] = gene_corr
gene_anno = gene_activity_sort.var.copy()
gene_anno["gene_corr"] = gene_corr
gene_anno = gene_anno[~np.isnan(gene_anno["gene_corr"])]
gene_anno.sort_values("gene_corr", ascending=False, inplace=True)
gene_selected_data = gene_anno[(gene_anno["gene_corr"] >= 0.5) | (gene_anno["gene_corr"] <= -0.5)]
print(gene_selected_data["name"].values.size) # 497

gene_selected_list = pd.concat([gene_anno.head(10), gene_anno.tail(10)])["name"].values.tolist()
print(gene_selected_list)

"""
>>> gene_selected_list
['SOX18', 'SOX17', 'TCEA2', 'BTNL9', 'RP1L1', 'SLCO2A1', 'LINC01565', 'MIR8089', 'SHANK3', 'CX3CL1', 'ZNF703',
 'TMEM72-AS1', 'LINC01271', 'PRKAG2-AS1', 'CEBPB-AS1', 'ATP6V1E2', 'CCND2-AS1', 'CEBPB', 'NKD1', 'ZEB2']
>>> 
"""

ramipril_magma_data = sciv.tl.list_magma_gene_by_trait_id("trait_id_12398", "hg38")

"""
>>> ramipril_magma_data["gene"].values
array(['ARHGAP42', 'ATXN2', 'CDKN2B-AS1', 'CEP70', 'CSK', 'CUBN',
       'CYP1A2', 'ENSG00000264545', 'ENSG00000269570', 'ENSG00000280010',
       'ESYT3', 'FAIM', 'FES', 'FURIN', 'GLYAT', 'KCNA2', 'KCNK3',
       'LINC02356', 'LPA', 'LPXN', 'MIR4513', 'MRAS', 'NOS3', 'OR5B12',
       'OR5B2', 'PREP', 'RGL3', 'SH2B3', 'ZFP91', 'ZFP91-CNTF'],
      dtype=object)
>>> ramipril_magma_data["gene"].values.size
30
>>> 
"""

ramipril_inter_gene = set(gene_selected_data["name"].values).intersection(ramipril_magma_data["gene"].values)
print(ramipril_inter_gene)

"""
>>> ramipril_inter_gene
{'KCNA2', 'CYP1A2', 'FURIN', 'NOS3', 'FES'}
"""

gene_selected_list.extend(['KCNA2', 'CYP1A2', 'FURIN', 'NOS3', 'FES'])

sciv.pl.bar_correlation(
    df=gene_anno,
    x="name",
    y="gene_corr",
    label="Pearson correlation",
    text_labels=gene_selected_list,
    y_limit=(gene_anno["gene_corr"].min() - 0.1, gene_anno["gene_corr"].max() + 0.1),
    title=f"Correlation between Gene activities and {_trait_} across cells",
    x_name="Gene",
    y_name="Pearson correlation",
    output=f"{_output_}/{_trait_}_gene_trs_pearson_correlation.pdf"
)

gene_activity_sort_heatmap = gene_activity_sort[:, gene_selected_list].copy()
gene_activity_sort_heatmap = gene_activity_sort_heatmap[:, gene_activity_sort_heatmap.var.sort_values("gene_corr")[::-1].index]
gene_activity_sort_heatmap.layers["impute_normalize"] = sciv.tl.z_score_marginal(gene_activity_sort_heatmap.layers["impute"])[0]

sciv.ul.fig, sciv.ul.ax = plt.subplots(figsize=(5, 3))
sciv.pl.heatmap_annotation(
    adata=gene_activity_sort_heatmap.T,
    layer="impute_normalize",
    label="Row Z-scores, gene activities",
    is_sort=False,
    row_legend=True,
    col_legend=True,
    x_name="Cell",
    y_name="Gene",
    col_name="cell_type",
    col_colors=cell_type_color_map,
    anno_specific_labels=gene_selected_list,
    row_split=gene_selected_data[gene_selected_data["name"].isin(gene_selected_list)]["name"],
    row_split_gap=0.6,
    cluster_method="median",
    cluster_metric="euclidean",
    label_size=9,
    fontsize=9,
    cmap="Oranges",
    output=f"{_output_}/{_trait_}_cell_gene_activity_pearson_heatmap.pdf"
)

sciv.ul.fig, sciv.ul.ax = plt.subplots(figsize=(2, 2))
sciv.pl.venn_two(
    set1=gene_selected_data["name"].values,
    set2=ramipril_magma_data["gene"].values,
    name1="Gene with high similarity",
    name2="Gene with enriched the trait",
    output=f"{_output_}/{_trait_}_gene_venn.pdf"
)


ramipril_gene_variant_map_data = sciv.tl.list_magma_variant_info_data_by_trait_id("trait_id_12398", "hg38")

ramipril_g2v_map = ramipril_gene_variant_map_data[ramipril_gene_variant_map_data["gene"].isin(ramipril_inter_gene)]
ramipril_t2v_map = ramipril_tf_data[ramipril_tf_data["name"].isin(ramipril_inter_tf)]

ramipril_g2v_overlap_map = ramipril_g2v_map[ramipril_g2v_map["rsId"].isin(ramipril_t2v_map["rsId"])]
ramipril_t2v_overlap_map = ramipril_t2v_map[ramipril_t2v_map["rsId"].isin(ramipril_g2v_map["rsId"])]














_trait_ = "HF & HCM, Kurki, M.I. et al"
sciv.ul.log().info(f"Start {_trait_}, TF...")
trait_trs = trs_filter[tf_activity.obs.index, _trait_]
trait_trs_value = sciv.ul.to_dense(trait_trs.X, is_array=True).ravel()
trait_trs.obs["value"] = trait_trs_value
trait_trs = trait_trs[trait_trs.obs.sort_values("value", ascending=False).index]

tf_activity_sort = tf_activity[trait_trs.obs.index]
tf_corr, _ = sciv.tl.pearsonr(trait_trs.obs["value"].values, tf_activity_sort.layers["impute"], axis=0)

tf_activity_sort.var["tf_corr"] = tf_corr
tf_anno = tf_activity_sort.var.copy()
tf_anno.sort_values("tf_corr", ascending=False, inplace=True)
tf_selected_data = tf_anno[(tf_anno["tf_corr"] >= 0.5) | (tf_anno["tf_corr"] <= -0.5)]
print(tf_selected_data["tf_name"].values.size) # 339

tf_selected_list = pd.concat([tf_anno.head(10), tf_anno.tail(10)])["tf_name"].values.tolist()
print(tf_selected_list)

"""
>>> tf_selected_list
['PTF1A', 'TCF12', 'REST', 'TFAP2B', 'TP73', 'PPARA', 'MYF5', 'NR5A2', 'ZNF423', 'ZKSCAN1', 'KDM2B', 'EGR2', 'E2F4',
 'EGR3', 'CENPB', 'E2F5', 'E2F1', 'SPDEF', 'GMEB1', 'MYBL1']
>>> 
"""

hf_hcm_tf_data = pd.read_table(f"{data_path}/variant/hf_hcm_tf_enrichment.txt")

"""
>>> hf_hcm_tf_data["name"].unique().size
167
>>> 
"""

hf_hcm_inter_tf = list(set(tf_selected_data["tf_name"].values).intersection(hf_hcm_tf_data["name"].values))
hf_hcm_inter_tf.sort()
print(hf_hcm_inter_tf)

"""
>>> hf_hcm_inter_tf
['ARID3C', 'ATF1', 'BATF', 'CDX1', 'CDX2', 'CIC', 'CPEB1', 'CREM', 'CTCFL', 'DLX1', 'DLX2', 'DLX5', 'DNMT1', 'EHF',
 'ELF4', 'FIGLA', 'FOS', 'FOSL2', 'FOXC2', 'FOXJ1', 'FOXL1', 'FOXO6', 'GFI1', 'GFI1B', 'HDX', 'HOXA9', 'KLF10', 'KLF11',
 'KLF13', 'KLF14', 'KLF16', 'KLF4', 'KLF5', 'KLF6', 'KLF7', 'KLF8', 'KLF9', 'MEF2C', 'MEF2D', 'MYF5', 'MYOG', 'NFAT5',
 'NFATC4', 'NFE2', 'NFIC', 'NR1H2', 'NR3C1', 'OTX1', 'PGR', 'RARB', 'SMAD5', 'SMAD9', 'SOX11', 'SP7', 'SP8', 'SPDEF',
 'SPIC', 'SRF', 'STAT3', 'STAT5B', 'TCF21', 'TCF7', 'TEAD3', 'WT1', 'ZIC2', 'ZNF219', 'ZNF263', 'ZNF281', 'ZNF333',
 'ZNF35', 'ZNF524', 'ZSCAN16']
>>> len(hf_hcm_inter_tf)
72
"""

sciv.pl.bar_correlation(
    df=tf_anno,
    x="tf_name",
    y="tf_corr",
    label="Pearson correlation",
    text_labels=hf_hcm_inter_tf,
    y_limit=(tf_corr.min() - 0.1, tf_corr.max() + 0.1),
    title=f"Correlation between TF motif activities and {_trait_} across cells",
    x_name="TF",
    y_name="Pearson correlation",
    output=f"{_output_}/{_trait_}_tf_trs_pearson_correlation.pdf"
)

tf_activity_sort.layers["impute_normalize"] = sciv.tl.z_score_marginal(tf_activity_sort.layers["impute"], axis=0)[0]

sciv.ul.fig, sciv.ul.ax = plt.subplots(figsize=(5, 2.5))
sciv.pl.heatmap_annotation(
    adata=tf_activity_sort[:, tf_selected_data.index].copy().T,
    layer="impute_normalize",
    label="Row Z−Scores, TF activities",
    is_sort=False,
    row_legend=True,
    col_legend=True,
    x_name="Cell",
    y_name="TF",
    col_name="cell_type",
    anno_specific_labels=hf_hcm_inter_tf,
    row_score_name="tf_corr",
    label_size=9,
    fontsize=9,
    cmap="seismic",
    output=f"{_output_}/{_trait_}_cell_tf_activity_pearson_heatmap.pdf"
)

sciv.ul.fig, sciv.ul.ax = plt.subplots(figsize=(2, 2))
sciv.pl.venn_two(
    set1=tf_selected_data["tf_name"].values,
    set2=hf_hcm_tf_data["name"].values,
    name1="TF with high similarity",
    name2="TF with enriched the trait",
    output=f"{_output_}/{_trait_}_tf_venn.pdf"
)

gene_activity_sort = gene_activity[trait_trs.obs.index]
gene_corr, _ = sciv.tl.pearsonr(trait_trs.obs["value"].values, gene_activity_sort.layers["impute"], axis=0)
gene_activity_sort.var["gene_corr"] = gene_corr
gene_anno = gene_activity_sort.var.copy()
gene_anno["gene_corr"] = gene_corr
gene_anno = gene_anno[~np.isnan(gene_anno["gene_corr"])]
gene_anno.sort_values("gene_corr", ascending=False, inplace=True)
gene_selected_data = gene_anno[(gene_anno["gene_corr"] >= 0.5) | (gene_anno["gene_corr"] <= -0.5)]
print(gene_selected_data["name"].values.size) # 828

gene_selected_list = pd.concat([gene_anno.head(10), gene_anno.tail(10)])["name"].values.tolist()
print(gene_selected_list)

"""
>>> gene_selected_list
['MIR208B', 'MYH7', 'MYL2', 'TDGF1', 'NRN1L', 'NGDN', 'LINC01405', 'LRRC2-AS1', 'LRRC2', 'C11orf21', 'AKT3', 'RTN4',
 'EEF1A1', 'VIM', 'PLXND1', 'EVL', 'LINC01714', 'HIST1H2BK', 'GSG1', 'TNFRSF1A']
>>> 
"""

hf_hcm_magma_data = sciv.tl.list_magma_gene_by_trait_id("trait_id_15088", "hg38")

"""
>>> hf_hcm_magma_data["gene"].values
array(['AHNAK', 'AMBRA1', 'ARHGAP1', 'ATG13', 'CREB3L1', 'CSTPP1', 'DGKZ',
       'ENSG00000254447', 'ENSG00000255041', 'ENSG00000255230',
       'ENSG00000255240', 'ENSG00000255314', 'ENSG00000285658', 'EVA1CP4',
       'GLYAT', 'GLYATL1', 'HNRNPUL2', 'HNRNPUL2-BSCL2', 'LINC02489',
       'LINC02687', 'MS4A4A', 'PATL1', 'PPP2R5B', 'PTPRJ', 'RNU2-2P',
       'SLC15A3', 'SLC43A1', 'SMTNL1', 'UBE2L6', 'UNC93B1', 'WDR74'],
      dtype=object)
>>> hf_hcm_magma_data["gene"].values.size
31
>>> 
"""

ramipril_inter_gene = set(gene_selected_data["name"].values).intersection(hf_hcm_magma_data["gene"].values)
print(ramipril_inter_gene)

"""
>>> ramipril_inter_gene
{'ARHGAP1', 'UBE2L6'}
"""

gene_selected_list.extend(['ARHGAP1', 'UBE2L6'])

sciv.pl.bar_correlation(
    df=gene_anno,
    x="name",
    y="gene_corr",
    label="Pearson correlation",
    text_labels=gene_selected_list,
    y_limit=(gene_anno["gene_corr"].min() - 0.1, gene_anno["gene_corr"].max() + 0.1),
    title=f"Correlation between Gene activities and {_trait_} across cells",
    x_name="Gene",
    y_name="Pearson correlation",
    output=f"{_output_}/{_trait_}_gene_trs_pearson_correlation.pdf"
)

gene_activity_sort_heatmap = gene_activity_sort[:, gene_selected_list].copy()
gene_activity_sort_heatmap = gene_activity_sort_heatmap[:, gene_activity_sort_heatmap.var.sort_values("gene_corr")[::-1].index]
gene_activity_sort_heatmap.layers["impute_normalize"] = sciv.tl.z_score_marginal(gene_activity_sort_heatmap.layers["impute"])[0]

sciv.ul.fig, sciv.ul.ax = plt.subplots(figsize=(5, 3))
sciv.pl.heatmap_annotation(
    adata=gene_activity_sort_heatmap.T,
    layer="impute_normalize",
    label="Row Z-scores, gene activities",
    is_sort=False,
    row_legend=True,
    col_legend=True,
    x_name="Cell",
    y_name="Gene",
    col_name="cell_type",
    col_colors=cell_type_color_map,
    anno_specific_labels=gene_selected_list,
    row_split=gene_selected_data[gene_selected_data["name"].isin(gene_selected_list)]["name"],
    row_split_gap=0.6,
    cluster_method="median",
    cluster_metric="euclidean",
    label_size=9,
    fontsize=9,
    cmap="Oranges",
    output=f"{_output_}/{_trait_}_cell_gene_activity_pearson_heatmap.pdf"
)
