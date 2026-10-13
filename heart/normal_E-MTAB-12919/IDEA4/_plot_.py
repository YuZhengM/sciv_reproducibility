# -*- coding: UTF-8 -*-

import os.path

import pandas as pd
import sciv
from matplotlib import pyplot as plt

file = sciv.ul.file_method("CAD_E-MTAB-12919")

base_path: str = "/public/home/lcq/yuzhengmin/data/keti"
# base_path: str = "/mnt/h/keti"
# base_path: str = "L:/keti"
# base_path: str = "/work/home/ac1dyrvmyl/keti"

data_path: str = f"{base_path}/topic/result/E-MTAB-12919/data"
file_output: str = f"{base_path}/topic/result/E-MTAB-12919/data/difference"
plot_output = f"{base_path}/topic/plot/E-MTAB-12919/feat_idea4"
file_path: str = f"{base_path}/project_code/sciv_reproducibility"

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
    'Mesothelial cell':           '#0e824a', # (间皮)
}

trs_filter = sciv.fl.read_h5ad(os.path.join(data_path, "trs_use_result.h5ad"))
trs_filter.var = trs_filter.var[['id', 'seed_cell_count', 'seed_cell_threshold', 'f_trait_id', 'f_trait_code', 'f_trait']]
trs_filter.layers["trs"] = trs_filter.X

cell_anno = trs_filter.obs.copy()
cell_anno["cell_type"] = pd.Categorical(cell_anno["cell_type"], categories=cell_type_sort, ordered=True)
cell_anno["cell_state"] = cell_anno["cell_state"].astype(str)
cell_anno.sort_values(['cell_type', 'cell_state'], inplace=True)
cell_anno["cell_type__cell_state"] = cell_anno["cell_type"].astype(str) + "__" + cell_anno["cell_state"].astype(str)

trs_diff_cell_state_adata = sciv.fl.read_h5ad(f"{file_output}/trs_diff_filter_trait_by_cell_state.h5ad")

_trait_code_ = "CAUSALdb_TMCS_PE00710_9916"
# _trait_code_ = "CAUSALdb_TMCS_FG04458_9292"

along_output: str = f"{plot_output}/along"

df = sciv.pp.adata_map_df(trs_diff_cell_state_adata[:, _trait_code_], "value")
df['cell_type'] = pd.Categorical(df['cell_type'], categories=cell_type_sort, ordered=True)
df = df.sort_values('cell_type')
_output_ = f"{along_output}/violin_cell_type"
file.makedirs(_output_)
sciv.ul.fig, sciv.ul.ax = plt.subplots(figsize=(3.5, 1.5))
sciv.pl.violin_significance(
    df=df,
    value="value",
    groupby="cell_type",
    palette=cell_type_base_colors,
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
    title=_trait_code_,
    x_name="Cell type",
    y_name="TRS",
    output=f"{_output_}/trs_cell_type_violin_{_trait_code_}.pdf"
)
_output_ = f"{along_output}/manhattan_cell_state"
file.makedirs(_output_)
labels = df[df["value"] > 0.4]["cell_state"].values.tolist()
sciv.ul.fig, sciv.ul.ax = plt.subplots(figsize=(3.5, 1.5))
ax = sciv.pl.manhattan(
    df=df,
    y="value",
    groupby="cell_type",
    label="cell_state",
    labels=labels,
    colors=list(cell_type_base_colors.values()),
    y_limit=(0, df["value"].values.max() + 0.1),
    size=5,
    close=False
)
ax.set_xticklabels(ax.get_xticklabels(), rotation=65, ha='right')
sciv.ul.plot_end(
    title=_trait_code_,
    x_name="Cell state",
    y_name="Mean TRS",
    output=f"{_output_}/trs_cell_type_manhattan_{_trait_code_}.pdf"
)

df = sciv.pp.adata_map_df(trs_filter[:, _trait_code_], "value")
_output_ = f"{along_output}/violin_cell"
file.makedirs(_output_)
sciv.ul.fig, sciv.ul.ax = plt.subplots(figsize=(3.5, 1.5))
sciv.pl.violin_significance(
    df=df,
    value="value",
    groupby="cell_type",
    palette=cell_type_base_colors,
    order_names=cell_type_sort,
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
    title=_trait_code_,
    x_name="Cell type",
    y_name="TRS",
    output=f"{_output_}/trs_cell_type_violin_{_trait_code_}.pdf"
)

trait_info_filtered = pd.read_excel(f"{file_output}/trait_info_filtered.xlsx")
trait_info_filtered.index = trait_info_filtered["f_trait_code"].astype(str)

_trait_cell_type_ = trait_info_filtered[trait_info_filtered["f_trait_code"] == _trait_code_]["cell_type"].values[0]
df_cell_type = df[df["cell_type"] == _trait_cell_type_]
df_cell_type["cell_state"] = df_cell_type["cell_state"].astype(str)
sciv.ul.fig, sciv.ul.ax = plt.subplots(figsize=(3.5, 1.5))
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
    title=_trait_code_ + " " + _trait_cell_type_,
    x_name="Cell state",
    y_name="TRS",
    output=f"{_output_}/trs_cell_type_cell_state_violin_{_trait_code_}.pdf"
)

_output_ = f"{along_output}/enrichment_cell"
file.makedirs(_output_)
_adata_df_ = sciv.pp.adata_map_df(trs_filter[:, _trait_code_], column="value", layer="tre")
_adata_df_complete_ = sciv.ul.complete_ratio(df=_adata_df_, value="value", extra_columns=['color'], groupby="cell_type")
sciv.ul.fig, sciv.ul.ax = plt.subplots(figsize=(3, 1.2))
sciv.pl.bar_class(
    df=_adata_df_complete_,
    title="Enrichment",
    color=(
        cell_type_color_map['Atrial Cardiomyocyte'],
        "#d7d7d7"
    ),
    groupby="cell_type",
    text_left_move=0.15,
    output=f"{_output_}/{_trait_code_}_tre_bar_class.pdf",
    **{"edgecolor": 'none', "linewidth": 0}
)

_adata_df_ = sciv.pp.adata_map_df(trs_filter[:, _trait_code_], column="value", layer="tre")
_adata_df_ = _adata_df_[_adata_df_["cell_type"] == _trait_cell_type_]
_adata_df_["cell_state"] = _adata_df_["cell_state"].astype(str)
_adata_df_complete_ = sciv.ul.complete_ratio(df=_adata_df_, value="value", extra_columns=['color'], groupby="cell_state")
sciv.ul.fig, sciv.ul.ax = plt.subplots(figsize=(3, 1.2))
sciv.pl.bar_class(
    df=_adata_df_complete_,
    title="Enrichment",
    color=(
        cell_type_color_map['Atrial Cardiomyocyte'],
        "#d7d7d7"
    ),
    groupby="cell_state",
    text_left_move=0.15,
    output=f"{_output_}/{_trait_code_}_tre_bar_class_cell_state.pdf",
    **{"edgecolor": 'none', "linewidth": 0}
)


