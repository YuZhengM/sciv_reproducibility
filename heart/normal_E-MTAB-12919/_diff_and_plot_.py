# -*- coding: UTF-8 -*-

import colorsys

import numpy as np
import pandas as pd
import sciv
from PyComplexHeatmap import HeatmapAnnotation, anno_simple, ClusterMapPlotter, anno_label
from matplotlib import pyplot as plt
import matplotlib.colors as mcolors
from pandas import DataFrame

file = sciv.ul.file_method("normal_E-MTAB-12919")

# base_path: str = "/work/home/ac1dyrvmyl/keti"
base_path: str = "/public/home/lcq/yuzhengmin/data/keti"

data_path: str = f"{base_path}/topic/result/E-MTAB-12919/data"
file_output: str = f"{base_path}/topic/result/E-MTAB-12919/data/difference"
plot_output: str = f"{base_path}/topic/plot/E-MTAB-12919/feat"

trait_info = pd.read_excel(
    f"{base_path}/project_code/sciv_reproducibility/heart/normal_E-MTAB-12919/data/traits.xlsx",
    sheet_name="All"
)
trait_info.index = trait_info["f_trait_code"].astype(str)

file.makedirs(file_output)

trs = sciv.fl.read_h5ad(f"{data_path}/trs_with_cell_type_3d.h5ad")

print(trs)

trs_diff = sciv.pp.get_difference_genes(trs, "cell_state")
trs_diff.var.index.name = 'index'
_tmp_df_ = trs.obs[["cell_type", "cell_state"]].drop_duplicates()
_tmp_df_.index = _tmp_df_["cell_state"]
_tmp_df_.drop(columns="cell_state", axis=0, inplace=True)
trs_diff.var = pd.merge(trs_diff.var, _tmp_df_, left_index=True, right_index=True, how="left")
del _tmp_df_
sciv.fl.save_h5ad(trs_diff, f"{file_output}/trs_diff_trait_by_cell_state.h5ad")
# trs_diff = sciv.fl.read_h5ad(f"{file_output}/trs_diff_trait_by_cell_state.h5ad")

mask_cell_state = (
    (trs_diff.layers['log2_fold_change'] >= 1.25) &
    (trs_diff.layers['p_value'] <= 0.01)
)

trait_indices, cell_type_indices = np.where(mask_cell_state)
log2_fc_vals = trs_diff.layers['log2_fold_change'][trait_indices, cell_type_indices]
rank_vals = trs_diff.layers['rank_index'][trait_indices, cell_type_indices]

# 6. 组装 DataFrame
result_df = pd.DataFrame({
    'trait_index': trait_indices,
    'rank_index': rank_vals,
    'log2_fc_vals': log2_fc_vals,
    'cell_type': trs_diff.var['cell_type'].values[cell_type_indices],
    'cell_state': trs_diff.var['cell_state'].values[cell_type_indices]
})

# 7. 按 cancer_type cell_type rank_index 升序排序，然后按性状去重，保留排名最高的
result_df = result_df.sort_values('log2_fc_vals', ascending=False)
result_df = result_df.drop_duplicates(subset=['trait_index'], keep='first')
result_df = result_df.sort_values(['cell_type', 'cell_state', 'rank_index'], ascending=True)

# 8. 从 trait_info 中按 result_unique 的性状顺序提取信息
trait_codes = trs_diff.obs.index[result_df['trait_index'].values]
trait_info_filtered: DataFrame = trait_info.loc[trait_codes].copy()

# 9. 添加一列 cell_type
trait_info_filtered['cell_type'] = result_df['cell_type'].values
trait_info_filtered['rank_index'] = result_df['rank_index'].values
trait_info_filtered['cell_state'] = result_df['cell_state'].values

trait_info_filtered = trait_info_filtered[trait_info_filtered["heart"] == 1]
trait_info_filtered.to_excel(f"{file_output}/trait_info_filtered.xlsx", index=False)

trait_codes = trait_info_filtered["f_trait_code"].values.tolist()
trs_diff_cell_type_adata = sciv.pp.adata_group(trs[:, trait_codes], "cell_type")
sciv.fl.save_h5ad(trs_diff_cell_type_adata, f"{file_output}/trs_diff_filter_trait_by_cell_type.h5ad")
# trs_diff_cell_type_adata = sciv.fl.read_h5ad(f"{file_output}/trs_diff_filter_trait_by_cell_type.h5ad")

# 颜色对应且柔和
cell_type_soft_colors = {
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

diff_output: str = f"{plot_output}/difference"
file.makedirs(diff_output)

sciv.ul.fig, sciv.ul.ax = plt.subplots(figsize=(3, 7))
sciv.pl.heatmap_annotation(
    adata=trs_diff_cell_type_adata.T,
    label="Mean TRS",
    is_sort=False,
    row_legend=True,
    col_legend=True,
    row_anno_label=False,
    col_anno_label=True,
    x_name="Cell type",
    y_name="Trait",
    col_name="cell_type",
    col_colors=cell_type_soft_colors,
    x_label_rotation=65,
    label_size=9,
    fontsize=9,
    cmap="Oranges",
    row_show_names=True,
    col_show_names=True,
    rasterized=True,
    antialiased=False,
    output=f"{diff_output}/heatmap_trs_diff_cell_type_mean.pdf"
)

trs_diff_cell_state_adata = sciv.pp.adata_group(
    adata=trs[:, trs_diff_cell_type_adata.var_names], groupby="cell_state", extra_column="cell_type"
)
sciv.fl.save_h5ad(trs_diff_cell_state_adata, f"{file_output}/trs_diff_filter_trait_by_cell_state.h5ad")
# trs_diff_cell_state_adata = sciv.fl.read_h5ad(f"{file_output}/trs_diff_filter_trait_by_cell_state.h5ad")

cell_anno = trs_diff_cell_state_adata.obs
cell_anno["cell_type__cell_state"] = cell_anno["cell_type"].astype(str) + "__" + cell_anno["cell_state"].astype(str)
cell_anno.sort_values("cell_type__cell_state", inplace=True)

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
    'Mesothelial cell':           '#0e824a', # (间皮)
}

color_dict = generate_distinct_colors(cell_type_base_colors, categories)

sciv.ul.fig, sciv.ul.ax = plt.subplots(figsize=(5, 7))
sciv.pl.heatmap_annotation(
    adata=trs_diff_cell_state_adata.T,
    label="Mean TRS",
    is_sort=False,
    row_legend=True,
    col_legend=True,
    row_anno_label=False,
    col_anno_label=True,
    x_name="Cell state",
    y_name="Trait",
    col_name="cell_state",
    col_colors=color_dict,
    x_label_rotation=65,
    label_size=9,
    fontsize=9,
    cmap="Oranges",
    row_show_names=True,
    col_show_names=True,
    rasterized=True,
    antialiased=False,
    output=f"{diff_output}/heatmap_trs_diff_cell_state_mean.pdf"
)

# trait_info_filtered = pd.read_excel(f"{file_output}/trait_info_filtered.xlsx")
# trait_info_filtered.index = trait_info_filtered["f_trait_code"].astype(str)

trs_cell_trait = trs[trs.obs.sort_values(
    ['cell_type', 'cell_state'], ascending=True).index, trs_diff_cell_type_adata.var_names
].copy().T
sciv.fl.save_h5ad(trs_cell_trait, f"{file_output}/trs_diff_filter_trait.h5ad")
# trs_cell_trait = sciv.fl.read_h5ad(f"{file_output}/trs_diff_filter_trait.h5ad")

trait_top = (
    trait_info_filtered
    .sort_values('rank_index')
    .groupby('cell_type', group_keys=False)
    .head(3)
)[["f_trait", "cell_type", "cell_state"]]

trait_names = trait_top.index.values

# DataFrame
df: DataFrame = trs_cell_trait.to_df()
col_anno: DataFrame = trs_cell_trait.var.copy()

fig, ax = plt.subplots(figsize=(3, 4))

col_ha = HeatmapAnnotation(
    CellType=anno_simple(
        col_anno["cell_type"],
        colors=cell_type_soft_colors,
        legend=True,
        text_kws={'fontsize': 8},
        height=1.5
    ),
    CellState=anno_simple(
        col_anno["cell_state"],
        colors=color_dict,
        legend=False,
        height=1.5
    ),
    axis=1,
    verbose=0,
    label_side='left',
    label_kws=dict(color="black", rotation=0, horizontalalignment="right", fontsize=8)
)

df_rows = df.apply(lambda x: x.name if x.name in trait_names else None, axis=1)
df_rows.name = "Selected"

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
    label="TRS",
    xticklabels=False,
    yticklabels=False,
    cmap="Oranges",
    xlabel="Cell",
    ylabel="Trait",
    xlabel_kws=dict(color='black', fontsize=9),
    ylabel_kws=dict(color='black', fontsize=9),
    rasterized=True,
    antialiased=False,
    col_cluster=False,
    row_cluster=False,
    col_dendrogram=False,
    row_dendrogram=False
)

plt.savefig(f"{diff_output}/heatmap_trs_diff_cell.pdf", bbox_inches='tight', pad_inches=0.1)
plt.savefig(f"{diff_output}/heatmap_trs_diff_cell.png", bbox_inches='tight', pad_inches=0.1)
plt.close('all')

along_output: str = f"{plot_output}/along"

for _trait_code_ in trait_info_filtered.index:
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
        rasterized=True,
        antialiased=False,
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

for _trait_code_ in trait_info_filtered.index:
    df = sciv.pp.adata_map_df(trs_cell_trait[_trait_code_], "value")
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
        rasterized=True,
        antialiased=False,
        title=_trait_code_,
        x_name="Cell type",
        y_name="TRS",
        output=f"{_output_}/trs_cell_type_violin_{_trait_code_}.pdf"
    )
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
        rasterized=True,
        antialiased=False,
        title=_trait_code_ + " " + _trait_cell_type_,
        x_name="Cell state",
        y_name="TRS",
        output=f"{_output_}/trs_cell_type_cell_state_violin_{_trait_code_}.pdf"
    )
