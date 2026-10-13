# -*- coding: UTF-8 -*-

import numpy as np
import pandas as pd
import sciv
from PyComplexHeatmap import HeatmapAnnotation, anno_simple, ClusterMapPlotter, anno_label
from matplotlib import pyplot as plt
from pandas import DataFrame

file = sciv.ul.file_method("GSE238242")

# base_path: str = "/work/home/ac1dyrvmyl/keti"
base_path: str = "/public/home/ac1dyrvmyl/keti"
# base_path: str = "/public/home/lcq/yuzhengmin/data/keti"

data_path: str = f"{base_path}/topic/result/GSE238242/data"
file_output: str = f"{base_path}/topic/result/GSE238242/data/difference"
plot_output: str = f"{base_path}/topic/plot/GSE238242/feat"

trait_info = pd.read_excel(
    f"{base_path}/project_code/sciv_reproducibility/heart/GSE238242/data/traits.xlsx",
    sheet_name="All"
)
trait_info.index = trait_info["f_trait_code"].astype(str)

file.makedirs(file_output)

trs = sciv.fl.read_h5ad(f"{data_path}/trs.h5ad")

print(trs)

trs_diff = sciv.pp.get_difference_genes(trs, "cell_type")
trs_diff.var.index.name = 'index'
sciv.fl.save_h5ad(trs_diff, f"{file_output}/trs_diff_trait_by_cell_type.h5ad")
# trs_diff = sciv.fl.read_h5ad(f"{file_output}/trs_diff_trait_by_cell_type.h5ad")

mask_cell_state = (
    (trs_diff.layers['log2_fold_change'] >= 1.5) &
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
    'cell_type': trs_diff.var['cell_type'].values[cell_type_indices]
})

# 7. 按 cancer_type cell_type rank_index 升序排序，然后按性状去重，保留排名最高的
result_df = result_df.sort_values('log2_fc_vals', ascending=False)
result_df = result_df.drop_duplicates(subset=['trait_index'], keep='first')
result_df = result_df.sort_values(['cell_type', 'rank_index'], ascending=True)

# 8. 从 trait_info 中按 result_unique 的性状顺序提取信息
trait_codes = trs_diff.obs.index[result_df['trait_index'].values]
trait_info_filtered: DataFrame = trait_info.loc[trait_codes].copy()

# 9. 添加一列 cell_type
trait_info_filtered['cell_type'] = result_df['cell_type'].values
trait_info_filtered['rank_index'] = result_df['rank_index'].values

trait_info_filtered = trait_info_filtered[trait_info_filtered["heart"] == 1]
trait_info_filtered.to_excel(f"{file_output}/trait_info_filtered.xlsx", index=False)

trait_codes = trait_info_filtered["f_trait_code"].values.tolist()

# 颜色对应且柔和
cell_type_soft_colors = {
    'Adipo': '#bf6161',
    'CM': '#bf61b8',
    'EC': '#6e61bf',
    'Endocardial': '#61afbf',
    'FB': '#61bf77',
    'Lymphoid': '#a1bf61',
    'Mast': '#bf8761',
    'Mesothelial': '#bfb161',
    'Myeloid': '#9961bf',
    'Neuron': '#6185bf',
    'PC': '#bf89a9',
    'SMC': '#89bfa5'
}

cell_type_sort = trait_info_filtered['cell_type'].unique().tolist()

diff_output: str = f"{plot_output}/difference"
file.makedirs(diff_output)

sciv.ul.fig, sciv.ul.ax = plt.subplots(figsize=(3, 7))
sciv.pl.heatmap_annotation(
    adata=trs_diff[trait_codes],
    title="TRS",
    label="Mean TRS",
    is_sort=False,
    row_legend=True,
    col_legend=True,
    row_anno_label=False,
    col_anno_label=True,
    x_name="Cell type",
    y_name="Trait",
    col_colors=cell_type_soft_colors,
    x_label_rotation=65,
    label_size=9,
    fontsize=9,
    cmap="Oranges",
    row_show_names=True,
    col_show_names=True,
    output=f"{diff_output}/heatmap_trs_diff_cell_type_mean.pdf"
)

trs_cell_trait = trs[trs.obs.sort_values('cell_type', ascending=True).index, trait_codes].copy().T
sciv.fl.save_h5ad(trs_cell_trait, f"{file_output}/trs_diff_filter_trait.h5ad")
# trs_cell_trait = sciv.fl.read_h5ad(f"{file_output}/trs_diff_filter_trait.h5ad")

trait_top = (
    trait_info_filtered
    .sort_values('rank_index')
    .groupby('cell_type', group_keys=False)
    .head(3)
)[["f_trait", "cell_type"]]

trait_names = trait_top.index.values

# DataFrame
df: DataFrame = trs_cell_trait.to_df()
col_anno: DataFrame = trs_cell_trait.var.copy()

fig, ax = plt.subplots(figsize=(3, 4))

col_ha = HeatmapAnnotation(
    label=anno_label(
        col_anno["cell_type"],
        merge=True,
        extend=True,
        frac=0.2,
        relpos=(0.5, 0),
        colors=cell_type_soft_colors
    ),
    CellType=anno_simple(
        col_anno["cell_type"],
        colors=cell_type_soft_colors,
        legend=True,
        text_kws={'fontsize': 8},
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
    col_cluster=False,
    row_cluster=False,
    col_dendrogram=False,
    row_dendrogram=False
)

plt.savefig(f"{diff_output}/heatmap_trs_diff_cell.pdf", bbox_inches='tight', pad_inches=0.1)
plt.savefig(f"{diff_output}/heatmap_trs_diff_cell.png", bbox_inches='tight', pad_inches=0.1)
plt.close('all')

