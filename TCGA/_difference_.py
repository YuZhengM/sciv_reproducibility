# -*- coding: UTF-8 -*-

import numpy as np
import pandas as pd
import sciv
from PyComplexHeatmap import HeatmapAnnotation, anno_label, anno_simple, ClusterMapPlotter
from matplotlib import pyplot as plt
from matplotlib.colors import ListedColormap
from pandas import DataFrame

file = sciv.ul.file_method("TCGA_difference")

base_path: str = "/work/home/ac1dyrvmyl/keti"

data_path: str = f"{base_path}/topic/result/TCGA/data"
file_output: str = f"{base_path}/topic/result/TCGA/data/difference"
plot_output: str = f"{base_path}/topic/plot/TCGA/feat/difference"

trait_info = pd.read_excel(f"{base_path}/project_code/sciv_reproducibility/TCGA/data/traits.xlsx", sheet_name="All")
trait_info.index = trait_info["f_trait_code"].astype(str)

file.makedirs(file_output)
file.makedirs(plot_output)

trs = sciv.fl.read_h5ad(f"{data_path}/trs.h5ad")

print(trs)

trs_diff = sciv.pp.get_difference_genes(trs, "cancer_type")
trs_diff.var.index.name = 'index'
sciv.fl.save_h5ad(trs_diff, f"{file_output}/trs_diff_trait_by_cancer_type.h5ad")
# trs_diff = sciv.fl.read_h5ad(f"{file_output}/trs_diff_trait_by_cancer_type.h5ad")

trs.obs["cancer_type__cell_type"] = trs.obs["cancer_type"].astype(str) + "__" + trs.obs["cell_type"].astype(str)

group_counts = trs.obs["cancer_type__cell_type"].value_counts()
valid_groups = group_counts[group_counts >= 2].index.tolist()
del group_counts
trs_cell_type = trs[trs.obs["cancer_type__cell_type"].isin(valid_groups), :]
del valid_groups

# Differences in cell types
trs_diff_cell_type = sciv.pp.get_difference_genes(trs_cell_type, "cancer_type__cell_type")
trs_diff_cell_type.var.index.name = 'index'
cell_type_split = trs_diff_cell_type.var["cancer_type__cell_type"].str.split("__", expand=True)
trs_diff_cell_type.var["cancer_type"] = cell_type_split[0]
trs_diff_cell_type.var["cell_type"] = cell_type_split[1]
sciv.fl.save_h5ad(trs_diff_cell_type, f"{file_output}/trs_diff_trait_by_cell_type.h5ad")
# trs_diff_cell_type = sciv.fl.read_h5ad(f"{file_output}/trs_diff_trait_by_cell_type.h5ad")

mask_cancer_type = (
    (trs_diff.layers['log2_fold_change'] >= 2.0) &
    (trs_diff.layers['p_value'] <= 0.01) &
    (trs_diff.layers['rank_index'] < 1000)
)

mask_cell_type = (
    (trs_diff_cell_type.layers['log2_fold_change'] >= 2.0) &
    (trs_diff_cell_type.layers['p_value'] <= 0.01) &
    (trs_diff_cell_type.layers['rank_index'] < 500)
)

# 1. 提取两个对象的 cancer_type
cancer_types_diff = trs_diff.var['cancer_type'].values # shape: (8,)
cancer_types_cell = trs_diff_cell_type.var['cancer_type'].values # shape: (59,)

# 2. 建立映射：cancer_type -> 在 trs_diff 中的列索引
#    {cancer_type: index_in_trs_diff}
cancer_type_to_idx = {ct: i for i, ct in enumerate(cancer_types_diff)}

# 3. 构建广播索引：trs_diff_cell_type 每一列对应的 trs_diff 列索引
#    col_mapping[j] = trs_diff_cell_type 第 j 列的 cancer_type 在 trs_diff 中的列号
col_mapping = np.array([cancer_type_to_idx[ct] for ct in cancer_types_cell])  # shape: (59,)

# 4. 广播：将 mask_cancer_type 从 (15805, 8) 扩展到 (15805, 59)
mask_cancer_type_broadcasted = mask_cancer_type[:, col_mapping]  # shape: (15805, 59)

# 5. 取得交集和索引
mask = mask_cell_type & mask_cancer_type_broadcasted
trait_indices, cell_type_indices = np.where(mask)
rank_vals = trs_diff_cell_type.layers['rank_index'][trait_indices, cell_type_indices]

# --- 6. 组装 DataFrame ---
result_df = pd.DataFrame({
    'trait_index': trait_indices,
    'rank_index': rank_vals,
    'cancer_type': trs_diff_cell_type.var['cancer_type'].values[cell_type_indices],
    'cell_type': trs_diff_cell_type.var['cell_type'].values[cell_type_indices]
})

# --- 7. 按 cancer_type cell_type rank_index 升序排序，然后按性状去重，保留排名最高的 ---
result_df = result_df.sort_values(['cancer_type', 'cell_type', 'rank_index'], ascending=True)
result_unique = result_df.drop_duplicates(subset=['trait_index'], keep='first')

# --- 8. 从 trait_info 中按 result_unique 的性状顺序提取信息 ---
trait_codes = trs_diff_cell_type.obs.index[result_unique['trait_index'].values]
trait_info_filtered: DataFrame = trait_info.loc[trait_codes].copy()

# --- 9. 添加一列 cancer_type ---
trait_info_filtered['cancer_type'] = result_unique['cancer_type'].values
trait_info_filtered['rank_index'] = result_unique['rank_index'].values
trait_info_filtered['cell_type'] = result_unique['cell_type'].values
trait_info_filtered.to_excel(f"{file_output}/trait_info_filtered.xlsx", index=False)

trs_diff_cancer_type_adata = sciv.pp.adata_group(trs[:, trait_codes], "cancer_type")
sciv.fl.save_h5ad(trs_diff_cancer_type_adata, f"{file_output}/trs_diff_filter_trait_by_cancer_type.h5ad")
# trs_diff_cancer_type_adata = sciv.fl.read_h5ad(f"{file_output}/trs_diff_filter_trait_by_cancer_type.h5ad")

sciv.ul.fig, sciv.ul.ax = plt.subplots(figsize=(3, 7))
sciv.pl.heatmap_annotation(
    adata=trs_diff_cancer_type_adata.T,
    title="TRS",
    label="Mean TRS",
    is_sort=False,
    row_legend=True,
    col_legend=True,
    row_anno_label=False,
    col_anno_label=True,
    x_name="Cancer type",
    y_name="Trait",
    col_name="cancer_type",
    x_label_rotation=65,
    label_size=9,
    fontsize=9,
    cmap="Oranges",
    row_show_names=True,
    col_show_names=True,
    output=f"{plot_output}/heatmap_trs_diff_cancer_type_mean.pdf"
)

trs_diff_cell_type_adata = sciv.pp.adata_group(
    adata=trs[:, trs_diff_cancer_type_adata.var_names], groupby="cancer_type__cell_type"
)

cell_type_split = trs_diff_cell_type_adata.obs["cancer_type__cell_type"].str.split("__", expand=True)
trs_diff_cell_type_adata.obs["cancer_type"] = cell_type_split[0]
trs_diff_cell_type_adata.obs["cell_type"] = cell_type_split[1]
sciv.fl.save_h5ad(trs_diff_cell_type_adata, f"{file_output}/trs_diff_filter_trait_by_cell_type.h5ad")
# trs_diff_cell_type_adata = sciv.fl.read_h5ad(f"{file_output}/trs_diff_filter_trait_by_cell_type.h5ad")

sciv.ul.fig, sciv.ul.ax = plt.subplots(figsize=(5, 7))
sciv.pl.heatmap_annotation(
    adata=trs_diff_cell_type_adata.T,
    title="TRS",
    label="Mean TRS",
    is_sort=False,
    row_legend=True,
    col_legend=True,
    row_anno_label=False,
    col_anno_label=True,
    x_name="Cell type",
    y_name="Trait",
    col_name="cancer_type",
    x_label_rotation=65,
    label_size=9,
    fontsize=9,
    cmap="Oranges",
    row_show_names=True,
    col_show_names=True,
    output=f"{plot_output}/heatmap_trs_diff_cell_type_mean.pdf"
)

trs_cell_trait = trs[trs.obs.sort_values(['cancer_type', 'cell_type'], ascending=True).index, trait_codes].copy().T
trs_cell_trait.layers = {}
sciv.fl.save_h5ad(trs_cell_trait, f"{file_output}/trs_diff_filter_trait_by_cell.h5ad")
# trs_cell_trait = sciv.fl.read_h5ad(f"{file_output}/trs_diff_filter_trait_by_cell.h5ad")

fig, ax = plt.subplots(figsize=(5, 7))

# DataFrame
df: DataFrame = trs_cell_trait.to_df()
col_anno: DataFrame = trs_cell_trait.var.copy()

col_ha_args = {"rotation": 90}
# noinspection PyTypeChecker
col_ha = HeatmapAnnotation(
    CancerTypeLabel=anno_label(
        col_anno["cancer_type"], cmap=ListedColormap(sciv.ul.type_20_colors), merge=True, **col_ha_args
    ),
    CancerType=anno_simple(
        col_anno["cancer_type"],
        cmap=ListedColormap(sciv.ul.type_20_colors),
        legend=True,
        text_kws={'fontsize': 9}
    ),
    CellTypeLabel=anno_label(
        col_anno["cancer_type__cell_type"], cmap=ListedColormap(sciv.ul.type_50_colors), merge=True, **col_ha_args
    ),
    CellType=anno_simple(
        col_anno["cancer_type__cell_type"],
        cmap=ListedColormap(sciv.ul.type_50_colors),
        legend=False
    ),
    axis=1,
    verbose=0,
    legend_gap=5,
    hgap=0.5,
    label_side='left',
    label_kws=dict(color="black", rotation=0, horizontalalignment="right")
)

ClusterMapPlotter(
    data=df,
    top_annotation=col_ha,
    label="TRS",
    xticklabels_kws=dict(labelrotation=65, labelcolor='black', labelsize=9),
    yticklabels_kws=dict(labelrotation=245, labelcolor='black', labelsize=9),
    cmap="Oranges",
    tree_kws={'row_cmap': 'Dark2'},
    xlabel="Cell",
    ylabel="Trait",
    xlabel_kws=dict(color='black', fontsize=9),
    ylabel_kws=dict(color='black', fontsize=9),
    col_cluster=False,
    row_cluster=False,
    col_dendrogram=False,
    row_dendrogram=False
)

plt.title("TRS", fontsize=9)
plt.savefig(f"{plot_output}/heatmap_trs_diff_cell_mean.png")
plt.savefig(f"{plot_output}/heatmap_trs_diff_cell_mean.pdf", bbox_inches='tight', pad_inches=0.1)
plt.close('all')



