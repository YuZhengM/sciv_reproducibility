# -*- coding: UTF-8 -*-

import numpy as np
import pandas as pd
import sciv
from matplotlib import pyplot as plt
from pandas import DataFrame

file = sciv.ul.file_method("33184180_difference")

base_path: str = "/work/home/ac1dyrvmyl/keti"

data_path: str = f"{base_path}/topic/result/33184180/data"
file_output: str = f"{base_path}/topic/result/33184180/data/difference"
plot_output: str = f"{base_path}/topic/plot/33184180/feat/difference"

trait_info = pd.read_excel(f"{base_path}/project_code/sciv_reproducibility/33184180/data/traits.xlsx", sheet_name="All")
trait_info.index = trait_info["f_trait_code"].astype(str)

file.makedirs(file_output)
file.makedirs(plot_output)

trs = sciv.fl.read_h5ad(f"{data_path}/trs_with_cell_type_3d.h5ad")

print(trs)

trs_diff = sciv.pp.get_difference_genes(trs, "tissue")
trs_diff.var.index.name = 'index'
sciv.fl.save_h5ad(trs_diff, f"{file_output}/trs_diff_trait_by_tissue.h5ad")
# trs_diff = sciv.fl.read_h5ad(f"{file_output}/trs_diff_trait_by_tissue.h5ad")

trs.obs["tissue__cell_type"] = trs.obs["tissue"].astype(str) + "__" + trs.obs["cell_type"].astype(str)

group_counts = trs.obs["tissue__cell_type"].value_counts()
valid_groups = group_counts[group_counts >= 2].index.tolist()
del group_counts
trs_cell_type = trs[trs.obs["tissue__cell_type"].isin(valid_groups), :]
del valid_groups

# Differences in cell types
trs_diff_cell_type = sciv.pp.get_difference_genes(trs_cell_type, "tissue__cell_type")
trs_diff_cell_type.var.index.name = 'index'
cell_type_split = trs_diff_cell_type.var["tissue__cell_type"].str.split("__", expand=True)
trs_diff_cell_type.var["tissue"] = cell_type_split[0]
trs_diff_cell_type.var["cell_type"] = cell_type_split[1]
sciv.fl.save_h5ad(trs_diff_cell_type, f"{file_output}/trs_diff_trait_by_cell_type.h5ad")
# trs_diff_cell_type = sciv.fl.read_h5ad(f"{file_output}/trs_diff_trait_by_cell_type.h5ad")

mask_tissue = (
    (trs_diff.layers['log2_fold_change'] >= 2.0) &
    (trs_diff.layers['p_value'] <= 0.01) &
    (trs_diff.layers['rank_index'] < 20000)
)

mask_cell_type = (
    (trs_diff_cell_type.layers['log2_fold_change'] >= 2.0) &
    (trs_diff_cell_type.layers['p_value'] <= 0.01) &
    (trs_diff_cell_type.layers['rank_index'] < 1000)
)

# 1. 提取两个对象的 tissue
tissues_diff = trs_diff.var['tissue'].values
tissues_cell = trs_diff_cell_type.var['tissue'].values

# 2. 建立映射：tissue -> 在 trs_diff 中的列索引
#    {tissue: index_in_trs_diff}
tissue_to_idx = {ct: i for i, ct in enumerate(tissues_diff)}

# 3. 构建广播索引：trs_diff_cell_type 每一列对应的 trs_diff 列索引
#    col_mapping[j] = trs_diff_cell_type 第 j 列的 tissue 在 trs_diff 中的列号
col_mapping = np.array([tissue_to_idx[ct] for ct in tissues_cell])

# 4. 广播
mask_tissue_broadcasted = mask_tissue[:, col_mapping]

# 5. 取得交集和索引
mask = mask_cell_type & mask_tissue_broadcasted
trait_indices, cell_type_indices = np.where(mask)
rank_vals = trs_diff_cell_type.layers['rank_index'][trait_indices, cell_type_indices]

# --- 6. 组装 DataFrame ---
result_df = pd.DataFrame({
    'trait_index': trait_indices,
    'rank_index': rank_vals,
    'tissue': trs_diff_cell_type.var['tissue'].values[cell_type_indices],
    'cell_type': trs_diff_cell_type.var['cell_type'].values[cell_type_indices]
})

# --- 7. 按 tissue cell_type rank_index 升序排序，然后按性状去重，保留排名最高的 ---
result_df = result_df.sort_values(['tissue', 'cell_type', 'rank_index'], ascending=True)
result_unique = result_df.drop_duplicates(subset=['trait_index'], keep='first')

# --- 8. 从 trait_info 中按 result_unique 的性状顺序提取信息 ---
trait_codes = trs_diff_cell_type.obs.index[result_unique['trait_index'].values]
trait_info_filtered: DataFrame = trait_info.loc[trait_codes].copy()

# --- 9. 添加一列 tissue ---
trait_info_filtered['tissue'] = result_unique['tissue'].values
trait_info_filtered['rank_index'] = result_unique['rank_index'].values
trait_info_filtered['cell_type'] = result_unique['cell_type'].values
trait_info_filtered.to_excel(f"{file_output}/trait_info_filtered.xlsx", index=False)

trs_diff_tissue_adata = sciv.pp.adata_group(trs[:, trait_codes], "tissue")
sciv.fl.save_h5ad(trs_diff_tissue_adata, f"{file_output}/trs_diff_filter_trait_by_tissue.h5ad")
# trs_diff_tissue_adata = sciv.fl.read_h5ad(f"{file_output}/trs_diff_filter_trait_by_tissue.h5ad")

trait_info_filter = trait_info.loc[trs_diff_tissue_adata.var.index]

sciv.ul.fig, sciv.ul.ax = plt.subplots(figsize=(3, 7))
sciv.pl.heatmap_annotation(
    adata=trs_diff_tissue_adata.T,
    title="TRS",
    label="Mean TRS",
    is_sort=False,
    row_legend=True,
    col_legend=True,
    row_anno_label=False,
    col_anno_label=True,
    x_name="Tissue type",
    y_name="Trait",
    col_name="tissue",
    x_label_rotation=65,
    label_size=9,
    fontsize=9,
    cmap="Oranges",
    row_show_names=True,
    col_show_names=True,
    output=f"{plot_output}/heatmap_trs_diff_tissue_mean.pdf"
)

trs_diff_cell_type_adata = sciv.pp.adata_group(
    adata=trs[:, trs_diff_tissue_adata.var_names], groupby="tissue__cell_type"
)

cell_type_split = trs_diff_cell_type_adata.obs["tissue__cell_type"].str.split("__", expand=True)
trs_diff_cell_type_adata.obs["tissue"] = cell_type_split[0]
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
    col_name="tissue",
    x_label_rotation=65,
    label_size=9,
    fontsize=9,
    cmap="Oranges",
    row_show_names=True,
    col_show_names=True,
    output=f"{plot_output}/heatmap_trs_diff_cell_type_mean.pdf"
)

sciv.ul.fig, sciv.ul.ax = plt.subplots(figsize=(5, 7))
sciv.pl.heatmap_annotation(
    adata=trs[:, trait_indices].copy().T,
    title="TRS",
    label="TRS",
    is_sort=False,
    row_legend=True,
    col_legend=True,
    row_anno_label=False,
    col_anno_label=True,
    x_name="Cell type",
    y_name="Trait",
    col_name="tissue",
    x_label_rotation=65,
    label_size=9,
    fontsize=9,
    cmap="Oranges",
    row_show_names=True,
    col_show_names=True,
    output=f"{plot_output}/heatmap_trs_diff_cell_mean.png"
)
