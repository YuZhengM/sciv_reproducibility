# -*- coding: UTF-8 -*-

import numpy as np
import pandas as pd
import sciv
from matplotlib import pyplot as plt

file = sciv.ul.file_method("33184180_difference")

base_path: str = "/work/home/ac1dyrvmyl/keti/topic/result/TCGA/data"
file_output: str = "/work/home/ac1dyrvmyl/keti/topic/result/TCGA/data/difference"
plot_output: str = "/work/home/ac1dyrvmyl/keti/topic/plot/TCGA/feat/difference"

trait_info = pd.read_excel("/work/home/ac1dyrvmyl/keti/project_code/sciv_reproducibility/TCGA/data/traits.xlsx", sheet_name="All")

file.makedirs(file_output)
file.makedirs(plot_output)

trs = sciv.fl.read_h5ad(f"{base_path}/trs.h5ad")

print(trs)

trs_diff = sciv.pp.get_difference_genes(trs, "cancer_type")
trs_diff.var.index.name = 'index'
sciv.fl.save_h5ad(trs_diff, f"{file_output}/trs_diff_trait_by_cancer_type.h5ad")
# trs_diff = sciv.fl.read_h5ad(f"{file_output}/trs_diff_trait_by_cancer_type.h5ad")

mask = (
    (trs_diff.layers['log2_fold_change'] >= 2.0) &
    (trs_diff.layers['p_value'] <= 0.01) &
    (trs_diff.layers['rank_index'] < 1000)
)

trait_indices, cancer_indices = np.where(mask)
rank_vals = trs_diff.layers['rank_index'][trait_indices, cancer_indices]
sort_order = np.lexsort((rank_vals, cancer_indices))  # 先 cancer_indices，再 rank_vals

trait_indices = trait_indices[sort_order]
cancer_indices = cancer_indices[sort_order]

unique_values, unique_indices = np.unique(trait_indices, return_index=True)
trait_indices = unique_values[np.argsort(unique_indices)]

unique_values, unique_indices = np.unique(cancer_indices, return_index=True)
cancer_indices = unique_values[np.argsort(unique_indices)]

trs_diff_cancer_type_adata = sciv.pp.adata_group(trs[:, trait_indices], "cancer_type")
trs_diff_cancer_type_adata = trs_diff_cancer_type_adata[cancer_indices, :].copy()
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
    cluster_method="median",
    cluster_metric="euclidean",
    label_size=9,
    fontsize=9,
    cmap="Oranges",
    row_show_names=True,
    col_show_names=True,
    output=f"{plot_output}/heatmap_trs_diff_by_cancer_type_mean.pdf"
)

trs_diff_adata = trs[:, trs_diff_cancer_type_adata.var_names]
trs_diff_adata.obs["cancer_type__cell_type"] = trs_diff_adata.obs["cancer_type"].astype(str) + "__" + \
                                               trs_diff_adata.obs["cell_type"].astype(str)
trs_diff_cell_type_adata = sciv.pp.adata_group(trs_diff_adata, "cancer_type__cell_type")
del trs_diff_adata

cell_type_split = trs_diff_cell_type_adata.obs["cancer_type__cell_type"].str.split("__", expand=True)
trs_diff_cell_type_adata.obs["cancer_type"] = cell_type_split[0]
trs_diff_cell_type_adata.obs["cell_type"] = cell_type_split[1]
sciv.fl.save_h5ad(trs_diff_cell_type_adata, f"{file_output}/trs_diff_filter_trait_by_cancer_group_cell_type.h5ad")
# trs_diff_cell_type_adata = sciv.fl.read_h5ad(f"{file_output}/trs_diff_filter_trait_by_cancer_group_cell_type.h5ad")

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
    cluster_method="median",
    cluster_metric="euclidean",
    label_size=9,
    fontsize=9,
    cmap="Oranges",
    row_show_names=True,
    col_show_names=True,
    output=f"{plot_output}/heatmap_trs_diff_by_cancer_group_cell_type_mean.pdf"
)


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

mask = (
    (trs_diff_cell_type.layers['log2_fold_change'] >= 3.0) &
    (trs_diff_cell_type.layers['p_value'] <= 0.01) &
    (trs_diff_cell_type.layers['rank_index'] < 100)
)

trait_indices, cell_type_indices = np.where(mask)
rank_vals = trs_diff_cell_type.layers['rank_index'][trait_indices, cell_type_indices]

# 获取对应的 cancer_type 和 cell_type（来自 var）
cancer_type_vals = trs_diff_cell_type.var['cancer_type'].values[cell_type_indices]
cell_type_vals = trs_diff_cell_type.var['cell_type'].values[cell_type_indices]

# np.lexsort 优先级：从右到左 → cancer_type > cell_type > rank_vals
sort_order = np.lexsort((rank_vals, cell_type_vals, cancer_type_vals))

trait_indices = trait_indices[sort_order]
cancer_type_indices = cancer_type_vals[sort_order]

unique_values, unique_indices = np.unique(trait_indices, return_index=True)
trait_indices = unique_values[np.argsort(unique_indices)]

unique_values, unique_indices = np.unique(cancer_type_indices, return_index=True)
cancer_type_indices = unique_values[np.argsort(unique_indices)]

trs_diff_cancer_by_cell_type_adata = sciv.pp.adata_group(trs[:, trait_indices], "cancer_type")
trs_diff_cancer_by_cell_type_adata = trs_diff_cancer_by_cell_type_adata[cancer_type_indices, :].copy()
sciv.fl.save_h5ad(trs_diff_cancer_by_cell_type_adata, f"{file_output}/trs_diff_filter_trait_by_cell_type.h5ad")
# trs_diff_cancer_by_cell_type_adata = sciv.fl.read_h5ad(f"{file_output}/trs_diff_filter_trait_by_cell_type.h5ad")

sciv.ul.fig, sciv.ul.ax = plt.subplots(figsize=(3, 7))
sciv.pl.heatmap_annotation(
    adata=trs_diff_cancer_by_cell_type_adata.T,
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
    cluster_method="median",
    cluster_metric="euclidean",
    label_size=9,
    fontsize=9,
    cmap="Oranges",
    row_show_names=True,
    col_show_names=True,
    output=f"{plot_output}/heatmap_trs_diff_by_cell_type_mean.pdf"
)

trs_diff_cell_by_cell_type_adata = sciv.pp.adata_group(
    adata=trs[:, trs_diff_cancer_by_cell_type_adata.var_names], groupby="cancer_type__cell_type"
)

cell_type_split = trs_diff_cell_by_cell_type_adata.obs["cancer_type__cell_type"].str.split("__", expand=True)
trs_diff_cell_by_cell_type_adata.obs["cancer_type"] = cell_type_split[0]
trs_diff_cell_by_cell_type_adata.obs["cell_type"] = cell_type_split[1]

sciv.fl.save_h5ad(trs_diff_cell_by_cell_type_adata, f"{file_output}/trs_diff_filter_trait_by_cell_group_cell_type.h5ad")
# trs_diff_cell_by_cell_type_adata = sciv.fl.read_h5ad(f"{file_output}/trs_diff_filter_trait_by_cell_group_cell_type.h5ad")

sciv.ul.fig, sciv.ul.ax = plt.subplots(figsize=(5, 7))
sciv.pl.heatmap_annotation(
    adata=trs_diff_cell_by_cell_type_adata.T,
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
    cluster_method="median",
    cluster_metric="euclidean",
    label_size=9,
    fontsize=9,
    cmap="Oranges",
    row_show_names=True,
    col_show_names=True,
    output=f"{plot_output}/heatmap_trs_diff_by_cell_group_cell_type_mean.pdf"
)
