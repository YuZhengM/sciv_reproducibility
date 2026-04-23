# -*- coding: UTF-8 -*-

import pandas as pd
import sciv

file = sciv.ul.file_method("33184180_difference")

base_path: str = "/work/home/ac1dyrvmyl/keti/topic/result/33184180/data"
file_output: str = "/work/home/ac1dyrvmyl/keti/topic/result/33184180/data/difference"
plot_output: str = "/work/home/ac1dyrvmyl/keti/topic/plot/33184180/feat/difference"

trait_info = pd.read_excel("/work/home/ac1dyrvmyl/keti/project_code/sciv_reproducibility/33184180/data/traits.xlsx", sheet_name="All")

file.makedirs(file_output)
file.makedirs(plot_output)

trs = sciv.fl.read_h5ad(f"{base_path}/trs.h5ad")

print(trs.uns)

# Differences in tissue types
trs_diff = sciv.pp.get_difference_genes(trs, "tissue")
trs_diff.var.index.name = 'index'
sciv.fl.save_h5ad(trs_diff, f"{file_output}/trs_diff_trait_group_tissue_type.h5ad")
# trs_diff = sciv.fl.read_h5ad(f"{file_output}/trs_diff_trait_group_tissue_type.h5ad")

# Convert AnnData to DataFrame format
trs_diff_df = sciv.pp.adata_map_df(trs_diff, "log2_fold_change", layer="log2_fold_change")
trs_diff_df["p_value"] = sciv.pp.adata_map_df(trs_diff, "p_value", layer="p_value")["p_value"]
del trs_diff

# Obtain traits with differences
trs_diff_df_top = trs_diff_df[(trs_diff_df["log2_fold_change"] >= 2.0) & (trs_diff_df["p_value"] <= 0.01)]
del trs_diff_df
trs_diff_df_top = trs_diff_df_top[["tissue", "id", 'log2_fold_change', 'p_value']]

# Obtain TRS results for differential traits
trait_id_list = trs_diff_df_top["id"].unique().tolist()
del trs_diff_df_top

# Export differential trait information
trait_info_by_tissue_type = trait_info[trait_info["f_trait_id"].isin(trait_id_list)]
trait_info_by_tissue_type.to_excel(f"{file_output}/trs_diff_filter_trs_by_tissue_type.xlsx")
del trait_info_by_tissue_type

trs_diff_adata = trs[:, trait_id_list]
del trait_id_list
sciv.fl.save_h5ad(trs_diff_adata, f"{file_output}/trs_diff_filter_trs_by_tissue_type.h5ad")
# trs_diff_adata = sciv.fl.read_h5ad(f"{file_output}/trs_diff_filter_trs_by_tissue_type.h5ad")

# Grouping values based on organizational type
trs_diff_tissue_adata = sciv.pp.adata_group(trs_diff_adata, "tissue")
sciv.fl.save_h5ad(trs_diff_tissue_adata, f"{file_output}/trs_diff_filter_trs_by_tissue_group_tissue_type.h5ad")
# trs_diff_tissue_adata = sciv.fl.read_h5ad(f"{file_output}/trs_diff_filter_trs_by_tissue_group_tissue_type.h5ad")

# Grouping values based on cell types
trs_diff_adata.obs["tissue__cell_type"] = trs_diff_adata.obs["tissue"].astype(str) + "__" + trs_diff_adata.obs["cell_type"].astype(str)
trs_diff_cell_type_adata = sciv.pp.adata_group(trs_diff_adata, "tissue__cell_type")
del trs_diff_adata
trs_diff_cell_type_adata.obs["tissue"] = trs_diff_cell_type_adata.obs["tissue__cell_type"].str.split("__", expand=True)[0]
trs_diff_cell_type_adata.obs["cell_type"] = trs_diff_cell_type_adata.obs["tissue__cell_type"].str.split("__", expand=True)[1]
sciv.fl.save_h5ad(trs_diff_cell_type_adata, f"{file_output}/trs_diff_filter_trs_by_tissue_group_cell_type.h5ad")
# trs_diff_cell_type_adata = sciv.fl.read_h5ad(f"{file_output}/trs_diff_filter_trs_by_tissue_group_cell_type.h5ad")

sciv.pl.heatmap_annotation(
    adata=trs_diff_tissue_adata.T,
    width=5,
    height=7,
    title="TRS",
    label="Mean TRS",
    is_sort=False,
    row_legend=True,
    col_legend=True,
    row_anno_label=False,
    col_anno_label=True,
    x_name="Tissue type",
    y_name="Trait",
    # row_name="f_tissue_type",
    col_name="tissue",
    # category_height=1.5,
    # row_split=3,
    # row_split_gap=0.6,
    x_label_rotation=65,
    cluster_method="median",
    cluster_metric="euclidean",
    # row_cluster=True,
    # col_cluster=True,
    label_size=9,
    fontsize=9,
    # cmap="viridis",
    cmap="Oranges",
    # x_label_rotation=0,
    # y_label_rotation=0,
    row_show_names=True,
    col_show_names=True,
    output=f"{plot_output}/heatmap_trs_diff_mean.png"
)
del trs_diff_tissue_adata

sciv.pl.heatmap_annotation(
    adata=trs_diff_cell_type_adata.T,
    width=5,
    height=7,
    title="TRS",
    label="Mean TRS",
    is_sort=False,
    row_legend=True,
    col_legend=True,
    row_anno_label=False,
    col_anno_label=True,
    x_name="Cell type",
    y_name="Trait",
    # row_name="f_tissue_type",
    col_name="tissue",
    # category_height=1.5,
    # row_split=3,
    # row_split_gap=0.6,
    x_label_rotation=65,
    cluster_method="median",
    cluster_metric="euclidean",
    # row_cluster=True,
    # col_cluster=True,
    label_size=9,
    fontsize=9,
    # cmap="viridis",
    cmap="Oranges",
    # x_label_rotation=0,
    # y_label_rotation=0,
    row_show_names=True,
    col_show_names=True,
    output=f"{plot_output}/heatmap_trs_diff_cell_type_mean.png"
)
del trs_diff_cell_type_adata

trs.obs["tissue__cell_type"] = trs.obs["tissue"].astype(str) + "__" + trs.obs["cell_type"].astype(str)

# Differences in cell types
trs_diff = sciv.pp.get_difference_genes(trs, "tissue__cell_type")
trs_diff.var.index.name = 'index'
sciv.fl.save_h5ad(trs_diff, f"{file_output}/trs_difference_trait_by_cell_type.h5ad")
# trs_diff = sciv.fl.read_h5ad(f"{file_output}/trs_difference_trait_by_cell_type.h5ad")

# Convert AnnData to DataFrame format
trs_diff_df = sciv.pp.adata_map_df(trs_diff, "log2_fold_change", layer="log2_fold_change")
trs_diff_df["p_value"] = sciv.pp.adata_map_df(trs_diff, "p_value", layer="p_value")["p_value"]
del trs_diff

# Obtain traits with differences
trs_diff_df_top = trs_diff_df[(trs_diff_df["log2_fold_change"] >= 2.0) & (trs_diff_df["p_value"] <= 0.01)]
del trs_diff_df
trs_diff_df_top = trs_diff_df_top[["tissue__cell_type", "id", 'log2_fold_change', 'p_value']]

# Obtain TRS results for differential traits
trait_id_list = trs_diff_df_top["id"].unique().tolist()
del trs_diff_df_top, trs_diff_df_top
# Export differential trait information
trait_info_by_cell_type = trait_info[trait_info["f_trait_id"].isin(trait_id_list)]
trait_info_by_cell_type.to_excel(f"{file_output}/trs_diff_filter_trs_by_cell_type.xlsx")
del trait_info_by_cell_type

trs_diff_adata = trs[:, trait_id_list]
del trait_id_list
sciv.fl.save_h5ad(trs_diff_adata, f"{file_output}/trs_diff_filter_trs_by_cell_type.h5ad")
# trs_diff_adata = sciv.fl.read_h5ad(f"{file_output}/trs_diff_filter_trs_by_cell_type.h5ad")

# Grouping values based on organizational type
trs_diff_tissue_adata = sciv.pp.adata_group(trs_diff_adata, "tissue")
sciv.fl.save_h5ad(trs_diff_tissue_adata, f"{file_output}/trs_diff_filter_trs_by_cell_type_group_tissue.h5ad")
# trs_diff_tissue_adata = sciv.fl.read_h5ad(f"{file_output}/trs_diff_filter_trs_by_cell_type_group_tissue.h5ad")

# Grouping values based on cell types
trs_diff_adata.obs["tissue__cell_type"] = trs_diff_adata.obs["tissue"].astype(str) + "__" + trs_diff_adata.obs["cell_type"].astype(str)
trs_diff_cell_type_adata = sciv.pp.adata_group(trs_diff_adata, "tissue__cell_type")
del trs_diff_adata
trs_diff_cell_type_adata.obs["tissue"] = trs_diff_cell_type_adata.obs["tissue__cell_type"].str.split("__", expand=True)[0]
trs_diff_cell_type_adata.obs["cell_type"] = trs_diff_cell_type_adata.obs["tissue__cell_type"].str.split("__", expand=True)[1]
sciv.fl.save_h5ad(trs_diff_cell_type_adata, f"{file_output}/trs_diff_filter_trs_by_cell_type_group_cell_type.h5ad")
# trs_diff_cell_type_adata = sciv.fl.read_h5ad(f"{file_output}/trs_diff_filter_trs_by_cell_type_group_cell_type.h5ad")

sciv.pl.heatmap_annotation(
    adata=trs_diff_tissue_adata.T,
    width=5,
    height=7,
    title="TRS",
    label="Mean TRS",
    is_sort=False,
    row_legend=True,
    col_legend=True,
    row_anno_label=False,
    col_anno_label=True,
    x_name="Tissue type",
    y_name="Trait",
    # row_name="f_tissue_type",
    col_name="tissue",
    # category_height=1.5,
    # row_split=3,
    # row_split_gap=0.6,
    x_label_rotation=65,
    cluster_method="median",
    cluster_metric="euclidean",
    # row_cluster=True,
    # col_cluster=True,
    label_size=9,
    fontsize=9,
    # cmap="viridis",
    cmap="Oranges",
    # x_label_rotation=0,
    # y_label_rotation=0,
    row_show_names=True,
    col_show_names=True,
    output=f"{plot_output}/heatmap_trs_diff_mean_by_cell_type_show_tissue.png"
)
del trs_diff_tissue_adata

sciv.pl.heatmap_annotation(
    adata=trs_diff_cell_type_adata.T,
    width=5,
    height=7,
    title="TRS",
    label="Mean TRS",
    is_sort=False,
    row_legend=True,
    col_legend=True,
    row_anno_label=False,
    col_anno_label=True,
    x_name="Cell type",
    y_name="Trait",
    # row_name="f_tissue_type",
    col_name="tissue",
    # category_height=1.5,
    # row_split=3,
    # row_split_gap=0.6,
    x_label_rotation=65,
    cluster_method="median",
    cluster_metric="euclidean",
    # row_cluster=True,
    # col_cluster=True,
    label_size=9,
    fontsize=9,
    # cmap="viridis",
    cmap="Oranges",
    # x_label_rotation=0,
    # y_label_rotation=0,
    row_show_names=True,
    col_show_names=True,
    output=f"{plot_output}/heatmap_trs_diff_mean_by_cell_type_show_cell.png"
)
del trs_diff_cell_type_adata

