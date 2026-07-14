# -*- coding: UTF-8 -*-

import colorsys

import numpy as np
import pandas as pd
import sciv
from PyComplexHeatmap import HeatmapAnnotation, anno_simple, ClusterMapPlotter
from matplotlib import pyplot as plt
import matplotlib.colors as mcolors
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

tissue_rank_index = trs.shape[1] / (trs.shape[0] / ((trs_diff.var['size'].min() + trs_diff.var['size'].max()) / 2))
mask_tissue = (
    (trs_diff.layers['log2_fold_change'] >= 1.5) &
    (trs_diff.layers['p_value'] <= 0.01) &
    (trs_diff.layers['rank_index'] < tissue_rank_index)
)

cell_type_rank_index = trs.shape[1] / (trs.shape[0] / ((trs_diff_cell_type.var['size'].min() + trs_diff_cell_type.var['size'].max()) / 2))
mask_cell_type = (
    (trs_diff_cell_type.layers['log2_fold_change'] >= 1.5) &
    (trs_diff_cell_type.layers['p_value'] <= 0.01) &
    (trs_diff_cell_type.layers['rank_index'] < cell_type_rank_index)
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

trait_info_filtered = pd.read_excel(f"{file_output}/trait_info_filtered.xlsx")
trait_label = pd.read_excel(f"{base_path}/project_code/sciv_reproducibility/33184180/data/trait_TCGA_organ_with_label.xlsx")
columns = ["ORGAN1", "ORGAN2", "ORGAN3", "ORGAN4", "ORGAN5", "ORGAN6", "ORGAN7", "ORGAN8"]

trait_label_related = trait_label[
    trait_label["ORGAN1"].isin(trs_diff_tissue_adata.obs_names) |
    trait_label["ORGAN2"].isin(trs_diff_tissue_adata.obs_names) |
    trait_label["ORGAN3"].isin(trs_diff_tissue_adata.obs_names) |
    trait_label["ORGAN4"].isin(trs_diff_tissue_adata.obs_names) |
    trait_label["ORGAN5"].isin(trs_diff_tissue_adata.obs_names) |
    trait_label["ORGAN6"].isin(trs_diff_tissue_adata.obs_names) |
    trait_label["ORGAN7"].isin(trs_diff_tissue_adata.obs_names) |
    trait_label["ORGAN8"].isin(trs_diff_tissue_adata.obs_names)
]

trait_code_list = []

for _trait_id_, _trait_code_, _tissue_ in zip(trait_info_filtered["f_trait_id"],
                                              trait_info_filtered["f_trait_code"],
                                              trait_info_filtered["tissue"]):
    _trait_label_ = trait_label_related[
        (trait_label_related["f_trait_id"] == _trait_id_) &
        (
            (trait_label_related["ORGAN1"] == _tissue_) |
            (trait_label_related["ORGAN2"] == _tissue_) |
            (trait_label_related["ORGAN3"] == _tissue_) |
            (trait_label_related["ORGAN4"] == _tissue_) |
            (trait_label_related["ORGAN5"] == _tissue_) |
            (trait_label_related["ORGAN6"] == _tissue_) |
            (trait_label_related["ORGAN7"] == _tissue_) |
            (trait_label_related["ORGAN8"] == _tissue_)
        )
    ]
    if _trait_label_.shape[0] == 0:
        continue
    if trs_diff_tissue_adata[_tissue_, _trait_code_].X.data[0] != trs_diff_tissue_adata[:, _trait_code_].X.data.max():
        continue
    trait_code_list.append(_trait_code_)














trs_cell_trait = trs[
    trs.obs.sort_values(['tissue', 'cell_type'], ascending=True).index, trs_diff_tissue_adata.var_names
].copy().T

# DataFrame
df: DataFrame = trs_cell_trait.to_df()
col_anno: DataFrame = trs_cell_trait.var.copy()

categories = col_anno["tissue__cell_type"].unique()

def gradient_color(base_hex, index, total):
    """在 HLS 空间做平滑亮度渐变，保持色相和饱和度不变"""
    rgb = mcolors.to_rgb(base_hex)
    h, l, s = colorsys.rgb_to_hls(*rgb)
    # 亮度范围：0.30(较暗) → 0.78(较亮)，避免过暗或过白
    l_min, l_max = 0.30, 0.78
    new_l = l_min + (index / max(total - 1, 1)) * (l_max - l_min)
    return colorsys.hls_to_rgb(h, new_l, s)

# 柔和现代的15色基础配色 (对应15个器官)
organ_base_colors = {
    'adrenal':   '#4C72B0',  # 柔蓝
    'cerebellum':'#DD8452',  # 柔橙
    'cerebrum':  '#55A868',  # 柔绿
    'eye':       '#C44E52',  # 柔红
    'heart':     '#8172B3',  # 柔紫
    'intestine': '#937860',  # 柔棕
    'kidney':    '#DA8BC3',  # 柔粉
    'liver':     '#8CD17D',  # 柔浅绿
    'lung':      '#64B5CD',  # 柔青
    'muscle':    '#E5AE38',  # 柔黄
    'pancreas':  '#9D7BC4',  # 柔淡紫
    'placenta':  '#E07B39',  # 柔深橙
    'spleen':    '#5E6770',  # 柔灰蓝
    'stomach':   '#B07C84',  # 柔旧红
    'thymus':    '#79A4C7',  # 柔浅蓝
}

# 生成颜色字典
color_dict = {}
for cancer in organ_base_colors:
    base = organ_base_colors[cancer]
    # 关键修正：对细胞类型按名称排序，保证亮度渐变是连续的
    cancer_cells = sorted(
        [c for c in categories if c.startswith(cancer + '__')],
        key=lambda x: x.split('__')[1]
    )
    n = len(cancer_cells)
    for i, cc in enumerate(cancer_cells):
        color_dict[cc] = gradient_color(base, i, n)

fig, ax = plt.subplots(figsize=(5, 7))

col_ha_args = {"rotation": 90}
col_ha = HeatmapAnnotation(
    CancerType=anno_simple(
        col_anno["tissue"],
        colors=organ_base_colors,
        legend=True,
        text_kws={'fontsize': 9}
    ),
    CellType=anno_simple(
        col_anno["tissue__cell_type"],
        colors=color_dict,
        legend=False
    ),
    axis=1,
    verbose=0,
    label_side='left',
    label_kws=dict(color="black", rotation=0, horizontalalignment="right")
)

ClusterMapPlotter(
    data=df,
    top_annotation=col_ha,
    label="TRS",
    xticklabels=False,
    yticklabels=False,
    cmap="Oranges",
    xlabel="Cell",
    ylabel="Trait",
    xlabel_kws=dict(color='black', fontsize=10),
    ylabel_kws=dict(color='black', fontsize=10),
    col_cluster=False,
    row_cluster=False,
    col_dendrogram=False,
    row_dendrogram=False
)

plt.title("TRS", fontsize=10)
plt.savefig(f"{plot_output}/heatmap_trs_diff_cell_mean.png", dpi=300, bbox_inches='tight', pad_inches=0.1)
plt.savefig(f"{plot_output}/heatmap_trs_diff_cell_mean.pdf", bbox_inches='tight', pad_inches=0.1)
plt.close('all')
