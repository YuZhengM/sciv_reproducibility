# -*- coding: UTF-8 -*-

import colorsys

import pandas as pd
from matplotlib import pyplot as plt
import matplotlib.colors as mcolors
import sciv
from matplotlib.backends.backend_pdf import PdfPages

file = sciv.ul.file_method("TCGA")

# base_path: str = "/work/home/ac1dyrvmyl/keti"
base_path: str = "/public/home/lcq/yuzhengmin/data//keti"

data_path: str = f"{base_path}/topic/result/TCGA/data"
plot_output = f"{base_path}/topic/plot/TCGA/feat"

file_output: str = f"{base_path}/topic/result/TCGA/data/difference"
trs_cell_trait = sciv.fl.read_h5ad(f"{file_output}/trs_diff_filter_trait.h5ad")

_output_: str = f"{plot_output}/cluster_along"
file.makedirs(_output_)

cell_anno = trs_cell_trait.var.copy()

categories = cell_anno["cancer_type__cell_type"].unique()

def gradient_color(base_hex, index, total):
    """在 HLS 空间做平滑亮度渐变，保持色相和饱和度不变"""
    rgb = mcolors.to_rgb(base_hex)
    h, l, s = colorsys.rgb_to_hls(*rgb)
    # 亮度范围：0.30(较暗) → 0.78(较亮)，避免过暗或过白
    l_min, l_max = 0.30, 0.78
    new_l = l_min + (index / max(total - 1, 1)) * (l_max - l_min)
    return colorsys.hls_to_rgb(h, new_l, s)

cancer_base_colors = {
    'BRCA': '#4393C3',  # 柔蓝
    'SKCM': '#D6604D',  # 柔红
    'COAD': '#5AAE61',  # 柔绿
    'BLCA': '#9970AB',  # 柔紫
    'GBMx': '#cdcc8a',  # 柔褐
    'LUAD': '#8C6D5C',  # 柔土棕
    'KIRC': '#7e98e7',  # 柔亮蓝
    'KIRP': '#5C6770',  # 柔灰蓝
}

# 生成颜色字典
color_dict = {}
for cancer in cancer_base_colors:
    base = cancer_base_colors[cancer]
    # 关键修正：对细胞类型按名称排序，保证亮度渐变是连续的
    cancer_cells = sorted(
        [c for c in categories if c.startswith(cancer + '__')],
        key=lambda x: x.split('__')[1]
    )
    n = len(cancer_cells)
    for i, cc in enumerate(cancer_cells):
        color_dict[cc] = gradient_color(base, i, n)

# 转换为 ListedColormap（按字母排序，与 matplotlib 内部分类编码一致）
sorted_categories = sorted(categories)
colors_list = [color_dict[cat] for cat in sorted_categories]
cmap_obj = mcolors.ListedColormap(colors_list, name='cancer_cell_type_cmap')

ax = sciv.pl.scatter_3d(
    cell_anno,
    "umap3d_1",
    "umap3d_2",
    "umap3d_3",
    "cancer_type__cell_type",
    "UMAP1",
    "UMAP2",
    "UMAP3",
    cmap=cmap_obj,
    size=0.001,
    close=False
)

x_min, x_max = ax.get_xlim()
y_min, y_max = ax.get_ylim()
z_min, z_max = ax.get_zlim()

ax.set_xlim(x_min * 0.9, x_max * 0.9)
ax.set_ylim(y_min * 0.7, y_max * 0.9)
ax.set_zlim(z_min * 0.9, z_max * 0.9)

sciv.ul.plot_end(output=f"{_output_}/sc_atac_cell_type_umap.pdf", close=False)

# 获取当前图例
legend = ax.get_legend()
handles = legend.legend_handles
labels = [text.get_text() for text in legend.get_texts()]

fig_legend = plt.figure(figsize=(8, 6))
ax_legend = fig_legend.add_subplot(111)
ax_legend.legend(handles, labels, title=legend.get_title().get_text())
ax_legend.axis('off')

with PdfPages(f"{_output_}/sc_atac_cell_type_legend.pdf") as pdf:
    pdf.savefig(fig_legend, bbox_inches='tight')

plt.close(fig_legend)

ax.get_legend().remove()
plt.savefig(f"{_output_}/sc_atac_cell_type_umap.png", dpi=300)
plt.close()

cancer_categories = sorted(cell_anno["cancer_type"].unique())
cancer_colors_list = [cancer_base_colors[ct] for ct in cancer_categories]
cmap_cancer_obj = mcolors.ListedColormap(cancer_colors_list, name='cancer_type_cmap')

ax = sciv.pl.scatter_3d(
    cell_anno,
    "umap3d_1",
    "umap3d_2",
    "umap3d_3",
    "cancer_type",
    "UMAP1",
    "UMAP2",
    "UMAP3",
    cmap=cmap_cancer_obj,
    size=0.001,
    close=False
)

x_min, x_max = ax.get_xlim()
y_min, y_max = ax.get_ylim()
z_min, z_max = ax.get_zlim()

ax.set_xlim(x_min * 0.9, x_max * 0.9)
ax.set_ylim(y_min * 0.7, y_max * 0.9)
ax.set_zlim(z_min * 0.9, z_max * 0.9)

sciv.ul.plot_end(output=f"{_output_}/sc_atac_cancer_type_umap.pdf", close=False)
sciv.ul.plot_end(output=f"{_output_}/sc_atac_cancer_type_umap.png")

sciv.ul.fig, sciv.ul.ax = plt.subplots(figsize=(2, 2))
sciv.pl.scatter(
    cell_anno,
    x="latent_umap1",
    y="latent_umap2",
    hue="cancer_type__cell_type",
    size=0.1,
    type_colors=colors_list,
    close=False
)
plt.legend(fontsize=4, title_fontsize=5, bbox_to_anchor=(1.05, 1), markerscale=10)
sciv.ul.plot_end(x_name="UMAP1", y_name="UMAP2", output=f"{_output_}/atac_umap_text_cell_type.png", close=False)
sciv.ul.plot_end(x_name="UMAP1", y_name="UMAP2", output=f"{_output_}/atac_umap_text_cell_type.pdf")

sciv.ul.fig, sciv.ul.ax = plt.subplots(figsize=(2, 2))
sciv.pl.scatter(
    cell_anno,
    x="latent_umap1",
    y="latent_umap2",
    hue="cancer_type",
    is_text=True,
    size=0.1,
    text_fontsize=3,
    type_colors=cancer_colors_list,
    text_lw=0.3,
    close=False
)
plt.legend(fontsize=4, title_fontsize=5, bbox_to_anchor=(1.05, 1), markerscale=10)
sciv.ul.plot_end(x_name="UMAP1", y_name="UMAP2", output=f"{_output_}/atac_umap_text_cancer_type.png", close=False)
sciv.ul.plot_end(x_name="UMAP1", y_name="UMAP2", output=f"{_output_}/atac_umap_text_cancer_type.pdf")


# ==================== SKCM 亚群聚类画图 ====================
_output_skcm_: str = f"{_output_}/SKCM"
file.makedirs(_output_skcm_)

# 1. 筛选 SKCM 细胞
skcm_anno = cell_anno[cell_anno["cancer_type"] == "SKCM"].copy()
skcm_anno["cancer_type__cell_type"] = skcm_anno["cancer_type__cell_type"].astype(str)

skcm_categories = skcm_anno["cancer_type__cell_type"].unique()
sciv.ul.log("plot_cluster").info(f"SKCM cell types: {len(skcm_categories)}")

# 2. SKCM 内部按细胞类型做亮度渐变配色（继承 SKCM 基色 #D6604D）
skcm_base_color = cancer_base_colors['SKCM']  # '#D6604D'
skcm_cells = sorted(
    skcm_categories,
    key=lambda x: x.split('__')[1]  # 按细胞类型名排序，保证渐变连续
)
skcm_colors_list = [
    gradient_color(skcm_base_color, i, len(skcm_cells))
    for i in range(len(skcm_cells))
]
cmap_skcm_obj = mcolors.ListedColormap(
    skcm_colors_list, name='skcm_cell_type_cmap'
)

# 3. SKCM 3D UMAP
ax = sciv.pl.scatter_3d(
    skcm_anno,
    "umap3d_1",
    "umap3d_2",
    "umap3d_3",
    "cancer_type__cell_type",
    "UMAP1",
    "UMAP2",
    "UMAP3",
    cmap=cmap_skcm_obj,
    size=0.001,
    close=False
)

x_min, x_max = ax.get_xlim()
y_min, y_max = ax.get_ylim()
z_min, z_max = ax.get_zlim()

ax.set_xlim(x_min * 0.9, x_max * 0.9)
ax.set_ylim(y_min * 0.7, y_max * 0.9)
ax.set_zlim(z_min * 0.9, z_max * 0.9)

sciv.ul.plot_end(output=f"{_output_skcm_}/sc_atac_skcm_cell_type_umap.pdf", close=False)

# 4. SKCM 2D latent UMAP（带文字标注）
sciv.ul.fig, sciv.ul.ax = plt.subplots(figsize=(2, 2))
sciv.pl.scatter(
    skcm_anno,
    x="umap3d_1",
    y="umap3d_2",
    hue="cancer_type__cell_type",
    is_text=True,
    size=0.1,
    text_fontsize=3,
    text_lw=0.3,
    type_colors=skcm_colors_list,
    close=False
)
plt.legend(fontsize=4, title_fontsize=5, bbox_to_anchor=(1.05, 1), markerscale=10)
sciv.ul.plot_end(x_name="UMAP1", y_name="UMAP2", output=f"{_output_skcm_}/skcm_umap_text_cell_type.pdf")

# 5. 对照
sciv.ul.fig, sciv.ul.ax = plt.subplots(figsize=(2, 2))
sciv.pl.scatter(
    skcm_anno,
    x="umap3d_1",
    y="umap3d_2",
    hue="cancer_type__cell_type",
    size=0.1,
    close=False
)
plt.legend(fontsize=4, title_fontsize=5, bbox_to_anchor=(1.05, 1), markerscale=10)
sciv.ul.plot_end(x_name="UMAP1", y_name="UMAP2", output=f"{_output_skcm_}/skcm_umap_control_cell_type.pdf")

# ==================== SKCM 亚群聚类画图-癌症细胞聚类图 ====================
archr_path = f"{base_path}/topic/comparison_result/scATAC/TCGA/ArchR"
archr_cancer_cell_anno = pd.read_table(f"{archr_path}/cellColData_with_UMAP_SKCM.txt", index_col=0)

skcm_cells_anno = skcm_anno[skcm_anno["cancer_type__cell_type"] == "SKCM__SKCM cells"]
skcm_cells_anno["archr_key"] = "SKCM#" + skcm_cells_anno["sample"].astype(str) + "_" + skcm_cells_anno["barcode"].astype(str)
cluster_map = archr_cancer_cell_anno["SeuratCancerClusters"].to_dict()
skcm_cells_anno["SeuratCancerClusters"] = skcm_cells_anno["archr_key"].map(cluster_map)
skcm_cells_anno["SeuratCancerClusters"] = skcm_cells_anno["SeuratCancerClusters"].fillna("Filtered").astype(str)

skcm_cells_cluster_type_colors: list = ['#2685c9', '#50aa4b', '#ffc17f', '#cf9f88', '#6fb3a8', '#b3e19b', '#aea53d',
                                        '#ff9d9f', '#f36569', '#a2d2e7', '#704ba3', '#cdb6da', '#dddddd']
skcm_cells_cluster_types = ['C1', 'C2', 'C3', 'C4', 'C5', 'C6', 'C7', 'C8', 'C9', 'C10', 'C11', 'C12', 'Filtered']

archr_cancer_cell_anno["SeuratCancerClusters"] = pd.Categorical(archr_cancer_cell_anno["SeuratCancerClusters"], categories=skcm_cells_cluster_types[:len(skcm_cells_cluster_types) - 1], ordered=True)
archr_cancer_cell_anno = archr_cancer_cell_anno.sort_values(by="SeuratCancerClusters", ascending=True)

sciv.ul.fig, sciv.ul.ax = plt.subplots(figsize=(2, 2))
sciv.pl.scatter(
    archr_cancer_cell_anno,
    x="UMAP_Dimension_1",
    y="UMAP_Dimension_2",
    hue="SeuratCancerClusters",
    type_colors=skcm_cells_cluster_type_colors[:len(skcm_cells_cluster_types) - 1],
    size=0.1,
    is_text=True,
    text_fontsize=3,
    text_lw=0.3,
    close=False
)
plt.legend(fontsize=4, title_fontsize=5, bbox_to_anchor=(1.05, 1), markerscale=10)
sciv.ul.plot_end(x_name="UMAP1 (ArchR)", y_name="UMAP2 (ArchR)", output=f"{_output_skcm_}/skcm_cells_cluster_type_archr_umap.pdf")


skcm_cells_anno["SeuratCancerClusters"] = pd.Categorical(archr_cancer_cell_anno["SeuratCancerClusters"], categories=skcm_cells_cluster_types, ordered=True)
skcm_cells_anno = archr_cancer_cell_anno.sort_values(by="SeuratCancerClusters", ascending=True)

sciv.ul.fig, sciv.ul.ax = plt.subplots(figsize=(2, 2))
sciv.pl.scatter(
    skcm_cells_anno,
    x="latent_tsne1",
    y="latent_tsne2",
    hue="SeuratCancerClusters",
    type_colors=skcm_cells_cluster_type_colors,
    size=0.1,
    is_text=True,
    text_fontsize=3,
    text_lw=0.3,
    close=False
)
plt.legend(fontsize=4, title_fontsize=5, bbox_to_anchor=(1.05, 1), markerscale=10)
sciv.ul.plot_end(x_name="UMAP1", y_name="UMAP2", output=f"{_output_skcm_}/skcm_cells_cluster_type_umap.pdf")

# SKCM 3D UMAP
ax = sciv.pl.scatter_3d(
    skcm_cells_anno,
    "umap3d_1",
    "umap3d_2",
    "umap3d_3",
    "SeuratCancerClusters",
    "UMAP1",
    "UMAP2",
    "UMAP3",
    cmap=mcolors.ListedColormap(
        skcm_cells_cluster_type_colors, name='skcm_cell_type_cmap'
    ),
    size=0.001,
    close=False
)

x_min, x_max = ax.get_xlim()
y_min, y_max = ax.get_ylim()
z_min, z_max = ax.get_zlim()

ax.set_xlim(x_min * 0.9, x_max * 0.9)
ax.set_ylim(y_min * 0.7, y_max * 0.9)
ax.set_zlim(z_min * 0.9, z_max * 0.9)

sciv.ul.plot_end(output=f"{_output_skcm_}/skcm_cells_cluster_type_umap_3d.pdf", close=False)
