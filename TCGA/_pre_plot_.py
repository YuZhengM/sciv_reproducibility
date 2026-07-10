# -*- coding: UTF-8 -*-

import colorsys
import os.path

from matplotlib import pyplot as plt
import matplotlib.colors as mcolors
from anndata import AnnData
import sciv

file = sciv.ul.file_method("TCGA")

base_path: str = "/work/home/ac1dyrvmyl/keti"

data_path: str = f"{base_path}/topic/result/TCGA/data"
plot_output = f"{base_path}/topic/plot/TCGA/feat"

sc_atac = sciv.fl.read_h5ad(os.path.join(data_path, "sc_atac.h5ad"))
sc_atac_umap = sciv.tl.umap(sc_atac.obsm['latent'], n_components=3)
sc_atac.obs['umap3d_1'] = sc_atac_umap[:, 0]
sc_atac.obs['umap3d_2'] = sc_atac_umap[:, 1]
sc_atac.obs['umap3d_3'] = sc_atac_umap[:, 2]
sciv.fl.save_h5ad(sc_atac, f"{data_path}/sc_atac_with_cell_type_3d.h5ad")

trs = sciv.fl.read_h5ad(os.path.join(data_path, "trs.h5ad"))

trs_finish = AnnData(trs.X, obs=trs.obs, var=trs.var)
trs_finish.obs['umap3d_1'] = sc_atac_umap[:, 0]
trs_finish.obs['umap3d_2'] = sc_atac_umap[:, 1]
trs_finish.obs['umap3d_3'] = sc_atac_umap[:, 2]
sciv.fl.save_h5ad(trs_finish, f"{data_path}/trs_with_cell_type_3d.h5ad")

cancer_type_trs = sciv.pp.adata_group(trs_finish, "cancer_type")
sciv.fl.save_h5ad(cancer_type_trs, f"{data_path}/cancer_type_trs_finish.h5ad")

trs_finish.obs["cancer_cell_type"] = trs_finish.obs["cancer_type"].astype(str) + "__" + trs_finish.obs["cell_type"].astype(str)
cell_type_trs = sciv.pp.adata_group(trs_finish, "cancer_cell_type")
sciv.fl.save_h5ad(cell_type_trs, f"{data_path}/cell_type_trs_finish.h5ad")

# trs_finish = sciv.fl.read_h5ad(f"{data_path}/trs_with_cell_type_3d.h5ad")
# tissue_type_trs = sciv.fl.read_h5ad(f"{data_path}/cancer_type_trs_finish.h5ad")
# cell_type_trs = sciv.fl.read_h5ad(f"{data_path}/cell_type_trs_finish.h5ad")

_output_: str = f"{plot_output}/cluster"
file.makedirs(_output_)

cell_anno = trs_finish.obs.copy()
cell_anno["cancer_type__cell_type"] = cell_anno["cancer_type"].astype(str) + "__" + cell_anno["cell_type"].astype(str)

categories = cell_anno["cancer_type__cell_type"].unique()

def gradient_color(base_hex, index, total):
    """在 HLS 空间做平滑亮度渐变，保持色相和饱和度不变"""
    rgb = mcolors.to_rgb(base_hex)
    h, l, s = colorsys.rgb_to_hls(*rgb)
    # 亮度范围：0.30(较暗) → 0.78(较亮)，避免过暗或过白
    l_min, l_max = 0.30, 0.78
    new_l = l_min + (index / max(total - 1, 1)) * (l_max - l_min)
    return colorsys.hls_to_rgb(h, new_l, s)

# 柔和现代的8色配色
cancer_base_colors = {
    'BRCA': '#4393C3',  # 柔红
    'SKCM': '#D6604D',  # 柔蓝
    'COAD': '#5AAE61',  # 柔绿
    'BLCA': '#9970AB',  # 柔紫
    'GBMx': '#F4A582',  # 柔橙
    'KIRC': '#8C6D5C',  # 柔棕
    'LUAD': '#C994C7',  # 柔粉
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

fig, ax = sciv.pl.scatter_3d(
    cell_anno,
    "umap3d_1",
    "umap3d_2",
    "umap3d_3",
    "cancer_type__cell_type",
    "UMAP1",
    "UMAP2",
    "UMAP3",
    "scATAC-seq cell type 3D",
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

sciv.ul.plot_end(fig, output=f"{_output_}/sc_atac_cell_type_umap.png", close=False)
sciv.ul.plot_end(fig, output=f"{_output_}/sc_atac_cell_type_umap.pdf")

cancer_categories = sorted(cell_anno["cancer_type"].unique())
cancer_colors_list = [cancer_base_colors[ct] for ct in cancer_categories]
cmap_cancer_obj = mcolors.ListedColormap(cancer_colors_list, name='cancer_type_cmap')

fig, ax = sciv.pl.scatter_3d(
    cell_anno,
    "umap3d_1",
    "umap3d_2",
    "umap3d_3",
    "cancer_type",
    "UMAP1",
    "UMAP2",
    "UMAP3",
    "scATAC-seq cancer type 3D",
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

plt.legend(title='Cancer type', fontsize=4, title_fontsize=5, bbox_to_anchor=(1.05, 1), loc='upper left')
sciv.ul.plot_end(fig, output=f"{_output_}/sc_atac_cancer_type_umap.png", close=False)
sciv.ul.plot_end(fig, output=f"{_output_}/sc_atac_cancer_type_umap.pdf")

sciv.ul.fig, sciv.ul.ax = plt.subplots(figsize=(2, 2))
fig, _ = sciv.pl.scatter(
    cell_anno,
    x="latent_umap1",
    y="latent_umap2",
    hue="cancer_type__cell_type",
    is_text=True,
    size=0.1,
    text_fontsize=3,
    type_colors=colors_list,
    text_lw=0.3,
    close=False
)
plt.legend(title='Cell type', fontsize=4, title_fontsize=5, bbox_to_anchor=(1.05, 1), loc='upper left')
sciv.ul.plot_end(fig, x_name="UMAP1", y_name="UMAP2", output=f"{_output_}/atac_umap_text_cell_type.png", close=False)
sciv.ul.plot_end(fig, x_name="UMAP1", y_name="UMAP2", output=f"{_output_}/atac_umap_text_cell_type.pdf")

sciv.ul.fig, sciv.ul.ax = plt.subplots(figsize=(2, 2))
fig, _ = sciv.pl.scatter(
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
plt.legend(title='Cancer type', fontsize=4, title_fontsize=5, bbox_to_anchor=(1.05, 1), loc='upper left')
sciv.ul.plot_end(fig, x_name="UMAP1", y_name="UMAP2", output=f"{_output_}/atac_umap_text_cancer_type.png", close=False)
sciv.ul.plot_end(fig, x_name="UMAP1", y_name="UMAP2", output=f"{_output_}/atac_umap_text_cancer_type.pdf")
