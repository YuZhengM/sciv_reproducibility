# -*- coding: UTF-8 -*-

import colorsys
import os.path

from matplotlib import pyplot as plt
import matplotlib.colors as mcolors
from anndata import AnnData
import sciv

file = sciv.ul.file_method("33184180")

base_path: str = "/work/home/ac1dyrvmyl/keti"

data_path: str = f"{base_path}/topic/result/33184180/data"
plot_output = f"{base_path}/topic/plot/33184180/feat"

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

tissue_type_trs = sciv.pp.adata_group(trs_finish, "tissue")
sciv.fl.save_h5ad(tissue_type_trs, f"{data_path}/tissue_type_trs_finish.h5ad")

trs_finish.obs["tissue_cell_type"] = trs_finish.obs["tissue"].astype(str) + "__" + trs_finish.obs["cell_type"].astype(str)
cell_type_trs = sciv.pp.adata_group(trs_finish, "tissue_cell_type")
sciv.fl.save_h5ad(cell_type_trs, f"{data_path}/cell_type_trs_finish.h5ad")

# trs_finish = sciv.fl.read_h5ad(f"{data_path}/trs_with_cell_type_3d.h5ad")
# tissue_type_trs = sciv.fl.read_h5ad(f"{data_path}/tissue_type_trs_finish.h5ad")
# cell_type_trs = sciv.fl.read_h5ad(f"{data_path}/cell_type_trs_finish.h5ad")

_output_: str = f"{plot_output}/cluster"
file.makedirs(_output_)

cell_anno = trs_finish.obs.copy()
cell_anno["tissue_cell_type"] = cell_anno["tissue"].astype(str) + "__" + cell_anno["cell_type"].astype(str)

categories = cell_anno["tissue_cell_type"].unique()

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

# 转换为 ListedColormap（按字母排序，与 matplotlib 内部分类编码一致）
sorted_categories = sorted(categories)
colors_list = [color_dict[cat] for cat in sorted_categories]
cmap_obj = mcolors.ListedColormap(colors_list, name='cancer_cell_type_cmap')

fig, ax = sciv.pl.scatter_3d(
    cell_anno,
    "umap3d_1",
    "umap3d_2",
    "umap3d_3",
    "tissue_cell_type",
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

sciv.ul.plot_end(fig, output=f"{_output_}/sc_atac_cell_type_umap.pdf", close=False)
ax.get_legend().set_visible(False)
sciv.ul.plot_end(fig, output=f"{_output_}/sc_atac_cell_type_umap.png", close=False)


sciv.pl.scatter_3d(
    cell_anno,
    "umap3d_1",
    "umap3d_2",
    "umap3d_3",
    "cancer_type",
    "UMAP1",
    "UMAP2",
    "UMAP3",
    "scATAC-seq cancer type 3D",
    size=0.001,
    output=f"{_output_}/sc_atac_cancer_type_umap.png"
)

sciv.ul.fig, sciv.ul.ax = plt.subplots(figsize=(2, 2))
fig, _ = sciv.pl.scatter(
    trs.obs,
    x="latent_umap1",
    y="latent_umap2",
    hue="cell_type",
    is_text=True,
    size=0.5,
    text_fontsize=3,
    text_lw=0.3,
    close=False
)
plt.legend(title='cell type', fontsize=4, title_fontsize=5, bbox_to_anchor=(1.05, 1), loc='upper left')
sciv.ul.plot_end(fig, x_name="UMAP1", y_name="UMAP2", output=f"{_output_}/atac_umap_text_cell_type.pdf")

sciv.ul.fig, sciv.ul.ax = plt.subplots(figsize=(2, 2))
fig, _ = sciv.pl.scatter(
    trs.obs,
    x="latent_umap1",
    y="latent_umap2",
    hue="cancer_type",
    is_text=True,
    size=0.5,
    text_fontsize=3,
    text_lw=0.3,
    close=False
)
plt.legend(title='cell type', fontsize=4, title_fontsize=5, bbox_to_anchor=(1.05, 1), loc='upper left')
sciv.ul.plot_end(fig, x_name="UMAP1", y_name="UMAP2", output=f"{_output_}/atac_umap_text_cancer_type.pdf")
