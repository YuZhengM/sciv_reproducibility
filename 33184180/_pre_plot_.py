# -*- coding: UTF-8 -*-

import colorsys
import os.path

from matplotlib import pyplot as plt
import matplotlib.colors as mcolors
from anndata import AnnData
import sciv
from matplotlib.backends.backend_pdf import PdfPages

file = sciv.ul.file_method("33184180")

base_path: str = "/public/home/lcq/yuzhengmin/data/keti"
# base_path: str = "/work/home/ac1dyrvmyl/keti"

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
cell_anno = trs_finish.obs.copy()
cell_anno["cell_type"] = cell_anno["cell_type"].str.replace(r'\?$', '', regex=True).astype('category')
cell_anno["cell_type"] = cell_anno["cell_type"].replace(
    "Syncytiotrophoblasts and villous cytotrophoblasts",
    "Syncytiotrophoblast and villous cytotrophoblasts"
)
cell_anno["cell_type"] = cell_anno["cell_type"].astype('category')
trs_finish.obs = cell_anno
sciv.fl.save_h5ad(trs_finish, f"{data_path}/trs_with_cell_type_3d.h5ad")
# trs_finish = sciv.fl.read_h5ad(f"{data_path}/trs_with_cell_type_3d.h5ad")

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
for tissue in organ_base_colors:
    base = organ_base_colors[tissue]
    # 关键修正：对细胞类型按名称排序，保证亮度渐变是连续的
    tissue_cells = sorted(
        [c for c in categories if c.startswith(tissue + '__')],
        key=lambda x: x.split('__')[1]
    )
    n = len(tissue_cells)
    for i, cc in enumerate(tissue_cells):
        color_dict[cc] = gradient_color(base, i, n)

# 转换为 ListedColormap（按字母排序，与 matplotlib 内部分类编码一致）
sorted_categories = sorted(categories)
colors_list = [color_dict[cat] for cat in sorted_categories]
cmap_obj = mcolors.ListedColormap(colors_list, name='tissue_cell_type_cmap')

ax = sciv.pl.scatter_3d(
    cell_anno,
    "umap3d_1",
    "umap3d_2",
    "umap3d_3",
    "tissue_cell_type",
    "UMAP1",
    "UMAP2",
    "UMAP3",
    cmap=cmap_obj,
    rasterized=True,
    antialiased=False,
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

tissue_categories = sorted(cell_anno["tissue"].unique())
tissue_colors_list = [organ_base_colors[ct] for ct in tissue_categories]
cmap_tissue_obj = mcolors.ListedColormap(tissue_colors_list, name='tissue_type_cmap')

sciv.pl.scatter_3d(
    cell_anno,
    "umap3d_1",
    "umap3d_2",
    "umap3d_3",
    "tissue",
    "UMAP1",
    "UMAP2",
    "UMAP3",
    cmap=cmap_tissue_obj,
    size=0.001,
    close=False
)

x_min, x_max = ax.get_xlim()
y_min, y_max = ax.get_ylim()
z_min, z_max = ax.get_zlim()

ax.set_xlim(x_min * 0.9, x_max * 0.9)
ax.set_ylim(y_min * 0.7, y_max * 0.9)
ax.set_zlim(z_min * 0.9, z_max * 0.9)

sciv.ul.plot_end(output=f"{_output_}/sc_atac_tissue_type_umap.pdf", close=False)
sciv.ul.plot_end(output=f"{_output_}/sc_atac_tissue_type_umap.png")

sciv.ul.fig, sciv.ul.ax = plt.subplots(figsize=(2, 2))
sciv.pl.scatter(
    cell_anno,
    x="latent_umap1",
    y="latent_umap2",
    hue="tissue_cell_type",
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
    hue="tissue",
    is_text=True,
    size=0.1,
    text_fontsize=3,
    type_colors=tissue_colors_list,
    text_lw=0.3,
    close=False
)
plt.legend(fontsize=4, title_fontsize=5, bbox_to_anchor=(1.05, 1), markerscale=10)
sciv.ul.plot_end(x_name="UMAP1", y_name="UMAP2", output=f"{_output_}/atac_umap_text_tissue_type.png", close=False)
sciv.ul.plot_end(x_name="UMAP1", y_name="UMAP2", output=f"{_output_}/atac_umap_text_tissue_type.pdf")
