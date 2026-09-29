# -*- coding: UTF-8 -*-

import colorsys
import os.path

from matplotlib import pyplot as plt
import matplotlib.colors as mcolors
from anndata import AnnData
import sciv
from matplotlib.backends.backend_pdf import PdfPages

file = sciv.ul.file_method("CAD_E-MTAB-12919")

base_path: str = "/work/home/ac1dyrvmyl/keti"

data_path: str = f"{base_path}/topic/result/E-MTAB-12919/data"
plot_output = f"{base_path}/topic/plot/E-MTAB-12919/feat"

sc_atac = sciv.fl.read_h5ad(os.path.join(data_path, "sc_atac.h5ad"))
sc_atac_umap = sciv.tl.umap(sc_atac.obsm['latent'], n_components=3)
sc_atac.obs['umap3d_1'] = sc_atac_umap[:, 0]
sc_atac.obs['umap3d_2'] = sc_atac_umap[:, 1]
sc_atac.obs['umap3d_3'] = sc_atac_umap[:, 2]
sciv.fl.save_h5ad(sc_atac, f"{data_path}/sc_atac_with_cell_type_3d.h5ad")

trs = sciv.fl.read_h5ad(os.path.join(data_path, "trs.h5ad"))

trs_finish = AnnData(trs.X, obs=trs.obs, var=trs.var)
trs_finish.layers["tre"] = trs.layers["tre"]
trs_finish.obs['umap3d_1'] = sc_atac_umap[:, 0]
trs_finish.obs['umap3d_2'] = sc_atac_umap[:, 1]
trs_finish.obs['umap3d_3'] = sc_atac_umap[:, 2]
sciv.fl.save_h5ad(trs_finish, f"{data_path}/trs_with_cell_type_3d.h5ad")
# trs_finish = sciv.fl.read_h5ad(f"{data_path}/trs_with_cell_type_3d.h5ad")

_output_: str = f"{plot_output}/cluster"
file.makedirs(_output_)

cell_anno = trs_finish.obs.copy()
cell_anno["cell_type__cell_state"] = cell_anno["cell_type"].astype(str) + "__" + cell_anno["cell_state"].astype(str)
cell_anno.sort_values("cell_type__cell_state", inplace=True)

categories = cell_anno["cell_type__cell_state"].unique()

def generate_distinct_colors(base_colors, categories_):
    color_dict_ = {}
    l_min, l_max = 0.25, 0.85
    for cell_type, base_hex in base_colors.items():
        cell_type_cells = sorted(
            [c for c in categories_ if c.startswith(cell_type + '__')],
            key=lambda x: x.split('__')[1]
        )
        n = len(cell_type_cells)
        if n == 0:
            continue
        rgb = mcolors.to_rgb(base_hex)
        _, l_base, _ = colorsys.rgb_to_hls(*rgb)
        l_base = max(l_min, min(l_max, l_base))
        l_first = min(l_max, l_base + 0.05)
        for i, cc in enumerate(cell_type_cells):
            if n == 1:
                new_l = l_first
            else:
                new_l = l_first + (i / (n - 1)) * (l_max - l_first)
            rgb = mcolors.to_rgb(base_hex)
            h, _, s = colorsys.rgb_to_hls(*rgb)
            h_shift = (i / max(n, 1)) * 0.1
            new_h = (h + h_shift) % 1.0
            new_s = s * (0.5 + 0.1 * (i / max(n, 1)))
            color_dict_[cc] = colorsys.hls_to_rgb(new_h, new_l, new_s)
    return color_dict_

cell_type_base_colors = {
    'Ventricular Cardiomyocyte':  '#e31919', # (心室肌)
    'Atrial Cardiomyocyte':       '#e319d5', # (心房肌)
    'Fibroblast':                 '#3419e3', # (成纤维细胞)
    'Adipocyte':                  '#19c1e3', # (脂肪)
    'Myeloid':                    '#19e348', # (髓系)
    'Endothelial cell':           '#a3e319', # (内皮)
    'Neural cell':                '#e36a19', # (神经)
    'Lymphatic Endothelial cell': '#e3c519', # (淋巴内皮)
    'Mural cell':                 '#9219e3', # (壁细胞)
    'Lymphoid':                   '#1966e3', # (淋巴)
    'Mast cell':                  '#820e54', # (肥大细胞)
    'Mesothelial cell':           '#0e824a', # (间皮)
}

color_dict = generate_distinct_colors(cell_type_base_colors, categories)

# 转换为 ListedColormap（按字母排序，与 matplotlib 内部分类编码一致）
sorted_categories = sorted(categories)
colors_list = [color_dict[cat] for cat in sorted_categories]
cmap_obj = mcolors.ListedColormap(colors_list, name='cell_state_cmap')

ax = sciv.pl.scatter_3d(
    cell_anno,
    "umap3d_1",
    "umap3d_2",
    "umap3d_3",
    "cell_type__cell_state",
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

sciv.ul.plot_end(output=f"{_output_}/sc_atac_cell_state_umap.pdf", close=False)

# 获取当前图例
legend = ax.get_legend()
handles = legend.legend_handles
labels = [text.get_text() for text in legend.get_texts()]

fig_legend = plt.figure(figsize=(8, 6))
ax_legend = fig_legend.add_subplot(111)
ax_legend.legend(handles, labels, title=legend.get_title().get_text())
ax_legend.axis('off')

with PdfPages(f"{_output_}/sc_atac_cell_state_legend.pdf") as pdf:
    pdf.savefig(fig_legend, bbox_inches='tight')

plt.close(fig_legend)

ax.get_legend().remove()
plt.savefig(f"{_output_}/sc_atac_cell_state_umap.png", dpi=300)
plt.close()

# 获取当前图例
legend = ax.get_legend()
handles = legend.legend_handles
labels = [text.get_text() for text in legend.get_texts()]

fig_legend = plt.figure(figsize=(8, 6))
ax_legend = fig_legend.add_subplot(111)
ax_legend.legend(handles, labels, title=legend.get_title().get_text())
ax_legend.axis('off')

with PdfPages(f"{_output_}/sc_atac_cell_state_legend.pdf") as pdf:
    pdf.savefig(fig_legend, bbox_inches='tight')

plt.close()

# 颜色对应且柔和
cell_type_soft_colors = {
    'Ventricular Cardiomyocyte': '#bf6161',
    'Atrial Cardiomyocyte': '#bf61b8',
    'Fibroblast': '#6e61bf',
    'Adipocyte': '#61afbf',
    'Myeloid': '#61bf77',
    'Endothelial cell': '#a1bf61',
    'Neural cell': '#bf8761',
    'Lymphatic Endothelial cell': '#bfb161',
    'Mural cell': '#9961bf',
    'Lymphoid': '#6185bf',
    'Mast cell': '#bf89a9',
    'Mesothelial cell': '#89bfa5',
}

cell_type_categories = sorted(cell_anno["cell_type"].unique())
cell_type_colors_list = [cell_type_soft_colors[ct] for ct in cell_type_categories]
cmap_cell_type_obj = mcolors.ListedColormap(cell_type_colors_list, name='cell_type_cmap')

ax = sciv.pl.scatter_3d(
    cell_anno,
    "umap3d_1",
    "umap3d_2",
    "umap3d_3",
    "cell_type",
    "UMAP1",
    "UMAP2",
    "UMAP3",
    cmap=cmap_cell_type_obj,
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
sciv.ul.plot_end(output=f"{_output_}/sc_atac_cell_type_umap.png")

sciv.ul.fig, sciv.ul.ax = plt.subplots(figsize=(2, 2))
sciv.pl.scatter(
    cell_anno,
    x="latent_umap1",
    y="latent_umap2",
    hue="cell_type__cell_state",
    size=0.01,
    text_fontsize=3,
    type_colors=colors_list,
    text_lw=0.3,
    close=False
)
plt.legend(fontsize=4, title_fontsize=5, bbox_to_anchor=(1.05, 1), markerscale=10)
sciv.ul.plot_end(x_name="UMAP1", y_name="UMAP2", output=f"{_output_}/atac_umap_text_cell_state.png", close=False)
sciv.ul.plot_end(x_name="UMAP1", y_name="UMAP2", output=f"{_output_}/atac_umap_text_cell_state.pdf")

sciv.ul.fig, sciv.ul.ax = plt.subplots(figsize=(2, 2))
sciv.pl.scatter(
    cell_anno,
    x="latent_umap1",
    y="latent_umap2",
    hue="cell_type",
    size=0.01,
    type_colors=cell_type_colors_list,
    close=False
)
plt.legend(fontsize=4, title_fontsize=5, bbox_to_anchor=(1.05, 1), markerscale=10)
sciv.ul.plot_end(x_name="UMAP1", y_name="UMAP2", output=f"{_output_}/atac_umap_text_cell_type.png", close=False)
sciv.ul.plot_end(x_name="UMAP1", y_name="UMAP2", output=f"{_output_}/atac_umap_text_cell_type.pdf")
