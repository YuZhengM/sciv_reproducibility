# -*- coding: UTF-8 -*-

import colorsys
import os.path

from matplotlib import pyplot as plt
import matplotlib.colors as mcolors
from anndata import AnnData
import sciv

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
            new_s = s * (0.9 + 0.2 * (i / max(n, 1)))
            color_dict_[cc] = colorsys.hls_to_rgb(new_h, new_l, new_s)
    return color_dict_

cell_type_base_colors = {
    'Ventricular Cardiomyocyte': '#92C5DE',  # 柔淡蓝 (心室肌)
    'Atrial Cardiomyocyte': '#F28E2B',       # 柔橙红 (心房肌)
    'Fibroblast': '#cdcc8a',                 # 柔褐 (成纤维细胞)
    'Adipocyte': '#F4D0A0',                  # 柔杏色 (脂肪)
    'Myeloid': '#66C2A5',                    # 柔青 (髓系)
    'Endothelial cell': '#5C89CC',           # 柔蓝 (内皮)
    'Neural cell': '#B59FD9',                # 柔紫 (神经)
    'Lymphatic Endothelial cell': '#D6616B', # 柔红 (淋巴内皮)
    'Mural cell': '#8491B4',                 # 柔灰蓝 (壁细胞)
    'Lymphoid': '#CC79A7',                   # 柔粉紫 (淋巴)
    'Mast cell': '#D99E5B',                  # 柔金黄 (肥大细胞)
    'Mesothelial cell': '#7E8173',           # 柔灰绿 (间皮)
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
    "scATAC-seq cell state 3D",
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
sciv.ul.plot_end(output=f"{_output_}/sc_atac_cell_state_umap.png")

cell_type_categories = sorted(cell_anno["cell_type"].unique())
cell_type_colors_list = [cell_type_base_colors[ct] for ct in cell_type_categories]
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
    "scATAC-seq cell type 3D",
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
    size=0.1,
    text_fontsize=3,
    type_colors=colors_list,
    text_lw=0.3,
    close=False
)
plt.legend(title='Cancer type', fontsize=4, title_fontsize=5, bbox_to_anchor=(1.05, 1), markerscale=10)
sciv.ul.plot_end(x_name="UMAP1", y_name="UMAP2", output=f"{_output_}/atac_umap_text_cell_state.png", close=False)
sciv.ul.plot_end(x_name="UMAP1", y_name="UMAP2", output=f"{_output_}/atac_umap_text_cell_state.pdf")

sciv.ul.fig, sciv.ul.ax = plt.subplots(figsize=(2, 2))
sciv.pl.scatter(
    cell_anno,
    x="latent_umap1",
    y="latent_umap2",
    hue="cell_type",
    size=0.1,
    type_colors=cell_type_colors_list,
    close=False
)
plt.legend(title='Cell type', fontsize=4, title_fontsize=5, bbox_to_anchor=(1.05, 1), markerscale=10)
sciv.ul.plot_end(x_name="UMAP1", y_name="UMAP2", output=f"{_output_}/atac_umap_text_cell_type.png", close=False)
sciv.ul.plot_end(x_name="UMAP1", y_name="UMAP2", output=f"{_output_}/atac_umap_text_cell_type.pdf")
