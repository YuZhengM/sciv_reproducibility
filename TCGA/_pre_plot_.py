# -*- coding: UTF-8 -*-

import colorsys
import os.path

import pandas as pd
from matplotlib import pyplot as plt
import matplotlib.colors as mcolors
from anndata import AnnData
import sciv
from matplotlib.backends.backend_pdf import PdfPages

file = sciv.ul.file_method("TCGA")

# base_path: str = "/work/home/ac1dyrvmyl/keti"
base_path: str = "/public/home/lcq/yuzhengmin/data//keti"

data_path: str = f"{base_path}/topic/result/TCGA/data"
plot_output = f"{base_path}/topic/plot/TCGA/feat"

sc_atac = sciv.fl.read_h5ad(os.path.join(data_path, "sc_atac.h5ad"))
sc_atac_umap = sciv.tl.umap(sc_atac.obsm['latent'], n_components=3)
sc_atac.obs['umap3d_1'] = sc_atac_umap[:, 0]
sc_atac.obs['umap3d_2'] = sc_atac_umap[:, 1]
sc_atac.obs['umap3d_3'] = sc_atac_umap[:, 2]
sciv.fl.save_h5ad(sc_atac, f"{data_path}/sc_atac_with_cell_type_3d.h5ad")
sc_atac.obs.to_csv(os.path.join(data_path, "cell_annotation.txt"), sep="\t", index=False, encoding="utf-8", lineterminator="\n")

trs = sciv.fl.read_h5ad(os.path.join(data_path, "trs.h5ad"))

trs_finish = AnnData(trs.X, obs=trs.obs, var=trs.var)
trs_finish.obs['umap3d_1'] = sc_atac_umap[:, 0]
trs_finish.obs['umap3d_2'] = sc_atac_umap[:, 1]
trs_finish.obs['umap3d_3'] = sc_atac_umap[:, 2]
sciv.fl.save_h5ad(trs_finish, f"{data_path}/trs_with_cell_type_3d.h5ad")
# trs_finish = sciv.fl.read_h5ad(f"{data_path}/trs_with_cell_type_3d.h5ad")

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

cell_types = sc_atac.obs["cell_type"]

new_cell_anno_list = []

import scanpy as sc

for _cancer_type_ in cancer_base_colors.keys():
    sciv.ul.log().info(_cancer_type_)
    _index_ = cell_types == _cancer_type_ + " cells"
    _sub_scatac_ = sc_atac[_index_]
    sc.pp.neighbors(_sub_scatac_, use_rep="latent")
    sc.tl.leiden(_sub_scatac_, key_added="sub_cluster_label", resolution=1.0)
    _sub_scatac_.obs["new_cell_type"] = _sub_scatac_.obs["cell_type"].astype(str) + _sub_scatac_.obs["sub_cluster_label"].astype(str)
    # UMAP
    sub_latent_umap = sciv.tl.umap(_sub_scatac_.obsm["latent"])
    _sub_scatac_.obs["sub_latent_umap1"] = sub_latent_umap[:, 0]
    _sub_scatac_.obs["sub_latent_umap2"] = sub_latent_umap[:, 1]
    new_cell_anno_list.append(_sub_scatac_.obs)

new_cell_anno = pd.concat(new_cell_anno_list)
other_cell_anno = sc_atac.obs[~sc_atac.obs.index.isin(new_cell_anno.index)]
other_cell_anno["new_cell_type"] = other_cell_anno["cell_type"].astype(str)

finish_cell_anno = pd.concat([new_cell_anno, other_cell_anno])

trs_finish.obs = trs_finish.obs.merge(
    finish_cell_anno[["sub_cluster_label", "new_cell_type", "sub_latent_umap1", "sub_latent_umap2"]],
    left_index=True, right_index=True, how="left"
)
sciv.fl.save_h5ad(trs_finish, f"{data_path}/trs_3d_sub_type.h5ad")
