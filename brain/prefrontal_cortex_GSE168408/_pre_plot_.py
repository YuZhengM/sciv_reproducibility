# -*- coding: UTF-8 -*-

import colorsys
import os.path

from matplotlib import pyplot as plt
import matplotlib.colors as mcolors
from anndata import AnnData
import sciv
from matplotlib.backends.backend_pdf import PdfPages

file = sciv.ul.file_method("prefrontal_cortex_GSE168408")

# base_path: str = "/work/home/ac1dyrvmyl/keti"
base_path: str = "/public/home/lcq/yuzhengmin/data/keti"

data_path: str = f"{base_path}/topic/result/GSE168408/data"
plot_output = f"{base_path}/topic/plot/GSE168408/feat"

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
# trs_finish = sciv.fl.read_h5ad(f"{data_path}/trs_with_cell_type_3d.h5ad")

_output_: str = f"{plot_output}/cluster"
file.makedirs(_output_)

# 'predictedCell', 'predictedGroup', 'time', 'anno_cell_type', 'anno_subtype', 'anno_state', 'anno_layer', 'anno_origin'
cell_anno = trs_finish.obs.copy()


# ============================================================
# 通用工具
# ============================================================

def lerp(a, b, t):
    return a + (b - a) * t

def gradient_shades(base_hex, n, l_min=0.30, l_max=0.78):
    """保持色相/饱和度不变，生成 n 个亮度渐变颜色（暗→亮）"""
    h, l, s = colorsys.rgb_to_hls(*mcolors.to_rgb(base_hex))
    return [
        mcolors.to_rgb(colorsys.hls_to_rgb(h, lerp(l_min, l_max, i / max(n - 1, 1)), s))
        for i in range(n)
    ]

cell_type_base_colors = {
    'PN':          '#4C72B0',  # 柔蓝
    'IN':          '#DD8452',  # 柔橙
    'Astro':       '#55A868',  # 柔绿
    'OPC':         '#C44E52',  # 柔红
    'Vas':         '#8172B3',  # 柔紫
    'Micro':       '#937860',  # 柔棕
    'ODC':         '#DA8BC3',  # 柔粉
    'PoorQuality': '#E5AE38',  # 柔黄
}
_fallback = ['#4C72B0', '#DD8452', '#55A868', '#C44E52',
             '#8172B3', '#937860', '#DA8BC3', '#E5AE38']

# ============================================================
# 层级关系：从数据中自动建立
#   cell_type -> subtypes -> predictedGroups
# ============================================================

cell_types = sorted(cell_anno["anno_cell_type"].astype(str).unique())

celltype_subtypes = {
    ct: sorted(cell_anno.loc[
        cell_anno["anno_cell_type"].astype(str) == ct, "anno_subtype"
    ].astype(str).unique())
    for ct in cell_types
}

# ============================================================
# 1. anno_cell_type cmap：大类直接用主色
# ============================================================

celltype_color_dict = {}
for i, ct in enumerate(cell_types):
    celltype_color_dict[ct] = cell_type_base_colors.get(ct, _fallback[i % len(_fallback)])

cmap_celltype_obj = mcolors.ListedColormap(
    [celltype_color_dict[ct] for ct in cell_types], name='cell_type_cmap'
)

# ============================================================
# 2. anno_subtype cmap：同大类色相内亮度渐变（次色）
# ============================================================

subtype_color_dict = {}
for ct in cell_types:
    subtypes = celltype_subtypes[ct]
    shades = gradient_shades(celltype_color_dict[ct], len(subtypes))
    for st, c in zip(subtypes, shades):
        subtype_color_dict[st] = c

subtype_categories = sorted(subtype_color_dict.keys())
cmap_subtype_obj = mcolors.ListedColormap(
    [subtype_color_dict[st] for st in subtype_categories], name='subtype_cmap'
)

# ============================================================
# 3. predictedGroup cmap：在所属 subtype 颜色的亮度 ±0.12 内细渐变
# ============================================================

# 若不同 subtype 下 predictedGroup 可能重名，用组合 key 防冲突
cell_anno["group_key"] = (cell_anno["anno_subtype"].astype(str) + "__"
                          + cell_anno["predictedGroup"].astype(str))

group_color_dict = {}
for st, st_color in subtype_color_dict.items():
    h, l, s = colorsys.rgb_to_hls(*mcolors.to_rgb(st_color))
    groups = sorted(cell_anno.loc[
        cell_anno["anno_subtype"].astype(str) == st, "predictedGroup"
    ].astype(str).unique())
    n_g = len(groups)
    g_lo = max(l - 0.12, 0.20)
    g_hi = min(l + 0.12, 0.85)
    for gi, g in enumerate(groups):
        g_l = lerp(g_lo, g_hi, gi / max(n_g - 1, 1))
        group_color_dict[f"{st}__{g}"] = mcolors.to_rgb(
            colorsys.hls_to_rgb(h, g_l, s)
        )

group_categories = sorted(group_color_dict.keys())
cmap_group_obj = mcolors.ListedColormap(group_colors_list := [group_color_dict[k] for k in group_categories],
                                        name='group_cmap')

# ============================================================
# 通用绘图 + 导出函数
# ============================================================

def plot_3d_umap(color_col, cmap_obj, out_prefix):
    ax = sciv.pl.scatter_3d(
        cell_anno,
        "umap3d_1", "umap3d_2", "umap3d_3",
        color_col,
        "UMAP1", "UMAP2", "UMAP3",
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
    sciv.ul.plot_end(output=f"{_output_}/{out_prefix}_umap.pdf", close=False)
    # 图例单独导出
    legend = ax.get_legend()
    handles = legend.legend_handles
    labels = [t.get_text() for t in legend.get_texts()]
    fig_legend = plt.figure(figsize=(8, 6))
    ax_legend = fig_legend.add_subplot(111)
    ax_legend.legend(handles, labels, title=legend.get_title().get_text())
    ax_legend.axis('off')
    with PdfPages(f"{_output_}/{out_prefix}_legend.pdf") as pdf:
        pdf.savefig(fig_legend, bbox_inches='tight')
    plt.close(fig_legend)
    ax.get_legend().remove()
    plt.savefig(f"{_output_}/{out_prefix}_umap.png", dpi=300)
    plt.close()

# ============================================================
# 依次生成三张图
# ============================================================

plot_3d_umap("anno_cell_type", cmap_celltype_obj, "sc_atac_cell_type")
plot_3d_umap("anno_subtype",   cmap_subtype_obj,  "sc_atac_subtype")
plot_3d_umap("group_key",      cmap_group_obj,    "sc_atac_predicted_group")

# ============================================================
# 二维 UMAP：三级注释各一张
# type_colors 需与 matplotlib 内部分类编码一致 → 按字母排序
# ============================================================

# ---- 1. anno_cell_type ----
celltype_categories = sorted(celltype_color_dict.keys())
celltype_colors_list = [celltype_color_dict[ct] for ct in celltype_categories]

sciv.ul.fig, sciv.ul.ax = plt.subplots(figsize=(2, 2))
sciv.pl.scatter(
    cell_anno,
    x="latent_umap1",
    y="latent_umap2",
    hue="anno_cell_type",
    size=0.1,
    type_colors=celltype_colors_list,
    close=False
)
plt.legend(fontsize=4, title_fontsize=5, bbox_to_anchor=(1.05, 1), markerscale=10)
sciv.ul.plot_end(x_name="UMAP1", y_name="UMAP2", output=f"{_output_}/atac_umap_text_cell_type.png", close=False)
sciv.ul.plot_end(x_name="UMAP1", y_name="UMAP2", output=f"{_output_}/atac_umap_text_cell_type.pdf")

# ---- 2. anno_subtype ----
subtype_categories = sorted(subtype_color_dict.keys())
subtype_colors_list = [subtype_color_dict[st] for st in subtype_categories]

sciv.ul.fig, sciv.ul.ax = plt.subplots(figsize=(2, 2))
sciv.pl.scatter(
    cell_anno,
    x="latent_umap1",
    y="latent_umap2",
    hue="anno_subtype",
    size=0.1,
    type_colors=subtype_colors_list,
    close=False
)
plt.legend(fontsize=4, title_fontsize=5, bbox_to_anchor=(1.05, 1), markerscale=10)
sciv.ul.plot_end(x_name="UMAP1", y_name="UMAP2", output=f"{_output_}/atac_umap_text_subtype.png", close=False)
sciv.ul.plot_end(x_name="UMAP1", y_name="UMAP2", output=f"{_output_}/atac_umap_text_subtype.pdf")

# ---- 3. predictedGroup（三级，组合 key） ----
group_categories = sorted(group_color_dict.keys())
group_colors_list = [group_color_dict[g] for g in group_categories]

sciv.ul.fig, sciv.ul.ax = plt.subplots(figsize=(2, 2))
sciv.pl.scatter(
    cell_anno,
    x="latent_umap1",
    y="latent_umap2",
    hue="group_key",          # subtype__predictedGroup 组合列（前面已构造）
    size=0.1,
    type_colors=group_colors_list,
    close=False
)
plt.legend(fontsize=3, title_fontsize=4, bbox_to_anchor=(1.05, 1), markerscale=10)
sciv.ul.plot_end(x_name="UMAP1", y_name="UMAP2", output=f"{_output_}/atac_umap_text_predicted_group.png", close=False)
sciv.ul.plot_end(x_name="UMAP1", y_name="UMAP2", output=f"{_output_}/atac_umap_text_predicted_group.pdf")
