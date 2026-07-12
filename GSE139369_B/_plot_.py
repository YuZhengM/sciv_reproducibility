# -*- coding: UTF-8 -*-

import os.path

import pandas as pd
from anndata import AnnData
import sciv
from matplotlib import pyplot as plt
from matplotlib.colors import LinearSegmentedColormap, Normalize

file = sciv.ul.file_method("GSE139369_B")

# base_path = "/public/home/lcq/rgzn/yuzhengmin/keti"
base_path = "/mnt/h/keti"
# base_path = "/work/home/ac1dyrvmyl/keti"


# noinspection DuplicatedCode
def add_trs_anno(adata: AnnData) -> AnnData:
    adata = adata[:, trait_info["f_trait_code"]]
    adata.obs = adata.obs[need_columns]
    adata.var.rename_axis("index", inplace=True)
    adata.var = pd.merge(adata.var, trait_info, left_on="id", right_on="f_trait_code", how="inner")
    adata.var["id"] = adata.var["f_trait_abbr"].astype(str) + ", " + adata.var["f_author"].astype(str)
    adata.var.index = adata.var["id"]
    return adata


# read trait information
file_path: str = f"{base_path}/project_code/sciv_reproducibility"
trait_anno_file: str = f"{file_path}/GSE139369_B/data/traits.xlsx"
trait_info = pd.read_excel(trait_anno_file, sheet_name="Loop1")

clusters = "cell_type"
columns = ("UMAP1", "UMAP2")

data_path: str = f"{base_path}/topic/result/GSE139369_B/data"
plot_output = f"{base_path}/topic/plot/GSE139369_B/feat"

trs = sciv.fl.read_h5ad(os.path.join(data_path, "trs.h5ad"))

need_columns = ['barcodes', 'cell_type', 'clusters', 'UMAP1', 'UMAP2', 'latent_umap1', 'latent_umap2', 'latent_tsne1',
                'latent_tsne2']
trs = add_trs_anno(trs)

trs.layers["trs"] = trs.X
sciv.ml.association_score(trs)

_output_: str = f"{plot_output}/cluster"
file.makedirs(_output_)

sciv.ul.fig, sciv.ul.ax = plt.subplots(figsize=(2, 2))
sciv.pl.scatter(
    trs.obs,
    x=columns[0],
    y=columns[1],
    hue=clusters,
    is_text=True,
    size=0.5,
    title="GSE139369_B cells",
    text_lw=0.3,
    text_fontsize=3,
    close=False
)
plt.legend(title='Cell type', fontsize=4, title_fontsize=5, bbox_to_anchor=(1.05, 1), markerscale=4)
sciv.ul.plot_end(x_name="UMAP1", y_name="UMAP2", output=f"{_output_}/atac_umap_text_{clusters}.pdf")

cell_type_sort = ['HSC', 'LMPP', 'CLP', 'Pro-B', 'Pre-B', 'Naive B', 'Memory B', 'Plasma B']

layer = "trs"
_output_: str = f"{plot_output}/heatmap/{layer}"
file.makedirs(_output_)
_trs_cluster_ = sciv.pp.adata_group(trs, clusters, layer=layer, axis=1, method="mean")
sciv.ul.fig, sciv.ul.ax = plt.subplots(figsize=(3.5, 3))
sciv.pl.heatmap_annotation(
    adata=_trs_cluster_.T[:, cell_type_sort].copy(),
    title="TRS",
    label="Mean TRS",
    is_sort=False,
    row_legend=True,
    col_legend=True,
    x_name="Cell type",
    y_name="Trait",
    # row_name="f_trait_code",
    category_height=1.5,
    # row_names="names",
    # cluster_method="median",
    # cluster_metric="euclidean",
    # row_cluster=True,
    # col_cluster=True,
    # cmap="viridis",
    cmap="Oranges",
    x_label_rotation=65,
    # y_label_rotation=0,
    row_show_names=True,
    col_show_names=True,
    label_size=7,
    fontsize=7,
    output=f"{_output_}/heatmap_{layer}_mean.pdf"
)

trait = "ALL, Fulong Yu. et al"

_layer_ = "trs"
_output_: str = f"{plot_output}/{trait}/sciv"
file.makedirs(_output_)
sciv.ul.fig, sciv.ul.ax = plt.subplots(figsize=(2, 2))
sciv.pl.scatter_element(
    trs,
    coordinates=columns,
    size=0.5,
    layers=[_layer_],
    title="TRS",
    element_name=trait,
    output=_output_
)

palette = [
    "#3C4E99",  # HSC - 深蓝
    "#44519B",  # LMPP - 蓝紫
    "#4E5AA0",  # CLP - 浅蓝
    "#5E6DAD",  # Pro-B - 淡蓝
    "#7288BE",  # Pre-B - 天蓝
    "#80A6C6",  # Naive B - 浅蓝
    "#8AC4C5",  # Memory B - 青蓝
    "#A0D2BB"  # Plasma B - 淡青
]

_adata_df_ = sciv.pp.adata_map_df(trs[:, trait], column="value", layer=_layer_)
sciv.ul.fig, sciv.ul.ax = plt.subplots(figsize=(1.5, 2.5))
ax = sciv.pl.box(
    _adata_df_,
    x=clusters,
    y="value",
    rotation=65,
    palette=palette,
    orient='h',
    order_names=cell_type_sort,
    line_width=0.3,
    whis=1000,
    is_sort=False,
    close=False
)

for spine in ax.spines.values():
    spine.set_visible(True)
    spine.set_color('#E0E0E0')
    spine.set_linewidth(0.5)

ax.yaxis.grid(True, linestyle='--', alpha=0.9)
ax.set_axisbelow(True)
sciv.ul.plot_end(x_name="TRS", y_name="Cell type", title=trait, output=f"{_output_}/{trait}_trs_box.pdf")

pseudo_time_file = f"{base_path}/topic/comparison_result/scATAC/GSE139369_B/ArchR/cell_anno_with_pseudo_time.txt"
pseudo_time_data = pd.read_table(pseudo_time_file, sep="\t")

_adata_df_.index = "GSE139369_B#" + _adata_df_["barcodes"].astype(str)
_adata_df_pseudo_time_ = pd.merge(_adata_df_, pseudo_time_data, how="left", left_index=True, right_index=True)
_adata_df_pseudo_time_ = _adata_df_pseudo_time_[~pd.isna(_adata_df_pseudo_time_)["B"]]

sciv.ul.fig, sciv.ul.ax = plt.subplots(figsize=(4, 2))
sciv.pl.pseudo_time_score(_adata_df_pseudo_time_, "B", "value", output=f"{_output_}/{trait}_pseudo_time_score.pdf")

# TF
# tf_activity = sciv.fl.read_h5ad(f"{base_path}/scATAC/GSE139369/data/GSE139369_B/GSE139369_B_chromVAR_tf_activity.h5ad")
tf_activity = sciv.fl.read_h5ad("/mnt/m/keti/scATAC/GSE139369/data/GSE139369_B/GSE139369_B_chromVAR_tf_activity.h5ad")
tf_cell_anno = tf_activity.obs
tf_cell_anno.index = "GSE139369_B#" + tf_cell_anno["barcodes"].astype(str)

_tf_cell_anno_pseudo_time_ = pd.merge(tf_cell_anno, pseudo_time_data, how="inner", left_index=True, right_index=True)
_tf_cell_anno_pseudo_time_ = _tf_cell_anno_pseudo_time_[~pd.isna(_tf_cell_anno_pseudo_time_)["B"]]

tf_activity_need = tf_activity[_tf_cell_anno_pseudo_time_.index]

tf_pseudo_time_coors = sciv.tl.pearsonr(_tf_cell_anno_pseudo_time_["B"].values, tf_activity_need.X, axis=0)

tf_info = tf_activity_need.var.copy()
tf_info["trs_pearsonr"] = tf_pseudo_time_coors
tf_info.sort_values(by="trs_pearsonr", ascending=False, inplace=True)

top_5 = tf_info[["name", "trs_pearsonr"]].head(5)
bottom_5 = tf_info[["name", "trs_pearsonr"]].tail(5)
selected_data = pd.concat([top_5, bottom_5])

size = tf_info["name"].size

sciv.ul.fig, sciv.ul.ax = plt.subplots(figsize=(4, 2))

# 创建自定义颜色映射：橙色 -> 灰色 -> 蓝色
colors = ["#2b79ab", "#dbdbdb", "#e2a237"]
cmap = LinearSegmentedColormap.from_list('orange_white_blue', colors, N=256)
norm = Normalize(vmin=-1, vmax=1)
color_values = cmap(norm(tf_info["trs_pearsonr"]))
ax = sciv.pl.bar(tf_info["name"], tf_info["trs_pearsonr"], color=color_values, close=False)

ax.set_xticklabels(labels=[])
ax.tick_params(axis='x', length=0)

ax.spines['top'].set_visible(False)
ax.spines['right'].set_visible(False)
ax.spines['bottom'].set_visible(False)

ax.spines['left'].set_position(('data', -14))
ax.spines['left'].set_color('#333333')
ax.spines['left'].set_linewidth(0.5)
ax.tick_params(axis='y', colors='#333333', labelcolor='black')

ax.set_ylim((-1, 1))

# 添加颜色条，调整高度和标题位置（改为水平方向）
sm = plt.cm.ScalarMappable(cmap=cmap, norm=norm)
sm.set_array([])
cbar = plt.colorbar(sm, ax=ax, orientation='horizontal', pad=0.05, aspect=10)  # 改为水平方向
cbar.ax.set_position([0.7, 0.75, 0.15, 0.05]) # left, bottom, width, height
cbar.ax.tick_params(length=2, width=0.5, colors='#333333', labelcolor='black')
cbar.outline.set_linewidth(0.5)
cbar.set_label('Pearson correlation', rotation=0, labelpad=-20, ha='center', va='bottom', fontsize=6)  # 水平方向调整标签

# 遍历 DataFrame 的行
for i, (index, row) in enumerate(selected_data.iterrows()):
    tf = row['name']
    corr = row['trs_pearsonr']
    # 根据相关性值确定位置（正相关在左边，负相关在右边）
    if corr > 0:
        x_start = ax.get_xticklabels()[i].get_position()[0]
        x_pos = x_start + i * 50
        y_pos = corr - (corr / 5.1) * (i - 1)
    else:
        x_start = ax.get_xticklabels()[size - (10 - i)].get_position()[0]
        x_pos = x_start - (10 - i) * 50
        y_pos = corr - (corr / 5.1) * (9 - i)
    # 绘制连接线
    ax.plot([x_start, x_pos], [corr, y_pos], 'k-', linewidth=0.5)
    # 添加文本框
    ax.text(x_pos, y_pos, tf, fontsize=7, ha='center', va='center',
            bbox=dict(boxstyle='round,pad=0.2', facecolor='white', edgecolor='black', alpha=0.8))

ax.yaxis.grid(True, linestyle='--', alpha=0.9)
ax.set_axisbelow(True)

sciv.ul.plot_end(
    title="Correlation between TF motif activities and ALL–TRS across cells in the trajectory",
    x_name="TF",
    y_name="Pearson correlation",
    output=f"{_output_}/{trait}_tf_trs_pearson_correlation.pdf"
)

cell_tf_activity_adata = tf_activity_need[_tf_cell_anno_pseudo_time_.sort_values(by="B").index, selected_data['name'].index].copy()

sciv.ul.fig, sciv.ul.ax = plt.subplots(figsize=(5, 2.5))
sciv.pl.heatmap_annotation(
    adata=cell_tf_activity_adata.T,
    title="TF activities",
    label="Mean TF activities",
    is_sort=False,
    row_legend=True,
    col_legend=True,
    x_name="Cell",
    y_name="TF",
    col_name="cell_type",
    anno_specific_labels=selected_data['name'],
    row_split=selected_data['name'],
    row_split_gap=1.5,
    label_size=9,
    fontsize=9,
    cmap="Oranges",
    output=f"{_output_}/{trait}_cell_tf_activity_heatmap.pdf"
)
