# -*- coding: UTF-8 -*-

import os.path

import numpy as np
import pandas as pd
from anndata import AnnData
import sciv
from matplotlib import pyplot as plt

file = sciv.ul.file_method("alzheimer_GSE174367")


# noinspection DuplicatedCode
def add_trs_anno(adata: AnnData) -> AnnData:
    adata = adata[:, trait_info["f_trait_code"]]
    adata.obs['color'] = adata.obs[clusters].map(cell_type_color_map)
    adata.var.rename_axis("index", inplace=True)
    adata.var = pd.merge(adata.var, trait_info, left_on="id", right_on="f_trait_code", how="inner")
    adata.var["id"] = adata.var["f_trait_abbr"].astype(str) + ", " + adata.var["f_author"].astype(str)
    adata.var.index = adata.var["id"]
    return adata


# base_path: str = "/public/home/lcq/rgzn/yuzhengmin/keti"
base_path: str = "/mnt/h/keti"

# read trait information
file_path: str = f"{base_path}/project_code/sciv_reproducibility"
trait_anno_file: str = f"{file_path}/AD/alzheimer_GSE174367/data/traits.xlsx"
trait_info = pd.read_excel(trait_anno_file, sheet_name="Loop3")

clusters = "cell_type"
sub_clusters = "cluster"
columns = ("latent_umap1", "latent_umap2")

type_colors = ['#1f77b4', '#ff7f0e', '#2ca02c', '#d62727', '#9467bd', '#8b564a', '#e377c2']

cell_types = ['ASC', 'EX', 'INH', 'MG', 'ODC', 'OPC', 'PER.END']

cell_type_color_map: dict = dict(zip(cell_types, type_colors))

data_path: str = f"{base_path}/topic/result/GSE174367_alzheimer/data"
plot_output = f"{base_path}/topic/plot/GSE174367_alzheimer/feat"

trs = sciv.fl.read_h5ad(os.path.join(data_path, "trs.h5ad"))
trs = add_trs_anno(trs)
trs.layers["trs"] = trs.X

trs_df = sciv.pp.adata_map_df(trs, column="value")

trs_diagnosis_diff = sciv.pp.get_difference_genes(trs, "diagnosis")
rank_index = np.argsort(trs_diagnosis_diff[:, "AD"].layers["log2_fold_change"].ravel())[::-1]
rank_ad = trs_diagnosis_diff.obs["id"].iloc[rank_index].values

traits = [
    'AD_FinnGen, Kurki, M.I. et al',
    'AD_F900653, Kurki MI. et al',
    'AD_GD00610, Moreno-Grau S. et al'
]

sciv.ul.fig, sciv.ul.ax = plt.subplots(figsize=(2, 2))
_output_: str = f"{plot_output}/diff"
file.makedirs(_output_)
ax = sciv.pl.violin_significance(
    df=trs_df[trs_df["id"].isin(traits)],
    value="value",
    groupby="id",
    hue="diagnosis",
    palette=["#e99575", "#71b6a1"],
    marker_size=0.4,
    line_width=0.1,
    strip_alpha=0.2,
    strip_line_width=0,
    text_font_size=5,
    top_offset=2,
    inner_kws={
        'box_width': 7,
        'color': '#000000',
        'linewidth': 0.1,
        'alpha': 0.35
    },
    close=False
)
# 设置 x 轴标签
labels = [item.get_text().split(',')[0] for item in ax.get_xticklabels()]
ax.set_xticklabels(labels)

# 绘制图例
handles, labels = ax.get_legend_handles_labels()
ax.legend(
    handles[:2],
    labels[:2],
    title="Diagnosis",
    fontsize=4,
    title_fontsize=5,
    bbox_to_anchor=(1.05, 1),
    loc='best'
)

y_min, y_max = ax.get_ylim()
ax.spines['left'].set_bounds(y_min, y_max + 0.015)
ax.spines['right'].set_bounds(y_min, y_max + 0.015)

sciv.ul.plot_end(title="AD vs control", x_name="Trait", y_name="TRS", output=f"{_output_}/trs_diff_violin.pdf")
