# -*- coding: UTF-8 -*-

import os.path

import pandas as pd
import sciv
from matplotlib import pyplot as plt

file = sciv.ul.file_method("GSE238242")

base_path: str = "/public/home/lcq/yuzhengmin/data/keti"
# base_path: str = "/mnt/h/keti"
# base_path: str = "L:/keti"
# base_path: str = "/work/home/ac1dyrvmyl/keti"

data_path: str = f"{base_path}/topic/result/GSE238242/data"
file_output: str = f"{base_path}/topic/result/GSE238242/data/difference"
plot_output = f"{base_path}/topic/plot/GSE238242/feat_idea4"
file_path: str = f"{base_path}/project_code/sciv_reproducibility"

clusters = "cell_type"
columns = ("UMAP1", "UMAP2")

# 颜色对应且柔和
cell_type_soft_colors = {
    'Adipo': '#bf6161',
    'CM': '#bf61b8',
    'EC': '#6e61bf',
    'Endocardial': '#61afbf',
    'FB': '#61bf77',
    'Lymphoid': '#a1bf61',
    'Mast': '#bf8761',
    'Mesothelial': '#bfb161',
    'Myeloid': '#9961bf',
    'Neuron': '#6185bf',
    'PC': '#bf89a9',
    'SMC': '#89bfa5'
}

cell_type_sort = list(cell_type_soft_colors.keys())

trs_filter = sciv.fl.read_h5ad(os.path.join(file_output, "trs_diff_filter_trait.h5ad"))
trs_filter.layers["trs"] = trs_filter.X

trs_diff_cell_type_adata = sciv.fl.read_h5ad(os.path.join(file_output, "trs_diff_trait_by_cell_type.h5ad"))

_output_: str = f"{plot_output}/cluster"
file.makedirs(_output_)
sciv.ul.fig, sciv.ul.ax = plt.subplots(figsize=(2, 2))
sciv.pl.scatter(
    trs_filter.var,
    x="latent_umap1",
    y="latent_umap2",
    hue="cell_type",
    is_text=True,
    size=0.1,
    text_fontsize=3,
    text_lw=0.3,
    close=False
)
plt.legend(fontsize=4, title_fontsize=5, bbox_to_anchor=(1.05, 1), markerscale=10)
sciv.ul.plot_end(x_name="UMAP1", y_name="UMAP2", output=f"{_output_}/atac_umap_text_cancer_type.pdf")

_trait_code_ = "CAUSALdb_TMCS_PE00710_9916"
# _trait_code_ = "CAUSALdb_TMCS_FG04458_9292"

along_output: str = f"{plot_output}/along"

df = sciv.pp.adata_map_df(trs_filter[_trait_code_], "value")
_output_ = f"{along_output}/violin_cell"
file.makedirs(_output_)
sciv.ul.fig, sciv.ul.ax = plt.subplots(figsize=(3.5, 1.5))
sciv.pl.violin_significance(
    df=df,
    value="value",
    groupby="cell_type",
    palette=cell_type_soft_colors,
    legend=False,
    line_width=0.1,
    marker_size=0.3,
    strip_alpha=0.2,
    strip_line_width=0,
    inner_kws={
        'box_width': 7,
        'color': '#000000',
        'linewidth': 0.1,
        'alpha': 0.35
    },
    title=_trait_code_,
    x_name="Cell type",
    y_name="TRS",
    output=f"{_output_}/trs_cell_type_violin_{_trait_code_}.pdf"
)

_output_ = f"{along_output}/enrichment_cell"
file.makedirs(_output_)
_adata_df_ = sciv.pp.adata_map_df(trs_filter[_trait_code_], column="value", layer="tre")
_adata_df_complete_ = sciv.ul.complete_ratio(df=_adata_df_, value="value", groupby="cell_type")
sciv.ul.fig, sciv.ul.ax = plt.subplots(figsize=(3, 1.2))
sciv.pl.bar_class(
    df=_adata_df_complete_,
    title="Enrichment",
    color=(
        cell_type_soft_colors['CM'],
        "#d7d7d7"
    ),
    groupby="cell_type",
    text_left_move=0.15,
    output=f"{_output_}/{_trait_code_}_tre_bar_class.pdf",
    **{"edgecolor": 'none', "linewidth": 0}
)

df = sciv.pp.adata_map_df(trs_filter[_trait_code_], "value")
_output_ = f"{along_output}/violin_rhythm"
file.makedirs(_output_)
sciv.ul.fig, sciv.ul.ax = plt.subplots(figsize=(3.5, 1.5))
sciv.pl.violin_significance(
    df=df,
    value="value",
    groupby="Rhythm",
    legend=False,
    line_width=0.1,
    marker_size=0.3,
    strip_alpha=0.2,
    strip_line_width=0,
    inner_kws={
        'box_width': 7,
        'color': '#000000',
        'linewidth': 0.1,
        'alpha': 0.35
    },
    title=_trait_code_,
    x_name="Cell type",
    y_name="TRS",
    output=f"{_output_}/trs_cell_type_violin_{_trait_code_}.pdf"
)

_output_ = f"{along_output}/enrichment_rhythm"
file.makedirs(_output_)
_adata_df_ = sciv.pp.adata_map_df(trs_filter[_trait_code_], column="value", layer="tre")
_adata_df_complete_ = sciv.ul.complete_ratio(df=_adata_df_, value="value", groupby="Rhythm")
sciv.ul.fig, sciv.ul.ax = plt.subplots(figsize=(1, 1.2))
sciv.pl.bar_class(
    df=_adata_df_complete_,
    title="Enrichment",
    color=(
        cell_type_soft_colors['CM'],
        "#d7d7d7"
    ),
    groupby="Rhythm",
    x_name="Rhythm",
    text_left_move=0.15,
    output=f"{_output_}/{_trait_code_}_tre_bar_class.pdf",
    **{"edgecolor": 'none', "linewidth": 0}
)

tab = _adata_df_complete_.pivot_table(index='Rhythm', columns='value', values='size_x', aggfunc='sum')
tab = tab.reindex(index=['AF', 'SR'], columns=[1, 0])
arr = tab.values

from statsmodels.stats.contingency_tables import Table2x2
# ---- 方法1：statsmodels（推荐，直接给 OR + CI）----
t = Table2x2(arr)
print(t.summary())          # 包含 OR, log(OR), SE, p 值
print("OR =", t.oddsratio)
print("95% CI =", t.oddsratio_confint())

"""
>>> print(t.summary())          # 包含 OR, log(OR), SE, p 值
               Estimate   SE   LCB   UCB  p-value
-------------------------------------------------
Odds ratio        2.161       1.987 2.350   0.000
Log odds ratio    0.770 0.043 0.687 0.854   0.000
Risk ratio        1.767       1.661 1.879   0.000
Log risk ratio    0.569 0.031 0.508 0.631   0.000
-------------------------------------------------
>>> print("OR =", t.oddsratio)
OR = 2.1606821685508737
>>> print("95% CI =", t.oddsratio_confint())
95% CI = (np.float64(1.9868916282281885), np.float64(2.34967391636598))
"""

archr_path = f"{base_path}/topic/comparison_result/scATAC/GSE238242/ArchR"

gene_scores = sciv.fl.read_h5ad(f"{archr_path}/GSE238242_gene_activity_matrix_archr.h5ad")
tf_scores = sciv.fl.read_h5ad(f"{archr_path}/GSE238242_tf_activity_matrix_archr.h5ad")


gene_scores

