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

import numpy as np
from scipy.stats import fisher_exact
from statsmodels.stats.multitest import multipletests

def calc_or(g):
    tab = pd.crosstab(g['Rhythm'], g['value'])
    tab = tab.reindex(index=['AF', 'SR'], columns=[1, 0]).fillna(0).astype(int)
    arr = tab.values.astype(float)
    if (arr == 0).any():
        t = Table2x2(arr + 0.5)
        p = fisher_exact(tab.values)[1]
    else:
        t = Table2x2(arr)
        p = t.oddsratio_pvalue()
    return pd.Series({
        'OR': t.oddsratio,
        'CI_low':  t.oddsratio_confint()[0],
        'CI_high': t.oddsratio_confint()[1],
        'p': p,
        'n_AF': int(tab.loc['AF'].sum()), 'n_SR': int(tab.loc['SR'].sum()),
        'pct_AF_1': tab.loc['AF', 1] / tab.loc['AF'].sum() * 100,
        'pct_SR_1': tab.loc['SR', 1] / tab.loc['SR'].sum() * 100,
    })

stats = (
    _adata_df_[['cell_type', 'Rhythm', 'value']]
    .groupby('cell_type', observed=True)[['Rhythm', 'value']]
    .apply(calc_or)
    .reset_index()
)
stats['p_adj'], stats['sig'], _, _ = multipletests(stats['p'], method='fdr_bh')
print(stats.sort_values('OR', ascending=False))

import matplotlib.pyplot as plt
import matplotlib as mpl

mpl.rcParams['font.size'] = 10

df_plot = stats.sort_values('OR')          # OR 小的在下，大的在上
y = np.arange(len(df_plot))

fig, ax = plt.subplots(figsize=(4.2, 0.45*len(df_plot) + 1.6))

# OR=1 参考线 + 显著/不显著背景分区
ax.axvline(1, color='black', lw=0.8, zorder=1)

sig = (df_plot['CI_low'] > 1) | (df_plot['CI_high'] < 1)
colors = np.where(sig, '#4878B0', '#B0B0B0')

# 点 + 误差线
ax.hlines(y, df_plot['CI_low'], df_plot['CI_high'],
          color=colors, lw=2, zorder=2)
ax.plot(df_plot['OR'], y, 'o', ms=6, mfc='white', mec='black',
        mew=1.2, zorder=3)

# 右侧标注 OR (CI)
for yi, (_, r) in zip(y, df_plot.iterrows()):
    star = ' *' if r['p_adj'] < 0.05 else ''
    ax.text(1.02, yi, f"{r['OR']:.2f} ({r['CI_low']:.2f}–{r['CI_high']:.2f}){star}",
            transform=ax.get_yaxis_transform(),
            va='center', fontsize=8.5)

ax.set_yticks(y)
ax.set_yticklabels(
    [f"{ct}  (n={n:,})" for ct, n in
     zip(df_plot['cell_type'], df_plot['n_AF'] + df_plot['n_SR'])],
    fontsize=10)
ax.set_xscale('log')
ax.set_xlim(0.3, 6)
ax.set_xticks([0.5, 1, 2, 4])
ax.set_xticklabels(['0.5', '1', '2', '4'])
ax.set_xlabel('Odds ratio (Enriched in AF)', fontsize=10)
ax.spines[['top', 'right', 'left']].set_visible(False)
ax.tick_params(axis='y', length=0)

plt.tight_layout()
plt.savefig(f'{_output_}/forest_celltype_OR.pdf', dpi=300, bbox_inches='tight')
plt.close()


