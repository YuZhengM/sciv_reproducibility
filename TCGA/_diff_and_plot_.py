# -*- coding: UTF-8 -*-

import colorsys

import numpy as np
import pandas as pd
import sciv
from PyComplexHeatmap import HeatmapAnnotation, anno_simple, ClusterMapPlotter, anno_label
from matplotlib import pyplot as plt
import matplotlib.colors as mcolors
from pandas import DataFrame

file = sciv.ul.file_method("TCGA_difference")

base_path: str = "/public/home/lcq/yuzhengmin/data/keti"
# base_path: str = "/work/home/ac1dyrvmyl/keti"

data_path: str = f"{base_path}/topic/result/TCGA/data"
file_output: str = f"{base_path}/topic/result/TCGA/data/difference"
plot_output: str = f"{base_path}/topic/plot/TCGA/feat"

trait_info = pd.read_excel(f"{base_path}/project_code/sciv_reproducibility/TCGA/data/traits.xlsx", sheet_name="All")
trait_info.index = trait_info["f_trait_code"].astype(str)

file.makedirs(file_output)

trs = sciv.fl.read_h5ad(f"{data_path}/trs_3d_sub_type.h5ad")

print(trs)

trs_diff = sciv.pp.get_difference_genes(trs, "cancer_type")
trs_diff.var.index.name = 'index'
sciv.fl.save_h5ad(trs_diff, f"{file_output}/trs_diff_trait_by_cancer_type.h5ad")
# trs_diff = sciv.fl.read_h5ad(f"{file_output}/trs_diff_trait_by_cancer_type.h5ad")

trs.obs["cancer_type__cell_type"] = trs.obs["cancer_type"].astype(str) + "__" + trs.obs["cell_type"].astype(str)
trs.obs["cancer_type__new_cell_type"] = trs.obs["cancer_type"].astype(str) + "__" + trs.obs["new_cell_type"].astype(str)

group_counts = trs.obs["cancer_type__cell_type"].value_counts()
valid_groups = group_counts[group_counts >= 2].index.tolist()
del group_counts
trs_cell_type = trs[trs.obs["cancer_type__cell_type"].isin(valid_groups), :]
del valid_groups

# Differences in cell types
trs_diff_cell_type = sciv.pp.get_difference_genes(trs_cell_type, "cancer_type__cell_type")
trs_diff_cell_type.var.index.name = 'index'
cell_type_split = trs_diff_cell_type.var["cancer_type__cell_type"].str.split("__", expand=True)
trs_diff_cell_type.var["cancer_type"] = cell_type_split[0]
trs_diff_cell_type.var["cell_type"] = cell_type_split[1]
sciv.fl.save_h5ad(trs_diff_cell_type, f"{file_output}/trs_diff_trait_by_cell_type.h5ad")
# trs_diff_cell_type = sciv.fl.read_h5ad(f"{file_output}/trs_diff_trait_by_cell_type.h5ad")

mask_cancer_type = (
    (trs_diff.layers['log2_fold_change'] >= 1.25) &
    (trs_diff.layers['p_value'] <= 0.01)
)

mask_cell_type = (
    (trs_diff_cell_type.layers['log2_fold_change'] >= 1.25) &
    (trs_diff_cell_type.layers['p_value'] <= 0.01)
)

# 1. 提取两个对象的 cancer_type
cancer_types_diff = trs_diff.var['cancer_type'].values # shape: (8,)
cancer_types_cell = trs_diff_cell_type.var['cancer_type'].values # shape: (59,)

# 2. 建立映射：cancer_type -> 在 trs_diff 中的列索引
#    {cancer_type: index_in_trs_diff}
cancer_type_to_idx = {ct: i for i, ct in enumerate(cancer_types_diff)}

# 3. 构建广播索引：trs_diff_cell_type 每一列对应的 trs_diff 列索引
#    col_mapping[j] = trs_diff_cell_type 第 j 列的 cancer_type 在 trs_diff 中的列号
col_mapping = np.array([cancer_type_to_idx[ct] for ct in cancer_types_cell])  # shape: (59,)

# 4. 广播：将 mask_cancer_type 从 (15805, 8) 扩展到 (15805, 59)
mask_cancer_type_broadcasted = mask_cancer_type[:, col_mapping]  # shape: (15805, 59)

# 5. 取得交集和索引
mask = mask_cell_type & mask_cancer_type_broadcasted
trait_indices, cell_type_indices = np.where(mask)
log2_fc_vals = trs_diff_cell_type.layers['log2_fold_change'][trait_indices, cell_type_indices]
rank_vals = trs_diff_cell_type.layers['rank_index'][trait_indices, cell_type_indices]

# 6. 组装 DataFrame
result_df = pd.DataFrame({
    'trait_index': trait_indices,
    'rank_index': rank_vals,
    'log2_fc_vals': log2_fc_vals,
    'cancer_type': trs_diff_cell_type.var['cancer_type'].values[cell_type_indices],
    'cell_type': trs_diff_cell_type.var['cell_type'].values[cell_type_indices]
})

# 7. 先去重取 log2(Fold change) 最高的，再按 cancer_type cell_type rank_index 升序排序
result_df = result_df.sort_values('log2_fc_vals', ascending=False)
result_df = result_df.drop_duplicates(subset=['trait_index'], keep='first')
result_df = result_df.sort_values(['cancer_type', 'cell_type', 'rank_index'], ascending=True)

# 8. 从 trait_info 中按 result_df 的性状顺序提取信息
trait_codes = trs_diff_cell_type.obs.index[result_df['trait_index'].values]
trait_info_filtered: DataFrame = trait_info.loc[trait_codes].copy()

# 9. 添加一列 cancer_type
trait_info_filtered['cancer_type'] = result_df['cancer_type'].values
trait_info_filtered['rank_index'] = result_df['rank_index'].values
trait_info_filtered['cell_type'] = result_df['cell_type'].values
trait_info_filtered.to_excel(f"{file_output}/trait_info_filtered.xlsx", index=False)

trs_diff_cancer_type_adata = sciv.pp.adata_group(trs[:, trait_codes], "cancer_type")
sciv.fl.save_h5ad(trs_diff_cancer_type_adata, f"{file_output}/trs_diff_filter_trait_by_cancer_type.h5ad")
# trs_diff_cancer_type_adata = sciv.fl.read_h5ad(f"{file_output}/trs_diff_filter_trait_by_cancer_type.h5ad")

diff_output: str = f"{plot_output}/difference"
file.makedirs(diff_output)

sciv.ul.fig, sciv.ul.ax = plt.subplots(figsize=(3, 7))
sciv.pl.heatmap_annotation(
    adata=trs_diff_cancer_type_adata.T,
    title="TRS",
    label="Mean TRS",
    is_sort=False,
    row_legend=True,
    col_legend=True,
    row_anno_label=False,
    col_anno_label=True,
    x_name="Cancer type",
    y_name="Trait",
    col_name="cancer_type",
    x_label_rotation=65,
    label_size=9,
    fontsize=9,
    cmap="Oranges",
    row_show_names=True,
    col_show_names=True,
    output=f"{diff_output}/heatmap_trs_diff_cancer_type_mean.pdf"
)

trs_diff_cell_type_adata = sciv.pp.adata_group(
    adata=trs[:, trs_diff_cancer_type_adata.var_names], groupby="cancer_type__cell_type"
)

cell_type_split = trs_diff_cell_type_adata.obs["cancer_type__cell_type"].str.split("__", expand=True)
trs_diff_cell_type_adata.obs["cancer_type"] = cell_type_split[0]
trs_diff_cell_type_adata.obs["cell_type"] = cell_type_split[1]
sciv.fl.save_h5ad(trs_diff_cell_type_adata, f"{file_output}/trs_diff_filter_trait_by_cell_type.h5ad")
# trs_diff_cell_type_adata = sciv.fl.read_h5ad(f"{file_output}/trs_diff_filter_trait_by_cell_type.h5ad")

sciv.ul.fig, sciv.ul.ax = plt.subplots(figsize=(5, 7))
sciv.pl.heatmap_annotation(
    adata=trs_diff_cell_type_adata.T,
    title="TRS",
    label="Mean TRS",
    is_sort=False,
    row_legend=True,
    col_legend=True,
    row_anno_label=False,
    col_anno_label=True,
    x_name="Cell type",
    y_name="Trait",
    col_name="cancer_type",
    x_label_rotation=65,
    label_size=9,
    fontsize=9,
    cmap="Oranges",
    row_show_names=True,
    col_show_names=True,
    output=f"{diff_output}/heatmap_trs_diff_cell_type_mean.pdf"
)

# trait_info_filtered = pd.read_excel(f"{file_output}/trait_info_filtered.xlsx")
# trait_info_filtered.index = trait_info_filtered["f_trait_code"].astype(str)
trait_label = pd.read_excel(f"{base_path}/project_code/sciv_reproducibility/33184180/data/trait_TCGA_organ_with_label.xlsx", index_col=0)
trait_label = trait_label[trs_diff_cancer_type_adata.obs_names]

trait_code_list = []

for _trait_code_, _cancer_type_ in zip(trait_info_filtered["f_trait_code"], trait_info_filtered["cancer_type"]):
    _trait_label_ = trait_label.loc[_trait_code_, _cancer_type_]
    if _trait_label_ == 1:
        trait_code_list.append(_trait_code_)

print("Trait count:", len(trait_code_list))

trs_cell_trait = trs[
    trs.obs.sort_values(['cancer_type', 'new_cell_type'], ascending=True).index, trait_code_list
].copy().T
sciv.fl.save_h5ad(trs_cell_trait, f"{file_output}/trs_diff_filter_trait.h5ad")
# trs_cell_trait = sciv.fl.read_h5ad(f"{file_output}/trs_diff_filter_trait.h5ad")
trait_info_calibration = trait_info_filtered.loc[trait_code_list]
trait_info_calibration.to_excel(f"{file_output}/trait_info_filtered_calibration.xlsx", index=False)
# trait_info_calibration = pd.read_excel(f"{file_output}/trait_info_filtered_calibration.xlsx")
# trait_info_calibration.index = trait_info_calibration["f_trait_code"]

trait_info_calibration.loc[trait_info_calibration["f_type"].index.str.contains('TOCIPR'), "f_type"] = "other"

trait_top = (
    trait_info_calibration[trait_info_calibration['f_type'] == 'disease']
    .sort_values('rank_index')
    .groupby('cancer_type', group_keys=False)
    .head(3)
)[["f_trait", "cancer_type", "cell_type"]]

trait_examples: list = [
    "CAUSALdb_UTIKI_AT108_519",
    "CAUSALdb_CRTOCICMNOB_GA474_5596",
    "FinnGen_C3_COLON_ADENO_EXALLC_75",
    "CAUSALdb_COB_FG02586_3229",
    "CAUSALdb_NPG_PE06315_8813",
    "CAUSALdb_LA_GCST004744_11179",
    "CAUSALdb_MISCEAC_F900364_1489",
    "BBJ_Urolithiasis_76"
]
trait_names: list = trait_top.index.values.tolist()
trait_names.extend(trait_examples)
trait_names = list(set(trait_names))
trait_names.sort()

# DataFrame
df: DataFrame = trs_cell_trait.to_df()
col_anno: DataFrame = trs_cell_trait.var.copy()

categories = col_anno["cancer_type__cell_type"].unique()

def gradient_color(base_hex, index, total):
    """在 HLS 空间做平滑亮度渐变，保持色相和饱和度不变"""
    rgb = mcolors.to_rgb(base_hex)
    h, l, s = colorsys.rgb_to_hls(*rgb)
    # 亮度范围：0.30 (较暗) → 0.78 (较亮)，避免过暗或过白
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

fig, ax = plt.subplots(figsize=(3, 4))

col_ha = HeatmapAnnotation(
    label=anno_label(
        col_anno["cancer_type"],
        merge=True,
        extend=True,
        frac=0.2,
        relpos=(0.5, 0),
        colors=cancer_base_colors
    ),
    CancerType=anno_simple(
        col_anno["cancer_type"],
        colors=cancer_base_colors,
        legend=True,
        text_kws={'fontsize': 8},
        height=1
    ),
    CellType=anno_simple(
        col_anno["cancer_type__cell_type"],
        colors=color_dict,
        legend=False,
        height=1
    ),
    axis=1,
    verbose=0,
    label_side='left',
    label_kws=dict(color="black", rotation=0, horizontalalignment="right", fontsize=8)
)

df_rows = df.apply(lambda x: x.name if x.name in trait_names else None, axis=1)
df_rows.name = "Selected"

row_ha_right = HeatmapAnnotation(
    Score=None,
    selected=anno_label(
        df_rows,
        merge=True,
        extend=True,
        frac=0.2,
        relpos=(0, 0.5),
        height=2.5,
        **dict(fontsize=6)
    ),
    axis=0,
    verbose=0
)

ClusterMapPlotter(
    data=df,
    top_annotation=col_ha,
    right_annotation=row_ha_right,
    label="TRS",
    xticklabels=False,
    yticklabels=False,
    cmap="Oranges",
    xlabel="Cell",
    ylabel="Trait",
    xlabel_kws=dict(color='black', fontsize=9),
    ylabel_kws=dict(color='black', fontsize=9),
    col_cluster=False,
    row_cluster=False,
    col_dendrogram=False,
    row_dendrogram=False
)

plt.savefig(f"{diff_output}/heatmap_trs_diff_cell.pdf", bbox_inches='tight', pad_inches=0.1)
plt.close('all')

along_output: str = f"{plot_output}/along"

for _trait_code_ in trait_examples:
    _trait_cancer_type_ = trait_info_calibration[trait_info_calibration["f_trait_code"] == _trait_code_]["cancer_type"].values[0]
    df = sciv.pp.adata_map_df(trs_cell_trait[_trait_code_], "value")
    _output_ = f"{along_output}/violin_cell"
    file.makedirs(_output_)
    sciv.ul.fig, sciv.ul.ax = plt.subplots(figsize=(3.5, 1.5))
    sciv.pl.violin_significance(
        df=df,
        value="value",
        groupby="cancer_type",
        palette=cancer_base_colors,
        order_names=list(cancer_base_colors.keys()),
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
        x_name="cancer_type",
        y_name="TRS",
        output=f"{_output_}/trs_cancer_type_violin_{_trait_cancer_type_}_{_trait_code_}.pdf"
    )
    df_cancer_type = df[df["cancer_type"] == _trait_cancer_type_]
    df_cancer_type["cell_type"] = df_cancer_type["cell_type"].astype(str)
    _output_ = f"{along_output}/violin_cell_type"
    file.makedirs(_output_)
    sciv.ul.fig, sciv.ul.ax = plt.subplots(figsize=(3.5, 1.5))
    sciv.pl.violin_significance(
        df=df_cancer_type,
        value="value",
        groupby="cell_type",
        legend=False,
        palette="Set2",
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
        title=_trait_code_ + " " + _trait_cancer_type_,
        x_name="Cell type",
        y_name="TRS",
        output=f"{_output_}/trs_cancer_cell_type_violin_{_trait_cancer_type_}_{_trait_code_}.pdf"
    )
    df = sciv.pp.adata_map_df(trs_diff_cell_type_adata[:, _trait_code_], "value")
    _output_ = f"{along_output}/manhattan_cell_type"
    file.makedirs(_output_)
    sciv.ul.fig, sciv.ul.ax = plt.subplots(figsize=(3.5, 1.5))
    ax = sciv.pl.manhattan(
        df=df,
        y="value",
        groupby="cancer_type",
        label="cell_type",
        colors=list(cancer_base_colors.values()),
        y_limit=(0, df["value"].values.max() + 0.1),
        size=5,
        close=False
    )
    ax.set_xticklabels(ax.get_xticklabels(), rotation=65, ha='right')
    sciv.ul.plot_end(
        title=_trait_code_,
        x_name="Cancer type",
        y_name="Mean TRS",
        output=f"{_output_}/trs_manhattan_{_trait_cancer_type_}_{_trait_code_}.pdf"
    )

trs_diff_new_cell_type_adata = sciv.pp.adata_group(
    adata=trs[:, trs_diff_cancer_type_adata.var_names], groupby="cancer_type__new_cell_type"
)

cell_type_split = trs_diff_new_cell_type_adata.obs["cancer_type__new_cell_type"].str.split("__", expand=True)
trs_diff_new_cell_type_adata.obs["cancer_type"] = cell_type_split[0]
trs_diff_new_cell_type_adata.obs["new_cell_type"] = cell_type_split[1]
sciv.fl.save_h5ad(trs_diff_new_cell_type_adata, f"{file_output}/trs_diff_filter_trait_by_new_cell_type.h5ad")
# trs_diff_new_cell_type_adata = sciv.fl.read_h5ad(f"{file_output}/trs_diff_filter_trait_by_new_cell_type.h5ad")

for _trait_code_ in trait_info_calibration["f_trait_code"]:
    code__trait_code__ = trait_info_calibration[trait_info_calibration["f_trait_code"] == _trait_code_]
    _trait_cancer_type_ = code__trait_code__["cancer_type"].values[0]
    if code__trait_code__["cell_type"].values[0] != _trait_cancer_type_ + " cells" or code__trait_code__["f_type"].values[0] != "disease":
        continue
    df = sciv.pp.adata_map_df(trs_diff_new_cell_type_adata[:, _trait_code_], "value")
    _output_ = f"{along_output}/manhattan_sub_cell_type"
    file.makedirs(_output_)
    sciv.ul.fig, sciv.ul.ax = plt.subplots(figsize=(3.5, 1.5))
    ax = sciv.pl.manhattan(
        df=df,
        y="value",
        groupby="cancer_type",
        label="new_cell_type",
        colors=list(cancer_base_colors.values()),
        y_limit=(0, df["value"].values.max() + 0.1),
        size=5,
        close=False
    )
    ax.set_xticklabels(ax.get_xticklabels(), rotation=65, ha='right')
    sciv.ul.plot_end(
        title=_trait_code_,
        x_name="Cancer type",
        y_name="Mean TRS",
        output=f"{_output_}/trs_manhattan_{_trait_cancer_type_}_{_trait_code_}.pdf"
    )




    df = sciv.pp.adata_map_df(trs_cell_trait[_trait_code_], "value")
    df = df[]
    _output_ = f"{along_output}/scatter_cell"
    file.makedirs(_output_)

    sciv.ul.fig, sciv.ul.ax = plt.subplots(figsize=(2, 2))
    sciv.pl.scatter(
        df=df,
        x="latent_umap1",
        y="latent_umap2",
        x_name="UMAP1",
        y_name="UMAP2",
        hue="value",
        number=True,
        cmap='viridis',
        size=0.1,
        output=f"{_output_}/trs_scatter_{_trait_code_}.pdf",
    )
    sciv.ul.fig, sciv.ul.ax = plt.subplots(figsize=(2, 2))
    sciv.pl.scatter(
        df,
        x="latent_umap1",
        y="latent_umap2",
        start_color_index=0,
        color_step_size=1,
        hue="new_cell_type",
        size=0.1,
        close=False
    )
    plt.legend(fontsize=4, title_fontsize=5, bbox_to_anchor=(1.05, 1), markerscale=10)
    sciv.ul.plot_end(x_name="UMAP1", y_name="UMAP2", output=f"{_output_}/atac_umap_text_cell_type.pdf")


    df = sciv.pp.adata_map_df(trs_diff_new_cell_type_adata[:, _trait_code_], "value")

"""
CAUSALdb_CCSRSC_PE00154_12715    皮肤癌症  SKCM
CAUSALdb_DCISOS_AT219_2051    皮肤原位癌  SKCM
CAUSALdb_CCSRSC_PE00154_12715    皮肤癌  SKCM
CAUSALdb_COB_FG02586_3229    脑瘤  GBMx

CAUSALdb_AAOKAU_PE06327_7065    肾脏和输尿管解剖异常  KIRC
CAUSALdb_NNS_PE05045_6200    肾病综合征  KIRC
CAUSALdb_NPG_PE06315_8813    非增殖性肾小球肾炎  KIRC
CAUSALdb_CSSNS_GD00218_3016    儿童类固醇敏感性肾病综合征  KIRP
FinnGen_N14_RENFAIL_1058    肾功能衰竭  KIRP
CAUSALdb_BNOC_FG02176_4850    结肠良性肿瘤  COAD
CAUSALdb_CC_GCST012876_12171    结直肠癌  COAD
FinnGen_C3_COLON_ADENO_EXALLC_75    结肠腺癌  COAD  1
FinnGen_C3_COLON_EXALLC_76    结肠恶性肿瘤  COAD

CAUSALdb_BC_AT546_7929    乳腺囊肿  BRCA

"""
