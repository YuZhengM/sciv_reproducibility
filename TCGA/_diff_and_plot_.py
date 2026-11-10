# -*- coding: UTF-8 -*-

import colorsys

import numpy as np
import pandas as pd
import sciv
from PyComplexHeatmap import HeatmapAnnotation, anno_simple, ClusterMapPlotter, anno_label
from matplotlib import pyplot as plt
import matplotlib.colors as mcolors
from pandas import DataFrame
from tqdm import tqdm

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

"""
>>> trs
AnnData object with n_obs × n_vars = 177171 × 15805
    obs: 'barcode', 'barcodes', 'sample', 'tss_enrichment', 'n_frags', 'cancer_type', 'source_UMAP1', 'source_UMAP2', 'clusters', 'cell_type', 'UMAP1', 'UMAP2', 'TSNE1', 'TSNE2', 'n_genes', 'n_counts', '_scvi_batch', '_scvi_labels', 'clusters_x', 'latent_umap1', 'latent_umap2', 'latent_tsne1', 'latent_tsne2', 'cancer_type__cell_type'
    var: 'id', 'pp_sum', 'pp_mean', 'count', 'filename', 'labels', 'seed_cell_count', 'seed_cell_threshold'
    uns: 'cluster_info', 'elapsed_time', 'is_sample', 'params'
    layers: 'init_trs', 'seed_cell_index', 'tre', 'trs_source'
"""

trs_diff = sciv.pp.get_difference_genes(trs, "cancer_type")
trs_diff.var.index.name = 'index'
sciv.fl.save_h5ad(trs_diff, f"{file_output}/trs_diff_trait_by_cancer_type.h5ad")
# trs_diff = sciv.fl.read_h5ad(f"{file_output}/trs_diff_trait_by_cancer_type.h5ad")

"""
>>> trs_diff
AnnData object with n_obs × n_vars = 15805 × 8
    obs: 'id', 'pp_sum', 'pp_mean', 'count', 'filename', 'labels', 'seed_cell_count', 'seed_cell_threshold'
    var: 'cancer_type', 'size'
    uns: 'diff_genes'
    layers: 'adjusted_p_value', 'log2_fold_change', 'p_value', 'rank_index'
"""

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

"""
>>> trs_diff_cell_type
AnnData object with n_obs × n_vars = 15805 × 59
    obs: 'id', 'pp_sum', 'pp_mean', 'count', 'filename', 'labels', 'seed_cell_count', 'seed_cell_threshold'
    var: 'cancer_type__cell_type', 'size', 'cancer_type', 'cell_type'
    uns: 'diff_genes'
    layers: 'adjusted_p_value', 'log2_fold_change', 'p_value', 'rank_index'
"""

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

"""
>>> trs_diff_cancer_type_adata
AnnData object with n_obs × n_vars = 8 × 10651
    obs: 'cancer_type'
    var: 'id', 'pp_sum', 'pp_mean', 'count', 'filename', 'labels', 'seed_cell_count', 'seed_cell_threshold'
    layers: 'median', 'sum'
"""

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

"""
>>> trs_diff_cell_type_adata
AnnData object with n_obs × n_vars = 61 × 10651
    obs: 'cancer_type__cell_type', 'cancer_type', 'cell_type'
    var: 'id', 'pp_sum', 'pp_mean', 'count', 'filename', 'labels', 'seed_cell_count', 'seed_cell_threshold'
    layers: 'median', 'sum'
"""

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

"""
>>> trs_cell_trait
AnnData object with n_obs × n_vars = 344 × 177171
    obs: 'id', 'pp_sum', 'pp_mean', 'count', 'filename', 'labels', 'seed_cell_count', 'seed_cell_threshold'
    var: 'barcode', 'barcodes', 'sample', 'tss_enrichment', 'n_frags', 'cancer_type', 'source_UMAP1', 'source_UMAP2', 'clusters', 'cell_type', 'UMAP1', 'UMAP2', 'TSNE1', 'TSNE2', 'n_genes', 'n_counts', '_scvi_batch', '_scvi_labels', 'clusters_x', 'latent_umap1', 'latent_umap2', 'latent_tsne1', 'latent_tsne2', 'umap3d_1', 'umap3d_2', 'umap3d_3', 'cancer_type__cell_type', 'sub_cluster_label', 'new_cell_type', 'sub_latent_umap1', 'sub_latent_umap2', 'cancer_type__new_cell_type'
"""

trait_info_calibration = trait_info_filtered.loc[trait_code_list]
trait_info_calibration.to_excel(f"{file_output}/trait_info_filtered_calibration.xlsx", index=False)
# trait_info_calibration = pd.read_excel(f"{file_output}/trait_info_filtered_calibration.xlsx")
# trait_info_calibration.index = trait_info_calibration["f_trait_code"]

"""
>>> trait_info_calibration
                                         f_trait_id  f_trait_index                         f_trait_code  ... cancer_type rank_index   cell_type
f_trait_code                                                                                             ...
CAUSALdb_TSOCRMO_PE03274_3317        trait_id_12813          12813        CAUSALdb_TSOCRMO_PE03274_3317  ...        BLCA        229  BLCA cells
CAUSALdb_UTIKI_AT108_519             trait_id_13265          13265             CAUSALdb_UTIKI_AT108_519  ...        BLCA        288  BLCA cells
CAUSALdb_OPMOMBOU_PE02464_10359       trait_id_9208           9208      CAUSALdb_OPMOMBOU_PE02464_10359  ...        BLCA        303  BLCA cells
CAUSALdb_BWG_GCST90267269_14193       trait_id_1274           1274      CAUSALdb_BWG_GCST90267269_14193  ...        BLCA        342  BLCA cells
CAUSALdb_DSIZPHOMNOUT_MR15276_12860   trait_id_3233           3233  CAUSALdb_DSIZPHOMNOUT_MR15276_12860  ...        BLCA        368  BLCA cells
...                                             ...            ...                                  ...  ...         ...        ...         ...
CAUSALdb_OPSOZSOA_MR10764_4258        trait_id_9492           9492       CAUSALdb_OPSOZSOA_MR10764_4258  ...        SKCM        513  SKCM cells
CAUSALdb_MISCEAC_F900364_1489         trait_id_7011           7011        CAUSALdb_MISCEAC_F900364_1489  ...        SKCM        514  SKCM cells
CAUSALdb_TOCIPR_FG04233_8092         trait_id_12593          12593         CAUSALdb_TOCIPR_FG04233_8092  ...        SKCM        628  SKCM cells
CAUSALdb_AK_FG02334_5976               trait_id_467            467             CAUSALdb_AK_FG02334_5976  ...        SKCM        672  SKCM cells
CAUSALdb_MOS_FG02288_5421             trait_id_7448           7448            CAUSALdb_MOS_FG02288_5421  ...        SKCM       1116     T cells

[344 rows x 35 columns]
"""

trait_info_calibration.loc[trait_info_calibration["f_type"].index.str.contains('TOCIPR'), "f_type"] = "other"

trait_top = (
    trait_info_calibration[trait_info_calibration['f_type'] == 'disease']
    .sort_values('rank_index')
    .groupby('cancer_type', group_keys=False)
    .head(5)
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
trait_info_calibration[trait_info_calibration["f_trait_code"].isin(trait_names)].to_excel(f"{file_output}/trait_info_label.xlsx", index=False)

trait_abbr_dict = {
    "CAUSALdb_UTIKI_AT108_519": "UTI",
    "CAUSALdb_DSIZPHOMNOUT_MR15276_12860": "PHUT",
    "CAUSALdb_DMINC_MR14256_10315": "CYSTO",
    "CAUSALdb_CCMNOUT_AT369_2665": "UTC",
    "CAUSALdb_BC_AT546_7929": "BC_AT546",
    "CAUSALdb_TOCICUOQOB_MR07804_952": "BC_MR07804",
    "CAUSALdb_DSIZAAOBS_MR23644_8558": "AAB",
    "CAUSALdb_CRTOCICMNOB_GA474_5596": "BC_GA474",
    "CAUSALdb_DCISOB_AT218_1650": "DCIS",
    "CAUSALdb_CC_GCST012876_12171": "CRC",
    "FinnGen_C3_COLON_EXALLC_76": "CC",
    "FinnGen_C3_COLON_ADENO_EXALLC_75": "COAD",
    "CAUSALdb_BNOC_FG02176_4850": "BNC",
    "UKBB_IBD_61": "IBD",
    "CAUSALdb_HFM_FG03038_2989": "HFM_FG03038",
    "CAUSALdb_HFM_FG01867_2495": "HFM_FG01867",
    "CAUSALdb_COBANS_PE05561_2966": "CNSC",
    "CAUSALdb_MAUNOBANS_PE05560_2314": "MNCNS",
    "CAUSALdb_COB_FG02586_3229": "COB",
    "CAUSALdb_NNS_PE05045_6200": "NS",
    "CAUSALdb_NPG_PE06315_8813": "NPGN",
    "FinnGen_N14_PYELONEPHR_1055": "ATIN",
    "CAUSALdb_ZFHOMN_PE05437_10472": "FH",
    "CAUSALdb_NCICSRUFI_PE00239_4954": "UI",
    "CAUSALdb_CSSNS_GD00218_3016": "SSNS",
    "FinnGen_N14_RENFAIL_1058": "RF",
    "BBJ_Urolithiasis_76": "UL",
    "CAUSALdb_DSIZTU_MR20485_7660": "TU",
    "BBJ_LOY_46": "mLOY",
    "CAUSALdb_Polymyositis_F901761_11281": "PM",
    "CAUSALdb_DSIZCSFN_MR02464_1439": "CTX",
    "CAUSALdb_LA_GCST004744_11179": "LUAD",
    "CAUSALdb_SCCM_GCST90137412_11069": "SCC",
    "FinnGen_CD2_INSITU_SKIN_EXALLC_188": "SCIS",
    "FinnGen_C3_SQUOMOUS_CELL_CARCINOMA_SKIN_EXALLC_112": "cSCC",
    "CAUSALdb_LSCDTCETNR_AT278_3943": "SCENR_AT278",
    "CAUSALdb_LSCDTCETNR_PE04975_6002": "SCENR_PE04975",
    "CAUSALdb_CCSRSC_PE00154_12715": "SKINC",
    "CAUSALdb_MISCEAC_F900364_1489": "MIS",
}

# DataFrame
df: DataFrame = trs_cell_trait.to_df()
col_anno: DataFrame = trs_cell_trait.var.copy()

df.index = [trait_abbr_dict.get(t, t) for t in df.index]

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

fig, ax = plt.subplots(figsize=(4, 8))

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
        height=2
    ),
    CellType=anno_simple(
        col_anno["cancer_type__cell_type"],
        colors=color_dict,
        legend=False,
        height=2
    ),
    axis=1,
    verbose=0,
    label_side='left',
    label_kws=dict(color="black", rotation=0, horizontalalignment="right", fontsize=8)
)

df_rows = df.apply(lambda x: x.name if x.name in trait_abbr_dict.values() else None, axis=1)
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
    row_dendrogram=False,
    rasterized=True,
    antialiased=False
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

cell_anno = trs_cell_trait.var

for _trait_code_ in trait_examples:
    _trait_cancer_type_ = trait_info_calibration[trait_info_calibration["f_trait_code"] == _trait_code_]["cancer_type"].values[0]
    df = sciv.pp.adata_map_df(trs_cell_trait[_trait_code_, cell_anno["cell_type"] == _trait_cancer_type_ + " cells"], "value")
    _output_ = f"{along_output}/scatter_cell"
    file.makedirs(_output_)
    sciv.ul.fig, sciv.ul.ax = plt.subplots(figsize=(2, 2))
    sciv.pl.scatter(
        df,
        x="sub_latent_umap1",
        y="sub_latent_umap2",
        hue="new_cell_type",
        text_fontsize=3,
        text_lw=0.4,
        is_text=True,
        size=0.1,
        close=False
    )
    plt.legend(fontsize=4, title_fontsize=5, bbox_to_anchor=(1.05, 1), markerscale=10)
    sciv.ul.plot_end(x_name="UMAP1", y_name="UMAP2", output=f"{_output_}/atac_umap_text_{_trait_cancer_type_}_new_cell_type.pdf")
    sciv.ul.fig, sciv.ul.ax = plt.subplots(figsize=(2, 2))
    sciv.pl.scatter(
        df=df,
        x="sub_latent_umap1",
        y="sub_latent_umap2",
        x_name="UMAP1",
        y_name="UMAP2",
        hue="value",
        number=True,
        cmap='viridis',
        size=0.1,
        output=f"{_output_}/trs_scatter_{_trait_cancer_type_}_{_trait_code_}.pdf",
    )


archr_path = f"{base_path}/topic/comparison_result/scATAC/TCGA/ArchR"

gene_scores = sciv.fl.read_h5ad(f"{archr_path}/TCGA_anno_gene_activity_matrix_archr.h5ad")
tf_scores = sciv.fl.read_h5ad(f"{archr_path}/TCGA_anno_tf_activity_matrix_archr.h5ad")

trs_archr = trs_cell_trait.T.copy()
trs_archr.obs.index = trs_archr.obs.index.str.replace("#", "_")
trs_archr = trs_archr[gene_scores.obs.index].copy()

cancer_gene_whitelist = {
    "CAUSALdb_UTIKI_AT108_519":         # 尿路/肾感染 (BLCA)
        ["KRT20", "KRT12", "UPK2", "HNF1B", "CDH17", "MMP7", "KLF1", "AURKA", "BARD1", "FGFR2", "IKZF3"],
    "CAUSALdb_CRTOCICMNOB_GA474_5596":  # 乳腺癌 (BRCA)
        ["AZGP1", "BRCA1", "BRCA2", "AR", "KDM6A", "TP53", "PALB2", "ESR1", "AGR3", "SCGB2A2", "TARP", "STEAP2", "FOXC1", "CDKN2A", "ERBB2"],
    "FinnGen_C3_COLON_ADENO_EXALLC_75": # 结肠腺癌 (COAD)
        ["VIL1", "PHGR1", "MYC", "APC", "KRAS", "TP53", "AXIN2", "MUTYH", "CDH17", "CEACAM5", "LGR5", "CD24", "TOP2A", "RRM2", "REG4"],
    "CAUSALdb_COB_FG02586_3229":        # 脑癌 (GBMx)
        ["GRIA2", "GRIK1", "PTEN", "TP53", "EGFR", "NF1", "IDH1", "CDK4", "MDM2", "RB1", "PDGFRA", "BARD1", "NRAS"],
    "CAUSALdb_NPG_PE06315_8813":        # 肾小球肾炎 (KIRC 背景可关注肾脏基因)
        ["PAX2", "PKD1", "PKD2", "NPHS1", "NPHS2", "WT1", "LAMB2", "PROM1", "VAV2", "UMOD", "PTPRO", "ITGB4", "RUNX3"],
    "CAUSALdb_LA_GCST004744_11179":     # 肺腺癌 (LUAD)
        ["SFTA3", "IGF1", "EGFR", "ALK", "EML4", "TP53", "STK11", "KEAP1", "MET", "ROS1", "BRAF", "KRAS", "RBM10", "EML4", "NFE2L2", "CDKN2A", "RBM20"],
    "CAUSALdb_MISCEAC_F900364_1489":    # 黑色素瘤 (SKCM)
        ["SLC45A2", "BRAF", "PRAME", "NRAS", "NF1", "KIT", "CDKN2A", "MITF", "BAP1", "TERT", "PTPN1", "CTNNB1", "DROSHA", "MLLT10", "RAC1", "TP53"],
    "BBJ_Urolithiasis_76":              # 尿石症 (KIRP 背景可关注肾脏/尿路基因)
        ["SLC17A2", "UGT1A9", "SLC17A1", "SLC17A3", "SLC22A6", "UMOD", "CASR", "VDR", "ALPL", "ANK1", "WNT5A", "TPH1", "ABCG2", "FLT4", "AKT2"],
}

trait_gene_dict: dict = {}

for _trait_code_ in trait_examples:
    sciv.ul.log().info(f"Gene: generating {_trait_code_}...")
    _trait_cancer_type_ = trait_info_calibration[trait_info_calibration["f_trait_code"] == _trait_code_]["cancer_type"].values[0]
    _cell_index_ = trs_archr.obs[trs_archr.obs["cell_type"] == _trait_cancer_type_ + " cells"].index
    _cell_index_ = _cell_index_.str.replace("#", "_")
    _trait_scores_ = trs_archr[_cell_index_, _trait_code_].X.todense().A.flatten()
    gene_delete_index = gene_scores[_cell_index_].layers["impute"].sum(axis=0) == 0
    gene_impute = gene_scores[_cell_index_, ~gene_delete_index]
    sciv.ul.log().info(f"Gene: {_trait_code_} spearmanr")
    spearmanr_scores, _ = sciv.tl.spearmanr(_trait_scores_, gene_impute.layers["impute"], axis=0)
    gene_info = gene_impute.var.copy()
    gene_info["trs_spearmanr"] = spearmanr_scores
    gene_info.sort_values(by="trs_spearmanr", ascending=False, inplace=True)
    trait_gene_dict.update({_trait_code_: gene_info})
    # selected_data = pd.concat([gene_info[["name", "trs_spearmanr"]].head(5), gene_info[["name", "trs_spearmanr"]].tail(5)])
    _trait_gene_list_ = cancer_gene_whitelist[_trait_code_]
    _output_ = f"{along_output}/correlation/gene"
    file.makedirs(_output_)
    sciv.pl.bar_correlation(
        gene_info,
        "name",
        "trs_spearmanr",
        width=3,
        height=3,
        text_labels=_trait_gene_list_,
        label="Spearman correlation",
        rasterized=True,
        antialiased=False,
        close=False
    )
    sciv.ul.plot_end(
        title=f"Gene {_trait_code_}",
        x_name="Gene",
        y_name="Spearman correlation",
        dpi=12000,
        output=f"{_output_}/{_trait_cancer_type_}_{_trait_code_}_gene_trs_spearman_correlation.pdf"
    )

trait_tf_dict: dict = {}

for _trait_code_ in trait_examples:
    sciv.ul.log().info(f"TF: generating {_trait_code_}...")
    _trait_cancer_type_ = trait_info_calibration[trait_info_calibration["f_trait_code"] == _trait_code_]["cancer_type"].values[0]
    _cell_index_ = trs_archr.obs[trs_archr.obs["cell_type"] == _trait_cancer_type_ + " cells"].index
    _cell_index_ = _cell_index_.str.replace("#", "_")
    _trait_scores_ = trs_archr[_cell_index_, _trait_code_].X.todense().A.flatten()
    tf_delete_index = tf_scores[_cell_index_].layers["impute"].sum(axis=0) == 0
    tf_impute = tf_scores[_cell_index_, ~tf_delete_index]
    sciv.ul.log().info(f"TF: {_trait_code_} spearmanr")
    spearmanr_scores, _ = sciv.tl.spearmanr(_trait_scores_, tf_impute.layers["impute"], axis=0)
    tf_info = tf_impute.var.copy()
    tf_info["trs_spearmanr"] = spearmanr_scores
    tf_info.sort_values(by="trs_spearmanr", ascending=False, inplace=True)
    trait_tf_dict.update({_trait_code_: tf_info})
    selected_data = pd.concat([tf_info[["name", "trs_spearmanr"]].head(10), tf_info[["name", "trs_spearmanr"]].tail(10)])
    _output_ = f"{along_output}/correlation/tf"
    file.makedirs(_output_)
    sciv.pl.bar_correlation(
        tf_info,
        "name",
        "trs_spearmanr",
        text_labels=selected_data["name"].tolist(),
        label="Spearman correlation",
        title=f"TF {_trait_code_}",
        x_name="TF",
        y_name="Spearman correlation",
        output=f"{_output_}/{_trait_cancer_type_}_{_trait_code_}_tf_trs_spearman_correlation.pdf"
    )
    _tf_cell_trs_ = sciv.pp.adata_map_df(trs_archr[_cell_index_, _trait_code_], "value")
    _middle_value_ = tf_info["trs_spearmanr"].max() / 2
    tf_selected_data = tf_info[(tf_info["trs_spearmanr"] >= _middle_value_) | (tf_info["trs_spearmanr"] <= -_middle_value_)]
    tf_activity_sort_heatmap = tf_impute[_tf_cell_trs_.sort_values(by="value")[::-1].index]
    tf_activity_sort_heatmap = tf_activity_sort_heatmap[:, tf_selected_data["name"]].copy()
    sciv.ul.fig, sciv.ul.ax = plt.subplots(figsize=(5, 3))
    sciv.pl.heatmap_annotation(
        adata=tf_activity_sort_heatmap.T,
        label="Tf activities",
        is_sort=False,
        row_legend=True,
        col_legend=True,
        x_name="Cell",
        y_name="TF",
        col_name="cell_type",
        cluster_method="median",
        cluster_metric="euclidean",
        anno_specific_labels=selected_data["name"].tolist(),
        row_score_name="trs_spearmanr",
        label_size=9,
        fontsize=9,
        cmap="seismic",
        output=f"{_output_}/{_trait_cancer_type_}_{_trait_code_}_cell_tf_activity_heatmap.pdf"
    )

sciv.fl.save_pkl({"gene": trait_gene_dict, "tf": trait_tf_dict}, f"{file_output}/trait_element.pkl")

"""
trait_element = sciv.fl.read_pkl(f"{file_output}/trait_element.pkl")
for trait_key, gene_info in trait_element["gene"].items():
    print(trait_key, "→", gene_info)
for trait_key, tf_info in trait_element["tf"].items():
    print(trait_key, "→", tf_info)
"""

marker_gene_list = pd.read_table(f"{archr_path}/TCGA_anno_markerGeneList.txt")

trait_element = sciv.fl.read_pkl(f"{file_output}/trait_element.pkl")
trait_gene_dict = trait_element["gene"]
trait_tf_dict = trait_element["tf"]

trait_gene_diff_dict = {}

for _trait_code_ in trait_examples:
    sciv.ul.log().info(f"Run {_trait_code_}...")
    _trait_cancer_type_ = trait_info_calibration[trait_info_calibration["f_trait_code"] == _trait_code_]["cancer_type"].values[0]
    _diff_gene_ = marker_gene_list[marker_gene_list["cancer_type"] == _trait_cancer_type_]["name"].tolist()
    _trait_gene_info_ = trait_gene_dict[_trait_code_]
    _trait_gene_info_top_ = _trait_gene_info_.head(500)
    _trait_gene_info_tail_ = _trait_gene_info_.tail(500)
    gene_intersection_top = set(_diff_gene_).intersection(set(_trait_gene_info_top_["name"].tolist()))
    gene_intersection_tail = set(_diff_gene_).intersection(set(_trait_gene_info_tail_["name"].tolist()))
    trait_gene_diff_dict.update({_trait_code_: {
        "top": gene_intersection_top,
        "tail": gene_intersection_tail
    }})

"""
>>> trait_gene_diff_dict
trait_gene_diff_dict = {'CAUSALdb_UTIKI_AT108_519': {'top': {'LIPC', 'B3GALT5', 'LIPC-AS1', 'LINC00671', 'CCR7', 'VGLL1', 'G6PC', 'HMGCS2', 'TEN1', 'TBX2-AS1', 'ADH6', 'AOC3', 'CYP3A7-CYP3A51P', 'SNX31', 'KRT20', 'C17orf82', 'TEN1-CDK3', 'CDK3', 'B3GALT5-AS1', 'CYP4B1', 'KRT12', 'TBX2'}, 'tail': set()}, 'CAUSALdb_CRTOCICMNOB_GA474_5596': {'top': {'CACNG1', 'IL20', 'CACNG4', 'TMEM210', 'MAGEA9', 'ITIH6', 'AR', 'GNG13', 'SCGB2B3P', 'SCARNA6', 'TPSG1', 'DEFB132', 'MIR3621', 'LRRC26'}, 'tail': set()}, 'FinnGen_C3_COLON_ADENO_EXALLC_75': {'top': {'LINC02563', 'OR9Q2', 'MIR559', 'BCYRN1', 'IRF8', 'AQP12B', 'GAL3ST2', 'EDAR', 'HOXB7', 'HULC', 'IL20RA', 'MIR4732', 'MIR196A1', 'MIR4684', 'MIR144', 'AXIN2', 'C1QB', 'CXCL2', 'HOXB9', 'MIR451A', 'CXCL3', 'VIL1', 'KCTD17', 'CCL20'}, 'tail': {'LOC102724094', 'CEACAM18', 'MUC17'}}, 'CAUSALdb_COB_FG02586_3229': {'top': {'EPHA5-AS1', 'GABRB1', 'ARPP21', 'GRIA2', 'SLC35F1', 'GPM6A', 'CDH10', 'GRIK1', 'ZFHX4-AS1'}, 'tail': set()}, 'CAUSALdb_NPG_PE06315_8813': {'top': {'RNF165', 'BICC1', 'TTBK1', 'LINC00462', 'GLIS3', 'TMEM72', 'RHEX', 'PPP1R26', 'IGFBP4', 'LINC01954', 'UBD', 'PDZK1IP1', 'EVC', 'DCDC2', 'PAX2', 'C10orf99', 'C8orf74'}, 'tail': {'MIR10B', 'TRHDE-AS1', 'KCNK3', 'NR1H4', 'CES4A'}}, 'CAUSALdb_LA_GCST004744_11179': {'top': set(), 'tail': {'IGF1', 'MSC-AS1', 'MIPOL1', 'CDH17', 'OSR2', 'SOX17', 'ZFPM2', 'GRAP2', 'C7', 'RNU105C', 'COL14A1', 'SAMD12', 'MIR4637', 'SSTR1', 'TRPA1', 'SLC25A21-AS1', 'LOC102724710', 'MRTFA-AS1', 'LOC102724804', 'CHMP4C', 'EGFLAM-AS4', 'ADAMTS12', 'SELE', 'LINC00517', 'NCALD', 'LOC101927798', 'CLEC14A', 'SLC25A21', 'TTC6', 'STK3', 'GOLGA2P6', 'OBP2A', 'SNTB1', 'SNORA70F', 'LOC101927543', 'NIPAL2', 'HOOK3', 'MIR4503', 'ANKH'}}, 'CAUSALdb_MISCEAC_F900364_1489': {'top': {'LINC01640', 'AHRR', 'LCA10', 'CHCHD3', 'TRPM1', 'LINC01246', 'CINP', 'MIR6744', 'L1CAM', 'LINC01020', 'SLC45A2', 'SLC24A5', 'FYB1', 'CTD-2350J17.1', 'MIR582', 'SHC4', 'MIR211', 'CYSLTR2', 'GZMH', 'ZNF366', 'LOC100506682', 'ATP10A', 'LINC02121', 'TRIM63'}, 'tail': {'LINC00208', 'EPHA5-AS1', 'MIR5681A', 'LL22NC03-63E9.3', 'PRAME', 'AEBP1', 'LINC00977', 'DLC1', 'C8orf48'}}, 'BBJ_Urolithiasis_76': {'top': {'ADAMTS9', 'ATP11AUN', 'ADAMTS9-AS1', 'HTR2A', 'SLC17A1', 'TSPO2', 'DCDC2', 'DEFB1', 'CYS1', 'FAM170B-AS1', 'SCGB1D2', 'ADIG', 'LINCMD1', 'SLC17A3'}, 'tail': {'UGT1A8', 'HOXA10-AS', 'UGT1A4', 'UGT1A7', 'UGT1A10', 'UGT1A5', 'NECAB2', 'UGT1A6', 'UGT1A9'}}}
"""

for trait_key, gene_list in trait_gene_diff_dict.items():
    print(trait_key, "→", gene_list)


trait_gene_select_dict = {}

for _trait_code_ in trait_examples:
    sciv.ul.log().info(f"Run {_trait_code_}...")
    _trait_gene_info_ = trait_gene_dict[_trait_code_]
    _trait_gene_info_top_ = _trait_gene_info_.head(200)
    _trait_gene_info_tail_ = _trait_gene_info_.tail(200)
    trait_gene_select_dict.update({_trait_code_: {
        "top": _trait_gene_info_top_["name"].tolist(),
        "tail": _trait_gene_info_tail_["name"].tolist()
    }})

for trait_key, gene_list in trait_gene_select_dict.items():
    print(trait_key, "→", gene_list)

trait_gene_final_dict = {
    "CAUSALdb_UTIKI_AT108_519":         {"cancer": "BLCA", "top": "KRT20", "tail": ""},
    "CAUSALdb_CRTOCICMNOB_GA474_5596":  {"cancer": "BRCA", "top": "AZGP1", "tail": ""},
    "FinnGen_C3_COLON_ADENO_EXALLC_75": {"cancer": "COAD", "top": "PHGR1", "tail": "CEACAM18"},
    "CAUSALdb_COB_FG02586_3229":        {"cancer": "GBMx", "top": "GRIA2", "tail": "METRN"},
    "CAUSALdb_NPG_PE06315_8813":        {"cancer": "KIRC", "top": "PAX2", "tail": "EPHA7"},
    "CAUSALdb_LA_GCST004744_11179":     {"cancer": "LUAD", "top": "", "tail": "SFTA3"},
    "CAUSALdb_MISCEAC_F900364_1489":    {"cancer": "SKCM", "top": "SLC45A2", "tail": "PRAME"},
    "BBJ_Urolithiasis_76":              {"cancer": "KIRP", "top": "SLC17A2", "tail": "UGT1A9"},
}

for trait_key, trait_key_info in trait_gene_final_dict.items():
    _trait_cancer_type_ = trait_info_calibration[trait_info_calibration["f_trait_code"] == trait_key]["cancer_type"].values[0]
    _archr_cancer_cell_anno_ = pd.read_table(f"{archr_path}/cellColData_with_UMAP_{_trait_cancer_type_}.txt", index_col=0)
    _gene_score_output_ = f"{along_output}/bar_cell_gene"
    file.makedirs(_gene_score_output_)
    _output_ = f"{along_output}/scatter_cell_gene"
    sciv.ul.fig, sciv.ul.ax = plt.subplots(figsize=(2, 2))
    sciv.pl.scatter(
        _archr_cancer_cell_anno_,
        x="UMAP_Dimension_1",
        y="UMAP_Dimension_2",
        hue="SeuratCancerClusters",
        text_fontsize=3,
        text_lw=0.4,
        is_text=True,
        size=0.1,
        close=False
    )
    plt.legend(fontsize=4, title_fontsize=5, bbox_to_anchor=(1.05, 1), markerscale=10)
    sciv.ul.plot_end(x_name="UMAP1", y_name="UMAP2", output=f"{_output_}/cluster_scatter_{_trait_cancer_type_}_SeuratCancerClusters.pdf")
    _cell_idx_ = pd.Series(_archr_cancer_cell_anno_.index).str.split("#", expand=True)[1]
    for _elem_ in ["top", "tail"]:
        if trait_key_info[_elem_] == "":
            continue
        _gene_score_ = gene_scores[_cell_idx_, trait_key_info[_elem_]]
        _gene_score_.obs = _archr_cancer_cell_anno_
        df = sciv.pp.adata_map_df(_gene_score_, "value", layer="impute")
        sciv.ul.fig, sciv.ul.ax = plt.subplots(figsize=(2, 2))
        sciv.pl.scatter(
            df=df,
            x="UMAP_Dimension_1",
            y="UMAP_Dimension_2",
            x_name="UMAP1",
            y_name="UMAP2",
            hue="value",
            number=True,
            # cmap='viridis',
            size=0.1,
            output=f"{_output_}/gene_activity_score_scatter_{_trait_cancer_type_}_{trait_key_info[_elem_]}_{_elem_}.pdf",
        )
        cluster_order = sorted(
            df["SeuratCancerClusters"].unique(),
            key=lambda x: int(x.replace("C", ""))
        )
        df["SeuratCancerClusters"] = pd.Categorical(
            df["SeuratCancerClusters"],
            categories=cluster_order,
            ordered=True,
        )
        df = df.sort_values("SeuratCancerClusters").reset_index(drop=True)
        sciv.ul.fig, sciv.ul.ax = plt.subplots(figsize=(2, 4))
        ax = sciv.pl.box(
            df,
            x="SeuratCancerClusters",
            y="value",
            rotation=65,
            line_width=0.3,
            orient='h',
            is_sort=False,
            close=False
        )
        for spine in ax.spines.values():
            spine.set_visible(True)
            spine.set_color('#333333')
        ax.yaxis.grid(True, linestyle='--', alpha=0.4)
        ax.set_axisbelow(True)
        sciv.ul.plot_end(
            x_name="Gene activity score", y_name="Seurat cluster type", title=f"{_trait_cancer_type_}_{trait_key_info[_elem_]}",
            output=f"{_gene_score_output_}/gene_activity_score_bar_{_trait_cancer_type_}_{trait_key_info[_elem_]}_{_elem_}.pdf"
        )

trs_all = sciv.fl.read_h5ad(f"{data_path}/trs.h5ad")
trs_all.obs["cancer_type__cell_type"] = trs_all.obs["cancer_type"].astype(str) + "__" + trs_all.obs["cell_type"].astype(str)
trs_all_archr = trs_all.copy()
trs_all_archr.obs.index = trs_all_archr.obs.index.str.replace("#", "_")
trs_all_archr = trs_all_archr[gene_scores.obs.index].copy()

for trait_key, trait_key_info in trait_gene_final_dict.items():
    _trait_cancer_type_ = trait_key_info['cancer']
    _adata_df_ = sciv.pp.adata_map_df(trs_all_archr[:, trait_key], column="value", layer="tre")
    _adata_df_complete_ = sciv.ul.complete_ratio(df=_adata_df_, value="value", groupby="cancer_type")
    _output_ = f"{along_output}/bar_class_tre"
    file.makedirs(_output_)
    sciv.ul.fig, sciv.ul.ax = plt.subplots(figsize=(3, 1.2))
    sciv.pl.bar_class(
        df=_adata_df_complete_,
        title=f"{trait_key}-{_trait_cancer_type_} Enrichment",
        color=(
            cancer_base_colors[_trait_cancer_type_],
            "#d7d7d7"
        ),
        groupby="cancer_type",
        text_left_move=0.15,
        output=f"{_output_}/trs_bar_{_trait_cancer_type_}_{trait_key}_tre.pdf",
        **{"edgecolor": 'none', "linewidth": 0}
    )

# trs_all 中 layer=tre 的在指定癌症中的细胞富集和不富集的细胞在 TF 活性中 差异 pvalue

from statsmodels.stats.multitest import multipletests

for trait_key, trait_key_info in trait_gene_final_dict.items():
    _trait_cancer_type_ = trait_key_info['cancer']
    _trait_tre_ = trs_all_archr[trs_all_archr.obs["cell_type"] == _trait_cancer_type_ + " cells", trait_key].layers["tre"].todense().A.flatten()
    _cell_index_ = trs_all_archr.obs[trs_all_archr.obs["cell_type"] == _trait_cancer_type_ + " cells"].index
    tf_delete_index = tf_scores[_cell_index_].layers["impute"].sum(axis=0) == 0
    tf_impute = tf_scores[_cell_index_, ~tf_delete_index]
    sciv.ul.log().info(f"TF: {trait_key} {_trait_cancer_type_} p-value")
    p_value_list = []
    for tf_name in tqdm(tf_impute.var_names):
        tf_value = tf_impute[:, tf_name].layers["impute"].flatten()
        _, p_value = sciv.tl.get_stat_result(tf_value[_trait_tre_ == 1], tf_value[_trait_tre_ == 0], test_method="Mann-Whitney")
        p_value_list.append(p_value)
    _, p_adj_list, _, _ = multipletests(p_value_list, alpha=0.05, method="fdr_bh")
    tf_info = trait_tf_dict[trait_key].loc[tf_impute.var.index]
    tf_info["p_value"] = p_value_list
    tf_info["adj_p_value"] = p_adj_list
    p_adj_list[p_adj_list < 0] = np.min(p_adj_list) / 2
    tf_info["log10_adj_p_value"] = -np.log10(np.array(p_adj_list))


