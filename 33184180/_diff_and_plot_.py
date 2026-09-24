# -*- coding: UTF-8 -*-

import colorsys
import numpy as np
import pandas as pd

import matplotlib.colors as mcolors
import sciv
from PyComplexHeatmap import HeatmapAnnotation, anno_simple, ClusterMapPlotter, anno_label
from matplotlib import pyplot as plt
from pandas import DataFrame

file = sciv.ul.file_method("33184180_difference")

base_path: str = "/public/home/lcq/yuzhengmin/data/keti"
# base_path: str = "/work/home/ac1dyrvmyl/keti"

data_path: str = f"{base_path}/topic/result/33184180/data_use"
file_output: str = f"{base_path}/topic/result/33184180/data_use/difference"
plot_output: str = f"{base_path}/topic/plot/33184180/feat"

trait_info = pd.read_excel(f"{base_path}/project_code/sciv_reproducibility/33184180/data/traits.xlsx", sheet_name="All")
trait_info.index = trait_info["f_trait_code"].astype(str)

file.makedirs(file_output)

trs = sciv.fl.read_h5ad(f"{data_path}/trs_with_cell_type_3d.h5ad")

"""
>>> trs
AnnData object with n_obs × n_vars = 330332 × 15805
    obs: 'sample', 'barcodes', 'barcode', 'tissue', 'donor_id', 'day_of_pregnancy', 'sex', 'batch', 'total', 'total_deduplicated', 'total_deduplicated_peaks', 'total_deduplicated_tss', 'frip', 'frit', 'nFeature_peaks', 'seurat_clusters', 'tissue_umap_1', 'tissue_umap_2', 'cell_type', 'n_genes', 'n_counts', '_scvi_batch', '_scvi_labels', 'clusters', 'latent_umap1', 'latent_umap2', 'latent_tsne1', 'latent_tsne2', 'umap3d_1', 'umap3d_2', 'umap3d_3', 'tissue__cell_type'
    var: 'id', 'pp_sum', 'pp_mean', 'count', 'filename', 'labels', 'seed_cell_count', 'seed_cell_threshold'
"""

trs_diff = sciv.pp.get_difference_genes(trs, "tissue")
trs_diff.var.index.name = 'index'
sciv.fl.save_h5ad(trs_diff, f"{file_output}/trs_diff_trait_by_tissue.h5ad")
# trs_diff = sciv.fl.read_h5ad(f"{file_output}/trs_diff_trait_by_tissue.h5ad")

"""
>>> trs_diff
AnnData object with n_obs × n_vars = 15805 × 15
    obs: 'id', 'pp_sum', 'pp_mean', 'count', 'filename', 'labels', 'seed_cell_count', 'seed_cell_threshold'
    var: 'tissue', 'size'
    uns: 'diff_genes'
    layers: 'adjusted_p_value', 'log2_fold_change', 'p_value', 'rank_index'
"""

trs.obs["tissue__cell_type"] = trs.obs["tissue"].astype(str) + "__" + trs.obs["cell_type"].astype(str)

group_counts = trs.obs["tissue__cell_type"].value_counts()
valid_groups = group_counts[group_counts >= 2].index.tolist()
del group_counts
trs_cell_type = trs[trs.obs["tissue__cell_type"].isin(valid_groups), :]
del valid_groups

# Differences in cell types
trs_diff_cell_type = sciv.pp.get_difference_genes(trs_cell_type, "tissue__cell_type")
trs_diff_cell_type.var.index.name = 'index'
cell_type_split = trs_diff_cell_type.var["tissue__cell_type"].str.split("__", expand=True)
trs_diff_cell_type.var["tissue"] = cell_type_split[0]
trs_diff_cell_type.var["cell_type"] = cell_type_split[1]
sciv.fl.save_h5ad(trs_diff_cell_type, f"{file_output}/trs_diff_trait_by_cell_type.h5ad")
# trs_diff_cell_type = sciv.fl.read_h5ad(f"{file_output}/trs_diff_trait_by_cell_type.h5ad")

"""
>>> trs_diff_cell_type
AnnData object with n_obs × n_vars = 15805 × 122
    obs: 'id', 'pp_sum', 'pp_mean', 'count', 'filename', 'labels', 'seed_cell_count', 'seed_cell_threshold'
    var: 'tissue__cell_type', 'size', 'tissue', 'cell_type'
    uns: 'diff_genes'
    layers: 'adjusted_p_value', 'log2_fold_change', 'p_value', 'rank_index'
"""

mask_tissue = (
    (trs_diff.layers['log2_fold_change'] >= 1.25) &
    (trs_diff.layers['p_value'] <= 0.01)
)

mask_cell_type = (
    (trs_diff_cell_type.layers['log2_fold_change'] >= 1.25) &
    (trs_diff_cell_type.layers['p_value'] <= 0.01)
)

# 1. 提取两个对象的 tissue
tissues_diff = trs_diff.var['tissue'].values
tissues_cell = trs_diff_cell_type.var['tissue'].values

# 2. 建立映射：tissue -> 在 trs_diff 中的列索引
#    {tissue: index_in_trs_diff}
tissue_to_idx = {ct: i for i, ct in enumerate(tissues_diff)}

# 3. 构建广播索引：trs_diff_cell_type 每一列对应的 trs_diff 列索引
#    col_mapping[j] = trs_diff_cell_type 第 j 列的 tissue 在 trs_diff 中的列号
col_mapping = np.array([tissue_to_idx[ct] for ct in tissues_cell])

# 4. 广播
mask_tissue_broadcasted = mask_tissue[:, col_mapping]

# 5. 取得交集和索引
mask = mask_cell_type & mask_tissue_broadcasted
trait_indices, cell_type_indices = np.where(mask)
log2_fc_vals = trs_diff_cell_type.layers['log2_fold_change'][trait_indices, cell_type_indices]
rank_vals = trs_diff_cell_type.layers['rank_index'][trait_indices, cell_type_indices]

# 6. 组装 DataFrame
result_df = pd.DataFrame({
    'trait_index': trait_indices,
    'rank_index': rank_vals,
    'log2_fc_vals': log2_fc_vals,
    'tissue': trs_diff_cell_type.var['tissue'].values[cell_type_indices],
    'cell_type': trs_diff_cell_type.var['cell_type'].values[cell_type_indices]
})

# 7. 按 cancer_type cell_type rank_index 升序排序，然后按性状去重，保留排名最高的
result_df = result_df.sort_values('log2_fc_vals', ascending=False)
result_df = result_df.drop_duplicates(subset=['trait_index'], keep='first')
result_df = result_df.sort_values(['tissue', 'cell_type', 'rank_index'], ascending=True)

# 8. 从 trait_info 中按 result_unique 的性状顺序提取信息
trait_codes = trs_diff_cell_type.obs.index[result_df['trait_index'].values]
trait_info_filtered: DataFrame = trait_info.loc[trait_codes].copy()

# 9. 添加一列 tissue
trait_info_filtered['tissue'] = result_df['tissue'].values
trait_info_filtered['rank_index'] = result_df['rank_index'].values
trait_info_filtered['cell_type'] = result_df['cell_type'].values
trait_info_filtered.to_excel(f"{file_output}/trait_info_filtered.xlsx", index=False)

trs_diff_tissue_adata = sciv.pp.adata_group(trs[:, trait_codes], "tissue")
sciv.fl.save_h5ad(trs_diff_tissue_adata, f"{file_output}/trs_diff_filter_trait_by_tissue.h5ad")
# trs_diff_tissue_adata = sciv.fl.read_h5ad(f"{file_output}/trs_diff_filter_trait_by_tissue.h5ad")

"""
>>> trs_diff_tissue_adata
AnnData object with n_obs × n_vars = 15 × 7815
    obs: 'tissue'
    var: 'id', 'pp_sum', 'pp_mean', 'count', 'filename', 'labels', 'seed_cell_count', 'seed_cell_threshold'
    layers: 'median', 'sum'
"""

diff_output: str = f"{plot_output}/difference"
file.makedirs(diff_output)

sciv.ul.fig, sciv.ul.ax = plt.subplots(figsize=(3, 7))
sciv.pl.heatmap_annotation(
    adata=trs_diff_tissue_adata.T,
    title="TRS",
    label="Mean TRS",
    is_sort=False,
    row_legend=True,
    col_legend=True,
    row_anno_label=False,
    col_anno_label=True,
    x_name="Tissue type",
    y_name="Trait",
    col_name="tissue",
    x_label_rotation=65,
    label_size=9,
    fontsize=9,
    cmap="Oranges",
    row_show_names=True,
    col_show_names=True,
    output=f"{diff_output}/heatmap_trs_diff_tissue_mean.pdf"
)

trs_diff_cell_type_adata = sciv.pp.adata_group(
    adata=trs[:, trs_diff_tissue_adata.var_names], groupby="tissue__cell_type"
)

cell_type_split = trs_diff_cell_type_adata.obs["tissue__cell_type"].str.split("__", expand=True)
trs_diff_cell_type_adata.obs["tissue"] = cell_type_split[0]
trs_diff_cell_type_adata.obs["cell_type"] = cell_type_split[1]
sciv.fl.save_h5ad(trs_diff_cell_type_adata, f"{file_output}/trs_diff_filter_trait_by_cell_type.h5ad")
# trs_diff_cell_type_adata = sciv.fl.read_h5ad(f"{file_output}/trs_diff_filter_trait_by_cell_type.h5ad")

"""
>>> trs_diff_cell_type_adata
AnnData object with n_obs × n_vars = 122 × 7815
    obs: 'tissue__cell_type', 'tissue', 'cell_type'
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
    col_name="tissue",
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
trait_label = trait_label[trs_diff_tissue_adata.obs_names]

trait_code_list = []

for _trait_code_, _tissue_ in zip(trait_info_filtered["f_trait_code"], trait_info_filtered["tissue"]):
    _trait_label_ = trait_label.loc[_trait_code_, _tissue_]
    if _trait_label_ == 1:
        trait_code_list.append(_trait_code_)

# 1383
print("Trait count:", len(trait_code_list))

trs_cell_trait = trs[trs.obs.sort_values(['tissue', 'cell_type'], ascending=True).index, trait_code_list].copy().T
sciv.fl.save_h5ad(trs_cell_trait, f"{file_output}/trs_diff_filter_trait.h5ad")
# trs_cell_trait = sciv.fl.read_h5ad(f"{file_output}/trs_diff_filter_trait.h5ad")

"""
>>> trs_cell_trait
AnnData object with n_obs × n_vars = 1383 × 330332
    obs: 'id', 'pp_sum', 'pp_mean', 'count', 'filename', 'labels', 'seed_cell_count', 'seed_cell_threshold'
    var: 'sample', 'barcodes', 'barcode', 'tissue', 'donor_id', 'day_of_pregnancy', 'sex', 'batch', 'total', 'total_deduplicated', 'total_deduplicated_peaks', 'total_deduplicated_tss', 'frip', 'frit', 'nFeature_peaks', 'seurat_clusters', 'tissue_umap_1', 'tissue_umap_2', 'cell_type', 'n_genes', 'n_counts', '_scvi_batch', '_scvi_labels', 'clusters', 'latent_umap1', 'latent_umap2', 'latent_tsne1', 'latent_tsne2', 'umap3d_1', 'umap3d_2', 'umap3d_3', 'tissue__cell_type'
    uns: 'log1p', 'rank_genes_groups'
"""

trait_info_calibration = trait_info_filtered.loc[trait_code_list]
trait_info_calibration.to_excel(f"{file_output}/trait_info_filtered_calibration.xlsx", index=False)
# trait_info_calibration = pd.read_excel(f"{file_output}/trait_info_filtered_calibration.xlsx")
# trait_info_calibration.index = trait_info_calibration["f_trait_code"]

"""
>>> trait_info_calibration
                                       f_trait_id  f_trait_index                       f_trait_code  ...   tissue rank_index             cell_type
f_trait_code                                                                                         ...
FinnGen_CD2_BENIGN_ADRENAL_123     trait_id_14619          14619     FinnGen_CD2_BENIGN_ADRENAL_123  ...  adrenal         48  Adrenocortical cells
CAUSALdb_TMCST_FG03939_1795        trait_id_12436          12436        CAUSALdb_TMCST_FG03939_1795  ...  adrenal         66  Adrenocortical cells
CAUSALdb_BNAG_F900227_6106          trait_id_1097           1097         CAUSALdb_BNAG_F900227_6106  ...  adrenal        164  Adrenocortical cells
CAUSALdb_fluticasone_PE06994_6386  trait_id_14377          14377  CAUSALdb_fluticasone_PE06994_6386  ...  adrenal        173  Adrenocortical cells
CAUSALdb_WCBCGAFASSAM_DB664_7169   trait_id_13817          13817   CAUSALdb_WCBCGAFASSAM_DB664_7169  ...  adrenal        212  Adrenocortical cells
...                                           ...            ...                                ...  ...      ...        ...                   ...
CAUSALdb_COBC_GD01639_6762          trait_id_1997           1997         CAUSALdb_COBC_GD01639_6762  ...   thymus        677            Thymocytes
CAUSALdb_CLL_GD01351_3668           trait_id_1863           1863          CAUSALdb_CLL_GD01351_3668  ...   thymus        711            Thymocytes
CAUSALdb_COCCTC_GD01701_12462       trait_id_2081           2081      CAUSALdb_COCCTC_GD01701_12462  ...   thymus        717            Thymocytes
CAUSALdb_COIBC_GD01582_4275         trait_id_2171           2171        CAUSALdb_COIBC_GD01582_4275  ...   thymus        730            Thymocytes
CAUSALdb_COASCRTC_GD01443_671       trait_id_1987           1987      CAUSALdb_COASCRTC_GD01443_671  ...   thymus        770            Thymocytes

[1383 rows x 35 columns]
"""

trait_info_calibration.loc[trait_info_calibration["f_type"].index.str.contains('TOCIPR'), "f_type"] = "other"

trait_top = (
    trait_info_calibration[trait_info_calibration['f_type'] == 'disease']
    .sort_values('rank_index')
    .groupby('tissue', group_keys=False)
    .head(5)
)[["f_trait", "tissue", "cell_type"]]

trait_names: list = trait_top.index.values.tolist()

trait_examples = [
    "FinnGen_CD2_BENIGN_ADRENAL_123",
    "CAUSALdb_Anorexia_PE05674_76",
    "FinnGen_H7_GLAUCOMA_NTG_488",
    "CAUSALdb_AF_CA249_11399",
    "FinnGen_K11_PARALIL_780",
    "CAUSALdb_CKD_GD00545_12458",
    "CAUSALdb_KODOBT_PE04955_7146",
    "CAUSALdb_CMNOBAL_BE149_5455",
    "CAUSALdb_LOMG_GCST90093466_460",
    "CAUSALdb_CP_FG02678_2173",
    "CAUSALdb_OOMDCEBCPCATP_AT579_569",
    "CAUSALdb_MNOSCEAC_F900214_6066",
    "CAUSALdb_CCDTCAC_GD01320_7183"
]

trait_names.extend(trait_examples)
trait_names = list(set(trait_names))
trait_names.sort()
trait_info_calibration[trait_info_calibration["f_trait_code"].isin(trait_names)].to_excel(f"{file_output}/trait_info_label.xlsx", index=False)

trait_abbr_dict = {
    "FinnGen_CD2_BENIGN_ADRENAL_123": "BNAG",
    "CAUSALdb_BNAG_F900227_6106": "BNAG_F900227",
    "FinnGen_E4_CUSHING_264": "CS",
    "CAUSALdb_CS_F900524_10227": "CS_F900524",
    "CAUSALdb_COBANS_PE05561_2966": "COBANS",
    "CAUSALdb_COB_FG02586_3229": "COB",
    "CAUSALdb_Anorexia_PE05674_76": "Anorexia",
    "CAUSALdb_GAD_F900679_8583": "GAD",
    "CAUSALdb_SFN_FG00356_5812": "SFN_FG00356",
    "CAUSALdb_SFN_FG03217_12355": "SFN_FG03217",
    "CAUSALdb_ONR_PE05886_4117": "ONR",
    "CAUSALdb_IOLPC_F900964_2004": "IOLPC",
    "FinnGen_H7_GLAUCOMA_NTG_488": "NTG",
    "CAUSALdb_RARC_F901012_1304": "RARC",
    "CAUSALdb_MG_F900822_8994": "MG",
    "CAUSALdb_AF_CA249_11399": "AF",
    "FinnGen_I9_AVBLOCK_589": "AVB",
    "CAUSALdb_Hypopotassemia_PE05706_3416": "HYPOK",
    "CAUSALdb_PT_F901174_8133": "PT",
    "CAUSALdb_LLE_PE04987_2972": "LE",
    "FinnGen_K11_PARALIL_780": "PI",
    "CAUSALdb_BNC_F900246_2103": "BNC",
    "FinnGen_E4_LACTONAS_292": "LI",
    "CAUSALdb_AC_PE06233_8476": "AC",
    "CAUSALdb_Appendicitis_PE06234_672": "APP",
    "CAUSALdb_CKD_GD00545_12458": "CKD",
    "FinnGen_Z21_KIDNEY_TRANSPLANT_STATUS_1230": "KTS",
    "FinnGen_N14_DIALYSIS_1009": "DIALYSIS",
    "FinnGen_N14_GLOMER_NEPHRITIS_1032": "GN",
    "CAUSALdb_MONV_PE05009_1847": "ONV",
    "CAUSALdb_DSIZPHOMNOUT_MR15276_12860": "PHMNUT",
    "CAUSALdb_CPCOCN_PE03711_12821": "COVID19",
    "CAUSALdb_NFLDILIB_GCST90275044_14474": "NAFLD_LEAN",
    "CAUSALdb_KC_BE112_2308": "CHOLE",
    "CAUSALdb_KODOBT_PE04955_7146": "BTOD_PE04955",
    "CAUSALdb_ODOBT_PE06299_6363": "BTOO_PE06299",
    "CAUSALdb_PO_F901267_2050": "PO",
    "CAUSALdb_KAS_FG02749_1096": "KAS",
    "CAUSALdb_OWON_PE06735_3876": "OWON",
    "CAUSALdb_PP_F901258_663": "PP_F901258",
    "FinnGen_J10_PLEURPLAGUE_679": "PP",
    "CAUSALdb_CMNOBAL_BE149_5455": "LUNGCA",
    "CAUSALdb_IDDWM_PE06566_5008": "IDDWM",
    "CAUSALdb_SCD_GCST90132193_2076": "SEV_COVID",
    "FinnGen_M13_ILIOTIBBAND_928": "ITBS",
    "CAUSALdb_MS_AT343_7340": "SPOND",
    "CAUSALdb_LOMG_GCST90093466_460": "LOMG",
    "CAUSALdb_MODOC_PE05040_2168": "ODOC",
    "CAUSALdb_CP_FG02678_2173": "CP",
    "CAUSALdb_ODOP_F901415_7488": "ODOP",
    "CAUSALdb_EO_AT027_11871": "OBES",
    "CAUSALdb_EEOAOH_AT381_541": "OAH",
    "CAUSALdb_PC_GD00910_3033": "PC",
    "FinnGen_O15_PREG_OTHER_MAT_DISORD_1110": "OMDRP",
    "FinnGen_O15_ANTEPART_HAEM_NAS_1076": "APH",
    "CAUSALdb_OOMDCEBCPCATP_AT579_569": "OMDCE",
    "CAUSALdb_OOOOCNEC_AT012_9815": "OOCNEC",
    "CAUSALdb_AIHA_GCST90270866_14361": "ANYINFECT",
    "CAUSALdb_NL_F901160_2859": "NL_F901160",
    "FinnGen_I9_LYMPHADE_616": "NL",
    "CAUSALdb_Agranulocytosis_F900412_471": "AGRA",
    "CAUSALdb_MNOSCEAC_F900214_6066": "MNST",
    "CAUSALdb_HLCEAC_F900355_5640": "HL",
    "CAUSALdb_CCSRHLHD_FG04673_4297": "HL_SR",
    "CAUSALdb_FLCEAC_F900353_12182": "FL",
    "CAUSALdb_CCDTCAC_GD01320_7183": "CD4_CD8dim",
    "BBJ_GD_30": "GD",
    "CAUSALdb_DA_AT037_3239": "AGRA_AT037",
}

# DataFrame
df: DataFrame = trs_cell_trait.to_df()
col_anno: DataFrame = trs_cell_trait.var.copy()

df.index = [trait_abbr_dict.get(t, t) for t in df.index]

# 柔和现代的15色基础配色 (对应15个器官)
organ_base_colors = {
    'adrenal':    '#4C72B0',  # 柔蓝
    'cerebellum': '#DD8452',  # 柔橙
    'cerebrum':   '#55A868',  # 柔绿
    'eye':        '#C44E52',  # 柔红
    'heart':      '#8172B3',  # 柔紫
    'intestine':  '#937860',  # 柔棕
    'kidney':     '#DA8BC3',  # 柔粉
    'liver':      '#8CD17D',  # 柔浅绿
    'lung':       '#64B5CD',  # 柔青
    'muscle':     '#E5AE38',  # 柔黄
    'pancreas':   '#9D7BC4',  # 柔淡紫
    'placenta':   '#E07B39',  # 柔深橙
    'spleen':     '#5E6770',  # 柔灰蓝
    'stomach':    '#B07C84',  # 柔旧红
    'thymus':     '#79A4C7',  # 柔浅蓝
}

categories = col_anno["tissue__cell_type"].unique()

def gradient_color(base_hex, index, total):
    """在 HLS 空间做平滑亮度渐变，保持色相和饱和度不变"""
    rgb = mcolors.to_rgb(base_hex)
    h, l, s = colorsys.rgb_to_hls(*rgb)
    # 亮度范围：0.30(较暗) → 0.78(较亮)，避免过暗或过白
    l_min, l_max = 0.30, 0.78
    new_l = l_min + (index / max(total - 1, 1)) * (l_max - l_min)
    return colorsys.hls_to_rgb(h, new_l, s)

# 生成颜色字典
color_dict = {}
for tissue in organ_base_colors:
    base = organ_base_colors[tissue]
    # 关键修正：对细胞类型按名称排序，保证亮度渐变是连续的
    tissue_cells = sorted(
        [c for c in categories if c.startswith(tissue + '__')],
        key=lambda x: x.split('__')[1]
    )
    n = len(tissue_cells)
    for i, cc in enumerate(tissue_cells):
        color_dict[cc] = gradient_color(base, i, n)

fig, ax = plt.subplots(figsize=(5, 10))

col_ha = HeatmapAnnotation(
    label=anno_label(
        col_anno["tissue"],
        merge=True,
        extend=True,
        frac=0.2,
        relpos=(0.5, 0),
        colors=organ_base_colors
    ),
    OrganType=anno_simple(
        col_anno["tissue"],
        colors=organ_base_colors,
        legend=True,
        text_kws={'fontsize': 8},
        height=2
    ),
    CellType=anno_simple(
        col_anno["tissue__cell_type"],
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
    row_dendrogram=False
)

plt.savefig(f"{diff_output}/heatmap_trs_diff_cell.pdf", bbox_inches='tight', pad_inches=0.1)
plt.close('all')

along_output: str = f"{plot_output}/along"

# for _trait_code_ in trait_info_calibration.index:
for _trait_code_ in trait_examples:
    _trait_tissue_ = trait_info_calibration[trait_info_calibration["f_trait_code"] == _trait_code_]["tissue"].values[0]
    df = sciv.pp.adata_map_df(trs_diff_cell_type_adata[:, _trait_code_], "value")
    _output_ = f"{along_output}/violin_cell_type"
    file.makedirs(_output_)
    sciv.ul.fig, sciv.ul.ax = plt.subplots(figsize=(3.5, 1.5))
    sciv.pl.violin_significance(
        df=df,
        value="value",
        groupby="tissue",
        palette=organ_base_colors,
        order_names=list(organ_base_colors.keys()),
        legend=False,
        line_width=0.2,
        marker_size=1.5,
        strip_alpha=0.6,
        strip_line_width=0.2,
        inner_kws={
            'box_width': 7,
            'color': '#000000',
            'linewidth': 0.1,
            'alpha': 0.35
        },
        title=_trait_code_,
        x_name="Tissue",
        y_name="TRS",
        output=f"{_output_}/trs_tissue_violin_{_trait_tissue_}_{_trait_code_}.pdf"
    )
    _output_ = f"{along_output}/manhattan_cell_type"
    file.makedirs(_output_)
    labels = df[df["value"] > 0.4]["tissue__cell_type"].values.tolist()
    sciv.ul.fig, sciv.ul.ax = plt.subplots(figsize=(3.5, 1))
    ax = sciv.pl.manhattan(
        df=df,
        y="value",
        groupby="tissue",
        label="tissue__cell_type",
        labels=labels,
        colors=list(organ_base_colors.values()),
        y_limit=(0, df["value"].values.max() + 0.1),
        size=4,
        close=False
    )
    ax.set_xticklabels(ax.get_xticklabels(), rotation=65, ha='right')
    sciv.ul.plot_end(title=_trait_code_, x_name="Cell type", y_name="Mean TRS", output=f"{_output_}/trs_tissue_manhattan_{_trait_tissue_}_{_trait_code_}.pdf")

for _trait_code_ in trait_examples:
    _trait_tissue_ = trait_info_calibration[trait_info_calibration["f_trait_code"] == _trait_code_]["tissue"].values[0]
    df = sciv.pp.adata_map_df(trs_cell_trait[_trait_code_], "value")
    _output_ = f"{along_output}/violin_cell"
    file.makedirs(_output_)
    sciv.ul.fig, sciv.ul.ax = plt.subplots(figsize=(3.5, 1.5))
    sciv.pl.violin_significance(
        df=df,
        value="value",
        groupby="tissue",
        palette=organ_base_colors,
        order_names=list(organ_base_colors.keys()),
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
        x_name="Tissue",
        y_name="TRS",
        output=f"{_output_}/trs_tissue_violin_{_trait_tissue_}_{_trait_code_}.pdf"
    )
    df_tissue = df[df["tissue"] == _trait_tissue_]
    df_tissue["cell_type"] = df_tissue["cell_type"].astype(str)
    sciv.ul.fig, sciv.ul.ax = plt.subplots(figsize=(3.5, 1.5))
    ax = sciv.pl.violin_significance(
        df=df_tissue,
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
        title=_trait_code_ + " " + _trait_tissue_,
        x_name="Cell type",
        y_name="TRS",
        output=f"{_output_}/trs_tissue_cell_type_violin_{_trait_tissue_}_{_trait_code_}.pdf"
    )
