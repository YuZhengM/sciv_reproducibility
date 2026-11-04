# -*- coding: UTF-8 -*-

import colorsys
import numpy as np
import pandas as pd

import matplotlib.colors as mcolors
import sciv
from PyComplexHeatmap import HeatmapAnnotation, anno_simple, ClusterMapPlotter, anno_label
from matplotlib import pyplot as plt
from pandas import DataFrame

file = sciv.ul.file_method("prefrontal_cortex_GSE168408")

base_path: str = "/public/home/lcq/yuzhengmin/data/keti"
# base_path: str = "/work/home/ac1dyrvmyl/keti"

data_path: str = f"{base_path}/topic/result/GSE168408/data"
file_output: str = f"{base_path}/topic/result/GSE168408/data/difference"
plot_output: str = f"{base_path}/topic/plot/GSE168408/feat"

trait_info = pd.read_excel(f"{base_path}/project_code/sciv_reproducibility/brain/prefrontal_cortex_GSE168408/data/traits.xlsx", sheet_name="All")
trait_info.index = trait_info["f_trait_code"].astype(str)

file.makedirs(file_output)

trs = sciv.fl.read_h5ad(f"{data_path}/trs_with_cell_type_3d.h5ad")

"""
>>> trs
AnnData object with n_obs × n_vars = 58040 × 15805
    obs: 'sample', 'barcodes', 'barcode', 'n_genes', 'n_counts', '_scvi_batch', '_scvi_labels', 'clusters', 'latent_umap1', 'latent_umap2', 'latent_tsne1', 'latent_tsne2', 'umap3d_1', 'umap3d_2', 'umap3d_3', 'predictedCell', 'predictedGroup', 'time', 'anno_cell_type', 'anno_subtype', 'anno_state', 'anno_layer', 'anno_origin'
    var: 'id', 'pp_sum', 'pp_mean', 'count', 'filename', 'labels', 'seed_cell_count', 'seed_cell_threshold'
"""

cell_anno = trs.obs.copy()
cell_anno.sort_values(["anno_cell_type", "anno_subtype"], inplace=True)
trs = trs[cell_anno.index]

trs_diff = sciv.pp.get_difference_genes(trs, "anno_cell_type")
trs_diff.var.index.name = 'index'
sciv.fl.save_h5ad(trs_diff, f"{file_output}/trs_diff_trait_by_anno_cell_type.h5ad")
# trs_diff = sciv.fl.read_h5ad(f"{file_output}/trs_diff_trait_by_anno_cell_type.h5ad")

"""
>>> trs_diff
AnnData object with n_obs × n_vars = 15805 × 8
    obs: 'id', 'pp_sum', 'pp_mean', 'count', 'filename', 'labels', 'seed_cell_count', 'seed_cell_threshold'
    var: 'anno_cell_type', 'size'
    uns: 'diff_genes'
    layers: 'p_value', 'adjusted_p_value', 'log2_fold_change', 'rank_index'
"""

cell_type_subtype = cell_anno[["anno_cell_type", "anno_subtype"]].drop_duplicates()
subtype_cell_type_dict = dict(zip(cell_type_subtype["anno_subtype"], cell_type_subtype["anno_cell_type"]))

trs_diff_subtype = sciv.pp.get_difference_genes(trs, "anno_subtype")
trs_diff_subtype.var.index.name = 'index'
trs_diff_subtype.var["anno_cell_type"] = trs_diff_subtype.var["anno_subtype"].map(subtype_cell_type_dict)
sciv.fl.save_h5ad(trs_diff_subtype, f"{file_output}/trs_diff_trait_by_anno_subtype.h5ad")
# trs_diff_subtype = sciv.fl.read_h5ad(f"{file_output}/trs_diff_trait_by_anno_subtype.h5ad")

"""
>>> trs_diff_subtype
AnnData object with n_obs × n_vars = 15805 × 24
    obs: 'id', 'pp_sum', 'pp_mean', 'count', 'filename', 'labels', 'seed_cell_count', 'seed_cell_threshold'
    var: 'anno_subtype', 'size', 'anno_cell_type'
    uns: 'diff_genes'
    layers: 'p_value', 'adjusted_p_value', 'log2_fold_change', 'rank_index'
"""

mask_cell_type = (
    (trs_diff.layers['log2_fold_change'] >= 1.25) &
    (trs_diff.layers['p_value'] <= 0.01)
)

mask_subtype = (
    (trs_diff_subtype.layers['log2_fold_change'] >= 1.25) &
    (trs_diff_subtype.layers['p_value'] <= 0.01)
)

anno_cell_type_diff = trs_diff.var['anno_cell_type'].values
anno_subtype_cell = trs_diff_subtype.var['anno_cell_type'].values
anno_cell_type_to_idx = {ct: i for i, ct in enumerate(anno_cell_type_diff)}
col_mapping = np.array([anno_cell_type_to_idx[ct] for ct in anno_subtype_cell])
mask_cell_type_broadcasted = mask_cell_type[:, col_mapping]
mask = mask_subtype & mask_cell_type_broadcasted
trait_indices, subtype_indices = np.where(mask)
log2_fc_vals = trs_diff_subtype.layers['log2_fold_change'][trait_indices, subtype_indices]
rank_vals = trs_diff_subtype.layers['rank_index'][trait_indices, subtype_indices]

# DataFrame
result_df = pd.DataFrame({
    'trait_index': trait_indices,
    'rank_index': rank_vals,
    'log2_fc_vals': log2_fc_vals,
    'anno_cell_type': trs_diff_subtype.var['anno_cell_type'].values[subtype_indices],
    'anno_subtype': trs_diff_subtype.var['anno_subtype'].values[subtype_indices]
})

# 按 cancer_type cell_type rank_index 升序排序，然后按性状去重，保留排名最高的
result_df = result_df.sort_values('log2_fc_vals', ascending=False)
result_df = result_df.drop_duplicates(subset=['trait_index'], keep='first')
result_df = result_df.sort_values(['anno_cell_type', 'anno_subtype', 'rank_index'], ascending=True)

# 从 trait_info 中按 result_unique 的性状顺序提取信息
trait_codes = trs_diff_subtype.obs.index[result_df['trait_index'].values]
trait_info_filtered: DataFrame = trait_info.loc[trait_codes].copy()

trait_info_filtered['anno_cell_type'] = result_df['anno_cell_type'].values
trait_info_filtered['rank_index'] = result_df['rank_index'].values
trait_info_filtered['anno_subtype'] = result_df['anno_subtype'].values
trait_info_filtered.to_excel(f"{file_output}/trait_info_filtered.xlsx", index=False)

trs_diff_cell_type_adata = sciv.pp.adata_group(trs[:, trait_codes], "anno_cell_type")
sciv.fl.save_h5ad(trs_diff_cell_type_adata, f"{file_output}/trs_diff_filter_trait_by_anno_cell_type.h5ad")
# trs_diff_cell_type_adata = sciv.fl.read_h5ad(f"{file_output}/trs_diff_filter_trait_by_anno_cell_type.h5ad")

"""
>>> trs_diff_cell_type_adata
AnnData object with n_obs × n_vars = 8 × 9602
    obs: 'anno_cell_type'
    var: 'id', 'pp_sum', 'pp_mean', 'count', 'filename', 'labels', 'seed_cell_count', 'seed_cell_threshold'
    layers: 'sum', 'median'
"""

diff_output: str = f"{plot_output}/difference"
file.makedirs(diff_output)

sciv.ul.fig, sciv.ul.ax = plt.subplots(figsize=(3, 7))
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
    col_name="anno_cell_type",
    x_label_rotation=65,
    label_size=9,
    fontsize=9,
    cmap="Oranges",
    row_show_names=True,
    col_show_names=True,
    output=f"{diff_output}/heatmap_trs_diff_anno_cell_type_mean.pdf"
)

trs_diff_subtype_adata = sciv.pp.adata_group(
    adata=trs[cell_anno.index, trs_diff_cell_type_adata.var_names], groupby="anno_subtype", extra_column="anno_cell_type"
)

trs_diff_subtype_adata = trs_diff_subtype_adata[list(subtype_cell_type_dict.keys())].copy()

sciv.fl.save_h5ad(trs_diff_subtype_adata, f"{file_output}/trs_diff_filter_trait_by_anno_subtype.h5ad")
# trs_diff_subtype_adata = sciv.fl.read_h5ad(f"{file_output}/trs_diff_filter_trait_by_anno_subtype.h5ad")

"""
>>> trs_diff_subtype_adata
AnnData object with n_obs × n_vars = 24 × 9602
    obs: 'anno_cell_type', 'anno_subtype'
    var: 'id', 'pp_sum', 'pp_mean', 'count', 'filename', 'labels', 'seed_cell_count', 'seed_cell_threshold'
    layers: 'sum', 'median'
"""

sciv.ul.fig, sciv.ul.ax = plt.subplots(figsize=(5, 7))
sciv.pl.heatmap_annotation(
    adata=trs_diff_subtype_adata.T,
    title="TRS",
    label="Mean TRS",
    is_sort=False,
    row_legend=True,
    col_legend=True,
    row_anno_label=False,
    col_anno_label=True,
    x_name="Subtype",
    y_name="Trait",
    col_name="anno_cell_type",
    x_label_rotation=65,
    label_size=9,
    fontsize=9,
    cmap="Oranges",
    row_show_names=True,
    col_show_names=True,
    output=f"{diff_output}/heatmap_trs_diff_anno_subtype_mean.pdf"
)

# trait_info_filtered = pd.read_excel(f"{file_output}/trait_info_filtered.xlsx")
# trait_info_filtered.index = trait_info_filtered["f_trait_code"].astype(str)
trait_label = pd.read_excel(f"{base_path}/project_code/sciv_reproducibility/brain/prefrontal_cortex_GSE168408/data/trait_TCGA_organ_with_label.xlsx", index_col=0)
trait_label = trait_label[["GBMx", "cerebellum", "cerebrum"]]

trait_code_list = []

for _trait_code_ in trait_info_filtered["f_trait_code"]:
    for _name_ in trait_label.columns:
        _trait_label_ = trait_label.loc[_trait_code_, _name_]
        if _trait_label_ == 1 and _trait_code_ not in trait_code_list:
            trait_code_list.append(_trait_code_)

# 1775
print("Trait count:", len(trait_code_list))

trs_cell_trait = trs[cell_anno.index, trait_code_list].copy().T
sciv.fl.save_h5ad(trs_cell_trait, f"{file_output}/trs_diff_filter_trait.h5ad")
# trs_cell_trait = sciv.fl.read_h5ad(f"{file_output}/trs_diff_filter_trait.h5ad")

"""
>>> trs_cell_trait
AnnData object with n_obs × n_vars = 1775 × 58040
    obs: 'id', 'pp_sum', 'pp_mean', 'count', 'filename', 'labels', 'seed_cell_count', 'seed_cell_threshold'
    var: 'sample', 'barcodes', 'barcode', 'n_genes', 'n_counts', '_scvi_batch', '_scvi_labels', 'clusters', 'latent_umap1', 'latent_umap2', 'latent_tsne1', 'latent_tsne2', 'umap3d_1', 'umap3d_2', 'umap3d_3', 'predictedCell', 'predictedGroup', 'time', 'anno_cell_type', 'anno_subtype', 'anno_state', 'anno_layer', 'anno_origin'
    uns: 'log1p', 'rank_genes_groups'
"""

trait_info_calibration = trait_info_filtered.loc[trait_code_list]
trait_info_calibration.to_excel(f"{file_output}/trait_info_filtered_calibration.xlsx", index=False)
# trait_info_calibration = pd.read_excel(f"{file_output}/trait_info_filtered_calibration.xlsx")
# trait_info_calibration.index = trait_info_calibration["f_trait_code"]

"""
>>> trait_info_calibration
                                           f_trait_id  f_trait_index                           f_trait_code  ... anno_cell_type rank_index anno_subtype
id                                                                                                           ...
CAUSALdb_MLIPCROFSR_FG01098_1385        trait_id_7091           7091       CAUSALdb_MLIPCROFSR_FG01098_1385  ...          Astro          8        Astro
CAUSALdb_ANVASDOLSO_GCST90016599_6685    trait_id_533            533  CAUSALdb_ANVASDOLSO_GCST90016599_6685  ...          Astro         11        Astro
CAUSALdb_QNOHOHOE_FG01990_2941         trait_id_10716          10716         CAUSALdb_QNOHOHOE_FG01990_2941  ...          Astro         12        Astro
CAUSALdb_QNOHOHOE_PE03526_5274         trait_id_10719          10719         CAUSALdb_QNOHOHOE_PE03526_5274  ...          Astro         21        Astro
CAUSALdb_MLISFOFOFSL_FG01209_7892       trait_id_7124           7124      CAUSALdb_MLISFOFOFSL_FG01209_7892  ...          Astro         24        Astro
...                                               ...            ...                                    ...  ...            ...        ...          ...
CAUSALdb_TMCTS_MR23929_2441            trait_id_12473          12473            CAUSALdb_TMCTS_MR23929_2441  ...            Vas       2403          Vas
CAUSALdb_Stroke_GCST90104544_9979      trait_id_11640          11640      CAUSALdb_Stroke_GCST90104544_9979  ...            Vas       2406          Vas
CAUSALdb_IS_GCST90104545_1612           trait_id_5613           5613          CAUSALdb_IS_GCST90104545_1612  ...            Vas       2559          Vas
CAUSALdb_MOIPCROFSR_FG01287_2661        trait_id_7400           7400       CAUSALdb_MOIPCROFSR_FG01287_2661  ...            Vas       2560          Vas
CAUSALdb_MMIFOFS_FG01029_8291           trait_id_7193           7193          CAUSALdb_MMIFOFS_FG01029_8291  ...            Vas       3119          Vas

[1775 rows x 35 columns]
"""

trait_info_calibration.loc[trait_info_calibration["f_type"].index.str.contains('TOCIPR'), "f_type"] = "other"

trait_top = (
    trait_info_calibration[trait_info_calibration['f_type'] == 'disease']
    .sort_values('rank_index')
    .groupby('anno_cell_type', group_keys=False)
    .head(5)
)[["f_trait", "anno_cell_type", "anno_subtype"]]

trait_names: list = trait_top.index.values.tolist()

trait_examples = trait_top.index.tolist()

trait_names.extend(trait_examples)
trait_names = list(set(trait_names))
trait_names.sort()
trait_info_calibration[trait_info_calibration["f_trait_code"].isin(trait_names)].to_excel(f"{file_output}/trait_info_label.xlsx", index=False)

trait_abbr_dict = dict(zip(trait_examples, trait_examples))

# DataFrame
df: DataFrame = trs_cell_trait.to_df()
col_anno: DataFrame = trs_cell_trait.var.copy()

df.index = [trait_abbr_dict.get(t, t) for t in df.index]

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

def lerp(a, b, t):
    return a + (b - a) * t

def gradient_shades(base_hex, n, l_min=0.30, l_max=0.78):
    """保持色相/饱和度不变，生成 n 个亮度渐变颜色（暗→亮）"""
    h, l, s = colorsys.rgb_to_hls(*mcolors.to_rgb(base_hex))
    return [
        mcolors.to_rgb(colorsys.hls_to_rgb(h, lerp(l_min, l_max, i / max(n - 1, 1)), s))
        for i in range(n)
    ]

cell_types = sorted(cell_anno["anno_cell_type"].astype(str).unique())

celltype_subtypes = {
    ct: sorted(cell_anno.loc[
        cell_anno["anno_cell_type"].astype(str) == ct, "anno_subtype"
    ].astype(str).unique())
    for ct in cell_types
}

celltype_color_dict = {}
for i, ct in enumerate(cell_types):
    celltype_color_dict[ct] = cell_type_base_colors.get(ct, _fallback[i % len(_fallback)])

cmap_celltype_obj = mcolors.ListedColormap(
    [celltype_color_dict[ct] for ct in cell_types], name='cell_type_cmap'
)

subtype_color_dict = {}
for ct in cell_types:
    subtypes = celltype_subtypes[ct]
    shades = gradient_shades(celltype_color_dict[ct], len(subtypes))
    for st, c in zip(subtypes, shades):
        subtype_color_dict[st] = c

fig, ax = plt.subplots(figsize=(5, 10))

col_ha = HeatmapAnnotation(
    label=anno_label(
        col_anno["anno_cell_type"],
        merge=True,
        extend=True,
        frac=0.2,
        relpos=(0.5, 0),
        colors=cell_type_base_colors
    ),
    OrganType=anno_simple(
        col_anno["anno_cell_type"],
        colors=cell_type_base_colors,
        legend=True,
        text_kws={'fontsize': 8},
        height=2
    ),
    CellType=anno_simple(
        col_anno["anno_subtype"],
        colors=subtype_color_dict,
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


"""
Layer
"""

trs_diff_layer = sciv.pp.get_difference_genes(trs, "anno_layer")
trs_diff_layer.var.index.name = 'index'
sciv.fl.save_h5ad(trs_diff_layer, f"{file_output}/trs_diff_trait_by_anno_layer.h5ad")
# trs_diff_layer = sciv.fl.read_h5ad(f"{file_output}/trs_diff_trait_by_anno_layer.h5ad")

"""
>>> trs_diff_layer
AnnData object with n_obs × n_vars = 15805 × 6
    obs: 'id', 'pp_sum', 'pp_mean', 'count', 'filename', 'labels', 'seed_cell_count', 'seed_cell_threshold'
    var: 'anno_layer', 'size'
    uns: 'diff_genes'
    layers: 'p_value', 'adjusted_p_value', 'log2_fold_change', 'rank_index'
"""

mask_layer = (
    (trs_diff_layer.layers['log2_fold_change'] >= 1.5) &
    (trs_diff_layer.layers['p_value'] <= 0.01)
)

trait_indices, layer_indices = np.where(mask_layer)
log2_fc_vals = trs_diff_layer.layers['log2_fold_change'][trait_indices, layer_indices]
rank_vals = trs_diff_layer.layers['rank_index'][trait_indices, layer_indices]

# DataFrame
result_df = pd.DataFrame({
    'trait_index': trait_indices,
    'rank_index': rank_vals,
    'log2_fc_vals': log2_fc_vals,
    'anno_layer': trs_diff_layer.var['anno_layer'].values[layer_indices]
})

result_df = result_df.sort_values('log2_fc_vals', ascending=False)
result_df = result_df.drop_duplicates(subset=['trait_index'], keep='first')
result_df = result_df.sort_values(['anno_layer', 'rank_index'], ascending=True)

# 从 trait_info 中按 result_unique 的性状顺序提取信息
trait_codes_layer = trs_diff_layer.obs.index[result_df['trait_index'].values]
trait_info_filtered_layer: DataFrame = trait_info.loc[trait_codes_layer].copy()

trait_info_filtered_layer['anno_layer'] = result_df['anno_layer'].values
trait_info_filtered_layer['rank_index'] = result_df['rank_index'].values
trait_info_filtered_layer.to_excel(f"{file_output}/trait_info_filtered_layer.xlsx", index=False)

trs_diff_layer_adata = sciv.pp.adata_group(trs[:, trait_codes_layer], "anno_layer")
sciv.fl.save_h5ad(trs_diff_layer_adata, f"{file_output}/trs_diff_filter_trait_by_anno_layer.h5ad")
# trs_diff_layer_adata = sciv.fl.read_h5ad(f"{file_output}/trs_diff_filter_trait_by_anno_layer.h5ad")

"""
>>> trs_diff_layer_adata
AnnData object with n_obs × n_vars = 6 × 5178
    obs: 'anno_layer'
    var: 'id', 'pp_sum', 'pp_mean', 'count', 'filename', 'labels', 'seed_cell_count', 'seed_cell_threshold'
    layers: 'sum', 'median'
"""

diff_output: str = f"{plot_output}/difference"
file.makedirs(diff_output)

sciv.ul.fig, sciv.ul.ax = plt.subplots(figsize=(3, 7))
sciv.pl.heatmap_annotation(
    adata=trs_diff_layer_adata.T,
    title="TRS",
    label="Mean TRS",
    is_sort=False,
    row_legend=True,
    col_legend=True,
    row_anno_label=False,
    col_anno_label=True,
    x_name="Cell type",
    y_name="Trait",
    col_name="anno_layer",
    x_label_rotation=65,
    label_size=9,
    fontsize=9,
    cmap="Oranges",
    row_show_names=True,
    col_show_names=False,
    output=f"{diff_output}/heatmap_trs_diff_layer_mean.pdf"
)

# trait_info_filtered_layer = pd.read_excel(f"{file_output}/trait_info_filtered_layer.xlsx")
# trait_info_filtered_layer.index = trait_info_filtered_layer["f_trait_code"].astype(str)
trait_info_filtered_layer_L23456 = trait_info_filtered_layer[~(trait_info_filtered_layer["anno_layer"] == "-")]
trait_code_layer_list = []

for _trait_code_ in trait_info_filtered_layer_L23456["f_trait_code"]:
    for _name_ in trait_label.columns:
        _trait_label_ = trait_label.loc[_trait_code_, _name_]
        if _trait_label_ == 1 and _trait_code_ not in trait_code_layer_list:
            trait_code_layer_list.append(_trait_code_)

# 254
print("Trait count:", len(trait_code_layer_list))

cell_layer_anno = cell_anno[~cell_anno.index.isin(cell_anno[cell_anno["anno_layer"] == "-"].index)].sort_values("anno_layer")
trs_cell_layer_trait = trs[cell_layer_anno.sort_values("anno_layer").index, trait_code_layer_list].copy().T
sciv.fl.save_h5ad(trs_cell_layer_trait, f"{file_output}/trs_diff_filter_layer_trait.h5ad")
# trs_cell_layer_trait = sciv.fl.read_h5ad(f"{file_output}/trs_diff_filter_layer_trait.h5ad")

"""
>>> trs_cell_layer_trait
AnnData object with n_obs × n_vars = 254 × 16600
    obs: 'id', 'pp_sum', 'pp_mean', 'count', 'filename', 'labels', 'seed_cell_count', 'seed_cell_threshold'
    var: 'sample', 'barcodes', 'barcode', 'n_genes', 'n_counts', '_scvi_batch', '_scvi_labels', 'clusters', 'latent_umap1', 'latent_umap2', 'latent_tsne1', 'latent_tsne2', 'umap3d_1', 'umap3d_2', 'umap3d_3', 'predictedCell', 'predictedGroup', 'time', 'anno_cell_type', 'anno_subtype', 'anno_state', 'anno_layer', 'anno_origin'
    uns: 'log1p', 'rank_genes_groups'
"""

trait_info_layer_calibration = trait_info_filtered_layer.loc[trait_code_layer_list]
trait_info_layer_calibration.to_excel(f"{file_output}/trait_info_layer_calibration.xlsx", index=False)
# trait_info_layer_calibration = pd.read_excel(f"{file_output}/trait_info_layer_calibration.xlsx")
# trait_info_layer_calibration.index = trait_info_layer_calibration["f_trait_code"]

"""
>>> trait_info_layer_calibration
                                         f_trait_id  f_trait_index                         f_trait_code          f_trait_abbr  ... f_index                                              f_url anno_layer rank_index
id                                                                                                                             ...                                                                               
CAUSALdb_intelligence_GD00117_10360  trait_id_14398          14398  CAUSALdb_intelligence_GD00117_10360  intelligence_GD00117  ...   10360  https://1drv.ms/f/s!Aurnn0fjCLv3gksJIwUBp7CquQ...         L2          3
CAUSALdb_tramadol_PE07205_2041       trait_id_14488          14488       CAUSALdb_tramadol_PE07205_2041      tramadol_PE07205  ...    2041  https://1drv.ms/f/s!Aurnn0fjCLv3gksJIwUBp7CquQ...         L2         14
CAUSALdb_OASSRUINRUI_PE07113_6681     trait_id_8503           8503    CAUSALdb_OASSRUINRUI_PE07113_6681   OASSRUINRUI_PE07113  ...    6681  https://1drv.ms/f/s!Aurnn0fjCLv3gksJIwUBp7CquQ...         L2         15
CAUSALdb_TOCIPR_FG03964_2188         trait_id_12588          12588         CAUSALdb_TOCIPR_FG03964_2188        TOCIPR_FG03964  ...    2188  https://1drv.ms/f/s!Aurnn0fjCLv3gksJIwUBp7CquQ...         L2         22
CAUSALdb_PIAOC_PE03414_3998           trait_id_9865           9865          CAUSALdb_PIAOC_PE03414_3998         PIAOC_PE03414  ...    3998  https://1drv.ms/f/s!Aurnn0fjCLv3gksJIwUBp7CquQ...         L2         29
...                                             ...            ...                                  ...                   ...  ...     ...                                                ...        ...        ...
CAUSALdb_MOICHOFSR_FG01297_9812       trait_id_7386           7386      CAUSALdb_MOICHOFSR_FG01297_9812     MOICHOFSR_FG01297  ...    9812  https://1drv.ms/f/s!Aurnn0fjCLv3gksJIwUBp7CquQ...         L4        143
CAUSALdb_PMAPP_PE04202_1828           trait_id_9997           9997          CAUSALdb_PMAPP_PE04202_1828         PMAPP_PE04202  ...    1828  https://1drv.ms/f/s!Aurnn0fjCLv3gksJIwUBp7CquQ...         L4        347
CAUSALdb_TNN_FG01934_5180            trait_id_12550          12550            CAUSALdb_TNN_FG01934_5180           TNN_FG01934  ...    5180  https://1drv.ms/f/s!Aurnn0fjCLv3gksJIwUBp7CquQ...         L4        493
CAUSALdb_GFND_AT022_9153              trait_id_4261           4261             CAUSALdb_GFND_AT022_9153            GFND_AT022  ...    9153  https://1drv.ms/f/s!Aurnn0fjCLv3gksJIwUBp7CquQ...         L4        735
CAUSALdb_TMCP_PE00586_3227           trait_id_12375          12375           CAUSALdb_TMCP_PE00586_3227          TMCP_PE00586  ...    3227  https://1drv.ms/f/s!Aurnn0fjCLv3gksJIwUBp7CquQ...       L5/6          0

[254 rows x 34 columns]
"""

trait_info_layer_calibration.loc[trait_info_layer_calibration["f_type"].index.str.contains('TOCIPR'), "f_type"] = "other"

trait_top_layer = (
    trait_info_layer_calibration[trait_info_layer_calibration['f_type'] == 'disease']
    .sort_values('rank_index')
    .groupby('anno_layer', group_keys=False)
    .head(5)
)[["f_trait", "anno_layer"]]

trait_names: list = trait_top.index.values.tolist()

trait_examples = trait_top.index.tolist()

trait_names.extend(trait_examples)
trait_names = list(set(trait_names))
trait_names.sort()
trait_info_calibration[trait_info_calibration["f_trait_code"].isin(trait_names)].to_excel(f"{file_output}/trait_info_layer_label.xlsx", index=False)

sciv.ul.fig, sciv.ul.ax = plt.subplots(figsize=(5, 10))
sciv.pl.heatmap_annotation(
    adata=trs_cell_layer_trait,
    title="TRS",
    label="TRS",
    is_sort=False,
    row_legend=True,
    col_legend=True,
    row_anno_label=False,
    col_anno_label=True,
    x_name="Layer",
    y_name="Trait",
    x_label_rotation=65,
    col_name="anno_layer",
    anno_specific_labels=trait_examples,
    label_size=9,
    fontsize=9,
    cmap="Oranges",
    row_show_names=True,
    col_show_names=True,
    output=f"{diff_output}/heatmap_trs_diff_anno_layer_cell.pdf"
)

"""
Time
"""

trs_diff_time = sciv.pp.get_difference_genes(trs, "time")
trs_diff_time.var.index.name = 'index'
sciv.fl.save_h5ad(trs_diff_time, f"{file_output}/trs_diff_trait_by_time.h5ad")
# trs_diff_time = sciv.fl.read_h5ad(f"{file_output}/trs_diff_trait_by_time.h5ad")

"""
>>> trs_diff_time
AnnData object with n_obs × n_vars = 15805 × 24
    obs: 'id', 'pp_sum', 'pp_mean', 'count', 'filename', 'labels', 'seed_cell_count', 'seed_cell_threshold'
    var: 'time', 'size'
    uns: 'diff_genes'
    layers: 'p_value', 'adjusted_p_value', 'log2_fold_change', 'rank_index'
"""

mask_time = (
    (trs_diff_time.layers['log2_fold_change'] >= 1.25) &
    (trs_diff_time.layers['p_value'] <= 0.01)
)

trait_indices, layer_indices = np.where(mask_layer)
log2_fc_vals = trs_diff_time.layers['log2_fold_change'][trait_indices, layer_indices]
rank_vals = trs_diff_time.layers['rank_index'][trait_indices, layer_indices]

# DataFrame
result_df = pd.DataFrame({
    'trait_index': trait_indices,
    'rank_index': rank_vals,
    'log2_fc_vals': log2_fc_vals,
    'time': trs_diff_time.var['time'].values[layer_indices]
})

result_df = result_df.sort_values('log2_fc_vals', ascending=False)
result_df = result_df.drop_duplicates(subset=['trait_index'], keep='last')
result_df = result_df.sort_values(['time', 'rank_index'], ascending=True)

# 从 trait_info 中按 result_unique 的性状顺序提取信息
trait_codes_time = trs_diff_time.obs.index[result_df['trait_index'].values]
trait_info_filtered_time: DataFrame = trait_info.loc[trait_codes_time].copy()

trait_info_filtered_time['time'] = result_df['time'].values
trait_info_filtered_time['rank_index'] = result_df['rank_index'].values
trait_info_filtered_time.to_excel(f"{file_output}/trait_info_filtered_time.xlsx", index=False)

development_time = ["ga22", "ga24", "ga34",
                    "2d", "34d", "86d", "118d", "179d", "301d", "422d", "627d",
                    "2yr", "3yr", "4yr", "6yr", "8yr", "10yr", "12yr", "14yr", "16yr", "17yr", "20yr", "25yr", "40yr"]

print(trait_info_filtered_time["time"].unique())
trait_info_filtered_time["time"] = pd.Categorical(trait_info_filtered_time["time"], categories=development_time, ordered=True)
trait_info_filtered_time = trait_info_filtered_time.sort_values(by="time", kind="stable", ascending=True)

trs_diff_time_adata = sciv.pp.adata_group(trs[:, trait_codes_time], "time")
trs_diff_time_adata = trs_diff_time_adata[development_time, trait_info_filtered_time.index].copy()
sciv.fl.save_h5ad(trs_diff_time_adata, f"{file_output}/trs_diff_filter_trait_by_time.h5ad")
# trs_diff_time_adata = sciv.fl.read_h5ad(f"{file_output}/trs_diff_filter_trait_by_time.h5ad")

"""
>>> trs_diff_time_adata
AnnData object with n_obs × n_vars = 24 × 5178
    obs: 'time'
    var: 'id', 'pp_sum', 'pp_mean', 'count', 'filename', 'labels', 'seed_cell_count', 'seed_cell_threshold'
    layers: 'sum', 'median'
"""

diff_output: str = f"{plot_output}/difference"
file.makedirs(diff_output)

sciv.ul.fig, sciv.ul.ax = plt.subplots(figsize=(3, 7))
sciv.pl.heatmap_annotation(
    adata=trs_diff_time_adata.T,
    title="TRS",
    label="Mean TRS",
    is_sort=False,
    row_legend=True,
    col_legend=True,
    row_anno_label=False,
    col_anno_label=True,
    x_name="Development time",
    y_name="Trait",
    col_name="time",
    x_label_rotation=65,
    label_size=9,
    fontsize=9,
    cmap="Oranges",
    row_show_names=True,
    col_show_names=False,
    output=f"{diff_output}/heatmap_trs_diff_time_mean.pdf"
)

# trait_info_filtered_time = pd.read_excel(f"{file_output}/trait_info_filtered_time.xlsx")
# trait_info_filtered_time.index = trait_info_filtered_time["f_trait_code"].astype(str)
trait_info_filtered_time_L23456 = trait_info_filtered_time[~(trait_info_filtered_time["time"] == "-")]
trait_code_time_list = []

for _trait_code_ in trait_info_filtered_time_L23456["f_trait_code"]:
    for _name_ in trait_label.columns:
        _trait_label_ = trait_label.loc[_trait_code_, _name_]
        if _trait_label_ == 1 and _trait_code_ not in trait_code_time_list:
            trait_code_time_list.append(_trait_code_)

# 993
print("Trait count:", len(trait_code_time_list))

cell_anno["time"] = pd.Categorical(cell_anno["time"], categories=development_time, ordered=True)
cell_anno = cell_anno.sort_values(by="time", kind="stable", ascending=True)

trs_cell_time_trait = trs[cell_anno.index, trait_code_time_list].copy().T
sciv.fl.save_h5ad(trs_cell_time_trait, f"{file_output}/trs_diff_filter_time_trait.h5ad")
# trs_cell_time_trait = sciv.fl.read_h5ad(f"{file_output}/trs_diff_filter_time_trait.h5ad")

"""
>>> trs_cell_time_trait
AnnData object with n_obs × n_vars = 993 × 58040
    obs: 'id', 'pp_sum', 'pp_mean', 'count', 'filename', 'labels', 'seed_cell_count', 'seed_cell_threshold'
    var: 'sample', 'barcodes', 'barcode', 'n_genes', 'n_counts', '_scvi_batch', '_scvi_labels', 'clusters', 'latent_umap1', 'latent_umap2', 'latent_tsne1', 'latent_tsne2', 'umap3d_1', 'umap3d_2', 'umap3d_3', 'predictedCell', 'predictedGroup', 'time', 'anno_cell_type', 'anno_subtype', 'anno_state', 'anno_layer', 'anno_origin'
    uns: 'log1p', 'rank_genes_groups'
"""

trait_info_time_calibration = trait_info_filtered_time.loc[trait_code_time_list]
trait_info_time_calibration.to_excel(f"{file_output}/trait_info_time_calibration.xlsx", index=False)
# trait_info_time_calibration = pd.read_excel(f"{file_output}/trait_info_time_calibration.xlsx")
# trait_info_time_calibration.index = trait_info_time_calibration["f_trait_code"]

"""
>>> trait_info_time_calibration
                                           f_trait_id  f_trait_index                           f_trait_code  ...                                              f_url time rank_index
id                                                                                                           ...
CAUSALdb_SCBPL_GCST90102615_3685       trait_id_11172          11172       CAUSALdb_SCBPL_GCST90102615_3685  ...  https://1drv.ms/f/s!Aurnn0fjCLv3gksJIwUBp7CquQ...   2d         29
CAUSALdb_DA_MR00847_13362               trait_id_2718           2718              CAUSALdb_DA_MR00847_13362  ...  https://1drv.ms/f/s!Aurnn0fjCLv3gksJIwUBp7CquQ...   2d         35
FinnGen_G6_STATUSEPI_441               trait_id_14929          14929               FinnGen_G6_STATUSEPI_441  ...  https://storage.googleapis.com/finngen-public-...   2d         42
CAUSALdb_XISHBHSAS_PE05364_7862        trait_id_14191          14191        CAUSALdb_XISHBHSAS_PE05364_7862  ...  https://1drv.ms/f/s!Aurnn0fjCLv3gksJIwUBp7CquQ...   2d         43
CAUSALdb_OPMOAOSOOOSN_PE01911_781       trait_id_8989           8989      CAUSALdb_OPMOAOSOOOSN_PE01911_781  ...  https://1drv.ms/f/s!Aurnn0fjCLv3gksJIwUBp7CquQ...   2d         50
...                                               ...            ...                                    ...  ...                                                ...  ...        ...
FinnGen_H7_OPTNERVNAS_514              trait_id_15000          15000              FinnGen_H7_OPTNERVNAS_514  ...  https://storage.googleapis.com/finngen-public-...  8yr      13372
CAUSALdb_GFND_AT022_9153                trait_id_4261           4261               CAUSALdb_GFND_AT022_9153  ...  https://1drv.ms/f/s!Aurnn0fjCLv3gksJIwUBp7CquQ...  8yr      13459
CAUSALdb_TMCP_PE00586_3227             trait_id_12375          12375             CAUSALdb_TMCP_PE00586_3227  ...  https://1drv.ms/f/s!Aurnn0fjCLv3gksJIwUBp7CquQ...  8yr      14817
CAUSALdb_BDVOCDOLSO_GCST90016608_5769    trait_id_962            962  CAUSALdb_BDVOCDOLSO_GCST90016608_5769  ...  https://1drv.ms/f/s!Aurnn0fjCLv3gksJIwUBp7CquQ...  8yr      15049
CAUSALdb_TMCS_PE00581_4795             trait_id_12460          12460             CAUSALdb_TMCS_PE00581_4795  ...  https://1drv.ms/f/s!Aurnn0fjCLv3gksJIwUBp7CquQ...  8yr      15096

[993 rows x 34 columns]
"""

trait_info_time_calibration.loc[trait_info_time_calibration["f_type"].index.str.contains('TOCIPR'), "f_type"] = "other"

trait_top_time = (
    trait_info_time_calibration[trait_info_time_calibration['f_type'] == 'disease']
    .sort_values('rank_index')
    .groupby('time', group_keys=False)
    .head(5)
)[["f_trait", "time"]]

trait_names: list = trait_top_time.index.values.tolist()

trait_examples = trait_top_time.index.tolist()

trait_names.extend(trait_examples)
trait_names = list(set(trait_names))
trait_names.sort()
trait_info_calibration[trait_info_calibration["f_trait_code"].isin(trait_names)].to_excel(f"{file_output}/trait_info_time_label.xlsx", index=False)

sciv.ul.fig, sciv.ul.ax = plt.subplots(figsize=(5, 10))
sciv.pl.heatmap_annotation(
    adata=trs_cell_time_trait,
    title="TRS",
    label="TRS",
    is_sort=False,
    row_legend=True,
    col_legend=True,
    row_anno_label=False,
    col_anno_label=True,
    x_name="Development time",
    y_name="Trait",
    x_label_rotation=65,
    col_name="time",
    anno_specific_labels=trait_examples,
    label_size=9,
    fontsize=9,
    cmap="Oranges",
    row_show_names=True,
    col_show_names=False,
    output=f"{diff_output}/heatmap_trs_diff_time_cell.pdf"
)
