# -*- coding: UTF-8 -*-

import numpy as np
import pandas as pd
import sciv
from matplotlib import pyplot as plt
from tqdm import tqdm

file = sciv.ul.file_method("TCGA_difference")

base_path: str = "/public/home/lcq/yuzhengmin/data/keti"
# base_path: str = "/work/home/ac1dyrvmyl/keti"

data_path: str = f"{base_path}/topic/result/TCGA/data"
file_output: str = f"{base_path}/topic/result/TCGA/data/difference"
plot_output: str = f"{base_path}/topic/plot/TCGA/feat"

trait_info = pd.read_excel(f"{base_path}/project_code/sciv_reproducibility/TCGA/data/traits.xlsx", sheet_name="All")
trait_info.index = trait_info["f_trait_code"].astype(str)

trs_cell_trait = sciv.fl.read_h5ad(f"{file_output}/trs_diff_filter_trait.h5ad")

trait_info_calibration = pd.read_excel(f"{file_output}/trait_info_filtered_calibration.xlsx")
trait_info_calibration.index = trait_info_calibration["f_trait_code"]

archr_path = f"{base_path}/topic/comparison_result/scATAC/TCGA/ArchR"

gene_scores = sciv.fl.read_h5ad(f"{archr_path}/TCGA_anno_gene_activity_matrix_archr.h5ad")
tf_scores = sciv.fl.read_h5ad(f"{archr_path}/TCGA_anno_tf_activity_matrix_archr.h5ad")

trs_archr = trs_cell_trait.T.copy()
trs_archr.obs.index = trs_archr.obs.index.str.replace("#", "_")
trs_archr = trs_archr[trs_archr.obs.index.isin(gene_scores.obs.index)].copy()

# CAUSALdb_MISCEAC_F900364_1489
skcm_gene_list = ["SLC45A2", "BRAF", "PRAME", "NRAS", "NF1", "KIT", "CDKN2A", "MITF", "BAP1", "TERT", "PTPN1", "CTNNB1",
                  "DROSHA", "MLLT10", "RAC1", "TP53", "HERC2", "OCA2", "AXL", "ST3GAL1"]

trait_element = sciv.fl.read_pkl(f"{file_output}/trait_element.pkl")
trait_gene_dict = trait_element["gene"]
trait_tf_dict = trait_element["tf"]

_trait_code_ = "CAUSALdb_MISCEAC_F900364_1489"
_trait_cancer_type_ = "SKCM"

trs_archr_cancer_type = trs_archr[trs_archr.obs["cell_type"] == "SKCM cells"]
trs_archr_cancer_type.obs.to_csv(f"{archr_path}/cell_latent_leiden_{_trait_cancer_type_}.txt", sep="\t",
                                 index=False, encoding="utf-8", lineterminator="\n")

along_output: str = f"{plot_output}/along_{_trait_cancer_type_}"

sciv.ul.log().info(f"Gene: generating {_trait_code_}...")
gene_info = trait_gene_dict[_trait_code_]
_output_ = f"{along_output}/correlation/gene"
file.makedirs(_output_)
sciv.pl.bar_correlation(
    gene_info,
    "name",
    "trs_spearmanr",
    width=4,
    height=3,
    text_labels=skcm_gene_list,
    label="Spearman correlation",
    rasterized=True,
    antialiased=False,
    close=False
)
sciv.ul.plot_end(
    title=f"Gene {_trait_code_}",
    x_name="Gene",
    y_name="Spearman correlation",
    dpi=8000,
    output=f"{_output_}/{_trait_cancer_type_}_{_trait_code_}_gene_trs_spearman_correlation.pdf"
)

sciv.ul.log().info(f"TF: generating {_trait_code_}...")
tf_info = trait_tf_dict[_trait_code_]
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
    rasterized=True,
    antialiased=False,
    output=f"{_output_}/{_trait_cancer_type_}_{_trait_code_}_tf_trs_spearman_correlation.pdf"
)

# _trait_cancer_type_ = trait_info_calibration[trait_info_calibration["f_trait_code"] == _trait_code_]["cancer_type"].values[0]

cell_leiden_cancer_cell_anno = trs_archr_cancer_type.obs.copy()

_output_ = f"{along_output}/scatter_cell_gene"
file.makedirs(_output_)
sciv.ul.fig, sciv.ul.ax = plt.subplots(figsize=(2, 2))
sciv.pl.scatter(
    cell_leiden_cancer_cell_anno,
    x="sub_latent_umap1",
    y="sub_latent_umap2",
    hue="sub_cluster_label",
    text_fontsize=3,
    text_lw=0.4,
    is_text=True,
    size=0.1,
    rasterized=True,
    antialiased=False,
    close=False
)
plt.legend(fontsize=4, title_fontsize=5, bbox_to_anchor=(1.05, 1), markerscale=10)
sciv.ul.plot_end(x_name="UMAP1", y_name="UMAP2", output=f"{_output_}/cluster_scatter_{_trait_cancer_type_}_leiden.pdf")

_cell_idx_ = cell_leiden_cancer_cell_anno.index
_archr_cancer_gene_scores_ = gene_scores[_cell_idx_]

_archr_cancer_cluster_difference_gene_ = sciv.pp.get_difference_genes(_archr_cancer_gene_scores_, "sub_cluster_label", cell_anno=cell_leiden_cancer_cell_anno[["sub_cluster_label", 'sub_latent_umap1', 'sub_latent_umap2']])
sciv.fl.save_h5ad(_archr_cancer_cluster_difference_gene_, f"{file_output}/{_trait_cancer_type_}_leiden_cluster_difference_gene.h5ad")
# _archr_cancer_cluster_difference_gene_ = sciv.fl.read_h5ad(f"{file_output}/{_trait_cancer_type_}_leiden_cluster_difference_gene.h5ad")

_adata_tmp_ = _archr_cancer_cluster_difference_gene_
densify = lambda x: np.asarray(x.toarray()) if hasattr(x, 'toarray') else np.asarray(x)
mask = (densify(_adata_tmp_.layers['log2_fold_change']) >= 1.25) & \
       (densify(_adata_tmp_.layers['p_value']) <= 1e-5) & \
       (densify(_adata_tmp_.layers['rank_index']) <= 100)
gi, ci = np.where(mask)
_archr_cancer_cluster_difference_gene_df_ = pd.DataFrame({
    'gene':        _adata_tmp_.obs_names[gi],
    'log2_fc':     densify(_adata_tmp_.layers['log2_fold_change'])[gi, ci],
    'rank_index':  densify(_adata_tmp_.layers['rank_index'])[gi, ci],
    'p_value':     densify(_adata_tmp_.layers['p_value'])[gi, ci],
    'adj_p_value': densify(_adata_tmp_.layers['adjusted_p_value'])[gi, ci],
    'sub_cluster_label': _adata_tmp_.var['sub_cluster_label'].values[ci],
}).sort_values(['sub_cluster_label', 'log2_fc'], ascending=[True, False])
del _adata_tmp_

# https://www.thelancet.com/journals/ebiom/article/PIIS2352-3964(24)00344-X/fulltext

gene_marker_list = [
    "OCA2", "MITF", "MLANA", "PMEL", "TYRP1", "DCT", "SLC45A2", "RAB38",
    "NGFR", "SOX10", "ERBB3", "EDNRB", "MET",
    "AXL", "FN1", "VIM", "TGFBI", "SMAD3"
]

_gene_score_output_ = f"{along_output}/gene_marker"
file.makedirs(_gene_score_output_)

for _elem_ in gene_marker_list:
    _gene_score_ = _archr_cancer_gene_scores_[cell_leiden_cancer_cell_anno.index, _elem_]
    _gene_score_.obs = cell_leiden_cancer_cell_anno
    df = sciv.pp.adata_map_df(_gene_score_, "value", layer="impute")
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
        output=f"{_gene_score_output_}/gene_activity_score_scatter_{_trait_cancer_type_}_{_elem_}.pdf",
    )
    cluster_order = sorted(
        df["sub_cluster_label"].unique(),
        key=lambda x: int(x.replace("C", ""))
    )
    df["sub_cluster_label"] = pd.Categorical(
        df["sub_cluster_label"],
        categories=cluster_order,
        ordered=True,
    )
    df = df.sort_values("sub_cluster_label").reset_index(drop=True)
    sciv.ul.fig, sciv.ul.ax = plt.subplots(figsize=(2, 4))
    ax = sciv.pl.box(
        df,
        x="sub_cluster_label",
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
        x_name="Gene activity score", y_name="Cluster type", title=f"{_trait_cancer_type_}_{_elem_}",
        output=f"{_gene_score_output_}/gene_activity_score_bar_{_trait_cancer_type_}_{_elem_}.pdf"
    )

_gene_score_ = _archr_cancer_gene_scores_[cell_leiden_cancer_cell_anno.index, gene_marker_list]
_gene_score_.obs = cell_leiden_cancer_cell_anno
_gene_score_group_ = sciv.pp.adata_group(_gene_score_, groupby="sub_cluster_label", layer="impute")

cluster_order = [1, 4, 0, 6, 5, 9, 3, 2, 8, 7]
gene_order = [
    "OCA2", "MITF", "MLANA", "PMEL", "TYRP1", "DCT", "SLC45A2", "RAB38",
    "NGFR", "SOX10", "ERBB3", "EDNRB", "MET",
    "AXL", "FN1", "VIM", "TGFBI", "SMAD3"
]


sciv.ul.fig, sciv.ul.ax = plt.subplots(figsize=(3.5, 2.4))
sciv.pl.heatmap_annotation(
    adata=_gene_score_group_[cluster_order, gene_order],
    label="Mean (gene activity score (column Z-score))",
    is_sort=False,
    x_name="Marker gene",
    y_name="cluster type",
    x_label_rotation=90,
    label_size=9,
    fontsize=9,
    cmap="Oranges",
    row_show_names=True,
    col_show_names=True,
    output=f"{_gene_score_output_}/heatmap_marker_gene_cluster_mean.pdf"
)


cell_type_map = {
    1: 'Melanocytic',
    4: 'Melanocytic',
    0: 'Melanocytic',
    6: 'Melanocytic',
    5: 'Melanocytic/Transitory',
    9: 'Melanocytic/Transitory',
    3: 'Neural crest-like/Transitory',
    2: 'Undifferentiated',
    8: 'Undifferentiated',
    7: 'Poor quality',
}

_gene_score_group_.obs['cell_type'] = (
    _gene_score_group_.obs['sub_cluster_label'].astype(int).map(cell_type_map)
)

_gene_score_group_.obs['cell_type_cluster'] = _gene_score_group_.obs['cell_type'].astype(str) + " (" + _gene_score_group_.obs['sub_cluster_label'].astype(str) + ")"
_gene_score_group_.obs.index = _gene_score_group_.obs['cell_type_cluster']

sciv.ul.fig, sciv.ul.ax = plt.subplots(figsize=(2.4, 2.4))
sciv.pl.heatmap_annotation(
    adata=_gene_score_group_[cluster_order, gene_order],
    label="Mean (gene activity score (column Z-score))",
    is_sort=False,
    x_name="Marker gene",
    y_name="Annotated cell type (cluster type)",
    x_label_rotation=90,
    label_size=9,
    fontsize=9,
    cmap="Oranges",
    row_show_names=True,
    col_show_names=True,
    output=f"{_gene_score_output_}/heatmap_marker_gene_cell_type_cluster_mean.pdf"
)


marker_gene_cluster_dict: dict = {
    "MITF": ["", ""],
    "PMEL": ["", ""],
    "MLANA": ["", ""],
    "TYR": ["", ""],
    "DCT": ["C9", "C10"], # >~1.9
    "SLC45A2": ["", ""],
    "OCA2": ["", ""],
    "RAB38": ["", ""],
    "SOX10": ["", ""],
    "NGFR": ["", ""],
    "ZIC5": ["", ""],
    "HMGA1": ["C1", "C3"], # >~1.0
    "HOXD8": ["", ""],
    "EDNRB": ["C3", "C9", "C10"], # >~1.0
    "GATA1": ["C1", "C2", "C4", "C9", "C10", "C12"], # >~0.025
    "ETV5": ["C9", "C10"], # >~1.4
    "PRAME": ["", ""],
    "JUN": ["", ""],
    "FOS": ["C1", "C2", "C3", "C4", "C5", "C6", "C7", "C8", "C11", "C12"], # >~1.5
    "AXL": ["C5", "C9", "C10", "C12"], # >~0.225
}

cluster_marker_gene_dict: dict = {
    "": ["", ""],
    "": ["", ""],
    "": ["", ""],
    "": ["", ""],
    "": ["", ""],
    "": ["", ""],
    "": ["", ""],
    "": ["", ""],
    "": ["", ""],
    "": ["", ""],
    "": ["", ""],
    "": ["", ""],
    "": ["", ""],
    "": ["", ""],
    "": ["", ""],
    "": ["", ""],
}






trait_key_info = {
    "cancer": "SKCM",
    "top": "OCA2",
    "tail": "ST3GAL1"
}

for _elem_ in ["top", "tail"]:
    _gene_score_ = _archr_cancer_gene_scores_[_archr_cancer_cell_anno_.index, trait_key_info[_elem_]]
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
        cmap='viridis',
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

trs_all_archr_skcm = trs_all_archr[_cell_idx_].copy()
trs_all_archr_skcm.obs["archr_key"] = _trait_cancer_type_ + "#" + trs_all_archr_skcm.obs["sample"].astype(str) + "_" + trs_all_archr_skcm.obs["barcode"].astype(str)
trs_all_archr_skcm.obs["SeuratCancerClusters"] = trs_all_archr_skcm.obs["archr_key"].map(_archr_cancer_cell_anno_["SeuratCancerClusters"].to_dict())
trs_all_archr_skcm.obs["UMAP_Dimension_1"] = trs_all_archr_skcm.obs["archr_key"].map(_archr_cancer_cell_anno_["UMAP_Dimension_1"].to_dict())
trs_all_archr_skcm.obs["UMAP_Dimension_2"] = trs_all_archr_skcm.obs["archr_key"].map(_archr_cancer_cell_anno_["UMAP_Dimension_2"].to_dict())

_adata_df_ = sciv.pp.adata_map_df(trs_all[:, _trait_code_], column="value", layer="tre")
_adata_df_complete_ = sciv.ul.complete_ratio(df=_adata_df_, value="value", groupby="cancer_type")
_output_ = f"{along_output}/class_tre"
file.makedirs(_output_)
sciv.ul.fig, sciv.ul.ax = plt.subplots(figsize=(3, 1.2))
sciv.pl.bar_class(
    df=_adata_df_complete_,
    title=f"{_trait_code_}-{_trait_cancer_type_} Enrichment",
    color=(
        "#f36569",
        "#d7d7d7"
    ),
    groupby="cancer_type",
    text_left_move=0.15,
    output=f"{_output_}/trs_bar_{_trait_cancer_type_}_{_trait_code_}_tre.pdf",
    **{"edgecolor": 'none', "linewidth": 0}
)

# get odd
is_target = (_adata_df_["cancer_type"] == _trait_cancer_type_)

a = ((is_target) & (_adata_df_["value"] == 1)).sum()
b = ((is_target) & (_adata_df_["value"] == 0)).sum()
c = ((~is_target) & (_adata_df_["value"] == 1)).sum()
d = ((~is_target) & (_adata_df_["value"] == 0)).sum()
print(a, b, c, d)

"""
>>> print(a, b, c, d)
8325 5242 19057 144547
"""

sciv.ul.fig, sciv.ul.ax = plt.subplots(figsize=(2, 2))
sciv.pl.odds_ratio(
    data=[[a, b], [c, d]],
    row_labels=['SKCM', 'Other cancer types'],
    col_labels=['Enriched', 'Depleted'],
    output=f"{_output_}/trs_cancer_type_odds_ratio_{_trait_cancer_type_}_{_trait_code_}.pdf"
)

_adata_df_archr_ = sciv.pp.adata_map_df(trs_all_archr[:, _trait_code_], column="value", layer="tre")
_adata_df_cell_type_ = _adata_df_archr_[_adata_df_archr_["cancer_type"] == _trait_cancer_type_]
_adata_df_complete_ = sciv.ul.complete_ratio(df=_adata_df_cell_type_, value="value", groupby="cancer_type__cell_type")
sciv.ul.fig, sciv.ul.ax = plt.subplots(figsize=(3, 1.2))
sciv.pl.bar_class(
    df=_adata_df_complete_,
    title=f"{_trait_code_}-{_trait_cancer_type_} Enrichment",
    color=(
        "#50aa4b",
        "#d7d7d7"
    ),
    groupby="cancer_type__cell_type",
    text_left_move=0.15,
    output=f"{_output_}/trs_bar_cell_type_{_trait_cancer_type_}_{_trait_code_}_tre.pdf",
    **{"edgecolor": 'none', "linewidth": 0}
)

# get odd
is_target = (_adata_df_cell_type_["cancer_type__cell_type"] == f"{_trait_cancer_type_}__{_trait_cancer_type_} cells")

a = ((is_target) & (_adata_df_cell_type_["value"] == 1)).sum()   # target 中命中数
b = ((is_target) & (_adata_df_cell_type_["value"] == 0)).sum()   # target 中未命中数
c = ((~is_target) & (_adata_df_cell_type_["value"] == 1)).sum()  # 其他类型命中数
d = ((~is_target) & (_adata_df_cell_type_["value"] == 0)).sum()  # 其他类型未命中数
print(a, b, c, d)

"""
>>> print(a, b, c, d)
6839 2402 52 1845
"""

sciv.ul.fig, sciv.ul.ax = plt.subplots(figsize=(2, 2))
sciv.pl.odds_ratio(
    data=[[a, b], [c, d]],
    row_labels=['SKCM cells', 'Other cells'],
    col_labels=['Enriched', 'Depleted'],
    output=f"{_output_}/trs_cell_type_odds_ratio_{_trait_cancer_type_}_{_trait_code_}.pdf"
)

_adata_df_cell_type_[is_target].to_csv(f"{archr_path}/cell_annotation_{_trait_cancer_type_}_{_trait_code_}.txt",
                                       sep="\t", index=False, encoding="utf-8", lineterminator="\n")

_adata_df_skcm_tre_ = sciv.pp.adata_map_df(trs_all_archr_skcm[:, _trait_code_], column="value", layer="tre")
sciv.ul.fig, sciv.ul.ax = plt.subplots(figsize=(2, 2))
sciv.pl.scatter(
    df=_adata_df_skcm_tre_,
    x="UMAP_Dimension_1",
    y="UMAP_Dimension_2",
    x_name="UMAP1",
    y_name="UMAP2",
    hue="value",
    number=False,
    type_colors=["#d7d7d7", "#f36569"],
    size=0.1,
    output=f"{_output_}/trs_scatter_{_trait_cancer_type_}_{_trait_code_}_tre.pdf",
)

skcm_cells_cluster_type_colors: list = ['#2685c9', '#50aa4b', '#ffc17f', '#cf9f88', '#6fb3a8', '#a2d2e7', '#aea53d',
                                        '#ff9d9f', '#f36569', '#b3e19b', '#704ba3', '#cdb6da', '#dddddd']
skcm_cells_cluster_types = ['C1', 'C2', 'C3', 'C4', 'C5', 'C6', 'C7', 'C8', 'C9', 'C10', 'C11', 'C12', 'Filtered']

_adata_df_skcm_ = sciv.pp.adata_map_df(trs_all_archr_skcm[:, _trait_code_], column="value")
_output_ = f"{along_output}/class_trs"
file.makedirs(_output_)
sciv.ul.fig, sciv.ul.ax = plt.subplots(figsize=(2, 2))
sciv.pl.scatter(
    df=_adata_df_skcm_,
    x="UMAP_Dimension_1",
    y="UMAP_Dimension_2",
    x_name="UMAP1",
    y_name="UMAP2",
    hue="value",
    number=True,
    size=0.1,
    output=f"{_output_}/trs_scatter_{_trait_cancer_type_}_{_trait_code_}_trs.pdf",
)

sciv.ul.fig, sciv.ul.ax = plt.subplots(figsize=(1.5, 4))
ax = sciv.pl.box(
    _adata_df_skcm_,
    x="SeuratCancerClusters",
    y="value",
    rotation=65,
    line_width=0.3,
    orient='h',
    order_names=skcm_cells_cluster_types[:-1],
    is_sort=False,
    close=False
)

for spine in ax.spines.values():
    spine.set_visible(True)
    spine.set_color('#333333')

ax.yaxis.grid(True, linestyle='--', alpha=0.9)
ax.set_axisbelow(True)
sciv.ul.plot_end(x_name="TRS", y_name="Seurat cluster type", output=f"{_output_}/trs_box_{_trait_cancer_type_}_{_trait_code_}_trs.pdf")

_adata_df_skcm_tre_ = sciv.pp.adata_map_df(trs_all_archr_skcm[:, _trait_code_], column="value", layer="tre")
_adata_df_complete_ = sciv.ul.complete_ratio(df=_adata_df_skcm_tre_, value="value", groupby="SeuratCancerClusters")
sciv.ul.fig, sciv.ul.ax = plt.subplots(figsize=(3, 1.2))
sciv.pl.bar_class(
    df=_adata_df_complete_,
    title=f"{_trait_code_}-{_trait_cancer_type_} Enrichment",
    color=(
        "#50aa4b",
        "#d7d7d7"
    ),
    groupby="SeuratCancerClusters",
    text_left_move=0.15,
    output=f"{_output_}/trs_bar_SeuratCancerClusters_{_trait_cancer_type_}_{_trait_code_}_tre.pdf",
    **{"edgecolor": 'none', "linewidth": 0}
)

# trs_all 中 layer=tre 的在指定癌症中的细胞富集和不富集的细胞在 TF 活性中 差异 pvalue

_trait_tre_ = trs_all_archr_skcm[:, _trait_code_].layers["tre"].todense().A.flatten()
gene_delete_index = gene_scores[trs_all_archr_skcm.obs.index].layers["impute"].sum(axis=0) == 0
gene_impute = gene_scores[trs_all_archr_skcm.obs.index, ~gene_delete_index]

sciv.ul.log().info(f"Gene: {_trait_code_} {_trait_cancer_type_} p-value")
p_value_list = []

for gene_name in tqdm(gene_impute.var_names):
    gene_value = gene_impute[:, gene_name].layers["impute"].flatten()
    _, p_value = sciv.tl.get_stat_result(gene_value[_trait_tre_ == 1], gene_value[_trait_tre_ == 0], test_method="Mann-Whitney")
    p_value_list.append(p_value)

from statsmodels.stats.multitest import multipletests

_, p_adj_list, _, _ = multipletests(p_value_list, method="fdr_bh")

p_adj_list[p_adj_list == 0] = np.min(p_adj_list[p_adj_list != 0]) / 2

gene_info = trait_gene_dict[_trait_code_].loc[gene_impute.var.index]
gene_info["p_value"] = p_value_list
gene_info["adj_p_value"] = p_adj_list
gene_info["log10_adj_p_value"] = -np.log10(np.array(p_adj_list))

gene_info.sort_values(by=["log10_adj_p_value", "trs_spearmanr"], ascending=False, inplace=True)
gene_info.to_csv(f"{file_output}/gene_info_{_trait_cancer_type_}_{_trait_code_}.txt",
                 sep="\t", index=False, encoding="utf-8", lineterminator="\n")

# gene_info = pd.read_table(f"{file_output}/gene_info_{_trait_cancer_type_}_{_trait_code_}.txt")

_output_ = f"{along_output}/class_tre_corr_sign"
file.makedirs(_output_)
sciv.ul.fig, sciv.ul.ax = plt.subplots(figsize=(3, 2))
sciv.pl.volcano(
    gene_info,
    "trs_spearmanr",
    "log10_adj_p_value",
    axh_value=-np.log10(1e-2),
    axv_value=0.5,
    size=1.5,
    edgecolors="none",
    palette=["#686d76", "#01c5c4", "#ff414d"],
    label_texts=["ST3GAL1", "PRAME", "TP53", "NRAS", "CDKN2A", "TERT", "NF1", "HERC2", "OCA2", "MLLT10", "CTNNB1",
                 "SLC45A2", "DROSHA",
                 "LINC01020", "CELF2-AS1", "FYB1", "CYSLTR2", "FRMD4A",
                 "SNTB1", "OXR1", "PDGFA", "MMP16", "DLC1"],
    label_text_col="name",
    # ceil_value=-np.log10(gene_info["adj_p_value"].min()),
    # ceil_text=f"Detection limit (adj. p < {gene_info['adj_p_value'].min()})",
    rasterized=True,
    # antialiased=False,
    x_name="TRS Spearman correlation",
    y_name=r"$-\log_{10}$(adjusted p-value)",
    title="Gene variable enrichment between MIS-relevant cell scores and states",
    output=f"{_output_}/gene_{_trait_cancer_type_}_{_trait_code_}_volcano.pdf"
)

"""
>>> gene_info[gene_info["p_value"] == 0]
          seqnames      start        end  strand       name  idx  trs_spearmanr  p_value    adj_p_value  log10_adj_p_value
LINC01020     chr5    5034359    5070004       1  LINC01020   47       0.907507      0.0  2.726133e-310         309.564453
CELF2-AS1    chr10   11319884   11316834       2  CELF2-AS1   75       0.901717      0.0  2.726133e-310         309.564453
FYB1          chr5   39274528   39105236       2       FYB1  178       0.900378      0.0  2.726133e-310         309.564453
CYSLTR2      chr13   48653711   48708176       1    CYSLTR2  237       0.897932      0.0  2.726133e-310         309.564453
FRMD4A       chr10   14462142   13643706       2     FRMD4A   97       0.897633      0.0  2.726133e-310         309.564453
...            ...        ...        ...     ...        ...  ...            ...      ...            ...                ...
SNTB1         chr8  120813273  120535745       2      SNTB1  676      -0.898783      0.0  2.726133e-310         309.564453
OXR1          chr8  106270144  106752694       1       OXR1  631      -0.906055      0.0  2.726133e-310         309.564453
PDGFA         chr7     520296     497258       2      PDGFA    6      -0.907530      0.0  2.726133e-310         309.564453
MMP16         chr8   88328025   88032009       2      MMP16  519      -0.910723      0.0  2.726133e-310         309.564453
DLC1          chr8   13604606   13083361       2       DLC1   99      -0.915963      0.0  2.726133e-310         309.564453

[5431 rows x 10 columns]
"""

# trs_all 中 layer=tre 的在指定癌症中的细胞富集和不富集的细胞在 TF 活性中 差异 pvalue

_trait_tre_ = trs_all_archr_skcm[:, _trait_code_].layers["tre"].todense().A.flatten()
tf_delete_index = tf_scores[trs_all_archr_skcm.obs.index].layers["impute"].sum(axis=0) == 0
tf_impute = tf_scores[trs_all_archr_skcm.obs.index, ~tf_delete_index]

sciv.ul.log().info(f"TF: {_trait_code_} {_trait_cancer_type_} p-value")
p_value_list = []

for tf_name in tqdm(tf_impute.var_names):
    tf_value = tf_impute[:, tf_name].layers["impute"].flatten()
    _, p_value = sciv.tl.get_stat_result(tf_value[_trait_tre_ == 1], tf_value[_trait_tre_ == 0], test_method="Mann-Whitney")
    p_value_list.append(p_value)

from statsmodels.stats.multitest import multipletests

_, p_adj_list, _, _ = multipletests(p_value_list, method="fdr_bh")

p_adj_list[p_adj_list == 0] = np.min(p_adj_list[p_adj_list != 0]) / 2

tf_info = trait_tf_dict[_trait_code_].loc[tf_impute.var.index]
tf_info["p_value"] = p_value_list
tf_info["adj_p_value"] = p_adj_list
tf_info["log10_adj_p_value"] = -np.log10(np.array(p_adj_list))

tf_info.sort_values(by=["log10_adj_p_value", "trs_spearmanr"], ascending=False, inplace=True)
tf_info.to_csv(f"{file_output}/tf_info_{_trait_cancer_type_}_{_trait_code_}.txt",
               sep="\t", index=False, encoding="utf-8", lineterminator="\n")

# tf_info = pd.read_table(f"{file_output}/tf_info_{_trait_cancer_type_}_{_trait_code_}.txt")
tf_info["tf_name"] = tf_info["name"].str.split("_", expand=True)[0]

_output_ = f"{along_output}/class_tre_corr_sign"
file.makedirs(_output_)
sciv.ul.fig, sciv.ul.ax = plt.subplots(figsize=(3, 4))
sciv.pl.volcano(
    tf_info,
    "trs_spearmanr",
    "log10_adj_p_value",
    axh_value=-np.log10(1e-2),
    axv_value=0.5,
    edgecolors="none",
    palette=["#686d76", "#01c5c4", "#ff414d"],
    label_texts=['TCF7', 'VSX1', 'TFAP2E', 'ZNF691', 'YBX1', 'TFAP2B',
                 'HOXD12', 'ELF2', 'GATA1', 'HOXD8', 'HMGA1', 'ZIC5'],
    label_text_col="tf_name",
    # ceil_value=-np.log10(tf_info["adj_p_value"].min()),
    # ceil_text=f"Detection limit (adj. p < {tf_info['adj_p_value'].min()})",
    x_name="TRS Spearman correlation",
    y_name=r"$-\log_{10}$(adjusted p-value)",
    title="TF motif variable enrichment between MIS-relevant cell scores and states",
    output=f"{_output_}/tf_{_trait_cancer_type_}_{_trait_code_}_volcano.pdf"
)

"""
>>> tf_info[tf_info["p_value"] == 0]
            idx        name  trs_spearmanr  p_value    adj_p_value  log10_adj_p_value tf_name
TCF7_750    750    TCF7_750       0.887709      0.0  2.113028e-308         307.675095    TCF7
VSX1_408    408    VSX1_408       0.866612      0.0  2.113028e-308         307.675095    VSX1
TFAP2E_4      4    TFAP2E_4       0.859316      0.0  2.113028e-308         307.675095  TFAP2E
ZNF691_224  224  ZNF691_224       0.856915      0.0  2.113028e-308         307.675095  ZNF691
YBX1_290    290    YBX1_290       0.846954      0.0  2.113028e-308         307.675095    YBX1
...         ...         ...            ...      ...            ...                ...     ...
ELF2_326    326    ELF2_326      -0.819416      0.0  2.113028e-308         307.675095    ELF2
GATA1_383   383   GATA1_383      -0.827201      0.0  2.113028e-308         307.675095   GATA1
HOXD8_537   537   HOXD8_537      -0.828557      0.0  2.113028e-308         307.675095   HOXD8
HMGA1_12     12    HMGA1_12      -0.830869      0.0  2.113028e-308         307.675095   HMGA1
ZIC5_210    210    ZIC5_210      -0.833795      0.0  2.113028e-308         307.675095    ZIC5

[245 rows x 7 columns]
"""

_tf_info_data_ = tf_info[tf_info["p_value"] == 0]
_tf_info_data_.index = _tf_info_data_["name"].astype(str)

selected_data = pd.concat([
    _tf_info_data_[["tf_name", "trs_spearmanr"]].head(10),
    _tf_info_data_[["tf_name", "trs_spearmanr"]].tail(10)
])

tf_impute.obs["SeuratCancerClusters"] = tf_impute.obs.index.map(trs_all_archr_skcm.obs["SeuratCancerClusters"].to_dict())

_tf_cell_trs_ = sciv.pp.adata_map_df(trs_all_archr_skcm[:, _trait_code_], "value")
_tf_cell_trs_.index = "SKCM#" + _tf_cell_trs_["x_index"]
tf_activity_sort_heatmap = tf_impute[_tf_cell_trs_.sort_values(by="value")[::-1].index]
tf_activity_sort_heatmap.var.index = tf_activity_sort_heatmap.var["name"].str.split("_", expand=True)[0]
tf_activity_sort_heatmap.var["trs_spearmanr"] = tf_activity_sort_heatmap.var["name"].map(_tf_info_data_["trs_spearmanr"].to_dict())
tf_activity_sort_heatmap = tf_activity_sort_heatmap[:, _tf_info_data_["tf_name"]].copy()

tf_activity_sort_heatmap.layers["z_score"] = sciv.tl.z_score_marginal(tf_activity_sort_heatmap.layers["impute"], axis=0)[0]
tf_activity_sort_heatmap.layers["z_score"][tf_activity_sort_heatmap.layers["z_score"] > 2] = 2
tf_activity_sort_heatmap.layers["z_score"][tf_activity_sort_heatmap.layers["z_score"] < -2] = -2

tf_activity_sort_heatmap = tf_activity_sort_heatmap[_tf_cell_trs_.sort_values(by="value")[::-1].index].copy()
_output_ = f"{along_output}/tf_corr_heatmap"
file.makedirs(_output_)
sciv.ul.fig, sciv.ul.ax = plt.subplots(figsize=(5, 3))
sciv.pl.heatmap_annotation(
    adata=tf_activity_sort_heatmap.T,
    layer="z_score",
    label="Row Z-score, TF activities",
    is_sort=False,
    row_legend=True,
    col_legend=True,
    x_name="Cell",
    y_name="TF",
    row_anno_label=False,
    col_anno_label=True,
    col_name="SeuratCancerClusters",
    col_colors=dict(zip(skcm_cells_cluster_types[:-1], skcm_cells_cluster_type_colors[:-1])),
    anno_specific_labels=selected_data["tf_name"].tolist(),
    row_score_name="trs_spearmanr",
    label_size=9,
    fontsize=9,
    cmap="seismic",
    rasterized=True,
    antialiased=False,
    output=f"{_output_}/{_trait_cancer_type_}_{_trait_code_}_cell_tf_activity_heatmap.pdf"
)

tf_activity_sort_heatmap = tf_activity_sort_heatmap[_tf_cell_trs_.sort_values(by="value")[::-1].index].copy()
tf_activity_sort_heatmap_05 = tf_activity_sort_heatmap[:, _tf_info_data_[(_tf_info_data_["trs_spearmanr"] >= 0.5) | (_tf_info_data_["trs_spearmanr"] <= -0.5)]["tf_name"]].copy()
_output_ = f"{along_output}/tf_corr_heatmap"
file.makedirs(_output_)
sciv.ul.fig, sciv.ul.ax = plt.subplots(figsize=(5, 3))
sciv.pl.heatmap_annotation(
    adata=tf_activity_sort_heatmap.T,
    layer="z_score",
    label="Row Z-score, TF activities",
    is_sort=False,
    row_legend=True,
    col_legend=True,
    x_name="Cell",
    y_name="TF",
    row_anno_label=False,
    col_anno_label=True,
    col_name="SeuratCancerClusters",
    col_colors=dict(zip(skcm_cells_cluster_types[:-1], skcm_cells_cluster_type_colors[:-1])),
    anno_specific_labels=selected_data["tf_name"].tolist(),
    row_score_name="trs_spearmanr",
    label_size=9,
    fontsize=9,
    cmap="seismic",
    rasterized=True,
    antialiased=False,
    output=f"{_output_}/{_trait_cancer_type_}_{_trait_code_}_cell_tf_activity_heatmap_0.5.pdf"
)

sciv.pl.barcode(
    df=_tf_cell_trs_,
    groupby="SeuratCancerClusters",
    sort_column="value",
    is_ticks=False,
    colors=skcm_cells_cluster_type_colors,
    output=f"{_output_}/trs_{_trait_cancer_type_}_{_trait_code_}_barcode.pdf"
)

_trs_top_cluster_sort_ = _tf_cell_trs_[["SeuratCancerClusters", "value"]].groupby("SeuratCancerClusters").mean().sort_values("value", ascending=False).index

"""
>>> _trs_top_cluster_sort_.tolist()
['C2', 'C6', 'C5', 'C1', 'C4', 'C7', 'C12', 'C8', 'C10', 'C11', 'C3', 'C9']
"""

_tf_activity_cluster_ = sciv.pp.adata_group(tf_activity_sort_heatmap, "SeuratCancerClusters", layer="z_score", axis=1, method="mean")
_tf_activity_cluster_ = _tf_activity_cluster_[_trs_top_cluster_sort_].copy()
sciv.ul.fig, sciv.ul.ax = plt.subplots(figsize=(5, 3))
sciv.pl.heatmap_annotation(
    adata=_tf_activity_cluster_.T,
    label="Mean row Z-score, TF activities",
    is_sort=False,
    row_legend=True,
    col_legend=True,
    x_name="Seurat cluster types",
    y_name="TF",
    col_name="SeuratCancerClusters",
    col_colors=dict(zip(skcm_cells_cluster_types, skcm_cells_cluster_type_colors)),
    cluster_method="median",
    cluster_metric="euclidean",
    anno_specific_labels=selected_data["tf_name"].tolist(),
    row_score_name="trs_spearmanr",
    label_size=9,
    fontsize=9,
    cmap="seismic",
    rasterized=True,
    antialiased=False,
    output=f"{_output_}/{_trait_cancer_type_}_{_trait_code_}_cluster_type_tf_activity_heatmap.pdf"
)


tf_names = ["TCF7", "ZIC5"]
_tf_score_value_ = sciv.pp.adata_map_df(tf_activity_sort_heatmap[:, tf_names], "value", layer="impute")
_tf_score_value_["tre_value"] = (_trait_cancer_type_ + "#" + _tf_score_value_["x_index"]).map(dict(zip(_adata_df_skcm_tre_["archr_key"], _adata_df_skcm_tre_["value"])))
_tf_score_value_["Enriched status"] = _tf_score_value_["tre_value"].map({1: "Enriched", 0: "Depleted"})

sciv.ul.fig, sciv.ul.ax = plt.subplots(figsize=(3, 3))
ax = sciv.pl.violin_significance(
    df=_tf_score_value_,
    value="value",
    groupby="y_index",
    hue="Enriched status",
    legend=True,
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
    x_name="TF",
    y_name="TF activities",
    output=f"{_output_}/tre_tf_violin_{_trait_code_}.pdf"
)

# The correspondence between MIS-relevant cell states and SKCM differentiation states
from pyecharts import options as opts
from pyecharts.charts import Sankey

# ================= 使用你的真实 df =================
left_col, right_col = "Enriched status", "SeuratCancerClusters"   # ← 对调
_src = _tf_score_value_

# 1. 统计每种 (status, cluster) 组合的频数
links = (_src.groupby([left_col, right_col]).size().reset_index(name="count")
         .sort_values("count", ascending=False))

# 2. 节点（对调后的取值顺序）
left_nodes  = _src[left_col].unique().tolist()     # Enriched / Depleted
right_nodes = _src[right_col].unique().tolist()    # 各 cluster
all_nodes   = left_nodes + right_nodes

# 3. 配色：cluster 用你自己的 colors 列表，status 用红橙/青绿
cluster_cmap = dict(zip(skcm_cells_cluster_types[:-1], skcm_cells_cluster_type_colors[:-1]))
status_cmap = {"Enriched": "#e99575", "Depleted": "#72b6a1"}

nodes_data = [{"name": nd, "itemStyle": {"color": cluster_cmap.get(nd, status_cmap.get(nd, "#999999"))}}
              for nd in all_nodes]

# 4. link：颜色跟随源节点（现在是 status 的颜色）
links_data = [{"source": r[left_col],
               "target": r[right_col],
               "value": int(r["count"]),
               "lineStyle": {"color": status_cmap.get(r[left_col], "#999999"), "opacity": 0.4}}
              for _, r in links.iterrows()]

# 5. 绘制 ECharts 桑基图
sankey = (
    Sankey(init_opts=opts.InitOpts(width="900px", height="750px", page_title="Tre TF Sankey", renderer="svg"))
    .add(
        series_name="",
        nodes=nodes_data,
        links=links_data,
        node_gap=18,
        node_width=22,
        linestyle_opt=opts.LineStyleOpts(opacity=0.4, curve=0.5),
        label_opts=opts.LabelOpts(font_size=13),
    )
    .set_global_opts(
        title_opts=opts.TitleOpts(title="MIS-relevant cell states → Seurat cluster types distribution"),
        tooltip_opts=opts.TooltipOpts(trigger="item", trigger_on="mousemove"),
    )
)

# 6. 输出交互式 HTML（SVG 渲染）
sankey.render(f"{_output_}/tre_tf_sankey_{_trait_code_}.svg.html")


_tre_cluster_sort_ = ['C2', 'C6', 'C5', 'C10', 'C8', 'C4', 'C3', 'C12', 'C1', 'C7', 'C9', 'C11']

_adata_df_skcm_["SeuratCancerClusters"] = pd.Categorical(_adata_df_skcm_["SeuratCancerClusters"], categories=_tre_cluster_sort_, ordered=True)
tf_activity_sort_heatmap_tre = tf_activity_sort_heatmap.copy()
tf_activity_sort_heatmap_tre.obs.index = "SKCM#" + tf_activity_sort_heatmap_tre.obs.index

tf_activity_sort_heatmap_tre = tf_activity_sort_heatmap_tre[_adata_df_skcm_.sort_values(["SeuratCancerClusters", "value"])["archr_key"]].copy()

_output_ = f"{along_output}/tf_corr_heatmap"
file.makedirs(_output_)
sciv.ul.fig, sciv.ul.ax = plt.subplots(figsize=(5, 3))
sciv.pl.heatmap_annotation(
    adata=tf_activity_sort_heatmap_tre.T,
    layer="z_score",
    label="Row Z-score, TF activities",
    is_sort=False,
    row_legend=True,
    col_legend=True,
    x_name="Cell",
    y_name="TF",
    row_anno_label=False,
    col_anno_label=True,
    col_name="SeuratCancerClusters",
    col_colors=dict(zip(skcm_cells_cluster_types[:-1], skcm_cells_cluster_type_colors[:-1])),
    anno_specific_labels=selected_data["tf_name"].tolist(),
    row_score_name="trs_spearmanr",
    label_size=9,
    fontsize=9,
    cmap="seismic",
    rasterized=True,
    antialiased=False,
    output=f"{_output_}/{_trait_cancer_type_}_{_trait_code_}_cell_tf_activity_heatmap_tre_sort.pdf"
)

tf_activity_sort_heatmap_tre_05 = tf_activity_sort_heatmap_tre[:, _tf_info_data_[(_tf_info_data_["trs_spearmanr"] >= 0.5) | (_tf_info_data_["trs_spearmanr"] <= -0.5)]["tf_name"]].copy()

_output_ = f"{along_output}/tf_corr_heatmap"
file.makedirs(_output_)
sciv.ul.fig, sciv.ul.ax = plt.subplots(figsize=(5, 3))
sciv.pl.heatmap_annotation(
    adata=tf_activity_sort_heatmap_tre_05.T,
    layer="z_score",
    label="Row Z-score, TF activities",
    is_sort=False,
    row_legend=True,
    col_legend=True,
    x_name="Cell",
    y_name="TF",
    row_anno_label=False,
    col_anno_label=True,
    col_name="SeuratCancerClusters",
    col_colors=dict(zip(skcm_cells_cluster_types[:-1], skcm_cells_cluster_type_colors[:-1])),
    anno_specific_labels=selected_data["tf_name"].tolist(),
    row_score_name="trs_spearmanr",
    label_size=9,
    fontsize=9,
    cmap="seismic",
    rasterized=True,
    antialiased=False,
    output=f"{_output_}/{_trait_cancer_type_}_{_trait_code_}_cell_tf_activity_heatmap_tre_sort_0.5.pdf"
)

_adata_df_skcm_tre_["SeuratCancerClusters"] = pd.Categorical(_adata_df_skcm_tre_["SeuratCancerClusters"], categories=_tre_cluster_sort_, ordered=True)
_adata_df_skcm_tre_["Enriched status"] = _adata_df_skcm_tre_["value"].map({1: "Enriched", 0: "Depleted"})
_adata_df_skcm_tre_["Enriched status"] = pd.Categorical(_adata_df_skcm_tre_["Enriched status"], categories=["Enriched", "Depleted"], ordered=True)
tf_activity_sort_heatmap_tre = tf_activity_sort_heatmap_tre[_trait_cancer_type_ + "#" + _adata_df_skcm_tre_.sort_values(["Enriched status", "SeuratCancerClusters"])["x_index"]].copy()
tf_activity_sort_heatmap_tre_05 = tf_activity_sort_heatmap_tre[:, _tf_info_data_[(_tf_info_data_["trs_spearmanr"] >= 0.5) | (_tf_info_data_["trs_spearmanr"] <= -0.5)]["tf_name"]].copy()

_output_ = f"{along_output}/tf_corr_heatmap"
file.makedirs(_output_)
sciv.ul.fig, sciv.ul.ax = plt.subplots(figsize=(5, 3))
sciv.pl.heatmap_annotation(
    adata=tf_activity_sort_heatmap_tre_05.T,
    layer="z_score",
    label="Row Z-score, TF activities",
    is_sort=False,
    row_legend=True,
    col_legend=True,
    x_name="Cell",
    y_name="TF",
    row_anno_label=False,
    col_anno_label=True,
    col_name="SeuratCancerClusters",
    col_colors=dict(zip(skcm_cells_cluster_types[:-1], skcm_cells_cluster_type_colors[:-1])),
    anno_specific_labels=selected_data["tf_name"].tolist(),
    row_score_name="trs_spearmanr",
    label_size=9,
    fontsize=9,
    cmap="seismic",
    rasterized=True,
    antialiased=False,
    output=f"{_output_}/{_trait_cancer_type_}_{_trait_code_}_cell_tf_activity_heatmap_tre_sort_0.5.pdf"
)


"""
分化态 signature：MITF、MLANA、PMEL、TYRP1、DCT、OCA2
去分化/间充质态 signature：AXL、NGFR、ZIC5、SOX10（低 MITF）、ITGA4、ERBB3
"""

differentiation_state_gene_list = ["MITF", "MLANA", "PMEL", "TYRP1", "DCT", "OCA2"]
interstitial_state_gene_list = ["AXL", "NGFR", "ZIC5", "SOX10", "ITGA4", "ERBB3"]

state_gene_scores = gene_scores[_cell_idx_, differentiation_state_gene_list + interstitial_state_gene_list]
state_gene_scores = state_gene_scores[_adata_df_skcm_tre_.sort_values(["Enriched status", "SeuratCancerClusters"])["x_index"]].copy()
state_gene_scores.obs["SeuratCancerClusters"] = state_gene_scores.obs.index.map(dict(zip(
    _adata_df_skcm_tre_["x_index"], _adata_df_skcm_tre_["SeuratCancerClusters"]
)))

_output_ = f"{along_output}/gene_corr_heatmap"
file.makedirs(_output_)
sciv.ul.fig, sciv.ul.ax = plt.subplots(figsize=(5, 3))
sciv.pl.heatmap_annotation(
    adata=state_gene_scores.T,
    layer="impute",
    label="Gene activities",
    is_sort=False,
    row_legend=True,
    col_legend=True,
    x_name="Cell",
    y_name="Gene",
    row_anno_label=False,
    col_anno_label=True,
    col_name="SeuratCancerClusters",
    col_colors=dict(zip(skcm_cells_cluster_types[:-1], skcm_cells_cluster_type_colors[:-1])),
    anno_specific_labels=differentiation_state_gene_list + interstitial_state_gene_list,
    row_score_name="trs_spearmanr",
    label_size=9,
    fontsize=9,
    cmap="seismic",
    rasterized=True,
    antialiased=False,
    output=f"{_output_}/{_trait_cancer_type_}_{_trait_code_}_cell_gene_activity_heatmap.pdf"
)


for _elem_ in differentiation_state_gene_list + interstitial_state_gene_list:
    _gene_score_ = state_gene_scores[:, _elem_]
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
        cmap='viridis',
        size=0.1,
        output=f"{_output_}/gene_activity_score_scatter_{_trait_cancer_type_}_{_elem_}.pdf",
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
        x_name="Gene activity score", y_name="Seurat cluster type", title=f"{_trait_cancer_type_}_{_elem_}",
        output=f"{_output_}/gene_activity_score_bar_{_trait_cancer_type_}_{_elem_}.pdf"
    )



_gene_score_value_ = sciv.pp.adata_map_df(state_gene_scores, "value")
_gene_score_value_["tre_value"] = (_trait_cancer_type_ + "#" + _gene_score_value_["x_index"]).map(dict(zip(_adata_df_skcm_tre_["archr_key"], _adata_df_skcm_tre_["value"])))
_gene_score_value_["Enriched status"] = _gene_score_value_["tre_value"].map({1: "Enriched", 0: "Depleted"})

_output_ = f"{along_output}/gene_corr_violin"
file.makedirs(_output_)
sciv.ul.fig, sciv.ul.ax = plt.subplots(figsize=(8, 3))
ax = sciv.pl.violin_significance(
    df=_gene_score_value_,
    value="value",
    groupby="y_index",
    hue="Enriched status",
    legend=True,
    line_width=0.1,
    marker_size=0,
    strip_alpha=0.2,
    strip_line_width=0,
    inner_kws={
        'box_width': 7,
        'color': '#000000',
        'linewidth': 0.1,
        'alpha': 0.35
    },
    title=_trait_code_,
    x_name="Gene",
    y_name="Gene activities",
    rasterized=True,
    antialiased=False,
    output=f"{_output_}/tre_gene_violin_{_trait_code_}.pdf"
)

