# -*- coding: UTF-8 -*-

import os.path

import numpy as np
import pandas as pd
import sciv
from matplotlib import pyplot as plt

file = sciv.ul.file_method("CAD_E-MTAB-12919")

base_path: str = "/public/home/lcq/yuzhengmin/data/keti"
# base_path: str = "/mnt/h/keti"
# base_path: str = "L:/keti"
# base_path: str = "/work/home/ac1dyrvmyl/keti"

data_path: str = f"{base_path}/topic/result/E-MTAB-12919/data"
file_output: str = f"{base_path}/topic/result/E-MTAB-12919/data/difference"
plot_output = f"{base_path}/topic/plot/E-MTAB-12919/feat_idea4"
file_path: str = f"{base_path}/project_code/sciv_reproducibility"

clusters = "cell_type"
columns = ("UMAP1", "UMAP2")

cell_type_color_map = {
    'Ventricular Cardiomyocyte': '#bf6161',
    'Atrial Cardiomyocyte': '#bf61b8',
    'Fibroblast': '#6e61bf',
    'Adipocyte': '#61afbf',
    'Myeloid': '#61bf77',
    'Endothelial cell': '#a1bf61',
    'Neural cell': '#bf8761',
    'Lymphatic Endothelial cell': '#bfb161',
    'Mural cell': '#9961bf',
    'Lymphoid': '#6185bf',
    'Mast cell': '#bf89a9',
    'Mesothelial cell': '#89bfa5',
}

cell_type_sort = [
    "Ventricular Cardiomyocyte",
    "Atrial Cardiomyocyte",
    "Endothelial cell",
    "Mural cell",
    "Lymphatic Endothelial cell",
    "Fibroblast",
    "Adipocyte",
    "Mesothelial cell",
    "Neural cell",
    "Myeloid",
    "Lymphoid",
    "Mast cell"
]

cell_type_base_colors = {
    'Ventricular Cardiomyocyte':  '#e31919', # (心室肌)
    'Atrial Cardiomyocyte':       '#e319d5', # (心房肌)
    'Fibroblast':                 '#3419e3', # (成纤维细胞)
    'Adipocyte':                  '#19c1e3', # (脂肪)
    'Myeloid':                    '#19e348', # (髓系)
    'Endothelial cell':           '#a3e319', # (内皮)
    'Neural cell':                '#e36a19', # (神经)
    'Lymphatic Endothelial cell': '#e3c519', # (淋巴内皮)
    'Mural cell':                 '#9219e3', # (壁细胞)
    'Lymphoid':                   '#1966e3', # (淋巴)
    'Mast cell':                  '#820e54', # (肥大细胞)
    'Mesothelial cell':           '#0e824a', # (间皮)
}

trs_filter = sciv.fl.read_h5ad(os.path.join(data_path, "trs_use_result.h5ad"))
trs_filter.var = trs_filter.var[['id', 'seed_cell_count', 'seed_cell_threshold', 'f_trait_id', 'f_trait_code', 'f_trait']]
trs_filter.layers["trs"] = trs_filter.X

cell_anno = trs_filter.obs.copy()
cell_anno["cell_type"] = pd.Categorical(cell_anno["cell_type"], categories=cell_type_sort, ordered=True)
cell_anno["cell_state"] = cell_anno["cell_state"].astype(str)
cell_anno.sort_values(['cell_type', 'cell_state'], inplace=True)
cell_anno["cell_type__cell_state"] = cell_anno["cell_type"].astype(str) + "__" + cell_anno["cell_state"].astype(str)

trs_diff_cell_state_adata = sciv.fl.read_h5ad(f"{file_output}/trs_diff_filter_trait_by_cell_state.h5ad")

_trait_code_ = "CAUSALdb_TMCS_PE00710_9916"
# _trait_code_ = "CAUSALdb_TMCS_FG04458_9292"

along_output: str = f"{plot_output}/along"

df = sciv.pp.adata_map_df(trs_diff_cell_state_adata[:, _trait_code_], "value")
df['cell_type'] = pd.Categorical(df['cell_type'], categories=cell_type_sort, ordered=True)
df = df.sort_values('cell_type')
_output_ = f"{along_output}/violin_cell_type"
file.makedirs(_output_)
sciv.ul.fig, sciv.ul.ax = plt.subplots(figsize=(3.5, 1.5))
sciv.pl.violin_significance(
    df=df,
    value="value",
    groupby="cell_type",
    palette=cell_type_base_colors,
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
    x_name="Cell type",
    y_name="TRS",
    output=f"{_output_}/trs_cell_type_violin_{_trait_code_}.pdf"
)
_output_ = f"{along_output}/manhattan_cell_state"
file.makedirs(_output_)
labels = df[df["value"] > 0.4]["cell_state"].values.tolist()
sciv.ul.fig, sciv.ul.ax = plt.subplots(figsize=(3.5, 1.5))
ax = sciv.pl.manhattan(
    df=df,
    y="value",
    groupby="cell_type",
    label="cell_state",
    labels=labels,
    colors=list(cell_type_base_colors.values()),
    y_limit=(0, df["value"].values.max() + 0.1),
    size=5,
    close=False
)
ax.set_xticklabels(ax.get_xticklabels(), rotation=65, ha='right')
sciv.ul.plot_end(
    title=_trait_code_,
    x_name="Cell state",
    y_name="Mean TRS",
    output=f"{_output_}/trs_cell_type_manhattan_{_trait_code_}.pdf"
)

df = sciv.pp.adata_map_df(trs_filter[:, _trait_code_], "value")
_output_ = f"{along_output}/violin_cell"
file.makedirs(_output_)
sciv.ul.fig, sciv.ul.ax = plt.subplots(figsize=(3.5, 1.5))
sciv.pl.violin_significance(
    df=df,
    value="value",
    groupby="cell_type",
    palette=cell_type_base_colors,
    order_names=cell_type_sort,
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

trait_info_filtered = pd.read_excel(f"{file_output}/trait_info_filtered.xlsx")
trait_info_filtered.index = trait_info_filtered["f_trait_code"].astype(str)

_trait_cell_type_ = trait_info_filtered[trait_info_filtered["f_trait_code"] == _trait_code_]["cell_type"].values[0]
df_cell_type = df[df["cell_type"] == _trait_cell_type_]
df_cell_type["cell_state"] = df_cell_type["cell_state"].astype(str)
sciv.ul.fig, sciv.ul.ax = plt.subplots(figsize=(3.5, 1.5))
ax = sciv.pl.violin_significance(
    df=df_cell_type,
    value="value",
    groupby="cell_state",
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
    title=_trait_code_ + " " + _trait_cell_type_,
    x_name="Cell state",
    y_name="TRS",
    output=f"{_output_}/trs_cell_type_cell_state_violin_{_trait_code_}.pdf"
)

_output_ = f"{along_output}/enrichment_cell"
file.makedirs(_output_)
_adata_df_ = sciv.pp.adata_map_df(trs_filter[:, _trait_code_], column="value", layer="tre")
_adata_df_complete_ = sciv.ul.complete_ratio(df=_adata_df_, value="value", extra_columns=['color'], groupby="cell_type")
sciv.ul.fig, sciv.ul.ax = plt.subplots(figsize=(3, 1.2))
sciv.pl.bar_class(
    df=_adata_df_complete_,
    title="Enrichment",
    color=(
        cell_type_color_map['Atrial Cardiomyocyte'],
        "#d7d7d7"
    ),
    groupby="cell_type",
    text_left_move=0.15,
    output=f"{_output_}/{_trait_code_}_tre_bar_class.pdf",
    **{"edgecolor": 'none', "linewidth": 0}
)

_adata_df_ = sciv.pp.adata_map_df(trs_filter[:, _trait_code_], column="value", layer="tre")
_adata_df_ = _adata_df_[_adata_df_["cell_type"] == _trait_cell_type_]
_adata_df_["cell_state"] = _adata_df_["cell_state"].astype(str)
_adata_df_complete_ = sciv.ul.complete_ratio(df=_adata_df_, value="value", extra_columns=['color'], groupby="cell_state")
sciv.ul.fig, sciv.ul.ax = plt.subplots(figsize=(3, 1.2))
sciv.pl.bar_class(
    df=_adata_df_complete_,
    title="Enrichment",
    color=(
        cell_type_color_map['Atrial Cardiomyocyte'],
        "#d7d7d7"
    ),
    groupby="cell_state",
    text_left_move=0.15,
    output=f"{_output_}/{_trait_code_}_tre_bar_class_cell_state.pdf",
    **{"edgecolor": 'none', "linewidth": 0}
)


archr_path: str = f"{base_path}/topic/comparison_result/scATAC/E-MTAB-12919/ArchR"
tf_activity = sciv.fl.read_h5ad(f"{archr_path}/E-MTAB-12919_tf_activity_matrix_archr.h5ad")
gene_activity = sciv.fl.read_h5ad(f"{archr_path}/E-MTAB-12919_gene_activity_matrix_archr.h5ad")

tf_activity.var["tf_name"] = tf_activity.var["name"].str.split("_", expand=True)[0].astype(str)
tf_activity.var.index = tf_activity.var["tf_name"].astype(str)
tf_activity.var.rename_axis("index", inplace=True)


sciv.ul.log().info(f"Start {_trait_code_}, TF...")
trait_trs = trs_filter[tf_activity.obs.index, _trait_code_]
trait_trs_value = sciv.ul.to_dense(trait_trs.X, is_array=True).ravel()
trait_trs.obs["value"] = trait_trs_value
trait_trs = trait_trs[trait_trs.obs.sort_values("value", ascending=False).index]

tf_activity_sort = tf_activity[trait_trs.obs.index]
tf_corr, _ = sciv.tl.spearmanr(trait_trs.obs["value"].values, tf_activity_sort.layers["impute"], axis=0)

tf_activity_sort.var["tf_corr"] = tf_corr
tf_anno = tf_activity_sort.var.copy()
tf_anno.sort_values("tf_corr", ascending=False, inplace=True)
tf_selected_data = tf_anno[(tf_anno["tf_corr"] >= 0.5) | (tf_anno["tf_corr"] <= -0.5)]
print(tf_selected_data["tf_name"].values.size) # 83

tf_selected_list = pd.concat([tf_anno.head(10), tf_anno.tail(10)])["tf_name"].values.tolist()
print(tf_selected_list)

"""
>>> tf_selected_list
['TEAD1', 'TLX3', 'TLX1', 'NFIC', 'SMAD4', 'RHOXF1', 'NKX11', 'RFX1', 'TWIST2', 'VSX1', 'SP5', 'KLF11', 'KLF14',
 'ARID3A', 'CPEB1', 'ZNF35', 'SP4', 'SRY', 'FOXC1', 'FOXM1']
>>> 
"""

sotalol_tf_data = pd.read_table(f"{data_path}/variant/sotalol_tf_enrichment.txt")

"""
>>> sotalol_tf_data["name"].unique().size
139
>>> 
"""

sotalol_inter_tf = list(set(tf_selected_data["tf_name"].values).intersection(sotalol_tf_data["name"].values))
sotalol_inter_tf.sort()
print(sotalol_inter_tf)

"""
>>> len(sotalol_inter_tf)
37
>>> sotalol_inter_tf
['AIRE', 'ALX3', 'ARID3C', 'BPTF', 'ETS2', 'ETV2', 'FOXE3', 'FOXI1', 'FOXI2', 'FOXK2', 'FOXM1', 'FOXP2', 'FOXQ1',
 'GLIS1', 'HSFY1', 'IRF1', 'PDX1', 'RHOXF1', 'SPI1', 'TFCP2', 'TFCP2L1']
"""

_output_ = f"{along_output}/tf_correlation"
file.makedirs(_output_)
sciv.pl.bar_correlation(
    df=tf_anno,
    x="tf_name",
    y="tf_corr",
    label="Spearman correlation",
    text_labels=sotalol_inter_tf,
    y_limit=(tf_corr.min() - 0.1, tf_corr.max() + 0.1),
    title=f"Correlation between TF motif activities and {_trait_code_} across cells",
    x_name="TF",
    y_name="Spearman correlation",
    output=f"{_output_}/{_trait_code_}_tf_trs_spearman_correlation.pdf"
)

tf_activity_sort.layers["impute_normalize"] = sciv.tl.z_score_marginal(tf_activity_sort.layers["impute"], axis=0)[0]

sciv.ul.fig, sciv.ul.ax = plt.subplots(figsize=(5, 2.5))
sciv.pl.heatmap_annotation(
    adata=tf_activity_sort[:, tf_selected_data.index].copy().T,
    layer="impute_normalize",
    label="Row Z−Scores, TF activities",
    is_sort=False,
    row_legend=True,
    col_legend=True,
    x_name="Cell",
    y_name="TF",
    col_name="cell_type",
    anno_specific_labels=sotalol_inter_tf,
    row_score_name="tf_corr",
    label_size=9,
    fontsize=9,
    # cmap="coolwarm",
    # cmap="viridis",
    cmap="seismic",
    output=f"{_output_}/{_trait_code_}_cell_tf_activity_spearman_heatmap.pdf"
)

sciv.ul.fig, sciv.ul.ax = plt.subplots(figsize=(2, 2))
sciv.pl.venn_two(
    set1=tf_selected_data["tf_name"].values,
    set2=sotalol_tf_data["name"].values,
    name1="TF with high similarity",
    name2="TF with enriched the trait",
    output=f"{_output_}/{_trait_code_}_tf_venn.pdf"
)

gene_activity_sort = gene_activity[trait_trs.obs.index]
gene_activity_sort = gene_activity_sort[:, gene_activity_sort.X.sum(axis=0) != 0]
gene_corr, _ = sciv.tl.spearmanr(trait_trs.obs["value"].values, gene_activity_sort.layers["impute"], axis=0)
gene_activity_sort.var["gene_corr"] = gene_corr
gene_anno = gene_activity_sort.var.copy()
gene_anno["gene_corr"] = gene_corr
gene_anno = gene_anno[~np.isnan(gene_anno["gene_corr"])]
gene_anno.sort_values("gene_corr", ascending=False, inplace=True)
gene_selected_data = gene_anno[(gene_anno["gene_corr"] >= 0.5) | (gene_anno["gene_corr"] <= -0.5)]
print(gene_selected_data["name"].values.size) # 261

gene_selected_list = pd.concat([gene_anno.head(10), gene_anno.tail(10)])["name"].values.tolist()
print(gene_selected_list)

"""
>>> gene_anno[(gene_anno["seqnames"] == "chr4") & (gene_anno["start"] > 100700495) & (gene_anno["end"] < 120775495) & ((gene_anno["gene_corr"] >= 0.5) | (gene_anno["gene_corr"] <= -0.5))]
             seqnames      start        end  strand          name  idx  gene_corr
SYNPO2           chr4  118850688  119061247       1        SYNPO2  663   0.727526
MYOZ2            chr4  119135784  119187789       1         MYOZ2  664   0.722540
MIR8082          chr4  113152282  113152362       1       MIR8082  647   0.690210
ETNPPL           chr4  108763054  108742040       2        ETNPPL  617   0.664514
PRDM5            chr4  120922870  120684919       2         PRDM5  672   0.651128
CAMK2D           chr4  113761927  113451032       2        CAMK2D  648   0.646933
LINC02502        chr4  119939540  119964293       1     LINC02502  670   0.627474
MIR302B          chr4  112648557  112648485       2       MIR302B  645   0.625198
LOC101929529     chr4  105827172  105746245       2  LOC101929529  600   0.610176
EGF              chr4  109912884  110012266       1           EGF  629   0.575567
ARHGEF38-IT1     chr4  105561591  105570238       1  ARHGEF38-IT1  597   0.571741
LOC101929577     chr4  106022478  106003317       2  LOC101929577  602   0.560570
ANK2             chr4  112818109  113383740       1          ANK2  646   0.557436
ARHGEF38         chr4  105552620  105680913       1      ARHGEF38  596   0.550164
NPNT             chr4  105894775  106004027       1          NPNT  601   0.547356
SGMS2            chr4  107824563  107915047       1         SGMS2  608   0.537382
TET2-AS1         chr4  105178063  105171354       2      TET2-AS1  594   0.521681
CXXC4-AS1        chr4  104490965  104697592       1     CXXC4-AS1  592   0.510813
HADH             chr4  107989714  108035175       1          HADH  611   0.508108
LOC105377348     chr4  102828055  102844075       1  LOC105377348  583  -0.531834
>>>
>>> gene_anno[(gene_anno["seqnames"] == "chr4") & (gene_anno["start"] > 100700495) & (gene_anno["end"] < 120775495) & ((gene_anno["gene_corr"] >= 0.5) | (gene_anno["gene_corr"] <= -0.5))]["name"].tolist()
['SYNPO2', 'MYOZ2', 'MIR8082', 'ETNPPL', 'PRDM5', 'CAMK2D', 'LINC02502', 'MIR302B', 'LOC101929529', 'EGF',
 'ARHGEF38-IT1', 'LOC101929577', 'ANK2', 'ARHGEF38', 'NPNT', 'SGMS2', 'TET2-AS1', 'CXXC4-AS1', 'HADH', 'LOC105377348']
"""

"""
>>> gene_selected_list
['SYNDIG1', 'NCAM1', 'FERMT1', 'GSG1L', 'KCNK1', 'ERI3-IT1', 'ANK3', 'LINC00502', 'STMND1', 'LINC00880', 'DDIT4',
 'BISPR', 'KIFC1', 'PCNX3', 'CASTOR1', 'SSSCA1-AS1', 'TBC1D10A', 'MVD', 'CTCF', 'NALT1']
>>> 
"""

sotalol_magma_data = sciv.tl.list_magma_gene_by_trait_id("trait_id_12461", "hg38")

"""
>>> sotalol_magma_data["gene"].values
array(['ARHGAP42', 'ATXN2', 'CDKN2B-AS1', 'CEP70', 'CSK', 'CUBN',
       'CYP1A2', 'ENSG00000264545', 'ENSG00000269570', 'ENSG00000280010',
       'ESYT3', 'FAIM', 'FES', 'FURIN', 'GLYAT', 'KCNA2', 'KCNK3',
       'LINC02356', 'LPA', 'LPXN', 'MIR4513', 'MRAS', 'NOS3', 'OR5B12',
       'OR5B2', 'PREP', 'RGL3', 'SH2B3', 'ZFP91', 'ZFP91-CNTF'],
      dtype=object)
>>> sotalol_magma_data["gene"].values.size
30
>>> 
"""

sotalol_inter_gene = set(gene_selected_data["name"].values).intersection(sotalol_magma_data["gene"].values)
print(sotalol_inter_gene)

"""
>>> sotalol_inter_gene
{'KCNA2', 'CYP1A2', 'FURIN', 'NOS3', 'FES'}
"""

gene_selected_list.extend(['KCNA2', 'CYP1A2', 'FURIN', 'NOS3', 'FES'])

sciv.pl.bar_correlation(
    df=gene_anno,
    x="name",
    y="gene_corr",
    label="Pearson correlation",
    text_labels=gene_selected_list,
    y_limit=(gene_anno["gene_corr"].min() - 0.1, gene_anno["gene_corr"].max() + 0.1),
    title=f"Correlation between Gene activities and {_trait_} across cells",
    x_name="Gene",
    y_name="Pearson correlation",
    output=f"{_output_}/{_trait_}_gene_trs_spearman_correlation.pdf"
)

gene_activity_sort_heatmap = gene_activity_sort[:, gene_selected_list].copy()
gene_activity_sort_heatmap = gene_activity_sort_heatmap[:, gene_activity_sort_heatmap.var.sort_values("gene_corr")[::-1].index]
gene_activity_sort_heatmap.layers["impute_normalize"] = sciv.tl.z_score_marginal(gene_activity_sort_heatmap.layers["impute"])[0]

sciv.ul.fig, sciv.ul.ax = plt.subplots(figsize=(5, 3))
sciv.pl.heatmap_annotation(
    adata=gene_activity_sort_heatmap.T,
    layer="impute_normalize",
    label="Row Z-scores, gene activities",
    is_sort=False,
    row_legend=True,
    col_legend=True,
    x_name="Cell",
    y_name="Gene",
    col_name="cell_type",
    col_colors=cell_type_color_map,
    anno_specific_labels=gene_selected_list,
    row_split=gene_selected_data[gene_selected_data["name"].isin(gene_selected_list)]["name"],
    row_split_gap=0.6,
    cluster_method="median",
    cluster_metric="euclidean",
    label_size=9,
    fontsize=9,
    cmap="Oranges",
    output=f"{_output_}/{_trait_}_cell_gene_activity_spearman_heatmap.pdf"
)

sciv.ul.fig, sciv.ul.ax = plt.subplots(figsize=(2, 2))
sciv.pl.venn_two(
    set1=gene_selected_data["name"].values,
    set2=sotalol_magma_data["gene"].values,
    name1="Gene with high similarity",
    name2="Gene with enriched the trait",
    output=f"{_output_}/{_trait_}_gene_venn.pdf"
)


sotalol_gene_variant_map_data = sciv.tl.list_magma_variant_info_data_by_trait_id("trait_id_12398", "hg38")

sotalol_g2v_map = sotalol_gene_variant_map_data[sotalol_gene_variant_map_data["gene"].isin(sotalol_inter_gene)]
sotalol_t2v_map = sotalol_tf_data[sotalol_tf_data["name"].isin(sotalol_inter_tf)]

sotalol_g2v_overlap_map = sotalol_g2v_map[sotalol_g2v_map["rsId"].isin(sotalol_t2v_map["rsId"])]
sotalol_t2v_overlap_map = sotalol_t2v_map[sotalol_t2v_map["rsId"].isin(sotalol_g2v_map["rsId"])]














_trait_ = "HF & HCM, Kurki, M.I. et al"
sciv.ul.log().info(f"Start {_trait_}, TF...")
trait_trs = trs_filter[tf_activity.obs.index, _trait_]
trait_trs_value = sciv.ul.to_dense(trait_trs.X, is_array=True).ravel()
trait_trs.obs["value"] = trait_trs_value
trait_trs = trait_trs[trait_trs.obs.sort_values("value", ascending=False).index]

tf_activity_sort = tf_activity[trait_trs.obs.index]
tf_corr, _ = sciv.tl.spearmanr(trait_trs.obs["value"].values, tf_activity_sort.layers["impute"], axis=0)

tf_activity_sort.var["tf_corr"] = tf_corr
tf_anno = tf_activity_sort.var.copy()
tf_anno.sort_values("tf_corr", ascending=False, inplace=True)
tf_selected_data = tf_anno[(tf_anno["tf_corr"] >= 0.5) | (tf_anno["tf_corr"] <= -0.5)]
print(tf_selected_data["tf_name"].values.size) # 339

tf_selected_list = pd.concat([tf_anno.head(10), tf_anno.tail(10)])["tf_name"].values.tolist()
print(tf_selected_list)

"""
>>> tf_selected_list
['PTF1A', 'TCF12', 'REST', 'TFAP2B', 'TP73', 'PPARA', 'MYF5', 'NR5A2', 'ZNF423', 'ZKSCAN1', 'KDM2B', 'EGR2', 'E2F4',
 'EGR3', 'CENPB', 'E2F5', 'E2F1', 'SPDEF', 'GMEB1', 'MYBL1']
>>> 
"""

hf_hcm_tf_data = pd.read_table(f"{data_path}/variant/hf_hcm_tf_enrichment.txt")

"""
>>> hf_hcm_tf_data["name"].unique().size
167
>>> 
"""

hf_hcm_inter_tf = list(set(tf_selected_data["tf_name"].values).intersection(hf_hcm_tf_data["name"].values))
hf_hcm_inter_tf.sort()
print(hf_hcm_inter_tf)

"""
>>> hf_hcm_inter_tf
['ARID3C', 'ATF1', 'BATF', 'CDX1', 'CDX2', 'CIC', 'CPEB1', 'CREM', 'CTCFL', 'DLX1', 'DLX2', 'DLX5', 'DNMT1', 'EHF',
 'ELF4', 'FIGLA', 'FOS', 'FOSL2', 'FOXC2', 'FOXJ1', 'FOXL1', 'FOXO6', 'GFI1', 'GFI1B', 'HDX', 'HOXA9', 'KLF10', 'KLF11',
 'KLF13', 'KLF14', 'KLF16', 'KLF4', 'KLF5', 'KLF6', 'KLF7', 'KLF8', 'KLF9', 'MEF2C', 'MEF2D', 'MYF5', 'MYOG', 'NFAT5',
 'NFATC4', 'NFE2', 'NFIC', 'NR1H2', 'NR3C1', 'OTX1', 'PGR', 'RARB', 'SMAD5', 'SMAD9', 'SOX11', 'SP7', 'SP8', 'SPDEF',
 'SPIC', 'SRF', 'STAT3', 'STAT5B', 'TCF21', 'TCF7', 'TEAD3', 'WT1', 'ZIC2', 'ZNF219', 'ZNF263', 'ZNF281', 'ZNF333',
 'ZNF35', 'ZNF524', 'ZSCAN16']
>>> len(hf_hcm_inter_tf)
72
"""

sciv.pl.bar_correlation(
    df=tf_anno,
    x="tf_name",
    y="tf_corr",
    label="Pearson correlation",
    text_labels=hf_hcm_inter_tf,
    y_limit=(tf_corr.min() - 0.1, tf_corr.max() + 0.1),
    title=f"Correlation between TF motif activities and {_trait_} across cells",
    x_name="TF",
    y_name="Pearson correlation",
    output=f"{_output_}/{_trait_}_tf_trs_spearman_correlation.pdf"
)

tf_activity_sort.layers["impute_normalize"] = sciv.tl.z_score_marginal(tf_activity_sort.layers["impute"], axis=0)[0]

sciv.ul.fig, sciv.ul.ax = plt.subplots(figsize=(5, 2.5))
sciv.pl.heatmap_annotation(
    adata=tf_activity_sort[:, tf_selected_data.index].copy().T,
    layer="impute_normalize",
    label="Row Z−Scores, TF activities",
    is_sort=False,
    row_legend=True,
    col_legend=True,
    x_name="Cell",
    y_name="TF",
    col_name="cell_type",
    anno_specific_labels=hf_hcm_inter_tf,
    row_score_name="tf_corr",
    label_size=9,
    fontsize=9,
    cmap="seismic",
    output=f"{_output_}/{_trait_}_cell_tf_activity_spearman_heatmap.pdf"
)

sciv.ul.fig, sciv.ul.ax = plt.subplots(figsize=(2, 2))
sciv.pl.venn_two(
    set1=tf_selected_data["tf_name"].values,
    set2=hf_hcm_tf_data["name"].values,
    name1="TF with high similarity",
    name2="TF with enriched the trait",
    output=f"{_output_}/{_trait_}_tf_venn.pdf"
)

gene_activity_sort = gene_activity[trait_trs.obs.index]
gene_corr, _ = sciv.tl.spearmanr(trait_trs.obs["value"].values, gene_activity_sort.layers["impute"], axis=0)
gene_activity_sort.var["gene_corr"] = gene_corr
gene_anno = gene_activity_sort.var.copy()
gene_anno["gene_corr"] = gene_corr
gene_anno = gene_anno[~np.isnan(gene_anno["gene_corr"])]
gene_anno.sort_values("gene_corr", ascending=False, inplace=True)
gene_selected_data = gene_anno[(gene_anno["gene_corr"] >= 0.5) | (gene_anno["gene_corr"] <= -0.5)]
print(gene_selected_data["name"].values.size) # 828

gene_selected_list = pd.concat([gene_anno.head(10), gene_anno.tail(10)])["name"].values.tolist()
print(gene_selected_list)

"""
>>> gene_selected_list
['MIR208B', 'MYH7', 'MYL2', 'TDGF1', 'NRN1L', 'NGDN', 'LINC01405', 'LRRC2-AS1', 'LRRC2', 'C11orf21', 'AKT3', 'RTN4',
 'EEF1A1', 'VIM', 'PLXND1', 'EVL', 'LINC01714', 'HIST1H2BK', 'GSG1', 'TNFRSF1A']
>>> 
"""

hf_hcm_magma_data = sciv.tl.list_magma_gene_by_trait_id("trait_id_15088", "hg38")

"""
>>> hf_hcm_magma_data["gene"].values
array(['AHNAK', 'AMBRA1', 'ARHGAP1', 'ATG13', 'CREB3L1', 'CSTPP1', 'DGKZ',
       'ENSG00000254447', 'ENSG00000255041', 'ENSG00000255230',
       'ENSG00000255240', 'ENSG00000255314', 'ENSG00000285658', 'EVA1CP4',
       'GLYAT', 'GLYATL1', 'HNRNPUL2', 'HNRNPUL2-BSCL2', 'LINC02489',
       'LINC02687', 'MS4A4A', 'PATL1', 'PPP2R5B', 'PTPRJ', 'RNU2-2P',
       'SLC15A3', 'SLC43A1', 'SMTNL1', 'UBE2L6', 'UNC93B1', 'WDR74'],
      dtype=object)
>>> hf_hcm_magma_data["gene"].values.size
31
>>> 
"""

sotalol_inter_gene = set(gene_selected_data["name"].values).intersection(hf_hcm_magma_data["gene"].values)
print(sotalol_inter_gene)

"""
>>> sotalol_inter_gene
{'ARHGAP1', 'UBE2L6'}
"""

gene_selected_list.extend(['ARHGAP1', 'UBE2L6'])

sciv.pl.bar_correlation(
    df=gene_anno,
    x="name",
    y="gene_corr",
    label="Pearson correlation",
    text_labels=gene_selected_list,
    y_limit=(gene_anno["gene_corr"].min() - 0.1, gene_anno["gene_corr"].max() + 0.1),
    title=f"Correlation between Gene activities and {_trait_} across cells",
    x_name="Gene",
    y_name="Pearson correlation",
    output=f"{_output_}/{_trait_}_gene_trs_spearman_correlation.pdf"
)

gene_activity_sort_heatmap = gene_activity_sort[:, gene_selected_list].copy()
gene_activity_sort_heatmap = gene_activity_sort_heatmap[:, gene_activity_sort_heatmap.var.sort_values("gene_corr")[::-1].index]
gene_activity_sort_heatmap.layers["impute_normalize"] = sciv.tl.z_score_marginal(gene_activity_sort_heatmap.layers["impute"])[0]

sciv.ul.fig, sciv.ul.ax = plt.subplots(figsize=(5, 3))
sciv.pl.heatmap_annotation(
    adata=gene_activity_sort_heatmap.T,
    layer="impute_normalize",
    label="Row Z-scores, gene activities",
    is_sort=False,
    row_legend=True,
    col_legend=True,
    x_name="Cell",
    y_name="Gene",
    col_name="cell_type",
    col_colors=cell_type_color_map,
    anno_specific_labels=gene_selected_list,
    row_split=gene_selected_data[gene_selected_data["name"].isin(gene_selected_list)]["name"],
    row_split_gap=0.6,
    cluster_method="median",
    cluster_metric="euclidean",
    label_size=9,
    fontsize=9,
    cmap="Oranges",
    output=f"{_output_}/{_trait_}_cell_gene_activity_spearman_heatmap.pdf"
)
