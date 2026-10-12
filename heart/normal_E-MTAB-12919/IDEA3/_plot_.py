# -*- coding: UTF-8 -*-

import colorsys
import os.path

import numpy as np
import pandas as pd
from PyComplexHeatmap import HeatmapAnnotation, anno_simple, anno_label, ClusterMapPlotter
from anndata import AnnData
import sciv
from matplotlib import pyplot as plt
import matplotlib.colors as mcolors
from pandas import DataFrame

file = sciv.ul.file_method("CAD_E-MTAB-12919")

base_path: str = "/public/home/lcq/yuzhengmin/data/keti"
# base_path: str = "/mnt/h/keti"
# base_path: str = "L:/keti"
# base_path: str = "/work/home/ac1dyrvmyl/keti"

data_path: str = f"{base_path}/topic/result/E-MTAB-12919/data"
plot_output = f"{base_path}/topic/plot/E-MTAB-12919/feat_idea3"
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

trs_filter = sciv.fl.read_h5ad(os.path.join(data_path, "trs_use_result.h5ad"))
trs_filter.layers["trs"] = trs_filter.X

cell_anno = trs_filter.obs.copy()
cell_anno["cell_type"] = pd.Categorical(cell_anno["cell_type"], categories=cell_type_sort, ordered=True)
cell_anno["cell_state"] = cell_anno["cell_state"].astype(str)
cell_anno.sort_values(['cell_type', 'cell_state'], inplace=True)
cell_anno["cell_type__cell_state"] = cell_anno["cell_type"].astype(str) + "__" + cell_anno["cell_state"].astype(str)

# 共 42 条
all_trait_codes = [
    # ① 核心电生理/传导（16）
    "CAUSALdb_PD_PE03962_779", "CAUSALdb_PI_MR33487_8119", "CAUSALdb_QI_GCST90165290_10872",
    "CAUSALdb_HR_MR03687_4882", "CAUSALdb_EHR_BE222_6260", "CAUSALdb_EPT_BE225_3268",
    "CAUSALdb_CD_F901132_5822", "CAUSALdb_CCD_PE06016_3078", "CAUSALdb_AB_F901118_2717",
    "CAUSALdb_FDAB_PE06018_3790", "FinnGen_I9_AVBLOCK_589", "FinnGen_I9_CONDUCTIO_598",
    "CAUSALdb_SNDB_PE06041_8686", "CAUSALdb_PT_F901174_8133", "FinnGen_I9_PAROXTAC_623",
    "CAUSALdb_BS_GCST90086158_7800",
    # ② AF 代理（4）
    "CAUSALdb_ACFXI_PE06834_1188", "CAUSALdb_rivaroxaban_PE07152_5167",
    "CAUSALdb_CS_GCST90104546_5937", "CAUSALdb_CS_GCST90104541_8396",
    # ③ 抗心律失常药（6）
    "CAUSALdb_amiodarone_PE06820_10393", "CAUSALdb_TMCS_PE00710_9916", "CAUSALdb_TMCS_FG04458_9292",
    "CAUSALdb_flecainide_PE06988_8773", "CAUSALdb_TMCF_PE00775_5014", "CAUSALdb_TMCF_FG04449_3844",
    # ④ 操作/器械（4）
    "CAUSALdb_OCC_PE01179_7474", "CAUSALdb_OPMOKPTAOAWN_PE02306_5532",
    "CAUSALdb_OPMOKIOCPSN_PE02317_676", "CAUSALdb_OPMOUIOELR_PE02727_9975",
    # ⑤ 辅助：心肌病/心衰（4）
    "CAUSALdb_NIC_F901165_5807", "FinnGen_I9_NONISCHCARDMYOP_618",
    "CAUSALdb_NC_F901166_5300", "CAUSALdb_NTPBNPL_GD02071_3988",
    # ⑥ 阴性对照（8）
    "CAUSALdb_DBP_MR02491_10208", "CAUSALdb_DBP_OT279_724", "CAUSALdb_BMI_PH001_8012",
    "CAUSALdb_OC_PH199_2515", "CAUSALdb_CTS_PA00800_12703", "CAUSALdb_LDLCAEGAFAAS_DB562_9247",
    "CAUSALdb_MCIIMTAD_PE04155_6439", "CAUSALdb_HN_FG02755_4618",
]

trait_info = pd.read_excel(f"{data_path}/difference/trait_info_filtered.xlsx")
trait_info = trait_info[trait_info["f_trait_code"].isin(all_trait_codes)]
trait_info.index = trait_info["f_trait_code"].astype(str)
trait_info.rename_axis("index", inplace=True)

trait_info["f_trait_code"] = pd.Categorical(trait_info["f_trait_code"], categories=all_trait_codes, ordered=True)
trait_info.sort_values("f_trait_code", inplace=True)
trait_anno_file: str = f"{file_path}/heart/normal_E-MTAB-12919/data/traits_idea3.xlsx"
trait_info.to_csv(trait_anno_file, sep="\t", index=False, encoding="utf-8", lineterminator="\n")

# trait_info["cell_type"] = pd.Categorical(trait_info["cell_type"], categories=cell_type_sort, ordered=True)
# trait_info["cell_state"] = trait_info["cell_state"].astype(str)
# trait_info.sort_values(['cell_type', 'cell_state'], inplace=True)
# trait_info["cell_type__cell_state"] = trait_info["cell_type"].astype(str) + "__" + trait_info["cell_state"].astype(str)

trs = trs_filter[:, trait_info.index].copy()

trait_top = (
    trait_info
    .sort_values('rank_index')
    .groupby('cell_type', group_keys=False)
    .head(3)
)[["f_trait", "cell_type", "cell_state"]]

categories = cell_anno["cell_type__cell_state"].unique()

def generate_distinct_colors(base_colors, categories_):
    color_dict_ = {}
    l_min, l_max = 0.25, 0.85
    for cell_type, base_hex in base_colors.items():
        cell_type_cells = sorted(
            [c for c in categories_ if c.startswith(cell_type + '__')],
            key=lambda x: x.split('__')[1]
        )
        n = len(cell_type_cells)
        if n == 0:
            continue
        rgb = mcolors.to_rgb(base_hex)
        _, l_base, _ = colorsys.rgb_to_hls(*rgb)
        l_base = max(l_min, min(l_max, l_base))
        l_first = min(l_max, l_base + 0.05)
        for i, cc in enumerate(cell_type_cells):
            if n == 1:
                new_l = l_first
            else:
                new_l = l_first + (i / (n - 1)) * (l_max - l_first)
            rgb = mcolors.to_rgb(base_hex)
            h, _, s = colorsys.rgb_to_hls(*rgb)
            h_shift = (i / max(n, 1)) * 0.1
            new_h = (h + h_shift) % 1.0
            new_s = s * (0.5 + 0.1 * (i / max(n, 1)))
            color_dict_[cc.split('__')[1]] = colorsys.hls_to_rgb(new_h, new_l, new_s)
    return color_dict_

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
    'Mesothelial cell':           '#0e824a'  # (间皮)
}

color_dict = generate_distinct_colors(cell_type_base_colors, categories)

trs = trs[cell_anno.index].copy()

df: DataFrame = trs.T.to_df()
col_anno: DataFrame = trs.obs.copy()

layer = "trs"
_output_: str = f"{plot_output}/heatmap/{layer}"
file.makedirs(_output_)

plt.subplots(figsize=(3, 4))
col_ha = HeatmapAnnotation(
    label=anno_label(
        col_anno["cell_type"],
        merge=True,
        extend=True,
        frac=0.2,
        relpos=(0.5, 0),
        colors=cell_type_color_map
    ),
    CellType=anno_simple(
        col_anno["cell_type"],
        colors=cell_type_color_map,
        legend=False,
        text_kws={'fontsize': 8},
        height=1.5
    ),
    CellState=anno_simple(
        col_anno["cell_state"],
        colors=color_dict,
        legend=True,
        height=1.5
    ),
    axis=1,
    verbose=0,
    label_side='right',
    label_kws=dict(color="black", rotation=0, horizontalalignment="left", fontsize=8)
)

df_rows = df.apply(lambda x: x.name if x.name in trait_top.index else None, axis=1)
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
plt.savefig(f"{_output_}/heatmap_trs_cell.png", bbox_inches='tight', pad_inches=0.1)
plt.savefig(f"{_output_}/heatmap_trs_cell.pdf", bbox_inches='tight', pad_inches=0.1)
plt.close('all')


_output_: str = f"{plot_output}/cluster"
file.makedirs(_output_)


sc_atac = sciv.fl.read_h5ad(os.path.join(data_path, "sc_atac.h5ad"))

cell_anno_fb = sc_atac.obs[sc_atac.obs["cell_type"] == "Fibroblast"]
latent_fb = sc_atac[sc_atac.obs["cell_type"] == "Fibroblast"].obsm["latent"]
sc_atac_umap = sciv.tl.umap(latent_fb, n_components=2)
cell_anno_fb['fb_umap1'] = sc_atac_umap[:, 0]
cell_anno_fb['fb_umap2'] = sc_atac_umap[:, 1]

sciv.ul.fig, sciv.ul.ax = plt.subplots(figsize=(2, 2))
sciv.pl.scatter(
    cell_anno_fb,
    x="fb_umap1",
    y="fb_umap2",
    color_step_size=1,
    hue="cell_state",
    size=0.01,
    close=False
)
plt.legend(fontsize=4, title_fontsize=5, bbox_to_anchor=(1.05, 1), markerscale=10)
sciv.ul.plot_end(x_name="UMAP1", y_name="UMAP2", output=f"{_output_}/atac_umap_text_cell_type.png", close=False)
sciv.ul.plot_end(x_name="UMAP1", y_name="UMAP2", output=f"{_output_}/atac_umap_text_cell_type.pdf")




ax = sciv.pl.scatter_3d(
    cell_anno_fb,
    "umap3d_1",
    "umap3d_2",
    "umap3d_3",
    "cell_state",
    "UMAP1",
    "UMAP2",
    "UMAP3",
    # elev=90,
    # azim=-90,
    size=0.001,
    close=False
)

x_min, x_max = ax.get_xlim()
y_min, y_max = ax.get_ylim()
z_min, z_max = ax.get_zlim()

ax.set_xlim(x_min * 0.9, x_max * 0.9)
ax.set_ylim(y_min * 0.7, y_max * 0.9)
ax.set_zlim(z_min * 0.9, z_max * 0.9)

sciv.ul.plot_end(output=f"{_output_}/sc_atac_cell_state_umap.pdf", close=False)
