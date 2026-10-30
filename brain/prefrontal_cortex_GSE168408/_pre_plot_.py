# -*- coding: UTF-8 -*-

import colorsys
import os.path

import pandas as pd
from matplotlib import pyplot as plt
import matplotlib.colors as mcolors
from anndata import AnnData
import sciv
from matplotlib.backends.backend_pdf import PdfPages

file = sciv.ul.file_method("prefrontal_cortex_GSE168408")

# base_path: str = "/work/home/ac1dyrvmyl/keti"
base_path: str = "/public/home/lcq/yuzhengmin/data/keti"

data_path: str = f"{base_path}/topic/result/GSE168408/data"
plot_output = f"{base_path}/topic/plot/GSE168408/feat"

CELL_ANNOTATION_MAP = {
    # --------------------------------------------------------
    # 1. PN (Pyramidal Neurons / 兴奋性投射神经元)
    # --------------------------------------------------------
    # --- PN 发育中 (Immature / Developing) ---
    'PN_dev':                dict(cell_type='PN', subtype='PN-developing',        state='developing', layer='-',        origin='cortex',       markers='MEIS2,UNC5D,FOXG1,DCX'),
    'L2/3_CUX2_dev-1':       dict(cell_type='PN', subtype='L2/3-CUX2',            state='developing', layer='L2/3',     origin='cortex',       markers='SATB2,CUX2,FGF13'),
    'L2/3_CUX2_dev-2':       dict(cell_type='PN', subtype='L2/3-CUX2',            state='developing', layer='L2/3',     origin='cortex',       markers='SATB2,CUX2,STMN2'),
    'L2/3_CUX2_dev-3':       dict(cell_type='PN', subtype='L2/3-CUX2',            state='developing', layer='L2/3',     origin='cortex',       markers='SATB2,CUX2'),
    'L2/3_CUX2_dev-4':       dict(cell_type='PN', subtype='L2/3-CUX2',            state='developing', layer='L2/3',     origin='cortex',       markers='SATB2,CUX2'),
    'L2/3_CUX2_dev-5':       dict(cell_type='PN', subtype='L2/3-CUX2',            state='developing', layer='L2/3',     origin='cortex',       markers='SATB2,CUX2'),
    'L2/3_CUX2_dev-6':       dict(cell_type='PN', subtype='L2/3-CUX2',            state='developing', layer='L2/3',     origin='cortex',       markers='SATB2,CUX2'),
    'L2/3_CUX2_dev-fetal':   dict(cell_type='PN', subtype='L2/3-CUX2-fetal',      state='fetal',      layer='L2/3',     origin='cortex',       markers='SATB2,FAM19A2,CUX2'),
    'L4_RORB_dev-2':         dict(cell_type='PN', subtype='L4-RORB',              state='developing', layer='L4',       origin='cortex',       markers='RORB,SATB2'),
    'L4_RORB_dev-fetal':     dict(cell_type='PN', subtype='L4-RORB-fetal',        state='fetal',      layer='L4',       origin='cortex',       markers='RORB,FOXP2,FOXP1'),
    'L5/6_TLE4_dev':         dict(cell_type='PN', subtype='L5/6-TLE4',            state='developing', layer='L5/6',     origin='cortex',       markers='SOX5,TLE4,NFIB,BCL11B'),
    'L5/6_THEMIS_dev-1':     dict(cell_type='PN', subtype='L5/6-THEMIS',          state='developing', layer='L5/6',     origin='cortex',       markers='THEMIS,SATB2,FOXP1'),
    'L5/6_THEMIS_dev-2':     dict(cell_type='PN', subtype='L5/6-THEMIS',          state='developing', layer='L5/6',     origin='cortex',       markers='THEMIS,SATB2,FOXP1'),
    # --- PN 成熟 (Mature) ---
    'L2_CUX2_LAMP5':         dict(cell_type='PN', subtype='L2-CUX2-LAMP5',        state='mature',     layer='L2',       origin='cortex',       markers='CUX2,CAMK2A,LAMP5'),
    'L2_CUX2_LAMP5_dev':     dict(cell_type='PN', subtype='L2-CUX2-LAMP5',        state='developing', layer='L2',       origin='cortex',       markers='CUX2,LAMP5'),
    'L3_CUX2_PRSS12':        dict(cell_type='PN', subtype='L3-CUX2-PRSS12',       state='mature',     layer='L3',       origin='cortex',       markers='CUX2,PRSS12,CAMK2A'),
    'L4_RORB_LRRK1':         dict(cell_type='PN', subtype='L4-RORB-LRRK1',        state='mature',     layer='L4',       origin='cortex',       markers='RORB,LRRK1,FOXP2'),
    'L4_RORB_MME':           dict(cell_type='PN', subtype='L4-RORB-MME',          state='mature',     layer='L4',       origin='cortex',       markers='RORB,MME,FOXP2'),
    'L4_RORB_MET':           dict(cell_type='PN', subtype='L4-RORB-MET',          state='mature',     layer='L4',       origin='cortex',       markers='RORB,MET,FOXP2'),
    'L5/6_TLE4_SCUBE1':      dict(cell_type='PN', subtype='L5/6-TLE4-SCUBE1',     state='mature',     layer='L5/6',     origin='cortex',       markers='TLE4,SCUBE1,FOXP2'),
    'L5/6_TLE4_SORCS1':      dict(cell_type='PN', subtype='L5/6-TLE4-SORCS1',     state='mature',     layer='L5/6',     origin='cortex',       markers='TLE4,SORCS1,FOXP2'),
    'L5/6_TLE4_HTR2C':       dict(cell_type='PN', subtype='L5/6-TLE4-HTR2C',      state='mature',     layer='L5/6',     origin='cortex',       markers='TLE4,HTR2C,FOXP2'),
    'L5/6_THEMIS_CNR1':      dict(cell_type='PN', subtype='L5/6-THEMIS-CNR1',     state='mature',     layer='L5/6',     origin='cortex',       markers='THEMIS,CNR1'),
    'L5/6_THEMIS_NTNG2':     dict(cell_type='PN', subtype='L5/6-THEMIS-NTNG2',    state='mature',     layer='L5/6',     origin='cortex',       markers='THEMIS,NTNG2'),
    # --------------------------------------------------------
    # 2. IN - MGE 来源 (抑制性中间神经元, MGE-derived)
    # --------------------------------------------------------
    'MGE_dev-1':             dict(cell_type='IN', subtype='MGE-dev',              state='developing', layer='-',        origin='IN(MGE)',          markers='LHX6,SOX6,DLX1,DLX2'),
    'MGE_dev-2':             dict(cell_type='IN', subtype='MGE-dev',              state='developing', layer='-',        origin='IN(MGE)',          markers='LHX6,SOX6,DLX1,DLX2'),
    'PV_dev':                dict(cell_type='IN', subtype='PV',                   state='developing', layer='-',        origin='IN(MGE)',          markers='LHX6,PVALB,SLIT2'),
    'PV_dev_MGE':            dict(cell_type='IN', subtype='PV',                   state='developing', layer='-',        origin='IN(MGE)',          markers='LHX6,PVALB'),
    'PV_WFDC2':              dict(cell_type='IN', subtype='PV-WFDC2',             state='mature',     layer='-',        origin='IN(MGE)',          markers='LHX6,PVALB,WFDC2'),
    'PV_SULF1':              dict(cell_type='IN', subtype='PV-SULF1',             state='mature',     layer='-',        origin='IN(MGE)',          markers='LHX6,PVALB,SULF1'),
    'PV_SULF1_dev':          dict(cell_type='IN', subtype='PV-SULF1',             state='developing', layer='-',        origin='IN(MGE)',          markers='LHX6,PVALB,SULF1'),
    'PV_SCUBE3':             dict(cell_type='IN', subtype='PV-SCUBE3',            state='mature',     layer='-',        origin='IN(MGE)',          markers='SCUBE3,LHX6,PVALB'),
    'PV_SCUBE3_dev':         dict(cell_type='IN', subtype='PV-SCUBE3',            state='developing', layer='-',        origin='IN(MGE)',          markers='SCUBE3,LHX6,PVALB'),
    'PV_SST':                dict(cell_type='IN', subtype='PV-SST',               state='mature',     layer='-',        origin='IN(MGE)',          markers='PVALB,SST,KIAA1199,FAM19A4'),
    'SST_TH':                dict(cell_type='IN', subtype='SST-TH',               state='mature',     layer='-',        origin='IN(MGE)',          markers='SST,LHX6,TH'),
    'SST_B3GAT2':            dict(cell_type='IN', subtype='SST-B3GAT2',           state='mature',     layer='-',        origin='IN(MGE)',          markers='SST,LHX6,B3GAT2'),
    'SST_STK32A':            dict(cell_type='IN', subtype='SST-STK32A',           state='mature',     layer='-',        origin='IN(MGE)',          markers='SST,LHX6,STK32A'),
    'SST_BRINP3':            dict(cell_type='IN', subtype='SST-BRINP3',           state='mature',     layer='-',        origin='IN(MGE)',          markers='SST,LHX6,BRINP3'),
    'SST_CALB1':             dict(cell_type='IN', subtype='SST-CALB1',            state='mature',     layer='-',        origin='IN(MGE)',          markers='SST,LHX6,CALB1'),
    'SST_CALB1_dev':         dict(cell_type='IN', subtype='SST-CALB1',            state='developing', layer='-',        origin='IN(MGE)',          markers='SST,LHX6,CALB1'),
    'SST_ADGRG6':            dict(cell_type='IN', subtype='SST-ADGRG6',           state='mature',     layer='-',        origin='IN(MGE)',          markers='SST,LHX6,ADGRG6'),
    'SST_ADGRG6_dev':        dict(cell_type='IN', subtype='SST-ADGRG6',           state='developing', layer='-',        origin='IN(MGE)',          markers='SST,LHX6,ADGRG6'),
    # --------------------------------------------------------
    # 3. IN - CGE 来源 (抑制性中间神经元, CGE-derived)
    # --------------------------------------------------------
    'CGE_dev':               dict(cell_type='IN', subtype='CGE-dev',              state='developing', layer='-',        origin='IN(CGE)',          markers='DLX1,DLX2,DCX'),
    'VIP_dev':               dict(cell_type='IN', subtype='VIP',                  state='developing', layer='-',        origin='IN(CGE)',          markers='GAD1,VIP,CALB2'),
    'VIP_HS3ST3A1':          dict(cell_type='IN', subtype='VIP-HS3ST3A1',         state='mature',     layer='-',        origin='IN(CGE)',          markers='VIP,CALB2,HS3ST3A1'),
    'VIP_CHRM2':             dict(cell_type='IN', subtype='VIP-CHRM2',            state='mature',     layer='-',        origin='IN(CGE)',          markers='VIP,CALB2,CHRM2'),
    'VIP-KIRREL3':           dict(cell_type='IN', subtype='VIP-KIRREL3',          state='mature',     layer='-',        origin='IN(CGE)',          markers='VIP,CALB2,KIRREL3'),
    'VIP_CRH':               dict(cell_type='IN', subtype='VIP-CRH',              state='mature',     layer='-',        origin='IN(CGE)',          markers='VIP,CALB2,CRH'),
    'VIP_ADAMTSL1':          dict(cell_type='IN', subtype='VIP-ADAMTSL1',         state='mature',     layer='-',        origin='IN(CGE)',          markers='VIP,CALB2,ADAMTSL1'),
    'VIP_ABI3BP':            dict(cell_type='IN', subtype='VIP-ABI3BP',           state='mature',     layer='-',        origin='IN(CGE)',          markers='VIP,CALB2,ABI3BP'),
    'VIP_DPP6':              dict(cell_type='IN', subtype='VIP-DPP6',             state='mature',     layer='-',        origin='IN(CGE)',          markers='VIP,CALB2,DPP6'),  # 加速成熟
    'VIP_PCDH20_dev':        dict(cell_type='IN', subtype='VIP-PCDH20',           state='developing', layer='-',        origin='IN(CGE)',          markers='VIP,PCDH20'),
    'CCK_RELN':              dict(cell_type='IN', subtype='CCK-RELN',             state='mature',     layer='-',        origin='IN(CGE)',          markers='RELN,CCK,SV2C'),
    'CCK_MC4R':              dict(cell_type='IN', subtype='CCK-MC4R',             state='mature',     layer='-',        origin='IN(CGE)',          markers='CCK,MC4R'),
    'ID2_dev':               dict(cell_type='IN', subtype='ID2',                  state='developing', layer='-',        origin='IN(CGE)',          markers='ID2,DCX'),  # 延长迁移
    'ID2_CSMD1':             dict(cell_type='IN', subtype='ID2-CSMD1',            state='mature',     layer='-',        origin='IN(CGE)',          markers='ID2,CSMD1,RELN'),
    # --------------------------------------------------------
    # 4. LAMP5+ NGFCs (神经胶质样中间神经元)
    # --------------------------------------------------------
    'LAMP5_CA1':             dict(cell_type='IN', subtype='LAMP5-NOS1',           state='mature',     layer='L1',       origin='IN(MGE)',          markers='LAMP5,NOS1,CA1,LHX6'),
    'LAMP5_NMBR':            dict(cell_type='IN', subtype='LAMP5-NDNF',           state='mature',     layer='L1',       origin='IN(CGE)',          markers='LAMP5,NDNF,NMBR'),  # canopy cells
    'LAMP5_LCP2':            dict(cell_type='IN', subtype='LAMP5-CCK',            state='mature',     layer='L1',       origin='IN(CGE)',          markers='LAMP5,CCK,LCP2,ADARB2'),
    # --------------------------------------------------------
    # 5. Astro (星形胶质细胞)
    # --------------------------------------------------------
    'Astro_dev-1':           dict(cell_type='Astro', subtype='Astrocyte',         state='developing', layer='-',        origin='Glia',         markers='MEIS2,LINC01158,SLC1A3'),
    'Astro_dev-2':           dict(cell_type='Astro', subtype='Astrocyte',         state='developing', layer='-',        origin='Glia',         markers='MEIS2,LINC01158'),
    'Astro_dev-3':           dict(cell_type='Astro', subtype='Astrocyte',         state='developing', layer='-',        origin='Glia',         markers='MEIS2,LINC01158'),
    'Astro_SLC1A2_dev':      dict(cell_type='Astro', subtype='Astrocyte-SLC1A2',  state='developing', layer='-',        origin='Glia',         markers='SLC1A2,SLC1A3'),
    'Astro_SLC1A2':          dict(cell_type='Astro', subtype='Astrocyte-SLC1A2',  state='mature',     layer='-',        origin='Glia',         markers='AQP4,SLC1A2,SLC1A3'),
    'Astro_GFAP':            dict(cell_type='Astro', subtype='Astrocyte-GFAP',    state='mature',     layer='-',        origin='Glia',         markers='GFAP,AQP4,SLC1A2'),
    # --------------------------------------------------------
    # 6. ODC / OPC (少突胶质谱系)
    # --------------------------------------------------------
    'OPC':                   dict(cell_type='OPC',   subtype='OPC',               state='precursor',  layer='-',        origin='Glia',         markers='PDGFRA,OLIG1,OLIG2'),
    'Oligo_mat':             dict(cell_type='ODC',   subtype='Oligodendrocyte',   state='mature',     layer='-',        origin='Glia',         markers='MAG,MOG,PLP1,MBP'),
    'Oligo-1':               dict(cell_type='ODC',   subtype='Oligodendrocyte',   state='differentiating', layer='-',   origin='Glia',         markers='MAG,PLP1'),
    'Oligo-2':               dict(cell_type='ODC',   subtype='Oligodendrocyte',   state='differentiating', layer='-',   origin='Glia',         markers='MAG,PLP1'),
    'Oligo-3':               dict(cell_type='ODC',   subtype='Oligodendrocyte',   state='differentiating', layer='-',   origin='Glia',         markers='MAG,PLP1'),
    'Oligo-4':               dict(cell_type='ODC',   subtype='Oligodendrocyte',   state='differentiating', layer='-',   origin='Glia',         markers='MAG,PLP1'),
    'Oligo-5':               dict(cell_type='ODC',   subtype='Oligodendrocyte',   state='differentiating', layer='-',   origin='Glia',         markers='MAG,PLP1'),
    # --------------------------------------------------------
    # 7. Micro (小胶质细胞)
    # --------------------------------------------------------
    'Micro':                 dict(cell_type='Micro', subtype='Microglia',         state='mature',     layer='-',        origin='Glia',     markers='C1QA,C1QB,PTPRC'),
    'Micro_out':             dict(cell_type='Micro', subtype='Microglia-outlier', state='mature',     layer='-',        origin='Glia',     markers='C1QA,NRGN'),
    # --------------------------------------------------------
    # 8. Vas (血管相关细胞)
    # --------------------------------------------------------
    'Vas_CLDN5':             dict(cell_type='Vas',   subtype='Endothelial',       state='mature',     layer='-',        origin='Others',     markers='CLDN5,PECAM1'),
    'Vas_PDGFRB':            dict(cell_type='Vas',   subtype='Pericyte/SMC',      state='mature',     layer='-',        origin='Others',     markers='PDGFRB,ACTA2'),
    'Vas_TBX18':             dict(cell_type='Vas',   subtype='Fibroblast-like',   state='mature',     layer='-',        origin='Others',     markers='TBX18'),
    # --------------------------------------------------------
    # 9. Poor Quality (背景/环境 RNA)
    # --------------------------------------------------------
    'BKGR_NRGN':             dict(cell_type='PoorQuality', subtype='Ambient-RNA', state='low_quality', layer='-',       origin='Others',            markers='NRGN,THY1'),
}

def build_annotation_df():
    """将映射字典转为 DataFrame"""
    df = pd.DataFrame.from_dict(CELL_ANNOTATION_MAP, orient='index')
    df.index.name = 'cluster'
    df = df.reset_index()
    return df

def annotate_cells(adata, cluster_key='predictedGroup'):
    anno_df = build_annotation_df().set_index('cluster')
    for col in ['cell_type', 'subtype', 'state', 'layer', 'origin']:
        adata.obs[f"anno_{col}"] = (
            adata.obs[cluster_key]
            .astype(str)
            .map(anno_df[col])
            .fillna('Unknown')
            .astype('category')
        )
    return adata

sc_atac = sciv.fl.read_h5ad(os.path.join(data_path, "sc_atac.h5ad"))
sc_atac_umap = sciv.tl.umap(sc_atac.obsm['latent'], n_components=3)
sc_atac.obs['umap3d_1'] = sc_atac_umap[:, 0]
sc_atac.obs['umap3d_2'] = sc_atac_umap[:, 1]
sc_atac.obs['umap3d_3'] = sc_atac_umap[:, 2]
annotate_cells(sc_atac)
sc_atac.obs.rename({
    "anno_cell_type": "cell_type",
    "anno_subtype": "subtype",
    "anno_state": "cell_state",
    "anno_layer": "layer",
    "anno_origin": "origin"
}, inplace=True)
sciv.fl.save_h5ad(sc_atac, f"{data_path}/sc_atac_with_cell_type_3d.h5ad")

trs = sciv.fl.read_h5ad(os.path.join(data_path, "trs.h5ad"))
trs_finish = AnnData(trs.X, obs=trs.obs, var=trs.var)
trs_finish.obs['umap3d_1'] = sc_atac_umap[:, 0]
trs_finish.obs['umap3d_2'] = sc_atac_umap[:, 1]
trs_finish.obs['umap3d_3'] = sc_atac_umap[:, 2]
sciv.fl.save_h5ad(trs_finish, f"{data_path}/trs_with_cell_type_3d.h5ad")
# trs_finish = sciv.fl.read_h5ad(f"{data_path}/trs_with_cell_type_3d.h5ad")

_output_: str = f"{plot_output}/cluster"
file.makedirs(_output_)

cell_anno = trs_finish.obs.copy()
cell_anno["tissue_cell_type"] = cell_anno["tissue"].astype(str) + "__" + cell_anno["cell_type"].astype(str)

categories = cell_anno["tissue_cell_type"].unique()

def gradient_color(base_hex, index, total):
    """在 HLS 空间做平滑亮度渐变，保持色相和饱和度不变"""
    rgb = mcolors.to_rgb(base_hex)
    h, l, s = colorsys.rgb_to_hls(*rgb)
    # 亮度范围：0.30(较暗) → 0.78(较亮)，避免过暗或过白
    l_min, l_max = 0.30, 0.78
    new_l = l_min + (index / max(total - 1, 1)) * (l_max - l_min)
    return colorsys.hls_to_rgb(h, new_l, s)

# 柔和现代的15色基础配色 (对应15个器官)
organ_base_colors = {
    'adrenal':   '#4C72B0',  # 柔蓝
    'cerebellum':'#DD8452',  # 柔橙
    'cerebrum':  '#55A868',  # 柔绿
    'eye':       '#C44E52',  # 柔红
    'heart':     '#8172B3',  # 柔紫
    'intestine': '#937860',  # 柔棕
    'kidney':    '#DA8BC3',  # 柔粉
    'liver':     '#8CD17D',  # 柔浅绿
    'lung':      '#64B5CD',  # 柔青
    'muscle':    '#E5AE38',  # 柔黄
    'pancreas':  '#9D7BC4',  # 柔淡紫
    'placenta':  '#E07B39',  # 柔深橙
    'spleen':    '#5E6770',  # 柔灰蓝
    'stomach':   '#B07C84',  # 柔旧红
    'thymus':    '#79A4C7'   # 柔浅蓝
}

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

# 转换为 ListedColormap（按字母排序，与 matplotlib 内部分类编码一致）
sorted_categories = sorted(categories)
colors_list = [color_dict[cat] for cat in sorted_categories]
cmap_obj = mcolors.ListedColormap(colors_list, name='tissue_cell_type_cmap')

ax = sciv.pl.scatter_3d(
    cell_anno,
    "umap3d_1",
    "umap3d_2",
    "umap3d_3",
    "tissue_cell_type",
    "UMAP1",
    "UMAP2",
    "UMAP3",
    cmap=cmap_obj,
    size=0.001,
    close=False
)

x_min, x_max = ax.get_xlim()
y_min, y_max = ax.get_ylim()
z_min, z_max = ax.get_zlim()

ax.set_xlim(x_min * 0.9, x_max * 0.9)
ax.set_ylim(y_min * 0.7, y_max * 0.9)
ax.set_zlim(z_min * 0.9, z_max * 0.9)

sciv.ul.plot_end(output=f"{_output_}/sc_atac_cell_type_umap.pdf", close=False)

# 获取当前图例
legend = ax.get_legend()
handles = legend.legend_handles
labels = [text.get_text() for text in legend.get_texts()]

fig_legend = plt.figure(figsize=(8, 6))
ax_legend = fig_legend.add_subplot(111)
ax_legend.legend(handles, labels, title=legend.get_title().get_text())
ax_legend.axis('off')

with PdfPages(f"{_output_}/sc_atac_cell_type_legend.pdf") as pdf:
    pdf.savefig(fig_legend, bbox_inches='tight')

plt.close(fig_legend)

ax.get_legend().remove()
plt.savefig(f"{_output_}/sc_atac_cell_type_umap.png", dpi=300)
plt.close()

tissue_categories = sorted(cell_anno["tissue"].unique())
tissue_colors_list = [organ_base_colors[ct] for ct in tissue_categories]
cmap_tissue_obj = mcolors.ListedColormap(tissue_colors_list, name='tissue_type_cmap')

sciv.pl.scatter_3d(
    cell_anno,
    "umap3d_1",
    "umap3d_2",
    "umap3d_3",
    "tissue",
    "UMAP1",
    "UMAP2",
    "UMAP3",
    cmap=cmap_tissue_obj,
    size=0.001,
    close=False
)

x_min, x_max = ax.get_xlim()
y_min, y_max = ax.get_ylim()
z_min, z_max = ax.get_zlim()

ax.set_xlim(x_min * 0.9, x_max * 0.9)
ax.set_ylim(y_min * 0.7, y_max * 0.9)
ax.set_zlim(z_min * 0.9, z_max * 0.9)

sciv.ul.plot_end(output=f"{_output_}/sc_atac_tissue_type_umap.pdf", close=False)
sciv.ul.plot_end(output=f"{_output_}/sc_atac_tissue_type_umap.png")

sciv.ul.fig, sciv.ul.ax = plt.subplots(figsize=(2, 2))
sciv.pl.scatter(
    cell_anno,
    x="latent_umap1",
    y="latent_umap2",
    hue="tissue_cell_type",
    size=0.1,
    type_colors=colors_list,
    close=False
)
plt.legend(fontsize=4, title_fontsize=5, bbox_to_anchor=(1.05, 1), markerscale=10)
sciv.ul.plot_end(x_name="UMAP1", y_name="UMAP2", output=f"{_output_}/atac_umap_text_cell_type.png", close=False)
sciv.ul.plot_end(x_name="UMAP1", y_name="UMAP2", output=f"{_output_}/atac_umap_text_cell_type.pdf")

sciv.ul.fig, sciv.ul.ax = plt.subplots(figsize=(2, 2))
sciv.pl.scatter(
    cell_anno,
    x="latent_umap1",
    y="latent_umap2",
    hue="tissue",
    is_text=True,
    size=0.1,
    text_fontsize=3,
    type_colors=tissue_colors_list,
    text_lw=0.3,
    close=False
)
plt.legend(fontsize=4, title_fontsize=5, bbox_to_anchor=(1.05, 1), markerscale=10)
sciv.ul.plot_end(x_name="UMAP1", y_name="UMAP2", output=f"{_output_}/atac_umap_text_tissue_type.png", close=False)
sciv.ul.plot_end(x_name="UMAP1", y_name="UMAP2", output=f"{_output_}/atac_umap_text_tissue_type.pdf")
