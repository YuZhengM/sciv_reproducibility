# -*- coding: UTF-8 -*-

import os.path

import pandas as pd
import snapatac2 as snap
import sciv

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


if __name__ == '__main__':
    print("run...")

    label: str = "GSE168408"
    base_path: str = "/public/home/lcq/yuzhengmin/data/keti/topic/comparison_result/scATAC/GSE168408"
    # base_path: str = "/mnt/h/keti/topic/comparison_result/scATAC/GSE168408"
    output_path: str = "/public/home/lcq/yuzhengmin/data/keti/scATAC/GSE168408/data"
    # output_path: str = "/mnt/j/keti/scATAC/GSE168408/data"

    anno_file: str = os.path.join(base_path, "Processed_data_ATAC_BCs-meta-data.csv")
    cell_anno = pd.read_csv(anno_file, index_col=0)
    cell_anno = cell_anno[["predictedCell", "predictedGroup"]]
    cell_anno["barcodes"] = cell_anno.index.astype(str)
    cell_anno["time"] = cell_anno["predictedCell"].str.split("_", expand=True)[1]
    cell_anno.to_csv(f"{output_path}/{label}/annotation.txt", sep="\t", index=False, encoding="utf-8", lineterminator="\n")

    fragments_dict: dict = {
        "RL2366": f"{base_path}/GSM5138510_RL2366_ga22_snATAC_fragments.tsv.gz",
        "RL2207": f"{base_path}/GSM5138512_RL2207_ga24_snATAC_fragments.tsv.gz",
        "RL2367": f"{base_path}/GSM5138515_RL2367_1m_snATAC_fragments.tsv.gz",
        "RL1914": f"{base_path}/GSM5138518_RL1914_3m_snATAC_fragments.tsv.gz",
        "RL2208": f"{base_path}/GSM5138521_RL2208_6m_snATAC_fragments.tsv.gz",
        "RL2371": f"{base_path}/GSM5138523_RL2371_10m_snATAC_fragments.tsv.gz",
        "RL2209": f"{base_path}/GSM5138526_RL2209_1y_snATAC_fragments.tsv.gz",
        "RL1784": f"{base_path}/GSM5138529_RL1784_2y_snATAC_fragments.tsv.gz",
        "RL2210": f"{base_path}/GSM5138532_RL2210_4y_snATAC_fragments.tsv.gz",
        "RL2364": f"{base_path}/GSM5138534_RL2364_6y_snATAC_fragments.tsv.gz",
        "RL1994": f"{base_path}/GSM5138536_RL1994_8y_snATAC_fragments.tsv.gz",
        "RL2368": f"{base_path}/GSM5138539_RL2368_10y_snATAC_fragments.tsv.gz",
        "RL2372": f"{base_path}/GSM5138542_RL2372_14y_snATAC_fragments.tsv.gz",
        "RL1785": f"{base_path}/GSM5138544_RL1785_16y_snATAC_fragments.tsv.gz",
        "RL2085": f"{base_path}/GSM5138548_RL2085_20y_snATAC_fragments.tsv.gz",
        "RL2369": f"{base_path}/GSM5138550_RL2369_25y_snATAC_fragments.tsv.gz",
        "RL2373": f"{base_path}/GSM5138552_RL2373_40y_snATAC_fragments.tsv.gz"
    }

    result_path: str = os.path.join(output_path, label)
    sciv.ul.file_method(label).makedirs(result_path)
    # scATAC-seq (shape: 71091 × 6084870)
    sciv.pp.merge_sc_atac(
        files=fragments_dict,
        genome_anno=snap.genome.hg19,
        merge_key=f"{label}_sc_atac",
        output_path=result_path
    )

    # scATAC-seq data
    sc_atac_file: str = os.path.join(result_path, f"{label}_sc_atac_snapATAC2.h5ad")
    sc_atac_adata = sciv.fl.read_sc_atac(sc_atac_file)
    sc_atac_adata.obs["barcodes"] = sc_atac_adata.obs["sample"].astype(str) + "#" + sc_atac_adata.obs["barcode"].astype(str)

    cell_anno_have = sciv.fl.barcodes_add_anno(annotation_file=f"{output_path}/{label}/annotation.txt", cell_anno=sc_atac_adata.obs.copy())
    cell_anno_have.index = cell_anno_have["sample"].astype(str) + "_" + cell_anno_have["barcode"].astype(str)

    sc_atac_adata = sc_atac_adata[cell_anno_have.index]
    sc_atac_adata.obs = cell_anno_have
    sciv.pp.filter_data(sc_atac_adata)
    # 58040 × 5595346
    sciv.fl.save_h5ad(sc_atac_adata, os.path.join(result_path, f"{label}_sc_atac_snapATAC2_finish.h5ad"))

    sc_atac_adata.obs.to_csv(os.path.join(output_path, label, "annotation_stdn.txt"), sep="\t", index=False, encoding="utf-8", lineterminator="\n")
