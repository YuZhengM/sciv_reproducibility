# -*- coding: UTF-8 -*-

import os.path

import pandas as pd
import snapatac2 as snap
import sciv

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
