# -*- coding: UTF-8 -*-

import os.path

import pandas as pd
import snapatac2 as snap
import sciv

if __name__ == '__main__':
    print("run...")

    file = sciv.ul.file_method("GSE238242")

    label: str = "GSE238242"

    # base_path: str = "/public/home/lcq/yuzhengmin/data/keti"
    base_path: str = "/public/home/ac1dyrvmyl/keti"
    data_path: str = f"{base_path}/topic/comparison_result/scATAC/GSE238242"
    output_path: str = f"{base_path}/scATAC/GSE238242/data"

    # Annotation cells
    anno_info = pd.read_table(f"{data_path}/GSE238242_snAF.metadata.tsv", index_col=0)
    anno_info["barcodes"] = anno_info.index.astype(str)

    result_path = os.path.join(output_path, label)
    file.makedirs(result_path)

    file_dict = {
        "GSM7660997": f"{data_path}/GSM7660997_CF69ATAC.counts.tsv.gz",
        "GSM7660998": f"{data_path}/GSM7660998_CF77ATAC.counts.tsv.gz",
        "GSM7660999": f"{data_path}/GSM7660999_CF89ATAC.counts.tsv.gz",
        "GSM7661000": f"{data_path}/GSM7661000_CF91ATAC.counts.tsv.gz",
        "GSM7661001": f"{data_path}/GSM7661001_CF93ATAC.counts.tsv.gz",
        "GSM7661002": f"{data_path}/GSM7661002_CF97ATAC.counts.tsv.gz",
        "GSM7661003": f"{data_path}/GSM7661003_CF102ATAC.counts.tsv.gz"
    }

    # Merge fragment files into single AnnData object
    sciv.pp.merge_sc_atac(
        files=file_dict,
        genome_anno=snap.genome.hg38,
        merge_key=label,
        output_path=result_path
    )

    adata = sciv.fl.read_sc_atac(os.path.join(result_path, f"{label}_snapATAC2.h5ad"), annotation_file=f"{output_path}/{label}/annotation.txt")
    sciv.pp.filter_data(adata)

    sc_atac_file: str = os.path.join(result_path, f"{label}_sc_atac_finish.h5ad")
    sciv.fl.save_h5ad(adata, sc_atac_file)
