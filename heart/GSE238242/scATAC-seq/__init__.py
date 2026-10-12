# -*- coding: UTF-8 -*-

import os.path

import pandas as pd
import anndata as ad
import snapatac2 as snap
import sciv

if __name__ == '__main__':
    print("run...")

    file = sciv.ul.file_method("GSE238242")

    label: str = "GSE238242"

    # base_path: str = "/public/home/lcq/yuzhengmin/data/keti"
    # base_path: str = "/public/home/ac1dyrvmyl/keti"
    base_path: str = "/mnt/i/keti"
    data_path: str = f"{base_path}/topic/comparison_result/scATAC/GSE238242"
    output_path: str = f"{base_path}/scATAC/GSE238242/data"

    # Annotation cells
    anno_info = pd.read_table(f"{data_path}/GSE238242_snAF.metadata.tsv", index_col=0)
    anno_info["barcodes"] = anno_info.index.astype(str)
    anno_info.to_csv(f"{data_path}/cell_annotation.txt", sep="\t", index=False, encoding="utf-8", lineterminator="\n")

    result_path = os.path.join(output_path, label)
    file.makedirs(result_path)

    file_dict = {
        "CF69": f"{data_path}/GSM7660997_CF69ATAC.counts.tsv",
        "CF77": f"{data_path}/GSM7660998_CF77ATAC.counts.tsv",
        "CF89": f"{data_path}/GSM7660999_CF89ATAC.counts.tsv",
        "CF91": f"{data_path}/GSM7661000_CF91ATAC.counts.tsv",
        "CF93": f"{data_path}/GSM7661001_CF93ATAC.counts.tsv",
        "CF97": f"{data_path}/GSM7661002_CF97ATAC.counts.tsv",
        "CF102": f"{data_path}/GSM7661003_CF102ATAC.counts.tsv"
    }

    adata_dict: dict = {}

    for sample, file in file_dict.items():
        sciv.ul.log(label).info(f"{sample}: {file}")
        adata = sciv.fl.read_sc_atac(file, peak_split_character=("-", "-"), annotation_file=f"{data_path}/cell_annotation.txt")
        adata.obs.index = adata.obs["barcodes"]
        adata_dict.update({sample: adata})

    adata = ad.concat(adata_dict.values(), axis=0)
    chr__start_end = pd.Series(adata.var_names).str.split(":", expand=True)
    start__end = chr__start_end[1].str.split("-", expand=True)
    adata.var = pd.DataFrame({
        "chr": chr__start_end[0],
        "start": start__end[0],
        "end": start__end[1],
    })
    adata.var.index = adata.var["chr"].astype(str) + ":" + adata.var["start"].astype(str) + "-" + adata.var["end"].astype(str)

    sciv.fl.save_h5ad(adata, os.path.join(result_path, f"{label}_sc_atac_counts_raw.h5ad"))

    sciv.fl.to_pseudo_fragments(adata, groupby="sample", export_key=label, output=result_path)

    fragments_dict: dict = {
        "CF69": f"{result_path}/GSE238242_CF69.tsv.gz",
        "CF77": f"{result_path}/GSE238242_CF77.tsv.gz",
        "CF89": f"{result_path}/GSE238242_CF89.tsv.gz",
        "CF91": f"{result_path}/GSE238242_CF91.tsv.gz",
        "CF93": f"{result_path}/GSE238242_CF93.tsv.gz",
        "CF97": f"{result_path}/GSE238242_CF97.tsv.gz",
        "CF102": f"{result_path}/GSE238242_CF102.tsv.gz"
    }

    # Merge fragment files into single AnnData object
    sciv.pp.merge_sc_atac(
        files=fragments_dict,
        genome_anno=snap.genome.hg38,
        merge_key=label,
        output_path=result_path
    )

    adata = sciv.fl.read_sc_atac(os.path.join(result_path, f"{label}_snapATAC2.h5ad"), annotation_file=f"{data_path}/cell_annotation.txt")
    sciv.pp.filter_data(adata)

    sc_atac_file: str = os.path.join(result_path, f"{label}_sc_atac_finish.h5ad")
    sciv.fl.save_h5ad(adata, sc_atac_file)
