# -*- coding: UTF-8 -*-

import os.path

import pandas as pd
import snapatac2 as snap
import sciv
from yzm_file import StaticMethod

if __name__ == '__main__':
    print("run...")

    file = StaticMethod("33184180")

    label: str = "33184180"

    label_list: list = ["adrenal", "cerebellum", "cerebrum", "eye", "heart", "intestine", "kidney", "liver", "lung",
                        "muscle", "pancreas", "placenta", "spleen", "stomach", "thymus"]

    base_path: str = "/public/home/lcq/yuzhengmin/data/keti/topic/comparison_result/scATAC/33184180"
    output_path: str = "/public/home/lcq/yuzhengmin/data/keti/scATAC/33184180/data"

    # Annotation cells
    anno_info = pd.read_table(f"{base_path}/filtered.cell_metadata.for_website.txt")
    anno_info["barcodes"] = anno_info["cell"]
    anno_info.drop(columns="cell", axis=0, inplace=True)
    anno_info.to_csv(f"{output_path}/{label}/annotation.txt", sep="\t", index=False, encoding="utf-8", lineterminator="\n")

    for _label_ in label_list:
        label_anno_data = anno_info[anno_info["tissue"] == _label_]
        label_anno_data.to_csv(f"{output_path}/{_label_}/annotation.txt", sep="\t", index=False, encoding="utf-8", lineterminator="\n")

        # Export fragments and other data
        sc_atac_h5ad: str = os.path.join(output_path, _label_, f"{_label_}_sc_atac.h5ad")
        fragments_file: str = os.path.join(output_path, _label_, f"{_label_}_fragments.tsv")

        # read scATAC-seq data
        adata = sciv.fl.read_sc_atac(f"{output_path}/{_label_}/meta", annotation_file=f"{output_path}/{_label_}/annotation.txt")
        sciv.pp.filter_data(adata)
        sciv.fl.save_h5ad(adata, sc_atac_h5ad)

        # export fragments file
        sciv.fl.to_pseudo_fragments(adata, export_key=f"{_label_}_fragments", output=os.path.join(output_path, _label_))

    # Map sample names to full fragment file paths
    file_dict: dict = {}

    for _label_ in label_list:
        file_dict.update({_label_: os.path.join(output_path, _label_, f"{_label_}_fragments.tsv.gz")})

    result_path = os.path.join(output_path, label)
    file.makedirs(result_path)

    # Merge fragment files into single AnnData object
    sciv.pp.merge_sc_atac(
        files=file_dict,
        genome_anno=snap.genome.hg19,
        bin_size=5000,
        min_tsse=0.5,
        merge_key=label,
        is_batch=False,
        output_path=result_path
    )

    adata = sciv.fl.read_sc_atac(os.path.join(result_path, f"{label}_snapATAC2.h5ad"), annotation_file=f"{output_path}/{label}/annotation.txt")
    sciv.pp.filter_data(adata)

    sc_atac_file: str = os.path.join(result_path, f"{label}_sc_atac_finish.h5ad")
    sciv.fl.save_h5ad(adata, sc_atac_file)
