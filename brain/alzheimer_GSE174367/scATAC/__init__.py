# -*- coding: UTF-8 -*-

import os.path

import pandas as pd
import snapatac2 as snap
import sciv

if __name__ == '__main__':
    print("run...")

    label: str = "GSE174367_AD"
    # base_path: str = "/public/home/lcq/yuzhengmin/data/keti/topic/comparison_result/scATAC/GSE174367"
    base_path: str = "/mnt/h/keti/topic/comparison_result/scATAC/GSE174367"
    # output_path: str = "/public/home/lcq/yuzhengmin/data/keti/scATAC/GSE174367/data"
    output_path: str = "/mnt/j/keti/scATAC/GSE174367/data"

    """
    These two files can be downloaded from https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE174367
    """
    data_file: str = os.path.join(base_path, "GSE174367_snATAC-seq_filtered_peak_bc_matrix.h5")
    anno_file: str = os.path.join(base_path, "GSE174367_snATAC-seq_cell_meta.csv")

    # read snATAC-seq data (shape: 143401 × 219070)
    adata = sciv.fl.read_sc_atac(data_file)

    # Annotation cells
    anno_info = pd.read_csv(anno_file)
    anno_info.columns = ['sample', 'batch', 'age', 'sex', 'pmi', 'tangle_stage', 'plaque_stage', 'diagnosis', 'rin', 'cluster', 'cell_type', 'barcode']
    anno_info.index = anno_info["barcode"]
    anno_info.drop("barcode", axis=1, inplace=True)
    demand_anno_info = pd.merge(adata.obs, anno_info, how='inner', left_index=True, right_index=True)
    adata = adata[demand_anno_info.index, :]
    # shape: (130418, 217627)
    sciv.pp.filter_data(adata)
    adata.X = adata.X.astype(int)
    adata.obs = demand_anno_info

    # Export fragments and other data
    demand_anno_file: str = os.path.join(output_path, label, "demand_annotation.txt")
    sc_atac_h5ad: str = os.path.join(output_path, label, f"{label}_sc_atac.h5ad")
    fragments_file: str = os.path.join(output_path, label, f"{label}_fragments.tsv")
    sciv.fl.to_pseudo_fragments(adata, export_key=f"{label}_fragments", output=os.path.join(output_path, label))
    sciv.fl.save_h5ad(adata, sc_atac_h5ad)
    demand_anno_info.to_csv(demand_anno_file, sep="\t", index=False, encoding="utf-8", lineterminator="\n")

    # 927.0965367348721
    size = (adata.var["end"] - adata.var["start"]).mean()
    print(size)

    sc_atac_file: str = os.path.join(output_path, label, f"{label}_snapATAC2.h5ad")
    # scATAC-seq (shape: 22567, 3031053)
    sciv.pp.get_sc_atac(
        fragment_file=f"{fragments_file}.gz",
        h5ad_file=sc_atac_file,
        genome_anno=snap.genome.hg38,
        min_tsse=0.25,
        bin_size=1000
    )

    # scATAC-seq data
    sc_atac_adata = sciv.fl.read_sc_atac(sc_atac_file, annotation_file=demand_anno_file)
    sc_atac_adata.obs.to_csv(os.path.join(output_path, label, "annotation_stdn.txt"), sep="\t", index=False, encoding="utf-8", lineterminator="\n")
    sciv.fl.save_h5ad(sc_atac_adata, sc_atac_file)
