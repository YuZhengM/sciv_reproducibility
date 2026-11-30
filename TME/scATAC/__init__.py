# -*- coding: UTF-8 -*-

import os.path

import pandas as pd
import snapatac2 as snap
import sciv
from matplotlib import pyplot as plt
from pandas import DataFrame

if __name__ == '__main__':
    print("run...")

    file = sciv.ul.file_method("TME")

    label: str = "GSE129785_TME"
    base_path: str = "/public/home/lcq/yuzhengmin/data/keti/topic/comparison_result/scATAC/GSE129785"
    output_path: str = "/public/home/lcq/yuzhengmin/data/keti/scATAC/GSE129785/data"

    # format three files
    file.makedirs(f"{output_path}/{label}/meta")
    file.copy_file(f"{base_path}/GSE129785_scATAC-TME-All.mtx.gz", f"{output_path}/{label}/meta/matrix.mtx")
    # peaks.bed
    peaks_content = file.unzip_gz(f"{base_path}/GSE129785_scATAC-TME-All.peaks.txt.gz")
    peaks = pd.DataFrame({"peak": peaks_content[1:]})
    peaks: DataFrame = peaks["peak"].str.split("_", expand=True)
    peaks.to_csv(f"{output_path}/{label}/meta/peaks.bed", sep="\t", header=False, index=False, encoding="utf-8", lineterminator="\n")
    # barcodes.tsv
    barcodes_content = file.unzip_gz(f"{base_path}/GSE129785_scATAC-TME-All.cell_barcodes.txt.gz", f"{output_path}/{label}/annotation.txt")
    del barcodes_content
    # Annotation cells
    anno_info = pd.read_table(f"{output_path}/{label}/annotation.txt")
    anno_info.columns = ['UMAP1', 'UMAP2', 'clusters', 'group', 'depth', 'frip', 'barcode', 'internal_name', 'barcodes']
    anno_info = anno_info[['UMAP1', 'UMAP2', 'clusters', 'barcodes']]
    anno_info.index = anno_info['barcodes'].astype(str)
    anno_info[['barcodes']].to_csv(f"{output_path}/{label}/meta/barcodes.tsv", sep="\t", header=False, index=False, encoding="utf-8", lineterminator="\n")
    # plot
    sciv.ul.fig, sciv.ul.ax = plt.subplots(figsize=(2, 2))
    sciv.pl.scatter(
        anno_info,
        x='UMAP1',
        y='UMAP2',
        hue='clusters',
        is_text=True,
        size=0.5,
        title="Seed cells",
        text_fontsize=3,
        x_name="UMAP1",
        y_name="UMAP2",
        output=f"{base_path}/scatac_cluster.pdf"
    )

    # cell type
    cluster_cell_type_map = {
        "Cluster1": "Naive CD4 T",
        "Cluster2": "Th17",
        "Cluster3": "Tfh",
        "Cluster4": "Treg",
        "Cluster5": "Naive CD8 T",
        "Cluster6": "Th1",
        "Cluster7": "Memory CD8 T",
        "Cluster8": "CD8 TEx",
        "Cluster9": "Effector CD8 T",
        "Cluster10": "NK1",
        "Cluster11": "NK2",
        "Cluster12": "B",
        "Cluster13": "Plasma B",
        "Cluster14": "Myeloid",
        "Cluster15": "Endothelial",
        "Cluster16": "Fibroblasts",
        "Cluster17": "Tumor 1",
        "Cluster18": "Tumor 2",
        "Cluster19": "Tumor 3",
        "Cluster20": "Tumor 4"
    }
    anno_info['cell_type'] = anno_info['clusters'].map(cluster_cell_type_map)
    anno_info.columns = ['UMAP1', 'UMAP2', 'clusters', 'barcodes', 'cell_type']
    anno_info.to_csv(f"{output_path}/{label}/annotation_stdn.txt", sep="\t", index=False, encoding="utf-8", lineterminator="\n")

    # Export fragments and other data
    # noinspection DuplicatedCode
    sc_atac_h5ad: str = os.path.join(output_path, label, f"{label}_sc_atac.h5ad")
    fragments_file: str = os.path.join(output_path, label, f"{label}_fragments.tsv")

    # read scATAC-seq data (shape: 37818 × 580789)
    adata = sciv.fl.read_sc_atac(f"{output_path}/{label}/meta", annotation_file=f"{output_path}/{label}/annotation_stdn.txt")
    sciv.pp.filter_data(adata)
    sciv.fl.save_h5ad(adata, sc_atac_h5ad)

    # export fragments file
    sciv.fl.to_pseudo_fragments(adata, export_key=f"{label}_fragments", output=os.path.join(output_path, label))

    # Gene expression (shape: 30805, 43872) scATAC data: (30805, 1043189)
    sc_atac_file: str = os.path.join(output_path, label, f"{label}_sc_atac_snapATAC2.h5ad")
    sc_atac_adata = sciv.pp.get_sc_atac(
        fragment_file=f"{fragments_file}.gz",
        h5ad_file=sc_atac_file,
        genome_anno=snap.genome.hg19
    )
