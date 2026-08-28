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

    gene_file: str = os.path.join(output_path, label, f"{label}_gene_expression_data.h5ad")
    gene_adata = sciv.pp.get_gene_expression(
        adata=sc_atac_adata,
        genome_anno=snap.genome.hg19,
        gene_save_file=gene_file
    )

    sc_atac = sciv.fl.read_h5ad(sc_atac_file)
    anno_info = sc_atac.obs.copy()
    anno_info[['tsse', 'barcode', 'UMAP1', 'UMAP2', 'clusters', 'cell_type', 'barcodes']].to_csv(f"{output_path}/{label}/{label}_cell_anno_stdn.txt", sep="\t", index=False, encoding="utf-8", lineterminator="\n")

    # Difference genes (shape: 43872 × 7)
    # noinspection DuplicatedCode
    diff_genes_file: str = os.path.join(output_path, label, f"{label}_difference_gene.h5ad")
    diff_genes_adata = sciv.pp.get_difference_genes(
        adata=gene_adata,
        groupby="cell_type",
        cell_anno=anno_info,
        diff_genes_file=diff_genes_file
    )

    # enrichment data
    gene_enrichment_file: str = os.path.join(output_path, label, f"{label}_gene_enrichment.txt")
    # Perform enrichment analysis on the top 100 gene sets for each cell type score
    enrichment_by_score = sciv.pp.get_gene_enrichment(adata=diff_genes_adata, top_number=100, is_order_or_lt=False)
    enrichment_by_score["source_field"] = "score"
    # Perform enrichment analysis on gene sets with `Log2(Fold change)` values greater than 1
    enrichment_by_log2_fold_change = sciv.pp.get_gene_enrichment(adata=diff_genes_adata, layer="log2_fold_change", threshold=1, is_top=False, is_order_or_lt=False)
    enrichment_by_log2_fold_change["source_field"] = "log2_fold_change"
    # The significant genes corresponding to `Adjusted P value` in any cell type are greater than 1000
    enrichment_by_adjusted_p_value = sciv.pp.get_gene_enrichment(adata=diff_genes_adata, layer="adjusted_p_value", top_number=1000)
    enrichment_by_adjusted_p_value["source_field"] = "adjusted_p_value"
    # The significant genes corresponding to `P value` in any cell type are greater than 1000
    enrichment_by_p_value = sciv.pp.get_gene_enrichment(adata=diff_genes_adata, layer="p_value", top_number=1000)
    enrichment_by_p_value["source_field"] = "p_value"
    enrichment = pd.concat([enrichment_by_score, enrichment_by_log2_fold_change, enrichment_by_adjusted_p_value, enrichment_by_p_value], axis=0, ignore_index=True)
    enrichment.to_csv(gene_enrichment_file, sep="\t", index=False, encoding="utf-8", lineterminator="\n")

    # TF activity
    tf_file: str = os.path.join(output_path, label, f"{label}_tf_activity_data.h5ad")
    sciv.pp.get_tf_data(
        adata=sc_atac_adata,
        genome_anno=snap.genome.hg19,
        groupby="cell_type",
        cell_anno=anno_info,
        tf_save_file=tf_file
    )

    # Difference peaks
    diff_peaks_file: str = os.path.join(output_path, label, f"{label}_difference_peak.h5ad")
    diff_peaks_data = sciv.pp.get_difference_peaks(
        adata=sc_atac_adata,
        genome_anno=snap.genome.hg19,
        groupby="cell_type",
        cell_anno=anno_info,
        diff_peaks_save_file=diff_peaks_file
    )

    diff_peaks_info_file = os.path.join(output_path, label, f"{label}_diff_peaks.txt")
    diff_peaks_info = sciv.pp.adata_map_df(diff_peaks_data, "p_value")
    diff_peaks_info["adjusted_p_value"] = sciv.pp.adata_map_df(diff_peaks_data, layer="adjusted_p_value")["value"]
    diff_peaks_info["log2_fold_change"] = sciv.pp.adata_map_df(diff_peaks_data, layer="log2_fold_change")["value"]

    diff_peaks_info = diff_peaks_info[(diff_peaks_info["log2_fold_change"] > 1) | (diff_peaks_info["log2_fold_change"] < -1)]
    diff_peaks_info = diff_peaks_info[(diff_peaks_info["p_value"] < 0.01) & (diff_peaks_info["adjusted_p_value"] < 0.01)]
    diff_peaks_info.drop("y_index", axis=1, inplace=True)
    diff_peaks_info.rename(columns={"x_index": "peak"}, inplace=True)
    diff_peaks_info.to_csv(diff_peaks_info_file, sep="\t", index=False, encoding="utf-8", lineterminator="\n")

    diff_peaks_dir: str = os.path.join(output_path, label, "diff_peaks")
    file.makedirs(diff_peaks_dir)

    for cell_type in list(cluster_cell_type_map.values()):
        _diff_peaks_info_ = diff_peaks_info[diff_peaks_info["cell_type"] == cell_type]
        if _diff_peaks_info_.shape[0] == 0:
            continue
        _diff_peaks_info_["chr"] = _diff_peaks_info_["chr"].astype(sciv.ul.chrtype)
        _diff_peaks_info_["start"] = _diff_peaks_info_["start"].astype(int)
        _diff_peaks_info_.sort_values(by=["chr", "start"], inplace=True)
        _diff_peaks_info_[["chr", "start", "end"]].to_csv(os.path.join(diff_peaks_dir, f"{label}_{cell_type}_diff_peaks.bed"), sep="\t", index=False, header=False, encoding="utf-8", lineterminator="\n")
        del _diff_peaks_info_
