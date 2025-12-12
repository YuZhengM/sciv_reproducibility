# -*- coding: UTF-8 -*-

import os.path

import pandas as pd
import snapatac2 as snap
import sciv
from yzm_file import StaticMethod

if __name__ == '__main__':
    print("run...")

    file = StaticMethod("GSE139369_B")

    label: str = "GSE139369_B"
    base_path: str = "/public/home/lcq/rgzn/yuzhengmin/keti/topic/comparison_result/scATAC/GSE139369_B"
    output_path: str = "/public/home/lcq/rgzn/yuzhengmin/keti/scATAC/GSE139369/data"

    # Annotation cells
    anno_info = pd.read_table(f"{output_path}/{label}/annotation.txt")
    anno_info.index = anno_info['barcodes'].astype(str)

    # Export fragments and other data
    # noinspection DuplicatedCode
    sc_atac_h5ad: str = os.path.join(output_path, label, f"{label}_sc_atac.h5ad")
    fragments_file: str = os.path.join(output_path, label, f"{label}_fragments.tsv")

    # read scATAC-seq data
    adata = sciv.fl.read_sc_atac(f"{output_path}/{label}/meta", annotation_file=f"{output_path}/{label}/annotation.txt")
    sciv.pp.filter_data(adata)
    sciv.fl.save_h5ad(adata, sc_atac_h5ad)

    # export fragments file
    sciv.fl.to_fragments(adata, fragments_file, is_sort=True)

    # Gene expression
    gene_file: str = os.path.join(output_path, label, f"{label}_gene_expression_data.h5ad")
    sc_atac_file: str = os.path.join(output_path, label, f"{label}_sc_atac_snapATAC2.h5ad")
    gene_adata = sciv.pp.get_gene_expression(
        fragment_file=f"{fragments_file}.gz",
        h5ad_file=sc_atac_file,
        genome_anno=snap.genome.hg19,
        gene_save_file=gene_file,
        min_tsse=1.0
    )

    # Difference genes
    diff_genes_adata = sciv.pp.get_difference_genes(
        adata=gene_adata,
        cluster="cell_type",
        cell_anno=anno_info
    )
    diff_genes_adata.var.index = diff_genes_adata.var["cell_type"].str.replace(" ", "_").tolist()
    diff_genes_file: str = os.path.join(output_path, label, f"{label}_difference_gene.h5ad")
    sciv.fl.save_h5ad(diff_genes_adata, diff_genes_file)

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
    tf_adata = sciv.pp.get_tf_data(
        fragment_file=f"{fragments_file}.gz",
        h5ad_file=sc_atac_file,
        genome_anno=snap.genome.hg19,
        cluster="cell_type",
        cell_anno=anno_info
    )
    tf_adata.var.index = tf_adata.var["cell_type"].str.replace(" ", "_").tolist()
    tf_file: str = os.path.join(output_path, label, f"{label}_tf_activity_data.h5ad")
    sciv.fl.save_h5ad(tf_adata, tf_file)

    # Difference peaks
    diff_peaks_file: str = os.path.join(output_path, label, f"{label}_difference_peak.h5ad")
    sciv.pp.get_difference_peaks(
        fragment_file=f"{fragments_file}.gz",
        h5ad_file=sc_atac_file,
        genome_anno=snap.genome.hg19,
        cluster="cell_type",
        cell_anno=anno_info,
        diff_peaks_save_file=diff_peaks_file
    )
