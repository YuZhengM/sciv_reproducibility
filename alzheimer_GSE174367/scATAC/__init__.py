# -*- coding: UTF-8 -*-

import os.path

import pandas as pd
import snapatac2 as snap
import sciv

if __name__ == '__main__':
    print("run...")

    label: str = "GSE174367_AD"
    base_path: str = "/public/home/lcq/rgzn/yuzhengmin/keti/topic/comparison_result/scATAC/GSE174367"
    output_path: str = "/public/home/lcq/rgzn/yuzhengmin/keti/scATAC/GSE174367/data"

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
    sciv.fl.to_fragments(adata, fragments_file, is_sort=True)
    sciv.fl.save_h5ad(adata, sc_atac_h5ad)
    demand_anno_info.to_csv(demand_anno_file, sep="\t", index=False, encoding="utf-8", lineterminator="\n")

    # 927.0965367348721
    size = (adata.var["end"] - adata.var["start"]).mean()
    print(size)

    # Gene expression (shape: 22583, 34421)
    gene_file: str = os.path.join(output_path, label, f"{label}_gene_expression_data.h5ad")
    sc_atac_file: str = os.path.join(output_path, label, f"{label}_snapATAC2.h5ad")
    sc_atac_adata, _, _ = sciv.pp.get_sc_atac(
        fragment_file=f"{fragments_file}.gz",
        h5ad_file=sc_atac_file,
        genome_anno=snap.genome.hg38,
        min_tsse=0.25,
        bin_size=1000
    )

    gene_adata = sciv.pp.get_gene_expression(
        fragment_file=f"{fragments_file}.gz",
        h5ad_file=sc_atac_file,
        genome_anno=snap.genome.hg38,
        min_tsse=0.25,
        bin_size=1000,
        gene_save_file=gene_file
    )

    # scATAC-seq data
    sc_atac_data = sciv.fl.read_sc_atac(sc_atac_file, annotation_file=demand_anno_file)
    # filter shape: 22583 × 382934
    sc_atac_data_filter = sciv.pp.filter_data(sc_atac_data)
    sc_atac_data.obs.to_csv(os.path.join(output_path, label, "annotation_stdn.txt"), sep="\t", index=False, encoding="utf-8", lineterminator="\n")
    """ This `GSE174367_AD_finish.h5ad` file is used as input for running the `sciv` method later. """
    sciv.fl.save_h5ad(sc_atac_data_filter, os.path.join(output_path, label, f"{label}_finish.h5ad"))
    sciv.fl.to_meta(sc_atac_data_filter, os.path.join(output_path, label, "meta"), field="integer")

    # Difference genes (shape: 34421 × 7)
    diff_genes_file: str = os.path.join(output_path, label, f"{label}_difference_gene.h5ad")
    diff_genes_adata = sciv.pp.get_difference_genes(
        adata=gene_adata,
        cluster="cell_type",
        cell_anno=demand_anno_info,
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
        fragment_file=f"{fragments_file}.gz",
        h5ad_file=sc_atac_file,
        genome_anno=snap.genome.hg38,
        min_tsse=0.25,
        bin_size=1000,
        cluster="cell_type",
        cell_anno=demand_anno_info,
        tf_save_file=tf_file
    )

    # Difference peaks
    diff_peaks_file: str = os.path.join(output_path, label, f"{label}_difference_peak.h5ad")
    sciv.pp.get_difference_peaks(
        fragment_file=f"{fragments_file}.gz",
        h5ad_file=sc_atac_file,
        genome_anno=snap.genome.hg38,
        min_tsse=0.25,
        bin_size=1000,
        cluster="cell_type",
        cell_anno=demand_anno_info,
        diff_peaks_save_file=diff_peaks_file
    )
