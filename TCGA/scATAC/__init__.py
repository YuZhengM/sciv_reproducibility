# -*- coding: UTF-8 -*-

import os.path

import pandas as pd
import sciv
import snapatac2 as snap
from matplotlib import pyplot as plt

if __name__ == '__main__':
    print("run...")

    # Initialize file utility helper
    file = sciv.ul.file_method()

    # Dataset identifier
    label = "TCGA"

    # Define base directories
    base_path: str = "/public/home/lcq/yuzhengmin/data/keti/topic/comparison_result/scATAC/TCGA"
    cancer_path: str = os.path.join(base_path, "Cancer_scATACseq_data")
    output_path: str = "/public/home/lcq/yuzhengmin/data/keti/scATAC/TCGA"
    result_path: str = os.path.join(output_path, "data", "TCGA")

    # Build dictionary of fragment files
    dir_dict: dict = file.entry_contents_dict(cancer_path, 2, ".fragments.tsv.gz")
    dir_name_list: list = dir_dict['name']

    # Extract sample names from fragment filenames
    sample_names: list = [filename.split('.')[0] for filename in dir_name_list]

    # Map sample names to full fragment file paths
    file_dict: dict = {}
    for sample_name in sample_names:
        file_dict.update({sample_name: os.path.join(dir_dict[f"{sample_name}.fragments.tsv.gz"], f"{sample_name}.fragments.tsv.gz")})

    # Load cell annotation Excel sheets
    cell_anno = pd.read_excel(os.path.join(base_path, "adk9217_Suppl. Excel_seq1_v2.xlsx"), sheet_name="TableS1")
    cell_anno.columns = ["barcodes", "sample", "tss_enrichment", "n_frags", "cancer_type", "source_UMAP1", "source_UMAP2"]
    cell_anno_cell_type = pd.read_excel(os.path.join(base_path, "adk9217_Suppl. Excel_seq1_v2.xlsx"), sheet_name="TableS2")
    cell_anno_cell_type.columns = ["barcodes", "sample", "tss_enrichment", "n_frags", 'clusters', 'cancer_type', 'cell_type']

    # Combine both annotation tables
    new_cell_anno = pd.concat([cell_anno, cell_anno_cell_type])
    new_cell_anno.index = new_cell_anno["barcodes"].astype(str)
    new_cell_anno.rename_axis("index", inplace=True)
    # Fill missing cell_type with cancer_type + ' tumor cells'
    new_cell_anno['cell_type'] = new_cell_anno.apply(
        lambda row: row['cancer_type'] + ' cells' if pd.isna(row['cell_type']) else row['cell_type'],
        axis=1
    )

    new_cell_anno.to_csv(os.path.join(output_path, "tcga_metadata.txt"), sep="\t", index=False)
    # new_cell_anno = pd.read_table(os.path.join(output_path, "tcga_metadata.txt"))
    new_cell_anno.index = new_cell_anno["barcodes"].astype(str)

    # Merge fragment files into single AnnData object
    adata = sciv.pp.merge_sc_atac(
        files=file_dict,
        genome_anno=snap.genome.hg38,
        merge_key=label,
        is_batch=False,
        output_path=result_path
    )

    # adata = sciv.fl.read_h5ad(os.path.join(result_path, "TCGA_snapATAC2.h5ad"))

    dataset = snap.read_dataset(
        os.path.join(result_path, "TCGA.h5ad"),
        adata_files_update=result_path
    )
    dataset.obs["cancer_type"] = dataset.obs["sample"].str.split("_").list.get(1)
    snap.ex.export_fragments(dataset, "cancer_type", out_dir=result_path)

    """
    (sciv) root@a292e8c945a8:/public/home/lcq/yuzhengmin/data/keti/scATAC/TCGA/data/TCGA# zstd -d COAD.bed.zst -o COAD.bed
    COAD.bed.zst        : 135794828682 bytes
    (sciv) root@a292e8c945a8:/public/home/lcq/yuzhengmin/data/keti/scATAC/TCGA/data/TCGA# zstd -d BLCA.bed.zst -o BLCA.bed
    BLCA.bed.zst        : 108446243169 bytes
    (sciv) root@a292e8c945a8:/public/home/lcq/yuzhengmin/data/keti/scATAC/TCGA/data/TCGA# zstd -d LUAD.bed.zst -o LUAD.bed
    LUAD.bed.zst        : 83766250482 bytes
    (sciv) root@a292e8c945a8:/public/home/lcq/yuzhengmin/data/keti/scATAC/TCGA/data/TCGA# zstd -d BRCA.bed.zst -o BRCA.bed
    BRCA.bed.zst        : 166743068013 bytes
    (sciv) root@a292e8c945a8:/public/home/lcq/yuzhengmin/data/keti/scATAC/TCGA/data/TCGA# zstd -d GBMx.bed.zst -o GBMx.bed
    GBMx.bed.zst        : 99758191493 bytes
    (sciv) root@a292e8c945a8:/public/home/lcq/yuzhengmin/data/keti/scATAC/TCGA/data/TCGA# zstd -d KIRC.bed.zst -o KIRC.bed
    KIRC.bed.zst        : 25261172027 bytes
    (sciv) root@a292e8c945a8:/public/home/lcq/yuzhengmin/data/keti/scATAC/TCGA/data/TCGA# zstd -d KIRP.bed.zst -o KIRP.bed
    KIRP.bed.zst        : 32238924177 bytes
    (sciv) root@a292e8c945a8:/public/home/lcq/yuzhengmin/data/keti/scATAC/TCGA/data/TCGA# zstd -d SKCM.bed.zst -o SKCM.bed
    SKCM.bed.zst        : 76756727925 bytes
    
    bgzip -c COAD.bed > COAD_fragments.tsv.gz
    bgzip -c BLCA.bed > BLCA_fragments.tsv.gz
    bgzip -c LUAD.bed > LUAD_fragments.tsv.gz
    bgzip -c BRCA.bed > BRCA_fragments.tsv.gz
    bgzip -c GBMx.bed > GBMx_fragments.tsv.gz
    bgzip -c KIRC.bed > KIRC_fragments.tsv.gz
    bgzip -c KIRP.bed > KIRP_fragments.tsv.gz
    bgzip -c SKCM.bed > SKCM_fragments.tsv.gz
    """

    # Filter low-quality cells/peaks and save
    sciv.pp.filter_data(adata, cell_rate=0.001)

    # Create unique cell index by combining sample and barcode
    adata.obs.index = adata.obs["sample"].astype(str) + "#" + adata.obs["barcode"].astype(str)
    have_adata_cell_anno = adata.obs[adata.obs.index.isin(new_cell_anno.index)]
    new_adata = adata[have_adata_cell_anno.index, :]

    # Merge barcode info into final annotation
    _cell_anno_ = new_adata.obs.copy()
    new_cell_anno = pd.merge(_cell_anno_[["barcode"]], new_cell_anno, left_index=True, right_index=True, how='left')
    new_adata.obs = new_cell_anno

    # Compute UMAP
    spectral_data = new_adata.obsm["X_spectral"]
    sc_atac_umap = sciv.tl.umap(spectral_data)
    sc_atac_tsne = sciv.tl.tsne(spectral_data)
    new_adata.obs["UMAP1"] = sc_atac_umap[:, 0]
    new_adata.obs["UMAP2"] = sc_atac_umap[:, 1]
    new_adata.obs["TSNE1"] = sc_atac_tsne[:, 0]
    new_adata.obs["TSNE2"] = sc_atac_tsne[:, 1]

    sciv.pp.filter_data(new_adata, cell_rate=0.001)
    sciv.fl.save_h5ad(new_adata, os.path.join(result_path, f"{label}_sc_atac_finish.h5ad"))

    # new_adata = sciv.fl.read_h5ad(os.path.join(result_path, f"{label}_sc_atac_finish.h5ad"))
    # new_cell_anno = new_adata.obs
    new_adata.obs.to_csv(os.path.join(result_path, "cell_annotation.txt"), sep="\t", index=False, encoding="utf-8", lineterminator="\n")

    # Generate UMAP scatter plot colored by cell type
    sciv.ul.fig, sciv.ul.ax = plt.subplots(figsize=(2, 2))
    sciv.pl.scatter(
        new_adata.obs,
        x="UMAP1",
        y="UMAP2",
        hue="cell_type",
        size=0.01,
        close=False
    )
    plt.legend(title='Cell type', fontsize=4, title_fontsize=5, bbox_to_anchor=(1.05, 1), markerscale=4)
    sciv.ul.plot_end(x_name="UMAP1", y_name="UMAP2", output=os.path.join(base_path, "TCGA_sc_atac_cell_type_umap.pdf"))

    # Generate t-SNE scatter plot colored by cell type
    sciv.ul.fig, sciv.ul.ax = plt.subplots(figsize=(2, 2))
    sciv.pl.scatter(
        new_adata.obs,
        x="TSNE1",
        y="TSNE2",
        hue="cell_type",
        size=0.01,
        close=False
    )
    plt.legend(title='Cell type', fontsize=4, title_fontsize=5, bbox_to_anchor=(1.05, 1), markerscale=4)
    sciv.ul.plot_end(x_name="TSNE1", y_name="TSNE2", output=os.path.join(base_path, "TCGA_sc_atac_cell_type_tsne.pdf"))
