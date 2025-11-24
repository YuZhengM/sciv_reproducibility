# -*- coding: UTF-8 -*-

import os.path

import pandas as pd
import sciv
import snapatac2 as snap
from yzm_file import StaticMethod

if __name__ == '__main__':
    print("run...")

    # Initialize file utility helper
    file = StaticMethod()

    # Dataset identifier
    label = "TCGA"

    # Define base directories
    base_path: str = "/public/home/lcq/rgzn/yuzhengmin/keti/topic/comparison_result/scATAC/TCGA"
    cancer_path: str = os.path.join(base_path, "Cancer_scATACseq_data")
    output_path: str = "/public/home/lcq/rgzn/yuzhengmin/keti/scATAC/TCGA"
    result_path: str = os.path.join(output_path, "data", "TCGA")

    # Load cell annotation Excel sheets
    cell_anno = pd.read_excel(os.path.join(base_path, "adk9217_Suppl. Excel_seq1_v2.xlsx"), sheet_name="TableS1")
    cell_anno.columns = ["barcodes", "sample", "tss_enrichment", "n_frags", "cancer_type", "source_UMAP1",
                         "source_UMAP2"]
    cell_anno_cell_type = pd.read_excel(os.path.join(base_path, "adk9217_Suppl. Excel_seq1_v2.xlsx"),
                                        sheet_name="TableS2")
    cell_anno_cell_type.columns = ["barcodes", "sample", "tss_enrichment", "n_frags", 'clusters', 'cancer_type',
                                   'cell_type']

    # Build dictionary of fragment files
    dir_dict: dict = file.entry_contents_dict(cancer_path, 2, ".fragments.tsv.gz")
    dir_name_list: list = dir_dict['name']

    # Extract sample names from fragment filenames
    sample_names: list = [filename.split('.')[0] for filename in dir_name_list]

    # Map sample names to full fragment file paths
    file_dict: dict = {}
    for sample_name in sample_names:
        file_dict.update(
            {sample_name: os.path.join(dir_dict[f"{sample_name}.fragments.tsv.gz"], f"{sample_name}.fragments.tsv.gz")})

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

    cancer_type_list: list = new_cell_anno['cancer_type'].unique().tolist()

    for cancer_type in cancer_type_list:
        cancer_type_cell_anno = new_cell_anno[new_cell_anno['cancer_type'] == cancer_type]
        sample_list: list = cancer_type_cell_anno['sample'].unique().tolist()
        sample_file_dict: dict = {sample: file_dict[sample] for sample in sample_list}

        sample_result_path: str = os.path.join(result_path, cancer_type)
        file.makedirs(sample_result_path)

        # Merge fragment files into single AnnData object
        sample_adata = sciv.pp.merge_sc_atac(
            files=sample_file_dict,
            genome_anno=snap.genome.hg38,
            merge_key=f"{label}_{cancer_type}",
            is_batch=True,
            output_path=sample_result_path
        )

        sample_adata.obs.index = sample_adata.obs["sample"].astype(str) + "#" + sample_adata.obs["barcode"].astype(str)
        have_adata_cell_anno = sample_adata.obs[sample_adata.obs.index.isin(cancer_type_cell_anno.index)]
        new_adata = sample_adata[have_adata_cell_anno.index, :]
        cancer_type_cell_anno = cancer_type_cell_anno[cancer_type_cell_anno.index.isin(new_adata.obs.index)]

        # Merge barcode info into final annotation
        _cell_anno_ = new_adata.obs.copy()
        new_cell_anno = pd.merge(_cell_anno_[["barcode"]], cancer_type_cell_anno, left_index=True, right_index=True,
                                 how='left')
        new_adata.obs = cancer_type_cell_anno

        # Compute 2-D embeddings
        spectral_data = new_adata.obsm["X_spectral"]
        sc_atac_umap = sciv.tl.umap(spectral_data)
        sc_atac_tsne = sciv.tl.tsne(spectral_data)
        new_adata.obs["UMAP1"] = sc_atac_umap[:, 0]
        new_adata.obs["UMAP2"] = sc_atac_umap[:, 1]
        new_adata.obs["TSNE1"] = sc_atac_tsne[:, 0]
        new_adata.obs["TSNE2"] = sc_atac_tsne[:, 1]

        # Filter low-quality cells/peaks and save
        sciv.pp.filter_data(new_adata)
        sciv.fl.save_h5ad(new_adata, os.path.join(sample_result_path, f"TCGA_{cancer_type}_sc_atac_finish.h5ad"))
        # new_adata = sciv.fl.read_h5ad(os.path.join(sample_result_path, f"TCGA_{cancer_type}_sc_atac_finish.h5ad"))

        # Generate UMAP scatter plot colored by cell type
        sciv.pl.scatter_atac(
            new_adata,
            clusters="cell_type",
            columns=("UMAP1", "UMAP2"),
            legend_fontsize=5,
            size=0.01,
            output=os.path.join(sample_result_path, f"TCGA_{cancer_type}_sc_atac_cell_type_umap.pdf")
        )

        # Generate t-SNE scatter plot colored by cell type
        sciv.pl.scatter_atac(
            new_adata,
            clusters="cell_type",
            columns=("TSNE1", "TSNE2"),
            legend_fontsize=5,
            size=0.01,
            output=os.path.join(sample_result_path, f"TCGA_{cancer_type}_sc_atac_cell_type_tsne.pdf")
        )

        file.makedirs(os.path.join(sample_result_path, "meta"))
        sciv.fl.to_meta(new_adata, os.path.join(sample_result_path, "meta"))
        sciv.fl.to_fragments(new_adata, os.path.join(sample_result_path, "meta", f"TCGA_{cancer_type}_sc_atac_finish.h5ad"))
