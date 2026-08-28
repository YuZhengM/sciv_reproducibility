# -*- coding: UTF-8 -*-

import os

import sciv
import pandas as pd
import snapatac2 as snap
from yzm_file import StaticMethod


def sample_file_mapping():
    """
    Manual annotation
    :return: ./data/sample_info.xlsx
    """
    print(cell_anno["sample"].unique())
    print(cell_anno["cell type"].unique())


def merge_sc_atac():

    if os.path.exists(os.path.join(result_path, f"{label}_sc_atac_finish.h5ad")):
        sciv.ul.log("GSE184462").warning(f"{label}: the result file has been generated and ignored.")
        return

    file_dict: dict = file.entry_contents_dict(base_path, 1, "gz")

    files: dict = {}

    for sample, filename, part in zip(sample_info["sample"], sample_info["filename"], sample_info["part"]):

        if filename not in file_dict:
            raise FileNotFoundError(filename)

        files.update({sample: file_dict[filename]})

    adata = sciv.pp.merge_sc_atac(
        files=files,
        genome_anno=snap.genome.hg38,
        merge_key=label,
        is_batch=False,
        output_path=result_path
    )

    _cell_anno_ = adata.obs.copy()
    _cell_anno_["barcodes"] = _cell_anno_["sample"].astype(str) + "+" + _cell_anno_["barcode"].astype(str)
    _cell_anno_.reset_index(inplace=True)

    new_cell_anno = pd.merge(_cell_anno_[['index', "barcodes", "barcode"]], cell_anno, left_on="barcodes", right_on="cellID", how='left')
    new_cell_anno.index = new_cell_anno["index"].astype(str)

    new_adata = adata[~pd.isna(new_cell_anno["cell type"]), :]
    new_adata.obs = new_cell_anno[~pd.isna(new_cell_anno["cell type"])]

    sciv.pp.filter_data(new_adata)
    sciv.fl.save_h5ad(new_adata, os.path.join(result_path, f"{label}_sc_atac_finish.h5ad"))


def split_sample():
    part_list: list = sample_info["part"].unique().tolist()

    sc_atac = sciv.fl.read_sc_atac(os.path.join(result_path, f"{label}_sc_atac_finish.h5ad"))

    lsi_data = sciv.tl.lsi(sc_atac.X, n_components=50)

    spectral_data = sciv.tl.spectral_clustering(sc_atac.X)

    # spectral_data = sc_atac.obsm["X_spectral"]
    sc_atac_umap = sciv.tl.umap(lsi_data)
    sc_atac_tsne = sciv.tl.tsne(lsi_data)
    sc_atac.obs["UMAP1"] = sc_atac_umap[:, 0]
    sc_atac.obs["UMAP2"] = sc_atac_umap[:, 1]
    sc_atac.obs["TSNE1"] = sc_atac_tsne[:, 0]
    sc_atac.obs["TSNE2"] = sc_atac_tsne[:, 1]

    # Generate 108 unique hex colors
    hex_colors = sciv.ul.generate_hex_colors(108)

    sciv.pl.scatter_atac(
        sc_atac,
        clusters="tissue_type",
        columns=("UMAP1", "UMAP2"),
        type_colors=hex_colors,
        legend_fontsize=5,
        size=0.01,
        output=os.path.join(base_path, "GSE184462_sc_atac_cell_type_umap.png")
    )

    sciv.pl.scatter_atac(
        sc_atac,
        clusters="tissue_type",
        columns=("TSNE1", "TSNE2"),
        type_colors=hex_colors,
        legend_fontsize=5,
        size=0.01,
        output=os.path.join(base_path, "GSE184462_sc_atac_tissue_type_tsne.png")
    )

    # Obtain cell annotation information
    cell_anno_obs = sc_atac.obs.copy()
    cell_anno_obs["part"] = cell_anno_obs["sample"].map(dict(zip(sample_info["sample"], sample_info["part"])))
    cell_anno_obs["tissue_type"] = cell_anno_obs["sample"].map(dict(zip(sample_info["sample"], sample_info["tissue_type"])))
    sc_atac.obs = cell_anno_obs

    for part in part_list:
        sciv.ul.log("GSE184462").info(f"{label}: part = {part}, index: {part_list.index(part)}")
        part_sample_list: list = sample_info[sample_info["part"] == part]["sample"].tolist()
        part_sc_atac_cell_anno = cell_anno_obs[cell_anno_obs["sample"].isin(part_sample_list)]
        part_sc_atac = sc_atac[part_sc_atac_cell_anno.index, :]

        sciv.pp.filter_data(part_sc_atac)
        sciv.fl.save_h5ad(part_sc_atac, os.path.join(result_path, f"{label}_{part}_sc_atac_finish.h5ad"))
        sciv.fl.to_meta(part_sc_atac, os.path.join(data_path, part, "meta"), field="integer")
        # sciv.fl.to_pseudo_fragments(part_sc_atac, export_key=part, output=os.path.join(data_path, part))


if __name__ == '__main__':
    print("run...")

    file = StaticMethod()
    label = "GSE184462"

    # base_path: str = rf"L:\keti\topic\comparison_result\scATAC\{label}"
    # cd /mnt/e/software/JetBrains/JetBrains/PyCharm/PyCharmwp/sciv_reproducibility/GSE184462/scATAC
    # base_path: str = rf"/mnt/l/keti/topic/comparison_result/scATAC/{label}"
    # result_path: str = rf"/mnt/l/keti/scATAC/{label}/data/{label}"

    # cd /public/home/lcq/yuzhengmin/data/keti/project_code/sciv_reproducibility/GSE184462/scATAC
    # base_path: str = rf"/public/home/lcq/yuzhengmin/data/keti/topic/comparison_result/scATAC/{label}"
    # result_path: str = rf"/public/home/lcq/yuzhengmin/data/keti/scATAC/{label}/data/{label}"

    # cd /root/private_data/keti/project_code/sciv_reproducibility/GSE184462/scATAC
    base_path: str = f"/root/private_data/keti/topic/comparison_result/scATAC/{label}"
    data_path: str = f"/root/private_data/keti/scATAC/{label}/data"
    result_path: str = os.path.join(data_path, label)

    file.makedirs(result_path)

    cell_anno = pd.read_table(os.path.join(base_path, f"{label}_metadata.tsv"))

    # sample_file_mapping()

    sample_info = pd.read_excel("./data/sample_info.xlsx")
    sample_info = sample_info[~pd.isna(sample_info["sample"])]

    # merge_sc_atac()
    split_sample()
