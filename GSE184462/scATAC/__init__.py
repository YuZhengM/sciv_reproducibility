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
    obs_copy = sc_atac.obs.copy()

    for part in part_list:
        sciv.ul.log("GSE184462").info(f"{label}: part = {part}, index: {part_list.index(part)}")
        part_sample_list: list = sample_info[sample_info["part"] == part]["sample"].tolist()
        part_sc_atac_cell_anno = obs_copy[obs_copy["sample"].isin(part_sample_list)]
        part_sc_atac = sc_atac[part_sc_atac_cell_anno.index, :]

        sciv.pp.filter_data(part_sc_atac)
        sciv.fl.save_h5ad(part_sc_atac, os.path.join(result_path, f"{label}_{part}_sc_atac_finish.h5ad"))
        sciv.fl.to_meta(part_sc_atac, os.path.join(data_path, part, "meta"), field="integer")
        # sciv.fl.to_fragments(part_sc_atac, os.path.join(data_path, part, f"{part}.tsv"))


if __name__ == '__main__':
    print("run...")

    file = StaticMethod()
    label = "GSE184462"

    # base_path: str = rf"L:\keti\topic\comparison_result\scATAC\{label}"
    # cd /mnt/e/software/JetBrains/JetBrains/PyCharm/PyCharmwp/sciv_reproducibility/GSE184462/scATAC
    # base_path: str = rf"/mnt/l/keti/topic/comparison_result/scATAC/{label}"
    # result_path: str = rf"/mnt/l/keti/scATAC/{label}/data/{label}"

    # cd /public/home/lcq/rgzn/yuzhengmin/keti/project_code/sciv_reproducibility/GSE184462/scATAC
    # base_path: str = rf"/public/home/lcq/rgzn/yuzhengmin/keti/topic/comparison_result/scATAC/{label}"
    # result_path: str = rf"/public/home/lcq/rgzn/yuzhengmin/keti/scATAC/{label}/data/{label}"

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
