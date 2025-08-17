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
    file_dict: dict = file.entry_contents_dict(base_path, 1, "gz")

    files: dict = {}

    for sample, filename, part in zip(sample_info["sample"], sample_info["filename"], sample_info["part"]):

        if filename not in file_dict:
            raise FileNotFoundError(filename)

        files.update({sample: file_dict[filename]})

    sciv.pp.merge_sc_atac(
        files=files,
        genome_anno=snap.genome.hg38,
        merge_key=label,
        output_path=result_path
    )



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
    base_path: str = rf"/root/private_data/keti/topic/comparison_result/scATAC/{label}"
    result_path: str = rf"/root/private_data/keti/scATAC/{label}/data/{label}"

    file.makedirs(result_path)

    cell_anno = pd.read_table(os.path.join(base_path, f"{label}_metadata.tsv"))

    barcode_list: list = cell_anno["cellID"].str.split("+", expand=True)[1].tolist()
    cell_anno.insert(2, "barcode", pd.Series(barcode_list))

    sample_file_mapping()

    sample_info = pd.read_excel("./data/sample_info.xlsx")
    sample_info = sample_info[~pd.isna(sample_info["sample"])]

    merge_sc_atac()
