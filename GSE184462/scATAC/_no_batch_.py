# -*- coding: UTF-8 -*-

import os

import sciv
import pandas as pd
import snapatac2 as snap
from yzm_file import StaticMethod

if __name__ == '__main__':

    file = StaticMethod()
    label = "GSE184462"

    # cd /root/private_data/keti/project_code/sciv_reproducibility/GSE184462/scATAC
    base_path: str = f"/root/private_data/keti/topic/comparison_result/scATAC/{label}"
    data_path: str = f"/root/private_data/keti/scATAC/{label}/data"
    result_path: str = os.path.join(data_path, label)

    file.makedirs(result_path)

    cell_anno = pd.read_table(os.path.join(base_path, f"{label}_metadata.tsv"))

    # sample_file_mapping()

    sample_info = pd.read_excel("./data/sample_info.xlsx")
    sample_info = sample_info[~pd.isna(sample_info["sample"])]

    file_dict: dict = file.entry_contents_dict(base_path, 1, "gz")

    files: dict = {}

    for sample, filename, part in zip(sample_info["sample"], sample_info["filename"], sample_info["part"]):

        if filename not in file_dict:
            raise FileNotFoundError(filename)

        files.update({sample: file_dict[filename]})

    # file path
    file_list: list = list(files.values())

    cell_anno = pd.read_table(os.path.join(base_path, f"{label}_metadata.tsv"))
    output_filenames: list = [os.path.join(base_path, key + ".h5ad") for key in list(files.keys())]

    h5ad_file: str = os.path.join(base_path, f"{label}_SnapATAC2.h5ad")

    data = snap.pp.import_data(
        file_list,
        chrom_sizes=snap.genome.hg38,
        file=output_filenames,
        min_num_fragments=200,
        sorted_by_barcode=False
    )

    snap.metrics.tsse(data, snap.genome.hg38)
    snap.pp.filter_cells(data, min_tsse=5)

    snap.pp.add_tile_matrix(data, bin_size=500)

    snap.pp.select_features(data, n_features=feature_count)
    snap.pp.scrublet(data, features=features)
    snap.pp.filter_doublets(data)

    data = snap.AnnDataSet(adatas=adata_list, filename=merge_filename)
