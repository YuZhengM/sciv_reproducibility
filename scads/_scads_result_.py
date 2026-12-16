# -*- coding: UTF-8 -*-

import os

import numpy as np
import pandas as pd
from anndata import AnnData
import sciv
from tqdm import tqdm


def process_scads(path: str, anno_file: str, anno_file_barcodes_column: str = "barcodes"):
    # get files
    dir_dict: dict = file.entry_dirs_dict(path)
    dir_names: list = dir_dict["name"]
    # Read cell annotation files
    cell_anno = pd.read_csv(anno_file, sep="\t")
    cell_anno.index = cell_anno[anno_file_barcodes_column].astype(str)
    anno_id_list = list(cell_anno.index)
    anno_id_dict: dict = dict(zip(anno_id_list, range(len(anno_id_list))))
    is_batch: bool = len(anno_id_list[0].split("-")) > 1
    trait_dict = {}
    trait_index = 0
    for i in range(len(dir_names)):
        trait_code = dir_names[i]
        result_file = f"{dir_dict[trait_code]}/{trait_code}_scads.txt"
        if trait_code == "test" or not os.path.exists(result_file):
            continue
        trait_dict.update({trait_code: trait_index})
        trait_index += 1
    # Initialize matrix
    scads_score_matrix = np.zeros((cell_anno.shape[0], len(trait_dict)))
    scads_z_score_matrix = np.zeros_like(scads_score_matrix)
    scads_p_value_matrix = np.zeros_like(scads_score_matrix)
    scads_var_cell_matrix = np.zeros_like(scads_score_matrix)
    scads_sig_cells_matrix = np.zeros_like(scads_score_matrix)
    trait_codes: list = []
    # cycle data
    print("Add results to scads")
    for trait_code, i in tqdm(trait_dict.items()):
        result_file = f"{dir_dict[trait_code]}/{trait_code}_scads.txt"
        if trait_code == "test" or not os.path.exists(result_file):
            continue
        trait_codes.append(trait_code)
        trait_content = pd.read_table(result_file, sep="\t", header=0)
        if not is_batch:
            trait_content["barcodes"] = trait_content["barcodes"].str.split("-", expand=True)[0]
        trait_content = trait_content[trait_content["barcodes"].isin(anno_id_dict)]
        # Get index
        barcodes = trait_content["barcodes"]
        index_list = []
        for barcode in barcodes:
            index_list.append(anno_id_dict[barcode])
        # add value
        scads_score_matrix[index_list, i] = trait_content["score"].values
        scads_z_score_matrix[index_list, i] = trait_content["z_score"].values
        scads_p_value_matrix[index_list, i] = trait_content["p_value"].values
        scads_var_cell_matrix[index_list, i] = trait_content["var_cell"].values
        scads_sig_cells_matrix[index_list, i] = trait_content["sig_cells"].values
    # Generate trait information
    traits = pd.DataFrame(trait_codes, columns=["id"])
    traits.index = traits["id"].astype(str)
    # result data
    adata = AnnData(sciv.ul.to_sparse(scads_score_matrix), obs=cell_anno, var=traits)
    adata.layers["z_score"] = sciv.ul.to_sparse(scads_z_score_matrix)
    adata.layers["p_value"] = sciv.ul.to_sparse(scads_p_value_matrix)
    adata.layers["var_cell"] = sciv.ul.to_sparse(scads_var_cell_matrix)
    adata.layers["sig_cells"] = sciv.ul.to_sparse(scads_sig_cells_matrix)
    return adata


if __name__ == '__main__':
    print("run..")

    file = sciv.ul.file_method()

    base_path: str = "/public/home/lcq/yuzhengmin/data/keti"

    # simulate/PBMC/journal/cell_type6
    trs = process_scads(
        path=f"{base_path}/topic/comparison_result/scads/result/GSE139369_ELM_sim_6",
        anno_file=f"{base_path}/scATAC/GSE139369/simulate_6/noise_0/GSE139369_ELM_sim/meta/annotation.txt"
    )
    print(trs)
    sciv.fl.save_h5ad(trs, f"{base_path}/topic/comparison_result/scads/result/GSE139369_ELM_sim_6_scads_0.h5ad")
