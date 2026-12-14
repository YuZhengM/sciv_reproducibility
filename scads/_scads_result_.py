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

    set().difference(['CAUSALdb_LC_GD01044_12036', 'CAUSALdb_COCTC_GD01484_5571', 'CAUSALdb_COCCTC_GD01447_7880',
                      'CAUSALdb_COCTC_GD01453_8282', 'CAUSALdb_LPOL_GD01121_11402', 'CAUSALdb_WBCC_GD01077_13143',
                      'CAUSALdb_COCCTC_GD01446_7283', 'CAUSALdb_EC_GD01135_13655', 'CAUSALdb_COCCTC_GD01412_10909',
                      'CAUSALdb_CONCTC_GD01531_1400', 'CAUSALdb_HOCMCTC_GD01462_5758', 'CAUSALdb_RBCC_GD01040_4276',
                      'CAUSALdb_COCTC_GD01498_4452', 'CAUSALdb_COCCTC_GD01513_8894', 'CAUSALdb_COCCTC_GD01480_8574',
                      'CAUSALdb_COCRCTC_GD01476_2432', 'CAUSALdb_COCMCTC_GD01530_8698', 'CAUSALdb_COCCTC_GD01392_1844',
                      'CAUSALdb_WBCC_MR16913_13741', 'CAUSALdb_LP_FG01816_12426', 'CAUSALdb_RBCC_GD01041_13033',
                      'CAUSALdb_RBCDW_GD01107_10939', 'CAUSALdb_MC_GD01067_12425', 'CAUSALdb_RCDW_GCST90029001_10974',
                      'CAUSALdb_MC_GD01021_8786', 'CAUSALdb_MC_GD01068_12065', 'CAUSALdb_MP_FG01817_13175',
                      'CAUSALdb_COCTC_GD01908_5262', 'CAUSALdb_COEMCTC_GD01532_8422',
                      'CAUSALdb_RBCC_GCST90029002_11911', 'CAUSALdb_LC_GD01120_13280', 'CAUSALdb_MC_GD01125_10836',
                      'CAUSALdb_RBCEC_FG01798_13809', 'CAUSALdb_RCDW_GD01071_3550', 'CAUSALdb_COCRCTC_GD01444_467',
                      'CAUSALdb_LC_GD01045_11043', 'CAUSALdb_MPOL_GD01126_13713', 'CAUSALdb_RBCEDW_FG01805_13815',
                      'CAUSALdb_MC_GD01019_12481', 'CAUSALdb_MC_FG01811_13124', 'CAUSALdb_COCRCTC_GD01534_6926',
                      'CAUSALdb_LC_FG01810_13092', 'CAUSALdb_CONCTC_GD01640_606'
                      ])
