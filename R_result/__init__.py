# -*- coding: UTF-8 -*-

import numpy as np
import pandas as pd
from anndata import AnnData
import sciv
from tqdm import tqdm
from yzm_file import StaticMethod


def process_scavenge(path: str, anno_file: str, anno_file_barcodes_column: str = "barcodes"):
    # get files
    file_dict: dict = file.entry_contents_dict(path, 1, ".txt")
    filenames: list = file_dict["name"]
    # Read cell annotation files
    cell_anno = pd.read_csv(anno_file, sep="\t")
    cell_anno.index = cell_anno[anno_file_barcodes_column].astype(str)
    anno_id_list = list(cell_anno.index)
    anno_id_dict: dict = dict(zip(anno_id_list, range(len(anno_id_list))))
    is_batch: bool = len(anno_id_list[0].split("-")) > 1
    # Initialize matrix
    scavenge_matrix = np.zeros((cell_anno.shape[0], len(filenames)))
    gchromvar_matrix = np.zeros((cell_anno.shape[0], len(filenames)))
    scavenge_seed_cell_matrix = np.zeros((cell_anno.shape[0], len(filenames)))
    scavenge_enrichment_matrix = np.zeros((cell_anno.shape[0], len(filenames)))
    trait_codes: list = []
    # cycle data
    print("Add results to g-chromVAR/SCAVENGE")
    for i in tqdm(range(len(filenames))):
        filename = filenames[i]
        trait_file: str = filename.split("__")[2]
        trait_code: str = trait_file.split(".")[0]
        # Add traits
        trait_codes.append(trait_code)
        trait_content = pd.read_table(file_dict[filename], sep="\t", header=0)
        if not is_batch:
            trait_content["barcodes"] = trait_content["barcodes"].str.split("-", expand=True)[0]
        trait_content = trait_content[trait_content["barcodes"].isin(anno_id_dict)]
        # Get index
        barcodes = trait_content["barcodes"]
        index_list = []
        for barcode in barcodes:
            index_list.append(anno_id_dict[barcode])
        # add value
        scavenge_matrix[index_list, i] = trait_content["TRS"].values
        gchromvar_matrix[index_list, i] = trait_content["z_score"].values
        scavenge_seed_cell_matrix[index_list, i] = trait_content["seed_idx"].values
        scavenge_enrichment_matrix[index_list, i] = trait_content["true_cell_top_idx"].values
    # Generate trait information
    traits = pd.DataFrame(trait_codes, columns=["id"])
    traits.index = traits["id"].astype(str)
    # result data
    adata = AnnData(sciv.ul.to_sparse(scavenge_matrix), obs=cell_anno, var=traits)
    adata.layers["gchromvar"] = sciv.ul.to_sparse(gchromvar_matrix)
    adata.layers["scavenge_seed_cell"] = sciv.ul.to_sparse(scavenge_seed_cell_matrix)
    adata.layers["scavenge_enrichment"] = sciv.ul.to_sparse(scavenge_enrichment_matrix)
    return adata


if __name__ == '__main__':
    print("run..")

    file = StaticMethod()

    base_path: str = "/public/home/lcq/rgzn/yuzhengmin/keti"

    # simulate/PBMC/journal/cell_type4
    trs = process_scavenge(
        f"{base_path}/topic/comparison_result/sc_variant/result/GSE139369_ELM_sim",
        f"{base_path}/scATAC/GSE139369/simulate/GSE139369_ELM_sim/meta/annotation.txt"
    )
    print(trs)
    sciv.fl.save_h5ad(trs, f"{base_path}/topic/comparison_result/sc_variant/scATAC/GSE139369_ELM_sim/GSE139369_ELM_sim_trs.h5ad")

    noise_rates = np.array(range(1, 20)) / 20

    # simulated, robustness
    for noise in noise_rates:
        trs = process_scavenge(
            f"{base_path}/topic/comparison_result/sc_variant/result/GSE139369_ELM_sim_{noise}",
            f"{base_path}/scATAC/GSE139369/simulate/GSE139369_ELM_sim/meta_{noise}/annotation.txt"
        )
        print(trs)
        sciv.fl.save_h5ad(trs, f"{base_path}/topic/comparison_result/sc_variant/scATAC/GSE139369_ELM_sim_{noise}/GSE139369_ELM_sim_trs_{noise}.h5ad")

    # simulate/PBMC/graduation
    trs = process_scavenge(
        f"{base_path}/topic/comparison_result/sc_variant/result/GSE139369_ELM_sim_graduation",
        f"{base_path}/scATAC/GSE139369/simulate/GSE139369_ELM_sim/meta/annotation.txt"
    )
    print(trs)
    sciv.fl.save_h5ad(trs, f"{base_path}/topic/comparison_result/sc_variant/scATAC/GSE139369_ELM_sim_graduation/GSE139369_ELM_sim_graduation_trs.h5ad")

    # simulate/PBMC/journal/cell_type6
    trs = process_scavenge(
        f"{base_path}/topic/comparison_result/sc_variant/result/GSE139369_ELM_sim_6",
        f"{base_path}/scATAC/GSE139369/simulate_6/GSE139369_ELM_sim/meta/annotation.txt"
    )
    print(trs)
    sciv.fl.save_h5ad(trs, f"{base_path}/topic/comparison_result/sc_variant/scATAC/GSE139369_ELM_sim_6/GSE139369_ELM_sim_6_trs.h5ad")

    noise_rates = np.array(range(1, 20)) / 20

    # simulated, robustness
    for noise in noise_rates:
        trs = process_scavenge(
            f"{base_path}/topic/comparison_result/sc_variant/result/GSE139369_ELM_sim_6_{noise}",
            f"{base_path}/scATAC/GSE139369/simulate_6/GSE139369_ELM_sim/meta_{noise}/annotation.txt"
        )
        print(trs)
        sciv.fl.save_h5ad(trs, f"{base_path}/topic/comparison_result/sc_variant/scATAC/GSE139369_ELM_sim_6_{noise}/GSE139369_ELM_sim_6_trs_{noise}.h5ad")

    # PBMC/graduation
    trs = process_scavenge(
        f"{base_path}/topic/comparison_result/sc_variant/result/GSE139369_graduation",
        f"{base_path}/scATAC/GSE139369/data/GSE139369/GSE139369_cell_anno_stdn.txt",
        "f_barcodes"
    )
    print(trs)
    sciv.fl.save_h5ad(trs, f"{base_path}/topic/comparison_result/sc_variant/scATAC/GSE139369_graduation/GSE139369_graduation_trs.h5ad")

    # PBMC/journal
    trs = process_scavenge(
        f"{base_path}/topic/comparison_result/sc_variant/result/GSE139369",
        f"{base_path}/scATAC/GSE139369/data/GSE139369/GSE139369_cell_anno_stdn.txt",
        "f_barcodes"
    )
    print(trs)
    sciv.fl.save_h5ad(trs, f"{base_path}/topic/comparison_result/sc_variant/scATAC/GSE139369/GSE139369_trs.h5ad")

    # TME
    trs = process_scavenge(
        f"{base_path}/topic/comparison_result/sc_variant/result/GSE129785_TME",
        f"{base_path}/scATAC/GSE129785/data/GSE129785_TME/GSE129785_TME_cell_anno_stdn.txt",
        "barcodes"
    )
    print(trs)
    sciv.fl.save_h5ad(trs, f"{base_path}/topic/comparison_result/sc_variant/scATAC/GSE129785_TME/GSE129785_TME_trs.h5ad")

    # alzheimer_GSE174367
    trs = process_scavenge(
        f"{base_path}/topic/comparison_result/sc_variant/result/GSE174367_alzheimer",
        f"{base_path}/scATAC/GSE174367/data/GSE174367_AD/annotation_stdn.txt",
        "barcodes"
    )
    print(trs)
    sciv.fl.save_h5ad(trs, f"{base_path}/topic/comparison_result/sc_variant/scATAC/GSE174367_alzheimer/GSE174367_alzheimer_trs.h5ad")

    # coronary_artery_disease
    trs = process_scavenge(
        f"{base_path}/topic/comparison_result/sc_variant/result/coronary_artery_disease",
        f"{base_path}/scATAC/GSE175621/data/coronary_artery_disease/coronary_artery_disease_cell_anno_stdn.txt",
        "f_barcodes"
    )
    print(trs)
    sciv.fl.save_h5ad(trs, f"{base_path}/topic/comparison_result/sc_variant/scATAC/coronary_artery_disease/coronary_artery_disease_trs.h5ad")
