# -*- coding: UTF-8 -*-

import os

import pandas as pd
import sciv

if __name__ == '__main__':

    # base path
    # noinspection DuplicatedCode
    base_path: str = "/public/home/lcq/rgzn/yuzhengmin/keti"

    # path
    scatac_path: str = f"{base_path}/scATAC"
    topic_path: str = f"{base_path}/topic"

    # path
    save_path = f"{topic_path}/result/TCGA/data"
    cache_path = f"{topic_path}/result/TCGA/cache_data"
    log_path = f"{topic_path}/result/TCGA/log"

    # set cache data path
    sciv.ul.project_cache_path = cache_path

    # set log information
    sciv.ul.is_form_log_file = True
    sciv.ul.log_file_path = log_path

    # fine mapping result data
    variant_pkl_file = os.path.join(f"{base_path}/database/sc_variant/variant/fine_mapping_result_hg38.pkl")
    variants, trait_info = sciv.fl.read_pkl(variant_pkl_file)

    cell_anno = pd.read_table(f"{scatac_path}/TCGA/tcga_metadata.txt", low_memory=False)

    cancer_type_list: list = cell_anno["cancer_type"].unique().tolist()

    for cancer_type in cancer_type_list:
        sciv.ul.log("TCGA").info(f"Cancer_type: {cancer_type}")

        # scATAC-seq data
        sc_atac_file = f"{scatac_path}/TCGA/data/TCGA/TCGA_{cancer_type}_sc_atac_finish.h5ad"

        # scATAC
        sc_atac = sciv.fl.read_h5ad(file=sc_atac_file)

        cancer_type_save_path = os.path.join(save_path, cancer_type)

        # run
        trs = sciv.ml.core(
            adata=sc_atac,
            variants=variants,
            trait_info=trait_info,
            cell_rate=0.01,
            model_dir=os.path.join(cancer_type_save_path, "poisson_vi"),
            save_path=cancer_type_save_path,
            single_chunk_size=5000,
            block_size=5000,
            is_file_exist_loading=True
        )

        print(trs)

        del trs
