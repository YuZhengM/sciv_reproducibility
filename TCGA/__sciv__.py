# -*- coding: UTF-8 -*-

import os

import sciv

if __name__ == '__main__':
    # base path
    # noinspection DuplicatedCode
    base_path: str = "/work/home/ac1dyrvmyl/keti"

    # path
    scatac_path: str = f"{base_path}/scATAC"
    topic_path: str = f"{base_path}/topic"

    # path
    save_path = f"{topic_path}/result_min2/TCGA/data"
    cache_path = f"{topic_path}/result_min2/TCGA/cache_data"
    log_path = f"{topic_path}/result_min2/TCGA/log"

    # scATAC-seq data
    sc_atac_file = f"{scatac_path}/TCGA/data/TCGA/TCGA_sc_atac_snapATAC2.h5ad"

    # set cache data path
    sciv.ul.project_cache_path = cache_path

    # set log information
    sciv.ul.is_form_log_file = True
    sciv.ul.log_file_path = log_path

    # fine-mapping result data
    variant_pkl_file = os.path.join(f"{base_path}/database/sc_variant/variant/fine_mapping_result_hg38.pkl")
    variants, trait_info = sciv.fl.read_pkl(variant_pkl_file)

    # scATAC
    sc_atac = sciv.fl.read_h5ad(file=sc_atac_file)

    # # run
    # trs = sciv.ml.core(
    #     adata=sc_atac,
    #     variants=variants,
    #     trait_info=trait_info,
    #     model_dir=os.path.join(save_path, "poisson_vi"),
    #     save_path=save_path,
    #     max_epochs=500,
    #     batch_size=128,
    #     early_stopping=True,
    #     early_stopping_patience=50,
    #     single_chunk_size=500,
    #     is_simple=True,
    #     is_file_exist_loading=True
    # )
    #
    # # run
    # trs = sciv.ml.core(
    #     adata=sc_atac,
    #     variants=variants,
    #     trait_info=trait_info,
    #     model_dir=os.path.join(save_path, "poisson_vi"),
    #     save_path=save_path,
    #     # cell_rate=0.0025,
    #     cell_rate=0.005,
    #     max_epochs=5,
    #     batch_size=32,
    #     early_stopping=True,
    #     early_stopping_patience=2,
    #     single_chunk_size=500,
    #     is_simple=True,
    #     is_file_exist_loading=True
    # )
    #
    # # run
    # trs = sciv.ml.core(
    #     adata=sc_atac,
    #     variants=variants,
    #     trait_info=trait_info,
    #     model_dir=os.path.join(save_path, "poisson_vi"),
    #     save_path=save_path,
    #     single_chunk_size=10,
    #     # cell_rate=0.0025,
    #     cell_rate=0.02,
    #     max_epochs=3,
    #     batch_size=32,
    #     early_stopping=True,
    #     early_stopping_patience=2,
    #     is_simple=True,
    #     is_file_exist_loading=True
    # )

    # run
    trs = sciv.ml.core(
        adata=sc_atac,
        variants=variants,
        trait_info=trait_info,
        model_dir=os.path.join(save_path, "poisson_vi"),
        save_path=save_path,
        cell_rate=0.01,
        resolution=0.2,
        max_epochs=100,
        early_stopping=True,
        early_stopping_patience=2,
        is_simple=True,
        is_file_exist_loading=True,
        batch_size=10000
    )

    print(trs)
