# -*- coding: UTF-8 -*-

import os

import sciv

if __name__ == '__main__':

    # base path
    base_path: str = "/public/home/lcq/yuzhengmin/data/keti"
    # base_path: str = "/work/home/ac1dyrvmyl/keti"
    # base_path: str = "/public/home/ac1dyrvmyl/keti"

    # path
    scatac_path: str = f"{base_path}/scATAC"
    topic_path: str = f"{base_path}/topic"

    # path
    save_path = f"{topic_path}/result/GSE238242/data"

    # fine-mapping result data
    variant_pkl_file = os.path.join(f"{base_path}/database/sc_variant/variant/fine_mapping_result_hg38.pkl")
    variants, trait_info = sciv.fl.read_pkl(variant_pkl_file)

    # scATAC-seq data
    sc_atac_path = f"{scatac_path}/GSE238242/data/GSE238242/GSE238242_sc_atac_counts_raw.h5ad"
    sc_atac = sciv.fl.read_sc_atac(resource=sc_atac_path)

    # run
    trs = sciv.ml.trs(
        adata=sc_atac,
        variants=variants,
        trait_info=trait_info,
        model_dir=os.path.join(save_path, "poisson_vi"),
        save_path=save_path,
        is_simple=True,
        is_file_exist_loading=True
    )
    print(trs)

    # run
    trs_ct01 = sciv.ml.trs(
        adata=sc_atac,
        variants=variants,
        trait_info=trait_info,
        model_dir=os.path.join(save_path, "poisson_vi"),
        save_path=save_path,
        credible_threshold=0.1,
        filename_dict={
            "trs": "trs_credible_threshold_0.1.h5ad"
        },
        is_simple=True,
        is_file_exist_loading=True
    )
    print(trs_ct01)

    # run
    trs_ct02 = sciv.ml.trs(
        adata=sc_atac,
        variants=variants,
        trait_info=trait_info,
        model_dir=os.path.join(save_path, "poisson_vi"),
        save_path=save_path,
        credible_threshold=0.2,
        filename_dict={
            "trs": "trs_credible_threshold_0.2.h5ad"
        },
        is_simple=True,
        is_file_exist_loading=True
    )
    print(trs_ct02)

    # run
    trs_ct1 = sciv.ml.trs(
        adata=sc_atac,
        variants=variants,
        trait_info=trait_info,
        model_dir=os.path.join(save_path, "poisson_vi"),
        save_path=save_path,
        credible_threshold=1,
        filename_dict={
            "trs": "trs_credible_threshold_1.h5ad"
        },
        is_simple=True,
        is_file_exist_loading=True
    )
    print(trs_ct1)
