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
    save_path = f"{topic_path}/result/E-MTAB-12919/data"

    # fine-mapping result data
    variant_pkl_file = os.path.join(f"{base_path}/database/sc_variant/variant/fine_mapping_result_hg38.pkl")
    variants, trait_info = sciv.fl.read_pkl(variant_pkl_file)

    # scATAC-seq data
    sc_atac_path = f"{scatac_path}/E-MTAB-12919/data/E-MTAB-12919/E-MTAB-12919_sc_atac.h5ad"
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
