# -*- coding: UTF-8 -*-

import os.path

import sciv

if __name__ == '__main__':

    # base path
    base_path: str = "/public/home/lcq/rgzn/yuzhengmin/keti"

    # path
    database_path: str = f"{base_path}/database"
    scatac_path: str = f"{base_path}/scATAC"
    topic_path: str = f"{base_path}/topic"

    # path
    save_path = "/path/result/data"

    # scATAC-seq data
    sc_atac_file = "/path/scATAC/sc_atac.h5ad"

    # read variant information
    variants, trait_info = sciv.fl.read_pkl("/path/variant/fine_mapping_result_hg19.pkl")

    trait_code_list: list = [
        "CAUSALdb_ACRTCAC_GD01747_10240",
        "CAUSALdb_ACRTCCRTC_GD01748_853",
        "CAUSALdb_ARCRTCAC_GD01759_9834",
        "CAUSALdb_ARCRTCCRTC_GD01760_8961",
        "CAUSALdb_ARCRTCCTC_GD01761_9154",
        "CAUSALdb_ASCRTCAC_GD01712_5390"
    ]

    relation_variants = {trait_code: variants[trait_code] for trait_code in trait_code_list}
    relation_trait_info = trait_info[trait_info["id"].isin(trait_code_list)]
    del variants, trait_info

    # scATAC
    sc_atac = sciv.fl.read_h5ad(file=sc_atac_file)

    # run
    trs = sciv.ml.core(
        adata=sc_atac,
        variants=relation_variants,
        trait_info=relation_trait_info,
        save_path=save_path,
        model_dir=os.path.join(save_path, "poisson_vi"),
        is_simple=False,
        is_ablation=True,
        is_save_random_walk_model=True,
        is_file_exist_loading=True
    )

    print(trs)
