# -*- coding: UTF-8 -*-

import os

import scLift

if __name__ == '__main__':

    # base path
    base_path: str = "/public/home/lcq/rgzn/yuzhengmin/keti"

    # path
    scatac_path: str = f"{base_path}/scATAC"
    topic_path: str = f"{base_path}/topic"

    # path
    save_path = f"{topic_path}/result/GSE147672_alzheimer/data"
    cache_path = f"{topic_path}/result/GSE147672_alzheimer/cache_data"
    log_path = f"{topic_path}/result/GSE147672_alzheimer/log"

    # scATAC-seq data
    sc_atac_path = f"{scatac_path}/GSE174367/data/GSE174367_AD/GSE174367_AD_finish.h5ad"

    # set cache data path
    scLift.ul.project_cache_path = cache_path

    # set log information
    scLift.ul.is_form_log_file = True
    scLift.ul.log_file_path = log_path

    # read variant information
    variant_base_path: str = f"{topic_path}/comparison_result/sc_variant/variant/GSE174367_alzheimer/hg38"
    variant_column_map: dict = {0: "chr", 1: "position", 3: "rsId", 4: "pp"}
    variants, trait_info = scLift.fl.read_variants(variant_base_path, column_map=variant_column_map)

    # scATAC
    sc_atac = scLift.fl.read_sc_atac(resource=sc_atac_path)

    # run
    trs = scLift.ml.core(
        adata=sc_atac,
        variants=variants,
        trait_info=trait_info,
        model_dir=os.path.join(save_path, "poisson_vi"),
        save_path=save_path,
        is_simple=True,
        is_file_exist_loading=True,
        block_size=10000
    )
    print(trs)
