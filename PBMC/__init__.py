# -*- coding: UTF-8 -*-

import os

import scLift

if __name__ == '__main__':

    # base path
    # noinspection DuplicatedCode
    base_path: str = "/public/home/lcq/rgzn/yuzhengmin/keti"

    # path
    scatac_path: str = f"{base_path}/scATAC"
    topic_path: str = f"{base_path}/topic"

    # path
    save_path = f"{topic_path}/result/GSE139369/data"
    cache_path = f"{topic_path}/result/GSE139369/cache_data"
    log_path = f"{topic_path}/result/GSE139369/log"

    # scATAC-seq data
    sc_atac_file = f"{scatac_path}/GSE139369/data/GSE139369/GSE139369_sc_atac_snapATAC2.h5ad"

    # set cache data path
    scLift.ul.project_cache_path = cache_path

    # set log information
    scLift.ul.is_form_log_file = True
    scLift.ul.log_file_path = log_path

    # read variant information
    variant_base_path: str = f"{topic_path}/comparison_result/sc_variant/variant/GSE139369/hg19"
    variant_column_map: dict = {0: "chr", 1: "position", 3: "rsId", 4: "pp"}
    variants, trait_info = scLift.fl.read_variants(variant_base_path, column_map=variant_column_map)

    # scATAC
    sc_atac = scLift.fl.read_h5ad(file=sc_atac_file)

    # run
    trs = scLift.ml.core(
        adata=sc_atac,
        variants=variants,
        trait_info=trait_info,
        model_dir=os.path.join(save_path, "poisson_vi"),
        save_path=save_path,
        single_chunk_size=600,
        is_simple=True,
        is_file_exist_loading=True
    )

    print(trs)
