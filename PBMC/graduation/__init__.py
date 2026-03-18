# -*- coding: UTF-8 -*-

import os

import sciv # version: 0.0.111

if __name__ == '__main__':

    # base path
    # noinspection DuplicatedCode
    base_path: str = "/public/home/lcq/rgzn/yuzhengmin/keti"

    # path
    scatac_path: str = f"{base_path}/scATAC"
    topic_path: str = f"{base_path}/topic"

    # path
    save_path = f"{topic_path}/result/GSE139369_graduation/data"
    cache_path = f"{topic_path}/result/GSE139369_graduation/cache_data"
    log_path = f"{topic_path}/result/GSE139369_graduation/log"

    # scATAC-seq data
    sc_atac_file = f"{scatac_path}/GSE139369/data/GSE139369/GSE139369_sc_atac_snapATAC2.h5ad"

    # set cache data path
    sciv.ul.project_cache_path = cache_path

    # set log information
    sciv.ul.is_form_log_file = True
    sciv.ul.log_file_path = log_path

    # read variant information
    variant_base_path: str = f"{topic_path}/comparison_result/sc_variant/variant/GSE139369_graduation/hg19"
    variant_column_map: dict = {0: "chr", 1: "position", 3: "rsId", 4: "pp"}
    variants, trait_info = sciv.fl.read_variants(variant_base_path, column_map=variant_column_map)

    # scATAC
    sc_atac = sciv.fl.read_h5ad(file=sc_atac_file)

    # run
    trs = sciv.ml.core(
        adata=sc_atac,
        variants=variants,
        trait_info=trait_info,
        save_path=save_path,
        model_dir=os.path.join(save_path, "poisson_vi"),
        k=30,
        or_k=1,
        weight=0.1,
        kernel="laplacian",
        is_file_exist_loading=True
    )

    print(trs)
