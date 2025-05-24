# -*- coding: UTF-8 -*-

import os

import sciv

if __name__ == '__main__':

    # base path
    base_path: str = "/public/home/lcq/rgzn/yuzhengmin/keti"

    # path
    scatac_path: str = f"{base_path}/scATAC"
    topic_path: str = f"{base_path}/topic"

    # path
    save_path = f"{topic_path}/result/coronary_artery_disease/data"
    cache_path = f"{topic_path}/result/coronary_artery_disease/cache_data"
    log_path = f"{topic_path}/result/coronary_artery_disease/log"

    # scATAC-seq data
    sc_atac_path = f"{scatac_path}/GSE175621/data/coronary_artery_disease/coronary_artery_disease_sc_atac_snapATAC2.h5ad"

    # read variant information
    variant_base_path: str = f"{topic_path}/comparison_result/sc_variant/variant/coronary_artery_disease/hg38"
    variant_column_map: dict = {0: "chr", 1: "position", 3: "rsId", 4: "pp"}
    variants, trait_info = sciv.fl.read_variants(variant_base_path, column_map=variant_column_map)

    # set cache data path
    sciv.ul.project_cache_path = cache_path

    # set log information
    sciv.ul.is_form_log_file = True
    sciv.ul.log_file_path = log_path

    # scATAC
    sc_atac = sciv.fl.read_sc_atac(resource=sc_atac_path)
    # Remove unknown cell types, The number of cells increases from 27271 to 27052
    sc_atac = sc_atac[sc_atac.obs["cell_type"] != "unknown", :]

    # run
    trs = sciv.ml.core(
        adata=sc_atac,
        variants=variants,
        trait_info=trait_info,
        model_dir=os.path.join(save_path, "poisson_vi"),
        save_path=save_path,
        is_simple=True,
        is_file_exist_loading=True
    )
    print(trs)
