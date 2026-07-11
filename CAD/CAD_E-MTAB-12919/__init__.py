# -*- coding: UTF-8 -*-

import os

import sciv

if __name__ == '__main__':

    # base path
    # base_path: str = "/public/home/lcq/rgzn/yuzhengmin/keti"
    base_path: str = "/work/home/ac1dyrvmyl/keti"
    # base_path: str = "/public/home/ac1dyrvmyl/keti"

    # path
    scatac_path: str = f"{base_path}/scATAC"
    topic_path: str = f"{base_path}/topic"

    # path
    save_path = f"{topic_path}/result/E-MTAB-12919/data"

    # read variant information
    variant_base_path: str = f"{topic_path}/comparison_result/sc_variant/variant/E-MTAB-12919/hg38"
    variant_column_map: dict = {0: "chr", 1: "position", 3: "rsId", 4: "pp"}
    variants, trait_info = sciv.fl.read_variants(variant_base_path, column_map=variant_column_map)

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
