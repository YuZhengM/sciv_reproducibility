# -*- coding: UTF-8 -*-

import os.path

import numpy as np
import sciv

if __name__ == '__main__':

    # base path
    # noinspection DuplicatedCode
    # base_path: str = "/public/home/lcq/rgzn/yuzhengmin/keti"
    # base_path: str = "/public/home/ac1dyrvmyl/keti"
    base_path: str = "/work/home/ac1dyrvmyl/keti"

    # path
    scatac_path: str = f"{base_path}/scATAC"
    topic_path: str = f"{base_path}/topic"

    # read variant information
    variant_base_path: str = f"{topic_path}/comparison_result/sc_variant/variant/GSE139369_ELM_sim_6_0/hg19"
    variant_column_map: dict = {0: "chr", 1: "position", 3: "rsId", 4: "pp"}
    variants, trait_info = sciv.fl.read_variants(variant_base_path, column_map=variant_column_map)

    # run noise
    noise_rates = np.array(range(0, 10)) / 10

    for noise in noise_rates:
        noise = "0" if noise == 0.0 else str(noise)

        # path
        save_path = f"{topic_path}/result/GSE139369_ELM_sim_6/noise_{noise}/data"

        # scATAC-seq data
        sc_atac_file = f"{scatac_path}/GSE139369/simulate_6/noise_{noise}/GSE139369_ELM_sim/GSE139369_ELM_sim.h5ad"
        sc_atac = sciv.fl.read_h5ad(file=sc_atac_file)

        # run
        trs = sciv.ml.core(
            adata=sc_atac,
            variants=variants,
            trait_info=trait_info,
            save_path=save_path,
            model_dir=os.path.join(save_path, "poisson_vi"),
            is_simple=False,
            is_ablation=True,
            is_file_exist_loading=True
        )

        print(trs)
        del trs, sc_atac
