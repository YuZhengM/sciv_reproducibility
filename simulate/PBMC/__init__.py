# -*- coding: UTF-8 -*-

import os.path

import numpy as np
import scLift

if __name__ == '__main__':

    # base path
    # noinspection DuplicatedCode
    base_path: str = "/public/home/lcq/rgzn/yuzhengmin/keti"

    # path
    scatac_path: str = f"{base_path}/scATAC"
    topic_path: str = f"{base_path}/topic"

    # path
    save_path = f"{topic_path}/result/GSE139369_ELM_sim/data"
    cache_path = f"{topic_path}/result/GSE139369_ELM_sim/cache_data"
    log_path = f"{topic_path}/result/GSE139369_ELM_sim/log"

    # scATAC-seq data
    sc_atac_file = f"{scatac_path}/GSE139369/simulate/GSE139369_ELM_sim/GSE139369_ELM_sim.h5ad"

    # set cache data path
    scLift.ul.project_cache_path = cache_path

    # set log information
    scLift.ul.is_form_log_file = True
    scLift.ul.log_file_path = log_path

    # read variant information
    variant_base_path: str = f"{topic_path}/comparison_result/sc_variant/variant/GSE139369_ELM_sim/hg19"
    variant_column_map: dict = {0: "chr", 1: "position", 3: "rsId", 4: "pp"}
    variants, trait_info = scLift.fl.read_variants(variant_base_path, column_map=variant_column_map)

    # scATAC
    sc_atac = scLift.fl.read_h5ad(file=sc_atac_file)

    # run resolution
    resolutions = np.array(range(1, 21)) / 10

    for resolution in resolutions:
        # run
        trs = scLift.ml.core(
            adata=sc_atac,
            variants=variants,
            trait_info=trait_info,
            save_path=save_path,
            model_dir=os.path.join(save_path, "poisson_vi"),
            resolution=resolution,
            is_simple=False,
            is_ablation=True,
            is_file_exist_loading=True,
            filename_dict={
                "sc_atac": f"sc_atac_{resolution}.h5ad",
                "da_peaks": f"da_peaks_{resolution}.h5ad",
                "init_score": f"init_score_{resolution}.h5ad",
                "trs": f"trs_{resolution}.h5ad"
            }
        )

        print(trs)
        del trs, resolution

    resolution = 0.5
    # run noise
    noise_rates = np.array(range(1, 20)) / 20

    for noise in noise_rates:

        sc_atac_layer = scLift.fl.read_h5ad(f"{scatac_path}/GSE139369/simulate/GSE139369_ELM_sim/GSE139369_ELM_sim_{noise}.h5ad")

        # run
        trs = scLift.ml.core(
            adata=sc_atac_layer,
            variants=variants,
            trait_info=trait_info,
            save_path=f"{save_path}_{noise}",
            model_dir=os.path.join(f"{save_path}_{noise}", "poisson_vi"),
            resolution=resolution,
            is_simple=False,
            is_ablation=True,
            is_file_exist_loading=True
        )

        print(trs)
        del trs, sc_atac_layer
