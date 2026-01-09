# -*- coding: UTF-8 -*-

import os.path

import numpy as np
import sciv
from sciv.util import collection


def sciv_core(params: collection, name: str):
    # path
    save_path = f"{topic_path}/result/GSE139369_ELM_sim_{name}/data"
    sciv.ul.project_cache_path = f"{topic_path}/result/GSE139369_ELM_sim_{name}/cache_data"
    sciv.ul.log_file_path = f"{topic_path}/result/GSE139369_ELM_sim_{name}/log"

    for param in params:

        if os.path.exists(f"{save_path}/trs_{name}_{param}.h5ad"):
            continue

        # run
        trs = sciv.ml.core(
            adata=sc_atac,
            variants=variants,
            trait_info=trait_info,
            save_path=save_path,
            model_dir=os.path.join(save_path, f"poisson_vi_{name}_{param}"),
            is_simple=False,
            is_ablation=True,
            is_file_exist_loading=True,
            filename_dict={
                "sc_atac": f"sc_atac_{name}_{param}.h5ad",
                "cc_data": f"cc_data_{name}_{param}.h5ad",
                "da_peaks": f"da_peaks_{name}_{param}.h5ad",
                "atac_overlap": f"atac_overlap_{name}_{param}.h5ad",
                "init_score": f"init_score_{name}_{param}.h5ad",
                "trs": f"trs_{name}_{param}.h5ad"
            },
            **{name: param}
        )

        print(trs)
        del trs, param


if __name__ == '__main__':
    # base path
    # noinspection DuplicatedCode
    base_path: str = "/public/home/lcq/rgzn/yuzhengmin/keti"

    # path
    scatac_path: str = f"{base_path}/scATAC"
    topic_path: str = f"{base_path}/topic"

    # scATAC-seq data
    sc_atac_file = f"{scatac_path}/GSE139369/simulate/GSE139369_ELM_sim/GSE139369_ELM_sim.h5ad"

    # read variant information
    variant_base_path: str = f"{topic_path}/comparison_result/sc_variant/variant/GSE139369_ELM_sim/hg19"
    variant_column_map: dict = {0: "chr", 1: "position", 3: "rsId", 4: "pp"}
    variants, trait_info = sciv.fl.read_variants(variant_base_path, column_map=variant_column_map)

    # scATAC
    sc_atac = sciv.fl.read_h5ad(file=sc_atac_file)

    # run resolution
    max_epochs_array = np.array(range(0, 101, 10))
    max_epochs_array[0] = 1
    sciv_core(max_epochs_array, "max_epochs")

    early_stopping_patience_array = np.array(range(2, 51, 4))
    sciv_core(early_stopping_patience_array, "early_stopping_patience")

    resolution_array = np.array(range(1, 21)) / 10
    sciv_core(resolution_array, "resolution")

    k_array = np.array(range(10, 51, 5))
    sciv_core(k_array, "k")

    or_k_array = np.array(range(0, 31, 5))
    or_k_array[0] = 1
    sciv_core(or_k_array, "or_k")

    weight_array = np.array(range(0, 10)) / 10
    sciv_core(weight_array, "weight")

    epsilon_array = [0.1, 1e-2, 1e-3, 1e-4, 1e-5, 1e-6]
    sciv_core(epsilon_array, "epsilon")

    gamma_array = [0.01, 0.02, 0.03, 0.04, 0.05, 0.06, 0.07, 0.08, 0.09, 0.10, 0.11, 0.12, 0.13, 0.14, 0.15]
    sciv_core(gamma_array, "gamma")
