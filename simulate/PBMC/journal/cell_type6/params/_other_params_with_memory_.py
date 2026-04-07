# -*- coding: UTF-8 -*-

import os.path
from typing import Union

import numpy as np
import sciv
from sciv.util import collection, track_with_memory, number


@track_with_memory(10)
def _run_core_(param: Union[str, number], name: str, save_path: str) -> None:
    # run
    trs = sciv.ml.core(
        adata=sc_atac,
        variants=variants,
        trait_info=trait_info,
        save_path=save_path,
        model_dir=os.path.join(save_path, f"poisson_vi_{name}_{param}"),
        is_file_exist_loading=True,
        filename_dict={
            "sc_atac": f"sc_atac_{name}_{param}.h5ad",
            "da_peaks": f"da_peaks_{name}_{param}.h5ad",
            "atac_overlap": f"atac_overlap_{name}_{param}.h5ad",
            "cc_data": f"cc_data_{name}_{param}.h5ad",
            "init_score": f"init_score_{name}_{param}.h5ad",
            "trs": f"trs_{name}_{param}.h5ad"
        },
        **{name: param}
    )

    print(trs)


def sciv_core(params: collection, name: str):
    # path
    save_path = f"{topic_path}/result/GSE139369_ELM_sim_6_{name}_time_memory/data"

    time_memory_dict = {}

    for param in params:

        output_file = f"{save_path}/trs_{name}_{param}.pkl"

        if os.path.exists(output_file):
            print(f"File already exists, skipping: {output_file}")
            trs_result = sciv.fl.read_pkl(output_file)
        else:
            # noinspection PyNoneFunctionAssignment
            trs_result = _run_core_(param, name, save_path)
            sciv.fl.save_pkl(trs_result, output_file)

        time_memory_dict.update({f"{name}_{param}": trs_result})

    sciv.fl.save_pkl(time_memory_dict, os.path.join(save_path, f"trs_{name}_time_memory.pkl"))


if __name__ == '__main__':
    # base path
    # noinspection DuplicatedCode
    # base_path: str = "/public/home/lcq/rgzn/yuzhengmin/keti"
    base_path: str = "/public/home/ac1dyrvmyl/keti"

    # path
    scatac_path: str = f"{base_path}/scATAC"
    topic_path: str = f"{base_path}/topic"

    # scATAC-seq data
    sc_atac_file = f"{scatac_path}/GSE139369/simulate_6/GSE139369_ELM_sim/GSE139369_ELM_sim.h5ad"

    # read variant information
    variant_base_path: str = f"{topic_path}/comparison_result/sc_variant/variant/GSE139369_ELM_sim_6/hg19"
    variant_column_map: dict = {0: "chr", 1: "position", 3: "rsId", 4: "pp"}
    variants, trait_info = sciv.fl.read_variants(variant_base_path, column_map=variant_column_map)

    # scATAC
    sc_atac = sciv.fl.read_h5ad(file=sc_atac_file)

    # run resolution
    max_epochs_array = np.array(range(0, 1001, 25)).astype(int)
    max_epochs_array[0] = 1
    sciv_core(max_epochs_array, "max_epochs")

    early_stopping_patience_array = np.array(range(0, 101, 5)).astype(int)
    early_stopping_patience_array[0] = 2
    sciv_core(early_stopping_patience_array, "early_stopping_patience")

    lr_array = [1e-2, 1e-3, 1e-4, 1e-5, 1e-6]
    sciv_core(lr_array, "lr")

    resolution_array = np.array(range(1, 21)) / 10
    sciv_core(resolution_array, "resolution")

    kernel_array = ["laplacian", "gaussian"]
    sciv_core(kernel_array, "kernel")

    local_k_array = np.array(range(5, 31, 5)).astype(int)
    sciv_core(local_k_array, "local_k")

    diff_peak_value_array = ['emp_effect', 'bayes_factor', 'emp_prob1', 'all']
    sciv_core(diff_peak_value_array, "diff_peak_value")

    epsilon_array = [0.1, 1e-2, 1e-3, 1e-4, 1e-5, 1e-6]
    sciv_core(epsilon_array, "epsilon")

    gamma_array = [0, 0.01, 0.02, 0.03, 0.04, 0.05, 0.06, 0.07, 0.08, 0.09, 0.10, 0.11, 0.12, 0.13, 0.14, 0.15]
    sciv_core(gamma_array, "gamma")

    p_array = [1, 2, 3]
    sciv_core(p_array, "p")

    enrichment_gamma_array = [0, 0.01, 0.02, 0.03, 0.04, 0.05, 0.06, 0.07, 0.08, 0.09, 0.10, 0.11, 0.12, 0.13, 0.14, 0.15]
    sciv_core(enrichment_gamma_array, "enrichment_gamma")

    enrichment_threshold_array = ['golden', 'half', 'e', 'pi', 'none']
    sciv_core(enrichment_threshold_array, "enrichment_threshold")

    credible_threshold_array = [-3, -2.5, -2, -1.5, -0.1, -0.5, 0, 0.5, 1, 1.5, 2, 2.5, 3]
    sciv_core(credible_threshold_array, "credible_threshold")
