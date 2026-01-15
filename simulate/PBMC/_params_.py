# -*- coding: UTF-8 -*-

import os.path

import numpy as np
import sciv
from sciv.util import collection


def sciv_core(
    params: collection,
    name: str,
    is_each_model: bool = True,
    is_sc_atac: bool = True,
    is_da_peaks: bool = True,
    is_atac_overlap: bool = False,
    is_cc_data: bool = True,
    is_init_score: bool = True
):

    # path
    save_path = f"{topic_path}/result/GSE139369_ELM_sim_{name}/data"

    for param in params:

        if os.path.exists(f"{save_path}/trs_{name}_{param}.h5ad"):
            continue

        # run
        trs = sciv.ml.core(
            adata=sc_atac,
            variants=variants,
            trait_info=trait_info,
            save_path=save_path,
            model_dir=os.path.join(save_path, f"poisson_vi_{name}_{param}" if is_each_model else f"poisson_vi_{name}"),
            is_file_exist_loading=True,
            filename_dict={
                "sc_atac": f"sc_atac_{name}_{param}.h5ad" if is_sc_atac else f"sc_atac_{name}.h5ad",
                "da_peaks": f"da_peaks_{name}_{param}.h5ad" if is_da_peaks else f"da_peaks_{name}.h5ad",
                "atac_overlap": f"atac_overlap_{name}_{param}.h5ad" if is_atac_overlap else f"atac_overlap_{name}.h5ad",
                "cc_data": f"cc_data_{name}_{param}.h5ad" if is_cc_data else f"cc_data_{name}.h5ad",
                "init_score": f"init_score_{name}_{param}.h5ad" if is_init_score else f"init_score_{name}.h5ad",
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

    k_array = np.array(range(10, 51, 5))
    or_k_array = np.array(range(0, 31, 5))
    or_k_array[0] = 1
    weight_array = np.array(range(0, 11)) / 10

    for _k_ in k_array:
        for _or_k_ in or_k_array:
            for _weight_ in weight_array:

                _save_path_ = f"{topic_path}/result/GSE139369_ELM_sim_smknn/data"

                if os.path.exists(f"{_save_path_}/trs_smknn_{_k_}_{_or_k_}_{_weight_}.h5ad"):
                    continue

                # run
                _trs_ = sciv.ml.core(
                    adata=sc_atac,
                    variants=variants,
                    trait_info=trait_info,
                    save_path=_save_path_,
                    model_dir=os.path.join(_save_path_, "poisson_vi_smknn"),
                    is_file_exist_loading=True,
                    filename_dict={
                        "sc_atac": "sc_atac_smknn.h5ad",
                        "da_peaks": "da_peaks_smknn.h5ad",
                        "atac_overlap": "atac_overlap_smknn.h5ad",
                        "cc_data": f"cc_data_smknn_{_k_}_{_or_k_}_{_weight_}.h5ad",
                        "init_score": f"init_score_smknn_{_k_}_{_or_k_}_{_weight_}.h5ad",
                        "trs": f"trs_smknn_{_k_}_{_or_k_}_{_weight_}.h5ad"
                    },
                    k=_k_,
                    or_k=_or_k_,
                    weight=_weight_
                )

                print(_trs_)
                del _trs_

    # run resolution
    max_epochs_array = np.array(range(0, 1001, 25))
    max_epochs_array[0] = 1
    sciv_core(max_epochs_array, "max_epochs")

    early_stopping_patience_array = np.array(range(0, 101, 5))
    max_epochs_array[0] = 2
    sciv_core(early_stopping_patience_array, "early_stopping_patience")

    lr_array = [0.1, 1e-2, 1e-3, 1e-4, 1e-5, 1e-6]
    sciv_core(lr_array, "lr")

    resolution_array = np.array(range(1, 21)) / 10
    sciv_core(resolution_array, "resolution", is_each_model=False)

    kernel_array = ["laplacian", "gaussian"]
    sciv_core(kernel_array, "kernel", is_each_model=False, is_sc_atac=False, is_da_peaks=False)

    local_k_array = np.array(range(5, 31, 5))
    sciv_core(local_k_array, "local_k", is_each_model=False, is_sc_atac=False, is_da_peaks=False)

    diff_peak_value_array = ['emp_effect', 'bayes_factor', 'emp_prob1', 'all']
    sciv_core(diff_peak_value_array, "diff_peak_value", is_each_model=False, is_sc_atac=False, is_da_peaks=False)

    epsilon_array = [0.1, 1e-2, 1e-3, 1e-4, 1e-5, 1e-6]
    sciv_core(epsilon_array, "epsilon", is_each_model=False, is_sc_atac=False, is_da_peaks=False, is_cc_data=False)

    gamma_array = [0.01, 0.02, 0.03, 0.04, 0.05, 0.06, 0.07, 0.08, 0.09, 0.10, 0.11, 0.12, 0.13, 0.14, 0.15]
    sciv_core(gamma_array, "gamma", is_each_model=False, is_sc_atac=False, is_da_peaks=False, is_cc_data=False)

    p_array = [1, 2, 3]
    sciv_core(p_array, "p", is_each_model=False, is_sc_atac=False, is_da_peaks=False, is_cc_data=False)

    enrichment_gamma_array = [0.01, 0.02, 0.03, 0.04, 0.05, 0.06, 0.07, 0.08, 0.09, 0.10, 0.11, 0.12, 0.13, 0.14, 0.15]
    sciv_core(enrichment_gamma_array, "enrichment_gamma", is_each_model=False, is_sc_atac=False, is_da_peaks=False, is_cc_data=False)

    enrichment_threshold_array = ['golden', 'half', 'e', 'pi', 'none']
    sciv_core(enrichment_threshold_array, "enrichment_threshold", is_each_model=False, is_sc_atac=False, is_da_peaks=False, is_cc_data=False)
