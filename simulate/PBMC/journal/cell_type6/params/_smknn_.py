# -*- coding: UTF-8 -*-

import os.path

import numpy as np
import sciv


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

    k_array = np.array(range(10, 101, 5))
    or_k_array = np.array(range(0, 51, 5))
    or_k_array[0] = 1
    weight_array = np.array(range(0, 11)) / 10

    _save_path_ = f"{topic_path}/result/GSE139369_ELM_sim_6_smknn/data"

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
