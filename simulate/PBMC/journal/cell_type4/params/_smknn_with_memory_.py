# -*- coding: UTF-8 -*-

import os.path

import numpy as np
import sciv
from sciv.util import track_with_memory


@track_with_memory(10)
def run_smknn_model(sc_atac_, variants_, trait_info_, save_path_, k_, or_k_, weight_) -> None:

    suffix = f"{k_}_{or_k_}_{weight_}"

    # run
    _trs_ = sciv.ml.core(
        adata=sc_atac_,
        variants=variants_,
        trait_info=trait_info_,
        save_path=save_path_,
        batch_size=1024,
        model_dir=os.path.join(save_path_, f"poisson_vi_smknn_{suffix}"),
        is_file_exist_loading=True,
        filename_dict={
            "sc_atac": f"sc_atac_smknn_{suffix}.h5ad",
            "da_peaks": f"da_peaks_smknn_{suffix}.h5ad",
            "atac_overlap": f"atac_overlap_smknn_{suffix}.h5ad",
            "cc_data": f"cc_data_smknn_{suffix}.h5ad",
            "init_score": f"init_score_smknn_{suffix}.h5ad",
            "trs": f"trs_smknn_{suffix}.h5ad"
        },
        k=k_,
        or_k=or_k_,
        weight=weight_
    )

    print(_trs_)


if __name__ == '__main__':
    # base path
    # noinspection DuplicatedCode
    # base_path: str = "/public/home/lcq/rgzn/yuzhengmin/keti"
    base_path: str = "/public/home/ac1dyrvmyl/keti"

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

    _save_path_ = f"{topic_path}/result/GSE139369_ELM_sim_smknn_time_memory/data"

    time_memory_dict = {}

    for _k_ in k_array:
        for _or_k_ in or_k_array:
            for _weight_ in weight_array:

                output_file = os.path.join(_save_path_, f"trs_smknn_time_memory_{_k_}_{_or_k_}_{_weight_}.pkl")

                if os.path.exists(output_file):
                    print(f"File already exists, skipping: {output_file}")
                    trs_result = sciv.fl.read_pkl(output_file)
                else:
                    # run
                    # noinspection PyNoneFunctionAssignment
                    trs_result = run_smknn_model(
                        sc_atac_=sc_atac,
                        variants_=variants,
                        trait_info_=trait_info,
                        save_path_=_save_path_,
                        k_=_k_,
                        or_k_=_or_k_,
                        weight_=_weight_
                    )

                    sciv.fl.save_pkl(trs_result, output_file)

                time_memory_dict.update({f"{_k_}_{_or_k_}_{_weight_}": trs_result})

    sciv.fl.save_pkl(time_memory_dict, os.path.join(_save_path_, f"trs_smknn_time_memory.pkl"))
