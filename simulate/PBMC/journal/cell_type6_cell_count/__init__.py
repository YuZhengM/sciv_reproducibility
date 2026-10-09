# -*- coding: UTF-8 -*-

import os.path

import sciv
from sciv.util import track_with_memory


@track_with_memory(10)
def _run_core_(cell_count):
    # path
    save_path = f"{topic_path}/result/GSE139369_ELM_sim_6/ncells_{cell_count}/data"

    # scATAC-seq data
    sc_atac_file = f"{scatac_path}/GSE139369/simulate_6/ncells_{cell_count}/GSE139369_ELM_sim/GSE139369_ELM_sim.h5ad"
    sc_atac = sciv.fl.read_h5ad(file=sc_atac_file)

    # run
    trs = sciv.ml.trs(
        adata=sc_atac,
        variants=variants,
        trait_info=trait_info,
        save_path=save_path,
        model_dir=os.path.join(save_path, "poisson_vi"),
        cell_rate=cell_rate_dict[cell_count],
        is_simple=False,
        is_ablation=True,
        is_file_exist_loading=True
    )

    print(trs)


if __name__ == '__main__':

    # base path
    # noinspection DuplicatedCode
    base_path: str = "/public/home/lcq/yuzhengmin/data/keti"
    # base_path: str = "/work/home/ac1dyrvmyl/keti"
    # base_path: str = "/public/home/ac1dyrvmyl/keti"

    # path
    scatac_path: str = f"{base_path}/scATAC"
    topic_path: str = f"{base_path}/topic"

    # read variant information
    variant_base_path: str = f"{topic_path}/comparison_result/sc_variant/variant/GSE139369_ELM_sim_6_0/hg19"
    variant_column_map: dict = {0: "chr", 1: "position", 3: "rsId", 4: "pp"}
    variants, trait_info = sciv.fl.read_variants(variant_base_path, column_map=variant_column_map)

    # run cell counts
    cell_counts = [500, 1000, 1500, 2000, 2500, 3000, 4000, 5000]

    cell_rate_dict = {
        100: None, #f
        500: 0.005, #f
        1000: 0.005, #f
        1500: 0.005, #f
        2000: 0.005, #f
        2500: 0.005, #f
        3000: 0.005, #f
        4000: 0.005, #f
        5000: 0.005
    }

    time_memory_dict = {}

    for _cell_count_ in cell_counts:

        output_file = f"{topic_path}/result/GSE139369_ELM_sim_6/ncells_{_cell_count_}/data/trs_{_cell_count_}.pkl"

        if os.path.exists(output_file):
            print(f"File already exists, skipping: {output_file}")
            trs_result = sciv.fl.read_pkl(output_file)
        else:
            # noinspection PyNoneFunctionAssignment
            trs_result = _run_core_(_cell_count_)
            sciv.fl.save_pkl(trs_result, output_file)

        time_memory_dict.update({f"{_cell_count_}": trs_result})

    sciv.fl.save_pkl(time_memory_dict, f"{topic_path}/result/GSE139369_ELM_sim_6/ncells_{cell_counts[0]}/data/trs_cell_count_time_memory.pkl")
