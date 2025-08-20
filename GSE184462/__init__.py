# -*- coding: UTF-8 -*-

import os

import pandas as pd
import sciv

if __name__ == '__main__':

    # base path
    base_path: str = "/public/home/ac1dyrvmyl/keti"

    # path
    # noinspection DuplicatedCode
    scatac_path: str = f"{base_path}/scATAC"
    topic_path: str = f"{base_path}/topic"

    # path
    save_path = f"{topic_path}/result/GSE184462/data"
    log_path = f"{topic_path}/result/GSE184462/log"

    # set log information
    sciv.ul.is_form_log_file = True
    sciv.ul.log_file_path = log_path

    # read variant information
    variant_base_path: str = f"{topic_path}/comparison_result/sc_variant/variant/GSE184462/hg38"
    variant_column_map: dict = {0: "chr", 1: "position", 3: "rsId", 4: "pp"}
    variants, trait_info = sciv.fl.read_variants(variant_base_path, column_map=variant_column_map)

    sample_info = pd.read_excel("./scATAC/data/sample_info.xlsx")
    sample_info = sample_info[~pd.isna(sample_info["sample"])]
    part_list: list = sample_info["part"].unique().tolist()

    for part in part_list:

        part_save_path: str = os.path.join(save_path, part)

        if os.path.exists(f"{part_save_path}/trs.h5ad"):
            sciv.ul.log("GSE184462").warning(f"{part}: the result file has been generated and ignored.")
            continue

        # scATAC
        sc_atac_file = f"{scatac_path}/GSE184462/data/GSE184462/GSE184462_{part}_sc_atac_finish.h5ad"
        sc_atac = sciv.fl.read_h5ad(file=sc_atac_file)

        # run
        trs = sciv.ml.core(
            adata=sc_atac,
            cell_rate=0.005,
            variants=variants,
            trait_info=trait_info,
            model_dir=os.path.join(part_save_path, "poisson_vi"),
            save_path=part_save_path,
            single_chunk_size=trait_info.shape[0] + 1,
            is_simple=True,
            is_file_exist_loading=True
        )

        print(trs)
