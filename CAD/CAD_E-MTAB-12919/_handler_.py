# -*- coding: UTF-8 -*-

import os

import pandas as pd
import sciv

if __name__ == '__main__':
    file = sciv.ul.file_method("E-MTAB-12919")

    # base_path: str = "/mnt/h/keti"
    base_path: str = "/public/home/lcq/rgzn/yuzhengmin/keti"
    data_path: str = os.path.join(base_path, "comparison_result", "scATAC", "E-MTAB-12919")

    sc_atac = sciv.fl.read_sc_atac(f"{data_path}/Adult_Peaks.h5ad", peak_split_character=(":", "_"))

    output_path: str = f"{base_path}/scATAC/E-MTAB-12919/data/E-MTAB-12919"
    file.makedirs(output_path)
    sciv.fl.save_h5ad(sc_atac, f"{output_path}/E-MTAB-12919_sc_atac.h5ad")

    trait_path: str = f"{base_path}/project_code/sciv_reproducibility/CAD/CAD_E-MTAB-12919/data"
    trait_info = pd.read_excel(f"{trait_path}/traits.xlsx")

    trait_output_path = f"{base_path}/topic/comparison_result/sc_variant/variant/E-MTAB-12919/hg38"
    file.makedirs(trait_output_path)

    for trait_filename in trait_info["f_trait_code"]:

        file.copy_file(
            f"{base_path}/database/sc_variant/variant/hg19/{trait_filename}.bed",
            f"{trait_output_path}/{trait_filename}.bed"
        )
