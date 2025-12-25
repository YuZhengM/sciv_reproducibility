# -*- coding: UTF-8 -*-

import pandas as pd
import sciv

if __name__ == '__main__':

    # base path
    base_path: str = "/public/home/lcq/rgzn/yuzhengmin/keti"

    # path
    topic_path: str = f"{base_path}/topic"

    # read variant information
    variant_base_path: str = f"{topic_path}/comparison_result/sc_variant/variant/GSE139369_ELM_sim/hg19"
    variant_column_map: dict = {0: "chr", 1: "position", 3: "rsId", 4: "pp"}
    variants, trait_info = sciv.fl.read_variants(variant_base_path, column_map=variant_column_map)

    trait_data = pd.read_excel(f"{base_path}/project_code/sciv_reproducibility/simulate/PBMC/data/traits.xlsx", sheet_name="Loop5")

    variants_need = {code: variants[code] for code in trait_data["f_trait_code"]}
    trait_info_need = trait_info[trait_info["id"].isin(trait_data["f_trait_code"])]

    sciv.fl.save_pkl((variants_need, trait_info_need), f"{topic_path}/comparison_result/sc_variant/variant/GSE139369_ELM_sim/hg19_traits.pkl")
