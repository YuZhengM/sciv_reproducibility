# -*- coding: UTF-8 -*-

import pandas as pd


if __name__ == '__main__':
    print("run...")

    method_name: str = "sciv"

    base_path: str = "/public/home/lcq/rgzn/yuzhengmin/keti/topic/result/GSE139369"

    # read trait information
    file_path: str = "/public/home/lcq/rgzn/yuzhengmin/keti/project_code/sciv_reproducibility"
    trait_anno_file: str = f"{file_path}/PBMC/data/traits.xlsx"
    trait_info = pd.read_excel(trait_anno_file, sheet_name="Loop4")

    # ['CD4', 'CD8', 'Ery', 'Mono']
    trait_cluster_map: dict = dict(zip(trait_info["f_trait_abbr"].astype(str) + ", " + trait_info["f_author"].astype(str), [t.split(",") if len(t.split(",")) > 1 else t for t in trait_info["f_cell_type_map"]]))

    trait_list: list = list(trait_info["f_trait_code"])
    trait_id_list: list = list(trait_info["f_trait_abbr"].astype(str) + ", " + trait_info["f_author"].astype(str))

    """
    `set_score`:
        View information on your own method related indicators.
    Calculate relevant indicator information: `Accuracy`, `Recall`, `F1`, `AUROC`, `AUPRC`
    """

    set_score(adata_file=f"{base_path}/data/trs.h5ad", filename=f"trait_score.txt")
