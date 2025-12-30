# -*- coding: UTF-8 -*-

import os.path
from typing import Tuple

import numpy as np
import pandas as pd
from tqdm import tqdm
from anndata import AnnData
from pandas import DataFrame
import sciv


if __name__ == '__main__':
    print("run...")

    method_name: str = "sciv"

    base_path: str = "/public/home/lcq/rgzn/yuzhengmin/keti/topic/result/GSE139369"
    compare_path: str = "/public/home/lcq/rgzn/yuzhengmin/keti/topic/comparison_result/sc_variant/scATAC"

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

    """
    Organize the results of relevant indicators and calculate the average integration based on the relevant indicators.
    """

    score, score_group = create_method_score(
        score1=f"{base_path}/data/trait_score.txt",
        score2=f"{compare_path}/GSE139369/trait_score.txt"
    )
    sciv.fl.save_h5ad(score, f"{base_path}/data/trs_method_score.h5ad")
    sciv.fl.save_h5ad(score_group, f"{base_path}/data/trs_method_score_group.h5ad")
