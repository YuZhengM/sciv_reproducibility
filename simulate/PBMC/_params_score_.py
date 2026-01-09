# -*- coding: UTF-8 -*-

import os.path

import numpy as np
import pandas as pd
from yzm_file import StaticMethod
import sciv


def plot_resolution(score_file: str, output: str, threshold: float = 0.5, y_limit=(0.6, 1), variant_size: int = 650):
    file.makedirs(output)
    data = pd.read_table(score_file)
    indicator_list = [f'{method_name}_accuracy', f'{method_name}_recall', f'{method_name}_f1', f'{method_name}_auroc', f'{method_name}_auprc']

    resolutions = data["resolution"].unique()

    trait_id_list = []

    for resolution in resolutions:
        resolution_data = data[data["resolution"] == resolution]
        ref_score = None

        for indicator in indicator_list:
            if ref_score is None:
                ref_score = data[indicator]
            else:
                ref_score += data[indicator]

        ref_score /= len(indicator_list)
        resolution_data_id = resolution_data[ref_score > threshold]["id"]
        trait_id_list.extend(resolution_data_id.tolist())
        trait_id_list = list(set(trait_id_list))

    print(len(trait_id_list))

    data = data[(data["id"].isin(trait_id_list)) & (data["count"] > variant_size)]

    data_list = []

    data_columns = ["id", "resolution"]
    new_data_columns = ["id", "resolution", "score"]

    for indicator in indicator_list:
        data_columns_tmp = data_columns.copy()
        data_columns_tmp.append(indicator)
        data_tmp = data[data_columns_tmp]
        data_tmp.columns = new_data_columns
        data_tmp.insert(2, "indicator", indicator)
        data_list.append(data_tmp)

    new_data = pd.concat(data_list, axis=0, ignore_index=True)

    sciv.pl.stability_line(
        new_data,
        width=5,
        x="resolution",
        y="score",
        x_name="Noise",
        y_name="Score",
        label="indicator",
        legend="Indicator",
        y_limit=y_limit,
        legend_list=indicator_list,
        output=os.path.join(output, f"score_resolution_{method_name}_{threshold}_{variant_size}.pdf")
    )


if __name__ == '__main__':
    print("run...")

    file = StaticMethod("compare")

    method_name: str = "sciv"

    base_path: str = "/public/home/lcq/rgzn/yuzhengmin/keti/topic/result/GSE139369_ELM_sim"

    pd.read_table(f"{base_path}/")
