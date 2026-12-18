# -*- coding: UTF-8 -*-

import os.path

import pandas as pd
import sciv
from matplotlib import pyplot as plt

if __name__ == '__main__':
    print("run...")

    method_name: str = "sciv"

    base_path: str = "/public/home/lcq/yuzhengmin/data/keti"
    # base_path: str = "/root/private_data/keti"

    store_path: str = f"{base_path}/topic/result/GSE139369_ELM_sim_6/noise_0"
    plot_path: str = f"{base_path}/topic/plot/GSE139369_ELM_sim_6/params_score"
    sciv.ul.file_method("other_params_plot").makedirs(plot_path)

    trait_score_params = pd.read_table(f"{store_path}/data/trait_score_params.txt")

    indicator_column_list = []
    indicator_columns = ['sciv_f1', 'sciv_auprc', 'sciv_auroc', 'sciv_mcc']
    indicator_en_columns = ['sciv_en_f1', 'sciv_en_auprc', 'sciv_en_auroc', 'sciv_en_mcc']
    indicator_column_list.extend(indicator_columns)
    indicator_column_list.extend(indicator_en_columns)

    param_names = trait_score_params["param_name"].unique()

    # Use melt to convert a wide table to a long table
    trait_score_params = trait_score_params.melt(
        id_vars=['id', 'param_name', 'param_value'],
        value_vars=indicator_column_list,
        var_name='score_type',
        value_name='score'
    )

    param_name_type = {
        "max_epochs": int,
        "early_stopping_patience": int,
        "lr": float,
        "resolution": float,
        "kernel": str,
        "local_k": int,
        "diff_peak_value": str,
        "epsilon": float,
        "gamma": float,
        "p": int,
        "enrichment_gamma": float,
        "enriched_threshold": str,
        "depleted_threshold": str,
        "credible_threshold": float
    }

    for param in param_names:
        sciv.ul.log("other_params_plot").info("Start parameter {}".format(param))
        trait_score_param = trait_score_params[trait_score_params['param_name'] == param]

        trait_score_param["param_value"] = trait_score_param["param_value"].astype(param_name_type[param])

        sciv.ul.fig, sciv.ul.ax = plt.subplots(figsize=(5, 2))
        sciv.pl.line(
            trait_score_param,
            x="param_value",
            y="score",
            x_name=param,
            y_name="Score",
            label="score_type",
            legend="Indicator",
            legend_list=indicator_columns,
            close=True,
            output=os.path.join(plot_path, f"score_{param}.pdf")
        )

        sciv.ul.fig, sciv.ul.ax = plt.subplots(figsize=(5, 2))
        sciv.pl.line(
            trait_score_param,
            x="param_value",
            y="score",
            x_name=param,
            y_name="Score",
            label="score_type",
            legend="Indicator",
            legend_list=indicator_en_columns,
            close=True,
            output=os.path.join(plot_path, f"score_en_{param}.pdf")
        )
