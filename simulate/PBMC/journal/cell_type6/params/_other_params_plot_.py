# -*- coding: UTF-8 -*-

import os.path

import pandas as pd
import sciv

if __name__ == '__main__':
    print("run...")

    method_name: str = "sciv"

    base_path: str = "/public/home/lcq/rgzn/yuzhengmin/keti/topic/result/GSE139369_ELM_sim_6"
    plot_path: str = "/public/home/lcq/rgzn/yuzhengmin/keti/topic/plot/GSE139369_ELM_sim_6/params_score"
    sciv.ul.file_method("other_params_plot").makedirs(plot_path)

    trait_score_params = pd.read_table(f"{base_path}/data/trait_score_params.txt")

    indicator_columns = ['sciv_accuracy', 'sciv_recall', 'sciv_f1', 'sciv_auroc', 'sciv_auprc',
                         'sciv_en_accuracy', 'sciv_en_recall', 'sciv_en_f1', 'sciv_en_auroc', 'sciv_en_auprc']

    param_names = trait_score_params["param_name"].unique()

    # Use melt to convert a wide table to a long table
    trait_score_params = trait_score_params.melt(
        id_vars=['id', 'param_name', 'param_value'],
        value_vars=indicator_columns,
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
        "enrichment_threshold": str,
        "credible_threshold": float
    }

    for param in param_names:
        sciv.ul.log("other_params_plot").info("Start parameter {}".format(param))
        trait_score_param = trait_score_params[trait_score_params['param_name'] == param]

        trait_score_param["param_value"] = trait_score_param["param_value"].astype(param_name_type[param])

        sciv.pl.base_line(
            trait_score_param,
            width=5,
            x="param_value",
            y="score",
            x_name=param,
            y_name="Score",
            label="score_type",
            legend="Indicator",
            legend_list=['sciv_accuracy', 'sciv_recall', 'sciv_f1', 'sciv_auroc', 'sciv_auprc'],
            close=True,
            output=os.path.join(plot_path, f"score_{param}.pdf")
        )

        sciv.pl.base_line(
            trait_score_param,
            width=5,
            x="param_value",
            y="score",
            x_name=param,
            y_name="Score",
            label="score_type",
            legend="Indicator",
            legend_list=['sciv_en_accuracy', 'sciv_en_recall', 'sciv_en_f1', 'sciv_en_auroc', 'sciv_en_auprc'],
            close=True,
            output=os.path.join(plot_path, f"score_en_{param}.pdf")
        )
