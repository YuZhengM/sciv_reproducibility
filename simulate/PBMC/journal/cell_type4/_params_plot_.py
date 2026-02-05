# -*- coding: UTF-8 -*-

import os.path

import pandas as pd
from yzm_file import StaticMethod
import sciv

if __name__ == '__main__':
    print("run...")

    file = StaticMethod("params_score")

    method_name: str = "sciv"

    # base_path: str = "/public/home/lcq/rgzn/yuzhengmin/keti/topic/result/GSE139369_ELM_sim"
    base_path: str = "L:/keti/topic/result/GSE139369_ELM_sim"
    # plot_path: str = "/public/home/lcq/rgzn/yuzhengmin/keti/topic/plot/GSE139369_ELM_sim/params_score"
    plot_path: str = "L:/keti/topic/plot/GSE139369_ELM_sim/params_score"
    file.makedirs(plot_path)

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

    for param in param_names:
        sciv.ul.log("params_score").info("Start parameter {}".format(param))
        trait_score_param = trait_score_params[trait_score_params['param_name'] == param]

        sciv.pl.stability_line(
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

        sciv.pl.stability_line(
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
