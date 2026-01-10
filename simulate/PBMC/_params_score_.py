# -*- coding: UTF-8 -*-

import os.path

import pandas as pd
from pandas import DataFrame
from yzm_file import StaticMethod
import sciv


def plot_resolution(score_data: DataFrame, output: str, y_limit=(0.6, 1)):
    file.makedirs(output)

    param_values = score_data["param_value"].unique()

    trait_id_list = []

    for value in param_values:
        value_data = score_data[score_data["param_value"] == value]
        ref_score = None

        for indicator in indicator_list:
            if ref_score is None:
                ref_score = score_data[indicator]
            else:
                ref_score += score_data[indicator]

        ref_score /= len(indicator_list)
        trait_id_list.extend(value_data["id"].tolist())
        trait_id_list = list(set(trait_id_list))

    print(len(trait_id_list))

    data_list = []

    data_columns = ["id", "resolution"]
    new_data_columns = ["id", "resolution", "score"]

    for indicator in indicator_list:
        data_columns_tmp = data_columns.copy()
        data_columns_tmp.append(indicator)
        data_tmp = score_data[data_columns_tmp]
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
        output=os.path.join(output, f"score_resolution_{method_name}.pdf")
    )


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
            y_limit=(0.5, 1),
            legend_list=['sciv_accuracy', 'sciv_recall', 'sciv_f1', 'sciv_auroc', 'sciv_auprc'],
            close=True,
            output=os.path.join(plot_path, f"score_{param}.pdf"),
            ci=80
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
            y_limit=(0.5, 1),
            legend_list=['sciv_en_accuracy', 'sciv_en_recall', 'sciv_en_f1', 'sciv_en_auroc', 'sciv_en_auprc'],
            close=True,
            output=os.path.join(plot_path, f"score_en_{param}.pdf")
        )
