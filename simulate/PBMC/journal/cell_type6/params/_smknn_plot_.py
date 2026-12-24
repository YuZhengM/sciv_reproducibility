# -*- coding: UTF-8 -*-

from typing import Tuple

import sciv
import pandas as pd
from matplotlib import pyplot as plt


def scavenge_good_trait_list() -> list:
    scavenge_score_data = pd.read_table(scavenge_score_file)
    # 1. 选择要保留的列和需要转置的列
    keep_cols = ['id', 'f_trait_id', 'f_trait_index', 'f_trait_code']
    melt_cols = ['scavenge_f1', 'scavenge_mcc', 'scavenge_auroc', 'scavenge_auprc']

    # 2. 使用 melt 函数进行转置
    scavenge_score_data_melted = scavenge_score_data[keep_cols + melt_cols].melt(
        id_vars=keep_cols,  # 作为标识符的列（保留的列）
        var_name='metric_name',  # 新列名：存放转置后的列名
        value_name='metric_value'  # 新列名：存放对应的值
    )

    scavenge_score_data_melted = scavenge_score_data_melted[["id", "metric_value"]].groupby("id").mean()
    scavenge_score_data_melted = scavenge_score_data_melted[scavenge_score_data_melted["metric_value"] > 0.5]

    return scavenge_score_data_melted.index.tolist()


def set_weight_list() -> Tuple[list, list, list]:
    score_param_value = score_data["param_value"].str.split('_', expand=True)

    score_data["k"] = score_param_value[0]
    score_data["or_k"] = score_param_value[1]
    score_data["weight"] = score_param_value[2]

    return (
        score_data["k"].unique().tolist(),
        score_data["or_k"].unique().tolist(),
        score_data["weight"].unique().tolist()
    )


def form_score_df(df: pd.DataFrame) -> pd.DataFrame:
    # 保留的列和需要转置的列
    weight_keep_cols = ['id', 'k', 'or_k', 'weight']

    return df[weight_keep_cols + indicator_column_list].melt(
        id_vars=weight_keep_cols,  # 作为标识符的列（保留的列）
        var_name='metric_name',  # 新列名：存放转置后的列名
        value_name='metric_value'  # 新列名：存放对应的值
    )


def draw_3d_plot(df: pd.DataFrame, name: str) -> None:
    sciv.ul.file_method("SM-kNN-plot").makedirs(f"{plot_output}/scatter_3d")

    for weight_ in weight_list:
        sciv.ul.log("SM-kNN-plot").info(f"{weight_}...")

        weight_score_data_melted = df[df["weight"] == weight_]
        weight_score_df = weight_score_data_melted.groupby(["k", "or_k"], as_index=False).mean(numeric_only=True)

        weight_score_df["k"] = weight_score_df["k"].astype(int)
        weight_score_df["or_k"] = weight_score_df["or_k"].astype(int)
        sciv.ul.fig, sciv.ul.ax = plt.subplots(figsize=(2, 2))
        sciv.pl.scatter_3d(
            df=weight_score_df,
            x="k",
            y="or_k",
            z="metric_value",
            hue="k",
            x_name="k",
            y_name="or_k",
            z_name="Score",
            is_add_legend=True,
            is_add_max_label=True,
            text_left_offset=20,
            size=15,
            elev=10,
            azim=-70,
            output=f"{plot_output}/scatter_3d/smknn_{name}_{weight_}.pdf"
        )


def draw_line_radar_plot(df: pd.DataFrame, name: str, min_value: float = 0) -> None:
    sciv.ul.file_method("SM-kNN-plot").makedirs(f"{plot_output}/line")
    sciv.ul.file_method("SM-kNN-plot").makedirs(f"{plot_output}/radar")

    df["k"] = df["k"].astype(int)
    df["or_k"] = df["or_k"].astype(int)
    df["weight"] = df["weight"].astype(float)

    def _core_(param: str, legend: str) -> None:
        param_score_df = df.groupby([param, legend], as_index=False).mean(numeric_only=True)
        param_score_df = param_score_df.sort_values(param)

        sciv.ul.fig, sciv.ul.ax = plt.subplots(figsize=(3, 2))
        sciv.pl.line(
            data=param_score_df,
            x=param,
            y="metric_value",
            label=legend,
            legend=legend.capitalize(),
            x_name=param,
            y_name="Score",
            line_width=0.3,
            y_limit=(min_value, 1.0),
            output=f"{plot_output}/line/smknn_{name}_{param}_{legend}.pdf"
        )

        sciv.ul.fig, sciv.ul.ax = plt.subplots(figsize=(2, 2), subplot_kw={'projection': 'polar'})
        sciv.pl.radar_base(
            df=param_score_df,
            ax_x=param,
            ax_y="metric_value",
            hue=legend,
            x_name=param,
            y_name="Score",
            is_fill=False,
            title="SM-kNN parameters",
            y_limit=(min_value, 1.0),
            output=f"{plot_output}/radar/smknn_{name}_{param}_{legend}.pdf"
        )

    _core_(param="k", legend="weight")
    _core_(param="or_k", legend="weight")

    _core_(param="k", legend="or_k")
    _core_(param="weight", legend="or_k")

    _core_(param="or_k", legend="k")
    _core_(param="weight", legend="k")


if __name__ == '__main__':
    base_path: str = "/public/home/lcq/yuzhengmin/data/keti"
    # base_path: str = "/root/private_data/keti"

    plot_output: str = f"{base_path}/topic/plot/GSE139369_ELM_sim_6/smknn"

    score_file: str = f"{base_path}/topic/result/GSE139369_ELM_sim_6/noise_0/data_smknn/trait_score_smknn.txt"
    score_data = pd.read_table(score_file)

    indicator_columns = ['sciv_accuracy', 'sciv_f1', 'sciv_mcc', 'sciv_auroc', 'sciv_auprc']
    indicator_en_columns = ['sciv_en_accuracy', 'sciv_en_f1', 'sciv_en_mcc', 'sciv_en_auroc', 'sciv_en_auprc']
    indicator_column_list = []
    indicator_column_list.extend(indicator_columns)
    indicator_column_list.extend(indicator_en_columns)
    all_column_list = ["id", 'param_name', 'param_value']
    all_column_list.extend(indicator_column_list)

    score_data = score_data[all_column_list]

    k_list, or_k_list, weight_list = set_weight_list()

    scavenge_score_file: str = f"{base_path}/topic/comparison_result/sc_variant/scATAC/GSE139369_ELM_sim_6_0/trait_score.txt"
    scavenge_trait_list = scavenge_good_trait_list()

    """
    All traits
    """

    score_data_melted_all = form_score_df(score_data)

    score_data_melted = score_data_melted_all[score_data_melted_all["metric_name"].isin(indicator_columns)]
    score_data_melted_en = score_data_melted_all[score_data_melted_all["metric_name"].isin(indicator_en_columns)]

    draw_3d_plot(score_data_melted, "all")
    draw_line_radar_plot(score_data_melted, "all")

    draw_3d_plot(score_data_melted_en, "all_en")
    draw_line_radar_plot(score_data_melted_en, "all_en")

    """
    SCAVENGE good traits
    """

    score_data_filter = score_data[score_data["id"].isin(scavenge_trait_list)]
    score_data_filter_melted_all = form_score_df(score_data_filter)

    score_data_filter_melted = score_data_filter_melted_all[score_data_filter_melted_all["metric_name"].isin(indicator_columns)]
    score_data_filter_melted_en = score_data_filter_melted_all[score_data_filter_melted_all["metric_name"].isin(indicator_en_columns)]

    draw_3d_plot(score_data_filter_melted, "scavenge_good")
    draw_line_radar_plot(score_data_filter_melted, "scavenge_good", 0.5)

    draw_3d_plot(score_data_filter_melted_en, "scavenge_good_en")
    draw_line_radar_plot(score_data_filter_melted_en, "scavenge_good_en", 0.5)
