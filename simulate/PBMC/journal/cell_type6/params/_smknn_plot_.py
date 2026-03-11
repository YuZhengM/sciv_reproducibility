# -*- coding: UTF-8 -*-
import math

import sciv
import pandas as pd

if __name__ == '__main__':

    plot_output: str = "/public/home/lcq/rgzn/yuzhengmin/keti/topic/plot/GSE139369_ELM_sim_6/smknn"

    scavenge_score_file: str = "/public/home/lcq/rgzn/yuzhengmin/keti/topic/comparison_result/sc_variant/scATAC/GSE139369_ELM_sim_6/trait_score.txt"

    scavenge_score_data = pd.read_table(scavenge_score_file)
    # 1. 选择要保留的列和需要转置的列
    keep_cols = ['id', 'f_trait_id', 'f_trait_index', 'f_trait_code']
    melt_cols = ['scavenge_accuracy', 'scavenge_recall', 'scavenge_f1', 'scavenge_auroc', 'scavenge_auprc',
                 'gchromvar_accuracy', 'gchromvar_recall', 'gchromvar_f1', 'gchromvar_auroc', 'gchromvar_auprc']

    # 2. 使用 melt 函数进行转置
    scavenge_score_data_melted = scavenge_score_data[keep_cols + melt_cols].melt(
        id_vars=keep_cols,  # 作为标识符的列（保留的列）
        var_name='metric_name',  # 新列名：存放转置后的列名
        value_name='metric_value'  # 新列名：存放对应的值
    )

    scavenge_score_data_melted_value = scavenge_score_data_melted[["id", "metric_value"]].groupby("id").mean()
    scavenge_score_data_melted_value_filter = scavenge_score_data_melted_value[scavenge_score_data_melted_value["metric_value"] > 0.5]

    score_file: str = "/public/home/lcq/rgzn/yuzhengmin/keti/topic/result/GSE139369_ELM_sim_6_smknn/data/trait_score_smknn.txt"
    score_data = pd.read_table(score_file)
    # score_data = score_data[score_data["id"].isin(scavenge_score_data_melted_value_filter.index)]

    score_data = score_data[["id", 'sciv_accuracy', 'sciv_recall', 'sciv_f1', 'sciv_auroc', 'sciv_auprc',
                             'sciv_en_accuracy', 'sciv_en_recall', 'sciv_en_f1', 'sciv_en_auroc', 'sciv_en_auprc',
                             'param_name', 'param_value']]

    score_param_value = score_data["param_value"].str.split('_', expand=True)

    score_data["k"] = score_param_value[0]
    score_data["or_k"] = score_param_value[1]
    score_data["weight"] = score_param_value[2]

    weight_unique = score_data["weight"].unique().tolist()

    columns = ['sciv_accuracy', 'sciv_recall', 'sciv_f1', 'sciv_auroc', 'sciv_auprc',
               'sciv_en_accuracy', 'sciv_en_recall', 'sciv_en_f1', 'sciv_en_auroc', 'sciv_en_auprc']

    # 1. 定义要保留的列和需要转置的列
    weight_keep_cols = ['id', 'k', 'or_k', 'weight']
    weight_melt_cols = ['sciv_accuracy', 'sciv_recall', 'sciv_f1', 'sciv_auroc', 'sciv_auprc']

    intervals = [
        (0.5, 0.6),
        (0.6, 0.7),
        (0.7, 0.8),
        (0.8, 0.9),
        (0.9, 1.0)  # 包含最高分
    ]

    # 定义每个区间的权重
    # 权重逻辑：分数越高的区间，权重越大
    interval_weights = {
        (0.6, 0.8): math.log2(1 + 1/2),
        (0.8, 1.0): math.log2(1 + 1)
    }


    for weight_ in weight_unique:
        sciv.ul.log("SM-kNN-plot").info(f"{weight_}...")

        weight_score_data = score_data[score_data["weight"] == weight_]
        # 2. 使用 melt 函数进行转置
        weight_score_data_melted = weight_score_data[weight_keep_cols + weight_melt_cols].melt(
            id_vars=weight_keep_cols,  # 作为标识符的列（保留的列）
            var_name='metric_name',  # 新列名：存放转置后的列名
            value_name='metric_value'  # 新列名：存放对应的值
        )

        weight_score_df = weight_score_data_melted.groupby(['id', 'k', 'or_k'])['metric_value'].mean(numeric_only=True).reset_index()

        results = []

        for (lower, upper) in intervals:
            # 1. 筛选在该区间内的记录
            # 条件：分数 >= 下限 且 分数 < 上限
            mask = (weight_score_df['metric_value'] >= lower) & (weight_score_df['metric_value'] < upper)
            df_interval = weight_score_df[mask]

            # 2. 统计每个 组合下的 ID 数量
            count_df = df_interval.groupby(['k', 'or_k'])['id'].nunique().reset_index(name='count')

            # 3. 应用权重
            weight = interval_weights[(lower, upper)]
            count_df['weighted_count'] = count_df['count'] * weight

            # 4. 保存结果
            count_df['interval'] = f"[{lower}, {upper})"
            results.append(count_df)

        final_result = pd.concat(results, ignore_index=True)
        total_weighted_score = final_result.groupby(['k', 'or_k'])['weighted_count'].sum().reset_index()

        total_weighted_score["k"] = total_weighted_score["k"].astype(int)
        total_weighted_score["or_k"] = total_weighted_score["or_k"].astype(int)
        sciv.pl.scatter_3d(
            df=total_weighted_score,
            x="k",
            y="or_k",
            z="weighted_count",
            hue="k",
            x_name="k",
            y_name="or_k",
            z_name="Weighted score",
            is_add_legend=True,
            is_add_max_label=True,
            text_left_offset=20,
            size=15,
            elev=10,
            azim=-70,
            output=f"{plot_output}/smknn_{weight_}.pdf"
        )

