# -*- coding: UTF-8 -*-

import os.path
from typing import Tuple, Any
from multiprocessing import Pool

import numpy as np
import pandas as pd
from matplotlib import pyplot as plt
from tqdm import tqdm
from anndata import AnnData
from pandas import DataFrame
import sciv
from sciv.util import to_sparse, to_dense, log, file_method


def get_score(
    adata: AnnData,
    layer: str = None,
    clusters: str = "cell_type",
    is_enrichment: bool = False
) -> tuple[
    list[float], list[float], list[float], list[float], list[float],
    list[float], list[float], list[float], dict[str, Any]
]:
    log("simulate").info(f"Run {'X' if layer is None else layer}")
    # Convert to DataFrame format
    df = sciv.pp.adata_map_df(adata, column="value", layer=layer)

    # Create a list of storage score indicators (`Accuracy`, `Recall`, `F1`, `AUC`)
    accuracy_list = []
    precision_list = []
    recall_list = []
    f1_list = []
    specificity_list = []
    mcc_list = []
    auroc_list = []
    auprc_list = []
    roc_pr_curve_data_dict = {}

    # Process each trait
    for trait in tqdm(trait_id_list):
        # Obtain information about this trait
        trait_df = df[df['id'] == trait]

        # Determine whether it is an enrichment indicator
        if not is_enrichment:
            # Obtain ground true and predicted labels
            new_df, cluster_size, cluster_list = sciv.ul.get_real_predict_label(
                df=trait_df, map_groupby=trait_cluster_map[trait], groupby=clusters, value="value"
            )
        else:
            new_df = trait_df.copy()
            # Obtain the true cell type(s) of interest in this trait
            map_cluster = trait_cluster_map[trait]
            # Obtain the type of positive set clustering corresponding to the trait
            cluster_list: list = []

            if isinstance(map_cluster, str):
                cluster_list.append(map_cluster)
            else:
                cluster_list = list(map_cluster)

            # ground true labels
            new_df.insert(0, "true_label", 0)
            new_df.loc[new_df[new_df[clusters].isin(cluster_list)].index, "true_label"] = 1

            # predicted labels
            new_df.insert(0, "predict_label", new_df["value"].values)

        # Score
        accuracy, precision, recall, f1, specificity, mcc = sciv.tl.evaluate_classification_metrics(
            new_df["true_label"], new_df["predict_label"]
        )
        auroc, auprc, _, _, roc_curve_data, pr_curve_data = sciv.tl.evaluate_probability_metrics(
            new_df["true_label"], new_df["value"]
        )

        # Add
        accuracy_list.append(accuracy)
        precision_list.append(precision)
        recall_list.append(recall)
        f1_list.append(f1)
        specificity_list.append(specificity)
        mcc_list.append(mcc)
        auroc_list.append(auroc)
        auprc_list.append(auprc)

        roc_pr_curve_data_dict.update({trait: {
            "roc": roc_curve_data,
            "prc": pr_curve_data
        }})

    return (
        accuracy_list, precision_list, recall_list, f1_list, specificity_list, mcc_list,
        auroc_list, auprc_list, roc_pr_curve_data_dict
    )


def set_compare_score(adata_file: str, clusters: str = "cell_type", filename: str = "trait_score.txt"):
    # read file
    # noinspection DuplicatedCode
    adata = sciv.fl.read_h5ad(adata_file)
    adata = adata[:, trait_list].copy()
    adata.var.rename_axis("index", inplace=True)
    adata_var = pd.merge(adata.var, trait_info, left_on="id", right_on="f_trait_code", how="inner")
    adata_var["id"] = adata_var["f_trait_abbr"].astype(str) + ", " + adata_var["f_author"].astype(str)
    adata_var.index = adata_var["id"].astype(str)
    adata.var = adata_var
    print(adata)

    # Set scores
    results = {}

    pool = Pool(processes=4)

    for info, param in {
        "scavenge": (adata, None, clusters, False),
        "gchromvar": (adata, "gchromvar", clusters, False),
        "scavenge_en": (adata, "scavenge_enrichment", clusters, True)
    }.items():
        result = pool.apply_async(get_score, param)
        results.update({info: result})

    pool.close()
    pool.join()

    adata.uns["score"] = {}
    new_cols = {}

    for info, result in results.items():
        (
            accuracy_list, precision_list, recall_list, f1_list, specificity_list, mcc_list,
            auroc_list, auprc_list, roc_pr_curve_data_dict
         ) = result.get()
        new_cols[f"{info}_accuracy"] = accuracy_list
        new_cols[f"{info}_precision"] = precision_list
        new_cols[f"{info}_recall"] = recall_list
        new_cols[f"{info}_f1"] = f1_list
        new_cols[f"{info}_specificity"] = specificity_list
        new_cols[f"{info}_mcc"] = mcc_list
        new_cols[f"{info}_auroc"] = auroc_list
        new_cols[f"{info}_auprc"] = auprc_list
        adata.uns["score"][info] = roc_pr_curve_data_dict

    adata.var = pd.concat([adata.var, pd.DataFrame(new_cols, index=adata.var.index)], axis=1)

    for col in adata.var.columns:
        if adata.var[col].dtype == 'object':
            adata.var[col] = adata.var[col].fillna('').astype(str)

    print(adata)

    sciv.fl.save_h5ad(
        adata,
        os.path.join(os.path.dirname(adata_file), os.path.splitext(os.path.basename(adata_file))[0] + "_metrics.h5ad")
    )

    adata.var.to_csv(os.path.join(os.path.dirname(adata_file), filename), sep="\t", index=False)


def set_score(adata_file: str, clusters: str = "cell_type", filename: str = "trait_score.txt") -> DataFrame:
    # noinspection DuplicatedCode
    adata = sciv.fl.read_h5ad(adata_file)
    adata = adata[:, trait_list].copy()
    adata.var.rename_axis("index", inplace=True)
    adata_var = pd.merge(adata.var, trait_info, left_on="id", right_on="f_trait_code", how="inner")
    adata_var["id"] = adata_var["f_trait_abbr"].astype(str) + ", " + adata_var["f_author"].astype(str)
    adata_var.index = adata_var["id"].astype(str)
    adata.var = adata_var
    print(adata)

    results = {}

    pool = Pool(processes=16)

    for info, param in {
        method_name: (adata, None, clusters, False),
        f"{method_name}_ncw": (adata, "trs_ncw", clusters, False),
        f"{method_name}_nsw": (adata, "trs_nsw", clusters, False),
        f"{method_name}_ncsw": (adata, "trs_ncsw", clusters, False),
        f"{method_name}_m_knn": (adata, "trs_m_knn", clusters, False),
        "benchmark": (adata, "benchmark", clusters, False),
        f"{method_name}_en": (adata, "tre", clusters, True),
        f"{method_name}_en_ncw": (adata, "tre_ncw", clusters, True),
        f"{method_name}_en_nsw": (adata, "tre_nsw", clusters, True),
        f"{method_name}_en_ncsw": (adata, "tre_ncsw", clusters, True),
        f"{method_name}_en_m_knn": (adata, "tre_m_knn", clusters, True)
    }.items():
        result = pool.apply_async(get_score, param)
        results.update({info: result})

    pool.close()
    pool.join()

    adata.uns["score"] = {}
    new_cols = {}

    for info, result in results.items():
        (
            accuracy_list, precision_list, recall_list, f1_list, specificity_list, mcc_list,
            auroc_list, auprc_list, roc_pr_curve_data_dict
         ) = result.get()
        new_cols[f"{info}_accuracy"] = accuracy_list
        new_cols[f"{info}_precision"] = precision_list
        new_cols[f"{info}_recall"] = recall_list
        new_cols[f"{info}_f1"] = f1_list
        new_cols[f"{info}_specificity"] = specificity_list
        new_cols[f"{info}_mcc"] = mcc_list
        new_cols[f"{info}_auroc"] = auroc_list
        new_cols[f"{info}_auprc"] = auprc_list
        adata.uns["score"][info] = roc_pr_curve_data_dict

    adata.var = pd.concat([adata.var, pd.DataFrame(new_cols, index=adata.var.index)], axis=1)

    for col in adata.var.columns:
        if adata.var[col].dtype == 'object':
            adata.var[col] = adata.var[col].fillna('').astype(str)

    print(adata)

    sciv.fl.save_h5ad(
        adata,
        os.path.join(os.path.dirname(adata_file), os.path.splitext(os.path.basename(adata_file))[0] + "_metrics.h5ad")
    )

    adata.var.to_csv(os.path.join(os.path.dirname(adata_file), filename), sep="\t", index=False)
    return adata.var


def create_method_score(score1: str, score2: str) -> AnnData:
    score_list = ["accuracy", "precision", "recall", "f1", "specificity", "mcc", "auroc", "auprc"]

    self_method_list = [
        method_name, f"{method_name}_ncw", f"{method_name}_nsw", f"{method_name}_ncsw", f"{method_name}_m_knn",
        "benchmark", f"{method_name}_en", f"{method_name}_en_ncw", f"{method_name}_en_nsw", f"{method_name}_en_ncsw",
        f"{method_name}_en_m_knn"
    ]

    compare_method_list = ["gchromvar", "scavenge", "scavenge_en"]

    self_method_columns = ["id", "pp_sum", "pp_mean", "count", "labels", "seed_cell_threshold", "seed_cell_threshold_nw"]
    self_method_score_list = []

    for _method_ in self_method_list:

        for _score_ in score_list:
            self_method_score_list.append(f"{_method_}_{_score_}")

    self_method_columns.extend(self_method_score_list)

    scavenge_columns = ["id"]
    scavenge_score_list = []

    for _method_ in compare_method_list:

        for _score_ in score_list:
            scavenge_score_list.append(f"{_method_}_{_score_}")

    scavenge_columns.extend(scavenge_score_list)

    # read file
    self_method = pd.read_table(score1)[self_method_columns]
    scavenge = pd.read_table(score2)[scavenge_columns]
    method_score = pd.merge(self_method, scavenge, how="inner", on="id")

    _method_trait_info_ = method_score[["id", "pp_sum", "pp_mean", "count", "labels", "seed_cell_threshold", "seed_cell_threshold_nw"]]
    _method_trait_info_.index = _method_trait_info_["id"].astype(str)

    method_score_names = []
    method_score_names.extend(self_method_score_list)
    method_score_names.extend(scavenge_score_list)

    score_capitalize_list = ["Accuracy", "Precision", "Recall", "F1", "Specificity", "MCC", "auROC", "auPRC"]

    score_labels = []

    for _ in range(len(self_method_list) + len(compare_method_list)):
        score_labels.extend(score_capitalize_list)

    all_method_list: list[str] = []
    all_method_list.extend(self_method_list)
    all_method_list.extend(compare_method_list)

    is_en = []

    for _method_ in all_method_list:
        _is_en_ = _method_.find("en")
        is_en.extend([_is_en_ for _ in score_list])

    all_method_capitalize_list = [
        method_name, f"{method_name}_ncw", f"{method_name}_nsw", f"{method_name}_ncsw", f"{method_name}_m_knn",
        "Benchmark", f"{method_name}_en", f"{method_name}_en_ncw", f"{method_name}_en_nsw", f"{method_name}_en_ncsw",
        f"{method_name}_en_m_knn", "g-chromVAR", "SCAVENGE", "SCAVENGE_en"
    ]

    method_score_sub_labels = []

    for _method_ in all_method_capitalize_list:
        method_score_sub_labels.extend([_method_ for _ in score_list])

    all_method_capitalize_belonging_list = [
        method_name, method_name, method_name, method_name, method_name,
        "Benchmark", method_name, method_name, method_name, method_name,
        method_name, "g-chromVAR", "SCAVENGE", "SCAVENGE"
    ]

    method_score_labels = []

    for _method_ in all_method_capitalize_belonging_list:
        method_score_labels.extend([_method_ for _ in score_list])

    log("simulate").info(f"Method score type len: {len(method_score_names)}")

    score_data = method_score[method_score_names]

    matrix = np.array(score_data.values)
    log("simulate").info(f"score matrix: {matrix.shape}")
    matrix_sum = matrix.sum(axis=0)
    matrix_mean = matrix.mean(axis=0)

    method_info = pd.DataFrame(
        {
            "name": method_score_names,
            "label": method_score_labels,
            "score_labels": score_labels,
            "sub_label": method_score_sub_labels,
            "score_mean": matrix_mean,
            "score_sum": matrix_sum,
            "is_en": is_en
        }
    )
    method_info["id"] = method_info["name"]
    method_info.index = method_info["id"].astype(str)

    score_adata = AnnData(matrix, obs=_method_trait_info_, var=method_info)
    print(score_adata)
    return score_adata


def create_method_score_group(score_adata) -> AnnData:

    method_score_group_names = [
        method_name,
        f"{method_name}_ncw",
        f"{method_name}_nsw",
        f"{method_name}_ncsw",
        f"{method_name}_m_knn",
        "Benchmark",
        f"{method_name}_en",
        f"{method_name}_en_ncw",
        f"{method_name}_en_nsw",
        f"{method_name}_en_ncsw",
        f"{method_name}_en_m_knn",
        "g-chromVAR",
        "SCAVENGE",
        "SCAVENGE_en",
    ]

    method_score_group_labels = [
        method_name,
        method_name,
        method_name,
        method_name,
        method_name,
        "Benchmark",
        method_name,
        method_name,
        method_name,
        method_name,
        method_name,
        "g-chromVAR",
        "SCAVENGE",
        "SCAVENGE",
    ]

    score_adata_group = sciv.pp.adata_group(score_adata, "sub_label", axis=0, method=("mean", "sum", "median", "max", "min"))
    score_adata_group = score_adata_group[:, method_score_group_names]
    score_adata_group.var["label"] = method_score_group_labels
    print(score_adata_group)

    return score_adata_group


def score_stability(files: dict, _trait_list_: list = None) -> Tuple[AnnData, DataFrame]:
    noise_keys = list(files.keys())
    noise_keys.sort()

    adata = sciv.fl.read_h5ad(files[noise_keys[0]])
    var = adata.var
    matrix = np.zeros((len(noise_keys), adata.shape[1]))
    matrix_min = np.zeros((len(noise_keys), adata.shape[1]))
    matrix_max = np.zeros((len(noise_keys), adata.shape[1]))

    data_list: list = []

    for i in range(len(noise_keys)):
        adata_i = sciv.fl.read_h5ad(files[noise_keys[i]])

        if _trait_list_ is not None:
            adata_i = adata_i[_trait_list_, :]

        map_df = sciv.pp.adata_map_df(adata_i, column="value")
        map_df.insert(0, "noise", noise_keys[i])
        data_list.append(map_df)
        matrix[i, :] = to_dense(adata_i.X, is_array=True).mean(axis=0).flatten()
        matrix_min[i, :] = to_dense(adata_i.X, is_array=True).min(axis=0).flatten()
        matrix_max[i, :] = to_dense(adata_i.X, is_array=True).max(axis=0).flatten()

    data = pd.concat(data_list, axis=0)

    obs = pd.DataFrame(noise_keys, columns=["noise"])
    obs["id"] = obs["noise"]
    obs.index = obs["id"].astype(str)
    obs.index.name = "index"

    ann_data = AnnData(to_sparse(matrix), obs=obs, var=var)
    ann_data.layers["min"] = to_sparse(matrix_min)
    ann_data.layers["max"] = to_sparse(matrix_max)

    return ann_data, data


def subset_and_sort_adata(
    adata: AnnData,
    column: str,
    target_list: list[str]
) -> AnnData:
    """
    根据 var 中的某一列筛选 AnnData，并严格按照 target_list 的顺序进行排序。

    Parameters:
    -----------
    adata : ad.AnnData
        输入的 AnnData 对象。
    column : str
        var 表中用于筛选和排序的列名 (例如 "score_labels")。
    target_list : list[str]
        期望保留且作为排序依据的列表 (例如 indicator_list)。

    Returns:
    --------
    ad.AnnData
        筛选并排序后的 AnnData 对象。
    """
    # 1. 基础校验
    if column not in adata.var.columns:
        raise ValueError(f"列 '{column}' 不存在于 adata.var 中。可用的列有: {list(adata.var.columns)}")

    if not target_list:
        raise ValueError("target_list 不能为空。")

    # 2. 筛选出在 target_list 中的行，并 copy 避免 SettingWithCopyWarning
    temp_var = adata.var[adata.var[column].isin(target_list)].copy()

    if temp_var.empty:
        raise ValueError(f"在 adata.var['{column}'] 中未找到与 target_list 匹配的任何数据。")

    # 3. 将目标列转为 Categorical 类型，强制按照 target_list 的顺序排列
    temp_var[column] = pd.Categorical(
        temp_var[column],
        categories=target_list,
        ordered=True
    )

    # 4. 排序并获取排序后的索引 (即特征名/基因名)
    sorted_indices = temp_var.sort_values(column).index

    # 5. 使用排序后的索引切片原 AnnData
    adata_sorted = adata[:, sorted_indices].copy()

    return adata_sorted


def plot(score_file: str, score_group_file: str, name: str, output: str, callback=None):
    data = sciv.fl.read_h5ad(score_file)
    data = subset_and_sort_adata(data, "score_labels", indicator_list)
    data_group = sciv.fl.read_h5ad(score_group_file)

    if callback is not None:
        data = callback(data_group, data)

    new_output = os.path.join(output, name)
    file.makedirs(new_output)

    df = sciv.pp.adata_map_df(data)
    df["score_labels"] = pd.Categorical(df["score_labels"], categories=indicator_list, ordered=True)
    df = df.sort_values(by="score_labels")

    sciv.ul.fig, sciv.ul.ax = plt.subplots(figsize=(4, 1.8))
    sciv.pl.bar_significance(
        df,
        x="score_labels",
        y="value",
        hue="sub_label",
        legend="Method",
        hue_order=self_legend_list,
        legend_list=self_legend_list,
        ci=95,
        test="Mann-Whitney",
        x_name="Indicator",
        y_name="Score",
        y_limit=(-0.03, 1),
        line_width=0.4,
        anchor=method_name,
        close=True,
        output=os.path.join(new_output, f"{name}_{method_name}.pdf")
    )
    sciv.ul.fig, sciv.ul.ax = plt.subplots(figsize=(2.3, 1.8))
    sciv.pl.bar_significance(
        df,
        x="score_labels",
        y="value",
        hue="sub_label",
        legend="Method",
        hue_order=self_en_legend_list,
        legend_list=self_en_legend_list,
        ci=95,
        test="Mann-Whitney",
        start_color_index=13,
        x_rotation=65,
        x_name="Indicator",
        y_name="Score",
        y_limit=(0, 1),
        line_width=0.4,
        anchor=f"{method_name}_en",
        close=True,
        output=os.path.join(new_output, f"{name}_{method_name}_en.pdf")
    )
    sciv.ul.fig, sciv.ul.ax = plt.subplots(figsize=(4.3, 1.8))
    sciv.pl.bar_significance(
        df,
        x="score_labels",
        y="value",
        hue="sub_label",
        legend="Method",
        hue_order=self_ablation_legend_list,
        legend_list=self_ablation_legend_list,
        ci=95,
        test="Mann-Whitney",
        cmap="Set2",
        start_color_index=3,
        x_name="Indicator",
        y_name="Score",
        y_limit=(0.55, 1),
        line_width=0.4,
        anchor=method_name,
        close=True,
        output=os.path.join(new_output, f"{name}_{method_name}_ablation.pdf")
    )
    sciv.ul.fig, sciv.ul.ax = plt.subplots(figsize=(4, 1.8))
    sciv.pl.box_group(
        df,
        x="score_labels",
        y="value",
        hue="sub_label",
        legend="Method",
        hue_order=self_ablation_legend_list,
        legend_list=self_ablation_legend_list,
        cmap="Set2",
        x_name="Indicator",
        y_name="Score",
        errorbar_color="red",
        y_limit=(-0.25, 1.05),
        line_width=0.4,
        close=True,
        output=os.path.join(new_output, f"{name}_{method_name}_ablation_box.pdf")
    )

    new_data: DataFrame = df[df["sub_label"].isin(self_ablation_legend_list)].copy()
    new_data["sub_label"] = pd.Categorical(new_data["sub_label"], categories=self_ablation_legend_list, ordered=True)
    new_data = new_data.sort_values(by="sub_label")
    palette_dict = {}
    for i, hue_type in enumerate(new_data["sub_label"].unique().tolist()):
        palette_dict.update({hue_type: sciv.ul.plot_color_types["Set2"][i]})

    sciv.ul.fig, sciv.ul.ax = plt.subplots(figsize=(3, 1.8))
    ax = sciv.pl.violin_significance(
        new_data,
        value="value",
        groupby="score_labels",
        hue="sub_label",
        palette=palette_dict,
        order_names=indicator_list,
        pairs=[
            ('sciv', 'sciv_m_knn'),
            ('sciv', 'sciv_nsw'),
            ('sciv', 'sciv_ncw'),
            ('sciv', 'sciv_ncsw')
        ],
        line_width=0.1,
        marker_size=0,
        strip_alpha=0,
        alpha=0.7,
        width=0.95,
        top_offset=1.2,
        inner=None,
        close=False
    )

    sciv.pl.box_group(
        new_data,
        x="score_labels",
        y="value",
        hue="sub_label",
        legend="Method",
        order_names=indicator_list,
        hue_order=self_ablation_legend_list,
        legend_list=self_ablation_legend_list,
        colors={
            "sciv": "#d9d9d9",  # 深灰
            "sciv_m_knn": "#d9d9d9",
            "sciv_nsw": "#d9d9d9",
            "sciv_ncw": "#d9d9d9",
            "sciv_ncsw": "#d9d9d9",
        },
        whis=1000,
        errorbar_color="red",
        errorbar_capsize=0.08,
        width=0.95,
        gap=0.15,
        line_width=0.4,
        boxprops={'facecolor': 'black', 'edgecolor': 'black', 'linewidth': 0.8, 'alpha': 0.3},  # 箱体
        medianprops={'color': '#FFF', 'linewidth': 0.6, 'alpha': 0.6},  # 中位数线
        whiskerprops={'color': 'black', 'linewidth': 0.2, 'alpha': 0.6},  # 须
        capprops={'color': 'black', 'linewidth': 0.2, 'alpha': 0.6},  # 端帽
        close=False
    )

    # 设置 x 轴标签
    labels = [item.get_text().split(',')[0] for item in ax.get_xticklabels()]
    ax.set_xticklabels(labels)

    # 绘制图例
    handles, labels = ax.get_legend_handles_labels()
    ax.legend(
        handles[:palette_dict.__len__()],
        labels[:palette_dict.__len__()],
        title="Method",
        fontsize=5,
        title_fontsize=5,
        bbox_to_anchor=(1.05, 1),
        loc='best',
        handlelength=1.5, # 色块长度（单位是字体大小的倍数）
        handleheight=0.5, # 色块高度
        labelspacing=0.1, # 图例条目之间的间距
        borderaxespad=0,
        columnspacing=0.5,
        alignment='left'
    )

    y_min, y_max = ax.get_ylim()
    ax.spines['left'].set_bounds(y_min, y_max + 0.03)
    ax.spines['right'].set_bounds(y_min, y_max + 0.03)

    sciv.ul.plot_end(
        title="Ablation experiments",
        x_name="Indicator",
        y_name="Score",
        output=os.path.join(new_output, f"{name}_{method_name}_ablation_violin_significance.pdf")
    )

    sciv.ul.fig, sciv.ul.ax = plt.subplots(figsize=(4.3, 1.8))
    sciv.pl.violin(
        new_data,
        value="value",
        groupby="score_labels",
        hue="sub_label",
        palette=palette_dict,
        x_name="Indicator",
        y_name="Score",
        line_width=0.4,
        output=os.path.join(new_output, f"{name}_{method_name}_ablation_violin.pdf")
    )
    sciv.ul.fig, sciv.ul.ax = plt.subplots(figsize=(3.5, 1.8))
    sciv.pl.bar_significance(
        df,
        x="score_labels",
        y="value",
        hue="sub_label",
        legend="Method",
        hue_order=self_en_ablation_legend_list,
        legend_list=self_en_ablation_legend_list,
        ci=95,
        cmap="Set2",
        start_color_index=3,
        y_limit=(0, 1),
        x_name="Indicator",
        y_name="Score",
        line_width=0.4,
        close=True,
        output=os.path.join(new_output, f"{name}_{method_name}_en_ablation.pdf")
    )
    # noinspection DuplicatedCode
    sciv.ul.fig, sciv.ul.ax = plt.subplots(figsize=(4.5, 1.8))
    sciv.pl.bar_significance(
        df,
        x="score_labels",
        y="value",
        hue="sub_label",
        legend="Method",
        hue_order=self_all_legend_list,
        legend_list=self_all_legend_list,
        ci=95,
        y_limit=(-0.03, 1),
        x_name="Indicator",
        y_name="Score",
        line_width=0.4,
        close=True,
        output=os.path.join(new_output, f"{name}_{method_name}_all_ablation.pdf")
    )
    sciv.ul.fig, sciv.ul.ax = plt.subplots(figsize=(4.5, 1.8))
    sciv.pl.bar_significance(
        df,
        x="score_labels",
        y="value",
        hue="sub_label",
        legend="Method",
        hue_order=self_en_all_legend_list,
        legend_list=self_en_all_legend_list,
        ci=95,
        y_limit=(0, 1),
        x_name="Indicator",
        y_name="Score",
        line_width=0.4,
        close=True,
        output=os.path.join(new_output, f"{name}_{method_name}_en_all_ablation.pdf")
    )

    # score_group = data_group[data_group.obs.sort_values("labels").index]
    # sciv.ul.fig, sciv.ul.ax = plt.subplots(figsize=(15, 10))
    # sciv.pl.heatmap(score_group, annot=True, x_name="Indicator", y_name="Trait", output=os.path.join(new_output, f"{name}_mean_heatmap.pdf"))
    # sciv.ul.fig, sciv.ul.ax = plt.subplots(figsize=(15, 10))
    # sciv.pl.heatmap(score_group, layer="sum", annot=True, x_name="Indicator", y_name="Trait", output=os.path.join(new_output, f"{name}_sum_heatmap.pdf"))

    # trait
    traits_order = {t: traits.index(t) for t in traits}

    df_trait_sort = df[df["x_index"].isin(traits)]
    df_trait_sort.sort_values(by='x_index', key=lambda x: x.map(traits_order), inplace=True)
    df_trait_sort_bar = df_trait_sort.copy()
    df_trait_sort_bar["Method"] = pd.Categorical(df_trait_sort_bar["sub_label"], categories=self_legend_list, ordered=True)
    df_trait_sort_bar = df_trait_sort_bar.sort_values(by="Method", kind='mergesort')
    print(df_trait_sort_bar)

    sciv.ul.fig, sciv.ul.ax = plt.subplots(figsize=(3.7, 1.8))
    sciv.pl.bar_significance(
        df_trait_sort_bar,
        x="x_index",
        y="value",
        hue="sub_label",
        legend="Method",
        legend_list=self_legend_list,
        ci=95,
        y_limit=(-0.03, 1),
        x_rotation=65,
        x_name="Trait",
        y_name="Score",
        line_width=0.4,
        close=True,
        output=os.path.join(new_output, f"{name}_{method_name}_traits.pdf")
    )

    df_trait_sort_bar = df_trait_sort.copy()
    df_trait_sort_bar["Method"] = pd.Categorical(df_trait_sort_bar["sub_label"], categories=self_en_legend_list, ordered=True)
    df_trait_sort_bar = df_trait_sort_bar.sort_values(by="Method", kind='mergesort')
    sciv.ul.fig, sciv.ul.ax = plt.subplots(figsize=(2, 1.8))
    sciv.pl.bar_significance(
        df_trait_sort_bar,
        x="x_index",
        y="value",
        hue="sub_label",
        legend="Method",
        legend_list=self_en_legend_list,
        ci=95,
        start_color_index=13,
        x_rotation=65,
        x_name="Trait",
        y_name="Score",
        line_width=0.4,
        y_limit=(0, 1),
        close=True,
        output=os.path.join(new_output, f"{name}_{method_name}_en_traits.pdf")
    )


def plot_noise(adata_file: str, data_file: str, name: str, output: str):

    adata = sciv.fl.read_h5ad(adata_file)
    _stability_data_ = pd.read_table(data_file, header=0)

    new_output = os.path.join(output, name)
    file.makedirs(new_output)

    sciv.ul.fig, sciv.ul.ax = plt.subplots(figsize=(4.25, 3.2))
    sciv.pl.heatmap(
        adata.T,
        square=False,
        annot=True,
        x_name="Noise",
        y_name="Indicator",
        close=True,
        output=os.path.join(new_output, f"score_noise_mean_heatmap.pdf")
    )

    # need_stability_data = _stability_data_[_stability_data_["noise"] <= 0.85]
    x_ticks = np.round(np.linspace(0, 0.95, 20), 2)
    sciv.ul.fig, sciv.ul.ax = plt.subplots(figsize=(3, 2))
    sciv.pl.line(
        _stability_data_,
        x="noise",
        y="value",
        label="sub_label",
        x_ticks=x_ticks,
        x_name="Noise",
        y_name="Score",
        legend="Method",
        legend_list=self_legend_list,
        output=os.path.join(new_output, f"score_noise_{method_name}.pdf")
    )
    sciv.ul.fig, sciv.ul.ax = plt.subplots(figsize=(3, 2))
    sciv.pl.line(
        _stability_data_,
        x="noise",
        y="value",
        label="sub_label",
        x_ticks=x_ticks,
        y_limit=(0, 1),
        x_name="Noise",
        y_name="Score",
        legend="Method",
        legend_list=self_en_legend_list,
        start_color_index=13,
        output=os.path.join(new_output, f"score_noise_{method_name}_en.pdf")
    )
    sciv.ul.fig, sciv.ul.ax = plt.subplots(figsize=(3, 2))
    sciv.pl.line(
        _stability_data_,
        x="noise",
        y="value",
        label="sub_label",
        x_ticks=x_ticks,
        y_limit=(0, 1),
        x_name="Noise",
        y_name="Score",
        legend="Method",
        legend_list=self_ablation_legend_list,
        cmap="Set2",
        start_color_index=3,
        output=os.path.join(new_output, f"score_noise_{method_name}_ablation.pdf")
    )
    sciv.ul.fig, sciv.ul.ax = plt.subplots(figsize=(3, 2))
    sciv.pl.line(
        _stability_data_,
        x="noise",
        y="value",
        label="sub_label",
        x_ticks=x_ticks,
        x_name="Noise",
        y_name="Score",
        legend="Method",
        legend_list=self_all_legend_list,
        output=os.path.join(new_output, f"score_noise_{method_name}_all.pdf")
    )
    sciv.ul.fig, sciv.ul.ax = plt.subplots(figsize=(3, 2))
    sciv.pl.line(
        _stability_data_,
        x="noise",
        y="value",
        label="sub_label",
        x_ticks=x_ticks,
        y_limit=(0, 1),
        x_name="Noise",
        y_name="Score",
        legend="Method",
        legend_list=self_en_ablation_legend_list,
        cmap="Set2",
        start_color_index=3,
        output=os.path.join(new_output, f"score_noise_{method_name}_en_ablation.pdf")
    )
    sciv.ul.fig, sciv.ul.ax = plt.subplots(figsize=(3, 2))
    sciv.pl.line(
        _stability_data_,
        x="noise",
        y="value",
        label="sub_label",
        x_ticks=x_ticks,
        x_name="Noise",
        y_name="Score",
        legend="Method",
        legend_list=self_en_all_legend_list,
        output=os.path.join(new_output, f"score_noise_{method_name}_en_all.pdf")
    )


def variant_size_plot(score_group_file: str, output: str, threshold: float = 0, variant_sizes: list = None):

    new_output = os.path.join(output, "variant_size")
    file.makedirs(new_output)

    data_group = sciv.fl.read_h5ad(score_group_file)

    self_value = sciv.ul.to_dense(data_group[:, method_name].X, is_array=True).flatten()
    scavenge_value = sciv.ul.to_dense(data_group[:, "SCAVENGE"].X, is_array=True).flatten()
    gchromvar_value = sciv.ul.to_dense(data_group[:, "g-chromVAR"].X, is_array=True).flatten()
    data_group = data_group[((self_value > threshold) | (scavenge_value > threshold) | (gchromvar_value > threshold)), :]

    _traits_info_ = data_group.obs.copy()
    print(_traits_info_.columns)

    if variant_sizes is None:
        variant_sizes = range(50, 1001, 50)

    score_group_data_list = []

    for variant_size in variant_sizes:
        print(f"Starting (variant size: {variant_size})")
        traits_info_need = _traits_info_[_traits_info_["count"] >= variant_size]
        score_group_need = data_group[traits_info_need.index, :]
        score_group_data = sciv.pp.adata_map_df(score_group_need)
        score_group_data["variant_size"] = variant_size
        score_group_data_list.append(score_group_data)

    score_group_all_data = pd.concat(score_group_data_list, axis=0, ignore_index=True)

    sciv.ul.fig, sciv.ul.ax = plt.subplots(figsize=(7, 2))
    sciv.pl.line(
        score_group_all_data,
        x="variant_size",
        y="value",
        label="sub_label",
        x_ticks=np.array(variant_sizes),
        x_name="Minimum number of variants",
        x_name_rotation=0,
        y_name="Score",
        legend="Method",
        legend_list=self_legend_list,
        output=os.path.join(new_output, f"score_variant_size_{method_name}_{threshold}.pdf")
    )


def score_trait_count(score_group_file: str, output: str, threshold: float = 0, variant_size: int = 0):
    new_output = os.path.join(output, "variant_size")
    file.makedirs(new_output)

    data_group = sciv.fl.read_h5ad(score_group_file)

    self_value = sciv.ul.to_dense(data_group[:, method_name].X, is_array=True).flatten()
    scavenge_value = sciv.ul.to_dense(data_group[:, "SCAVENGE"].X, is_array=True).flatten()
    gchromvar_value = sciv.ul.to_dense(data_group[:, "g-chromVAR"].X, is_array=True).flatten()

    gchromvar_value_max = gchromvar_value.max()
    print(f"g-chromVAR max value: {gchromvar_value_max}")

    self_data = data_group[(self_value > threshold) & (data_group.obs["count"] > variant_size), :].obs_names.tolist()
    scavenge_data = data_group[(scavenge_value > threshold) & (data_group.obs["count"] > variant_size), :].obs_names.tolist()
    gchromvar_data = data_group[(gchromvar_value > threshold) & (data_group.obs["count"] > variant_size), :].obs_names.tolist()

    if gchromvar_value_max >= threshold:
        sciv.ul.fig, sciv.ul.ax = plt.subplots(figsize=(2, 2))
        sciv.pl.venn_three(
            set1=self_data,
            set2=scavenge_data,
            set3=gchromvar_data,
            name1=method_name.upper(),
            name2="SCAVENGE",
            name3="g-chromVAR",
            output=os.path.join(new_output, f"score_trait_count_{method_name}_{threshold}_{variant_size}.pdf")
        )
    else:
        sciv.ul.fig, sciv.ul.ax = plt.subplots(figsize=(2, 2))
        sciv.pl.venn_two(
            set1=self_data,
            set2=scavenge_data,
            name1=method_name.upper(),
            name2="SCAVENGE",
            output=os.path.join(new_output, f"score_trait_count_{method_name}_{threshold}_{variant_size}.pdf")
        )


def score_trait_advantage_count(score_group_file: str, output: str, threshold: float = 0, variant_size: int = 0):
    new_output = os.path.join(output, "variant_size")
    file.makedirs(new_output)

    data_group = sciv.fl.read_h5ad(score_group_file)

    self_value = sciv.ul.to_dense(data_group[:, method_name].X, is_array=True).flatten()
    scavenge_value = sciv.ul.to_dense(data_group[:, "SCAVENGE"].X, is_array=True).flatten()
    gchromvar_value = sciv.ul.to_dense(data_group[:, "g-chromVAR"].X, is_array=True).flatten()
    data_group = data_group[((self_value > threshold) | (scavenge_value > threshold) | (gchromvar_value > threshold)) & (data_group.obs["count"] > variant_size), :]

    self_value = sciv.ul.to_dense(data_group[:, method_name].X, is_array=True).flatten()
    scavenge_value = sciv.ul.to_dense(data_group[:, "SCAVENGE"].X, is_array=True).flatten()
    gchromvar_value = sciv.ul.to_dense(data_group[:, "g-chromVAR"].X, is_array=True).flatten()

    _size1_ = np.count_nonzero(self_value >= scavenge_value)
    _size2_ = np.count_nonzero(self_value >= gchromvar_value)

    sciv.ul.fig, sciv.ul.ax = plt.subplots(figsize=(2, 2))
    sciv.pl.pie(
        [_size1_, self_value.size - _size1_],
        labels=[method_name.upper(), "SCAVENGE"],
        colors=["#66c2a5", "#fc8d62"],
        output=os.path.join(new_output, f"score_trait_advantage_{method_name}_scavenge_{threshold}_{variant_size}.pdf")
    )

    sciv.ul.fig, sciv.ul.ax = plt.subplots(figsize=(2, 2))
    sciv.pl.pie(
        [_size2_, self_value.size - _size2_],
        labels=[method_name.upper(), "g-chromVAR"],
        colors=["#66c2a5", "#fc8d62"],
        output=os.path.join(new_output, f"score_trait_advantage_{method_name}_gchromvar_{threshold}_{variant_size}.pdf")
    )


if __name__ == '__main__':
    print("run...")

    file = file_method("compare")

    method_name: str = "sciv"

    # base_path: str = "/public/home/lcq/yuzhengmin/data/keti"
    # base_path: str = "/work/home/ac1dyrvmyl/keti"
    base_path: str = "/mnt/h/keti"
    # base_path: str = "H:/keti"

    sciv_path: str = f"{base_path}/topic/result/GSE139369_ELM_sim_6"
    plot_path: str = f"{base_path}/topic/plot/GSE139369_ELM_sim_6"
    compare_path: str = f"{base_path}/topic/comparison_result/sc_variant/scATAC"

    # read trait information
    trait_path: str = f"{base_path}/project_code/sciv_reproducibility/simulate/PBMC/journal/cell_type6/data"
    trait_info = pd.read_excel(os.path.join(trait_path, "traits.xlsx"), sheet_name="Loop4")
    trait_info.index = trait_info["f_trait_abbr"].astype(str) + ", " + trait_info["f_author"].astype(str)

    # ['CD4', 'CD8', 'Ery', 'Mono', 'B', 'NK']
    trait_cluster_map: dict = dict(zip(trait_info.index, [t.split(",") if len(t.split(",")) > 1 else t for t in trait_info["f_cell_type_map"]]))

    trait_list: list = list(trait_info["f_trait_code"])
    trait_id_list: list = list(trait_info.index)

    """
    `set_score`:
        View information on your own method related indicators.
    `set_compare_score`:
        Comparative methods: `SCAVENGE`, `g-chromVAR`
        View the relevant indicators for each trait based on the simulation data results.
    Calculate relevant indicator information: "Accuracy", "F1", "Specificity", "MCC", "auROC", "auPRC"
    """

    # Noise effect data
    noise_rates = np.array(range(0, 10)) / 10

    # for noise in noise_rates:
    #     noise = "0" if noise == 0.0 else str(noise)
    #     set_score(adata_file=f"{sciv_path}/noise_{noise}/data/trs.h5ad")
    #     set_compare_score(adata_file=f"{compare_path}/GSE139369_ELM_sim_6_{noise}/GSE139369_ELM_sim_6_trs_{noise}.h5ad")
    #
    #     score = create_method_score(
    #         score1=f"{sciv_path}/noise_{noise}/data/trait_score.txt",
    #         score2=f"{compare_path}/GSE139369_ELM_sim_6_{noise}/trait_score.txt"
    #     )
    #     sciv.fl.save_h5ad(score, f"{sciv_path}/noise_{noise}/data/trs_method_score.h5ad")

    indicator_list: list[str] = ["F1", "auPRC", "auROC", "MCC"]

    for noise in noise_rates:
        noise = "0" if noise == 0.0 else str(noise)
        score = sciv.fl.read_h5ad(f"{sciv_path}/noise_{noise}/data/trs_method_score.h5ad")
        score = subset_and_sort_adata(score, "score_labels", indicator_list)
        score_group = create_method_score_group(score)
        sciv.fl.save_h5ad(score_group, f"{sciv_path}/noise_{noise}/data/trs_method_score_group.h5ad")

    score_group_files = {}

    for noise in noise_rates:
        noise = "0" if noise == 0.0 else str(noise)
        score_group_files.update({noise: f"{sciv_path}/noise_{noise}/data/trs_method_score_group.h5ad"})

    stability_adata, stability_data = score_stability(score_group_files)
    sciv.fl.save_h5ad(stability_adata, f"{sciv_path}/trs_method_score_stability_loop4.h5ad")
    stability_data.to_csv(f"{sciv_path}/trs_method_score_stability_loop4.txt", sep="\t", index=False)

    del stability_data, stability_adata

    """
    Plot
    """

    legend_list = [
        method_name,
        f'{method_name}_m_knn',
        f'{method_name}_ncw',
        f'{method_name}_nsw',
        f'{method_name}_ncsw',
        f'{method_name}_en',
        f'{method_name}_en_m_knn',
        f'{method_name}_en_ncw',
        f'{method_name}_en_nsw',
        f'{method_name}_en_ncsw',
        'SCAVENGE_en', 'SCAVENGE', 'g-chromVAR', 'Benchmark'
    ]
    self_legend_list = [method_name, "SCAVENGE", "g-chromVAR", "Benchmark"]
    self_en_legend_list = [f"{method_name}_en", "SCAVENGE_en"]

    self_ablation_legend_list = [
        method_name, f"{method_name}_m_knn", f"{method_name}_nsw", f"{method_name}_ncw", f"{method_name}_ncsw"
    ]
    self_all_legend_list = [
        method_name, f"{method_name}_m_knn", f"{method_name}_nsw", f"{method_name}_ncw", f"{method_name}_ncsw",
        "g-chromVAR", "SCAVENGE", "Benchmark"
    ]

    self_en_ablation_legend_list = [
        f"{method_name}_en",
        f"{method_name}_en_m_knn",
        f"{method_name}_en_ncw",
        f"{method_name}_en_nsw",
        f"{method_name}_en_ncsw"
    ]
    self_en_all_legend_list = [
        f"{method_name}_en",
        f"{method_name}_en_m_knn",
        f"{method_name}_en_ncw",
        f"{method_name}_en_nsw",
        f"{method_name}_en_ncsw",
        "SCAVENGE_en"
    ]

    show_legend_list = {
        "all": legend_list,
        method_name: self_legend_list,
        f"{method_name}_en": self_en_legend_list,
        f"{method_name}_ablation": self_ablation_legend_list,
        f"{method_name}_all_ablation": self_all_legend_list,
        f"{method_name}_en_ablation": self_en_ablation_legend_list,
        f"{method_name}_en_all_ablation": self_en_all_legend_list,
    }

    def _loop_(data_group, data, threshold: float, variant_size: int):
        self_value = sciv.ul.to_dense(data_group[:, method_name].X, is_array=True).flatten()
        scavenge_value = sciv.ul.to_dense(data_group[:, "SCAVENGE"].X, is_array=True).flatten()
        gchromvar_value = sciv.ul.to_dense(data_group[:, "g-chromVAR"].X, is_array=True).flatten()
        data_loop = data[((self_value > threshold) | (scavenge_value > threshold) | (gchromvar_value > threshold))
                         & (data_group.obs["count"] > variant_size), :]
        loop_traits = pd.merge(data_loop.obs, trait_info, left_index=True, right_index=True, how="inner")
        loop_traits = loop_traits[trait_info.columns]
        loop_traits.to_excel(os.path.join(trait_path, f"traits_{threshold}_{variant_size}.xlsx"), index=False)
        return data_loop


    threshold_value: float = 0.5
    variant_size_value: int = 50

    variant_size_list: list = list(range(0, 51, 10))
    variant_size_list.extend(list(range(50, 1001, 50)))

    variant_size_plot(
        score_group_file=f"{sciv_path}/noise_0/data/trs_method_score_group.h5ad",
        output=f"{plot_path}/compare",
        variant_sizes=variant_size_list
    )

    variant_size_plot(
        score_group_file=f"{sciv_path}/noise_0/data/trs_method_score_group.h5ad",
        output=f"{plot_path}/compare",
        threshold=threshold_value,
        variant_sizes=variant_size_list
    )

    score_trait_count(
        score_group_file=f"{sciv_path}/noise_0/data/trs_method_score_group.h5ad",
        output=f"{plot_path}/compare",
        threshold=threshold_value,
        variant_size=0
    )

    score_trait_count(
        score_group_file=f"{sciv_path}/noise_0/data/trs_method_score_group.h5ad",
        output=f"{plot_path}/compare",
        threshold=threshold_value,
        variant_size=variant_size_value
    )

    score_trait_advantage_count(
        score_group_file=f"{sciv_path}/noise_0/data/trs_method_score_group.h5ad",
        output=f"{plot_path}/compare"
    )

    score_trait_advantage_count(
        score_group_file=f"{sciv_path}/noise_0/data/trs_method_score_group.h5ad",
        output=f"{plot_path}/compare",
        threshold=threshold_value
    )

    score_trait_advantage_count(
        score_group_file=f"{sciv_path}/noise_0/data/trs_method_score_group.h5ad",
        output=f"{plot_path}/compare",
        threshold=threshold_value,
        variant_size=variant_size_value
    )


    def _loop5_(data_group, data):
        return _loop_(data_group, data, threshold_value, variant_size_value)


    traits = [
        "CD14+_GD01927, Orrù V. et al",
        "RBC, Wang, Q.S. et al.",
        "CD8+_GD01821, Orrù V. et al",
        "CD4+_GD01640, Orrù V. et al",
        "B_GD01625, Orrù V. et al"
    ]

    plot(
        score_file=f"{sciv_path}/noise_0/data/trs_method_score.h5ad",
        score_group_file=f"{sciv_path}/noise_0/data/trs_method_score_group.h5ad",
        name="score",
        output=f"{plot_path}/compare"
    )

    # This result plots are the main text images of the article
    plot(
        score_file=f"{sciv_path}/noise_0/data/trs_method_score.h5ad",
        score_group_file=f"{sciv_path}/noise_0/data/trs_method_score_group.h5ad",
        name="score_loop5",
        output=f"{plot_path}/compare",
        callback=_loop5_
    )

    """
    Group each rate and form the resulting results.
    """

    trait_good_data = pd.read_excel(f"{trait_path}/traits_{threshold_value}_{variant_size_value}.xlsx")
    trait_good_list = trait_good_data["f_trait_abbr"].astype(str) + ", " + trait_good_data["f_author"].astype(str)

    stability_adata, stability_data = score_stability(score_group_files, trait_good_list)
    sciv.fl.save_h5ad(stability_adata, f"{sciv_path}/trs_method_score_stability_loop5.h5ad")
    stability_data.to_csv(f"{sciv_path}/trs_method_score_stability_loop5.txt", sep="\t", index=False)

    del stability_data, stability_adata

    """
    rate plot
    """

    for sheet_name in ["loop4", "loop5"]:
        plot_noise(
            adata_file=f"{sciv_path}/trs_method_score_stability_{sheet_name}.h5ad",
            data_file=f"{sciv_path}/trs_method_score_stability_{sheet_name}.txt",
            name=f"score_stability_{sheet_name}",
            output=f"{plot_path}/compare"
        )

    def _loop5_noise_(_, data):
        return data[trait_good_list, :]

    for noise in noise_rates:

        if noise == 0.0:
            continue

        plot(
            score_file=f"{sciv_path}/noise_{noise}/data/trs_method_score.h5ad",
            score_group_file=f"{sciv_path}/noise_{noise}/data/trs_method_score_group.h5ad",
            name=f"score_{noise}",
            output=f"{plot_path}/compare",
            callback=_loop5_noise_
        )

    trs_metrics = sciv.fl.read_h5ad(f"{sciv_path}/noise_0/data/trs_metrics.h5ad")
    trs_scavenge_metrics = sciv.fl.read_h5ad(f"{base_path}/topic/comparison_result/sc_variant/scATAC/GSE139369_ELM_sim_6_0/GSE139369_ELM_sim_6_trs_0_metrics.h5ad")

    score_data = {}

    for trait in traits:
        score_data[trait] = {
            "SCIV": trs_metrics.uns["score"]["sciv"][trait],
            "SCAVENGE": trs_scavenge_metrics.uns["score"]["scavenge"][trait],
            "g-chromVAR": trs_scavenge_metrics.uns["score"]["gchromvar"][trait]
        }


    default_linestyles = ['-', '--', '-.', ':']
    default_markers = ['o', 'P', '*', 'v', 'X', 's', 'D', '^']

    # Extract elements and methods from the outer dictionary
    elements = list(score_data.keys())
    element_styles = {
        e: (default_linestyles[i % len(default_linestyles)], default_markers[i % len(default_markers)])
        for i, e in enumerate(elements)
    }

    axes, _ = sciv.pl.roc_prc(
        score_data,
        element_styles=element_styles,
        alpha=0.5,
        line_width=0.5,
        marker_size=0.7,
        width=4.5,
        height=1.75,
        close=False
    )

    for ax in axes:
        for spine in ax.spines.values():
            spine.set_color('#E0E0E0')
            spine.set_linewidth(0.5)

    sciv.ul.plot_end(output=f"{plot_path}/compare/score_loop5/traits_roc_prc.pdf")

    """
    >>> trs_method_score_group = sciv.fl.read_h5ad(f"{sciv_path}/noise_0/data/trs_method_score_group.h5ad")
    2026-06-26 15:30:53 worker-0 SCIV_file_read[4680] INFO Reading AnnData file: /work/home/ac1dyrvmyl/keti/topic/result/GSE139369_ELM_sim_6/noise_0/data/trs_method_score_group.h5ad
    >>> trs_method_score_group[traits, ["sciv", "g-chromVAR", "SCAVENGE"]].X.todense()
    matrix([[0.96255816, 0.25089465, 0.72406056],
            [1.        , 0.49535761, 0.82910961],
            [1.        , 0.42631525, 0.83012146],
            [0.99357079, 0.41933012, 0.56181412],
            [1.        , 0.46694124, 0.79795797]])
    """
