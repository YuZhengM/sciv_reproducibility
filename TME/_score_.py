# -*- coding: UTF-8 -*-

import os.path
from multiprocessing import Pool
from typing import Any

import numpy as np
import pandas as pd
from tqdm import tqdm
from anndata import AnnData
from pandas import DataFrame
import sciv
from sciv.util import log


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

    pool = Pool(processes=2)

    for info, param in {
        method_name: (adata, None, clusters, False),
        f"{method_name}_en": (adata, "tre", clusters, True)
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

    self_method_list = [method_name, f"{method_name}_en"]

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

    _method_trait_info_ = method_score[["id", "pp_sum", "pp_mean", "count", "labels", "seed_cell_threshold"]]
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

    all_method_capitalize_list = [method_name, f"{method_name}_en", "g-chromVAR", "SCAVENGE", "SCAVENGE_en"]

    method_score_sub_labels = []

    for _method_ in all_method_capitalize_list:
        method_score_sub_labels.extend([_method_ for _ in score_list])

    all_method_capitalize_belonging_list = [method_name, method_name, "g-chromVAR", "SCAVENGE", "SCAVENGE"]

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
        f"{method_name}_en",
        "g-chromVAR",
        "SCAVENGE",
        "SCAVENGE_en",
    ]

    method_score_group_labels = [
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


if __name__ == '__main__':
    print("run...")

    method_name: str = "sciv"

    base_path: str = "/public/home/lcq/rgzn/yuzhengmin/keti/topic/result/GSE129785_TME"
    compare_path: str = "/public/home/lcq/rgzn/yuzhengmin/keti/topic/comparison_result/sc_variant/scATAC"

    # read trait information
    file_path: str = "/public/home/lcq/rgzn/yuzhengmin/keti/project_code/sciv_reproducibility"
    trait_anno_file: str = f"{file_path}/TME/data/traits.xlsx"
    trait_info = pd.read_excel(trait_anno_file, sheet_name="Loop4")

    # ['CD4', 'CD8', 'Ery', 'Mono']
    trait_cluster_map: dict = dict(
        zip(
            trait_info["f_trait_abbr"].astype(str) + ", " + trait_info["f_author"].astype(str),
            [t.split(",") if len(t.split(",")) > 1 else t for t in trait_info["f_cell_type_map"]]
        )
    )

    trait_list: list = list(trait_info["f_trait_code"])
    trait_id_list: list = list(trait_info["f_trait_abbr"].astype(str) + ", " + trait_info["f_author"].astype(str))

    """
    `set_score`:
        View information on your own method related indicators.
    `set_compare_score`:
        Comparative methods: `SCAVENGE`, `g-chromVAR`
        View the relevant indicators for each trait based on the simulation data results.
    Calculate relevant indicator information: `Accuracy`, `Recall`, `F1`, `AUROC`, `AUPRC`
    """

    set_score(adata_file=f"{base_path}/data/trs.h5ad", filename=f"trait_score.txt")
    set_compare_score(f"{compare_path}/GSE129785_TME/GSE129785_TME_trs.h5ad")

    """
    Organize the results of relevant indicators and calculate the average integration based on the relevant indicators.
    """

    score = create_method_score(
        score1=f"{base_path}/data/trait_score.txt",
        score2=f"{compare_path}/GSE129785_TME/trait_score.txt"
    )
    sciv.fl.save_h5ad(score, f"{base_path}/data/trs_method_score.h5ad")
    score_group = create_method_score_group(score)
    sciv.fl.save_h5ad(score_group, f"{base_path}/data/trs_method_score_group.h5ad")
