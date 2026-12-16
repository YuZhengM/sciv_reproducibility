# -*- coding: UTF-8 -*-

import os.path
from typing import Tuple, Any
from multiprocessing import Pool

import numpy as np
import pandas as pd
from tqdm import tqdm
from anndata import AnnData
from pandas import DataFrame
import sciv
from sciv.util import to_sparse, to_dense, log, file_method


def get_score(
    adata: AnnData,
    layer: str = None,
    clusters: str = "cell_type",
    is_enrichment: bool = False,
    trait_label_list: list = None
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
    if trait_label_list is None:
        trait_label_list = trait_id_list
    # Process each trait
    for trait in tqdm(trait_label_list):
        # Obtain information about this trait
        trait_df = df[df['id'] == trait]
        if np.any(pd.isna(trait_df["value"])):
            # Add
            accuracy_list.append(0)
            precision_list.append(0)
            recall_list.append(0)
            f1_list.append(0)
            specificity_list.append(0)
            mcc_list.append(0)
            auroc_list.append(0)
            auprc_list.append(0)
            roc_pr_curve_data_dict.update({trait: {
                "roc": 0,
                "prc": 0
            }})
            continue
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


def set_scads_score(adata_file: str, clusters: str = "cell_type", filename: str = "trait_score.txt"):
    # read file
    # noinspection DuplicatedCode
    adata = sciv.fl.read_h5ad(adata_file)
    trait_label_list = list(set(trait_list).intersection(adata.var.index))
    adata = adata[:, trait_label_list].copy()
    adata.var.rename_axis("index", inplace=True)
    adata_var = pd.merge(adata.var, trait_info, left_on="id", right_on="f_trait_code", how="inner")
    adata_var["id"] = adata_var["f_trait_abbr"].astype(str) + ", " + adata_var["f_author"].astype(str)
    adata_var.index = adata_var["id"].astype(str)
    adata.var = adata_var
    print(adata)
    get_score(adata, layer="z_score", clusters=clusters, is_enrichment=False, trait_label_list=adata_var.index)
    # Set scores
    results = {}
    pool = Pool(processes=5)
    for info, param in {
        "scads": (adata, None, clusters, False, adata_var.index),
        "scads_z_score": (adata, "z_score", clusters, False, adata_var.index),
        "scads_p_value": (adata, "p_value", clusters, False, adata_var.index),
        "scads_var_cell": (adata, "var_cell", clusters, False, adata_var.index),
        "scads_sig_cells": (adata, "sig_cells", clusters, True, adata_var.index)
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
    obj_cols = adata.var.select_dtypes(include='object').columns
    adata.var[obj_cols] = adata.var[obj_cols].fillna('').astype(str)
    adata.var = adata.var.loc[:, ~adata.var.columns.duplicated()]
    print(adata)
    sciv.fl.save_h5ad(
        adata,
        os.path.join(os.path.dirname(adata_file), os.path.splitext(os.path.basename(adata_file))[0] + "_metrics.h5ad")
    )
    adata.var.to_csv(os.path.join(os.path.dirname(adata_file), filename), sep="\t", index=False)


def create_method_score(score: str) -> AnnData:
    score_list = ["accuracy", "precision", "recall", "f1", "specificity", "mcc", "auroc", "auprc"]
    scads_method_list = ["scads", "scads_z_score", "scads_p_value", "scads_var_cell", "scads_sig_cells"]
    scads_method_columns = ["id", "f_trait_id", "f_trait_code", "f_trait", "f_sample_size"]
    scads_method_score_list = []
    for _method_ in scads_method_list:
        for _score_ in score_list:
            scads_method_score_list.append(f"{_method_}_{_score_}")
    # read file
    scads_method = pd.read_table(score)[scads_method_columns + scads_method_score_list]
    _method_trait_info_ = scads_method[["id", "f_trait_id", "f_trait_code", "f_trait", "f_sample_size"]]
    _method_trait_info_.index = _method_trait_info_["id"].astype(str)
    score_capitalize_list = ["Accuracy", "Precision", "Recall", "F1", "Specificity", "MCC", "auROC", "auPRC"]
    score_labels = []
    for _ in range(len(scads_method_list)):
        score_labels.extend(score_capitalize_list)
    is_en = []
    for _method_ in scads_method_list:
        _is_en_ = _method_.find("sig_cells")
        is_en.extend([_is_en_ for _ in score_list])
    method_score_sub_labels = []
    method_score_labels = []
    for _method_ in scads_method_list:
        method_score_labels.extend(["SCADS" for _ in score_list])
        method_score_sub_labels.extend([_method_ for _ in score_list])
    log("simulate").info(f"Method score type len: {len(scads_method_score_list)}")
    score_data = scads_method[scads_method_score_list]
    matrix = np.array(score_data.values)
    log("simulate").info(f"score matrix: {matrix.shape}")
    matrix_sum = matrix.sum(axis=0)
    matrix_mean = matrix.mean(axis=0)
    method_info = pd.DataFrame(
        {
            "name": scads_method_score_list,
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
    method_score_group_names = ["scads", "scads_z_score", "scads_p_value", "scads_var_cell", "scads_sig_cells"]
    method_score_group_labels = ["SCADS", "SCADS", "SCADS", "SCADS", "SCADS"]
    score_adata_group = sciv.pp.adata_group(score_adata, "sub_label", axis=0, method=("mean", "sum", "median", "max", "min"))
    score_adata_group = score_adata_group[:, method_score_group_names]
    score_adata_group.var["label"] = method_score_group_labels
    print(score_adata_group)
    return score_adata_group


def subset_and_sort_adata(
    adata: AnnData,
    column: str,
    target_list: list[str]
) -> AnnData:
    if column not in adata.var.columns:
        raise ValueError(f"列 '{column}' 不存在于 adata.var 中。可用的列有: {list(adata.var.columns)}")
    if not target_list:
        raise ValueError("target_list 不能为空。")
    temp_var = adata.var[adata.var[column].isin(target_list)].copy()
    if temp_var.empty:
        raise ValueError(f"在 adata.var['{column}'] 中未找到与 target_list 匹配的任何数据。")
    temp_var[column] = pd.Categorical(
        temp_var[column],
        categories=target_list,
        ordered=True
    )
    sorted_indices = temp_var.sort_values(column).index
    adata_sorted = adata[:, sorted_indices].copy()
    return adata_sorted


if __name__ == '__main__':
    print("run...")

    file = file_method("compare")

    base_path: str = "/public/home/lcq/yuzhengmin/data/keti"
    # base_path: str = "/work/home/ac1dyrvmyl/keti"
    # base_path: str = "/mnt/h/keti"
    # base_path: str = "H:/keti"

    scads_file: str = f"{base_path}/topic/comparison_result/scads/result/GSE139369_ELM_sim_6_scads_0.h5ad"

    # read trait information
    trait_path: str = f"{base_path}/project_code/sciv_reproducibility/record/trait"
    trait_info = pd.read_excel(os.path.join(trait_path, "traits_simulate.xlsx"))
    trait_info.index = trait_info["f_trait_abbr"].astype(str) + ", " + trait_info["f_author"].astype(str)

    # ['CD4', 'CD8', 'Ery', 'Mono', 'B', 'NK']
    trait_cluster_map: dict = dict(zip(trait_info.index, [t.split(",") if len(t.split(",")) > 1 else t for t in trait_info["f_cell_type_map"]]))

    trait_list: list = list(trait_info["f_trait_code"])
    trait_id_list: list = list(trait_info.index)

    set_scads_score(adata_file=scads_file, filename="GSE139369_ELM_sim_6_scads_0_trait_score.txt")

    score = create_method_score(score=f"{base_path}/topic/comparison_result/scads/result/GSE139369_ELM_sim_6_scads_0_trait_score.txt")
    sciv.fl.save_h5ad(score, f"{base_path}/topic/comparison_result/scads/result/GSE139369_ELM_sim_6_scads_0_method_score.h5ad")

    indicator_list: list[str] = ["F1", "auPRC", "auROC", "MCC"]
    score = subset_and_sort_adata(score, "score_labels", indicator_list)
    score_group = create_method_score_group(score)
    sciv.fl.save_h5ad(score_group, f"{base_path}/topic/comparison_result/scads/result/GSE139369_ELM_sim_6_scads_0_method_score_group.h5ad")
