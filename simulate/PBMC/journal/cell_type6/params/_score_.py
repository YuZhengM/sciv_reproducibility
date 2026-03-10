# -*- coding: UTF-8 -*-

import os.path
from typing import Tuple

import numpy as np
import pandas as pd
from tqdm import tqdm
from anndata import AnnData
from pandas import DataFrame
import sciv
from sciv.util import log, collection
from joblib import Parallel, delayed


def get_score(
    adata: AnnData,
    layer: str = None,
    clusters: str = "cell_type",
    is_enrichment: bool = False
) -> Tuple[list, list, list, list, list]:
    log("simulate").info(f"Run {'X' if layer is None else layer}")
    # Convert to DataFrame format
    df = sciv.pp.adata_map_df(adata, column="value", layer=layer)

    # Create a list of storage score indicators (`Accuracy`, `Recall`, `F1`, `AUC`)
    accuracies = []
    recalls = []
    f1s = []
    aurocs = []
    auprcs = []

    # Process each trait
    for trait in tqdm(trait_id_list):
        # Obtain information about this trait
        trait_df = df[df['id'] == trait]

        # Determine whether it is an enrichment indicator
        if not is_enrichment:
            # Obtain ground true and predicted labels
            new_df, cluster_size, cluster_list = sciv.ul.get_real_predict_label(df=trait_df, map_cluster=trait_cluster_map[trait], clusters=clusters, value="value")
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
        acc, rec, f1, _, _, auroc, auprc = sciv.tl.binary_indicator(new_df["true_label"], new_df["predict_label"])

        # Add
        accuracies.append(acc)
        recalls.append(rec)
        f1s.append(f1)
        aurocs.append(auroc)
        auprcs.append(auprc)

    return accuracies, recalls, f1s, aurocs, auprcs


def set_score(adata_file: str, clusters: str = "cell_type", filename: str = "trait_score.txt") -> DataFrame:
    # noinspection DuplicatedCode
    adata = sciv.fl.read_h5ad(adata_file, is_verbose=False)
    adata = adata[:, trait_list].copy()
    adata.var.rename_axis("index", inplace=True)
    adata_var = pd.merge(adata.var, trait_info, left_on="id", right_on="f_trait_code", how="inner")
    adata_var["id"] = adata_var["f_trait_abbr"].astype(str) + ", " + adata_var["f_author"].astype(str)
    adata_var.index = adata_var["id"].astype(str)
    adata.var = adata_var

    for info, result in {
        method_name: get_score(adata, None, clusters, False),
        f"{method_name}_en": get_score(adata, "tre", clusters, True)
    }.items():
        accuracies, recalls, f1s, aurocs, auprcs = result
        adata.var[f"{info}_accuracy"] = accuracies
        adata.var[f"{info}_recall"] = recalls
        adata.var[f"{info}_f1"] = f1s
        adata.var[f"{info}_auroc"] = aurocs
        adata.var[f"{info}_auprc"] = auprcs

    adata.var.to_csv(os.path.join(os.path.dirname(adata_file), filename), sep="\t", index=False)
    return adata.var


def create_method_score(score: str) -> Tuple[AnnData, AnnData]:
    # read file
    method_score = pd.read_table(score)[[
        "id", "pp_sum", "pp_mean", "count", "labels", "seed_cell_threshold", "seed_cell_threshold_nw",
        f"{method_name}_accuracy", f"{method_name}_recall", f"{method_name}_f1", f"{method_name}_auroc", f"{method_name}_auprc",
        f"{method_name}_en_accuracy", f"{method_name}_en_recall", f"{method_name}_en_f1", f"{method_name}_en_auroc", f"{method_name}_en_auprc"
    ]]

    _trait_info_ = method_score[["id", "pp_sum", "pp_mean", "count", "labels", "seed_cell_threshold", "seed_cell_threshold_nw"]]
    _trait_info_.index = _trait_info_["id"].astype(str)

    method_score_names = [
        f"{method_name}_accuracy", f"{method_name}_recall", f"{method_name}_f1", f"{method_name}_auroc", f"{method_name}_auprc",
        f"{method_name}_en_accuracy", f"{method_name}_en_recall", f"{method_name}_en_f1", f"{method_name}_en_auroc", f"{method_name}_en_auprc"
    ]
    score_labels = [
        "Accuracy", "Recall", "F1", "AUROC", "AUPRC",
        "Accuracy", "Recall", "F1", "AUROC", "AUPRC"
    ]
    is_en = [
        False, False, False, False, False,
        True, True, True, True, True
    ]
    method_score_sub_labels = [
        method_name, method_name, method_name, method_name, method_name,
        f"{method_name}_en", f"{method_name}_en", f"{method_name}_en", f"{method_name}_en", f"{method_name}_en"
    ]
    method_score_labels = [
        method_name, method_name, method_name, method_name, method_name,
        method_name, method_name, method_name, method_name, method_name
    ]

    method_score_group_names = [
        method_name,
        f"{method_name}_en"
    ]

    method_score_group_labels = [
        method_name,
        method_name
    ]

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

    score_adata = AnnData(matrix, obs=_trait_info_, var=method_info)
    print(score_adata)

    score_adata_group = sciv.pp.adata_group(score_adata, "sub_label", axis=0, method=("mean", "sum", "median", "max", "min"))
    score_adata_group = score_adata_group[:, method_score_group_names]
    score_adata_group.var["label"] = method_score_group_labels
    print(score_adata_group)

    return score_adata, score_adata_group


def form_params_file(params: collection, name: str, _trait_id_list_: list) -> DataFrame:
    
    def _process_single_param(param):
        params_data = set_score(
            adata_file=f"{base_path}_{name}/data/trs_{name}_{param}.h5ad",
            filename=f"trait_score_{param}.txt"
        )
        params_data = params_data[params_data["id"].isin(_trait_id_list_)]
        params_data["param_name"] = name
        params_data["param_value"] = param
        return params_data

    # 使用并行加速处理
    params_data_list = Parallel(n_jobs=-1, backend='loky')(
        delayed(_process_single_param)(param) for param in tqdm(params)
    )
    params_data_all = pd.concat(params_data_list, axis=0)
    params_data_all.to_csv(f"{base_path}_{name}/data/trait_score_{name}.txt", sep="\t", index=False, encoding="utf-8", lineterminator="\n")

    return params_data_all


if __name__ == '__main__':
    print("run...")

    method_name: str = "sciv"

    base_path: str = "/public/home/lcq/rgzn/yuzhengmin/keti/topic/result/GSE139369_ELM_sim_6"
    compare_path: str = "/public/home/lcq/rgzn/yuzhengmin/keti/topic/comparison_result/sc_variant/scATAC"

    # read trait information
    file_path: str = "/public/home/lcq/rgzn/yuzhengmin/keti/project_code/sciv_reproducibility"
    trait_anno_file: str = f"{file_path}/simulate/PBMC/journal/cell_type6/data/traits.xlsx"
    trait_info = pd.read_excel(trait_anno_file, sheet_name="Loop4")

    # ['CD4', 'CD8', 'Ery', 'Mono']
    trait_cluster_map: dict = dict(zip(trait_info["f_trait_abbr"].astype(str) + ", " + trait_info["f_author"].astype(str), [t.split(",") if len(t.split(",")) > 1 else t for t in trait_info["f_cell_type_map"]]))

    trait_list: list = list(trait_info["f_trait_code"])
    trait_id_list: list = list(trait_info["f_trait_abbr"].astype(str) + ", " + trait_info["f_author"].astype(str))

    """
    `set_score`:
        View information on your own method related indicators.
    Calculate relevant indicator information: `Accuracy`, `Recall`, `F1`, `AUROC`, `AUPRC`
    """

    k_array = np.array(range(10, 101, 5))
    or_k_array = np.array(range(0, 51, 5))
    or_k_array[0] = 1
    weight_array = np.array(range(0, 11)) / 10

    k_or_k_weight_array = []

    for _k_ in k_array:

        for _or_k_ in or_k_array:

            for _weight_ in weight_array:
                k_or_k_weight_array.append(f"{_k_}_{_or_k_}_{_weight_}")

    form_params_file(k_or_k_weight_array, "smknn", trait_id_list)

