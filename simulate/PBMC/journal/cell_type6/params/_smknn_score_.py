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
from sciv.util import log, collection
from joblib import Parallel, delayed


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

    base_path: str = "/root/private_data/keti/topic/result/GSE139369_ELM_sim_6"
    compare_path: str = "/root/private_data/keti/topic/comparison_result/sc_variant/scATAC"

    # read trait information
    file_path: str = "/root/private_data/keti/project_code/sciv_reproducibility"
    trait_anno_file: str = f"{file_path}/simulate/PBMC/journal/cell_type6/data/traits.xlsx"
    trait_info = pd.read_excel(trait_anno_file, sheet_name="Loop4")

    # ['CD4', 'CD8', 'Ery', 'Mono', 'B', 'NK']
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

