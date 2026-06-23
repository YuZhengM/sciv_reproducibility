# -*- coding: UTF-8 -*-

import os.path
from typing import Tuple

import numpy as np
import pandas as pd
import sciv

from tqdm import tqdm
from anndata import AnnData
from pandas import DataFrame
from sciv.util import log


def get_score(
    adata: AnnData,
    layer: str = None,
    clusters: str = "cell_type",
    is_enrichment: bool = False
) -> tuple[
    list[float], list[float], list[float], list[float], list[float],
    list[float], list[float], list[float]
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
        auroc, auprc, _, _, _, _ = sciv.tl.evaluate_probability_metrics(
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

    return (
        accuracy_list, precision_list, recall_list, f1_list, specificity_list, mcc_list,
        auroc_list, auprc_list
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
    get_score(adata, clusters=clusters)
    get_score(adata, layer="gchromvar", clusters=clusters)
    get_score(adata, layer="scavenge_enrichment", clusters=clusters, is_enrichment=True)

    new_cols = {}
    metrics = ["accuracy", "precision", "recall", "f1", "specificity", "mcc", "auroc", "auprc"]

    for info, param in {
        "scavenge": (adata, None, clusters, False),
        "gchromvar": (adata, "gchromvar", clusters, False),
        "scavenge_en": (adata, "scavenge_enrichment", clusters, True)
    }.items():
        result = get_score(*param)

        for metric, values in zip(metrics, result):
            new_cols[f"{info}_{metric}"] = values

    adata.var = pd.concat([adata.var, pd.DataFrame(new_cols, index=adata.var.index)], axis=1)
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

    new_cols = {}
    metrics = ["accuracy", "precision", "recall", "f1", "specificity", "mcc", "auroc", "auprc"]

    for info, param in {
        method_name: (adata, None, clusters, False),
        f"{method_name}_en": (adata, "tre", clusters, True)
    }.items():
        result = get_score(*param)

        for metric, values in zip(metrics, result):
            new_cols[f"{info}_{metric}"] = values

    adata.var = pd.concat([adata.var, pd.DataFrame(new_cols, index=adata.var.index)], axis=1)
    adata_var.to_csv(os.path.join(os.path.dirname(adata_file), filename), sep="\t", index=False)
    return adata_var


def create_method_score(score1: str, score2: str) -> Tuple[AnnData, AnnData]:
    # read file
    self_method = pd.read_table(score1)[[
        "id", "pp_sum", "pp_mean", "count", "labels", "seed_cell_threshold",
        f"{method_name}_accuracy", f"{method_name}_recall", f"{method_name}_f1", f"{method_name}_auroc", f"{method_name}_auprc",
        f"{method_name}_en_accuracy", f"{method_name}_en_recall", f"{method_name}_en_f1", f"{method_name}_en_auroc", f"{method_name}_en_auprc"
    ]]
    scavenge = pd.read_table(score2)[[
        "id", "scavenge_accuracy", "scavenge_recall", "scavenge_f1", "scavenge_auroc", "scavenge_auprc",
        "gchromvar_accuracy", "gchromvar_recall", "gchromvar_f1", "gchromvar_auroc", "gchromvar_auprc",
        "scavenge_en_accuracy", "scavenge_en_recall", "scavenge_en_f1", "scavenge_en_auroc", "scavenge_en_auprc",
    ]]
    method_score = pd.merge(self_method, scavenge, how="inner", on="id")

    _trait_info_ = method_score[["id", "pp_sum", "pp_mean", "count", "labels", "seed_cell_threshold"]]
    _trait_info_.index = _trait_info_["id"].astype(str)

    method_score_names = [
        f"{method_name}_accuracy", f"{method_name}_recall", f"{method_name}_f1", f"{method_name}_auroc", f"{method_name}_auprc",
        f"{method_name}_en_accuracy", f"{method_name}_en_recall", f"{method_name}_en_f1", f"{method_name}_en_auroc", f"{method_name}_en_auprc",
        "gchromvar_accuracy", "gchromvar_recall", "gchromvar_f1", "gchromvar_auroc", "gchromvar_auprc",
        "scavenge_accuracy", "scavenge_recall", "scavenge_f1", "scavenge_auroc", "scavenge_auprc",
        "scavenge_en_accuracy", "scavenge_en_recall", "scavenge_en_f1", "scavenge_en_auroc", "scavenge_en_auprc"
    ]
    score_labels = [
        "Accuracy", "Recall", "F1", "AUROC", "AUPRC",
        "Accuracy", "Recall", "F1", "AUROC", "AUPRC",
        "Accuracy", "Recall", "F1", "AUROC", "AUPRC",
        "Accuracy", "Recall", "F1", "AUROC", "AUPRC",
        "Accuracy", "Recall", "F1", "AUROC", "AUPRC"
    ]
    is_en = [
        False, False, False, False, False,
        True, True, True, True, True,
        False, False, False, False, False,
        False, False, False, False, False,
        True, True, True, True, True
    ]
    method_score_sub_labels = [
        method_name, method_name, method_name, method_name, method_name,
        f"{method_name}_en", f"{method_name}_en", f"{method_name}_en", f"{method_name}_en", f"{method_name}_en",
        "g-chromVAR", "g-chromVAR", "g-chromVAR", "g-chromVAR", "g-chromVAR",
        "SCAVENGE", "SCAVENGE", "SCAVENGE", "SCAVENGE", "SCAVENGE",
        "SCAVENGE_en", "SCAVENGE_en", "SCAVENGE_en", "SCAVENGE_en", "SCAVENGE_en"
    ]
    method_score_labels = [
        method_name, method_name, method_name, method_name, method_name,
        method_name, method_name, method_name, method_name, method_name,
        "g-chromVAR", "g-chromVAR", "g-chromVAR", "g-chromVAR", "g-chromVAR",
        "SCAVENGE", "SCAVENGE", "SCAVENGE", "SCAVENGE", "SCAVENGE",
        "SCAVENGE", "SCAVENGE", "SCAVENGE", "SCAVENGE", "SCAVENGE"
    ]

    method_score_group_names = [
        method_name,
        f"{method_name}_en",
        "g-chromVAR",
        "SCAVENGE",
        "SCAVENGE_en"
    ]

    method_score_group_labels = [
        method_name,
        method_name,
        "g-chromVAR",
        "SCAVENGE",
        "SCAVENGE"
    ]

    print(f"Method score type len: {len(method_score_names)}")

    score_data = method_score[method_score_names]

    matrix = np.array(score_data.values)
    print(f"score matrix: {matrix.shape}")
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


if __name__ == '__main__':
    print("run...")

    method_name: str = "sciv"

    base_path: str = "/public/home/lcq/rgzn/yuzhengmin/keti/topic/result/GSE139369"
    compare_path: str = "/public/home/lcq/rgzn/yuzhengmin/keti/topic/comparison_result/sc_variant/scATAC"

    # read trait information
    file_path: str = "/public/home/lcq/rgzn/yuzhengmin/keti/project_code/sciv_reproducibility"
    trait_anno_file: str = f"{file_path}/PBMC/journal/data/traits.xlsx"
    trait_info = pd.read_excel(trait_anno_file, sheet_name="Loop4")

    # ['CD4', 'CD8', 'Ery', 'Mono']
    trait_cluster_map: dict = dict(zip(trait_info["f_trait_abbr"].astype(str) + ", " + trait_info["f_author"].astype(str), [t.split(",") if len(t.split(",")) > 1 else t for t in trait_info["f_cell_type_map"]]))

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
    set_compare_score(f"{compare_path}/GSE139369/GSE139369_trs.h5ad", clusters="f_cell_type")

    """
    Organize the results of relevant indicators and calculate the average integration based on the relevant indicators.
    """

    score, score_group = create_method_score(
        score1=f"{base_path}/data/trait_score.txt",
        score2=f"{compare_path}/GSE139369/trait_score.txt"
    )
    sciv.fl.save_h5ad(score, f"{base_path}/data/trs_method_score.h5ad")
    sciv.fl.save_h5ad(score_group, f"{base_path}/data/trs_method_score_group.h5ad")
