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
from yzm_file import StaticMethod
from sciv.util import to_sparse, to_dense, log, collection


def get_score(
    adata: AnnData,
    layer: str = None,
    clusters: str = "cell_type",
    is_enrichment: bool = False
) -> tuple[
    list[Any], list[Any], list[Any], list[Any], list[Any], list[Any], list[Any], list[Any], list[Any], list[Any], list[
        Any], list[Any]]:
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
    brier_list = []
    cross_entropy_list = []
    roc_curve_data_list = []
    pr_curve_data_list = []

    # Process each trait
    for trait in tqdm(trait_id_list):
        # Obtain information about this trait
        trait_df = df[df['id'] == trait]

        # Determine whether it is an enrichment indicator
        if not is_enrichment:
            # Obtain ground true and predicted labels
            new_df, cluster_size, cluster_list = sciv.ul.get_real_predict_label(df=trait_df, map_groupby=trait_cluster_map[trait], groupby=clusters, value="value")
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
        accuracy, precision, recall, f1, specificity, mcc = sciv.tl.evaluate_classification_metrics(new_df["true_label"], new_df["predict_label"])
        auroc, auprc, brier, cross_entropy, roc_curve_data, pr_curve_data = sciv.tl.evaluate_probability_metrics(new_df["true_label"], new_df["value"])

        # Add
        accuracy_list.append(accuracy)
        precision_list.append(precision)
        recall_list.append(recall)
        f1_list.append(f1)
        specificity_list.append(specificity)
        mcc_list.append(mcc)
        auroc_list.append(auroc)
        auprc_list.append(auprc)
        brier_list.append(auprc)
        cross_entropy_list.append(cross_entropy)
        roc_curve_data_list.append(roc_curve_data)
        pr_curve_data_list.append(pr_curve_data)

    return (
        accuracy_list, precision_list, recall_list, f1_list, specificity_list, mcc_list,
        auroc_list, auprc_list, brier_list, cross_entropy_list, roc_curve_data_list, pr_curve_data_list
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

    pool = Pool(processes=3)

    for info, param in {
        "scavenge": (adata, None, clusters, False),
        "gchromvar": (adata, "gchromvar", clusters, False),
        "scavenge_en": (adata, "scavenge_enrichment", clusters, True)
    }.items():
        result = pool.apply_async(get_score, param)
        results.update({info: result})

    pool.close()
    pool.join()

    for info, result in results.items():
        (
            accuracy_list, precision_list, recall_list, f1_list, specificity_list, mcc_list,
            auroc_list, auprc_list, brier_list, cross_entropy_list, roc_curve_data_list, pr_curve_data_list
         ) = result.get()
        adata.var[f"{info}_accuracy"] = accuracy_list
        adata.var[f"{info}_precision"] = precision_list
        adata.var[f"{info}_recall"] = recall_list
        adata.var[f"{info}_f1"] = f1_list
        adata.var[f"{info}_specificity"] = specificity_list
        adata.var[f"{info}_mcc"] = mcc_list
        adata.var[f"{info}_auroc"] = auroc_list
        adata.var[f"{info}_auprc"] = auprc_list
        adata.var[f"{info}_brier"] = brier_list
        adata.var[f"{info}_cross_entropy"] = cross_entropy_list
        adata.uns["score"][info] = {
            "roc": roc_curve_data_list,
            "prc": pr_curve_data_list
        }

    print(adata)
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

    pool = Pool(processes=11)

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

    for info, result in results.items():
        accuracies, recalls, f1s, aurocs, auprcs = result.get()
        adata.var[f"{info}_accuracy"] = accuracies
        adata.var[f"{info}_recall"] = recalls
        adata.var[f"{info}_f1"] = f1s
        adata.var[f"{info}_auroc"] = aurocs
        adata.var[f"{info}_auprc"] = auprcs

    print(adata)
    adata.var.to_csv(os.path.join(os.path.dirname(adata_file), filename), sep="\t", index=False)
    return adata.var


def create_method_score(score1: str, score2: str) -> Tuple[AnnData, AnnData]:
    # read file
    self_method = pd.read_table(score1)[[
        "id", "pp_sum", "pp_mean", "count", "labels", "seed_cell_threshold", "seed_cell_threshold_nw",
        f"{method_name}_accuracy", f"{method_name}_recall", f"{method_name}_f1", f"{method_name}_auroc", f"{method_name}_auprc",
        f"{method_name}_ncw_accuracy", f"{method_name}_ncw_recall", f"{method_name}_ncw_f1", f"{method_name}_ncw_auroc", f"{method_name}_ncw_auprc",
        f"{method_name}_nsw_accuracy", f"{method_name}_nsw_recall", f"{method_name}_nsw_f1", f"{method_name}_nsw_auroc", f"{method_name}_nsw_auprc",
        f"{method_name}_ncsw_accuracy", f"{method_name}_ncsw_recall", f"{method_name}_ncsw_f1", f"{method_name}_ncsw_auroc", f"{method_name}_ncsw_auprc",
        f"{method_name}_m_knn_accuracy", f"{method_name}_m_knn_recall", f"{method_name}_m_knn_f1", f"{method_name}_m_knn_auroc", f"{method_name}_m_knn_auprc",
        "benchmark_accuracy", "benchmark_recall", "benchmark_f1", "benchmark_auroc", "benchmark_auprc",
        f"{method_name}_en_accuracy", f"{method_name}_en_recall", f"{method_name}_en_f1", f"{method_name}_en_auroc", f"{method_name}_en_auprc",
        f"{method_name}_en_ncw_accuracy", f"{method_name}_en_ncw_recall", f"{method_name}_en_ncw_f1", f"{method_name}_en_ncw_auroc", f"{method_name}_en_ncw_auprc",
        f"{method_name}_en_nsw_accuracy", f"{method_name}_en_nsw_recall", f"{method_name}_en_nsw_f1", f"{method_name}_en_nsw_auroc", f"{method_name}_en_nsw_auprc",
        f"{method_name}_en_ncsw_accuracy", f"{method_name}_en_ncsw_recall", f"{method_name}_en_ncsw_f1", f"{method_name}_en_ncsw_auroc", f"{method_name}_en_ncsw_auprc",
        f"{method_name}_en_m_knn_accuracy", f"{method_name}_en_m_knn_recall", f"{method_name}_en_m_knn_f1", f"{method_name}_en_m_knn_auroc", f"{method_name}_en_m_knn_auprc"
    ]]
    scavenge = pd.read_table(score2)[[
        "id", "scavenge_accuracy", "scavenge_recall", "scavenge_f1", "scavenge_auroc", "scavenge_auprc",
        "gchromvar_accuracy", "gchromvar_recall", "gchromvar_f1", "gchromvar_auroc", "gchromvar_auprc",
        "scavenge_en_accuracy", "scavenge_en_recall", "scavenge_en_f1", "scavenge_en_auroc", "scavenge_en_auprc",
    ]]
    method_score = pd.merge(self_method, scavenge, how="inner", on="id")

    _method_trait_info_ = method_score[["id", "pp_sum", "pp_mean", "count", "labels", "seed_cell_threshold", "seed_cell_threshold_nw"]]
    _method_trait_info_.index = _method_trait_info_["id"].astype(str)

    method_score_names = [
        f"{method_name}_accuracy", f"{method_name}_recall", f"{method_name}_f1", f"{method_name}_auroc", f"{method_name}_auprc",
        f"{method_name}_ncw_accuracy", f"{method_name}_ncw_recall", f"{method_name}_ncw_f1", f"{method_name}_ncw_auroc", f"{method_name}_ncw_auprc",
        f"{method_name}_nsw_accuracy", f"{method_name}_nsw_recall", f"{method_name}_nsw_f1", f"{method_name}_nsw_auroc", f"{method_name}_nsw_auprc",
        f"{method_name}_ncsw_accuracy", f"{method_name}_ncsw_recall", f"{method_name}_ncsw_f1", f"{method_name}_ncsw_auroc", f"{method_name}_ncsw_auprc",
        f"{method_name}_m_knn_accuracy", f"{method_name}_m_knn_recall", f"{method_name}_m_knn_f1", f"{method_name}_m_knn_auroc", f"{method_name}_m_knn_auprc",
        "benchmark_accuracy", "benchmark_recall", "benchmark_f1", "benchmark_auroc", "benchmark_auprc",
        f"{method_name}_en_accuracy", f"{method_name}_en_recall", f"{method_name}_en_f1", f"{method_name}_en_auroc", f"{method_name}_en_auprc",
        f"{method_name}_en_ncw_accuracy", f"{method_name}_en_ncw_recall", f"{method_name}_en_ncw_f1", f"{method_name}_en_ncw_auroc", f"{method_name}_en_ncw_auprc",
        f"{method_name}_en_nsw_accuracy", f"{method_name}_en_nsw_recall", f"{method_name}_en_nsw_f1", f"{method_name}_en_nsw_auroc", f"{method_name}_en_nsw_auprc",
        f"{method_name}_en_ncsw_accuracy", f"{method_name}_en_ncsw_recall", f"{method_name}_en_ncsw_f1", f"{method_name}_en_ncsw_auroc", f"{method_name}_en_ncsw_auprc",
        f"{method_name}_en_m_knn_accuracy", f"{method_name}_en_m_knn_recall", f"{method_name}_en_m_knn_f1", f"{method_name}_en_m_knn_auroc", f"{method_name}_en_m_knn_auprc",
        "gchromvar_accuracy", "gchromvar_recall", "gchromvar_f1", "gchromvar_auroc", "gchromvar_auprc",
        "scavenge_accuracy", "scavenge_recall", "scavenge_f1", "scavenge_auroc", "scavenge_auprc",
        "scavenge_en_accuracy", "scavenge_en_recall", "scavenge_en_f1", "scavenge_en_auroc", "scavenge_en_auprc"
    ]
    score_labels = [
        "Accuracy", "Recall", "F1", "AUROC", "AUPRC",
        "Accuracy", "Recall", "F1", "AUROC", "AUPRC",
        "Accuracy", "Recall", "F1", "AUROC", "AUPRC",
        "Accuracy", "Recall", "F1", "AUROC", "AUPRC",
        "Accuracy", "Recall", "F1", "AUROC", "AUPRC",
        "Accuracy", "Recall", "F1", "AUROC", "AUPRC",
        "Accuracy", "Recall", "F1", "AUROC", "AUPRC",
        "Accuracy", "Recall", "F1", "AUROC", "AUPRC",
        "Accuracy", "Recall", "F1", "AUROC", "AUPRC",
        "Accuracy", "Recall", "F1", "AUROC", "AUPRC",
        "Accuracy", "Recall", "F1", "AUROC", "AUPRC",
        "Accuracy", "Recall", "F1", "AUROC", "AUPRC",
        "Accuracy", "Recall", "F1", "AUROC", "AUPRC",
        "Accuracy", "Recall", "F1", "AUROC", "AUPRC"
    ]
    is_en = [
        False, False, False, False, False,
        False, False, False, False, False,
        False, False, False, False, False,
        False, False, False, False, False,
        False, False, False, False, False,
        False, False, False, False, False,
        True, True, True, True, True,
        True, True, True, True, True,
        True, True, True, True, True,
        True, True, True, True, True,
        True, True, True, True, True,
        False, False, False, False, False,
        False, False, False, False, False,
        True, True, True, True, True
    ]
    method_score_sub_labels = [
        method_name, method_name, method_name, method_name, method_name,
        f"{method_name}_ncw", f"{method_name}_ncw", f"{method_name}_ncw", f"{method_name}_ncw", f"{method_name}_ncw",
        f"{method_name}_nsw", f"{method_name}_nsw", f"{method_name}_nsw", f"{method_name}_nsw", f"{method_name}_nsw",
        f"{method_name}_ncsw", f"{method_name}_ncsw", f"{method_name}_ncsw", f"{method_name}_ncsw", f"{method_name}_ncsw",
        f"{method_name}_m_knn", f"{method_name}_m_knn", f"{method_name}_m_knn", f"{method_name}_m_knn", f"{method_name}_m_knn",
        "benchmark", "benchmark", "benchmark", "benchmark", "benchmark",
        f"{method_name}_en", f"{method_name}_en", f"{method_name}_en", f"{method_name}_en", f"{method_name}_en",
        f"{method_name}_en_ncw", f"{method_name}_en_ncw", f"{method_name}_en_ncw", f"{method_name}_en_ncw", f"{method_name}_en_ncw",
        f"{method_name}_en_nsw", f"{method_name}_en_nsw", f"{method_name}_en_nsw", f"{method_name}_en_nsw", f"{method_name}_en_nsw",
        f"{method_name}_en_ncsw", f"{method_name}_en_ncsw", f"{method_name}_en_ncsw", f"{method_name}_en_ncsw", f"{method_name}_en_ncsw",
        f"{method_name}_en_m_knn", f"{method_name}_en_m_knn", f"{method_name}_en_m_knn", f"{method_name}_en_m_knn", f"{method_name}_en_m_knn",
        "g-chromVAR", "g-chromVAR", "g-chromVAR", "g-chromVAR", "g-chromVAR",
        "SCAVENGE", "SCAVENGE", "SCAVENGE", "SCAVENGE", "SCAVENGE",
        "SCAVENGE_en", "SCAVENGE_en", "SCAVENGE_en", "SCAVENGE_en", "SCAVENGE_en"
    ]
    method_score_labels = [
        method_name, method_name, method_name, method_name, method_name,
        method_name, method_name, method_name, method_name, method_name,
        method_name, method_name, method_name, method_name, method_name,
        method_name, method_name, method_name, method_name, method_name,
        method_name, method_name, method_name, method_name, method_name,
        method_name, method_name, method_name, method_name, method_name,
        method_name, method_name, method_name, method_name, method_name,
        method_name, method_name, method_name, method_name, method_name,
        method_name, method_name, method_name, method_name, method_name,
        method_name, method_name, method_name, method_name, method_name,
        method_name, method_name, method_name, method_name, method_name,
        "g-chromVAR", "g-chromVAR", "g-chromVAR", "g-chromVAR", "g-chromVAR",
        "SCAVENGE", "SCAVENGE", "SCAVENGE", "SCAVENGE", "SCAVENGE",
        "SCAVENGE", "SCAVENGE", "SCAVENGE", "SCAVENGE", "SCAVENGE"
    ]

    method_score_group_names = [
        method_name,
        f"{method_name}_ncw",
        f"{method_name}_nsw",
        f"{method_name}_ncsw",
        f"{method_name}_m_knn",
        "benchmark",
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
        "benchmark",
        method_name,
        method_name,
        method_name,
        method_name,
        method_name,
        "g-chromVAR",
        "SCAVENGE",
        "SCAVENGE",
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

    score_adata = AnnData(matrix, obs=_method_trait_info_, var=method_info)
    print(score_adata)

    score_adata_group = sciv.pp.adata_group(score_adata, "sub_label", axis=0, method=("mean", "sum", "median", "max", "min"))
    score_adata_group = score_adata_group[:, method_score_group_names]
    score_adata_group.var["label"] = method_score_group_labels
    print(score_adata_group)

    return score_adata, score_adata_group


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


def form_params_file(params: collection, name: str, _trait_info_data_: DataFrame) -> DataFrame:

    params_data_list = []

    for param in params:
        params_data = set_score(adata_file=f"{base_path}_{name}/data/trs_{name}_{param}.h5ad", filename=f"trait_score_{param}.txt")
        params_data = params_data[params_data["id"].isin(_trait_info_data_["id"].tolist())]
        params_data["param_name"] = name
        params_data["param_value"] = param
        params_data_list.append(params_data)
        del params_data

    params_data = pd.concat(params_data_list, axis=0)
    params_data.to_csv(f"{base_path}_{name}/data/trait_score_{name}.txt", sep="\t", index=False, encoding="utf-8", lineterminator="\n")

    return params_data


def plot(score_file: str, score_group_file: str, name: str, output: str, callback=None):
    data = sciv.fl.read_h5ad(score_file)
    data_group = sciv.fl.read_h5ad(score_group_file)

    if callback is not None:
        data = callback(data_group, data)

    new_output = os.path.join(output, name)
    file.makedirs(new_output)

    df = sciv.pp.adata_map_df(data)

    """
    p-value annotation legend:
          ns: 5.00e-02 < p <= 1.00e+00
           *: 1.00e-02 < p <= 5.00e-02
          **: 1.00e-03 < p <= 1.00e-02
         ***: 1.00e-04 < p <= 1.00e-03
        ****: p <= 1.00e-04
    ci: 95
    """
    # indicator
    # noinspection DuplicatedCode
    sciv.pl.bar_significance(
        df,
        x="score_labels",
        y="value",
        hue="sub_label",
        legend="Method",
        hue_order=self_legend_list,
        legend_list=self_legend_list,
        width=3.5,
        height=2,
        ci=95,
        x_name="Indicator",
        y_name="Score",
        # anchor=method_name,
        line_width=0.4,
        output=os.path.join(new_output, f"{name}_{method_name}.pdf")
    )
    sciv.pl.bar_significance(
        df,
        x="score_labels",
        y="value",
        hue="sub_label",
        legend="Method",
        hue_order=self_en_legend_list,
        legend_list=self_en_legend_list,
        width=1.8,
        height=2,
        ci=95,
        x_rotation=65,
        x_name="Indicator",
        y_name="Score",
        # anchor=f"{method_name}_en",
        line_width=0.4,
        output=os.path.join(new_output, f"{name}_{method_name}_en.pdf")
    )
    # noinspection DuplicatedCode
    sciv.pl.bar_significance(
        df,
        x="score_labels",
        y="value",
        hue="sub_label",
        legend="Method",
        hue_order=self_ablation_legend_list,
        legend_list=self_ablation_legend_list,
        width=3.8,
        height=2,
        ci=95,
        x_name="Indicator",
        y_name="Score",
        y_limit=(0.0, 1),
        line_width=0.4,
        output=os.path.join(new_output, f"{name}_{method_name}_ablation.pdf")
    )
    sciv.pl.bar_significance(
        df, x="score_labels", y="value", hue="sub_label",
        legend="Method",
        hue_order=self_en_ablation_legend_list,
        legend_list=self_en_ablation_legend_list,
        width=3,
        height=1.5,
        ci=95,
        y_limit=(0, 1),
        x_name="Indicator",
        y_name="Score",
        line_width=0.4,
        output=os.path.join(new_output, f"{name}_{method_name}_en_ablation.pdf")
    )
    # noinspection DuplicatedCode
    sciv.pl.bar_significance(
        df,
        x="score_labels",
        y="value",
        hue="sub_label",
        legend="Method",
        hue_order=self_all_legend_list,
        legend_list=self_all_legend_list,
        width=4,
        height=1.3,
        ci=95,
        x_name="Indicator",
        y_name="Score",
        line_width=0.4,
        output=os.path.join(new_output, f"{name}_{method_name}_all_ablation.pdf")
    )
    sciv.pl.bar_significance(
        df, x="score_labels", y="value", hue="sub_label",
        legend="Method",
        hue_order=self_en_all_legend_list,
        legend_list=self_en_all_legend_list,
        width=4,
        height=1.3,
        ci=95,
        x_name="Indicator",
        y_name="Score",
        # anchor=f"{method_name}_en",
        line_width=0.4,
        output=os.path.join(new_output, f"{name}_{method_name}_en_all_ablation.pdf")
    )

    # score_group = data_group[data_group.obs.sort_values("labels").index]
    # sciv.pl.heatmap(score_group, height=15, width=10, annot=True, x_name="Indicator", y_name="Trait", output=os.path.join(new_output, f"{name}_mean_heatmap.pdf"))
    # sciv.pl.heatmap(score_group, height=15, width=10, layer="sum", annot=True, x_name="Indicator", y_name="Trait", output=os.path.join(new_output, f"{name}_sum_heatmap.pdf"))

    # trait
    traits_order = {t: traits.index(t) for t in traits}

    df_trait_sort = df[df["x_index"].isin(traits)]
    df_trait_sort.sort_values(by='x_index', key=lambda x: x.map(traits_order), inplace=True)
    df_trait_sort_bar = df_trait_sort.copy()
    df_trait_sort_bar["Method"] = pd.Categorical(df_trait_sort_bar["sub_label"], categories=self_legend_list, ordered=True)
    df_trait_sort_bar = df_trait_sort_bar.sort_values(by="Method", kind='mergesort')
    print(df_trait_sort_bar)

    sciv.pl.bar_significance(
        df_trait_sort_bar,
        x="x_index",
        y="value",
        hue="sub_label",
        legend="Method",
        legend_list=self_legend_list,
        width=3.2,
        height=2,
        ci=95,
        x_rotation=65,
        x_name="Trait",
        y_name="Score",
        line_width=0.4,
        output=os.path.join(new_output, f"{name}_{method_name}_traits.pdf")
    )

    df_trait_sort_bar = df_trait_sort.copy()
    df_trait_sort_bar["Method"] = pd.Categorical(df_trait_sort_bar["sub_label"], categories=self_en_legend_list, ordered=True)
    df_trait_sort_bar = df_trait_sort_bar.sort_values(by="Method", kind='mergesort')
    sciv.pl.bar_significance(
        df_trait_sort_bar,
        x="x_index",
        y="value",
        hue="sub_label",
        legend="Method",
        legend_list=self_en_legend_list,
        width=1.5,
        height=2,
        ci=95,
        x_rotation=65,
        x_name="Trait",
        y_name="Score",
        line_width=0.4,
        output=os.path.join(new_output, f"{name}_{method_name}_en_traits.pdf")
    )


def plot_noise(adata_file: str, data_file: str, name: str, output: str):

    adata = sciv.fl.read_h5ad(adata_file)
    _stability_data_ = pd.read_table(data_file, header=0)

    new_output = os.path.join(output, name)
    file.makedirs(new_output)

    sciv.pl.heatmap(adata.T, width=8.5, height=3.2, square=False, annot=True, x_name="Noise", y_name="Indicator", output=os.path.join(new_output, f"score_noise_mean_heatmap.pdf"))

    # need_stability_data = _stability_data_[_stability_data_["noise"] <= 0.85]
    x_ticks = np.round(np.linspace(0, 0.95, 20), 2)
    sciv.pl.base_line(_stability_data_, width=3, x="noise", y="value", label="sub_label", x_ticks=x_ticks, x_name="Noise", y_name="Score", legend="Method", legend_list=self_legend_list, output=os.path.join(new_output, f"score_noise_{method_name}.pdf"))
    sciv.pl.base_line(_stability_data_, width=3, x="noise", y="value", label="sub_label", x_ticks=x_ticks, y_limit=(0, 1), x_name="Noise", y_name="Score", legend="Method", legend_list=self_en_legend_list, output=os.path.join(new_output, f"score_noise_{method_name}_en.pdf"))
    sciv.pl.base_line(_stability_data_, width=3, x="noise", y="value", label="sub_label", x_ticks=x_ticks, y_limit=(0, 1), x_name="Noise", y_name="Score", legend="Method", legend_list=self_ablation_legend_list, output=os.path.join(new_output, f"score_noise_{method_name}_ablation.pdf"))
    sciv.pl.base_line(_stability_data_, width=3, x="noise", y="value", label="sub_label", x_ticks=x_ticks, x_name="Noise", y_name="Score", legend="Method", legend_list=self_all_legend_list, output=os.path.join(new_output, f"score_noise_{method_name}_all.pdf"))
    sciv.pl.base_line(_stability_data_, width=3, x="noise", y="value", label="sub_label", x_ticks=x_ticks, y_limit=(0, 1), x_name="Noise", y_name="Score", legend="Method", legend_list=self_en_ablation_legend_list, output=os.path.join(new_output, f"score_noise_{method_name}_en_ablation.pdf"))
    sciv.pl.base_line(_stability_data_, width=3, x="noise", y="value", label="sub_label", x_ticks=x_ticks, x_name="Noise", y_name="Score", legend="Method", legend_list=self_en_all_legend_list, output=os.path.join(new_output, f"score_noise_{method_name}_en_all.pdf"))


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
    sciv.pl.base_line(
        score_group_all_data,
        width=7,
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
        sciv.pl.three_venn(
            self_data, scavenge_data, gchromvar_data,
            method_name.upper(), "SCAVENGE", "g-chromVAR",
            output=os.path.join(new_output, f"score_trait_count_{method_name}_{threshold}_{variant_size}.pdf")
        )
    else:
        sciv.pl.two_venn(
            self_data, scavenge_data, method_name.upper(), "SCAVENGE",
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

    sciv.pl.base_pie(
        [_size1_, self_value.size - _size1_],
        labels=[method_name.upper(), "SCAVENGE"],
        colors=["#66c2a5", "#fc8d62"],
        output=os.path.join(new_output, f"score_trait_advantage_{method_name}_scavenge_{threshold}_{variant_size}.pdf")
    )

    sciv.pl.base_pie(
        [_size2_, self_value.size - _size2_],
        labels=[method_name.upper(), "g-chromVAR"],
        colors=["#66c2a5", "#fc8d62"],
        output=os.path.join(new_output, f"score_trait_advantage_{method_name}_gchromvar_{threshold}_{variant_size}.pdf")
    )


if __name__ == '__main__':
    print("run...")

    file = StaticMethod("compare")

    method_name: str = "sciv"

    base_path: str = "/public/home/lcq/rgzn/yuzhengmin/keti/topic/result/GSE139369_ELM_sim_6"
    plot_path: str = "/public/home/lcq/rgzn/yuzhengmin/keti/topic/plot/GSE139369_ELM_sim_6"
    compare_path: str = "/public/home/lcq/rgzn/yuzhengmin/keti/topic/comparison_result/sc_variant/scATAC"

    # read trait information
    trait_path: str = f"/public/home/lcq/rgzn/yuzhengmin/keti/project_code/sciv_reproducibility/simulate/PBMC/journal/cell_type6/data"
    trait_info = pd.read_excel(os.path.join(trait_path, "traits.xlsx"), sheet_name="Loop4")
    trait_info.index = trait_info["f_trait_abbr"].astype(str) + ", " + trait_info["f_author"].astype(str)

    # ['CD4', 'CD8', 'Ery', 'Mono', 'B', 'NK']
    trait_cluster_map: dict = dict(zip(trait_info.index, [t.split(",") if len(t.split(",")) > 1 else t for t in trait_info["f_cell_type_map"]]))

    trait_list: list = list(trait_info["f_trait_code"])
    trait_id_list: list = list(trait_info.index)

    legend_list = [method_name, f'{method_name}_m_knn', f'{method_name}_ncw', f'{method_name}_nsw', f'{method_name}_ncsw', f'{method_name}_en', f'{method_name}_en_m_knn', f'{method_name}_en_ncw', f'{method_name}_en_nsw', f'{method_name}_en_ncsw', 'SCAVENGE_en', 'SCAVENGE', 'g-chromVAR', 'benchmark']
    self_legend_list = [method_name, "SCAVENGE", "g-chromVAR", "benchmark"]
    self_en_legend_list = [f"{method_name}_en", "SCAVENGE_en"]
    self_ablation_legend_list = [method_name, f"{method_name}_m_knn", f"{method_name}_nsw", f"{method_name}_ncw", f"{method_name}_ncsw"]
    self_all_legend_list = [method_name, f"{method_name}_m_knn", f"{method_name}_nsw", f"{method_name}_ncw", f"{method_name}_ncsw", "g-chromVAR", "SCAVENGE", "benchmark"]

    self_en_ablation_legend_list = [f"{method_name}_en", f"{method_name}_en_m_knn", f"{method_name}_en_ncw", f"{method_name}_en_nsw", f"{method_name}_en_ncsw"]
    self_en_all_legend_list = [f"{method_name}_en", f"{method_name}_en_m_knn", f"{method_name}_en_ncw", f"{method_name}_en_nsw", f"{method_name}_en_ncsw", "SCAVENGE_en"]

    show_legend_list = {
        "all": legend_list,
        method_name: self_legend_list,
        f"{method_name}_en": self_en_legend_list,
        f"{method_name}_ablation": self_ablation_legend_list,
        f"{method_name}_all_ablation": self_all_legend_list,
        f"{method_name}_en_ablation": self_en_ablation_legend_list,
        f"{method_name}_en_all_ablation": self_en_all_legend_list,
    }

    """
    `set_score`:
        View information on your own method related indicators.
    `set_compare_score`:
        Comparative methods: `SCAVENGE`, `g-chromVAR`
        View the relevant indicators for each trait based on the simulation data results.
    Calculate relevant indicator information: `Accuracy`, `Recall`, `F1`, `AUROC`, `AUPRC`
    """

    set_score(adata_file=f"{base_path}/data/trs.h5ad", filename="trait_score.txt")
    set_compare_score(f"{compare_path}/GSE139369_ELM_sim_6/GSE139369_ELM_sim_6_trs.h5ad")

    # Organize the results of relevant indicators and calculate the average integration based on the relevant indicators.
    score, score_group = create_method_score(
        score1=f"{base_path}/data/trait_score.txt",
        score2=f"{compare_path}/GSE139369_ELM_sim_6/trait_score.txt"
    )
    sciv.fl.save_h5ad(score, f"{base_path}/data/trs_method_score.h5ad")
    sciv.fl.save_h5ad(score_group, f"{base_path}/data/trs_method_score_group.h5ad")

    # Noise effect data
    noise_rates = np.array(range(1, 20)) / 20

    for noise in noise_rates:

        set_score(adata_file=f"{base_path}/data_{noise}/trs.h5ad")
        set_compare_score(f"{compare_path}/GSE139369_ELM_sim_6_{noise}/GSE139369_ELM_sim_6_trs_{noise}.h5ad")

        score, score_group = create_method_score(
            score1=f"{base_path}/data_{noise}/trait_score.txt",
            score2=f"{compare_path}/GSE139369_ELM_sim_6_{noise}/trait_score.txt"
        )
        sciv.fl.save_h5ad(score, f"{base_path}/data_{noise}/trs_method_score.h5ad")
        sciv.fl.save_h5ad(score_group, f"{base_path}/data_{noise}/trs_method_score_group.h5ad")

    score_group_files = {0: f"{base_path}/data/trs_method_score_group.h5ad"}

    for noise in noise_rates:
        score_group_files.update({noise: f"{base_path}/data_{noise}/trs_method_score_group.h5ad"})

    stability_adata, stability_data = score_stability(score_group_files)
    sciv.fl.save_h5ad(stability_adata, f"{base_path}/data/trs_method_score_stability_loop4.h5ad")
    stability_data.to_csv(f"{base_path}/data/trs_method_score_stability_loop4.txt", sep="\t", index=False)

    del stability_data, stability_adata

    """
    Plot
    """

    def _loop_(data_group, data, threshold: float, variant_size: int):
        self_value = sciv.ul.to_dense(data_group[:, method_name].X, is_array=True).flatten()
        scavenge_value = sciv.ul.to_dense(data_group[:, "SCAVENGE"].X, is_array=True).flatten()
        gchromvar_value = sciv.ul.to_dense(data_group[:, "g-chromVAR"].X, is_array=True).flatten()
        data_loop = data[((self_value > threshold) | (scavenge_value > threshold) | (gchromvar_value > threshold)) & (data_group.obs["count"] > variant_size), :]
        loop_traits = pd.merge(data_loop.obs, trait_info, left_index=True, right_index=True, how="inner")
        loop_traits = loop_traits[trait_info.columns]
        loop_traits.to_excel(os.path.join(trait_path, f"traits_{threshold}_{variant_size}.xlsx"), index=False)
        return data_loop


    threshold_value: float = 0.5
    variant_size_value: int = 50

    variant_size_list: list = list(range(0, 51, 10))
    variant_size_list.extend(list(range(50, 1001, 50)))

    variant_size_plot(
        score_group_file=f"{base_path}/data/trs_method_score_group.h5ad",
        output=f"{plot_path}/compare",
        variant_sizes=variant_size_list
    )

    variant_size_plot(
        score_group_file=f"{base_path}/data/trs_method_score_group.h5ad",
        output=f"{plot_path}/compare",
        threshold=threshold_value,
        variant_sizes=variant_size_list
    )

    score_trait_count(
        score_group_file=f"{base_path}/data/trs_method_score_group.h5ad",
        output=f"{plot_path}/compare",
        threshold=threshold_value,
        variant_size=0
    )

    score_trait_count(
        score_group_file=f"{base_path}/data/trs_method_score_group.h5ad",
        output=f"{plot_path}/compare",
        threshold=threshold_value,
        variant_size=variant_size_value
    )

    score_trait_advantage_count(
        score_group_file=f"{base_path}/data/trs_method_score_group.h5ad",
        output=f"{plot_path}/compare"
    )

    score_trait_advantage_count(
        score_group_file=f"{base_path}/data/trs_method_score_group.h5ad",
        output=f"{plot_path}/compare",
        threshold=threshold_value
    )

    score_trait_advantage_count(
        score_group_file=f"{base_path}/data/trs_method_score_group.h5ad",
        output=f"{plot_path}/compare",
        threshold=threshold_value,
        variant_size=variant_size_value
    )


    def _loop5_(data_group, data):
        return _loop_(data_group, data, threshold_value, variant_size_value)


    traits = [
        "CD14+_GD01927, Orrù V. et al",
        "RDW_GD01071, Chen MH. et al",
        "LC_GD01045, Chen MH. et al",
        "CD8+_GD01821, Orrù V. et al",
        "CD4+_GD01513, Orrù V. et al",
        "NK_GD01471, Orrù V. et al",
        "B_GD01625, Orrù V. et al"
    ]

    plot(
        score_file=f"{base_path}/data/trs_method_score.h5ad",
        score_group_file=f"{base_path}/data/trs_method_score_group.h5ad",
        name="score",
        output=f"{plot_path}/compare"
    )

    # This result plots are the main text images of the article
    plot(
        score_file=f"{base_path}/data/trs_method_score.h5ad",
        score_group_file=f"{base_path}/data/trs_method_score_group.h5ad",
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
    sciv.fl.save_h5ad(stability_adata, f"{base_path}/data/trs_method_score_stability_loop5.h5ad")
    stability_data.to_csv(f"{base_path}/data/trs_method_score_stability_loop5.txt", sep="\t", index=False)

    del stability_data, stability_adata

    """
    rate plot
    """

    for sheet_name in ["loop4", "loop5"]:
        plot_noise(
            adata_file=f"{base_path}/data/trs_method_score_stability_{sheet_name}.h5ad",
            data_file=f"{base_path}/data/trs_method_score_stability_{sheet_name}.txt",
            name=f"score_stability_{sheet_name}",
            output=f"{plot_path}/compare"
        )

    def _loop5_noise_(_, data):
        return data[trait_good_list, :]

    for noise in noise_rates:
        plot(
            score_file=f"{base_path}/data_{noise}/trs_method_score.h5ad",
            score_group_file=f"{base_path}/data_{noise}/trs_method_score_group.h5ad",
            name=f"score_{noise}",
            output=f"{plot_path}/compare",
            callback=_loop5_noise_
        )
