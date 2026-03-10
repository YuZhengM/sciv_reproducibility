# -*- coding: UTF-8 -*-

import os.path
from typing import Tuple
from multiprocessing import Pool

import numpy as np
import pandas as pd
from tqdm import tqdm
from anndata import AnnData
from pandas import DataFrame
import sciv
from sciv.util import to_sparse, to_dense, log, collection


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
        accuracies, recalls, f1s, aurocs, auprcs = result.get()
        adata.var[f"{info}_accuracy"] = accuracies
        adata.var[f"{info}_recall"] = recalls
        adata.var[f"{info}_f1"] = f1s
        adata.var[f"{info}_auroc"] = aurocs
        adata.var[f"{info}_auprc"] = auprcs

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


def score_stability(_trait_info_: DataFrame, files: dict) -> Tuple[AnnData, DataFrame]:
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
        adata_i = adata_i[_trait_info_["id"], :]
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


if __name__ == '__main__':
    print("run...")

    method_name: str = "sciv"

    base_path: str = "/public/home/lcq/rgzn/yuzhengmin/keti/topic/result/GSE139369_ELM_sim_6"
    compare_path: str = "/public/home/lcq/rgzn/yuzhengmin/keti/topic/comparison_result/sc_variant/scATAC"

    # read trait information
    file_path: str = "/public/home/lcq/rgzn/yuzhengmin/keti/project_code/sciv_reproducibility"
    trait_anno_file: str = f"{file_path}/simulate/PBMC/journal/cell_type6/data/traits.xlsx"
    trait_info = pd.read_excel(trait_anno_file, sheet_name="Loop4")

    # ['CD4', 'CD8', 'Ery', 'Mono', 'B', 'NK']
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

    set_score(adata_file=f"{base_path}/data/trs.h5ad", filename="trait_score.txt")
    set_compare_score(f"{compare_path}/GSE139369_ELM_sim_6/GSE139369_ELM_sim_6_trs.h5ad")

    """
    Organize the results of relevant indicators and calculate the average integration based on the relevant indicators.
    """

    score, score_group = create_method_score(
        score1=f"{base_path}/data/trait_score.txt",
        score2=f"{compare_path}/GSE139369_ELM_sim_6/trait_score.txt"
    )
    sciv.fl.save_h5ad(score, f"{base_path}/data/trs_method_score.h5ad")
    sciv.fl.save_h5ad(score_group, f"{base_path}/data/trs_method_score_group.h5ad")

    """
    Noise effect data
    """

    noise_rates = np.array(range(1, 20)) / 20

    for noise in noise_rates:

        set_score(adata_file=f"{base_path}/data_{noise}/trs.h5ad")
        set_compare_score(f"{compare_path}/GSE139369_ELM_sim_{noise}/GSE139369_ELM_sim_trs_{noise}.h5ad")

        score, score_group = create_method_score(
            score1=f"{base_path}/data_{noise}/trait_score.txt",
            score2=f"{compare_path}/GSE139369_ELM_sim_{noise}/trait_score.txt"
        )
        sciv.fl.save_h5ad(score, f"{base_path}/data_{noise}/trs_method_score.h5ad")
        sciv.fl.save_h5ad(score_group, f"{base_path}/data_{noise}/trs_method_score_group.h5ad")

    """
    Group each rate and form the resulting results.
    run _compare_plot_.py
    """

    for sheet_name in ["Loop4", "Loop5"]:
        _trait_info_ = pd.read_excel(trait_anno_file, sheet_name=sheet_name)
        _trait_info_["id"] = _trait_info_["f_trait_abbr"].astype(str) + ", " + _trait_info_["f_author"].astype(str)

        score_group_files = {0: f"{base_path}/data/trs_method_score_group.h5ad"}

        for noise in noise_rates:
            score_group_files.update({noise: f"{base_path}/data_{noise}/trs_method_score_group.h5ad"})

        stability_adata, stability_data = score_stability(_trait_info_, score_group_files)
        sciv.fl.save_h5ad(stability_adata, f"{base_path}/data/trs_method_score_stability_{sheet_name}.h5ad")
        stability_data.to_csv(f"{base_path}/data/trs_method_score_stability_{sheet_name}.txt", sep="\t", index=False)

        del _trait_info_, sheet_name

    """
    The results of different algorithm parameters.
    run _params_.py
    """
    #
    # trait_info_loop5 = pd.read_excel(trait_anno_file, sheet_name="Loop5")
    # trait_info_loop5["id"] = trait_info_loop5["f_trait_abbr"].astype(str) + ", " + trait_info_loop5["f_author"].astype(str)
    #
    # params_all_data_list = []
    #
    # k_array = np.array(range(10, 101, 5))
    # or_k_array = np.array(range(0, 51, 5))
    # or_k_array[0] = 1
    # weight_array = np.array(range(0, 11)) / 10
    #
    # k_or_k_weight_array = []
    #
    # for _k_ in k_array:
    #     for _or_k_ in or_k_array:
    #         for _weight_ in weight_array:
    #             k_or_k_weight_array.append(f"{_k_}_{_or_k_}_{_weight_}")
    #
    # smknn_data = form_params_file(k_or_k_weight_array, "smknn", trait_info_loop5)
    # params_all_data_list.append(smknn_data)
    #
    # max_epochs_array = np.array(range(0, 101, 10))
    # max_epochs_array[0] = 1
    # max_epochs_data = form_params_file(max_epochs_array, "max_epochs", trait_info_loop5)
    # params_all_data_list.append(max_epochs_data)
    #
    # early_stopping_patience_array = np.array(range(2, 51, 4))
    # early_stopping_patience_data = form_params_file(early_stopping_patience_array, "early_stopping_patience", trait_info_loop5)
    # params_all_data_list.append(early_stopping_patience_data)
    #
    # resolution_array = np.array(range(1, 21)) / 10
    # resolution_data = form_params_file(resolution_array, "resolution", trait_info_loop5)
    # params_all_data_list.append(resolution_data)
    #
    # k_array = np.array(range(10, 51, 5))
    # k_data = form_params_file(k_array, "k", trait_info_loop5)
    # params_all_data_list.append(k_data)
    #
    # or_k_array = np.array(range(0, 31, 5))
    # or_k_array[0] = 1
    # or_k_data = form_params_file(or_k_array, "or_k", trait_info_loop5)
    # params_all_data_list.append(or_k_data)
    #
    # weight_array = np.array(range(0, 10)) / 10
    # weight_data = form_params_file(weight_array, "weight", trait_info_loop5)
    # params_all_data_list.append(weight_data)
    #
    # epsilon_array = [0.1, 1e-2, 1e-3, 1e-4, 1e-5, 1e-6]
    # epsilon_data = form_params_file(epsilon_array, "epsilon", trait_info_loop5)
    # params_all_data_list.append(epsilon_data)
    #
    # gamma_array = [0.01, 0.02, 0.03, 0.04, 0.05, 0.06, 0.07, 0.08, 0.09, 0.10, 0.11, 0.12, 0.13, 0.14, 0.15]
    # gamma_data = form_params_file(gamma_array, "gamma", trait_info_loop5)
    # params_all_data_list.append(gamma_data)
    #
    # # params_all_data_list = [pd.read_table(f"{base_path}_max_epochs/data/trait_score_max_epochs.txt"),
    # #                         pd.read_table(f"{base_path}_early_stopping_patience/data/trait_score_early_stopping_patience.txt"),
    # #                         pd.read_table(f"{base_path}_resolution/data/trait_score_resolution.txt"),
    # #                         pd.read_table(f"{base_path}_k/data/trait_score_k.txt"),
    # #                         pd.read_table(f"{base_path}_or_k/data/trait_score_or_k.txt"),
    # #                         pd.read_table(f"{base_path}_weight/data/trait_score_weight.txt"),
    # #                         pd.read_table(f"{base_path}_epsilon/data/trait_score_epsilon.txt"),
    # #                         pd.read_table(f"{base_path}_gamma/data/trait_score_gamma.txt")]
    #
    # params_all_data = pd.concat(params_all_data_list, axis=0)
    # params_all_data.to_csv(f"{base_path}/data/trait_score_params.txt", sep="\t", index=False, encoding="utf-8", lineterminator="\n")
