# -*- coding: UTF-8 -*-

import os.path
from typing import Any
from multiprocessing import Pool

import numpy as np
import pandas as pd
from tqdm import tqdm
from anndata import AnnData
from pandas import DataFrame
import sciv
from sciv.util import log, collection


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


def form_params_file(params: collection, name: str) -> DataFrame:

    params_data_list = []

    for param in params:
        params_data = set_score(adata_file=f"{base_path}_{name}/data/trs_{name}_{param}.h5ad", filename=f"trait_score_{param}.txt")
        params_data["param_name"] = name
        params_data["param_value"] = param
        params_data_list.append(params_data)
        del params_data

    params_data = pd.concat(params_data_list, axis=0)
    params_data.to_csv(f"{base_path}_{name}/data/trait_score_{name}.txt", sep="\t", index=False, encoding="utf-8", lineterminator="\n")

    return params_data

if __name__ == '__main__':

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

    params_all_data_list = []

    max_epochs_array = np.array(range(0, 1001, 25))
    max_epochs_array[0] = 1
    max_epochs_data = form_params_file(max_epochs_array, "max_epochs")
    params_all_data_list.append(max_epochs_data)

    early_stopping_patience_array = np.array(range(0, 101, 5)).astype(int)
    early_stopping_patience_array[0] = 2
    early_stopping_patience_data = form_params_file(early_stopping_patience_array, "early_stopping_patience")
    params_all_data_list.append(early_stopping_patience_data)

    lr_array = [1e-2, 1e-3, 1e-4, 1e-5, 1e-6]
    lr_data = form_params_file(lr_array, "lr")
    params_all_data_list.append(lr_data)

    resolution_array = np.array(range(1, 21)) / 10
    resolution_data = form_params_file(resolution_array, "resolution")
    params_all_data_list.append(resolution_data)

    kernel_array = ["laplacian", "gaussian"]
    kernel_data = form_params_file(kernel_array, "kernel")
    params_all_data_list.append(kernel_data)

    local_k_array = np.array(range(5, 31, 5))
    local_k_data = form_params_file(local_k_array, "local_k")
    params_all_data_list.append(local_k_data)

    diff_peak_value_array = ['emp_effect', 'bayes_factor', 'emp_prob1', 'all']
    diff_peak_value_data = form_params_file(diff_peak_value_array, "diff_peak_value")
    params_all_data_list.append(diff_peak_value_data)

    epsilon_array = [0.1, 1e-2, 1e-3, 1e-4, 1e-5, 1e-6]
    epsilon_data = form_params_file(epsilon_array, "epsilon")
    params_all_data_list.append(epsilon_data)

    gamma_array = [0, 0.01, 0.02, 0.03, 0.04, 0.05, 0.06, 0.07, 0.08, 0.09, 0.10, 0.11, 0.12, 0.13, 0.14, 0.15]
    gamma_data = form_params_file(gamma_array, "gamma")
    params_all_data_list.append(gamma_data)

    p_array = [1, 2, 3]
    p_data = form_params_file(p_array, "p")
    params_all_data_list.append(p_data)

    enrichment_gamma_array = [0, 0.01, 0.02, 0.03, 0.04, 0.05, 0.06, 0.07, 0.08, 0.09, 0.10, 0.11, 0.12, 0.13, 0.14, 0.15]
    enrichment_gamma_data = form_params_file(enrichment_gamma_array, "enrichment_gamma")
    params_all_data_list.append(enrichment_gamma_data)

    enrichment_threshold_array = ['golden', 'half', 'e', 'pi', 'none']
    enrichment_threshold_data = form_params_file(enrichment_threshold_array, "enrichment_threshold")
    params_all_data_list.append(enrichment_threshold_data)

    credible_threshold_array = [-3, -2.5, -2, -1.5, -0.1, -0.5, 0, 0.5, 1, 1.5, 2, 2.5, 3]
    credible_threshold_data = form_params_file(credible_threshold_array, "credible_threshold")
    params_all_data_list.append(credible_threshold_data)

    # params_all_data_list = [pd.read_table(f"{base_path}_max_epochs/data/trait_score_max_epochs.txt"),
    #                         pd.read_table(f"{base_path}_early_stopping_patience/data/trait_score_early_stopping_patience.txt"),
    #                         pd.read_table(f"{base_path}_lr/data/trait_score_lr.txt"),
    #                         pd.read_table(f"{base_path}_resolution/data/trait_score_resolution.txt"),
    #                         pd.read_table(f"{base_path}_kernel/data/trait_score_kernel.txt"),
    #                         pd.read_table(f"{base_path}_local_k/data/trait_score_local_k.txt"),
    #                         pd.read_table(f"{base_path}_diff_peak_value/data/trait_score_diff_peak_value.txt"),
    #                         pd.read_table(f"{base_path}_epsilon/data/trait_score_epsilon.txt"),
    #                         pd.read_table(f"{base_path}_gamma/data/trait_score_gamma.txt"),
    #                         pd.read_table(f"{base_path}_p/data/trait_score_p.txt"),
    #                         pd.read_table(f"{base_path}_enrichment_gamma/data/trait_score_enrichment_gamma.txt"),
    #                         pd.read_table(f"{base_path}_enrichment_threshold/data/trait_score_enrichment_threshold.txt"),
    #                         pd.read_table(f"{base_path}_credible_threshold/data/trait_score_credible_threshold.txt")]

    params_all_data = pd.concat(params_all_data_list, axis=0)
    params_all_data.to_csv(f"{base_path}/data/trait_score_params.txt", sep="\t", index=False, encoding="utf-8", lineterminator="\n")
