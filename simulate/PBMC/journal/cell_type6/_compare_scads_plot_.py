# -*- coding: UTF-8 -*-

import os.path

import pandas as pd
import sciv
import anndata as ad
from anndata import AnnData
from matplotlib import pyplot as plt
from sciv.util import file_method


def plot(score_adata: AnnData, output: str):

    file.makedirs(output)

    df = sciv.pp.adata_map_df(score_adata)
    df["score_labels"] = pd.Categorical(df["score_labels"], categories=indicator_list, ordered=True)
    df = df.sort_values(by="score_labels")

    sciv.ul.fig, sciv.ul.ax = plt.subplots(figsize=(2.3, 1.8))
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
        y_limit=(0, 1),
        line_width=0.4,
        anchor=method_name,
        close=True,
        output=os.path.join(output, f"score_{method_name}.pdf")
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
        output=os.path.join(output, f"score_{method_name}_en.pdf")
    )


if __name__ == '__main__':
    print("run...")

    file = file_method("compare")

    method_name: str = "sciv"

    base_path: str = "/public/home/lcq/yuzhengmin/data/keti"
    # base_path: str = "/work/home/ac1dyrvmyl/keti"
    # base_path: str = "/mnt/h/keti"
    # base_path: str = "H:/keti"

    plot_path: str = f"{base_path}/topic/plot/GSE139369_ELM_sim_6/scads"
    sciv_score_file: str = f"{base_path}/topic/result/GSE139369_ELM_sim_6/noise_0/data/trs_method_score.h5ad"
    scads_score_file: str = f"{base_path}/topic/comparison_result/scads/result/GSE139369_ELM_sim_6_scads_0_method_score.h5ad"

    # read trait information
    trait_path: str = f"{base_path}/project_code/sciv_reproducibility/simulate/PBMC/journal/cell_type6/data"
    trait_info = pd.read_excel(os.path.join(trait_path, "traits.xlsx"), sheet_name="Loop4")
    trait_info.index = trait_info["f_trait_abbr"].astype(str) + ", " + trait_info["f_author"].astype(str)

    sciv_score = sciv.fl.read_h5ad(sciv_score_file)
    scads_score = sciv.fl.read_h5ad(scads_score_file)
    sciv_score = sciv_score[sciv_score.obs.index.isin(scads_score.obs.index)].copy()

    trait_info = trait_info[trait_info.index.isin(scads_score.obs.index)]

    # ['CD4', 'CD8', 'Ery', 'Mono', 'B', 'NK']
    trait_cluster_map: dict = dict(zip(trait_info.index, [t.split(",") if len(t.split(",")) > 1 else t for t in trait_info["f_cell_type_map"]]))

    trait_list: list = list(trait_info["f_trait_code"])
    trait_id_list: list = list(trait_info.index)

    indicator_list: list[str] = ["F1", "auPRC", "auROC", "MCC"]

    sciv_score_need = sciv_score[:, (sciv_score.var["score_labels"].isin(indicator_list) & sciv_score.var["sub_label"].isin(["sciv", "sciv_en"]))].copy()
    scads_score_need = scads_score[sciv_score_need.obs.index, (scads_score.var["score_labels"].isin(indicator_list) & scads_score.var["sub_label"].isin(["scads", "scads_sig_cells"]))].copy()

    method_score = ad.concat([sciv_score_need, scads_score_need], axis=1)

    self_legend_list = ["sciv", "scads"]
    self_en_legend_list = ["sciv_en", "scads_sig_cells"]

    plot(score_adata=method_score, output=plot_path)
