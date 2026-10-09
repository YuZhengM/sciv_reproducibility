# -*- coding: UTF-8 -*-

import os.path

import anndata as ad
import pandas as pd
from matplotlib import pyplot as plt
import sciv

file = sciv.ul.file_method("simulate_plot")

base_path: str = "/public/home/lcq/yuzhengmin/data/keti"
plot_path: str = "/public/home/lcq/yuzhengmin/data/keti/topic/plot/GSE139369_ELM_sim_6/compare/level"
sciv.ul.file_method().makedirs(plot_path)

sim_file_dict = {
    "2": f"{base_path}/topic/result/GSE139369_ELM_sim_2/data/trs_method_score_group.h5ad",
    "3": f"{base_path}/topic/result/GSE139369_ELM_sim_3/data/trs_method_score_group.h5ad",
    "4": f"{base_path}/topic/result/GSE139369_ELM_sim_4/data/trs_method_score_group.h5ad",
    "5": f"{base_path}/topic/result/GSE139369_ELM_sim_5/data/trs_method_score_group.h5ad",
    "6": f"{base_path}/topic/result/GSE139369_ELM_sim_6/noise_0/data/trs_method_score_group.h5ad"
}


sim_adata_list = []

for level, sim_file in sim_file_dict.items():
    sim_adata = sciv.fl.read_h5ad(sim_file)
    sim_adata.obs["level"] = level
    sim_adata.obs.index = sim_adata.obs.index + "_" +  sim_adata.obs["level"].astype(str)
    sim_adata_list.append(sim_adata)


sim_all_data = ad.concat(sim_adata_list, axis=0)

self_legend_list = ["sciv", "SCAVENGE", "g-chromVAR", "Benchmark"]
self_en_legend_list = ["sciv_en", "SCAVENGE_en"]

df = sciv.pp.adata_map_df(sim_all_data)

df_trs = df[df["y_index"].isin(self_legend_list)]
df_trs["method"] = pd.Categorical(df_trs["y_index"], categories=self_legend_list, ordered=True)
df_trs.sort_values(by=["level", "method"], inplace=True)

sciv.ul.fig, sciv.ul.ax = plt.subplots(figsize=(3, 1.8))
sciv.pl.bar_significance(
    df_trs,
    x="level",
    y="value",
    hue="method",
    legend="Method",
    legend_list=self_legend_list,
    ci=95,
    x_name="The number of cell types",
    y_name="Score",
    y_limit=(-0.03, 1),
    line_width=0.4,
    anchor="sciv",
    close=True,
    output=os.path.join(plot_path, "trs_sciv_cell_type_level.pdf")
)

df_en = df[df["y_index"].isin(self_en_legend_list)]
df_en["method"] = pd.Categorical(df_en["y_index"], categories=self_en_legend_list, ordered=True)
df_en.sort_values(by=["level", "method"], inplace=True)

sciv.ul.fig, sciv.ul.ax = plt.subplots(figsize=(2, 1.8))
sciv.pl.bar_significance(
    df_en,
    x="level",
    y="value",
    hue="method",
    legend="Method",
    legend_list=self_en_legend_list,
    ci=95,
    start_color_index=13,
    x_name="The number of cell types",
    y_name="Score",
    y_limit=(0, 1),
    line_width=0.4,
    anchor=f"sciv_en",
    close=True,
    output=os.path.join(plot_path, "trs_sciv_cell_type_level_en.pdf")
)

sim_trait_file_dict = {
    "2": f"{base_path}/project_code/sciv_reproducibility/simulate/PBMC/journal/cell_type_lt_6/data/traits2_0.5_50.xlsx",
    "3": f"{base_path}/project_code/sciv_reproducibility/simulate/PBMC/journal/cell_type_lt_6/data/traits3_0.5_50.xlsx",
    "4": f"{base_path}/project_code/sciv_reproducibility/simulate/PBMC/journal/cell_type_lt_6/data/traits4_0.5_50.xlsx",
    "5": f"{base_path}/project_code/sciv_reproducibility/simulate/PBMC/journal/cell_type_lt_6/data/traits5_0.5_50.xlsx",
    "6": f"{base_path}/project_code/sciv_reproducibility/simulate/PBMC/journal/cell_type6/data/traits_0.5_50.xlsx"
}

sim_trait_info_list = []

for level, sim_trait_file in sim_trait_file_dict.items():
    sim_trait_info = pd.read_excel(sim_trait_file)
    sim_trait_info["level"] = level
    sim_trait_info.index = (sim_trait_info["f_trait_abbr"] + ", " + sim_trait_info["f_author"]
                            + "_" + sim_trait_info["level"].astype(str))
    sim_trait_info_list.append(sim_trait_info)

sim_all_trait_info = pd.concat(sim_trait_info_list, axis=0)


sim_all_filter_data = sim_all_data[sim_all_trait_info.index].copy()


df = sciv.pp.adata_map_df(sim_all_filter_data)

df_trs = df[df["y_index"].isin(self_legend_list)]
df_trs["method"] = pd.Categorical(df_trs["y_index"], categories=self_legend_list, ordered=True)
df_trs.sort_values(by=["level", "method"], inplace=True)

sciv.ul.fig, sciv.ul.ax = plt.subplots(figsize=(3, 1.8))
sciv.pl.bar_significance(
    df_trs,
    x="level",
    y="value",
    hue="method",
    legend="Method",
    legend_list=self_legend_list,
    ci=95,
    x_name="The number of cell types",
    y_name="Score",
    y_limit=(-0.03, 1),
    line_width=0.4,
    anchor="sciv",
    close=True,
    output=os.path.join(plot_path, "trs_sciv_cell_type_level_filter.pdf")
)

df_en = df[df["y_index"].isin(self_en_legend_list)]
df_en["method"] = pd.Categorical(df_en["y_index"], categories=self_en_legend_list, ordered=True)
df_en.sort_values(by=["level", "method"], inplace=True)

sciv.ul.fig, sciv.ul.ax = plt.subplots(figsize=(2, 1.8))
sciv.pl.bar_significance(
    df_en,
    x="level",
    y="value",
    hue="method",
    legend="Method",
    legend_list=self_en_legend_list,
    ci=95,
    start_color_index=13,
    x_name="The number of cell types",
    y_name="Score",
    y_limit=(0, 1),
    line_width=0.4,
    anchor=f"sciv_en",
    close=True,
    output=os.path.join(plot_path, "trs_sciv_cell_type_level_en_filter.pdf")
)
