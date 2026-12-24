# -*- coding: UTF-8 -*-

import os.path

import anndata as ad
import numpy as np
import pandas as pd
from matplotlib import pyplot as plt
import sciv

file = sciv.ul.file_method("simulate_plot")

base_path: str = "/public/home/lcq/yuzhengmin/data/keti"
# base_path: str = "/mnt/h/keti"
plot_path: str = f"{base_path}/topic/plot/GSE139369_ELM_sim_6/compare/ncells"
sciv.ul.file_method().makedirs(plot_path)

cell_counts = np.array([500, 1000, 1500, 2000, 2500, 3000, 4000, 5000]).astype(str)

sim_adata_list = []

for count in cell_counts:
    sim_file = f"{base_path}/topic/result/GSE139369_ELM_sim_6/ncells_{count}/data/trs_method_score_group.h5ad"
    sim_adata = sciv.fl.read_h5ad(sim_file)
    sim_adata.obs["count"] = count
    sim_adata.obs.index = sim_adata.obs.index + "_" +  sim_adata.obs["count"].astype(str)
    sim_adata_list.append(sim_adata)

sim_all_data = ad.concat(sim_adata_list, axis=0)

self_legend_list = ["sciv", "SCAVENGE", "g-chromVAR", "Benchmark"]
self_en_legend_list = ["sciv_en", "SCAVENGE_en"]

df = sciv.pp.adata_map_df(sim_all_data)

df_trs = df[df["y_index"].isin(self_legend_list)]
df_trs["count"] = pd.Categorical(df_trs["count"], categories=cell_counts, ordered=True)
df_trs["method"] = pd.Categorical(df_trs["y_index"], categories=self_legend_list, ordered=True)
df_trs.sort_values(by=["count", "method"], inplace=True)

sciv.ul.fig, sciv.ul.ax = plt.subplots(figsize=(4, 1.8))
sciv.pl.bar_significance(
    df_trs,
    x="count",
    y="value",
    hue="method",
    legend="Method",
    legend_list=self_legend_list,
    ci=95,
    x_name="Number of cells per cell type",
    y_name="Score",
    y_limit=(0, 1),
    line_width=0.4,
    close=True,
    output=os.path.join(plot_path, "trs_sciv_cell_count.pdf")
)
sciv.ul.fig, sciv.ul.ax = plt.subplots(figsize=(4.3, 1.8))
sciv.pl.line_significance(
    df_trs,
    x="count",
    y="value",
    hue="method",
    legend="Method",
    legend_list=self_legend_list,
    ci=95,
    x_name="Number of cells per cell type",
    y_name="Score",
    y_limit=(0, 1),
    marker_size=4,
    line_width=0.4,
    close=True,
    output=os.path.join(plot_path, "trs_sciv_cell_count_line.pdf")
)

df_en = df[df["y_index"].isin(self_en_legend_list)]
df_en["count"] = pd.Categorical(df_en["count"], categories=cell_counts, ordered=True)
df_en["method"] = pd.Categorical(df_en["y_index"], categories=self_en_legend_list, ordered=True)
df_en.sort_values(by=["count", "method"], inplace=True)

sciv.ul.fig, sciv.ul.ax = plt.subplots(figsize=(3, 1.8))
sciv.pl.bar_significance(
    df_en,
    x="count",
    y="value",
    hue="method",
    legend="Method",
    legend_list=self_en_legend_list,
    ci=95,
    start_color_index=13,
    x_name="Number of cells per cell type",
    y_name="Score",
    y_limit=(0, 1),
    line_width=0.4,
    anchor=f"sciv_en",
    close=True,
    output=os.path.join(plot_path, "trs_sciv_cell_count_en.pdf")
)
sciv.ul.fig, sciv.ul.ax = plt.subplots(figsize=(3.3, 1.8))
sciv.pl.line_significance(
    df_en,
    x="count",
    y="value",
    hue="method",
    legend="Method",
    legend_list=self_en_legend_list,
    ci=95,
    start_color_index=13,
    x_name="Number of cells per cell type",
    y_name="Score",
    y_limit=(0, 1),
    marker_size=4,
    line_width=0.4,
    close=True,
    output=os.path.join(plot_path, "trs_sciv_cell_count_en_line.pdf")
)

sim_trait_info_list = []

for count in cell_counts:
    sim_trait_file = f"{base_path}/project_code/sciv_reproducibility/simulate/PBMC/journal/cell_type6_cell_count/data/traits{count}_0.5_50.xlsx"
    sim_trait_info = pd.read_excel(sim_trait_file)
    sim_trait_info["count"] = count
    sim_trait_info.index = (sim_trait_info["f_trait_abbr"] + ", " + sim_trait_info["f_author"]
                            + "_" + sim_trait_info["count"].astype(str))
    sim_trait_info_list.append(sim_trait_info)

sim_all_trait_info = pd.concat(sim_trait_info_list, axis=0)
sim_all_filter_data = sim_all_data[sim_all_trait_info.index].copy()

df = sciv.pp.adata_map_df(sim_all_filter_data)

df_trs = df[df["y_index"].isin(self_legend_list)]
df_trs["count"] = pd.Categorical(df_trs["count"], categories=cell_counts, ordered=True)
df_trs["method"] = pd.Categorical(df_trs["y_index"], categories=self_legend_list, ordered=True)
df_trs.sort_values(by=["count", "method"], inplace=True)

sciv.ul.fig, sciv.ul.ax = plt.subplots(figsize=(4.5, 1.8))
sciv.pl.bar_significance(
    df_trs,
    x="count",
    y="value",
    hue="method",
    legend="Method",
    legend_list=self_legend_list,
    ci=95,
    x_name="Number of cells per cell type",
    y_name="Score",
    y_limit=(0, 1),
    line_width=0.4,
    anchor="sciv",
    close=True,
    output=os.path.join(plot_path, "trs_sciv_cell_count_filter.pdf")
)
sciv.ul.fig, sciv.ul.ax = plt.subplots(figsize=(4.5, 1.8))
sciv.pl.line_significance(
    df_trs,
    x="count",
    y="value",
    hue="method",
    legend="Method",
    legend_list=self_legend_list,
    ci=95,
    x_name="Number of cells per cell type",
    y_name="Score",
    y_limit=(0, 1),
    marker_size=4,
    line_width=0.4,
    close=True,
    output=os.path.join(plot_path, "trs_sciv_cell_count_filter_line.pdf")
)

df_en = df[df["y_index"].isin(self_en_legend_list)]
df_en["count"] = pd.Categorical(df_en["count"], categories=cell_counts, ordered=True)
df_en["method"] = pd.Categorical(df_en["y_index"], categories=self_en_legend_list, ordered=True)
df_en.sort_values(by=["count", "method"], inplace=True)

sciv.ul.fig, sciv.ul.ax = plt.subplots(figsize=(3, 1.8))
sciv.pl.bar_significance(
    df_en,
    x="count",
    y="value",
    hue="method",
    legend="Method",
    legend_list=self_en_legend_list,
    ci=95,
    start_color_index=13,
    x_name="Number of cells per cell type",
    y_name="Score",
    y_limit=(0, 1),
    line_width=0.4,
    anchor=f"sciv_en",
    close=True,
    output=os.path.join(plot_path, "trs_sciv_cell_count_en_filter.pdf")
)
sciv.ul.fig, sciv.ul.ax = plt.subplots(figsize=(3.3, 1.8))
sciv.pl.line_significance(
    df_en,
    x="count",
    y="value",
    hue="method",
    legend="Method",
    legend_list=self_en_legend_list,
    ci=95,
    start_color_index=13,
    x_name="Number of cells per cell type",
    y_name="Score",
    y_limit=(0, 1),
    marker_size=4,
    line_width=0.4,
    close=True,
    output=os.path.join(plot_path, "trs_sciv_cell_count_en_filter_line.pdf")
)
