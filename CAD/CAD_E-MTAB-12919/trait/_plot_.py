# -*- coding: UTF-8 -*-

import math
import os

import numpy as np
import pandas as pd
import sciv
from matplotlib import pyplot as plt
import matplotlib.colors as mcolors
from pandas import DataFrame


def plot_bar(trait_gene_set: DataFrame, trait_name: str, _output_: str):
    trait_gene_set = trait_gene_set.sort_values(by="-log(P-value)", ascending=False).head(20)
    trait_gene_set = trait_gene_set.iloc[::-1]

    odds_ratio = trait_gene_set["oddsRatio"]

    if gene_set == "KEGG_2016":
        trait_gene_set["term"] = trait_gene_set["term"].str.split(" Homo sapiens", expand=True)[0]
    elif gene_set.startswith("GO_"):
        trait_gene_set["term"] = trait_gene_set["term"].str.split(" \(GO:", expand=True)[0]

    sciv.ul.fig, sciv.ul.ax = plt.subplots(figsize=(2, 3))
    ax = sciv.pl.bar(
        ax_x=trait_gene_set["term"],
        ax_y=trait_gene_set["-log(P-value)"],
        direction="horizontal",
        close=False
    )

    norm = mcolors.Normalize(vmin=odds_ratio.min(), vmax=odds_ratio.max())
    cmap = plt.cm.coolwarm
    colors = cmap(norm(odds_ratio.values))

    for bar, color in zip(ax.patches, colors):
        bar.set_color(color)
        bar.set_edgecolor('black')
        bar.set_linewidth(0.5)

    vmin = odds_ratio.min()
    vmax = odds_ratio.max()
    vmid = (vmin + vmax) / 2

    sm = plt.cm.ScalarMappable(cmap=cmap, norm=norm)
    sm.set_array([])
    cbar = plt.colorbar(sm, ax=ax, shrink=0.5, pad=0.1, ticks=[vmin, vmid, vmax])
    cbar.ax.set_yticklabels([f'{vmin:.2f}', f'{vmid:.2f}', f'{vmax:.2f}'])
    cbar.set_label('Odds ratio', rotation=270, labelpad=15)

    sciv.ul.plot_end(
        title=gene_set,
        x_name="-Log(P value)",
        y_name="Term",
        output=os.path.join(_output_, f"{trait_name}_{gene_set}.pdf")
    )


def plot_network(gene_variant_map: DataFrame, variant_info: DataFrame, magma_result: DataFrame, output: str):
    gene_variant_map = gene_variant_map[gene_variant_map["gene"].isin(magma_result["gene"])]

    gene_variant_map = gene_variant_map.merge(variant_info, on="rsId", how="left")
    gene_variant_map.sort_values(by="pp", ascending=True, inplace=True)

    gene_variant_pairs = list(zip(gene_variant_map['gene'], gene_variant_map['rsId']))

    # 节点
    gene_nodes = gene_variant_map["gene"].unique().tolist()
    variant_nodes = gene_variant_map["rsId"].unique().tolist()

    have_magma_result = magma_result[magma_result["gene"].isin(gene_nodes)]
    have_variant_info = variant_info[variant_info["rsId"].isin(variant_nodes)]

    variant_scores = dict(zip(have_variant_info['rsId'], have_variant_info['pp']))
    gene_scores = dict(zip(have_magma_result['gene'], have_magma_result['-log10(p_value)']))

    variant_node_sizes = dict(zip(have_variant_info['rsId'], 25 * np.log(have_variant_info['pp'] * 1E3)))
    gene_node_sizes = dict(zip(have_magma_result['gene'], 25 * have_magma_result['-log10(p_value)']))

    label_nodes = have_variant_info[have_variant_info["pp"] >= 0.5]["rsId"].tolist()
    label_nodes.extend(gene_nodes)

    sciv.pl.network_two_types(
        data_pairs=gene_variant_pairs,
        type1_scores=gene_scores,
        type2_scores=variant_scores,
        type1_node_size=gene_node_sizes,
        type2_node_size=variant_node_sizes,
        label_nodes=label_nodes,
        layout_type="square_type1",
        type1_bar_label='-log10(P value)',
        type2_bar_label='pp',
        type1_cmap_str="Blues",
        type2_cmap_str="Reds",
        width=math.sqrt(len(gene_nodes)) * 1.5 + 3,
        height=math.sqrt(len(gene_nodes)) * 1.5,
        output=output
    )



if __name__ == '__main__':
    print("run...")

    file = sciv.ul.file_method("CAD_E-MTAB-12919")

    # base_path: str = "/public/home/lcq/rgzn/yuzhengmin/keti"
    # base_path: str = "/mnt/h/keti"
    base_path: str = "H:/keti"
    # base_path: str = "/work/home/ac1dyrvmyl/keti"

    # trait-gene
    request_ramipril_magma_data = sciv.tl.request_get_data("detail/magma_gene/trait_id_12398/hg38?id=87771629023")
    ramipril_magma_info = pd.DataFrame(request_ramipril_magma_data)
    print(ramipril_magma_info["gene"].values.tolist())
    request_hf_hcm_magma_data = sciv.tl.request_get_data("detail/magma_gene/trait_id_15088/hg38?id=87771629023")
    hf_hcm_magma_info = pd.DataFrame(request_hf_hcm_magma_data)
    print(hf_hcm_magma_info["gene"].values.tolist())

    plot_output = f"{base_path}/topic/plot/E-MTAB-12919/feat/trait"
    gene_sets = ['GO_Biological_Process_2023', 'GO_Cellular_Component_2023', 'GO_Molecular_Function_2023', 'GWAS_Catalog_2023', 'KEGG_2016']

    _output_ = os.path.join(plot_output, "gene_enrichment")
    file.makedirs(_output_)

    for gene_set in gene_sets:
        ramipril_info: DataFrame = sciv.tl.list_trait_gene_enrichment_data(
            "trait_id_12398", gene_set, 1e-2, "hg38"
        )

        if ramipril_info.empty:
            continue

        ramipril_info["-log(P-value)"] = -np.log(ramipril_info["pvalue"].astype(np.float32))
        plot_bar(ramipril_info, "ramipril", _output_)

    for gene_set in gene_sets:
        hf_hcm_info: DataFrame = sciv.tl.list_trait_gene_enrichment_data(
            "trait_id_15088", gene_set, 1e-2, "hg38"
        )

        if hf_hcm_info.empty:
            continue

        hf_hcm_info["-log(P-value)"] = -np.log(hf_hcm_info["pvalue"].astype(np.float32))
        plot_bar(hf_hcm_info, "hf_hcm", _output_)

    _output_ = os.path.join(plot_output, "variant")
    file.makedirs(_output_)

    ramipril_variant_info = sciv.tl.list_trait_info_data("trait_id_12398", "hg38", "finemap")
    variant_labels = ramipril_variant_info[ramipril_variant_info["pp"] >= 0.5]["rsId"].tolist()
    sciv.ul.fig, sciv.ul.ax = plt.subplots(figsize=(6, 2))
    ax = sciv.pl.manhattan(
        df=ramipril_variant_info,
        y="pp",
        groupby="chr",
        label="rsId",
        labels=variant_labels,
        size=6,
        y_limit=(0, 1.02),
        close=False
    )
    ax.set_xticklabels(ax.get_xticklabels(), rotation=65)
    sciv.ul.plot_end(title="Ramipril", x_name="Chromosome", y_name="PP", output=f"{_output_}/manhattan_ramipril.pdf")

    hf_hcm_variant_info = sciv.tl.list_trait_info_data("trait_id_15088", "hg38", "finemap")
    variant_labels = hf_hcm_variant_info[hf_hcm_variant_info["pp"] >= 0.5]["rsId"].tolist()
    sciv.ul.fig, sciv.ul.ax = plt.subplots(figsize=(6, 2))
    ax = sciv.pl.manhattan(
        df=hf_hcm_variant_info,
        y="pp",
        groupby="chr",
        label="rsId",
        labels=variant_labels,
        y_round=5,
        size=6,
        y_limit=(0, 1.02),
        close=False
    )
    ax.set_xticklabels(ax.get_xticklabels(), rotation=65)
    sciv.ul.plot_end(title="HF & HCM", x_name="Chromosome", y_name="PP", output=f"{_output_}/manhattan_hf_hcm.pdf")

    _output_ = os.path.join(plot_output, "network")
    file.makedirs(_output_)
    ramipril_magma_info["-log10(p_value)"] = -np.log10(ramipril_magma_info["pvalue"].astype(float).values)
    ramipril_gene_variant_map_data = sciv.tl.list_magma_variant_info_data_by_trait_id("trait_id_12398", "hg38")
    plot_network(
        gene_variant_map=ramipril_gene_variant_map_data,
        variant_info=ramipril_variant_info,
        magma_result=ramipril_magma_info,
        output=f"{_output_}/ramipril_gene_variant_network.pdf"
    )

    hf_hcm_magma_info["-log10(p_value)"] = -np.log10(hf_hcm_magma_info["pvalue"].astype(float).values)
    hf_hcm_gene_variant_map_data = sciv.tl.list_magma_variant_info_data_by_trait_id("trait_id_15088", "hg38")
    plot_network(
        gene_variant_map=hf_hcm_gene_variant_map_data,
        variant_info=hf_hcm_variant_info,
        magma_result=hf_hcm_magma_info,
        output=f"{_output_}/hf_hcm_gene_variant_network.pdf"
    )
