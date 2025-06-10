# -*- coding: UTF-8 -*-

import math

import numpy as np
import pandas as pd
import sciv
from yzm_file import StaticMethod

file = StaticMethod("GSE174367_alzheimer")

plot_output = "L:/keti/topic/plot/GSE174367_alzheimer/variant"
file.makedirs(plot_output)
group_count = 100

trait_info = pd.read_excel(r"E:\software\JetBrains\JetBrains\PyCharm\PyCharmwp\sciv_reproducibility\alzheimer_GSE174367\data\traits.xlsx", sheet_name="Loop3")
trait_info = trait_info[[str(trait_abbr).startswith("AD") for trait_abbr in trait_info["f_trait_abbr"]]]

all_trait_info = pd.read_table(r"E:\software\JetBrains\JetBrains\PyCharm\PyCharmwp\sciv_reproducibility\variant\result\trait_info.txt")
trait_info = trait_info.merge(all_trait_info[["f_trait_code"]], how="left", on="f_trait_code")

trait_info = trait_info[trait_info["f_hg38_count"] > 50]

genes_list = ["MS4A6A", "SLC24A4", "CEACAM1", "MS4A4A", "APOE", "ARID3A", "BCAM"]

# trait_id_277, CAUSALdb_ADLOMCE_F900095_12971
# _trait_id_ = "trait_id_277"
# _trait_code_ = "CAUSALdb_ADLOMCE_F900095_12971"
# manhattan-label: pp 0.5
# network-label: pp 0.1


for _trait_id_, _trait_code_ in zip(trait_info["f_trait_id"], trait_info["f_trait_code"]):

    variant_info = pd.read_table(rf"M:\keti\variant\finish\hg38\{_trait_code_}.bed", header=None)
    variant_info.columns = ["chr", "bp", "bp_", "rsId", "pp", "trait", "index"]

    # List of specific mutations to label
    variant_labels = variant_info[variant_info["pp"] >= 0.5]["rsId"].tolist()

    sciv.pl.manhattan_causal_variant(
        df=variant_info,
        y="pp",
        chr_name="chr",
        label="rsId",
        labels=variant_labels,
        width=6,
        y_limit=(0, 1.02),
        output=f"{plot_output}/manhattan_{_trait_code_}.pdf"
    )

    _id_ = int(_trait_id_.split("_")[-1]) % group_count

    magma_result = pd.read_table(rf"M:\keti\database\sc_variant\table\magma\hg38\t_magma_{_id_}.txt", header=None)
    magma_result.columns = ["trait_id", "gene_id", "gene_name", "chr", "start", "end", "n_snps", "z_value", "p_value"]
    # magma_result = magma_result[(magma_result["trait_id"] == _trait_id_) & (magma_result["gene_name"].isin(genes_list))]
    magma_result = magma_result[(magma_result["trait_id"] == _trait_id_)]
    magma_result["-log10(p_value)"] = -np.log10(magma_result["p_value"])

    gene_variant_map = pd.read_table(rf"M:\keti\database\sc_variant\table\magma\hg38_anno\t_magma_{_id_}.txt", header=None)
    gene_variant_map.columns = ["trait_id", "gene_id", "gene_name", "rsId"]
    # gene_variant_map = gene_variant_map[(gene_variant_map["trait_id"] == _trait_id_) & (gene_variant_map["gene_name"].isin(genes_list))]
    gene_variant_map = gene_variant_map[(gene_variant_map["trait_id"] == _trait_id_) & (gene_variant_map["gene_name"].isin(magma_result["gene_name"]))]

    gene_variant_map = gene_variant_map.merge(variant_info, on="rsId", how="left")
    gene_variant_map.sort_values(by="pp", ascending=True, inplace=True)

    gene_variant_pairs = list(zip(gene_variant_map['gene_name'], gene_variant_map['rsId']))

    # 节点
    gene_nodes = gene_variant_map["gene_name"].unique().tolist()
    variant_nodes = gene_variant_map["rsId"].unique().tolist()

    have_variant_info = variant_info[variant_info["rsId"].isin(variant_nodes)]

    variant_scores = dict(zip(have_variant_info['rsId'], have_variant_info['pp']))
    gene_scores = dict(zip(magma_result['gene_name'], magma_result['-log10(p_value)']))

    variant_node_sizes = dict(zip(have_variant_info['rsId'], 25 * np.log(have_variant_info['pp'] * 1E3)))
    gene_node_sizes = dict(zip(magma_result['gene_name'], 25 * magma_result['-log10(p_value)']))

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
        output=f"{plot_output}/magma_key_genes_{_trait_code_}.pdf"
    )
