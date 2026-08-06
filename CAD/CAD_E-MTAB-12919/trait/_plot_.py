# -*- coding: UTF-8 -*-

import os

import numpy as np
import pandas as pd
import sciv
from matplotlib import pyplot as plt
import matplotlib.colors as mcolors
from pandas import DataFrame


def plot_bar(trait_info: DataFrame, trait_name: str, _output_: str):
    for gene_set in gene_sets:
        gene_set: str
        trait_gene_set = trait_info[trait_info["Gene_set"] == gene_set]
        trait_gene_set = trait_gene_set.sort_values(by="-log(P-value)", ascending=False).head(20)
        trait_gene_set = trait_gene_set.iloc[::-1]

        odds_ratio = trait_gene_set["Odds Ratio"]

        if gene_set == "KEGG_2016":
            trait_gene_set["Term"] = trait_gene_set["Term"].str.split(" Homo sapiens", expand=True)[0]
        elif gene_set.startswith("GO_"):
            trait_gene_set["Term"] = trait_gene_set["Term"].str.split(" \(GO:", expand=True)[0]

        sciv.ul.fig, sciv.ul.ax = plt.subplots(figsize=(2, 3))
        ax = sciv.pl.bar(
            ax_x=trait_gene_set["Term"],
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


if __name__ == '__main__':
    print("run...")

    file = sciv.ul.file_method("CAD_E-MTAB-12919")

    # base_path: str = "/public/home/lcq/rgzn/yuzhengmin/keti"
    # base_path: str = "/mnt/h/keti"
    base_path: str = "H:/keti"
    # base_path: str = "/work/home/ac1dyrvmyl/keti"

    plot_output = f"{base_path}/topic/plot/E-MTAB-12919/feat/trait"
    gene_sets = ['GO_Biological_Process_2023', 'GO_Cellular_Component_2023', 'GO_Molecular_Function_2023', 'GWAS_Catalog_2023', 'KEGG_2016']

    _output_ = os.path.join(plot_output, f"gene_enrichment")
    file.makedirs(_output_)

    # ramipril_info = pd.read_table("../data/CAUSALdb_TMCR_FG03491_1228_gene_enrichment_trait_data.txt")
    ramipril_info = pd.read_table(r"E:\software\JetBrains\JetBrains\PyCharm\PyCharmwp\sciv_reproducibility\CAD\CAD_E-MTAB-12919\data\CAUSALdb_TMCR_FG03491_1228_gene_enrichment_trait_data.txt")
    ramipril_info["-log(P-value)"] = -np.log(ramipril_info["P-value"])
    plot_bar(ramipril_info, "ramipril", _output_)

    # hf_hcm_info = pd.read_table("../data/FinnGen_I9_HEARTFAIL_AND_HYPERTCARDIOM_605_gene_enrichment_trait_data.txt")
    hf_hcm_info = pd.read_table(r"E:\software\JetBrains\JetBrains\PyCharm\PyCharmwp\sciv_reproducibility\CAD\CAD_E-MTAB-12919\data\FinnGen_I9_HEARTFAIL_AND_HYPERTCARDIOM_605_gene_enrichment_trait_data.txt")
    hf_hcm_info["-log(P-value)"] = -np.log(ramipril_info["P-value"])
    plot_bar(hf_hcm_info, "hf_hcm", _output_)
