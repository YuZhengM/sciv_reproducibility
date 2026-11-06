# -*- coding: UTF-8 -*-

import os

import sciv
from matplotlib import pyplot as plt


if __name__ == '__main__':
    print("run...")

    file = sciv.ul.file_method("TCGA")

    # base_path: str = "/public/home/lcq/yuzhengmin/data/keti"
    # base_path: str = "/mnt/h/keti"
    base_path: str = "H:/keti"
    # base_path: str = "/work/home/ac1dyrvmyl/keti"

    plot_output = f"{base_path}/topic/plot/TCGA/feat/trait"

    _output_ = os.path.join(plot_output, "variant")
    file.makedirs(_output_)

    sotalol_variant_info = sciv.tl.list_trait_info_data("trait_id_12461", "hg38", "finemap")
    variant_labels = sotalol_variant_info[sotalol_variant_info["pp"] >= 0.5]["rsId"].tolist()
    sciv.ul.fig, sciv.ul.ax = plt.subplots(figsize=(6, 2))
    ax = sciv.pl.manhattan(
        df=sotalol_variant_info,
        y="pp",
        groupby="chr",
        label="rsId",
        labels=variant_labels,
        size=6,
        y_limit=(0, 1.02),
        close=False
    )
    ax.set_xticklabels(ax.get_xticklabels(), rotation=65)
    sciv.ul.plot_end(title="Sotalol", x_name="Chromosome", y_name="PP", output=f"{_output_}/manhattan_sotalol.pdf")
