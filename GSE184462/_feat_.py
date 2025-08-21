# -*- coding: UTF-8 -*-

import os
import random

import sciv

# base path
base_path: str = "/public/home/ac1dyrvmyl/keti"

# path
scatac_path: str = f"{base_path}/scATAC"
topic_path: str = f"{base_path}/topic"
save_path = f"{topic_path}/result/GSE184462/data"

trs_all = sciv.fl.read_h5ad(os.path.join(save_path, "trs.h5ad"))

plot_path: str = os.path.join(topic_path, "plot", "GSE184462")
os.makedirs(plot_path, exist_ok=True)


def generate_hex_colors(num_colors):
    colors = []
    while len(colors) < num_colors:
        color = "#{:02X}{:02X}{:02X}".format(random.randint(0, 255), random.randint(0, 255), random.randint(0, 255))
        colors.append(color)
    return colors


# Generate 108 unique hex colors
hex_colors = generate_hex_colors(108)

level_list: list = ["", "", ""]

sciv.pl.scatter_atac(
    trs_all,
    clusters="cell type",
    columns=("TSNE1", "TSNE2"),
    type_colors=hex_colors,
    output=os.path.join(plot_path, "GSE184462_sc_atac_cell_type_tsne.png")
)

sciv.pl.scatter_atac(
    trs_all,
    clusters="tissue_type",
    columns=("TSNE1", "TSNE2"),
    type_colors=generate_hex_colors(70),
    output=os.path.join(plot_path, "GSE184462_sc_atac_tissue_type_tsne.png")
)

sciv.pl.scatter_atac(trs_all, clusters="sample", output=os.path.join(plot_path, "GSE184462_sc_atac_sample.png"))

sciv.pl.scatter_atac(
    trs_all,
    clusters="tissue_type",
    columns=("latent_umap1", "latent_umap2"),
    type_colors=generate_hex_colors(70),
    output=os.path.join(plot_path, "GSE184462_sc_atac_tissue_type_latent_umap.png")
)
