# -*- coding: UTF-8 -*-

# 用 ArchR 轨迹分析，不用 PAGA

import sciv
from matplotlib import pyplot as plt

# base_path: str = "/public/home/lcq/yuzhengmin/data/keti"
base_path = "/mnt/h/keti"

adata = sciv.fl.read_h5ad(f"{base_path}/topic/result/GSE139369_B/data/sc_atac.h5ad")

sciv.pp.paga_trajectory(
    adata,
    latent="latent",
    groups="cell_type",
    root_cluster="HSC"
)

plot_path: str = f"{base_path}/topic/plot/GSE139369_B/feat/paga"
sciv.ul.file_method().makedirs(plot_path)

sciv.ul.fig, sciv.ul.ax = plt.subplots(figsize=(2, 1.5))
sciv.pl.scatter(
    df=adata.obs,
    x="UMAP1",
    y="UMAP2",
    hue="dpt_pseudotime",
    number=True,
    cmap='viridis',
    size=0.1,
    output=f"{plot_path}/paga_pseudotime.pdf",
)

import scanpy as sc

sc.settings.figdir = plot_path

sc.pl.draw_graph(adata, color=["cell_type", "dpt_pseudotime"], legend_loc="on data", save="_B.pdf")

sc.pl.paga(adata, threshold=0.03, save="_B.pdf")
