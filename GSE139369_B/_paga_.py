# -*- coding: UTF-8 -*-

import sciv

adata = sciv.fl.read_h5ad("/public/home/lcq/rgzn/yuzhengmin/keti/topic/result/GSE139369_B/data/sc_atac.h5ad")

annotation_file: str = "/public/home/lcq/rgzn/yuzhengmin/keti/scATAC/GSE139369/data/GSE139369_B/annotation.txt"
adata.obs = sciv.fl.barcodes_add_anno(annotation_file, adata.obs, "cell_type")

sciv.pp.paga_trajectory(
    adata,
    latent="latent",
    groups="cell_type",
    root_cluster="HSC"
)

plot_path: str = "/public/home/lcq/rgzn/yuzhengmin/keti/topic/plot/GSE139369_B/"

sciv.pl.scatter_base(
    df=adata.obs,
    x="UMAP1",
    y="UMAP2",
    height=1.5,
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
