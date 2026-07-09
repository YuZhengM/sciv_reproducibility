# -*- coding: UTF-8 -*-

import os.path

from matplotlib import pyplot as plt
from anndata import AnnData
import sciv

file = sciv.ul.file_method("33184180")

base_path: str = "/work/home/ac1dyrvmyl/keti"

data_path: str = f"{base_path}/topic/result/33184180/data"
plot_output = f"{base_path}/topic/plot/33184180/feat"

sc_atac = sciv.fl.read_h5ad(os.path.join(data_path, "sc_atac.h5ad"))
sc_atac_umap = sciv.tl.umap(sc_atac.obsm['latent'], n_components=3)
sc_atac.obs['umap3d_1'] = sc_atac_umap[:, 0]
sc_atac.obs['umap3d_2'] = sc_atac_umap[:, 1]
sc_atac.obs['umap3d_3'] = sc_atac_umap[:, 2]
sciv.fl.save_h5ad(sc_atac, f"{data_path}/sc_atac_with_cell_type_3d.h5ad")

trs = sciv.fl.read_h5ad(os.path.join(data_path, "trs.h5ad"))

trs_finish = AnnData(trs.X, obs=trs.obs, var=trs.var)
trs_finish.obs['umap3d_1'] = sc_atac_umap[:, 0]
trs_finish.obs['umap3d_2'] = sc_atac_umap[:, 1]
trs_finish.obs['umap3d_3'] = sc_atac_umap[:, 2]
sciv.fl.save_h5ad(trs_finish, f"{data_path}/trs_with_cell_type_3d.h5ad")

tissue_type_trs = sciv.pp.adata_group(trs_finish, "tissue")
sciv.fl.save_h5ad(tissue_type_trs, f"{data_path}/tissue_type_trs_finish.h5ad")

trs_finish.obs["tissue_cell_type"] = trs_finish.obs["tissue"].astype(str) + "__" + trs_finish.obs["cell_type"].astype(str)
cell_type_trs = sciv.pp.adata_group(trs_finish, "tissue_cell_type")
sciv.fl.save_h5ad(cell_type_trs, f"{data_path}/cell_type_trs_finish.h5ad")

# trs_finish = sciv.fl.read_h5ad(f"{data_path}/trs_with_cell_type_3d.h5ad")
# tissue_type_trs = sciv.fl.read_h5ad(f"{data_path}/tissue_type_trs_finish.h5ad")
# cell_type_trs = sciv.fl.read_h5ad(f"{data_path}/cell_type_trs_finish.h5ad")

_output_: str = f"{plot_output}/cluster"
file.makedirs(_output_)

cell_anno = trs_finish.obs.copy()

sciv.pl.scatter_3d(
    cell_anno,
    "umap3d_1",
    "umap3d_2",
    "umap3d_3",
    "cell_type",
    "UMAP1",
    "UMAP2",
    "UMAP3",
    "scATAC-seq cell type 3D",
    size=0.001,
    output=f"{_output_}/sc_atac_cell_type_umap.png"
)

sciv.pl.scatter_3d(
    cell_anno,
    "umap3d_1",
    "umap3d_2",
    "umap3d_3",
    "cancer_type",
    "UMAP1",
    "UMAP2",
    "UMAP3",
    "scATAC-seq cancer type 3D",
    size=0.001,
    output=f"{_output_}/sc_atac_cancer_type_umap.png"
)

sciv.ul.fig, sciv.ul.ax = plt.subplots(figsize=(2, 2))
fig, _ = sciv.pl.scatter(
    trs.obs,
    x="latent_umap1",
    y="latent_umap2",
    hue="cell_type",
    is_text=True,
    size=0.5,
    text_fontsize=3,
    text_lw=0.3,
    close=False
)
plt.legend(title='cell type', fontsize=4, title_fontsize=5, bbox_to_anchor=(1.05, 1), loc='upper left')
sciv.ul.plot_end(fig, x_name="UMAP1", y_name="UMAP2", output=f"{_output_}/atac_umap_text_cell_type.pdf")

sciv.ul.fig, sciv.ul.ax = plt.subplots(figsize=(2, 2))
fig, _ = sciv.pl.scatter(
    trs.obs,
    x="latent_umap1",
    y="latent_umap2",
    hue="cancer_type",
    is_text=True,
    size=0.5,
    text_fontsize=3,
    text_lw=0.3,
    close=False
)
plt.legend(title='cell type', fontsize=4, title_fontsize=5, bbox_to_anchor=(1.05, 1), loc='upper left')
sciv.ul.plot_end(fig, x_name="UMAP1", y_name="UMAP2", output=f"{_output_}/atac_umap_text_cancer_type.pdf")
