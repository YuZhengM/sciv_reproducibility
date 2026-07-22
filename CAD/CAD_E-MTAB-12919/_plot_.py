
import os.path

import numpy as np
import pandas as pd
from anndata import AnnData
import sciv
from matplotlib import pyplot as plt

file = sciv.ul.file_method("PBMC")


# noinspection DuplicatedCode
def add_trs_anno(adata: AnnData) -> AnnData:
    adata = adata[:, trait_info["f_trait_code"]]
    adata.obs = adata.obs[need_columns]
    adata.obs['color'] = adata.obs[clusters].map(cell_type_color_map)
    adata.var.rename_axis("index", inplace=True)
    adata.var = pd.merge(adata.var, trait_info, left_on="id", right_on="f_trait_code", how="inner")
    adata.var["id"] = adata.var["f_trait_abbr"].astype(str) + ", " + adata.var["f_author"].astype(str)
    adata.var.index = adata.var["id"]
    return adata


# base_path: str = "/public/home/lcq/rgzn/yuzhengmin/keti"
base_path: str = "/mnt/h/keti"
# base_path: str = "L:/keti"
# base_path: str = "/work/home/ac1dyrvmyl/keti"

file_path: str = f"{base_path}/project_code/sciv_reproducibility"
# trait_anno_file: str = f"{file_path}/PBMC/journal/data/traits_0.7_50_False.xlsx"
# trait_info = pd.read_excel(trait_anno_file)
trait_anno_file: str = f"{file_path}/PBMC/journal/data/traits.xlsx"
trait_info = pd.read_excel(trait_anno_file, sheet_name="Loop5")
trait_info.index = trait_info["f_trait_abbr"].astype(str) + ", " + trait_info["f_author"].astype(str)

clusters = "cell_type"
columns = ("UMAP1", "UMAP2")

cell_type_color_map = {
    'Ventricular Cardiomyocyte': '#bf6161',
    'Atrial Cardiomyocyte': '#bf61b8',
    'Fibroblast': '#6e61bf',
    'Adipocyte': '#61afbf',
    'Myeloid': '#61bf77',
    'Endothelial cell': '#a1bf61',
    'Neural cell': '#bf8761',
    'Lymphatic Endothelial cell': '#bfb161',
    'Mural cell': '#9961bf',
    'Lymphoid': '#6185bf',
    'Mast cell': '#bf89a9',
    'Mesothelial cell': '#89bfa5',
}

data_path: str = f"{base_path}/topic/result/GSE139369/data"
plot_output = f"{base_path}/topic/plot/GSE139369/feat"

trs = sciv.fl.read_h5ad(os.path.join(data_path, "trs.h5ad"))
need_columns = ['barcodes', 'cell_type', 'clusters', 'UMAP1', 'UMAP2', 'latent_umap1', 'latent_umap2', 'latent_tsne1', 'latent_tsne2']
trs = add_trs_anno(trs)
trs.layers["trs"] = trs.X
sciv.ml.association_score(trs, layer="trs_source", axis=0)
