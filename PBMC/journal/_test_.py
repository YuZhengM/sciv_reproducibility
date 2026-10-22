
import os.path

import numpy as np
import pandas as pd
from anndata import AnnData
import sciv
import scanpy as sc
from matplotlib import pyplot as plt

file = sciv.ul.file_method("PBMC")

base_path: str = "/public/home/lcq/yuzhengmin/data/keti"
# base_path: str = "/mnt/h/keti"
# base_path: str = "L:/keti"
# base_path: str = "/work/home/ac1dyrvmyl/keti"

data_path: str = f"{base_path}/topic/result/GSE139369/data"
plot_output = f"{base_path}/topic/plot/GSE139369/feat"

trs = sciv.fl.read_h5ad(os.path.join(data_path, "trs.h5ad"))
sc_atac = sciv.fl.read_h5ad(os.path.join(data_path, "sc_atac.h5ad"))

ari = sciv.tl.ari(sc_atac.obs["cell_type"], sc_atac.obs["clusters"])
ami = sciv.tl.ami(sc_atac.obs["cell_type"], sc_atac.obs["clusters"])

sc_atac_lsi = sciv.tl.lsi(sc_atac.X)
sc_atac.obsm["lsi"] = sc_atac_lsi
sc.pp.neighbors(sc_atac, use_rep="lsi")
sc.tl.leiden(sc_atac, key_added="clusters_lsi", resolution=0.5)
sc_atac.obs["clusters_lsi"] = sc_atac.obs["clusters_lsi"].astype(str)

ari_lsi = sciv.tl.ari(sc_atac.obs["cell_type"], sc_atac.obs["clusters_lsi"])
ami_lsi = sciv.tl.ami(sc_atac.obs["cell_type"], sc_atac.obs["clusters_lsi"])
