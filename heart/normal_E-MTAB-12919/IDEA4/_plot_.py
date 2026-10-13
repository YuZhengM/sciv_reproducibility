# -*- coding: UTF-8 -*-

import colorsys
import os.path

import numpy as np
import pandas as pd
from PyComplexHeatmap import HeatmapAnnotation, anno_simple, anno_label, ClusterMapPlotter
from anndata import AnnData
import sciv
from matplotlib import pyplot as plt
import matplotlib.colors as mcolors
from pandas import DataFrame

file = sciv.ul.file_method("CAD_E-MTAB-12919")

base_path: str = "/public/home/lcq/yuzhengmin/data/keti"
# base_path: str = "/mnt/h/keti"
# base_path: str = "L:/keti"
# base_path: str = "/work/home/ac1dyrvmyl/keti"

data_path: str = f"{base_path}/topic/result/E-MTAB-12919/data"
plot_output = f"{base_path}/topic/plot/E-MTAB-12919/feat_idea3"
file_path: str = f"{base_path}/project_code/sciv_reproducibility"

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

cell_type_sort = [
    "Ventricular Cardiomyocyte",
    "Atrial Cardiomyocyte",
    "Endothelial cell",
    "Mural cell",
    "Lymphatic Endothelial cell",
    "Fibroblast",
    "Adipocyte",
    "Mesothelial cell",
    "Neural cell",
    "Myeloid",
    "Lymphoid",
    "Mast cell"
]

trs_filter = sciv.fl.read_h5ad(os.path.join(data_path, "trs_use_result.h5ad"))
trs_filter.layers["trs"] = trs_filter.X

cell_anno = trs_filter.obs.copy()
cell_anno["cell_type"] = pd.Categorical(cell_anno["cell_type"], categories=cell_type_sort, ordered=True)
cell_anno["cell_state"] = cell_anno["cell_state"].astype(str)
cell_anno.sort_values(['cell_type', 'cell_state'], inplace=True)
cell_anno["cell_type__cell_state"] = cell_anno["cell_type"].astype(str) + "__" + cell_anno["cell_state"].astype(str)

trait = "CAUSALdb_TMCS_PE00710_9916"






