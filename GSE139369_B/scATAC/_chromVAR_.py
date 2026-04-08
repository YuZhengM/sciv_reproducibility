# -*- coding: UTF-8 -*-

import os

import pandas as pd
import sciv
from anndata import AnnData

if __name__ == '__main__':

    file = sciv.ul.file_method("GSE139369_B_chromVAR")

    label: str = "GSE139369_B"
    base_path: str = "/public/home/lcq/rgzn/yuzhengmin/keti/scATAC/GSE139369"

    sc_atac = sciv.fl.read_h5ad(os.path.join(base_path, "data", label, f"{label}_sc_atac_snapATAC2.h5ad"))

    # row, TF
    row_data = pd.read_table(os.path.join(base_path, f"{label}_chromVAR_activities_row.txt"))
    row_data.index = row_data["motif"].astype(str)

    # column, cell
    col_data = pd.read_table(os.path.join(base_path, f"{label}_chromVAR_activities_col.txt"))
    col_data.index = col_data["barcodes"].astype(str)

    # data, TF activity score
    data_df = pd.read_table(os.path.join(base_path, f"{label}_chromVAR_activities_data.txt"), index_col=0)
    data_deviations_df = pd.read_table(os.path.join(base_path, f"{label}_chromVAR_activities_deviations_data.txt"), index_col=0)

    data = data_df.values.astype(float)
    data_deviations = data_deviations_df.values.astype(float)

    # format anndata file
    adata = AnnData(data, obs=row_data, var=col_data).T
    adata.layers["deviations"] = data_deviations.T

    adata = adata[sc_atac.obs_names, :]

    sciv.fl.save_h5ad(adata, os.path.join(base_path, "data", label, f"{label}_chromVAR_tf_activity.h5ad"))
