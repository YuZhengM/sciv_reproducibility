# -*- coding: UTF-8 -*-

import anndata as ad
import pandas as pd

if __name__ == '__main__':

    adata = ad.read_h5ad(r"O:\graduation\result\GSE139369_ELM_sim_graduation\data\trs_method_score.h5ad")

    traits_info = pd.read_excel(r"E:\software\JetBrains\JetBrains\PyCharm\PyCharmwp\sciv_reproducibility\simulate\PBMC\graduation\data\traits_0.5_100.xlsx")
    traits_info.index = traits_info["f_trait_abbr"] + ", " + traits_info["f_author"]

    adata = adata[traits_info.index, adata.var["sub_label"].isin(["sciv", "g-chromVAR", "SCAVENGE", "benchmark", "sciv_en", "SCAVENGE_en"])]

    method_scores = adata.X.mean(axis=0)
    method_indicator = adata.var.index

    for name, score in zip(method_scores, method_indicator):
        print(name, score)
