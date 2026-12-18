import os.path

import numpy as np
import pandas as pd

import sciv
from sciv.util import file_method


file = file_method("compare")

method_name: str = "sciv"

base_path: str = "/public/home/lcq/yuzhengmin/data/keti"
# base_path: str = "/work/home/ac1dyrvmyl/keti"
# base_path: str = "/mnt/h/keti"
# base_path: str = "H:/keti"

sciv_path: str = f"{base_path}/topic/result/GSE139369_ELM_sim_6"
plot_path: str = f"{base_path}/topic/plot/GSE139369_ELM_sim_6"
compare_path: str = f"{base_path}/topic/comparison_result/sc_variant/scATAC"

# read trait information
trait_path: str = f"{base_path}/project_code/sciv_reproducibility/simulate/PBMC/journal/cell_type6/data"
trait_info = pd.read_excel(os.path.join(trait_path, "traits.xlsx"), sheet_name="Loop4")
trait_info.index = trait_info["f_trait_abbr"].astype(str) + ", " + trait_info["f_author"].astype(str)

# ['CD4', 'CD8', 'Ery', 'Mono', 'B', 'NK']
trait_cluster_map: dict = dict(zip(trait_info.index, [t.split(",") if len(t.split(",")) > 1 else t for t in trait_info["f_cell_type_map"]]))

trait_list: list = list(trait_info["f_trait_code"])
trait_id_list: list = list(trait_info.index)
noise_rates = np.array(range(0, 10)) / 10


indicator_list: list[str] = ["F1", "auPRC", "auROC", "MCC"]


noise="0"
score = sciv.fl.read_h5ad(f"{sciv_path}/noise_{noise}/data/trs_method_score.h5ad")

score_group = sciv.fl.read_h5ad(f"{sciv_path}/noise_{noise}/data/trs_method_score_group.h5ad")

file_path: str = f"{base_path}/project_code/sciv_reproducibility"

trait_info = pd.read_excel(f"{file_path}/simulate/PBMC/journal/cell_type6/data/traits_0.5_50.xlsx")

adata=score_group[score_group.obs["labels"].isin(trait_info["f_trait_code"])]

print(adata.var)

"""
>>> adata.var
                        sub_label       label
group_column_index
sciv                         sciv        sciv
sciv_ncw                 sciv_ncw        sciv
sciv_nsw                 sciv_nsw        sciv
sciv_ncsw               sciv_ncsw        sciv
sciv_m_knn             sciv_m_knn        sciv
Benchmark               Benchmark   Benchmark
sciv_en                   sciv_en        sciv
sciv_en_ncw           sciv_en_ncw        sciv
sciv_en_nsw           sciv_en_nsw        sciv
sciv_en_ncsw         sciv_en_ncsw        sciv
sciv_en_m_knn       sciv_en_m_knn        sciv
g-chromVAR             g-chromVAR  g-chromVAR
SCAVENGE                 SCAVENGE    SCAVENGE
SCAVENGE_en           SCAVENGE_en    SCAVENGE
"""

print(adata.X.mean(axis=0))

"""
>>> adata.X.mean(axis=0)
[[0.88523869 0.79062195 0.82586077 0.76913181 0.86296717 0.25088313
  0.75692985 0.66988594 0.62374294 0.49679823 0.7348339  0.37320668
  0.64665476 0.54930058]]
>>>
>>> 0.88523869 - 0.64665476
0.23858393
>>>
"""
