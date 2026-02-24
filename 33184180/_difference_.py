# -*- coding: UTF-8 -*-

import os.path

import pandas as pd
from anndata import AnnData
from yzm_file import StaticMethod
import sciv

file = StaticMethod("33184180")


base_path: str = "/work/home/ac1dyrvmyl/keti/topic/result/33184180/data"
plot_output: str = "/work/home/ac1dyrvmyl/keti/topic/plot/33184180/feat"

trs_finish = sciv.fl.read_h5ad(f"{base_path}/trs_finish.h5ad")


trs_diff = sciv.pp.get_difference_genes(trs_finish, "cell_type")

































