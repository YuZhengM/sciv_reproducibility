# -*- coding: UTF-8 -*-

import sciv

if __name__ == '__main__':

    # base path
    # base_path: str = "/public/home/lcq/yuzhengmin/data/keti"
    base_path: str = "/work/home/ac1dyrvmyl/keti"
    # base_path: str = "/public/home/ac1dyrvmyl/keti"

    # path
    label = "E-MTAB-12919"
    scatac_path: str = f"{base_path}/scATAC/{label}/data/{label}"

    # scATAC-seq data
    sc_atac = sciv.fl.read_sc_atac(resource=f"{scatac_path}/{label}_sc_atac.h5ad")

    sciv.fl.to_pseudo_fragments(sc_atac, f"{scatac_path}/{label}_fragments.tsv", is_sort=True)
    sciv.fl.to_meta(sc_atac, f"{scatac_path}/meta", field="integer")
