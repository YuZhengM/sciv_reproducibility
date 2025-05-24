# -*- coding: UTF-8 -*-

import sciv

if __name__ == '__main__':

    # save path
    save_path = "/path/result/data"

    # read variants information
    variants, trait_info = sciv.fl.read_variants(base_path="/path/variants")

    # scATAC
    sc_atac = sciv.fl.read_h5ad(file="/path/scATAC/sc_atac.h5ad")

    # run
    trs = sciv.ml.core(
        adata=sc_atac,
        variants=variants,
        trait_info=trait_info
    )

    print(trs)
