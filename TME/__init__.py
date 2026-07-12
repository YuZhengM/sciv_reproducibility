# -*- coding: UTF-8 -*-

import os

import sciv

if __name__ == '__main__':

    # base path
    # noinspection DuplicatedCode
    # base_path: str = "/public/home/lcq/rgzn/yuzhengmin/keti"
    # base_path: str = "/public/home/ac1dyrvmyl/keti"
    base_path: str = "/work/home/ac1dyrvmyl/keti"

    # path
    scatac_path: str = f"{base_path}/scATAC"
    topic_path: str = f"{base_path}/topic"

    # path
    save_path = f"{topic_path}/result/GSE129785_TME/data"

    # read variant information
    variant_base_path: str = f"{topic_path}/comparison_result/sc_variant/variant/GSE129785_TME/hg19"
    variant_column_map: dict = {0: "chr", 1: "position", 3: "rsId", 4: "pp"}
    variants, trait_info = sciv.fl.read_variants(variant_base_path, column_map=variant_column_map)

    # scATAC-seq data
    sc_atac_file = f"{scatac_path}/GSE129785/data/GSE129785_TME/GSE129785_TME_sc_atac_snapATAC2.h5ad"
    sc_atac = sciv.fl.read_h5ad(file=sc_atac_file)

    # run
    trs = sciv.ml.trs(
        adata=sc_atac,
        variants=variants,
        trait_info=trait_info,
        model_dir=os.path.join(save_path, "poisson_vi"),
        save_path=save_path,
        is_simple=True,
        is_file_exist_loading=True
    )

    print(trs)

    trait_code = "CAUSALdb_CCSRBCC_PE00176_12236"

    # trs = sciv.fl.read_h5ad(f"{save_path}/trs.h5ad")
    # variant_column_map: dict = {0: "chr", 1: "position", 3: "rsId", 4: "pp"}
    # variants, _ = sciv.fl.read_variants(
    #     files=[f"{topic_path}/comparison_result/sc_variant/variant/GSE129785_TME/hg19/{trait_code}.bed"],
    #     column_map=variant_column_map
    # )
    sc_atac = sciv.fl.read_h5ad(f"{save_path}/sc_atac.h5ad")
    da_peaks = sciv.fl.read_h5ad(f"{save_path}/da_peaks.h5ad")
    cc_data = sciv.fl.read_h5ad(f"{save_path}/cc_data.h5ad")

    vrs = sciv.ml.vrs(
        adata=trs,
        sc_atac=sc_atac,
        da_peaks=da_peaks,
        cc_data=cc_data,
        knock_variant=variants[trait_code],
        trait=trait_code
    )

    sciv.fl.save_h5ad(vrs, f"{save_path}/vrs_{trait_code}.h5ad")
    # vrs = sciv.fl.read_h5ad(f"{save_path}/vrs_{trait_code}.h5ad")

    sciv.pp.get_difference_genes(vrs, "cell_type")
