# -*- coding: UTF-8 -*-

import os

import sciv

if __name__ == '__main__':
    # base path
    base_path: str = "/work/home/ac1dyrvmyl/keti"

    # path
    scatac_path: str = f"{base_path}/scATAC"
    topic_path: str = f"{base_path}/topic"

    # path
    save_path = f"{topic_path}/result/33184180/data"
    cache_path = f"{topic_path}/result/33184180/cache_data"
    log_path = f"{topic_path}/result/33184180/log"

    # scATAC-seq data
    sc_atac_file = f"{scatac_path}/33184180/data/33184180/33184180_sc_atac_finish.h5ad"

    # set cache data path
    sciv.ul.project_cache_path = cache_path

    # set log information
    sciv.ul.is_form_log_file = True
    sciv.ul.log_file_path = log_path

    # fine-mapping result data
    variant_pkl_file = os.path.join(f"{base_path}/database/sc_variant/variant/fine_mapping_result_hg19.pkl")
    variants, trait_info = sciv.fl.read_pkl(variant_pkl_file)

    # scATAC
    sc_atac = sciv.fl.read_h5ad(file=sc_atac_file)

    # run
    trs = sciv.ml.core(
        adata=sc_atac,
        variants=variants,
        trait_info=trait_info,
        model_dir=os.path.join(save_path, "poisson_vi"),
        save_path=save_path,
        max_epochs=100,
        early_stopping=True,
        early_stopping_patience=2,
        is_simple=True,
        is_file_exist_loading=True,
        batch_size=1000
    )

    print(trs)

    tissue_type_trs = sciv.pp.adata_group(trs, "tissue")
    sciv.fl.save_h5ad(tissue_type_trs, f"{save_path}/tissue_type_trs.h5ad")

    trs.obs["tissue_cell_type"] = trs.obs["tissue"].astype(str) + "__" + trs.obs["cell_type"].astype(str)
    cell_type_trs = sciv.pp.adata_group(trs, "tissue_cell_type")
    sciv.fl.save_h5ad(cell_type_trs, f"{save_path}/cell_type_trs.h5ad")

    tissue_type_trs_source = sciv.pp.adata_group(trs, "tissue", layer="trs_source")
    sciv.fl.save_h5ad(tissue_type_trs_source, f"{save_path}/tissue_type_trs_source.h5ad")

    cell_type_trs_source = sciv.pp.adata_group(trs, "tissue_cell_type", layer="trs_source")
    sciv.fl.save_h5ad(cell_type_trs_source, f"{save_path}/cell_type_trs_source.h5ad")
