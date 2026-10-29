# -*- coding: UTF-8 -*-

import os

import sciv

from lightning.pytorch.strategies import DDPStrategy

if __name__ == '__main__':

    # base path
    base_path: str = "/public/home/lcq/yuzhengmin/data/keti"
    # base_path: str = "/public/home/ac1dyrvmyl/keti"
    # base_path: str = "/work/home/ac1dyrvmyl/keti"

    # path
    scatac_path: str = f"{base_path}/scATAC"
    topic_path: str = f"{base_path}/topic"

    # path
    save_path = f"{topic_path}/result/GSE168408/data"

    # fine-mapping result data
    variant_pkl_file = os.path.join(f"{base_path}/database/sc_variant/variant/fine_mapping_result_hg19.pkl")
    variants, trait_info = sciv.fl.read_pkl(variant_pkl_file)

    # scATAC-seq data
    sc_atac_path = f"{scatac_path}/GSE168408/data/GSE168408/GSE168408_sc_atac_snapATAC2_finish.h5ad"
    sc_atac = sciv.fl.read_sc_atac(resource=sc_atac_path)

    # run
    trs = sciv.ml.trs(
        adata=sc_atac,
        variants=variants,
        trait_info=trait_info,
        cell_rate=0.003,
        model_dir=os.path.join(save_path, "poisson_vi"),
        strategy=DDPStrategy(start_method="spawn", find_unused_parameters=True),
        diff_peak_kwargs={"n_samples_overall": 2000, "use_permutation": True},
        save_path=save_path,
        is_file_exist_loading=True
    )
    print(trs)
