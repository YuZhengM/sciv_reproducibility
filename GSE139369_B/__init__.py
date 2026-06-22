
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
    save_path = f"{topic_path}/result/GSE139369_B/data"

    # read variant information
    variant_base_path: str = f"{topic_path}/comparison_result/sc_variant/variant/GSE139369_B/hg19"
    variant_column_map: dict = {0: "chr", 1: "position", 3: "rsId", 4: "pp"}
    variants, trait_info = sciv.fl.read_variants(variant_base_path, column_map=variant_column_map)

    # scATAC-seq data
    sc_atac_file = f"{scatac_path}/GSE139369/data/GSE139369_B/GSE139369_B_sc_atac_snapATAC2.h5ad"
    sc_atac = sciv.fl.read_h5ad(file=sc_atac_file)

    # run
    trs = sciv.ml.trs(
        adata=sc_atac,
        variants=variants,
        trait_info=trait_info,
        model_dir=os.path.join(save_path, "poisson_vi"),
        save_path=save_path,
        is_file_exist_loading=True
    )

    print(trs)
