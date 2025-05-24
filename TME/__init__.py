# -*- coding: UTF-8 -*-

import os

import pandas as pd
import sciv

if __name__ == '__main__':

    # base path
    # noinspection DuplicatedCode
    base_path: str = "/public/home/lcq/rgzn/yuzhengmin/keti"

    # path
    scatac_path: str = f"{base_path}/scATAC"
    topic_path: str = f"{base_path}/topic"

    # path
    save_path = f"{topic_path}/result/GSE129785_TME/data"
    cache_path = f"{topic_path}/result/GSE129785_TME/cache_data"
    log_path = f"{topic_path}/result/GSE129785_TME/log"

    # scATAC-seq data
    sc_atac_file = f"{scatac_path}/GSE129785/data/GSE129785_TME/GSE129785_TME_sc_atac_snapATAC2.h5ad"

    # set cache data path
    sciv.ul.project_cache_path = cache_path

    # set log information
    sciv.ul.is_form_log_file = True
    sciv.ul.log_file_path = log_path

    # read variant information
    variant_base_path: str = f"{topic_path}/comparison_result/sc_variant/variant/GSE129785_TME/hg19"
    variant_column_map: dict = {0: "chr", 1: "position", 3: "rsId", 4: "pp"}
    variants, trait_info = sciv.fl.read_variants(variant_base_path, column_map=variant_column_map)

    # scATAC
    sc_atac = sciv.fl.read_h5ad(file=sc_atac_file)

    # run
    trs = sciv.ml.core(
        adata=sc_atac,
        variants=variants,
        trait_info=trait_info,
        model_dir=os.path.join(save_path, "poisson_vi"),
        save_path=save_path,
        is_simple=True,
        is_file_exist_loading=True
    )

    print(trs)

    trs = sciv.fl.read_h5ad(f"{save_path}/trs.h5ad")

    trait_code = "CAUSALdb_CCSRBCC_PE00176_12236"
    genes_list = ["KRT5", "CASC15", "TGM3", "ASIP", "PADI6", "NOX4", "GRM5", "TUBB3", "VPS9D1-AS1", "TYR", "SLC45A2"]
    magma_anno_file = f"{base_path}/database/sc_variant/table/magma/hg19_anno/t_magma_96.txt"
    gene_variant_map = pd.read_table(magma_anno_file, header=None)
    gene_variant_map.columns = ["trait_id", "gene_id", "gene_name", "rsId"]
    gene_variant_map = gene_variant_map[(gene_variant_map["trait_id"] == "trait_id_1496") & (gene_variant_map["gene_name"].isin(genes_list))]

    # gene knock
    knock_info: dict = gene_variant_map.groupby('gene_name')['rsId'].apply(list).to_dict()

    # variant knock
    knock_info["rs11611584_rs11170164__knock"] = ["rs11611584", "rs11170164"]

    knock_trs = sciv.ml.knock(
        trs=trs,
        sc_atac=sc_atac,
        knock_trait=trait_code,
        knock_info=knock_info,
        is_add_control=True
    )
