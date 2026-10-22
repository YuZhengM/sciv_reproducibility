# -*- coding: UTF-8 -*-

from typing import Literal

import sciv
import snapatac2 as snap
from pandas import DataFrame


def get_trait_tf_enrichment(
    trait_id: str,
    genome: Literal["hg19", "hg38"] = "hg38",
    p_value: float = 0.01,
    size: int = 25
) -> DataFrame:
    variant_info = sciv.tl.list_trait_info_data(trait_id, genome, "finemap")
    chrom_sizes = snap.genome.hg38.chrom_sizes
    variant_info["position"] = variant_info["position"].astype(int)
    variant_info["chr_length"] = variant_info["chr"].map(chrom_sizes)
    variant_info["start"] = (variant_info["position"] - size).clip(lower=0)
    variant_info["end"] = (variant_info["position"] + size).clip(upper=variant_info["chr_length"])
    variant_info["region"] = variant_info["chr"].astype(str) + ":" \
                             + variant_info["start"].astype(str) + "-" \
                             + variant_info["end"].astype(str)
    regions_dict = {}
    for index, row in variant_info.iterrows():
        rs_id = row['rsId']
        region_str = row['region']
        regions_dict[rs_id] = [region_str]
    tf_data = sciv.pp.motif_enrichment(regions_dict, snap.genome.hg38, "rsId")
    tf_data_significance = tf_data[tf_data["p_value"] <= p_value]
    tf_data_significance.drop(columns=["family"], inplace=True)
    return tf_data_significance



if __name__ == '__main__':
    print("run...")

    output_path: str = "/public/home/ac1dyrvmyl/topic/result/E-MTAB-12919/data/variant"
    # output_path: str = "/work/home/ac1dyrvmyl/keti/topic/result/E-MTAB-12919/data/variant"
    # output_path: str = "/public/home/lcq/yuzhengmin/data/keti/topic/result/E-MTAB-12919/data/variant"
    # output_path: str = "/mnt/h/keti/topic/result/E-MTAB-12919/data/variant"
    sciv.ul.file_method("CAD_E-MTAB-12919_trait_snapatac").makedirs(output_path)

    sotalol_tf_enrichment_data = get_trait_tf_enrichment("trait_id_12461")

    sotalol_tf_enrichment_data.to_csv(f"{output_path}/sotalol_tf_enrichment.txt", sep="\t", index=False, encoding="utf-8", lineterminator="\n")
