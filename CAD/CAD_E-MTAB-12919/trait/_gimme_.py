# -*- coding: UTF-8 -*-

import sciv
import snapatac2 as snap


if __name__ == '__main__':
    print("run...")

    size: int = 25

    ramipril_variant_info = sciv.tl.list_trait_info_data("trait_id_12398", "hg38", "finemap")

    chrom_sizes = snap.genome.hg38.chrom_sizes

    ramipril_variant_info["position"] = ramipril_variant_info["position"].astype(int)
    ramipril_variant_info["chr_length"] = ramipril_variant_info["chr"].map(chrom_sizes)

    ramipril_variant_info["start"] = (ramipril_variant_info["position"] - size).clip(lower=0)
    ramipril_variant_info["end"] = (ramipril_variant_info["position"] + size).clip(
        upper=ramipril_variant_info["chr_length"]
    )

    ramipril_variant_info["region"] = ramipril_variant_info["chr"].astype(str) + ":" \
                                      + ramipril_variant_info["start"].astype(str) + "-" \
                                      + ramipril_variant_info["end"].astype(str)

    regions_dict = {}

    for index, row in ramipril_variant_info.iterrows():
        rs_id = row['rsId']
        region_str = row['region']
        regions_dict[rs_id] = [region_str]

    tf_data = sciv.pp.motif_enrichment(regions_dict, snap.genome.hg38, "rsId")
