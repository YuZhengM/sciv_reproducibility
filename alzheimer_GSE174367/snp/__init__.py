# -*- coding: UTF-8 -*-

import scLift

if __name__ == '__main__':

    # base path
    topic_path: str = "/mnt/h/topic"
    # path
    save_path = f"{topic_path}/result/GSE174367_alzheimer/data_main"
    overlap_path: str = f"{save_path}/overlap"

    # trait
    _id_ = "CAUSALdb_LOAD_GD00445_11680"

    # get overlap
    atac_overlap = scLift.fl.read_h5ad(f"{topic_path}/result/GSE174367_alzheimer/data/atac_overlap.h5ad")
    # trait file
    file = atac_overlap[:, _id_].var["filename"].values[0]

    # read variant info
    variants, _ = scLift.fl.read_variants(files=[file], column_map={0: "chr", 1: "position", 3: "rsId", 4: "pp"})

    # get overlap info
    overlap_info = scLift.tl.overlap(atac_overlap.obs, variants[_id_].obs)
    value = scLift.ul.to_dense(variants[_id_][overlap_info["variant_id"].values, :].X, is_array=True).flatten()
    overlap_info["pp"] = value
    overlap_info.to_csv(f"{overlap_path}/overlap_{_id_}.txt", sep="\t", index=False, encoding="utf-8", lineterminator="\n")
