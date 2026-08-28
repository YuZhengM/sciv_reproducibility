# -*- coding: UTF-8 -*-

import os.path
from pathlib import Path
from typing import Union

import numpy as np
import snapatac2 as snap
from matplotlib import pyplot as plt

from yzm_file import StaticMethod

import sciv


def get_bash_sim_path(sim_label: str):
    sim_path: str = os.path.join(scatac_path, gse_id, sim_label)
    util.makedirs(sim_path)
    return sim_path


def get_sim_path(sim_label: str, _id_: str):
    """
    从真实数据生成用于模拟的数据路径
    :param sim_label:
    :param _id_:
    :return:
    """
    sim_path: str = os.path.join(get_bash_sim_path(sim_label), f"{label}_{_id_}")
    util.makedirs(sim_path)
    return sim_path


def get_noise_sim_path(sim_label: str, _noise_: Union[float, int]):
    sim_path: str = os.path.join(get_bash_sim_path(sim_label), "noise_" + ("0" if _noise_ == 0.0 else str(_noise_)))
    util.makedirs(sim_path)
    return sim_path


def get_genome(_genome_: str):
    return snap.genome.hg38 if _genome_ == "hg38" else snap.genome.hg19


def form_cell_type_data(sim_label: str):
    file = os.path.join(scatac_path, gse_id, "data", label, f"{label}_sc_atac_snapATAC2.h5ad")
    sc_atac = sciv.fl.read_h5ad(file)

    cell_anno = sc_atac.obs

    for key, value in cell_types.items():
        sciv.ul.log("simulate").info(f"start {key}...")

        path: str = get_sim_path(sim_label, key)

        # Obtain corresponding cell type data
        cell_type_info = cell_anno[cell_anno["cell_type"].isin(value)]
        cell_type_adata = sc_atac[cell_type_info.index, :]

        # filter
        sciv.pp.filter_data(cell_type_adata)

        # save
        cell_type_adata.write_h5ad(Path(f"{path}/{label}_{key}.h5ad"), compression="gzip")
        # Form metadata
        sciv.fl.to_meta(cell_type_adata, f"{path}/meta", field="integer")


def merge_simulated_data(sim_label: str):

    for _noise_ in noise_rates:

        noise_sim_path = get_noise_sim_path(sim_label, _noise_)

        output = os.path.join(noise_sim_path, f"GSE139369_ELM_sim")
        util.makedirs(output)

        if os.path.exists(os.path.join(output, f"GSE139369_ELM_sim.h5ad")):
            continue

        datas = {}

        for key, value in cell_types.items():
            sciv.ul.log("simulate").info(f"read {sim_label}, noise: {_noise_} ==> {key}...")

            path: str = os.path.join(noise_sim_path, f"GSE139369_{key}_sim")
            meta_path: str = os.path.join(path, "meta")
            fragments_file: str = os.path.join(path, f"GSE139369_{key}_sim_fragments.tsv")

            fragments_file_gz: str = f"{fragments_file}.gz"

            if os.path.exists(fragments_file_gz):
                datas.update({key: f"{fragments_file}.gz"})
                continue

            sc_atac = sciv.fl.read_sc_atac(meta_path, annotation_file=os.path.join(path, "annotation.txt"))
            sc_atac.obs.index = key + "_" + sc_atac.obs.index
            sciv.fl.to_pseudo_fragments(sc_atac, export_key=f"GSE139369_{key}_sim_fragments", output=path)
            datas.update({key: f"{fragments_file}.gz"})

        adata = sciv.pp.merge_sc_atac(
            datas,
            genome_anno=get_genome(genome),
            merge_key="GSE139369_ELM_sim",
            min_tsse=noise_min_tsse_dict[_noise_],
            output_path=noise_sim_path
        )
        adata.obs["cell_type"] = adata.obs["barcodes"].str.split("_", expand=True)[0]

        # filter
        sciv.pp.filter_data(adata)

        # Dimensionality reduction clustering
        data = sciv.tl.lsi(adata.X)
        __umap__ = sciv.tl.umap(data)
        __tsne__ = sciv.tl.tsne(data)
        adata.obs["UMAP1"] = __umap__[:, 0]
        adata.obs["UMAP2"] = __umap__[:, 1]
        adata.obs["tsne1"] = __tsne__[:, 0]
        adata.obs["tsne2"] = __tsne__[:, 1]

        # save
        plot_output = os.path.join(output, "plot")
        util.makedirs(plot_output)

        sciv.ul.fig, sciv.ul.ax = plt.subplots(figsize=(2, 2))
        sciv.pl.scatter(adata.obs, x="UMAP1", y="UMAP2", hue="cell_type", output=os.path.join(plot_output, f"umap"))
        sciv.ul.fig, sciv.ul.ax = plt.subplots(figsize=(2, 2))
        sciv.pl.scatter(adata.obs, x="tsne1", y="tsne2", hue="cell_type", output=os.path.join(plot_output, f"tsne"))

        sciv.fl.save_h5ad(adata, os.path.join(output, f"GSE139369_ELM_sim.h5ad"))
        # Form metadata
        sciv.fl.to_meta(adata, os.path.join(output, "meta"), field="integer")


if __name__ == '__main__':
    util = StaticMethod(is_form_log_file=False)

    # scatac_path: str = "/public/home/lcq/yuzhengmin/data/keti/scATAC"
    # scatac_path: str = "/root/private_data/keti/scATAC"
    scatac_path: str = "/work/home/ac1dyrvmyl/keti/scATAC"
    gse_id: str = "GSE139369"
    label: str = "GSE139369"
    genome: str = "hg19"

    # lymph, mono, ery, B, NK
    cell_types = {
        "Mono": ["11_CD14.Mono.1", "12_CD14.Mono.2"],
        "Ery": ["02_Early.Eryth", "03_Late.Eryth"],
        "CD4": ["20_CD4.N1", "21_CD4.N2", "22_CD4.M"],
        "CD8": ["19_CD8.N", "23_CD8.EM", "24_CD8.CM"],
        "B": ["16_Pre.B", "17_B"],
        "NK": ["25_NK"]
    }

    noise_rates = np.array(range(0, 10)) / 10

    noise_min_tsse_dict = {
        0: 5.0,
        0.1: 5.0,
        0.2: 5.0,
        0.3: 5.0,
        0.4: 3.0,
        0.5: 2.0,
        0.6: 2.0,
        0.7: 2.0,
        0.8: 1.0,
        0.9: 1.0
    }

    # form_cell_type_data("simulate_6")
    # exec R/simATAC.R
    merge_simulated_data("simulate_6")
