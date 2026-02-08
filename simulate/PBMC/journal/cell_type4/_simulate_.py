# -*- coding: UTF-8 -*-

import os.path
from pathlib import Path

import numpy as np
import snapatac2 as snap
from anndata import AnnData

from yzm_file import StaticMethod

import sciv


def get_bash_sim_path(sim_label: str):
    sim_path: str = os.path.join(scatac_path, gse_id, sim_label)
    util.makedirs(sim_path)
    return sim_path


def get_sim_path(sim_label: str, _id_: str):
    sim_path: str = os.path.join(get_bash_sim_path(sim_label), f"{label}_{_id_}")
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

    datas = {}

    for key, value in cell_types.items():
        sciv.ul.log("simulate").info(f"read {sim_label} ==> {key}...")

        path: str = os.path.join(get_bash_sim_path(sim_label), f"GSE139369_{key}_sim")
        meta_path: str = os.path.join(path, "meta")
        fragments_file: str = os.path.join(path, f"GSE139369_{key}_sim_fragments.tsv")

        fragments_file_gz: str = f"{fragments_file}.gz"
        if os.path.exists(fragments_file_gz):
            datas.update({key: f"{fragments_file}.gz"})
            continue

        sc_atac = sciv.fl.read_sc_atac(meta_path, annotation_file=os.path.join(path, "annotation.txt"))
        sc_atac.obs.index = key + "_" + sc_atac.obs.index
        sciv.fl.to_fragments(sc_atac, fragments_file)
        datas.update({key: f"{fragments_file}.gz"})

    adata = sciv.pp.merge_sc_atac(datas, genome_anno=get_genome(genome), merge_key="GSE139369_ELM_sim", output_path=get_bash_sim_path(sim_label))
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
    output = os.path.join(get_bash_sim_path(sim_label), f"GSE139369_ELM_sim")
    util.makedirs(output)
    plot_output = os.path.join(output, "plot")
    util.makedirs(plot_output)

    sciv.pl.scatter_base(adata.obs, x="UMAP1", y="UMAP2", hue="cell_type", right=0.75, output=os.path.join(plot_output, f"umap"))
    sciv.pl.scatter_base(adata.obs, x="tsne1", y="tsne2", hue="cell_type", right=0.75, output=os.path.join(plot_output, f"tsne"))

    sciv.fl.save_h5ad(adata, os.path.join(output, f"GSE139369_ELM_sim.h5ad"))
    # Form metadata
    sciv.fl.to_meta(adata, os.path.join(output, "meta"), field="integer")


def simulated_robustness_data(sim_label: str):

    def _output_(noise_rate: float):

        if os.path.exists(os.path.join(output, f"GSE139369_ELM_sim_{noise_rate}.h5ad")):
            return

        # filter
        matrix = sciv.tl.add_bernoulli_fluctuation_noise(adata.X, noise_level=noise_rate)
        noise_adata = AnnData(sciv.ul.to_sparse(matrix), obs=adata.obs, var=adata.var)

        # Dimensionality reduction clustering
        _data_ = sciv.tl.lsi(matrix.A)
        __umap__ = sciv.tl.umap(_data_)
        __tsne__ = sciv.tl.tsne(_data_)
        del matrix
        del _data_

        noise_adata.obs[f"UMAP1"] = __umap__[:, 0]
        noise_adata.obs[f"UMAP2"] = __umap__[:, 1]
        noise_adata.obs[f"tsne1"] = __tsne__[:, 0]
        noise_adata.obs[f"tsne2"] = __tsne__[:, 1]

        # Form metadata
        sciv.fl.to_meta(noise_adata, os.path.join(output, f"meta_{noise_rate}"), field="integer")
        sciv.fl.save_h5ad(noise_adata, os.path.join(output, f"GSE139369_ELM_sim_{noise_rate}.h5ad"))

        # sciv.pl.scatter_base(noise_adata.obs, x="UMAP1", y="UMAP2", hue="cell_type", right=0.75, output=os.path.join(plot_output, f"umap_{noise_rate}"))
        # sciv.pl.scatter_base(noise_adata.obs, x="tsne1", y="tsne2", hue="cell_type", right=0.75, output=os.path.join(plot_output, f"tsne_{noise_rate}"))

    # save
    output = os.path.join(get_bash_sim_path(sim_label), f"GSE139369_ELM_sim")
    adata = sciv.fl.read_h5ad(os.path.join(output, f"GSE139369_ELM_sim.h5ad"))

    plot_output = os.path.join(output, "plot")
    util.makedirs(plot_output)

    for nr in noise_rates:
        sciv.ul.log("simulate").info(f"Simulating data ===> noise: {nr}")
        _output_(nr)


if __name__ == '__main__':
    util = StaticMethod(is_form_log_file=False)

    # scatac_path: str = "/public/home/lcq/rgzn/yuzhengmin/keti/scATAC"
    scatac_path: str = "/public/home/ac1dyrvmyl/keti/scATAC"
    gse_id: str = "GSE139369"
    label: str = "GSE139369"
    genome: str = "hg19"

    # lymph, mono, ery
    cell_types = {
        "Mono": ["11_CD14.Mono.1", "12_CD14.Mono.2"],
        "Ery": ["02_Early.Eryth", "03_Late.Eryth"],
        "CD4": ["20_CD4.N1", "21_CD4.N2", "22_CD4.M"],
        "CD8": ["19_CD8.N", "23_CD8.EM", "24_CD8.CM"]
    }

    noise_rates = np.array(range(1, 20)) / 20

    # form_cell_type_data("simulate")
    # form_cell_type_data("simulate_unbalanced")
    # exec R/simATAC.R
    # exec R/simATAC_unbalanced.R
    # merge_simulated_data("simulate")
    # merge_simulated_data("simulate_unbalanced")
    simulated_robustness_data("simulate")
    # simulated_robustness_data("simulate_unbalanced")
