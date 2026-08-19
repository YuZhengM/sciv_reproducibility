# -*- coding: UTF-8 -*-

import os.path
import snapatac2 as snap
from matplotlib import pyplot as plt

import sciv


def get_fragment_path(cell_type: str):
    return f"{scatac_path}/GSE139369/simulate_6/noise_0/GSE139369_{cell_type}_sim/GSE139369_{cell_type}_sim_fragments.tsv.gz"


def get_sim_path(count: int):
    return f"{scatac_path}/GSE139369/simulate_{count}/noise_0"


def get_genome(_genome_: str):
    return snap.genome.hg38 if _genome_ == "hg38" else snap.genome.hg19


def merge_simulated_data():

    for count, cell_type_list in cell_type_dict.items():

        noise_sim_path = get_sim_path(count)

        output = os.path.join(noise_sim_path, f"GSE139369_ELM_sim")
        util.makedirs(output)

        # {scatac_path}/GSE139369/simulate_6/noise_0/GSE139369_B_sim/GSE139369_B_sim_fragments.tsv.gz
        datas = {}
        sciv.ul.log("simulate").info(f"Get fragments files, sim_count: {count}...")

        for cell_type in cell_type_list:
            fragments_file: str = get_fragment_path(cell_type)
            sciv.ul.log("simulate").info(fragments_file)
            datas.update({cell_type: fragments_file})

        adata = sciv.pp.merge_sc_atac(
            datas,
            genome_anno=get_genome(genome),
            merge_key="GSE139369_ELM_sim",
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
    util = sciv.ul.file_method()

    scatac_path: str = "/public/home/lcq/rgzn/yuzhengmin/keti/scATAC"
    # scatac_path: str = "/root/private_data/keti/scATAC"
    # scatac_path: str = "/work/home/ac1dyrvmyl/keti/scATAC"
    gse_id: str = "GSE139369"
    label: str = "GSE139369"
    genome: str = "hg19"

    cell_type_dict: dict = {
        2: ["Mono", "Ery"],
        3: ["Mono", "Ery", "B"],
        4: ["Mono", "Ery", "CD4", "CD8"],
        5: ["Mono", "Ery", "CD4", "CD8", "B"],
    }

    merge_simulated_data()
