# -*- coding: UTF-8 -*-

import os.path

import pandas as pd
from anndata import AnnData
from yzm_file import StaticMethod
import sciv

file = StaticMethod("33184180")



base_path: str = "/work/home/ac1dyrvmyl/keti/topic/result/33184180/data"
plot_output = "/work/home/ac1dyrvmyl/keti/topic/plot/33184180/feat"

trait_data = pd.read_excel("/work/home/ac1dyrvmyl/keti/project_code/sciv_reproducibility/33184180/data/traits.xlsx", sheet_name="Loop2")

sc_atac = sciv.fl.read_h5ad(os.path.join(base_path, "sc_atac.h5ad"))
sc_atac_umap = sciv.tl.umap(sc_atac.obsm['latent'], n_components=3)
sc_atac.obs['umap3d_1'] = sc_atac_umap[:, 0]
sc_atac.obs['umap3d_2'] = sc_atac_umap[:, 1]
sc_atac.obs['umap3d_3'] = sc_atac_umap[:, 2]
sciv.fl.save_h5ad(sc_atac, f"{base_path}/sc_atac_with_cell_type_3d.h5ad")


trs = sciv.fl.read_h5ad(os.path.join(base_path, "trs.h5ad"))

trait_trs_adata = trs[:, trait_data["f_trait_code"]]
trs_finish = AnnData(trait_trs_adata.X, obs=trait_trs_adata.obs, var=trait_trs_adata.var)
trs_finish.obs['umap3d_1'] = sc_atac_umap[:, 0]
trs_finish.obs['umap3d_2'] = sc_atac_umap[:, 1]
trs_finish.obs['umap3d_3'] = sc_atac_umap[:, 2]
sciv.fl.save_h5ad(trs_finish, f"{base_path}/trs_finish.h5ad")

tissue_type_trs = sciv.pp.adata_group(trs_finish, "tissue")
sciv.fl.save_h5ad(tissue_type_trs, f"{base_path}/tissue_type_trs_finish.h5ad")

trs.obs["tissue_cell_type"] = trs.obs["tissue"].astype(str) + "__" + trs.obs["cell_type"].astype(str)
cell_type_trs = sciv.pp.adata_group(trs_finish, "tissue_cell_type")
sciv.fl.save_h5ad(cell_type_trs, f"{base_path}/cell_type_trs_finish.h5ad")


# trs_finish = sciv.fl.read_h5ad(f"{base_path}/trs_finish.h5ad")
# tissue_type_trs = sciv.fl.read_h5ad(f"{base_path}/tissue_type_trs_finish.h5ad")
# cell_type_trs = sciv.fl.read_h5ad(f"{base_path}/cell_type_trs_finish.h5ad")


tissue_type_trs = tissue_type_trs[:, tissue_type_trs.X.sum(axis=0) != 0].copy()
cell_type_trs = cell_type_trs[:, cell_type_trs.X.sum(axis=0) != 0].copy()

trait_data = trait_data[trait_data["f_trait_code"].isin(cell_type_trs.var.index)]

trait_tissue_type: dict = dict(zip(trait_data["f_trait_code"], [t.split(",") if len(t.split(",")) > 1 else t for t in trait_data["f_tissue_type"]]))

good_trait_list = []

for _trait_, _tissue_ in trait_tissue_type.items():
    trait_trs = tissue_type_trs[:, _trait_]
    trait_trs_max = trait_trs.X.max()

    if isinstance(_tissue_, str):
        tissue_trs_value = trait_trs[_tissue_,:].X.data[0]
    else:
        tissue_trs_value = trait_trs[_tissue_,:].X.max()

    if tissue_trs_value == trait_trs_max:
        good_trait_list.append(_trait_)

'''
>>> trs_finish.obs.columns
Index(['sample', 'barcodes', 'barcode', 'tissue', 'donor_id',
       'day_of_pregnancy', 'sex', 'batch', 'total', 'total_deduplicated',
       'total_deduplicated_peaks', 'total_deduplicated_tss', 'frip', 'frit',
       'nFeature_peaks', 'seurat_clusters', 'tissue_umap_1', 'tissue_umap_2',
       'cell_type', 'n_genes', 'n_counts', '_scvi_batch', '_scvi_labels',
       'clusters', 'latent_umap1', 'latent_umap2', 'latent_tsne1',
       'latent_tsne2', 'tissue_cell_type'],
      dtype='object')
>>>
'''

_output_: str = f"{plot_output}/cluster"
file.makedirs(_output_)


sciv.pl.scatter_atac(
    trs_finish,
    clusters="cell_type",
    columns=("latent_umap1", "latent_umap2"),
    is_text=True,
    size=0.1,
    text_fontsize=3,
    output=f"{_output_}/atac_umap_text_cell_type.png"
)

sciv.pl.scatter_atac(
    trs_finish,
    clusters="tissue",
    columns=("latent_umap1", "latent_umap2"),
    is_text=True,
    size=0.1,
    text_fontsize=3,
    output=f"{_output_}/atac_umap_text_tissue.png"
)

sciv.pl.scatter_atac(
    trs_finish,
    clusters="tissue",
    columns=("tissue_umap_1", "tissue_umap_2"),
    is_text=True,
    size=0.1,
    text_fontsize=3,
    output=f"{_output_}/atac_source_umap_text_tissue.png"
)


sciv.pl.scatter_atac(
    trs_finish,
    clusters="tissue",
    columns=("latent_tsne1", "latent_tsne2"),
    is_text=True,
    size=0.1,
    text_fontsize=3,
    legend_fontsize=3,
    output=f"{_output_}/atac_tsne_text_tissue.png"
)

sciv.pl.scatter_atac(
    trs_finish,
    clusters="tissue",
    columns=("tissue_umap_1", "tissue_umap_2"),
    is_text=True,
    size=0.1,
    text_fontsize=3,
    legend_fontsize=3,
    output=f"{_output_}/atac_source_text_tissue.png"
)


tissue_type_list = trs_finish.obs["tissue"].unique().tolist()

for tissue_type in tissue_type_list:
    df = trs_finish.obs[trs_finish.obs["tissue"] == tissue_type].copy()
    # scatter
    sciv.pl.scatter_base(
        df,
        x="tissue_umap_1",
        y="tissue_umap_2",
        hue="cell_type",
        size=0.1,
        output=f"{_output_}/atac_source_text_cell_type_{tissue_type}.png"
    )



layer = "trs"
_output_: str = f"{plot_output}/heatmap/{layer}"
file.makedirs(_output_)


sciv.pl.heatmap_annotation(
    adata=tissue_type_trs.T[good_trait_list,:].copy(),
    width=5,
    height=50,
    title="TRS",
    label="Mean TRS",
    is_sort=False,
    row_legend=True,
    col_legend=True,
    x_name="Tissue type",
    y_name="Trait",
    # category_height=1.5,
    # row_split=3,
    # row_split_gap=0.6,
    x_label_rotation=65,
    cluster_method="median",
    cluster_metric="euclidean",
    row_cluster=True,
    col_cluster=True,
    label_size=9,
    fontsize=9,
    # cmap="viridis",
    cmap="Oranges",
    # x_label_rotation=0,
    # y_label_rotation=0,
    row_show_names=True,
    col_show_names=True,
    output=f"{_output_}/heatmap_{layer}_mean.pdf"
)









trait="BBJ_AFib_2"

_output_: str = f"{plot_output}/{trait}/sciv"
file.makedirs(_output_)

trs_trait = trs_finish[:,trait]
trs_trait.obs = trs_trait.obs[['tissue', 'cell_type']]
trs_trait.var = trs_trait.var[['tissue', 'cell_type']]

_adata_df_ = sciv.pp.adata_map_df(trs, column="value")

sciv.pl.box_trait(
    _adata_df_,
    trait_name=trait,
    x_name="Tissue type",
    y_name="TRS",
    value="value",
    title="TRS",
    clusters="tissue",
    rotation=65,
    width=7,
    height=3,
    bottom=0,
    line_width=0.3,
    whis=10000,
    is_sort=False,
    output=_output_
)

sciv.pl.pie_trait(
    _adata_df_,
    trait_cluster_map={trait: "heart"},
    trait_name=trait,
    clusters="tissue",
    fontsize=15,
    output=_output_
)


sciv.pl.barcode_trait(
    _adata_df_,
    trait_name=trait,
    title="TRS",
    sort_column="value",
    clusters=clusters,
    is_ticks=False,
    ground_true=trait_cluster_map[trait],
    colors=["#DDDDDD", cell_type_color_map[trait_cluster_map[trait] if isinstance(trait_cluster_map[trait], str) else trait_cluster_map[trait][0]]],
    output=_output_
)


sciv.pl.scatter_trait(
    trs,
    columns=columns,
    right=0.8,
    size=0.3,
    layers=[_layer_],
    title="TRS",
    start_color_index=0,
    color_step_size=0,
    trait_name=trait,
    output=_output_
)
