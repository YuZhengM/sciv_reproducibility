# -*- coding: UTF-8 -*-

import os.path

import pandas as pd
from anndata import AnnData
import sciv
from matplotlib import pyplot as plt

file = sciv.ul.file_method("TME")


# noinspection DuplicatedCode
def add_trs_anno(adata: AnnData) -> AnnData:
    adata = adata[:, trait_info["f_trait_code"]]
    adata.obs = adata.obs[need_columns]
    adata.obs['color'] = adata.obs[clusters].map(cell_type_color_map)
    adata.var.rename_axis("index", inplace=True)
    adata.var = pd.merge(adata.var, trait_info, left_on="id", right_on="f_trait_code", how="inner")
    adata.var["id"] = adata.var["f_trait_abbr"].astype(str) + ", " + adata.var["f_author"].astype(str)
    adata.var.index = adata.var["id"]
    return adata


# base_path: str = "/public/home/lcq/rgzn/yuzhengmin/keti"
base_path: str = "/mnt/h/keti"

# read trait information
file_path: str = f"{base_path}/project_code/sciv_reproducibility"
trait_anno_file: str = f"{file_path}/TME/data/traits.xlsx"
trait_info = pd.read_excel(trait_anno_file, sheet_name="Loop5")

clusters = "cell_type"
columns = ("UMAP1", "UMAP2")

type_colors = ["#1f77b4", "#aec7e8", "#ff7f0e", "#ffbb78", "#2ca02c", "#98df8a", "#d62728", "#ff9896",
               "#9467bd", "#c5b0d5", "#8c564b", "#c49c94", "#e377c1", "#f7b6d2", "#7f7f7f", "#c7c7c7",
               "#bcbd22", "#dbdb8d", "#17becf", "#9edae5"]

cell_types = ['B', 'CD8 TEx', 'Effector CD8 T', 'Endothelial', 'Fibroblasts', 'Memory CD8 T', 'Myeloid',
              'NK1', 'NK2', 'Naive CD4 T', 'Naive CD8 T', 'Plasma B', 'Tfh', 'Th1', 'Th17',
              'Treg', 'Tumor 1', 'Tumor 2', 'Tumor 3', 'Tumor 4']

cell_type_color_map: dict = dict(zip(cell_types, type_colors))

data_path: str = f"{base_path}/topic/result/GSE129785_TME/data"
plot_output = f"{base_path}/topic/plot/GSE129785_TME/feat"

trs = sciv.fl.read_h5ad(os.path.join(data_path, "trs.h5ad"))
need_columns = ['barcodes', 'cell_type', 'clusters', 'UMAP1', 'UMAP2', 'latent_umap1', 'latent_umap2', 'latent_tsne1',
                'latent_tsne2']
trs = add_trs_anno(trs)
trs.layers["trs"] = trs.X

trait_label_sort = ['Basal cell carcinoma', 'Fibroblastic disorders', 'B cell', 'CD4+', 'Lymphocyte', 'CD8+',
                    'Natural killer', 'Other tumor']

cell_type_sort = [
    "Tumor 1", "Tumor 2", "Tumor 3", "Tumor 4", "Fibroblasts",
    "Endothelial", "Myeloid", "B", "Plasma B", "Tfh", "Th1", "Th17", "Treg",
    "Naive CD4 T", "Naive CD8 T", "CD8 TEx", "Effector CD8 T", "Memory CD8 T",
    "NK1", "NK2"
]

cell_type_map_group = [
    "Tumor", "Tumor", "Tumor", "Tumor", "other",
    "other", "other", "other", "other", "other", "other", "other", "other",
    "other", "other", "other", "other", "other",
    "other", "other"
]

trs.obs["cell_type2"] = trs.obs["cell_type"].map(dict(zip(cell_type_sort, cell_type_map_group)))

trs_df = sciv.pp.adata_map_df(trs, column="value")

traits = [
    'BCC_GD09640, Adolphe C. et al',
    'BCC_PE00176, Pan-UKB team',
    'BCC_F900140, Kurki MI. et al'
]

sciv.ul.fig, sciv.ul.ax = plt.subplots(figsize=(2, 2))
_output_: str = f"{plot_output}/diff"
file.makedirs(_output_)
ax = sciv.pl.violin_significance(
    df=trs_df[trs_df["id"].isin(traits)],
    value="value",
    groupby="id",
    hue="cell_type2",
    palette="Set2",
    marker_size=0.3,
    line_width=0.1,
    strip_alpha=0.1,
    strip_line_width=0,
    text_font_size=5,
    top_offset=2,
    inner_kws={
        'box_width': 7,
        'color': '#000000',
        'linewidth': 0.1,
        'alpha': 0.35
    },
    close=False
)

# 设置 x 轴标签
labels = [item.get_text().split(',')[0] for item in ax.get_xticklabels()]
ax.set_xticklabels(labels)

# 绘制图例
handles, labels = ax.get_legend_handles_labels()
ax.legend(
    handles[:2],
    # labels[:2],
    ['Other', 'Tumor'],
    title="Diagnosis",
    fontsize=4,
    title_fontsize=5,
    bbox_to_anchor=(1.05, 1),
    loc='best'
)

y_min, y_max = ax.get_ylim()
ax.spines['left'].set_bounds(y_min, y_max + 0.015)
ax.spines['right'].set_bounds(y_min, y_max + 0.015)

sciv.ul.plot_end(title="Tumor vs other", x_name="Trait", y_name="TRS", output=f"{_output_}/trs_diff_violin.pdf")
