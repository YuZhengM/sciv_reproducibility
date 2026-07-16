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

trs_cell_type2_diff = sciv.pp.get_difference_genes(trs, "cell_type2")


traits = [
    'BCC_GD09640, Adolphe C. et al',
    'BCC_F900139, Kurki MI. et al',
    'BCC, Kurki, M.I. et al',
    'BCC_GCST90137411, Seviiri M. et al',
    'BCC_F900140, Kurki MI. et al',
    'BCC_FG03834, Longda Jiang. et al',
    'BCC_PE00176, Pan-UKB team',
    'BCC_GA475, CTGLAB. et al',
]

sciv.ul.fig, sciv.ul.ax = plt.subplots(figsize=(5, 2))
_output_: str = f"{plot_output}/diff"
file.makedirs(_output_)
sciv.pl.violin_significance(
    df=trs_df[trs_df["id"].isin(traits)],
    value="value",
    groupby="id",
    hue="cell_type2",
    legend=False,
    palette="Set2",
    marker_size=0.3,
    line_width=0.1,
    strip_alpha=0.4,
    strip_line_width=0.01,
    text_font_size=5,
    inner_kws={
        'box_width': 1.2,
        'color': '#111111',
        'linewidth': 0.1
    },
    close=False
)
plt.legend(title='Cell state', fontsize=4, title_fontsize=5, bbox_to_anchor=(1.05, 1), framealpha=0.9, markerscale=10)
sciv.ul.plot_end(title="Tumor vs other", output=f"{_output_}/trs_diff_violin.png")



traits = [
    'B_GD01260, Orrù V. et al',
    'B_GD01696, Orrù V. et al',
    'B_GD01584, Orrù V. et al',
    'B_GD01588, Orrù V. et al',
    'B_GD01702, Orrù V. et al',
    'BCC_GD09640, Adolphe C. et al',
    'BCC_F900139, Kurki MI. et al',
    'BCC, Kurki, M.I. et al',
    'BCC_GCST90137411, Seviiri M. et al',
    'BCC_F900140, Kurki MI. et al',
    'BCC_FG03834, Longda Jiang. et al',
    'BCC_PE00176, Pan-UKB team',
    'BCC_GA475, CTGLAB. et al',
    'FD_FIBROBLASTIC, Kurki, M.I. et al',
    'FD_PE05028, Pan-UKB team',
    'Lym, Kanai, M. et al.',
    'LC_GD01045, Chen MH. et al',
    'NK_GD01469, Orrù V. et al',
    'NK_GD01644, Orrù V. et al',
    'NK_GD01343, Orrù V. et al',
    'CD4+_GD01476, Orrù V. et al',
    'CD8+_GD01339, Orrù V. et al',
    'NT_SIC_F900211, Kurki MI. et al',
    'NT_SIC, Kurki, M.I. et al',
    'NT_SC_F900215, Kurki MI. et al'
]
