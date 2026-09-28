
library_path <- "/public/home/lcq/yuzhengmin/data/keti/topic/code"
# library_path <- "/public/home/ac1dyrvmyl/keti/topic/code"
# library_path <- "/work/home/ac1dyrvmyl/keti/topic/code"
source(paste0(library_path, "/library.R"))
source(paste0(library_path, "/static_function.R"))
source(paste0(library_path, "/integration.R"))
# source(paste0(library_path, "/integration_muti.R"))
path <- "/public/home/lcq/yuzhengmin/data/keti/topic"
# path <- "/public/home/ac1dyrvmyl/keti/topic"
# path <- "/work/home/ac1dyrvmyl/keti/topic"

# simulate/PBMC/journal/cell_type4
core_process(
  path=paste0(path, "/comparison_result/scATAC/GSE139369"),
  base_path=paste0(path, "/comparison_result/sc_variant"),
  identifier="GSE139369_ELM_sim",
  genome="hg19",
  layer="counts"
)

noises <- as.character(c(1:19) / 20)

# finish
for (n in noises) {
  core_process(
    path=paste0(path, "/comparison_result/scATAC/GSE139369"),
    base_path=paste0(path, "/comparison_result/sc_variant"),
    identifier=paste0("GSE139369_ELM_sim_", n),
    genome="hg19",
    layer="counts"
  )
}

# simulate/PBMC/journal/cell_type6
noises <- as.character(c(0:9) / 10)

for (n in noises) {
  core_process(
    path=paste0(path, "/comparison_result/scATAC/GSE139369"),
    base_path=paste0(path, "/comparison_result/sc_variant"),
    identifier=paste0("GSE139369_ELM_sim_6_", n),
    genome="hg19",
    layer="counts"
  )
}

# simulate/PBMC/journal/cell_type_lt_6
sim_counts <- as.character(c(2:5))

for (count in sim_counts) {
  core_process(
    path=paste0(path, "/comparison_result/scATAC/GSE139369"),
    base_path=paste0(path, "/comparison_result/sc_variant"),
    identifier=paste0("GSE139369_ELM_sim_", count, "_0"),
    genome="hg19",
    layer="counts"
  )
}

# simulate/PBMC/journal/cell_type6_cell_count
cell_counts <- c(100, 500, 1000, 1500, 2000, 2500, 3000, 4000, 5000)

for (n in cell_counts) {
  core_process(
    path=paste0(path, "/comparison_result/scATAC/GSE139369"),
    base_path=paste0(path, "/comparison_result/sc_variant"),
    identifier=paste0("GSE139369_ELM_sim_6_", n),
    genome="hg19",
    layer="counts"
  )
}

# simulate/PBMC/graduation
core_process(
  path=paste0(path, "/comparison_result/scATAC/GSE139369"),
  base_path=paste0(path, "/comparison_result/sc_variant"),
  identifier="GSE139369_ELM_sim_graduation",
  genome="hg19",
  layer="counts"
)

# PBMC/graduation
core_process(
  path=paste0(path, "/comparison_result/scATAC/GSE139369"),
  base_path=paste0(path, "/comparison_result/sc_variant"),
  identifier="GSE139369_graduation",
  genome="hg19",
  layer="counts"
)

# PBMC/journal
core_process(
  path=paste0(path, "/comparison_result/scATAC/GSE139369"),
  base_path=paste0(path, "/comparison_result/sc_variant"),
  identifier="GSE139369",
  genome="hg19",
  layer="counts"
)

# finish
core_process(
  path=paste0(path, "/comparison_result/scATAC/GSE129785"),
  base_path=paste0(path, "/comparison_result/sc_variant"),
  identifier="GSE129785_TME",
  genome="hg19",
  layer="counts"
)

# finish
core_process(
  path=paste0(path, "/comparison_result/scATAC/GSE174367"),
  base_path=paste0(path, "/comparison_result/sc_variant"),
  identifier="GSE174367_alzheimer",
  genome="hg38",
  layer="counts"
)

# finish
core_process(
  path=paste0(path, "/comparison_result/scATAC/GSE175621"),
  base_path=paste0(path, "/comparison_result/sc_variant"),
  identifier="coronary_artery_disease",
  genome="hg38",
  layer="counts"
)

part_names <- c(
  "Adipose_Omentum", "Body_of_Pancreas", "Breast", "Ductless_gland",
  "Heart", "Liver", "Lower_Gastrointestinal_Tract", "Lower_Limb_Functional_Unit",
  "Lung", "Reproductive_System", "Skin", "Upper_Gastrointestinal_Tract"
)

for (part_name in part_names) {
  core_process(
    path=paste0(path, "/comparison_result/scATAC/GSE184462"),
    base_path=paste0(path, "/comparison_result/sc_variant"),
    identifier=part_name,
    genome="hg38",
    layer="counts"
  )
}
