
library_path <- "/public/home/lcq/rgzn/yuzhengmin/keti/topic/code"
source(paste0(library_path, "/library.R"))
source(paste0(library_path, "/static_function.R"))
source(paste0(library_path, "/integration.R"))
# source(paste0(library_path, "/integration_muti.R"))
path <- "/public/home/lcq/rgzn/yuzhengmin/keti/topic"

# finish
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

# finish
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
