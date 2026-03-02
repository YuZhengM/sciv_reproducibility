###################################################################
# path: scATAC 输入路径
#    {path}/{identifier}_ATAC.rds
# base_path: 整合的基本路径
#    {base_path}/scATAC
#    {base_path}/variant
#    {base_path}/result
###################################################################
###################################################################
# path: scATAC 输入路径
# base_path: 整合的基本路径
# identifier: 数据的标识符
# genome: scATAC 的参考基因组
# layer: RDS 文件中是 counts 数据的层
###################################################################
core_process <- function(path, base_path, identifier, genome, layer) {

  # 处理路径
  scATAC_path <- paste0(base_path, "/scATAC")
  # 中间处理数据路径
  identifier_path <- paste0(scATAC_path, "/", identifier)
  # 存放结果路径
  result_path <- paste0(base_path, "/result/", identifier)
  # 读取突变文件的路径
  variant_path <- paste0(base_path, "/variant/", identifier, "/", genome)

  if (!dir.exists(base_path)) {
    dir.create(base_path, recursive=T)
  }

  if (!dir.exists(scATAC_path)) {
    dir.create(scATAC_path, recursive=T)
  }

  if (!dir.exists(identifier_path)) {
    dir.create(identifier_path, recursive=T)
  }

  if (!dir.exists(result_path)) {
    dir.create(result_path, recursive=T)
  }

  all_data_file <- paste0(identifier_path, "/", identifier, "_all.rda")
  if (!file.exists(all_data_file)) {
    scATAC_process(path, identifier, genome, identifier_path, layer)
  }

  # load data
  load(all_data_file)
  # 得到所有突变文件
  variantFiles <- list.files(variant_path, pattern = "\\.bed$", full.names = TRUE)

  # 得到每个 scATAC 与突变结果是数据
  for (trait_file in variantFiles) {

    # 结果文件
    result_file <- paste0(result_path, "/", identifier, "__", genome, "__", basename(trait_file), "__mat.txt")
    result_rda_file <- paste0(result_path, "/", identifier, "__", genome, "__", basename(trait_file), "__mat2_info.rda")
    # 若结果文件已经存在, 则执行下一个
    if (file.exists(result_file) && file.exists(result_rda_file)) {
      print0("Already executed", identifier, genome, trait_file, "文件")
      next
    }

    fit <- try(integration_process(identifier, genome, trait_file, result_path, SE_gvar, SE_gvar_bg, mutualknn30, counts_mat, expectation, fragments_per_sample), silent=TRUE)
    if ('try-error' %in% class(fit)) {
      print0("执行", identifier, genome, trait_file, "出现错误, 执行下一个")
      next
    }
  }

}
