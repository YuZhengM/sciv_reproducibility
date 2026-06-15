########################################################################################################################
# 此代码由智谱清言模型生成
########################################################################################################################
library(future.apply)

# 1. 将日志函数定义在外面，或者确保它不捕获内部大对象
log_msg_global <- function(msg, log_file) {
  time_stamp <- format(Sys.time(), "%Y-%m-%d %H:%M:%S")
  full_msg <- paste0("[", time_stamp, "] ", msg, "\n")
  cat(full_msg)
  cat(full_msg, file = log_file, append = TRUE)
}

core_process <- function(path, base_path, identifier, genome, layer) {

  # 2. 在函数开头调大 future 的限制 (例如设为 5GB，足够传输 SE_gvar，但阻止传输整个环境)
  options(future.globals.maxSize = 20 * 1024^3)

  # 处理路径
  scATAC_path <- paste0(base_path, "/scATAC")
  identifier_path <- paste0(scATAC_path, "/", identifier)
  result_path <- paste0(base_path, "/result/", identifier)
  variant_path <- paste0(base_path, "/variant/", identifier, "/", genome)
  log_path <- paste0(base_path, "/log")

  # 创建目录
  dirs_to_create <- c(base_path, scATAC_path, identifier_path, result_path, log_path)
  for (d in dirs_to_create) {
    if (!dir.exists(d)) dir.create(d, recursive = TRUE)
  }

  all_data_file <- paste0(identifier_path, "/", identifier, "_all.rda")
  if (!file.exists(all_data_file)) {
    scATAC_process(path, identifier, genome, identifier_path, layer)
  }

  # load data
  load(all_data_file)
  variantFiles <- list.files(variant_path, pattern = "\\.bed$", full.names = TRUE)

  main_log_file <- paste0(log_path, "/", identifier, "_main.log")
  log_msg_global(paste0("Number of threads: ", availableCores() - 1), main_log_file)

  plan(multisession, workers = availableCores() - 1)

  future_lapply(variantFiles, function(trait_file) {

    # 3. 在子进程中直接拼接路径，使用外部的 log_msg_global
    task_log_file <- paste0(log_path, "/", identifier, "__", genome, "__", basename(trait_file), ".log")
    log_msg_global(paste0("开始处理: ", basename(trait_file)), task_log_file)

    result_file <- paste0(result_path, "/", identifier, "__", genome, "__", basename(trait_file), "__mat.txt")
    result_rda_file <- paste0(result_path, "/", identifier, "__", genome, "__", basename(trait_file), "__mat2_info.rda")

    if (file.exists(result_file) && file.exists(result_rda_file)) {
      log_msg_global(paste0("已存在, 跳过: ", basename(trait_file)), task_log_file)
      return(invisible(NULL))
    }

    log_msg_global(paste0("执行核心计算: ", basename(trait_file)), task_log_file)

    fit <- tryCatch({
      integration_process(identifier, genome, trait_file, result_path, SE_gvar, SE_gvar_bg, mutualknn30, counts_mat, expectation, fragments_per_sample)
    }, error = function(e) {
      return(list(status = "error", message = conditionMessage(e)))
    }, warning = function(w) {
      log_msg_global(paste0("警告产生: ", conditionMessage(w)), task_log_file)
      tryCatch({
         integration_process(identifier, genome, trait_file, result_path, SE_gvar, SE_gvar_bg, mutualknn30, counts_mat, expectation, fragments_per_sample)
      }, error = function(e2) {
         return(list(status = "error", message = conditionMessage(e2)))
      })
    })

    if (!is.null(fit$status) && fit$status == "error") {
      log_msg_global(paste0("❌ 执行错误: ", basename(trait_file), " | 错误信息: ", fit$message), task_log_file)
      if (file.exists(result_file)) file.remove(result_file)
      if (file.exists(result_rda_file)) file.remove(result_rda_file)
    } else {
      log_msg_global(paste0("✅ 执行成功: ", basename(trait_file)), task_log_file)
    }
  })

  plan(sequential)
  log_msg_global(paste0("全部任务完成: ", identifier), main_log_file)
}
