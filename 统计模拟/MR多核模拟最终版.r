# %%
# 多核模拟函数
library(doParallel)
library(foreach)
# 载入必要的R包
# 请确保已经安装了这些包: install.packages(c("parallel", "dplyr"))
library(parallel)
library(dplyr)
library(future)
# install.packages("furrr", repos = "https://mirrors.tuna.tsinghua.edu.cn/CRAN/")
library(furrr)
library(dplyr)
library(progressr)

# %% 函数构建
run_parallel_simulation <- function(n_simulations,
                                    script_path,
                                    n_cores = NULL,
                                    backend = c("auto", "psock", "fork"),
                                    ...) {
  backend <- match.arg(backend)

  # --- 2. 参数长度自动调整 ---
  dot_args <- list(...)
  if ("beta_os_to_oe_exp" %in% names(dot_args)) {
    target_length <- length(dot_args$beta_os_to_oe_exp)
    message(paste("检测到 beta_os_to_oe_exp 长度为", target_length, "，将自动调整其他向量参数..."))
    vector_params <- c(
      "beta_os_to_oe_exp", "beta_fs_to_oe_exp", "beta_ms_to_oe_exp",
      "h_beta_os_to_oe_exp", "h_beta_fs_to_oe_exp", "h_beta_ms_to_oe_exp",
      "beta_os_to_oe_out", "beta_fs_to_oe_out", "beta_ms_to_oe_out"
    )
    for (param_name in vector_params) {
      if (param_name %in% names(dot_args)) {
        current_vec <- dot_args[[param_name]]
        current_length <- length(current_vec)
        if (current_length < target_length) {
          last_value <- current_vec[current_length]
          dot_args[[param_name]] <- c(current_vec, rep(last_value, target_length - current_length))
          message(paste("  -", param_name, "从长度", current_length, "扩展到", target_length))
        } else if (current_length > target_length) {
          dot_args[[param_name]] <- current_vec[1:target_length]
          message(paste("  -", param_name, "从长度", current_length, "截断到", target_length))
        }
      }
    }
  } else {
    message("未找到 beta_os_to_oe_exp 参数，跳过向量长度调整。")
  }

  # --- 3. 并行环境设置 ---
  if (!file.exists(script_path)) stop(paste("错误: 依赖脚本未找到，请检查路径:", script_path))
  if (is.null(n_cores)) {
    n_cores <- parallel::detectCores() - 1
    if (n_cores < 1) n_cores <- 1
  }

  # 自动选择后端：Linux/WSL/macOS -> fork；Windows -> PSOCK
  if (backend == "auto") {
    backend <- if (.Platform$OS.type == "unix" && isTRUE(capabilities("fork"))) "fork" else "psock"
  }
  message(sprintf("检测到 %d 个核心，将使用 %d 个核心进行并行计算 (后端: %s)...",
                  parallel::detectCores(), n_cores, backend))

  # 分块以减少主进程↔worker 通信
  make_chunks <- function(N, K) {
    K <- max(1L, min(K, N))
    split(seq_len(N), cut(seq_len(N), breaks = K, labels = FALSE))
  }

  chunks <- make_chunks(n_simulations, n_cores)

  # 单次执行器（复用）
  run_one <- function(i, final_args_base) {
    fa <- final_args_base
    if (!"seed" %in% names(fa)) fa$seed <- i
    tryCatch(
    { list(success = TRUE, result = do.call(triplet_family_simulation_once_robust, fa)) },
    error = function(e) list(success = FALSE, error = paste0("模拟 #", i, " 失败: ", e$message))
    )
  }

  message(paste("开始运行", n_simulations, "次模拟..."))
  start_time <- Sys.time()

  results_list <- NULL
  if (backend == "fork") {
    # ---------- Linux/WSL/macOS: fork 并行 ----------
    results_list <- parallel::mclapply(
      chunks,
      function(idx_vec) {
        # 避免每个子进程内部再并行
        Sys.setenv(OMP_NUM_THREADS = "1",
                   MKL_NUM_THREADS = "1",
                   OPENBLAS_NUM_THREADS = "1",
                   VECLIB_MAXIMUM_THREADS = "1")
        if (requireNamespace("data.table", quietly = TRUE)) data.table::setDTthreads(1)

        # 子进程加载脚本与依赖
        source(script_path)
        suppressWarnings(suppressMessages(require(MendelianRandomization, quietly = TRUE, warn.conflicts = FALSE)))

        lapply(idx_vec, function(i) run_one(i, dot_args))
      },
      mc.cores = n_cores,
      mc.set.seed = TRUE,      # 可复现实验
      mc.preschedule = TRUE    # 预分配大块任务
    )
    results_list <- unlist(results_list, recursive = FALSE) # 展平
  } else {
    # ---------- Windows/通用: PSOCK 集群 ----------
    cl <- parallel::makeCluster(n_cores, type = "PSOCK", outfile = NULL)
    on.exit(parallel::stopCluster(cl), add = TRUE)
    on.exit(message("并行集群已自动关闭。"), add = TRUE)

    # 导出依赖
    tryCatch({
      parallel::clusterExport(cl, c("script_path", "dot_args", "run_one"), envir = environment())
      parallel::clusterEvalQ(cl, {
        Sys.setenv(OMP_NUM_THREADS = "1",
                   MKL_NUM_THREADS = "1",
                   OPENBLAS_NUM_THREADS = "1",
                   VECLIB_MAXIMUM_THREADS = "1")
        if (requireNamespace("data.table", quietly = TRUE)) data.table::setDTthreads(1)
        source(script_path)
        suppressWarnings(suppressMessages(require(MendelianRandomization, quietly = TRUE, warn.conflicts = FALSE)))
        TRUE
      })
    }, error = function(e) stop(paste("在核心上加载依赖脚本时出错: ", e$message)))

    results_list <- parallel::parLapply(cl, chunks, function(idx_vec) {
      lapply(idx_vec, function(i) run_one(i, dot_args))
    })
    results_list <- unlist(results_list, recursive = FALSE)
  }

  end_time <- Sys.time()
  message(paste("并行模拟完成！总耗时:", round(as.numeric(end_time - start_time), 2), "秒"))

  # --- 6. 汇总结果 ---
  message("正在汇总和检查结果...")
  success_flags <- sapply(results_list, `[[`, "success")
  successful_results <- results_list[success_flags]
  failed_results <- results_list[!success_flags]

  if (length(failed_results) > 0) {
    warning(paste(length(failed_results), "次模拟中有", length(failed_results), "次失败了。"))
    lapply(failed_results[1:min(5, length(failed_results))], function(x) message(x$error))
  }

  if (length(successful_results) == 0) {
    message("所有模拟都失败了，无法生成结果 tibble。")
    return(list(results = tibble::tibble(), errors = failed_results))
  }

  successful_data_list <- lapply(successful_results, `[[`, "result")
  sanitized_list <- lapply(successful_data_list, function(single_run_list) {
    lapply(single_run_list, function(element) if (is.null(element) || length(element) == 0) NA_real_ else element)
  })

  final_dt <- data.table::rbindlist(sanitized_list, use.names = TRUE, fill = TRUE)
  final_tibble <- tibble::as_tibble(final_dt) %>%
    tibble::add_column(simulation_id = which(success_flags), .before = 1)

  message("所有任务完成！")
  list(results = final_tibble, errors = failed_results)
}

# 使用示例
if (FALSE) {
  # 运行100次模拟，使用4个核心
  source("统计模拟/MR 模拟（单次）.R")
  test_1 <- generate_mr_trio_data_matrix_ultra(
    n = 50000, seed = NULL,
    # --- 暴露(Exposure)的效应系数 ---
    beta_os_to_oe_exp = rep(0.2, 10), # 子女自身SNP
    beta_fs_to_oe_exp = rep(0.1, 10), # 父亲SNP (遗传叠加)
    beta_ms_to_oe_exp = rep(0.1, 10), # 母亲SNP (遗传叠加)
    sigma_confounding_exp = 0.1, # 混杂U的方差
    sigma_correlation_exp = 0.1, # 共享环境C的方差
    # --- 暴露(Exposure)的效应系数（异质性） ---
    h_beta_os_to_oe_exp = rep(0.2, 10), # 子女自身SNP
    h_beta_fs_to_oe_exp = rep(0.1, 10), # 父亲SNP (遗传叠加)
    h_beta_ms_to_oe_exp = rep(0.1, 10), # 母亲SNP (遗传叠加)
    # --- 结局(Outcome)的效应系数 ---
    beta_os_to_oe_out = c(rep(0.05, 3), rep(0, 7)), # 水平多效性
    beta_fs_to_oe_out = c(rep(0, 3), rep(0, 7)),
    beta_ms_to_oe_out = c(rep(0, 3), rep(0, 7)),
    sigma_confounding_out = 0.1, # 混杂U对结局的方差
    sigma_correlation_out = 0.1, # 共享环境C对结局的方差
    # --- 直接设定的参数 ---
    beta_exp_to_out = 0, # 因果效应
    sigma_lon_sq = 1, # 暴露的独立残差方差 (基准)
    sigma_psi_sq = 1, # 结局的独立残差方差 (基准)
    # --- 模拟流程控制参数 ---
    assortative_mating_strength = 1000
  )
  test_1$data_exp$variance_explained

  test_1 <- run_parallel_simulation(
    n_simulations = 1000,
    script_path = "统计模拟/MR 模拟（单次）.R",
    n_cores = NULL,
    n = 4000, seed = NULL,
    # --- 暴露(Exposure)的效应系数 ---
    beta_os_to_oe_exp = rep(0.2, 10), # 子女自身SNP
    beta_fs_to_oe_exp = rep(0.1, 10), # 父亲SNP (遗传叠加)
    beta_ms_to_oe_exp = rep(0.1, 10), # 母亲SNP (遗传叠加)
    sigma_confounding_exp = 0.1, # 混杂U的方差
    sigma_correlation_exp = 0.1, # 共享环境C的方差
    # --- 暴露(Exposure)的效应系数（异质性） ---
    h_beta_os_to_oe_exp = rep(0.2, 10), # 子女自身SNP
    h_beta_fs_to_oe_exp = rep(0.1, 10), # 父亲SNP (遗传叠加)
    h_beta_ms_to_oe_exp = rep(0.1, 10), # 母亲SNP (遗传叠加)
    # --- 结局(Outcome)的效应系数 ---
    beta_os_to_oe_out = c(rep(0, 3), rep(0, 7)), # 水平多效性
    beta_fs_to_oe_out = c(rep(0.2, 3), rep(0, 7)),
    beta_ms_to_oe_out = c(rep(0.2, 3), rep(0, 7)),
    sigma_confounding_out = 0.1, # 混杂U对结局的方差
    sigma_correlation_out = 0.1, # 共享环境C对结局的方差
    # --- 直接设定的参数 ---
    beta_exp_to_out = 0, # 因果效应
    sigma_lon_sq = 1, # 暴露的独立残差方差 (基准)
    sigma_psi_sq = 1, # 结局的独立残差方差 (基准)
    # --- 模拟流程控制参数 ---
    assortative_mating_strength = 500, p = 1, q = 1
  )
  a <- test_1$results
  b <- calculate_summary_stats(test_1$results, true_value = 0)

  print_summary_stats(b)
  df_long <- tidyr::pivot_longer(
    a,
    cols = c(a_z, b_z),
    names_to = "series",
    values_to = "value"
  )

  # 去除 NA 后画箱线图
  ggplot(na.omit(df_long), aes(x = series, y = value)) +
    geom_boxplot(outlier.alpha = 0.5) +
    labs(x = NULL, y = "值", title = "a_z vs b_z 箱线图") +
    theme_bw()


  df_long <- tidyr::pivot_longer(
    a,
    cols = c(a_theta_se, b_theta_se),
    names_to = "series",
    values_to = "value"
  )

  # 去除 NA 后画箱线图
  ggplot(na.omit(df_long), aes(x = series, y = value)) +
    geom_boxplot(outlier.alpha = 0.5) +
    labs(x = NULL, y = "值", title = "a_z vs b_z 箱线图") +
    theme_bw()


}


# %% 生成参数组合的函数

preprocess_varying_params <- function(varying_params) {
  processed_varying_params <- list()

  for (param_name in names(varying_params)) {
    param_values <- varying_params[[param_name]]

    if (is.list(param_values)) {
      # 如果已经是列表，直接使用（用于向量参数）
      processed_varying_params[[param_name]] <- param_values
    } else {
      # 对于标量参数，保持为向量
      processed_varying_params[[param_name]] <- param_values
    }
  }

  return(processed_varying_params)
}

# 📊 打印诊断信息
print_diagnostic_info <- function(base_params, processed_varying_params) {
  cat("=== 参数组合生成诊断 ===\n")
  cat("基础参数:", paste(names(base_params), collapse = ", "), "\n")
  cat("变化参数:\n")
  for (name in names(processed_varying_params)) {
    values <- processed_varying_params[[name]]
    if (is.list(values)) {
      cat(sprintf("  %s: 列表格式，%d个向量\n", name, length(values)))
    } else {
      cat(sprintf(
        "  %s: 向量格式，%d个值 = [%s]\n",
        name, length(values), paste(values, collapse = ", ")
      ))
    }
  }
}

# 🎯 参数分类
classify_parameters <- function(processed_varying_params) {
  scalar_params <- list()
  vector_params <- list()

  for (param_name in names(processed_varying_params)) {
    param_values <- processed_varying_params[[param_name]]

    if (is.list(param_values)) {
      # 向量参数：每个列表元素是一个完整的向量值
      vector_params[[param_name]] <- param_values
    } else {
      # 标量参数：每个元素是一个单独的值
      scalar_params[[param_name]] <- param_values
    }
  }

  return(list(scalar_params = scalar_params, vector_params = vector_params))
}

# 📈 生成组合的主控制函数
generate_combinations <- function(base_params, scalar_params, vector_params) {
  if (length(scalar_params) > 0 && length(vector_params) > 0) {
    # 混合模式：既有标量又有向量参数
    combinations <- create_mixed_combinations(base_params, scalar_params, vector_params)
  } else if (length(scalar_params) > 0) {
    # 纯标量模式
    combinations <- create_scalar_combinations(base_params, scalar_params)
  } else {
    # 纯向量模式
    combinations <- create_vector_combinations(base_params, vector_params)
  }

  return(combinations)
}

# 🔍 应用约束条件
apply_constraints <- function(combinations, constraints, scalar_params, vector_params) {
  cat("=== 应用约束条件 ===\n")
  original_count <- length(combinations)

  # 处理相等组约束
  if (!is.null(constraints$equal_groups)) {
    combinations <- apply_equal_groups_constraint(
      combinations, constraints$equal_groups,
      scalar_params, vector_params
    )
    cat(sprintf("相等组约束后: %d -> %d 个组合\n", original_count, length(combinations)))
  }

  # 处理自定义过滤器
  if (!is.null(constraints$custom_filter)) {
    combinations <- apply_custom_filter(combinations, constraints$custom_filter)
    cat(sprintf("自定义过滤后: %d -> %d 个组合\n", original_count, length(combinations)))
  }

  # 处理索引约束（新增功能）
  if (!is.null(constraints$index_constraints)) {
    combinations <- apply_index_constraints(
      combinations, constraints$index_constraints,
      scalar_params, vector_params
    )
    cat(sprintf("索引约束后: %d -> %d 个组合\n", original_count, length(combinations)))
  }

  return(combinations)
}

# 🔗 应用相等组约束
apply_equal_groups_constraint <- function(combinations, equal_groups, scalar_params, vector_params) {
  filtered_combinations <- list()

  for (i in seq_along(combinations)) {
    combination <- combinations[[i]]
    keep_combination <- TRUE

    for (group in equal_groups) {
      if (length(group) < 2) next # 至少需要两个参数才能比较

      # 获取组内第一个参数的值作为参考
      reference_param <- group[1]
      if (!reference_param %in% names(combination)) {
        warning(sprintf("参数 '%s' 不存在于组合中", reference_param))
        next
      }

      reference_value <- combination[[reference_param]]

      # 检查组内其他参数是否与参考值相等
      for (j in 2:length(group)) {
        param_name <- group[j]
        if (!param_name %in% names(combination)) {
          warning(sprintf("参数 '%s' 不存在于组合中", param_name))
          keep_combination <- FALSE
          break
        }

        current_value <- combination[[param_name]]

        # 比较值（支持向量比较）
        if (!identical(reference_value, current_value)) {
          keep_combination <- FALSE
          break
        }
      }

      if (!keep_combination) break
    }

    if (keep_combination) {
      filtered_combinations[[length(filtered_combinations) + 1]] <- combination
    }
  }

  return(filtered_combinations)
}

# 🎛️ 应用索引约束（新功能）
apply_index_constraints <- function(combinations, index_constraints, scalar_params, vector_params) {
  # index_constraints 格式示例:
  # list(
  #   list(params = c("beta_fs_to_oe_exp", "beta_ms_to_oe_exp"),
  #        condition = "same_index"),  # 使用相同索引
  #   list(params = c("param1", "param2"),
  #        condition = function(idx1, idx2) idx1 + idx2 <= 5)  # 自定义索引关系
  # )

  if (length(vector_params) == 0) {
    warning("没有向量参数，索引约束无效")
    return(combinations)
  }

  filtered_combinations <- list()

  for (combination in combinations) {
    keep_combination <- TRUE

    for (constraint in index_constraints) {
      constraint_params <- constraint$params
      condition <- constraint$condition

      # 检查所有约束参数是否存在
      if (!all(constraint_params %in% names(vector_params))) {
        warning("索引约束中包含非向量参数，跳过此约束")
        next
      }

      # 获取每个参数在原始列表中的索引
      param_indices <- sapply(constraint_params, function(param_name) {
        original_list <- vector_params[[param_name]]
        current_value <- combination[[param_name]]

        # 查找当前值在原始列表中的索引
        for (idx in seq_along(original_list)) {
          if (identical(original_list[[idx]], current_value)) {
            return(idx)
          }
        }
        return(NA)
      })

      # 检查是否找到了所有索引
      if (any(is.na(param_indices))) {
        keep_combination <- FALSE
        break
      }

      # 应用条件检查
      if (is.character(condition) && condition == "same_index") {
        # 检查所有参数是否使用相同索引
        if (length(unique(param_indices)) > 1) {
          keep_combination <- FALSE
          break
        }
      } else if (is.function(condition)) {
        # 自定义条件函数
        if (!do.call(condition, as.list(param_indices))) {
          keep_combination <- FALSE
          break
        }
      }
    }

    if (keep_combination) {
      filtered_combinations[[length(filtered_combinations) + 1]] <- combination
    }
  }

  return(filtered_combinations)
}

# 🎨 应用自定义过滤器
apply_custom_filter <- function(combinations, custom_filter) {
  if (!is.function(custom_filter)) {
    warning("custom_filter 必须是一个函数")
    return(combinations)
  }

  filtered_combinations <- list()

  for (combination in combinations) {
    if (custom_filter(combination)) {
      filtered_combinations[[length(filtered_combinations) + 1]] <- combination
    }
  }

  return(filtered_combinations)
}

# 🔧 辅助函数：处理纯标量参数组合
create_scalar_combinations <- function(base_params, scalar_params) {
  param_grid <- do.call(expand.grid, c(scalar_params, stringsAsFactors = FALSE))

  combinations <- list()
  for (i in 1:nrow(param_grid)) {
    combination <- base_params

    for (param_name in names(scalar_params)) {
      combination[[param_name]] <- param_grid[i, param_name]
    }

    combinations[[i]] <- combination
  }

  return(combinations)
}

# 🔧 辅助函数：处理纯向量参数组合
create_vector_combinations <- function(base_params, vector_params) {
  param_lengths <- sapply(vector_params, length)
  total_combinations <- prod(param_lengths)

  combinations <- list()

  for (i in 1:total_combinations) {
    combination <- base_params

    remaining <- i - 1

    for (param_name in names(vector_params)) {
      param_length <- length(vector_params[[param_name]])
      param_index <- (remaining %% param_length) + 1
      remaining <- remaining %/% param_length

      combination[[param_name]] <- vector_params[[param_name]][[param_index]]
    }

    combinations[[i]] <- combination
  }

  return(combinations)
}

# 🔧 辅助函数：处理混合参数组合
create_mixed_combinations <- function(base_params, scalar_params, vector_params) {
  scalar_grid <- do.call(expand.grid, c(scalar_params, stringsAsFactors = FALSE))

  vector_lengths <- sapply(vector_params, length)
  vector_combinations <- prod(vector_lengths)

  total_combinations <- nrow(scalar_grid) * vector_combinations

  combinations <- list()
  combo_index <- 1

  for (scalar_i in 1:nrow(scalar_grid)) {
    for (vector_i in 1:vector_combinations) {
      combination <- base_params

      for (param_name in names(scalar_params)) {
        combination[[param_name]] <- scalar_grid[scalar_i, param_name]
      }

      remaining <- vector_i - 1
      for (param_name in names(vector_params)) {
        param_length <- length(vector_params[[param_name]])
        param_index <- (remaining %% param_length) + 1
        remaining <- remaining %/% param_length

        combination[[param_name]] <- vector_params[[param_name]][[param_index]]
      }

      combinations[[combo_index]] <- combination
      combo_index <- combo_index + 1
    }
  }

  return(combinations)
}

# %% 使用示例和测试

# 示例1: 基础使用（无约束）
test_basic <- function() {
  cat("=== 示例1: 基础使用 ===\n")

  base_params <- list(
    n_simulations = 10,
    script_path = "统计模拟/MR 模拟（单次）.R"
  )

  varying_params <- list(
    beta_exp_to_out = c(-0.15, 0, 0.15),
    n = c(1000, 2000),
    beta_os_to_oe_out = list(
      c(rep(0, 3), rep(0, 7)),
      c(rep(0.1, 3), rep(0, 7))
    )
  )

  combinations <- create_param_combinations(base_params, varying_params)
  cat(sprintf("生成了 %d 个组合\n\n", length(combinations)))

  return(combinations)
}

# 示例2: 使用相等组约束
test_equal_groups <- function() {
  cat("=== 示例2: 相等组约束 ===\n")

  base_params <- list(
    n_simulations = 10,
    script_path = "统计模拟/MR 模拟（单次）.R"
  )

  varying_params <- list(
    beta_exp_to_out = c(-0.15, 0, 0.15),
    beta_fs_to_oe_exp = list(
      rep(0, 10),
      rep(0.07, 10)
    ),
    beta_ms_to_oe_exp = list(
      rep(0, 10),
      rep(0.07, 10)
    )
  )

  # 约束：beta_fs_to_oe_exp 和 beta_ms_to_oe_exp 必须相等
  constraints <- list(
    equal_groups = list(
      c("beta_fs_to_oe_exp", "beta_ms_to_oe_exp")
    )
  )

  combinations <- create_param_combinations(base_params, varying_params, constraints)
  cat(sprintf("应用约束后生成了 %d 个组合\n\n", length(combinations)))

  return(combinations)
}

# 示例3: 使用索引约束
test_index_constraints <- function() {
  cat("=== 示例3: 索引约束 ===\n")

  base_params <- list(
    n_simulations = 10,
    script_path = "统计模拟/MR 模拟（单次）.R"
  )

  varying_params <- list(
    beta_exp_to_out = c(-0.15, 0, 0.15),
    beta_fs_to_oe_exp = list(
      rep(0, 10), # 索引1
      rep(0.07, 10) # 索引2
    ),
    beta_ms_to_oe_exp = list(
      rep(0, 10), # 索引1
      rep(0.05, 10) # 索引2
    ),
    beta_os_to_oe_out = list(
      c(rep(0, 3), rep(0, 7)), # 索引1
      c(rep(0.1, 3), rep(0, 7)) # 索引2
    )
  )

  # 约束：beta_fs_to_oe_exp 和 beta_ms_to_oe_exp 必须使用相同索引
  constraints <- list(
    index_constraints = list(
      list(
        params = c("beta_fs_to_oe_exp", "beta_ms_to_oe_exp"),
        condition = "same_index"
      )
    )
  )

  combinations <- create_param_combinations(base_params, varying_params, constraints)
  cat(sprintf("应用索引约束后生成了 %d 个组合\n\n", length(combinations)))

  return(combinations)
}

# 示例4: 使用自定义过滤器
test_custom_filter <- function() {
  cat("=== 示例4: 自定义过滤器 ===\n")

  base_params <- list(
    n_simulations = 10,
    script_path = "统计模拟/MR 模拟（单次）.R"
  )

  varying_params <- list(
    beta_exp_to_out = c(-0.15, -0.1, 0, 0.1, 0.15),
    n = c(1000, 2000, 3000),
    assortative_mating_strength = c(0, 1000)
  )

  # 自定义过滤器：只保留 |beta_exp_to_out| >= 0.1 或 n >= 2000 的组合
  constraints <- list(
    custom_filter = function(combination) {
      abs(combination$beta_exp_to_out) >= 0.1 || combination$n >= 2000
    }
  )

  combinations <- create_param_combinations(base_params, varying_params, constraints)
  cat(sprintf("应用自定义过滤器后生成了 %d 个组合\n\n", length(combinations)))

  return(combinations)
}

# 运行所有示例
run_all_examples <- function() {
  cat("开始运行所有示例...\n\n")

  basic_result <- test_basic()
  equal_groups_result <- test_equal_groups()
  index_constraints_result <- test_index_constraints()
  custom_filter_result <- test_custom_filter()

  cat("所有示例运行完成！\n")

  return(list(
    basic = basic_result,
    equal_groups = equal_groups_result,
    index_constraints = index_constraints_result,
    custom_filter = custom_filter_result
  ))
}

# %% 构造参数
if (FALSE) {
  # === 批量模拟使用示例 ===


  # ==================== 使用示例 ====================
  #  主模拟1（snps 为 10）
  # 你的基础参数
  base_params <- list(
    n_simulations = 1000,
    script_path = "统计模拟/MR 模拟（单次）.R",
    n_cores = NULL,
    n = 1000, seed = NULL, maf = 0.3,
    # --- 暴露(Exposure)的效应系数 ---
    beta_os_to_oe_exp = rep(0.15, 10), # 子女自身SNP
    beta_fs_to_oe_exp = rep(0.07, 10), # 父亲SNP (遗传叠加)
    beta_ms_to_oe_exp = rep(0.07, 10), # 母亲SNP (遗传叠加)
    sigma_confounding_exp = 0.1, # 混杂U的方差
    sigma_correlation_exp = 0.1, # 共享环境C的方差
    # --- 暴露(Exposure)的效应系数（异质性） ---
    h_beta_os_to_oe_exp = rep(0.15, 10), # 子女自身SNP
    h_beta_fs_to_oe_exp = rep(0.07, 10), # 父亲SNP (遗传叠加)
    h_beta_ms_to_oe_exp = rep(0.07, 10), # 母亲SNP (遗传叠加)
    # --- 结局(Outcome)的效应系数 ---
    beta_os_to_oe_out = c(rep(0, 3), rep(0, 7)), # 水平多效性
    beta_fs_to_oe_out = c(rep(0, 3), rep(0, 7)),
    beta_ms_to_oe_out = c(rep(0, 3), rep(0, 7)),
    sigma_confounding_out = 0.1, # 混杂U对结局的方差
    sigma_correlation_out = 0.1, # 共享环境C对结局的方差
    # --- 直接设定的参数 ---
    beta_exp_to_out = 0.15, # 因果效应
    sigma_lon_sq = 1, # 暴露的独立残差方差 (基准)
    sigma_psi_sq = 1, # 结局的独立残差方差 (基准)
    # --- 模拟流程控制参数 ---
    assortative_mating_strength = 1000
  )


  # 示例1: 混合标量和向量参数
  varying_params_example1 <- list(
    # 标量参数
    beta_exp_to_out = c(-0.15, -0.1, -0.05, 0, 0.05, 0.1, 0.15),
    n = c(1000, 2000, 3000),

    # 向量参数 - 直接提供不同的向量
    beta_os_to_oe_out = list(
      c(rep(0, 3), rep(0, 7)),
      c(rep(0.1, 3), rep(0, 7))
    ),
    beta_fs_to_oe_out = list(
      c(rep(0, 3), rep(0, 7)),
      c(rep(0.1, 3), rep(0, 7))
    ),
    beta_ms_to_oe_out = list(
      c(rep(0, 3), rep(0, 7)),
      c(rep(0.1, 3), rep(0, 7))
    ),
    assortative_mating_strength = c(0, 1000),
    beta_fs_to_oe_exp = list(
      rep(0, 10), # 基础值
      rep(0.07, 10)
    ), # 父亲SNP (遗传叠加)
    beta_ms_to_oe_exp = list(
      rep(0, 10), # 基础值
      rep(0.07, 10)
    ), # 母亲SNP (遗传叠加)
    h_beta_fs_to_oe_exp = list(
      rep(0, 10), # 基础值
      rep(0.07, 10)
    ), # 父亲SNP (遗传叠加)
    h_beta_ms_to_oe_exp = list(
      rep(0, 10), # 基础值
      rep(0.07, 10)
    ) # 母亲SNP (遗传叠加)
  )
  constraints <- list(
    equal_groups =
      list(
        c("beta_fs_to_oe_exp", "h_beta_fs_to_oe_exp"),
        c("beta_ms_to_oe_exp", "h_beta_ms_to_oe_exp"),
        c("beta_os_to_oe_exp", "h_beta_os_to_oe_exp"),
        c("beta_fs_to_oe_out", "beta_ms_to_oe_exp")
      )
  )
  test <- create_param_combinations(
    base_params,
    varying_params_example1, constraints
  )


  # test 组合
  varying_params_example2 <- list(
    # 标量参数
    n = c(1000, 2000, 4000)
  )
  test2 <- create_param_combinations(base_params, varying_params_example2)
  test[[1]]
  test2
}

# %% 运行

if (FALSE) {
  # === 运行批量模拟 ===

  # 选择要使用的参数组合（这里用手动创建的3个组合作为示例）
  results <- batch_simulation_controller(
    param_combinations_list = param_combinations_manual,
    script_path = "统计模拟/MR 模拟（单次）.R",
    save_individual = TRUE, # 保存每个组合的单独结果
    save_combined = TRUE, # 保存合并的结果
    progress_interval = 1, # 每个组合都显示进度
    timestamp = TRUE, # 添加时间戳
    verbose = TRUE # 显示详细信息
  )
}

# %% Linux-only minimal parallel runner (fork-based)
# 仅适用于 Linux/macOS（支持 fork）。最小业务逻辑版本。
run_parallel_simulation <- function(n_simulations,
                                    n_cores = NULL,
                                    seed = NULL,
                                    ...) {
  if (.Platform$OS.type != "unix" || !isTRUE(capabilities("fork"))) {
    stop("This simplified runner only supports Linux/macOS with fork().")
  }
  if (is.null(n_cores)) {
    n_cores <- max(1L, parallel::detectCores() - 1L)
  }

  # 将数学库线程固定为1，避免与多进程竞争
  Sys.setenv(OMP_NUM_THREADS = "1",
             MKL_NUM_THREADS = "1",
             OPENBLAS_NUM_THREADS = "1",
             VECLIB_MAXIMUM_THREADS = "1")

  # 设置可复现随机数流
  if (!is.null(seed)) {
    set.seed(seed, kind = "L'Ecuyer-CMRG")
  }

  # 收集单次模拟参数，并丢弃与业务无关的元参数
  args_base <- list(...)
  drop <- c("script_path", "backend", "n_cores", "n_simulations")
  if (length(args_base) && !is.null(names(args_base))) {
    args_base <- args_base[setdiff(names(args_base), drop)]
  }

  run_one <- function(i) {
    fa <- args_base
    if (!("seed" %in% names(fa))) {
      fa$seed <- i
    }
    if (!is.null(seed)) {
      # 每个子任务独立随机流
      set.seed(seed + i, kind = "L'Ecuyer-CMRG")
    }
    tryCatch({
      res <- do.call(triplet_family_simulation_once_robust, fa)
      list(success = TRUE, result = res)
    }, error = function(e) {
      list(success = FALSE, error = paste0("模拟 #", i, " 失败: ", conditionMessage(e)))
    })
  }

  t0 <- Sys.time()
  lst <- parallel::mclapply(seq_len(n_simulations), run_one,
                            mc.cores = n_cores,
                            mc.preschedule = TRUE)
  t1 <- Sys.time()

  ok <- vapply(lst, function(x) isTRUE(x$success), logical(1))
  successes <- lst[ok]
  failures <- lst[!ok]

  if (!any(ok)) {
    return(list(results = tibble::tibble(),
                errors = lapply(failures, `[[`, "error"),
                elapsed_seconds = as.numeric(t1 - t0)))
  }

  # 将 list-of-named-lists 合并为 tibble
  res_list <- lapply(successes, `[[`, "result")
  # 替换 NULL/length-0 为 NA，保证列齐整
  res_list <- lapply(res_list, function(x) {
    lapply(x, function(v) if (is.null(v) || length(v) == 0) NA_real_ else as.numeric(v))
  })

  if (requireNamespace("data.table", quietly = TRUE)) {
    dt <- data.table::rbindlist(res_list, use.names = TRUE, fill = TRUE)
    tb <- tibble::as_tibble(dt)
  } else {
    keys <- unique(unlist(lapply(res_list, names)))
    rows <- lapply(res_list, function(x) {
      v <- setNames(rep(NA_real_, length(keys)), keys)
      for (nm in names(x)) v[[nm]] <- x[[nm]]
      as.list(v)
    })
    tb <- tibble::as_tibble(do.call(rbind, rows))
  }

  tb <- tibble::add_column(tb, simulation_id = which(ok), .before = 1)
  list(results = tb,
       errors = lapply(failures, `[[`, "error"),
       elapsed_seconds = as.numeric(t1 - t0))
}