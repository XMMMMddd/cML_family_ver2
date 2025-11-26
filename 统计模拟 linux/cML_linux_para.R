# 若缺包，先装一次：
library(future)
library(future.apply)
source("统计模拟/MR 模拟（单次）.R")
## 2) 更“硬”的线程限幅（有些 BLAS/OMP 更吃这一套）
if (requireNamespace("RhpcBLASctl", quietly = TRUE)) {
  RhpcBLASctl::blas_set_num_threads(1)
  RhpcBLASctl::omp_set_num_threads(1)
}
Sys.setenv(OMP_NUM_THREADS = "1", MKL_NUM_THREADS = "1", OPENBLAS_NUM_THREADS = "1")
# Linux-only 多核重复模拟（默认 1000 次）
run_triplet_linux_preload <- function(
  sim_function_name,                   # 例如 "triplet_family_simulation_once_robust"
  preload_scripts = NULL,            # 字符向量：要 source 的脚本路径们
  n_rep = 1000,
  n_cores = NULL,
  seed = NULL,
  sim_args = list(),          # 传给单次函数的其它参数
  rep_index_arg = NULL,            # 可选：把 i 注入到该参数
  batch_size = NULL,            # 分批以控内存；NULL = 一次跑完
  save_batches = FALSE,
  output_dir = "triplet_batches",
  file_prefix = "triplet",
  compress_rds = TRUE,
  verbose = TRUE,
  mc_preschedule = TRUE
) {
  if (Sys.info()[["sysname"]] != "Linux") stop("仅支持 Linux（fork）。")
  if (!is.character(sim_function_name) ||
    length(sim_function_name) != 1L ||
    !nzchar(sim_function_name)) {
    stop("sim_function_name 必须是非空字符串。")
  }

  # 1) 预加载脚本到独立环境，避免污染/被污染
  pre_env <- new.env(parent = globalenv())
  if (!is.null(preload_scripts)) {
    for (f in preload_scripts) {
      if (!file.exists(f)) stop("找不到脚本文件：", f)
      ok <- FALSE
      # 优先 UTF-8；失败则退回默认编码
      try({ sys.source(f, envir = pre_env, keep.source = TRUE, encoding = "UTF-8"); ok <- TRUE }, silent = TRUE)
      if (!ok) sys.source(f, envir = pre_env, keep.source = TRUE)
    }
  }

  # 2) 取到函数
  if (!exists(sim_function_name, envir = pre_env, inherits = TRUE)) {
    if (!exists(sim_function_name, envir = globalenv(), inherits = TRUE)) {
      stop("在 pre_env 或 globalenv() 中都找不到函数：", sim_function_name,
           "\n请检查脚本是否正确 source 或函数名是否拼写正确。")
    }
    sim_fun <- get(sim_function_name, envir = globalenv(), inherits = TRUE)
  } else {
    sim_fun <- get(sim_function_name, envir = pre_env, inherits = TRUE)
  }
  if (!is.function(sim_fun)) stop("对象存在但不是函数：", sim_function_name)

  # 3) 并行参数
  if (is.null(n_cores)) n_cores <- parallel::detectCores()
  n_cores <- max(1L, as.integer(n_cores))
  if (!is.null(seed)) set.seed(seed)
  idx <- seq_len(n_rep)

  # 4) 分批切片
  if (is.null(batch_size)) batch_size <- length(idx)
  batch_size <- max(1L, as.integer(batch_size))
  n_batches <- ceiling(length(idx) / batch_size)
  batches <- split(idx, ceiling(seq_along(idx) / batch_size))

  if (save_batches && !dir.exists(output_dir)) {
    dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
  }

  # 5) 运行
  res <- vector("list", n_rep)
  for (b in seq_along(batches)) {
    ids <- batches[[b]]
    ans <- parallel::mclapply(
      X = ids,
      FUN = function(i) {
        args_i <- sim_args
        if (!is.null(rep_index_arg) && nzchar(rep_index_arg)) args_i[[rep_index_arg]] <- i
        tryCatch(do.call(sim_fun, args_i),
                 error = function(e) list(.error = conditionMessage(e), .rep = i))
      },
      mc.cores = min(n_cores, length(ids)),
      mc.preschedule = mc_preschedule,
      mc.set.seed = TRUE,
      mc.cleanup = TRUE
    )
    res[ids] <- ans

    if (save_batches) {
      fn <- file.path(output_dir, sprintf("%s_batch_%03d_of_%03d.rds", file_prefix, b, n_batches))
      saveRDS(ans, fn, compress = compress_rds)
    }
    if (verbose) {
      cat(sprintf("[Batch %d/%d] reps %d..%d done | cores=%d | cum=%d/%d\n",
                  b, n_batches, min(ids), max(ids), min(n_cores, length(ids)), max(ids), n_rep))
      flush.console()
    }
  }
  res
}

## ========== 超稳健串行+小批次并行混合版本 ==========

# 预加载设置
set_triplet_preload <- function(sim_function_name, preload_scripts = character(), rep_index_arg = NULL) {
  stopifnot(is.character(sim_function_name), length(sim_function_name) == 1L, nzchar(sim_function_name))
  options(
    triplet.sim_function_name = sim_function_name,
    triplet.preload_scripts = as.character(preload_scripts),
    triplet.rep_index_arg = rep_index_arg
  )
  invisible(TRUE)
}

# 简化哈希（避免复杂对象序列化）
simple_param_hash <- function(params) {
  # 检查参数是否为列表且有名称
  if (!is.list(params) || is.null(names(params))) {
    stop("参数必须是一个命名的列表 (a named list)。")
  }

  # 1. 获取所有参数的名称
  param_names <- names(params)

  # 2. 按字母顺序对名称进行排序
  sorted_names <- sort(param_names)

  # 3. 按照排序后的名称顺序，重新组织参数列表
  #    这是实现“顺序无关”的关键一步，我们创建了一个“标准形式”
  canonical_params <- params[sorted_names]

  # 4. 对这个“标准形式”的列表进行哈希计算
  #    digest::digest 可以非常稳定地处理复杂的R对象
  hash_value <- digest::digest(canonical_params, algo = "md5")

  # 返回一个固定长度的哈希字符串
  return(substr(hash_value, 1, 12))
}

# 极其保守的文件操作
ultra_safe_save <- function(obj, path, max_retries = 5) {
  for (attempt in 1:max_retries) {
    temp_path <- paste0(path, ".saving.", Sys.getpid(), ".", attempt)

    success <- tryCatch({
      # 先保存到临时文件
      saveRDS(obj, temp_path, compress = TRUE)

      # 验证文件完整性
      test_obj <- readRDS(temp_path)
      if (is.null(test_obj)) stop("保存的文件为空")

      # 原子性重命名
      if (file.rename(temp_path, path)) {
        return(TRUE)
      } else {
        unlink(temp_path, force = TRUE)
        stop("文件重命名失败")
      }
    }, error = function(e) {
      if (file.exists(temp_path)) unlink(temp_path, force = TRUE)
      if (attempt == max_retries) {
        stop("最终保存失败: ", e$message)
      }
      Sys.sleep(0.2 * attempt)  # 递增等待
      return(FALSE)
    })

    if (success) return(TRUE)
  }
  FALSE
}

ultra_safe_read <- function(path) {
  if (!file.exists(path) || file.size(path) == 0) return(NULL)

  tryCatch({
    obj <- readRDS(path)
    if (is.null(obj)) return(NULL)
    obj
  }, error = function(e) {
    warning("文件读取失败，可能已损坏: ", basename(path))
    NULL
  })
}

# 单个小批次执行器（最大限度避免内存问题）
run_small_batch <- function(sim_function_name, preload_scripts, sim_args,
                            batch_size, rep_index_arg = NULL, max_cores = 2) {

  # 外层并行的 worker 数；留 1 核给系统
  workers <- max(1, min(max_cores, parallel::detectCores() - 1))

  # 把 batch 切成若干子批，尽量让每个 worker 干一份
  # 子批大小：尽量均匀，也可以根据任务重/轻调整
  shard <- ceiling(batch_size / workers)
  splits <- split(seq_len(batch_size), ceiling(seq_along(seq_len(batch_size)) / shard))

  # 为了可复现/避免种子冲突，生成一个批次基准种子
  batch_seed <- sample.int(.Machine$integer.max, 1)

  # 确保依赖包
  if (!requireNamespace("future", quietly = TRUE) ||
    !requireNamespace("future.apply", quietly = TRUE)) {
    stop("需要 {future} 和 {future.apply} 包，请先安装：install.packages(c('future','future.apply'))")
  }

  old_plan <- future::plan()  # 备份调度器
  on.exit({
    # 清理 worker，恢复原计划
    try(future::plan(old_plan, .cleanup = TRUE), silent = TRUE)
    gc()
  }, add = TRUE)

  # 使用稳妥的 socket 进程（多 session）
  future::plan(future::multisession, workers = workers)

  # 每个 worker 跑一个“子批”（单进程、单线程）
  parts <- future.apply::future_lapply(
    X = seq_along(splits),
    FUN = function(k) {
      # —— 工作进程内：把线程数锁定为 1，避免 BLAS/OMP 过度并行 ——
      old_env <- Sys.getenv(c("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS"))
      on.exit({
        # 恢复环境变量
        if (nzchar(old_env[["OMP_NUM_THREADS"]])) Sys.setenv(OMP_NUM_THREADS = old_env[["OMP_NUM_THREADS"]]) else Sys.unsetenv("OMP_NUM_THREADS")
        if (nzchar(old_env[["MKL_NUM_THREADS"]])) Sys.setenv(MKL_NUM_THREADS = old_env[["MKL_NUM_THREADS"]]) else Sys.unsetenv("MKL_NUM_THREADS")
        if (nzchar(old_env[["OPENBLAS_NUM_THREADS"]])) Sys.setenv(OPENBLAS_NUM_THREADS = old_env[["OPENBLAS_NUM_THREADS"]]) else Sys.unsetenv("OPENBLAS_NUM_THREADS")
        gc()
      }, add = TRUE)

      Sys.setenv(OMP_NUM_THREADS = "1",
                 MKL_NUM_THREADS = "1",
                 OPENBLAS_NUM_THREADS = "1")

      # 给这个子批一个确定的种子，避免不同 worker 撞种子
      sub_seed <- (batch_seed + k) %% .Machine$integer.max
      if (sub_seed == 0L) sub_seed <- 1L

      idx <- splits[[k]]
      sub_n <- length(idx)

      # 在 worker 内把这段子批“顺序”跑完（n_cores = 1）
      # 这样就不会在 worker 里再开 fork/线程，最稳
      res <- tryCatch({
        run_triplet_linux_preload(
          sim_function_name = sim_function_name,
          preload_scripts = preload_scripts,
          n_rep = sub_n,
          n_cores = 1,                  # 关键！worker 内部单核
          seed = sub_seed,
          sim_args = sim_args,
          rep_index_arg = rep_index_arg,
          batch_size = min(sub_n, 20),     # 子批内部再细分可保守一点
          save_batches = FALSE,
          verbose = FALSE
        )
      }, error = function(e) {
        # 整个子批失败，返回等长的错误占位，主进程会写入并继续
        lapply(seq_len(sub_n), function(i) {
          list(.error = paste0("worker sub-batch failed: ", conditionMessage(e)),
               .time = Sys.time(),
               .batch_failed = TRUE)
        })
      })

      # 兜底：保证长度匹配
      if (length(res) != sub_n) {
        res <- c(res, vector("list", sub_n - length(res)))
        res[(length(res) - sub_n + 1):length(res)] <- lapply(seq_len(sub_n), function(i) {
          list(.error = "length mismatch in sub-batch",
               .time = Sys.time(),
               .batch_failed = TRUE)
        })
      }

      res
    },
    future.seed = TRUE # 让 futures 本身也有可复现的 RNG
  )

  # 拼回完整的 batch 结果（按 splits 的顺序依次拼接）
  unlist(parts, recursive = FALSE, use.names = FALSE)
}


# 主控函数 - 超稳健版本
run_parallel_simulations_v2 <- function(
  param_list,
  n_replications,
  output_dir = "sim_results",
  file_prefix = "",
  mini_batch_size = 10,     # 每次处理的缺失位置数
  max_cores_per_batch = 2,  # 每个批次的 worker 数（外层并行度）
  save_frequency = 5,       # 累计新增多少结果后落盘
  checkpoint_frequency = 50, # 多少新增结果后做一次额外清理
  memory_limit_mb = 4000
) {
  # 输入验证
  stopifnot(
    is.list(param_list), length(param_list) > 0,
    is.numeric(n_replications), n_replications >= 1,
    is.character(output_dir)
  )

  if (Sys.info()[["sysname"]] != "Linux") {
    stop("仅支持Linux系统")
  }

  # 检查预设置
  sim_func <- getOption("triplet.sim_function_name")
  preload <- getOption("triplet.preload_scripts")
  rep_arg <- getOption("triplet.rep_index_arg")
  if (is.null(sim_func) || is.null(preload)) {
    stop("请先调用 set_triplet_preload()")
  }

  # 目录
  if (!dir.exists(output_dir)) {
    dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
  }

  # 文件名
  make_filepath <- function(hash) {
    prefix_part <- if (nzchar(file_prefix)) paste0(file_prefix, "_") else ""
    file.path(output_dir, sprintf("%sparam_%s.rds", prefix_part, hash))
  }

  # 预计算哈希
  cat("生成参数哈希...\n")
  hashes <- vapply(param_list, simple_param_hash, character(1))
  # 对应的文件路径（最终将返回这个）
  file_paths <- vapply(hashes, make_filepath, character(1))
  names(file_paths) <- hashes

  # 扫描现有进度
  cat("扫描现有结果...\n")
  total_missing <- 0L
  combo_info <- vector("list", length(param_list))

  for (i in seq_along(param_list)) {
    current_hash <- hashes[i]
    filepath <- file_paths[i]
    existing <- ultra_safe_read(filepath)

    if (is.null(existing) || !is.list(existing$results)) {
      missing_count <- n_replications
      existing_results <- vector("list", n_replications)
    } else {
      results <- existing$results
      if (length(results) < n_replications) {
        results <- c(results, vector("list", n_replications - length(results)))
      }
      existing_results <- results[1:n_replications]

      missing_mask <- vapply(existing_results, function(x) {
        is.null(x) || (is.list(x) && (!is.null(x$.error) || !is.null(x$.batch_failed)))
      }, logical(1))

      missing_count <- sum(missing_mask)
    }

    combo_info[[i]] <- list(
      missing = missing_count,
      filepath = filepath,
      existing = existing_results
    )
    total_missing <- total_missing + missing_count
  }

  cat(sprintf("需要计算: %d 个重复 (总共 %d 组合)\n", total_missing, length(param_list)))
  if (total_missing == 0) {
    cat("所有计算已完成\n")
    return(file_paths)  # ← 改为返回文件路径
  }

  # 主循环
  start_time <- Sys.time()
  global_completed <- 0L

  for (combo_idx in seq_along(param_list)) {
    info <- combo_info[[combo_idx]]
    if (info$missing == 0) {
      cat(sprintf("[%05d] 已完成，跳过\n", combo_idx))
      next
    }

    cat(sprintf("[%05d] 开始处理，缺少 %d/%d 个重复\n",
                combo_idx, info$missing, n_replications))

    current_results <- info$existing
    params <- param_list[[combo_idx]]

    need_calc <- which(vapply(current_results, function(x) {
      is.null(x) || (is.list(x) && (!is.null(x$.error) || !is.null(x$.batch_failed)))
    }, logical(1)))

    combo_completed <- sum(!vapply(current_results, is.null, logical(1)) &
                             vapply(current_results, function(x) is.null(x$.error) && is.null(x$.batch_failed), logical(1)))
    last_save_count <- combo_completed

    # 一直处理到该组合完成
    while (length(need_calc) > 0) {
      current_batch_indices <- head(need_calc, mini_batch_size)
      batch_size <- length(current_batch_indices)

      cat(sprintf("  批次: %d 个重复 (位置 %d-%d)...",
                  batch_size, min(current_batch_indices), max(current_batch_indices)))

      # 简单内存检查
      if (combo_completed %% 20 == 0 && combo_completed > 0) {
        gc()
        mem_objects <- sum(vapply(ls(envir = .GlobalEnv), function(x) {
          tryCatch(object.size(get(x, envir = .GlobalEnv)), error = function(e) 0)
        }, numeric(1)))
        if (mem_objects > memory_limit_mb * 1024^2) {
          cat(" [内存清理]")
          gc(); Sys.sleep(0.5)
        }
      }

      batch_start <- Sys.time()

      # —— 稳并行小批执行：外层 futures，worker 内单核 ——
      batch_results <- run_small_batch(
        sim_function_name = sim_func,
        preload_scripts = preload,
        sim_args = params,
        batch_size = batch_size,
        rep_index_arg = rep_arg,
        max_cores = max_cores_per_batch
      )

      batch_time <- as.numeric(difftime(Sys.time(), batch_start, units = "secs"))

      # 写回结果
      if (length(batch_results) == batch_size) {
        for (j in seq_len(batch_size)) {
          current_results[[current_batch_indices[j]]] <- batch_results[[j]]
        }
        combo_completed <- combo_completed + batch_size
        global_completed <- global_completed + batch_size
      } else {
        warning(sprintf("批次结果数量不匹配: 期望 %d，得到 %d", batch_size, length(batch_results)))
      }

      # 更新待算索引
      need_calc <- setdiff(need_calc, current_batch_indices)

      # 定期保存
      if (combo_completed - last_save_count >= save_frequency || length(need_calc) == 0) {
        state <- list(
          meta = list(
            combo_index = combo_idx,
            params = params,
            params_hash = hashes[combo_idx],
            n_replications = n_replications,
            last_updated = Sys.time(),
            progress = combo_completed
          ),
          results = current_results
        )
        tryCatch({
          ultra_safe_save(state, info$filepath)
          last_save_count <- combo_completed
        }, error = function(e) warning("保存失败: ", e$message))
      }

      # 进度与 ETA
      remaining_global <- total_missing - global_completed
      eta_str <- if (global_completed > 0) {
        elapsed <- as.numeric(difftime(Sys.time(), start_time, units = "secs"))
        rate <- global_completed / elapsed
        eta_secs <- max(0, remaining_global / max(rate, .Machine$double.eps))
        sprintf("%.1f分钟", eta_secs / 60)
      } else "估算中"

      cat(sprintf(" %.1fs | 组合进度: %d/%d | 全局: %d/%d | ETA: %s\n",
                  batch_time, n_replications - length(need_calc), n_replications,
                  global_completed, total_missing, eta_str))

      # 清理
      rm(batch_results)
      if (combo_completed %% checkpoint_frequency == 0) {
        cat("  [检查点清理]")
        gc(); Sys.sleep(0.2)
      }
    }

    cat(sprintf("[%05d] 完成\n", combo_idx))
    rm(current_results, params, state); gc()
  }

  total_elapsed <- as.numeric(difftime(Sys.time(), start_time, units = "hours"))
  cat(sprintf("\n🎉 全部完成！用时: %.2f 小时\n", total_elapsed))
  return(file_paths)  # ← 最终返回文件路径（names 为对应的哈希）
}

# 简化的进度检查函数
check_simulation_progress <- function(output_dir, file_prefix = "") {
  if (!dir.exists(output_dir)) {
    cat("输出目录不存在\n")
    return(invisible(NULL))
  }

  pattern <- if (nzchar(file_prefix)) {
    paste0("^", file_prefix, "_comb_\\d+__.*\\.rds$")
  } else {
    "^comb_\\d+__.*\\.rds$"
  }

  files <- list.files(output_dir, pattern = pattern, full.names = TRUE)

  if (length(files) == 0) {
    cat("未找到结果文件\n")
    return(invisible(NULL))
  }

  cat(sprintf("找到 %d 个结果文件\n", length(files)))

  total_complete <- 0L
  total_error <- 0L

  for (f in files) {
    obj <- ultra_safe_read(f)
    if (!is.null(obj) && is.list(obj$results)) {
      complete <- sum(vapply(obj$results, function(x) {
        !is.null(x) && (is.null(x$.error) && is.null(x$.batch_failed))
      }, logical(1)))

      errors <- sum(vapply(obj$results, function(x) {
        !is.null(x) && (!is.null(x$.error) || !is.null(x$.batch_failed))
      }, logical(1)))

      total_complete <- total_complete + complete
      total_error <- total_error + errors

      cat(sprintf("  %s: %d 完成, %d 错误\n", basename(f), complete, errors))
    }
  }

  cat(sprintf("\n总计: %d 完成, %d 错误\n", total_complete, total_error))
  invisible(list(complete = total_complete, errors = total_error))
}

#' 读取多个 .rds 并将每个文件的“多次模拟结果列表”汇总为一个 data.frame（列名用下划线连接，去重，且将 xxx_p_value 变为 xxx_pvalue）
#'
#' @param file_paths 字符向量：每个 .rds 文件路径
#' @param drop_failed 是否丢弃失败/缺失的重复（默认 TRUE）
#' @param collapse_pairs 命名向量：需要进一步收缩的片段映射（默认把 "p_value" -> "pvalue"）
#' @return 命名列表：每个元素是一个 data.frame（对应一个文件）
summarize_sim_rds <- function(file_paths, drop_failed = TRUE,
                              collapse_pairs = c("p_value" = "pvalue")) {
  stopifnot(is.character(file_paths), length(file_paths) >= 1)

  ## ---------- 内部工具 ----------
  safe_read <- function(path) {
    if (exists("ultra_safe_read", mode = "function")) {
      return(tryCatch(ultra_safe_read(path), error = function(e) NULL))
    }
    tryCatch(readRDS(path), error = function(e) {
      warning("读取失败: ", path, " - ", conditionMessage(e)); NULL
    })
  }

  # 列名清洗：
  # 1) 保留以 '.' 开头的内部列（如 .ok/.error）
  # 2) 其余把 '.' 统一为 '_'，压缩重复整段（foo_bar_foo_bar -> foo_bar）
  # 3) 移除相邻重复 token（a_a_b -> a_b），清理多余下划线
  # 4) 应用自定义收缩（如 p_value -> pvalue）
  clean_colnames <- function(nms) {

    normalize_one <- function(s) {
      if (startsWith(s, ".")) return(s)                # 保留 .ok/.error
      x <- gsub("\\.", "_", s, perl = TRUE)            # . -> _
      x <- gsub("_+", "_", x, perl = TRUE)             # 连续 _ -> 单个
      x <- sub("^_+", "", x, perl = TRUE)              # 去头尾 _
      x <- sub("_+$", "", x, perl = TRUE)

      # 折叠整段重复：反复将 "A_A"（右边 A 与左边完全相同）合成 "A"
      while (grepl("^(.+)_\\1$", x, perl = TRUE)) {
        x <- sub("^(.+)_\\1$", "\\1", x, perl = TRUE)
      }

      # 按下划线拆分，移除相邻重复 token
      parts <- strsplit(x, "_", perl = TRUE)[[1]]
      parts <- parts[nzchar(parts)]
      if (length(parts) > 1) {
        keep <- c(TRUE, parts[-1] != parts[-length(parts)])
        parts <- parts[keep]
      }
      x <- paste(parts, collapse = "_")

      # 自定义收缩（如 p_value -> pvalue）
      if (length(collapse_pairs)) {
        for (k in names(collapse_pairs)) {
          x <- gsub(k, collapse_pairs[[k]], x, fixed = TRUE)
        }
      }

      x <- gsub("_+", "_", x, perl = TRUE)
      x <- sub("^_+", "", x, perl = TRUE)
      x <- sub("_+$", "", x, perl = TRUE)
      x
    }

    out <- vapply(nms, normalize_one, character(1))
    make.unique(out, sep = "_dup")
  }

  # 将一次模拟结果拍平成“命名标量列表”（每个元素长度为1）
  flatten_one_result <- function(res) {
    if (is.null(res)) return(list(.ok = FALSE, .error = "NULL"))
    if (is.list(res) && (!is.null(res$.error) || !is.null(res$.batch_failed))) {
      msg <- if (!is.null(res$.error)) as.character(res$.error) else "batch_failed"
      return(list(.ok = FALSE, .error = msg))
    }

    add_cols <- function(x, nm) {
      if (is.null(x)) return(setNames(list(NA), nm))
      if (!is.list(x) && length(x) == 1) return(setNames(list(x), nm))             # 标量
      if (is.atomic(x) && length(x) > 1) {                                         # 原子向量
        out <- as.list(x)
        if (!is.null(names(x)) && any(nzchar(names(x)))) {
          names(out) <- paste0(nm, "_", ifelse(nzchar(names(x)), names(x), seq_along(x)))
        } else {
          names(out) <- paste0(nm, "_", seq_along(x))
        }
        return(out)
      }
      if (is.list(x)) {                                                            # 子列表一层展开
        sub <- x
        if (!is.null(names(sub))) sub <- sub[!startsWith(names(sub), ".")]
        idx <- if (is.null(names(sub))) seq_along(sub) else names(sub)
        parts <- Map(function(xx, nn) add_cols(xx, paste0(nm, "_", nn)), sub, idx)
        return(do.call(c, parts))
      }
      setNames(list(as.character(x)), nm)                                          # 兜底
    }

    if (is.list(res)) {
      res2 <- res
      if (!is.null(names(res2))) res2 <- res2[!startsWith(names(res2), ".")]
      idx <- if (is.null(names(res2))) paste0("V", seq_along(res2)) else names(res2)
      parts <- Map(add_cols, res2, idx)
      values <- do.call(c, parts)
    } else if (is.atomic(res)) {
      values <- add_cols(res, "value")
    } else {
      values <- list(value = as.character(res))
    }

    c(list(.ok = TRUE), values)
  }

  # 把“重复结果列表”合并为 data.frame（每一行 = 一次模拟）
  results_list_to_df <- function(results, drop_failed) {
    if (!is.list(results)) stop("结果不是列表，无法汇总。")
    rows <- vector("list", length(results))
    for (i in seq_along(results)) {
      r <- flatten_one_result(results[[i]])
      r$replicate <- i
      rows[[i]] <- r
    }

    all_keys <- unique(unlist(lapply(rows, names)))
    front <- intersect(c("replicate", ".ok", ".error"), all_keys)
    ordered_keys <- c(front, setdiff(all_keys, front))

    make_row <- function(r) {
      vals <- r[match(ordered_keys, names(r))]
      if (length(vals) != length(ordered_keys)) {
        pad <- setNames(vector("list", length(ordered_keys)), ordered_keys)
        pad[names(r)] <- r
        vals <- pad
      }
      as.data.frame(vals, stringsAsFactors = FALSE)
    }

    df <- do.call(rbind, lapply(rows, make_row))
    names(df) <- clean_colnames(names(df))
    if (drop_failed && ".ok" %in% names(df)) df <- df[df$.ok %in% TRUE, , drop = FALSE]
    rownames(df) <- NULL
    df
  }

  name_for <- function(obj, path) {
    if (is.list(obj) &&
      !is.null(obj$meta) &&
      !is.null(obj$meta$params_hash)) {
      return(as.character(obj$meta$params_hash))
    }
    bn <- basename(path)
    m <- regmatches(bn, regexec("param_([A-Za-z0-9]+)\\.rds$", bn))[[1]]
    if (length(m) >= 2) return(m[2])
    sub("\\.rds$", "", bn, ignore.case = TRUE)
  }

  ## ---------- 主过程 ----------
  out <- vector("list", length(file_paths))
  for (i in seq_along(file_paths)) {
    path <- file_paths[i]
    obj <- safe_read(path)
    if (is.null(obj)) {
      warning("跳过无法读取的文件: ", path)
      out[[i]] <- data.frame()
      next
    }

    results <- if (is.list(obj) && !is.null(obj$results)) obj$results else obj
    df <- results_list_to_df(results, drop_failed = drop_failed)
    out[[i]] <- df

    nm <- if (!is.null(names(file_paths)) && nzchar(names(file_paths)[i])) names(file_paths)[i] else name_for(obj, path)
    if (is.null(names(out))) names(out) <- character(length(out))
    names(out)[i] <- nm
  }

  out
}

if (FALSE) {
  set_triplet_preload(
    sim_function_name = "triplet_family_simulation_once_robust",
    preload_scripts = c("/home/jiahaomai/桌面/cML_family_ver2/统计模拟/MR 模拟（单次）.R"),
    rep_index_arg = NULL   # 如果你的单次函数需要知道“第几次”，否则可留空
  )


  out <- run_triplet_linux_preload(
    sim_function_name = "triplet_family_simulation_once_robust",
    preload_scripts = c("统计模拟/MR 模拟（单次）.R"),
    n_rep = 1000,
    n_cores = 12,
    seed = 20250908,
    sim_args = list(J = 50, n = 20000),   # 你的单次函数参数
    rep_index_arg = "rep_id",                  # 可选：把 i 注入
    batch_size = 200,                       # 可选：控内存
    save_batches = TRUE,
    output_dir = "triplet_batches"
  )
  test <- results_to_df_triplet(out)

  mean(test$b_p_value < 0.05)

}