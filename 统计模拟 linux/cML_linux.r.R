create_param_combinations_v2 <- function(base_params, varying_params, constraints = list(), debug = TRUE) {
  stopifnot(is.list(base_params), is.list(varying_params))
  `%||%` <- function(x, y) if (is.null(x)) y else x

  # --- 0) 规范 & 去空格 ---
  stopifnot(!is.null(names(varying_params)))
  names(varying_params) <- trimws(names(varying_params))
  vp <- lapply(varying_params, function(x) if (is.list(x)) x else as.list(x))
  params <- names(vp)
  if (any(!nzchar(params))) stop("varying_params 必须是命名 list。")

  # --- 1) Union-Find 组合同索引 ---
  parent <- stats::setNames(params, params)
  uf_find <- function(x) { while (!identical(parent[[x]], x)) x <- parent[[x]]; x }
  uf_union <- function(a, b) { ra <- uf_find(a); rb <- uf_find(b); if (!identical(ra, rb)) parent[[rb]] <<- ra }

  if (!is.null(constraints) &&
    length(constraints) &&
    !is.null(constraints$index_constraints)) {
    for (rule in constraints$index_constraints) {
      cond <- trimws(rule$condition %||% "same_index")
      if (!identical(cond, "same_index")) next
      want <- trimws(as.character(rule$params))
      missing <- setdiff(want, params)
      if (length(missing)) {
        stop(sprintf(
          "same_index 规则引用了未知参数: %s\n可用参数: %s",
          paste(missing, collapse = ", "), paste(params, collapse = ", ")
        ))
      }
      prs <- intersect(want, params)
      if (length(prs) > 1L) {
        head <- prs[[1]]
        for (k in 2:length(prs)) uf_union(head, prs[[k]])
      }
    }
  }

  roots <- vapply(params, uf_find, character(1))
  group_map <- split(params, roots)

  # --- 2) 每组长度检查（允许 1 做广播）---
  group_ids <- names(group_map)
  group_len <- setNames(integer(length(group_ids)), group_ids)
  for (gid in group_ids) {
    members <- group_map[[gid]]
    lens <- vapply(members, function(p) length(vp[[p]]), integer(1))
    gL <- max(lens)
    bad <- members[lens != 1L & lens != gL]
    if (length(bad)) {
      stop(sprintf(
        "same_index 组 [%s] 内参数长度必须相同或为 1。问题参数: %s；长度: %s",
        paste(members, collapse = ", "),
        paste(bad, collapse = ", "),
        paste(lens, collapse = ", ")
      ))
    }
    group_len[[gid]] <- gL
  }

  # --- 3) 组级笛卡尔积 ---
  if (length(group_ids) == 0L) {
    idx_df <- data.frame(dummy = 1L)[, 0]
  } else {
    idx_list <- setNames(lapply(group_ids, function(g) seq_len(group_len[[g]])), group_ids)
    idx_df <- do.call(expand.grid, c(idx_list, stringsAsFactors = FALSE))
    if (nrow(idx_df) > 1L) idx_df <- idx_df[do.call(order, as.list(idx_df)), , drop = FALSE]
  }

  # --- 4) 组装组合 ---
  n_comb <- if (nrow(idx_df) == 0L) 1L else nrow(idx_df)
  out <- vector("list", n_comb)
  for (r in seq_len(n_comb)) {
    comb <- base_params
    for (p in params) {
      gid <- roots[[p]]
      choice_idx <- if (ncol(idx_df) == 0L) 1L else as.integer(idx_df[[gid]][r])
      values <- vp[[p]]
      val <- if (length(values) == 1L) values[[1]] else values[[choice_idx]]
      comb[[p]] <- val
    }
    out[[r]] <- comb
  }
  names(out) <- sprintf("comb_%05d", seq_len(n_comb))

  # --- 5) 调试输出（可关）---
  if (isTRUE(debug)) {
    cat("Groups (same_index 合并后):\n")
    for (gid in names(group_map)) {
      lens <- vapply(group_map[[gid]], function(p) length(vp[[p]]), integer(1))
      cat(sprintf("  [%s] -> %s | lens: %s\n",
                  gid, paste(group_map[[gid]], collapse = ", "), paste(lens, collapse = ", ")))
    }
    cat(sprintf("Total combinations: %d\n", length(out)))
  }

  out
}

filter_param_combinations <- function(combs, filter_expr = NULL, filter_fun = NULL) {
  # 验证输入
  stopifnot(is.list(combs), all(vapply(combs, is.list, logical(1))))

  # 处理过滤条件
  if (!is.null(filter_expr) && !is.null(filter_fun)) {
    stop("只能指定 filter_expr 或 filter_fun 中的一个，不能同时指定")
  }

  if (!is.null(filter_expr)) {
    if (!is.character(filter_expr) || length(filter_expr) != 1) {
      stop("filter_expr 必须是单个字符串表达式")
    }

    # 安全转换：将表达式字符串转换为函数
    filter_fun <- function(comb) {
      # 使用 with() 安全执行表达式（避免污染全局环境）
      with(comb, eval(parse(text = filter_expr)))
    }

  } else if (is.null(filter_fun)) {
    stop("必须指定 filter_expr 或 filter_fun")
  } else if (!is.function(filter_fun)) {
    stop("filter_fun 必须是函数")
  }

  # 高效过滤（保留原始名称）
  filtered <- Filter(filter_fun, combs)
  return(filtered)
}

# base_params 定义
base_params <- list(
  # ======================= 样本量 & 随机性 =======================
  n = 1000,
  seed = NULL,
  # ======================= 位点与 γ 抽样设定 ======================
  n_snps = 10L,                       # 三路共用的位点数（每路各 n_snps 个 SNP）
  gamma_mu_os = 0.10, gamma_sd_os = 0.02,   # 子代 γ ~ N(mu, sd^2)
  gamma_mu_fs = 0.05, gamma_sd_fs = 0.01,   # 父亲 γ
  gamma_mu_ms = 0.05, gamma_sd_ms = 0.01,   # 母亲 γ
  # 与数据生成器一致的等位基因频率范围（用于理论 E[Var(G)] 计算）
  maf_min = 0.1, maf_max = 0.5,
  # 两样本 MR：第二套样本是否与第一套共用“真 γ”
  use_same_gamma_for_h = TRUE,
  # =================== 混杂/共享环境 & 因果/残差 ==================
  sigma_confounding_exp = 0.1,
  sigma_correlation_exp = 0.1,
  sigma_confounding_out = 0.1,
  sigma_correlation_out = 0.1,
  beta_exp_to_out = 0,
  sigma_lon_sq = 1,
  sigma_psi_sq = 1,
  # ============================ 其它 =============================
  assortative_mating_strength = 0.5,
  p = 1, q = 1,
  # =================== InSIDE 统一控制（相关系数法） ===================
  # 子代 α 与 子代 γ 的相关
  rho_inside_os = 0,
  pi_valid_os = 1,
  alpha_os_mu = 0.0,
  alpha_os_sd = 0.05,
  # 父 α 与 父 γ 的相关
  rho_inside_fs = 0,
  pi_valid_fs = 1,
  alpha_fs_mu = 0.0,
  alpha_fs_sd = 0.05,
  # 母 α 与 母 γ 的相关
  rho_inside_ms = 0,
  pi_valid_ms = 1,
  alpha_ms_mu = 0.0,
  alpha_ms_sd = 0.05
)


varying_params_example1 <- list(
  pi_invalid_os = list(0.3, 0.6, 0, 0),
  pi_invalid_fs = list(0.3, 0.6, 0, 0),
  pi_invalid_ms = list(0, 0, 0.3, 0.6),
  inside_rho_os = list(0, 0, 0, 0.3, 0.6),
  inside_rho_fs = list(0, 0.3, 0.6, 0, 0),
  inside_rho_ms = list(0, 0.3, 0.6, 0, 0),
  n = c(5000, 10000, 20000),
  beta_exp_to_out = c(-0.15, -0.1, -0.05, 0, 0.05, 0.1, 0.15)
)


constraints <- list(
  index_constraints = list(
    list(
      params = c("pi_invalid_fs", "pi_invalid_ms", "pi_invalid_os"),
      condition = "same_index"
    ),
    list(params = c("inside_rho_os", "inside_rho_ms", "inside_rho_fs"),
         condition = "same_index")
  )
)


# param_list <- create_param_combinations(
#   base_params,
#   varying_params_example1,
#   constraints = constraints
# )
# length(param_list)   # 对你这份示例应为 9(三组 beta* 同索引)
# param_list[[1]]
#

varying_params_zero <- list(
  n = 5000,
  beta_exp_to_out = 0
)

length(param_zero)


# base_params 定义
base_params <- list(
  # ======================= 样本量 & 随机性 =======================
  n = 1000,
  seed = NULL,
  # ======================= 位点与 γ 抽样设定 ======================
  n_snps = 10L,                       # 三路共用的位点数（每路各 n_snps 个 SNP）
  gamma_mu_os = 0.10, gamma_sd_os = 0.02,   # 子代 γ ~ N(mu, sd^2)
  gamma_mu_fs = 0.05, gamma_sd_fs = 0.01,   # 父亲 γ
  gamma_mu_ms = 0.05, gamma_sd_ms = 0.01,   # 母亲 γ
  # 与数据生成器一致的等位基因频率范围（用于理论 E[Var(G)] 计算）
  maf_min = 0.1, maf_max = 0.5,
  # 两样本 MR：第二套样本是否与第一套共用“真 γ”
  use_same_gamma_for_h = TRUE,
  # =================== 混杂/共享环境 & 因果/残差 ==================
  sigma_confounding_exp = 0.1,
  sigma_correlation_exp = 0.1,
  sigma_confounding_out = 0.1,
  sigma_correlation_out = 0.1,
  beta_exp_to_out = 0,
  sigma_lon_sq = 1,
  sigma_psi_sq = 1,
  # ============================ 其它 =============================
  assortative_mating_strength = 0.5,
  p = 1, q = 1,
  # =================== InSIDE 统一控制（相关系数法） ===================
  # 子代 α 与 子代 γ 的相关
  rho_inside_os = 0,
  pi_valid_os = 1,
  alpha_os_mu = 0.0,
  alpha_os_sd = 0.05,
  # 父 α 与 父 γ 的相关
  rho_inside_fs = 0,
  pi_valid_fs = 1,
  alpha_fs_mu = 0.0,
  alpha_fs_sd = 0.05,
  # 母 α 与 母 γ 的相关
  rho_inside_ms = 0,
  pi_valid_ms = 1,
  alpha_ms_mu = 0.0,
  alpha_ms_sd = 0.05
)


varying_params_example1 <- list(
  pi_invalid_os = list(0.3, 0.6, 0, 0),
  pi_invalid_fs = list(0.3, 0.6, 0, 0),
  pi_invalid_ms = list(0, 0, 0.3, 0.6),
  inside_rho_os = list(0, 0, 0, 0.3, 0.6),
  inside_rho_fs = list(0, 0.3, 0.6, 0, 0),
  inside_rho_ms = list(0, 0.3, 0.6, 0, 0),
  n = c(5000, 10000, 20000),
  beta_exp_to_out = c(-0.15, -0.1, -0.05, 0, 0.05, 0.1, 0.15)
)


constraints <- list(
  index_constraints = list(
    list(
      params = c("pi_invalid_fs", "pi_invalid_ms", "pi_invalid_os"),
      condition = "same_index"
    ),
    list(params = c("inside_rho_os", "inside_rho_ms", "inside_rho_fs"),
         condition = "same_index")
  )
)