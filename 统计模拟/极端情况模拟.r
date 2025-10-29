test <- triplet_family_simulation_once_robust_new( # ======================= 样本量 & 随机性 =======================
  n = 20000,
  seed = NULL,
  # ======================= 位点与 γ 抽样设定 ======================
  n_snps = 10L,                       # 三路共用的位点数（每路各 n_snps 个 SNP）
  gamma_mu_os = 0.15, gamma_sd_os = 0.01,   # 子代 γ ~ N(mu, sd^2)
  gamma_mu_fs = 0.1, gamma_sd_fs = 0.01,   # 父亲 γ
  gamma_mu_ms = 0.07, gamma_sd_ms = 0.01,   # 母亲 γ
  # 与数据生成器一致的等位基因频率范围（用于理论 E[Var(G)] 计算）
  maf_min = 0.1, maf_max = 0.5,
  # 两样本 MR：第二套样本是否与第一套共用“真 γ”
  use_same_gamma_for_h = TRUE,
  # =================== 混杂/共享环境 & 因果/残差 ==================
  sigma_confounding_exp = 0.1,
  sigma_correlation_exp = 0.1,
  sigma_confounding_out = 0.1,
  sigma_correlation_out = 0.1,
  beta_exp_to_out = 0.1,
  sigma_lon_sq = 1,
  sigma_psi_sq = 1,
  # ============================ 其它 =============================
  assortative_mating_strength = 0.0001,
  p = 1, q = 1 / 3,
  # =================== InSIDE 统一控制（相关系数法） ===================
  # 子代 α 与 子代 γ 的相关
  rho_inside_os = 0,
  pi_valid_os = 0.5,
  alpha_os_mu = 0.0,
  alpha_os_sd = 0.05,
  # 父 α 与 父 γ 的相关
  rho_inside_fs = 0,
  pi_valid_fs = 0.5,
  alpha_fs_mu = 0.0,
  alpha_fs_sd = 0.05,
  # 母 α 与 母 γ 的相关
  rho_inside_ms = 0,
  pi_valid_ms = 0.5,
  alpha_ms_mu = 0.0,
  alpha_ms_sd = 0.05, rsq_index = FALSE)
test

base_params_10 <- list(
  # ======================= 样本量 & 随机性 =======================
  n = 1000,
  seed = NULL,
  # ======================= 位点与 γ 抽样设定 ======================
  n_snps = 10L,                       # 三路共用的位点数（每路各 n_snps 个 SNP）
  gamma_mu_os = 0.15, gamma_sd_os = 0.01,   # 子代 γ ~ N(mu, sd^2)
  gamma_mu_fs = 0.07, gamma_sd_fs = 0.01,   # 父亲 γ
  gamma_mu_ms = 0.1, gamma_sd_ms = 0.01,   # 母亲 γ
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
  assortative_mating_strength = 0.0001,
  p = 1, q = 1 / 3,
  # =================== InSIDE 统一控制（相关系数法） ===================
  # 子代 α 与 子代 γ 的相关
  rho_inside_os = 0.6,
  pi_valid_os = 0.7,
  alpha_os_mu = 0,
  alpha_os_sd = 0.05,
  # 父 α 与 父 γ 的相关
  rho_inside_fs = 0.6,
  pi_valid_fs = 0.7,
  alpha_fs_mu = 0,
  alpha_fs_sd = 0.05,
  # 母 α 与 母 γ 的相关
  rho_inside_ms = 0.6,
  pi_valid_ms = 0.7,
  alpha_ms_mu = 0,
  alpha_ms_sd = 0.05
)


varying_params_zero_test <- list(
  n = c(10002),
  beta_exp_to_out = c(-0.1),
  gamma_mu_fs = c(0),
  gamma_mu_ms = c(0),
  pi_valid_ms = c(0.5),
  pi_valid_fs = c(0.5),
  pi_valid_os = c(1),
  alpha_fs_mu = c(0),
  alpha_ms_mu = c(0)
)
varying_params_zero_test <- list(
  n = c(10002),
  beta_exp_to_out = c(-0.2, -0.1, 0, 0.1, 0.2),
  gamma_mu_fs = c(0.1, 0),
  gamma_mu_ms = c(0.07, 0),
  pi_valid_ms = c(0.5, 0.5, 1),
  pi_valid_fs = c(0.5, 0.5, 1),
  pi_valid_os = c(0.5, 1, 0.5),
  alpha_fs_mu = c(0),
  alpha_ms_mu = c(0),
  assortative_mating_strength = c(1 / 2, 1 / 3)
)
constraints_valid <- list(
  index_constraints = list(
    list(params = c("pi_valid_fs", "pi_valid_ms", "pi_valid_os"), condition = "same_index"),
    list(params = c("gamma_mu_fs", "gamma_mu_ms"), condition = "same_index"),
    list(params = c("alpha_fs_mu", "alpha_ms_mu"), condition = "same_index")
  )
)

param_zero <- create_param_combinations_v2(
  base_params_10,
  varying_params_zero_test,
  constraints = constraints_valid
)


set_triplet_preload(
  sim_function_name = "triplet_family_simulation_once_robust_new",
  preload_scripts = c("统计模拟/MR 模拟（单次）.R"),
  rep_index_arg = NULL   # 如果你的单次函数需要知道“第几次”，否则可留空
)
hashes <- run_parallel_simulations_v2(
  param_list = param_zero,
  n_replications = 700,
  output_dir = "../simulation_f_2",
  mini_batch_size = 50,        # 极小批次
  max_cores_per_batch = 11,    # 单核心更安全
  save_frequency = 3,         # 频繁保存
  memory_limit_mb = 16000      # 严格内存限制
)
test <- summarize_sim_rds(hashes)

a <- test[[1]]
mean(a$g_pvalue < 0.05)
mean(na.omit(a$b_pvalue < 0.05))
sum(is.na(a$b_pvalue))

mean(a$a_pvalue < 0.05)
method_names <- c(
  "a" = "MRcML-family-MA",
  "b" = "MRcML-family-MA-DP",
  "c" = "MRcML-F",
  "d" = "MR-IVW-F",
  "e" = "MR-Egger-F",
  "f" = "MR-lasso-F",
  "g" = "MRcML",
  "h" = "MR-IVW",
  "i" = "MR-Egger",
  "j" = "MR-lasso"
)
# —— 线型（linetype）：6 种够用，循环复用 ——
linetype_vals <- c(
  "MRcML-family-MA" = "solid",
  "MRcML-family-MA-DP" = "dashed",
  "MRcML-F" = "dotted",
  "MR-IVW-F" = "dotdash",
  "MR-Egger-F" = "longdash",
  "MR-lasso-F" = "twodash",
  "MRcML" = "solid",
  "MR-IVW" = "dashed",
  "MR-Egger" = "dotted",
  "MR-lasso" = "dotdash"
)

# —— 点形（shape）：优先实心/可填充，兼顾区分度 ——
# 16,17,15,18,19 实心；21–25 可填充（支持 fill）
shape_vals <- c(
  "MRcML-family-MA" = 16,
  "MRcML-family-MA-DP" = 17,
  "MRcML-F" = 15,
  "MR-IVW-F" = 18,
  "MR-Egger-F" = 19,
  "MR-lasso-F" = 21,
  "MRcML" = 22,
  "MR-IVW" = 23,
  "MR-Egger" = 24,
  "MR-lasso" = 25
)

run_extreme_invalidity_pipeline <- function(
  base_params_10,
  constraints_valid,
  # ---- simulation core control ----
  n_replications = 700,
  output_dir = "../simulation_f_2",
  mini_batch_size = 50,
  max_cores_per_batch = 11,
  save_frequency = 3,
  memory_limit_mb = 16000,
  # ---- scenario-level constants (shared across the 3 runs) ----
  n_val = 10002,
  beta_grid = c(-0.2, -0.1, 0, 0.1, 0.2),
  gamma_mu_fs_val = 0.1,
  gamma_mu_ms_val = 0.07,
  alpha_fs_mu_val = 0,
  alpha_ms_mu_val = 0,
  # ---- plotting cosmetics ----
  method_names,
  colors_new,
  linetype_vals,
  shape_vals,
  blue_methods = c("a", "b"),
  point_size = 3,
  point_stroke = 0.3,
  line_alpha = 0.70,
  point_alpha = 0.75,
  ribbon_alpha = 0,
  legend_title = "Methods",
  tag_levels = "A",
  # ---- final layout / save ----
  a4_width_mm = 210,
  a4_height_mm = 297,
  pdf_file = "极端情况有间接遗传效应.pdf",
  alpha_level = 0.05
) {

  # ---------- helper: run one scenario ----------
  run_one_scenario <- function(pi_valid_ms_val,
                               pi_valid_fs_val,
                               pi_valid_os_val,
                               panel_title) {

    # 1) define varying params for this scenario
    varying_params <- list(
      n = c(n_val),
      beta_exp_to_out = beta_grid,
      gamma_mu_fs = c(gamma_mu_fs_val),
      gamma_mu_ms = c(gamma_mu_ms_val),
      pi_valid_ms = c(pi_valid_ms_val),
      pi_valid_fs = c(pi_valid_fs_val),
      pi_valid_os = c(pi_valid_os_val),
      alpha_fs_mu = c(alpha_fs_mu_val),
      alpha_ms_mu = c(alpha_ms_mu_val)
    )

    # 2) expand param combos
    param_list <- create_param_combinations_v2(
      base_params_10,
      varying_params,
      constraints = constraints_valid
    )

    # 3) preload (so each worker knows which single-run sim to call)
    set_triplet_preload(
      sim_function_name = "triplet_family_simulation_once_robust_new",
      preload_scripts = c("统计模拟/MR 模拟（单次）.R"),
      rep_index_arg = NULL
    )

    # 4) run the batch of simulations for all combinations in param_list
    hashes <- run_parallel_simulations_v2(
      param_list = param_list,
      n_replications = n_replications,
      output_dir = output_dir,
      mini_batch_size = mini_batch_size,
      max_cores_per_batch = max_cores_per_batch,
      save_frequency = save_frequency,
      memory_limit_mb = memory_limit_mb
    )

    # 5) summarize
    summary_df <- summarize_sim_rds(hashes)

    # 6) compute rejection curve
    ref_df <- compute_rejection_curve(
      summary_df,
      alpha = alpha_level,
      true_values = beta_grid,
      scenario_labels = beta_grid
    )

    # 7) make the plot
    p_obj <- plot_rejection_curve(
      ref_df,
      method_names = method_names,
      colors = colors_new,
      title = panel_title,
      blue_methods = blue_methods,
      point_size = point_size,
      point_stroke = point_stroke,
      linetype_vals = linetype_vals,
      shape_vals = shape_vals,
      line_alpha = line_alpha,
      point_alpha = point_alpha,
      ribbon_alpha = ribbon_alpha,
      legend_title = legend_title
    )

    # 有些实现会返回 list(plot=..., data=...)
    if (inherits(p_obj, "ggplot")) {
      plt <- p_obj
    } else if (is.list(p_obj) && !is.null(p_obj$plot)) {
      plt <- p_obj$plot
    } else {
      plt <- p_obj
    }

    list(
      param_list = param_list,
      summary_df = summary_df,
      ref_df = ref_df,
      plot_object = plt
    )
  }

  # ---------- run the 3 scenarios ----------
  # 1. 双亲 & 子代 全都 50% invalid
  res_both <- run_one_scenario(
    pi_valid_ms_val = 0.5,
    pi_valid_fs_val = 0.5,
    pi_valid_os_val = 0.5,
    panel_title = "50% invalid (both), n = 10000"
  )

  # 2. 父母全valid, 子代50% invalid
  res_offspring <- run_one_scenario(
    pi_valid_ms_val = 1,
    pi_valid_fs_val = 1,
    pi_valid_os_val = 0.5,
    panel_title = "50% invalid (offspring), n = 10000"
  )

  # 3. 子代全valid, 父母各50% invalid
  res_parent <- run_one_scenario(
    pi_valid_ms_val = 0.5,
    pi_valid_fs_val = 0.5,
    pi_valid_os_val = 1,
    panel_title = "50% invalid (parent), n = 10000"
  )

  # ---------- safety check ----------
  # helper
  is_plot <- function(x) inherits(x, c("ggplot", "patchwork"))
  if (!is_plot(res_both$plot_object))      stop("res_both$plot_object 不是 plot")
  if (!is_plot(res_offspring$plot_object)) stop("res_offspring$plot_object 不是 plot")
  if (!is_plot(res_parent$plot_object))    stop("res_parent$plot_object 不是 plot")

  # ---------- combine with patchwork ----------
  if (!requireNamespace("patchwork", quietly = TRUE))
    stop("需要安装 patchwork")
  if (!requireNamespace("ggplot2", quietly = TRUE))
    stop("需要安装 ggplot2")

  library(ggplot2)
  library(patchwork)

  combined_plot <-
    patchwork::wrap_plots(
      list(
        res_both$plot_object + theme(legend.position = "bottom"),
        res_offspring$plot_object + theme(legend.position = "bottom"),
        res_parent$plot_object + theme(legend.position = "bottom")
      ),
      ncol = 1,
      guides = "collect"
    ) +
      plot_annotation(tag_levels = tag_levels) &
      theme(
        legend.position = "bottom",
        plot.tag = element_text(face = "bold", size = 12),
        plot.tag.position = c(0, 1)
      )

  # ---------- save ----------
  ggsave(
    filename = pdf_file,
    plot = combined_plot,
    width = a4_width_mm,
    height = a4_height_mm,
    units = "mm",
    device = "pdf"  # or cairo_pdf if you want
  )

  # ---------- return everything ----------
  invisible(list(
    scenario_results = list(
      both = res_both,
      offspring = res_offspring,
      parent = res_parent
    ),
    combined_plot = combined_plot,
    pdf_file = pdf_file
  ))
}

if (FALSE) {

  # 第一种场景，两个都是极端多效性
  varying_params_zero_test <- list(
    n = c(10002),
    beta_exp_to_out = c(-0.2, -0.1, 0, 0.1, 0.2),
    gamma_mu_fs = c(0.1),
    gamma_mu_ms = c(0.07),
    pi_valid_ms = c(0.5),
    pi_valid_fs = c(0.5),
    pi_valid_os = c(0.5),
    alpha_fs_mu = c(0),
    alpha_ms_mu = c(0)
  )
  param_zero <- create_param_combinations_v2(
    base_params_10,
    varying_params_zero_test,
    constraints = constraints_valid
  )
  set_triplet_preload(
    sim_function_name = "triplet_family_simulation_once_robust_new",
    preload_scripts = c("统计模拟/MR 模拟（单次）.R"),
    rep_index_arg = NULL   # 如果你的单次函数需要知道“第几次”，否则可留空
  )
  hashes <- run_parallel_simulations_v2(
    param_list = param_zero,
    n_replications = 700,
    output_dir = "../simulation_f_2",
    mini_batch_size = 50,        # 极小批次
    max_cores_per_batch = 11,    # 单核心更安全
    save_frequency = 3,         # 频繁保存
    memory_limit_mb = 16000      # 严格内存限制
  )
  test_1 <- summarize_sim_rds(hashes)
  ref_1 <- compute_rejection_curve(test_1, alpha = 0.05,
                                   # 如果你知道 5 个真值，直接给（示例）：
                                   true_values = c(-0.2, -0.1, 0, 0.1, 0.2),
                                   scenario_labels = c(-0.2, -0.1, 0, 0.1, 0.2)
  )

  a_plot_1 <- plot_rejection_curve(ref_1, method_names = method_names, colors = colors_new, title = "50% invalid (both)",
                                   blue_methods = c("a", "b"),
                                   point_size = 3,         # 散点大小
                                   point_stroke = 0.3,
                                   linetype_vals = linetype_vals,
                                   shape_vals = shape_vals, line_alpha = 0.70,
                                   point_alpha = 0.75,
                                   ribbon_alpha = 0, legend_title = "Methods")


  varying_params_zero_test <- list(
    n = c(10002),
    beta_exp_to_out = c(-0.2, -0.1, 0, 0.1, 0.2),
    gamma_mu_fs = c(0.1),
    gamma_mu_ms = c(0.07),
    pi_valid_ms = c(1),
    pi_valid_fs = c(1),
    pi_valid_os = c(0.5),
    alpha_fs_mu = c(0),
    alpha_ms_mu = c(0)
  )
  param_zero <- create_param_combinations_v2(
    base_params_10,
    varying_params_zero_test,
    constraints = constraints_valid
  )
  set_triplet_preload(
    sim_function_name = "triplet_family_simulation_once_robust_new",
    preload_scripts = c("统计模拟/MR 模拟（单次）.R"),
    rep_index_arg = NULL   # 如果你的单次函数需要知道“第几次”，否则可留空
  )
  hashes <- run_parallel_simulations_v2(
    param_list = param_zero,
    n_replications = 700,
    output_dir = "../simulation_f_2",
    mini_batch_size = 50,        # 极小批次
    max_cores_per_batch = 11,    # 单核心更安全
    save_frequency = 3,         # 频繁保存
    memory_limit_mb = 16000      # 严格内存限制
  )

  test_2 <- summarize_sim_rds(hashes)
  ref_2 <- compute_rejection_curve(test_2, alpha = 0.05,
                                   # 如果你知道 5 个真值，直接给（示例）：
                                   true_values = c(-0.2, -0.1, 0, 0.1, 0.2),
                                   scenario_labels = c(-0.2, -0.1, 0, 0.1, 0.2)
  )

  a_plot_2 <- plot_rejection_curve(ref_2, method_names = method_names, colors = colors_new, title = "50% invalid (offspring)",
                                   blue_methods = c("a", "b"),
                                   point_size = 3,         # 散点大小
                                   point_stroke = 0.3,
                                   linetype_vals = linetype_vals,
                                   shape_vals = shape_vals, line_alpha = 0.70,
                                   point_alpha = 0.75,
                                   ribbon_alpha = 0, legend_title = "Methods")
  varying_params_zero_test <- list(
    n = c(10002),
    beta_exp_to_out = c(-0.2, -0.1, 0, 0.1, 0.2),
    gamma_mu_fs = c(0.1),
    gamma_mu_ms = c(0.07),
    pi_valid_ms = c(0.5),
    pi_valid_fs = c(0.5),
    pi_valid_os = c(1),
    alpha_fs_mu = c(0),
    alpha_ms_mu = c(0)
  )
  param_zero <- create_param_combinations_v2(
    base_params_10,
    varying_params_zero_test,
    constraints = constraints_valid
  )
  set_triplet_preload(
    sim_function_name = "triplet_family_simulation_once_robust_new",
    preload_scripts = c("统计模拟/MR 模拟（单次）.R"),
    rep_index_arg = NULL   # 如果你的单次函数需要知道“第几次”，否则可留空
  )
  hashes <- run_parallel_simulations_v2(
    param_list = param_zero,
    n_replications = 700,
    output_dir = "../simulation_f_2",
    mini_batch_size = 50,        # 极小批次
    max_cores_per_batch = 11,    # 单核心更安全
    save_frequency = 3,         # 频繁保存
    memory_limit_mb = 16000      # 严格内存限制
  )

  test_3 <- summarize_sim_rds(hashes)
  ref_3 <- compute_rejection_curve(test_3, alpha = 0.05,
                                   # 如果你知道 5 个真值，直接给（示例）：
                                   true_values = c(-0.2, -0.1, 0, 0.1, 0.2),
                                   scenario_labels = c(-0.2, -0.1, 0, 0.1, 0.2)
  )

  a_plot_3 <- plot_rejection_curve(ref_3, method_names = method_names, colors = colors_new, title = "50% invalid (parent)",
                                   blue_methods = c("a", "b"),
                                   point_size = 3,         # 散点大小
                                   point_stroke = 0.3,
                                   linetype_vals = linetype_vals,
                                   shape_vals = shape_vals, line_alpha = 0.70,
                                   point_alpha = 0.75,
                                   ribbon_alpha = 0, legend_title = "Methods")

  # ---- 依赖 ----
  library(ggplot2)
  library(patchwork)

  # 小工具：兼容你函数返回的 list(plot=..., data=...) 或直接是 ggplot
  .get_plot <- function(x) if (inherits(x, "ggplot")) x else x$plot

  # ---- 依赖 ----
  library(ggplot2)
  library(patchwork)

  # 若 .get_plot 没定义，给个安全兜底：原样返回
  if (!exists(".get_plot")) {
    .get_plot <- function(x) x
  }

  # 取出三个图对象
  p1 <- .get_plot(a_plot_1)
  p2 <- .get_plot(a_plot_2)
  p3 <- .get_plot(a_plot_3)


  # —— 防呆检查：必须都是 ggplot 或 patchwork 对象 ——
  is_plot <- function(x) inherits(x, c("ggplot", "patchwork"))
  bad <- which(!vapply(list(p1, p2, p3), is_plot, logical(1)))
  if (length(bad)) {
    stop(sprintf("p%s 不是 ggplot/patchwork 对象，请检查它的创建过程。",
                 paste(bad, collapse = ", ")))
  }

  # —— 组合（wrap_plots 更不易踩坑）——
  combined_plot <-
    patchwork::wrap_plots(list(
      p1 + theme(legend.position = "bottom"),
      p2 + theme(legend.position = "bottom"),
      p3 + theme(legend.position = "bottom")
    ), ncol = 1, guides = "collect") +
      plot_annotation(tag_levels = "A") &
      theme(
        legend.position = "bottom",
        plot.tag = element_text(face = "bold", size = 12),
        plot.tag.position = c(0, 1)
      )

  # 预览
  print(combined_plot)

  # 保存 PDF
  ggsave(
    filename = "极端情况有间接遗传效应.pdf",
    plot = combined_plot,
    width = 210,  # A4 宽
    height = 297, # A4 高
    units = "mm",
    device = "pdf" # 如装了 Cairo: device = cairo_pdf
  )

  # 没有间接遗传效应

  # 第一种场景，两个都是极端多效性
  varying_params_zero_test <- list(
    n = c(10002),
    beta_exp_to_out = c(-0.2, -0.1, 0, 0.1, 0.2),
    gamma_mu_fs = c(0),
    gamma_mu_ms = c(0),
    pi_valid_ms = c(0.5),
    pi_valid_fs = c(0.5),
    pi_valid_os = c(0.5),
    alpha_fs_mu = c(0),
    alpha_ms_mu = c(0)
  )
  param_zero <- create_param_combinations_v2(
    base_params_10,
    varying_params_zero_test,
    constraints = constraints_valid
  )
  set_triplet_preload(
    sim_function_name = "triplet_family_simulation_once_robust_new",
    preload_scripts = c("统计模拟/MR 模拟（单次）.R"),
    rep_index_arg = NULL   # 如果你的单次函数需要知道“第几次”，否则可留空
  )
  hashes <- run_parallel_simulations_v2(
    param_list = param_zero,
    n_replications = 700,
    output_dir = "../simulation_f_2",
    mini_batch_size = 50,        # 极小批次
    max_cores_per_batch = 11,    # 单核心更安全
    save_frequency = 3,         # 频繁保存
    memory_limit_mb = 16000      # 严格内存限制
  )
  test_1 <- summarize_sim_rds(hashes)
  ref_1 <- compute_rejection_curve(test_1, alpha = 0.05,
                                   # 如果你知道 5 个真值，直接给（示例）：
                                   true_values = c(-0.2, -0.1, 0, 0.1, 0.2),
                                   scenario_labels = c(-0.2, -0.1, 0, 0.1, 0.2)
  )

  a_plot_1 <- plot_rejection_curve(ref_1, method_names = method_names, colors = colors_new, title = "50% invalid (both)",
                                   blue_methods = c("a", "b"),
                                   point_size = 3,         # 散点大小
                                   point_stroke = 0.3,
                                   linetype_vals = linetype_vals,
                                   shape_vals = shape_vals, line_alpha = 0.70,
                                   point_alpha = 0.75,
                                   ribbon_alpha = 0, legend_title = "Methods")


  varying_params_zero_test <- list(
    n = c(10002),
    beta_exp_to_out = c(-0.2, -0.1, 0, 0.1, 0.2),
    gamma_mu_fs = c(0),
    gamma_mu_ms = c(0),
    pi_valid_ms = c(1),
    pi_valid_fs = c(1),
    pi_valid_os = c(0.5),
    alpha_fs_mu = c(0),
    alpha_ms_mu = c(0)
  )
  param_zero <- create_param_combinations_v2(
    base_params_10,
    varying_params_zero_test,
    constraints = constraints_valid
  )
  set_triplet_preload(
    sim_function_name = "triplet_family_simulation_once_robust_new",
    preload_scripts = c("统计模拟/MR 模拟（单次）.R"),
    rep_index_arg = NULL   # 如果你的单次函数需要知道“第几次”，否则可留空
  )
  hashes <- run_parallel_simulations_v2(
    param_list = param_zero,
    n_replications = 700,
    output_dir = "../simulation_f_2",
    mini_batch_size = 50,        # 极小批次
    max_cores_per_batch = 11,    # 单核心更安全
    save_frequency = 3,         # 频繁保存
    memory_limit_mb = 16000      # 严格内存限制
  )

  test_2 <- summarize_sim_rds(hashes)
  ref_2 <- compute_rejection_curve(test_2, alpha = 0.05,
                                   # 如果你知道 5 个真值，直接给（示例）：
                                   true_values = c(-0.2, -0.1, 0, 0.1, 0.2),
                                   scenario_labels = c(-0.2, -0.1, 0, 0.1, 0.2)
  )

  a_plot_2 <- plot_rejection_curve(ref_2, method_names = method_names, colors = colors_new, title = "50% invalid (offspring)",
                                   blue_methods = c("a", "b"),
                                   point_size = 3,         # 散点大小
                                   point_stroke = 0.3,
                                   linetype_vals = linetype_vals,
                                   shape_vals = shape_vals, line_alpha = 0.70,
                                   point_alpha = 0.75,
                                   ribbon_alpha = 0, legend_title = "Methods")
  varying_params_zero_test <- list(
    n = c(10002),
    beta_exp_to_out = c(-0.2, -0.1, 0, 0.1, 0.2),
    gamma_mu_fs = c(0),
    gamma_mu_ms = c(0),
    pi_valid_ms = c(0.5),
    pi_valid_fs = c(0.5),
    pi_valid_os = c(1),
    alpha_fs_mu = c(0),
    alpha_ms_mu = c(0)
  )
  param_zero <- create_param_combinations_v2(
    base_params_10,
    varying_params_zero_test,
    constraints = constraints_valid
  )
  set_triplet_preload(
    sim_function_name = "triplet_family_simulation_once_robust_new",
    preload_scripts = c("统计模拟/MR 模拟（单次）.R"),
    rep_index_arg = NULL   # 如果你的单次函数需要知道“第几次”，否则可留空
  )
  hashes <- run_parallel_simulations_v2(
    param_list = param_zero,
    n_replications = 700,
    output_dir = "../simulation_f_2",
    mini_batch_size = 50,        # 极小批次
    max_cores_per_batch = 11,    # 单核心更安全
    save_frequency = 3,         # 频繁保存
    memory_limit_mb = 16000      # 严格内存限制
  )

  test_3 <- summarize_sim_rds(hashes)
  ref_3 <- compute_rejection_curve(test_3, alpha = 0.05,
                                   # 如果你知道 5 个真值，直接给（示例）：
                                   true_values = c(-0.2, -0.1, 0, 0.1, 0.2),
                                   scenario_labels = c(-0.2, -0.1, 0, 0.1, 0.2)
  )

  a_plot_3 <- plot_rejection_curve(ref_3, method_names = method_names, colors = colors_new, title = "50% invalid (parent)",
                                   blue_methods = c("a", "b"),
                                   point_size = 3,         # 散点大小
                                   point_stroke = 0.3,
                                   linetype_vals = linetype_vals,
                                   shape_vals = shape_vals, line_alpha = 0.70,
                                   point_alpha = 0.75,
                                   ribbon_alpha = 0, legend_title = "Methods")

  # ---- 依赖 ----
  library(ggplot2)
  library(patchwork)

  # 小工具：兼容你函数返回的 list(plot=..., data=...) 或直接是 ggplot
  .get_plot <- function(x) if (inherits(x, "ggplot")) x else x$plot

  # ---- 依赖 ----
  library(ggplot2)
  library(patchwork)

  # 若 .get_plot 没定义，给个安全兜底：原样返回
  if (!exists(".get_plot")) {
    .get_plot <- function(x) x
  }

  # 取出三个图对象
  p1 <- .get_plot(a_plot_1)
  p2 <- .get_plot(a_plot_2)
  p3 <- .get_plot(a_plot_3)


  # —— 防呆检查：必须都是 ggplot 或 patchwork 对象 ——
  is_plot <- function(x) inherits(x, c("ggplot", "patchwork"))
  bad <- which(!vapply(list(p1, p2, p3), is_plot, logical(1)))
  if (length(bad)) {
    stop(sprintf("p%s 不是 ggplot/patchwork 对象，请检查它的创建过程。",
                 paste(bad, collapse = ", ")))
  }

  # —— 组合（wrap_plots 更不易踩坑）——
  combined_plot <-
    patchwork::wrap_plots(list(
      p1 + theme(legend.position = "bottom"),
      p2 + theme(legend.position = "bottom"),
      p3 + theme(legend.position = "bottom")
    ), ncol = 1, guides = "collect") +
      plot_annotation(tag_levels = "A") &
      theme(
        legend.position = "bottom",
        plot.tag = element_text(face = "bold", size = 12),
        plot.tag.position = c(0, 1)
      )

  # 预览
  print(combined_plot)

  # 保存 PDF
  ggsave(
    filename = "极端情况没有间接遗传效应.pdf",
    plot = combined_plot,
    width = 210,  # A4 宽
    height = 297, # A4 高
    units = "mm",
    device = "pdf" # 如装了 Cairo: device = cairo_pdf
  ) }
