base_params <- list(
  # ======================= 样本量 & 随机性 =======================
  n = 1000,
  seed = NULL,
  # ======================= 位点与 γ 抽样设定 ======================
  n_snps = 10L,                       # 三路共用的位点数（每路各 n_snps 个 SNP）
  gamma_mu_os = 0.15, gamma_sd_os = 0.002,   # 子代 γ ~ N(mu, sd^2)
  gamma_mu_fs = 0.1, gamma_sd_fs = 0.001,   # 父亲 γ
  gamma_mu_ms = 0.1, gamma_sd_ms = 0.001,   # 母亲 γ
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
  assortative_mating_strength = 1000,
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

# 违反 InSide 假设
varying_params_InSide <- list(
  n = c(5000)
)

param_InSide <- create_param_combinations_v2(
  base_params,
  varying_params_InSide,
  constraints = NULL
)

set_triplet_preload(
  sim_function_name = "triplet_family_simulation_once_robust",
  preload_scripts = c("/home/jiahaomai/桌面/cML_family_ver2/统计模拟/MR 模拟（单次）.R"),
  rep_index_arg = NULL   # 如果你的单次函数需要知道“第几次”，否则可留空
)
hashes <- run_parallel_simulations_v2(
  param_list = param_InSide,
  n_replications = 1000,
  output_dir = "test_simulation",
  mini_batch_size = 500,        # 极小批次
  max_cores_per_batch = 11,    # 单核心更安全
  save_frequency = 3,         # 频繁保存
  memory_limit_mb = 16000      # 严格内存限制
)
test <- summarize_sim_rds(hashes)

