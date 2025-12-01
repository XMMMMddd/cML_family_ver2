# 20 个位点
base_params_20 <- list(
    # ======================= 样本量 & 随机性 =======================
    n = 1000,
    seed = NULL,
    # ======================= 位点与 γ 抽样设定 ======================
    n_snps = 20L, # 三路共用的位点数（每路各 n_snps 个 SNP）
    gamma_mu_os = 0.1, gamma_sd_os = 0.01, # 子代 γ ~ N(mu, sd^2)
    gamma_mu_fs = 0.05, gamma_sd_fs = 0.01, # 父亲 γ
    gamma_mu_ms = 0.07, gamma_sd_ms = 0.01, # 母亲 γ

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
    rho_inside_os = 0,
    pi_valid_os = 1,
    alpha_os_mu = 0.2,
    alpha_os_sd = 0.01,
    # 父 α 与 父 γ 的相关
    rho_inside_fs = 0,
    pi_valid_fs = 1,
    alpha_fs_mu = 0.2,
    alpha_fs_sd = 0.01,
    # 母 α 与 母 γ 的相关
    rho_inside_ms = 0,
    pi_valid_ms = 1,
    alpha_ms_mu = 0.2,
    alpha_ms_sd = 0.01
)

# 10 个位点 300 代表随机婚配
base_params_10 <- list(
    # ======================= 样本量 & 随机性 =======================
    n = 1000,
    seed = NULL,
    # ======================= 位点与 γ 抽样设定 ======================
    n_snps = 10L, # 三路共用的位点数（每路各 n_snps 个 SNP）
    gamma_mu_os = 0.15, gamma_sd_os = 0.01, # 子代 γ ~ N(mu, sd^2)
    gamma_mu_fs = 0.07, gamma_sd_fs = 0.01, # 父亲 γ
    gamma_mu_ms = 0.1, gamma_sd_ms = 0.01, # 母亲 γ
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
    rho_inside_os = 0,
    pi_valid_os = 1,
    alpha_os_mu = 0.2,
    alpha_os_sd = 0.01,
    # 父 α 与 父 γ 的相关
    rho_inside_fs = 0,
    pi_valid_fs = 1,
    alpha_fs_mu = 0.2,
    alpha_fs_sd = 0.01,
    # 母 α 与 母 γ 的相关
    rho_inside_ms = 0,
    pi_valid_ms = 1,
    alpha_ms_mu = 0.2,
    alpha_ms_sd = 0.01
)
varying_params_zero_10 <- list(
    n = c(20000, 30000, 40000),
    beta_exp_to_out = c(0, 0.025, 0.05),
    gamma_mu_fs = c(0, 0.07),
    gamma_mu_ms = c(0, 0.1),
    gamma_sd_fs = c(0, 0.01),
    gamma_sd_ms = c(0, 0.01)
)
varying_params_zero_20 <- list(
    n = c(20000, 30000, 40000),
    beta_exp_to_out = c(0, 0.025, 0.05),
    gamma_mu_fs = c(0, 0.05),
    gamma_mu_ms = c(0, 0.07),
    gamma_sd_fs = c(0, 0.01),
    gamma_sd_ms = c(0, 0.01)
)
constraints_valid <- list(
    index_constraints = list(
        list(params = c("gamma_mu_fs", "gamma_mu_ms", "gamma_sd_fs", "gamma_sd_ms"), condition = "same_index")
    )
)

param_zero_20 <- create_param_combinations_v2(
    base_params_20,
    varying_params_zero_20,
    constraints = constraints_valid
)
param_zero_10 <- create_param_combinations_v2(
    base_params_10,
    varying_params_zero_10,
    constraints = constraints_valid
)

# 违反 InSide 假设
varying_params_InSide_10 <- list(
    n = c(20000, 30000, 40000),
    beta_exp_to_out = c(0, 0.025, 0.05),
    pi_valid_os = c(0.7, 0.9),
    pi_valid_fs = c(0.7, 0.9),
    pi_valid_ms = c(0.7, 0.9),
    rho_inside_os = c(0.3, 0),
    rho_inside_fs = c(0.3, 0),
    rho_inside_ms = c(0.3, 0),
    gamma_mu_fs = c(0, 0.07),
    gamma_mu_ms = c(0, 0.1),
    gamma_sd_fs = c(0, 0.01),
    gamma_sd_ms = c(0, 0.01)
)
varying_params_InSide_20 <- list(
    n = c(20000, 30000, 40000),
    beta_exp_to_out = c(0, 0.025, 0.05),
    pi_valid_os = c(0.7, 0.9),
    pi_valid_fs = c(0.7, 0.9),
    pi_valid_ms = c(0.7, 0.9),
    rho_inside_os = c(0.3, 0),
    rho_inside_fs = c(0.3, 0),
    rho_inside_ms = c(0.3, 0),
    gamma_mu_fs = c(0, 0.05),
    gamma_mu_ms = c(0, 0.07),
    gamma_sd_fs = c(0, 0.01),
    gamma_sd_ms = c(0, 0.01)
)
constraints_InSide <- list(
    index_constraints = list(
        list(params = c("pi_valid_fs", "pi_valid_ms", "pi_valid_os"), condition = "same_index"),
        list(params = c("rho_inside_fs", "rho_inside_ms", "rho_inside_os"), condition = "same_index"),
        list(params = c("gamma_mu_fs", "gamma_mu_ms", "gamma_sd_fs", "gamma_sd_ms"), condition = "same_index")
    )
)
param_InSide_20 <- create_param_combinations_v2(
    base_params_20, varying_params_InSide_20,
    constraints = constraints_InSide
)
param_InSide_10 <- create_param_combinations_v2(
    base_params_10,
    varying_params_InSide_10,
    constraints = constraints_InSide
)

# 违反 InSide 假设
varying_params2_InSide_10 <- list(
    n = c(20000, 30000, 40000),
    beta_exp_to_out = c(0, 0.025, 0.05),
    pi_valid_os = c(0.7, 0.9),
    rho_inside_os = c(0, 0.3),
    gamma_mu_fs = c(0, 0.07),
    gamma_mu_ms = c(0, 0.1),
    gamma_sd_fs = c(0, 0.01),
    gamma_sd_ms = c(0, 0.01)
)
varying_params2_InSide_20 <- list(
    n = c(20000, 30000, 40000),
    beta_exp_to_out = c(0, 0.025, 0.05),
    pi_valid_os = c(0.7, 0.9),
    rho_inside_os = c(0, 0.3),
    gamma_mu_fs = c(0, 0.05),
    gamma_mu_ms = c(0, 0.07),
    gamma_sd_fs = c(0, 0.01),
    gamma_sd_ms = c(0, 0.01)
)

constraints_InSide <- list(
    index_constraints = list(
        list(
            params = c("gamma_mu_fs", "gamma_mu_ms", "gamma_sd_fs", "gamma_sd_ms"),
            condition = "same_index"
        )
    )
)
param_InSide2_20 <- create_param_combinations_v2(
    base_params_20,
    varying_params2_InSide_20,
    constraints = constraints_InSide
)
param_InSide2_10 <- create_param_combinations_v2(
    base_params_10,
    varying_params2_InSide_10,
    constraints = constraints_InSide
)


# 违反 InSide 假设
varying_params3_InSide_10 <- list(
    n = c(20000, 30000, 40000),
    beta_exp_to_out = c(0, 0.025, 0.05),
    pi_valid_fs = c(0.7, 0.9),
    rho_inside_fs = c(0, 0.3),
    pi_valid_ms = c(0.7, 0.9),
    rho_inside_ms = c(0, 0.3),
    gamma_mu_fs = c(0, 0.07),
    gamma_mu_ms = c(0, 0.1),
    gamma_sd_fs = c(0, 0.01),
    gamma_sd_ms = c(0, 0.01)
)
varying_params3_InSide_20 <- list(
    n = c(20000, 30000, 40000),
    beta_exp_to_out = c(0, 0.025, 0.05),
    pi_valid_fs = c(0.7, 0.9),
    rho_inside_fs = c(0, 0.3),
    pi_valid_ms = c(0.7, 0.9),
    rho_inside_ms = c(0, 0.3),
    gamma_mu_fs = c(0, 0.05),
    gamma_mu_ms = c(0, 0.07),
    gamma_sd_fs = c(0, 0.01),
    gamma_sd_ms = c(0, 0.01)
)
constraints_InSide <- list(
    index_constraints = list(
        list(params = c("pi_valid_fs", "pi_valid_ms"), condition = "same_index"),
        list(params = c("rho_inside_fs", "rho_inside_ms"), condition = "same_index"),
        list(
            params = c("gamma_mu_fs", "gamma_mu_ms", "gamma_sd_fs", "gamma_sd_ms"),
            condition = "same_index"
        )
    )
)
param_InSide3_20 <- create_param_combinations_v2(
    base_params_20,
    varying_params3_InSide_20,
    constraints = constraints_InSide
)
param_InSide3_10 <- create_param_combinations_v2(
    base_params_10,
    varying_params3_InSide_10,
    constraints = constraints_InSide
)
param_list <- c(
    param_zero_10, param_zero_20, param_InSide_20, param_InSide_10,
    param_InSide2_20, param_InSide2_10, param_InSide3_20, param_InSide3_10
)
length(param_list)

if (FALSE) {
    set_triplet_preload(
        sim_function_name = "triplet_family_simulation_once_robust",
        preload_scripts = c("/home/jiahaomai/桌面/cML_family_ver2/统计模拟/MR 模拟（单次）.R"),
        rep_index_arg = NULL # 如果你的单次函数需要知道“第几次”，否则可留空
    )
    hashes <- run_parallel_simulations_v2(
        param_list = param_list,
        n_replications = 1000,
        output_dir = "simulation_f_2",
        mini_batch_size = 1000, # 极小批次
        max_cores_per_batch = 11, # 单核心更安全
        save_frequency = 3, # 频繁保存
        memory_limit_mb = 56000 # 严格内存限制
    )
    test <- summarize_sim_rds("simulation_f_2/param_318b109d5d4c.rds")
    mean(test[[1]]$a_pvalue < 0.05)
}
