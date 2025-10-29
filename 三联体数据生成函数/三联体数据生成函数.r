library(tibble)

generate_mr_trio_data_1 <- function(
# 基本参数
n = 1000, seed = NULL,
# --- 暴露(Exposure)的效应系数 ---
beta_os_to_oe_exp = c(0.2, 0.2), # 子女自身SNP
beta_fs_to_oe_exp = c(0.05, 0.05), # 父亲SNP (遗传叠加)
beta_ms_to_oe_exp = c(0.05, 0.05), # 母亲SNP (遗传叠加)
sigma_confounding_exp = 0.1, # 混杂U的方差
sigma_correlation_exp = 0.1, # 共享环境C的方差
# --- 结局(Outcome)的效应系数 ---
beta_os_to_oe_out = c(0.1, 0.1), # 水平多效性
beta_fs_to_oe_out = c(0.02, 0.1),
beta_ms_to_oe_out = c(0.02, 0.1),
sigma_confounding_out = 0.1, # 混杂U对结局的方差
sigma_correlation_out = 0.1, # 共享环境C对结局的方差
# --- 直接设定的参数 ---
beta_exp_to_out = 0.4, # 因果效应
sigma_lon_sq = 1, # 暴露的独立残差方差 (基准)
sigma_psi_sq = 1, # 结局的独立残差方差 (基准)
# --- 模拟流程控制参数 ---
assortative_mating_strength = 1000) {
  # ===================================================================
  # 1. 初始化和内置辅助函数
  # ===================================================================
  set.seed(seed)
  n_snps <- length(beta_os_to_oe_exp)
  beta_zero_vector <- rep(0, n_snps) # 用于无父代效应的场景

  # --- 内置函数 1: 生成SNP矩阵 (修正了之前缺失的问题) ---
  generate_snp_hwe_matrix <- function(n_samples, n_snps) {
    # 1. 为每一个SNP生成一个在[0.1, 0.5]区间内均匀分布的随机MAF
    #    这将创建一个长度为 n_snps 的向量，每个元素都是一个独立的MAF值
    mafs_per_snp <- runif(n_snps, min = 0.1, max = 0.5)

    # 2. 为rbinom()函数准备概率向量
    #    rbinom需要一个长度为 n_samples * n_snps 的概率向量。
    #    我们使用rep()函数，将每个SNP的MAF重复n_samples次，
    #    这样可以确保同一列（同一个SNP）的所有样本都使用相同的MAF进行抽样。
    prob_vector <- rep(mafs_per_snp, each = n_samples)

    # 3. 使用二项分布生成基因型数据
    #    size=2 代表每个位点有两个等位基因
    genotypes <- rbinom(n_samples * n_snps, size = 2, prob = prob_vector)

    # 4. 将生成的向量重塑为矩阵
    matrix(genotypes, nrow = n_samples, ncol = n_snps)
  }

  # --- 内置函数 2: 模拟减数分裂传递等位基因 ---
  get_transmitted_allele <- function(parent_snps) {
    transmitted_alleles <- parent_snps / 2
    het_positions <- which(parent_snps == 1)
    if (length(het_positions) > 0) {
      transmitted_alleles[het_positions] <- rbinom(length(het_positions), 1, 0.5)
    }
    return(transmitted_alleles)
  }

  # --- 内置函数 3: 生成表型 (暴露/结局) ---
  generate_phenotype <- function(snps, snps_f, snps_m,
                                 beta_o, beta_f, beta_m,
                                 confounder, residual_var,
                                 causal_term = 0) {
    genetic_effect <- snps %*% beta_o +
      snps_f %*% beta_f +
      snps_m %*% beta_m
    residual_effect <- rnorm(nrow(snps), mean = 0, sd = sqrt(residual_var))

    phenotype <- causal_term +
      genetic_effect +
      confounder +
      residual_effect
    return(as.vector(phenotype))
  }

  # --- 内置函数 4: 选型婚配 (修正了对混杂U的处理) ---
  assortative_mating_function <- function(d1, d2, am_strength) {
    n <- nrow(d1$snps)
    # 为排序添加随机噪声
    d1$sort_pheno <- d1$expose + rnorm(n, 0, sd = sqrt(am_strength))
    d2$sort_pheno <- d2$expose + rnorm(n, 0, sd = sqrt(am_strength))

    # 根据加噪的表型排序
    order1 <- order(d1$sort_pheno)
    order2 <- order(d2$sort_pheno)

    # 重新排列d1和d2的所有数据，确保所有个体信息(包括混杂U)被一同洗牌
    d1_sorted <- lapply(d1, function(x) if (is.matrix(x)) x[order1, , drop = FALSE] else x[order1])
    d2_sorted <- lapply(d2, function(x) if (is.matrix(x)) x[order2, , drop = FALSE] else x[order2])

    return(list(d1_sorted, d2_sorted))
  }

  # ===================================================================
  # 2. 生成初始人群和混杂因素
  # ===================================================================
  # 生成n个个体的稳定混杂因素U (会被代际传递和选型婚配影响)
  confounding_exp_pop <- rnorm(n, 0, sd = sqrt(sigma_confounding_exp))
  confounding_out_pop <- rnorm(n, 0, sd = sqrt(sigma_confounding_out))

  # --- 祖父母代 ---
  gpf_data <- list(
    snps = generate_snp_hwe_matrix(n, n_snps),
    confound_exp = confounding_exp_pop, confound_out = confounding_out_pop
  )
  gmf_data <- list(
    snps = generate_snp_hwe_matrix(n, n_snps),
    confound_exp = confounding_exp_pop, confound_out = confounding_out_pop
  )
  gpm_data <- list(
    snps = generate_snp_hwe_matrix(n, n_snps),
    confound_exp = confounding_exp_pop, confound_out = confounding_out_pop
  )
  gmm_data <- list(
    snps = generate_snp_hwe_matrix(n, n_snps),
    confound_exp = confounding_exp_pop, confound_out = confounding_out_pop
  )

  # 为祖父母生成表型 (他们没有父代，所以父代效应为0)
  gpf_data$expose <- generate_phenotype(
    gpf_data$snps,
    gpf_data$snps, gpf_data$snps, beta_os_to_oe_exp,
    beta_zero_vector, beta_zero_vector, gpf_data$confound_exp, sigma_lon_sq
  )
  gmf_data$expose <- generate_phenotype(
    gmf_data$snps,
    gmf_data$snps, gmf_data$snps, beta_os_to_oe_exp,
    beta_zero_vector, beta_zero_vector, gmf_data$confound_exp, sigma_lon_sq
  )
  gpm_data$expose <- generate_phenotype(
    gpm_data$snps,
    gpm_data$snps, gpm_data$snps, beta_os_to_oe_exp,
    beta_zero_vector, beta_zero_vector, gpm_data$confound_exp, sigma_lon_sq
  )
  gmm_data$expose <- generate_phenotype(gmm_data$snps, gmm_data$snps, gmm_data$snps, beta_os_to_oe_exp, beta_zero_vector, beta_zero_vector, gmm_data$confound_exp, sigma_lon_sq)

  # ===================================================================
  # 3. 第一轮选型婚配 (祖父母 -> 父母)
  # ===================================================================
  gpf_gmf_mated <- assortative_mating_function(gpf_data, gmf_data, assortative_mating_strength)
  gpm_gmm_mated <- assortative_mating_function(gpm_data, gmm_data, assortative_mating_strength)

  # --- 父母代 ---
  # 父母继承了祖父母的基因和混杂U (经过了洗牌)
  f_data <- list(
    snps = get_transmitted_allele(gpf_gmf_mated[[1]]$snps) + get_transmitted_allele(gpf_gmf_mated[[2]]$snps),
    confound_exp = gpf_gmf_mated[[1]]$confound_exp, # 继承父系混杂
    confound_out = gpf_gmf_mated[[1]]$confound_out
  )
  m_data <- list(
    snps = get_transmitted_allele(gpm_gmm_mated[[1]]$snps) + get_transmitted_allele(gpm_gmm_mated[[2]]$snps),
    confound_exp = gpm_gmm_mated[[1]]$confound_exp, # 继承母系混杂
    confound_out = gpm_gmm_mated[[1]]$confound_out
  )

  # 为父母生成暴露 (用于他们之间的婚配排序)
  f_data$expose <- generate_phenotype(f_data$snps, gpf_gmf_mated[[1]]$snps, gpf_gmf_mated[[2]]$snps, beta_os_to_oe_exp, beta_fs_to_oe_exp, beta_ms_to_oe_exp, f_data$confound_exp, sigma_lon_sq)
  m_data$expose <- generate_phenotype(m_data$snps, gpm_gmm_mated[[1]]$snps, gpm_gmm_mated[[2]]$snps, beta_os_to_oe_exp, beta_fs_to_oe_exp, beta_ms_to_oe_exp, m_data$confound_exp, sigma_lon_sq)

  # ===================================================================
  # 4. 第二轮选型婚配 (父母 -> 子女)
  # ===================================================================
  f_m_mated <- assortative_mating_function(f_data, m_data, assortative_mating_strength)
  father_final <- f_m_mated[[1]]
  mother_final <- f_m_mated[[2]]

  # --- 子女代 ---
  offspring_snps <- get_transmitted_allele(father_final$snps) + get_transmitted_allele(mother_final$snps)

  # !!! 逻辑修正: 在父母配对完成后，为新家庭生成共享环境C !!!
  correlation_exp_final <- rnorm(n, 0, sd = sqrt(sigma_correlation_exp))
  correlation_out_final <- rnorm(n, 0, sd = sqrt(sigma_correlation_out))

  # ===================================================================
  # 5. 生成最终的暴露和结局数据
  # ===================================================================
  # --- 暴露 ---
  offspring_expose_no_corr <- generate_phenotype(offspring_snps, father_final$snps, mother_final$snps, beta_os_to_oe_exp, beta_fs_to_oe_exp, beta_ms_to_oe_exp, father_final$confound_exp, sigma_lon_sq)
  offspring_expose <- offspring_expose_no_corr + correlation_exp_final

  father_expose <- father_final$expose + correlation_exp_final
  mother_expose <- mother_final$expose + correlation_exp_final

  # --- 结局 ---
  offspring_outcome_no_corr <- generate_phenotype(offspring_snps, father_final$snps, mother_final$snps, beta_os_to_oe_out, beta_fs_to_oe_out, beta_ms_to_oe_out, father_final$confound_out, sigma_psi_sq, causal_term = beta_exp_to_out * offspring_expose)
  offspring_outcome <- offspring_outcome_no_corr + correlation_out_final

  father_outcome <- generate_phenotype(father_final$snps, gpf_gmf_mated[[1]]$snps, gpf_gmf_mated[[2]]$snps, beta_os_to_oe_out, beta_fs_to_oe_out, beta_ms_to_oe_out, father_final$confound_out, sigma_psi_sq, causal_term = beta_exp_to_out * father_expose) + correlation_out_final
  mother_outcome <- generate_phenotype(mother_final$snps, gpm_gmm_mated[[1]]$snps, gpm_gmm_mated[[2]]$snps, beta_os_to_oe_out, beta_fs_to_oe_out, beta_ms_to_oe_out, mother_final$confound_out, sigma_psi_sq, causal_term = beta_exp_to_out * mother_expose) + correlation_out_final

  # ===================================================================
  # 6. 计算各组分的方差解释比例
  # ===================================================================
  # --- 暴露X的方差分解 ---
  var_x_total <- var(offspring_expose)
  var_x_components <- tibble(
    Variable = "Exposure",
    Component = c(
      "Offspring SNPs", "Father SNPs (Nurture)", "Mother SNPs (Nurture)",
      "Confounding (U)", "Shared Environment (C)", "Residual (epsilon)"
    ),
    Variance = c(
      var(offspring_snps %*% beta_os_to_oe_exp),
      var(father_final$snps %*% beta_fs_to_oe_exp),
      var(mother_final$snps %*% beta_ms_to_oe_exp),
      var(father_final$confound_exp),
      var(correlation_exp_final),
      sigma_lon_sq # 使用理论值，因经验值不易直接获得
    )
  )
  var_x_components$Proportion <- var_x_components$Variance / var_x_total

  # --- 结局Y的方差分解 ---
  var_y_total <- var(offspring_outcome)
  var_y_components <- tibble(
    Variable = "Outcome",
    Component = c(
      "Causal Effect of X", "Offspring SNPs (Pleiotropy)", "Father SNPs (Pleiotropy)", "Mother SNPs (Pleiotropy)",
      "Confounding (U)", "Shared Environment (C)", "Residual (psi)"
    ),
    Variance = c(
      var(beta_exp_to_out * offspring_expose),
      var(offspring_snps %*% beta_os_to_oe_out),
      var(father_final$snps %*% beta_fs_to_oe_out),
      var(mother_final$snps %*% beta_ms_to_oe_out),
      var(father_final$confound_out),
      var(correlation_out_final),
      sigma_psi_sq # 使用理论值
    )
  )
  var_y_components$Proportion <- var_y_components$Variance / var_y_total

  variance_explained <- rbind(var_x_components, var_y_components)

  # ===================================================================
  # 7. 最终返回结果
  # ===================================================================
  # --- 创建最终的数据集 (修正了之前data.frame的问题) ---
  final_data <- tibble(
    father_snps = I(father_final$snps),
    mother_snps = I(mother_final$snps),
    offspring_snps = I(offspring_snps),
    father_expose = father_expose,
    mother_expose = mother_expose,
    offspring_expose = offspring_expose,
    father_outcome = father_outcome,
    mother_outcome = mother_outcome,
    offspring_outcome = offspring_outcome
  )

  return(list(
    data = final_data,
    variance_explained = variance_explained
  ))
}

generate_mr_trio_data_new <- function(
# 基本参数
n = 1000, seed = NULL,
# --- 暴露(Exposure)的效应系数 ---
beta_os_to_oe_exp = c(0.2, 0.2), # 子女自身SNP
beta_fs_to_oe_exp = c(0.05, 0.05), # 父亲SNP (遗传叠加)
beta_ms_to_oe_exp = c(0.05, 0.05), # 母亲SNP (遗传叠加)
sigma_confounding_exp = 0.1,       # 混杂U的方差
sigma_correlation_exp = 0.1,       # 共享环境C的方差
# --- 结局(Outcome)的效应系数 ---
beta_os_to_oe_out = c(0.1, 0.1),   # 水平多效性
beta_fs_to_oe_out = c(0.02, 0.1),
beta_ms_to_oe_out = c(0.02, 0.1),
sigma_confounding_out = 0.1,       # 混杂U对结局的方差
sigma_correlation_out = 0.1,       # 共享环境C对结局的方差
# --- 直接设定的参数 ---
beta_exp_to_out = 0.4,             # 因果效应
sigma_lon_sq = 1,                  # 暴露的独立残差方差 (基准)
sigma_psi_sq = 1,                  # 结局的独立残差方差 (基准)
# --- 模拟流程控制参数 ---
assortative_mating_strength = 1000
) {
  # ===================================================================
  # 1. 初始化和内置辅助函数
  # ===================================================================
  set.seed(seed)
  n_snps <- length(beta_os_to_oe_exp)
  beta_zero_vector <- rep(0, n_snps)

  generate_snp_hwe_matrix <- function(n_samples, n_snps) {
    mafs_per_snp <- runif(n_snps, min = 0.1, max = 0.5)
    prob_vector <- rep(mafs_per_snp, each = n_samples)
    genotypes <- rbinom(n_samples * n_snps, size = 2, prob = prob_vector)
    matrix(genotypes, nrow = n_samples, ncol = n_snps)
  }

  get_transmitted_allele <- function(parent_snps) {
    transmitted_alleles <- parent_snps / 2
    het_positions <- which(parent_snps == 1)
    if (length(het_positions) > 0) {
      transmitted_alleles[het_positions] <- rbinom(length(het_positions), 1, 0.5)
    }
    transmitted_alleles
  }

  generate_phenotype <- function(snps, snps_f, snps_m,
                                 beta_o, beta_f, beta_m,
                                 confounder, residual_var,
                                 causal_term = 0) {
    genetic_effect <- snps %*% beta_o +
      snps_f %*% beta_f +
      snps_m %*% beta_m
    residual_effect <- rnorm(nrow(snps), mean = 0, sd = sqrt(residual_var))
    as.vector(causal_term +
                genetic_effect +
                confounder +
                residual_effect)
  }

  # 噪声强度（越大越接近完美同质婚配；<=0 近似随机）
  noise_sd <- if (assortative_mating_strength <= 0) 1e6 else 1 / sqrt(assortative_mating_strength)

  # ===================================================================
  # 2. 生成祖父母代 & 在祖父母层面进行选型婚配
  # ===================================================================
  # 生成四组祖父母的 SNP
  gpf_data <- list(snps = generate_snp_hwe_matrix(n, n_snps)) # 父亲的父亲（爷爷）
  gmf_data <- list(snps = generate_snp_hwe_matrix(n, n_snps)) # 父亲的母亲（奶奶）
  gpm_data <- list(snps = generate_snp_hwe_matrix(n, n_snps)) # 母亲的父亲（外公）
  gmm_data <- list(snps = generate_snp_hwe_matrix(n, n_snps)) # 母亲的母亲（外婆）

  # 为祖父母生成“用于配对的暴露表型”（仅依赖自身）
  zeros <- matrix(0, nrow = n, ncol = n_snps)
  conf_gpf <- rnorm(n, 0, sqrt(sigma_confounding_exp))
  conf_gmf <- rnorm(n, 0, sqrt(sigma_confounding_exp))
  conf_gpm <- rnorm(n, 0, sqrt(sigma_confounding_exp))
  conf_gmm <- rnorm(n, 0, sqrt(sigma_confounding_exp))

  gpf_exp <- generate_phenotype(gpf_data$snps, zeros, zeros,
                                beta_os_to_oe_exp, beta_zero_vector, beta_zero_vector,
                                conf_gpf, sigma_lon_sq)
  gmf_exp <- generate_phenotype(gmf_data$snps, zeros, zeros,
                                beta_os_to_oe_exp, beta_zero_vector, beta_zero_vector,
                                conf_gmf, sigma_lon_sq)

  gpm_exp <- generate_phenotype(gpm_data$snps, zeros, zeros,
                                beta_os_to_oe_exp, beta_zero_vector, beta_zero_vector,
                                conf_gpm, sigma_lon_sq)
  gmm_exp <- generate_phenotype(gmm_data$snps, zeros, zeros,
                                beta_os_to_oe_exp, beta_zero_vector, beta_zero_vector,
                                conf_gmm, sigma_lon_sq)

  # --- 父系祖辈（爷爷-奶奶）同质婚配 ---
  idx_gpf <- order(as.numeric(scale(gpf_exp)))
  idx_gmf <- order(as.numeric(scale(gmf_exp)) + rnorm(n, 0, noise_sd))

  paired_gmf_index <- integer(n)
  paired_gmf_index[idx_gpf] <- idx_gmf

  gmf_data$snps <- gmf_data$snps[paired_gmf_index, , drop = FALSE]
  gmf_exp <- gmf_exp[paired_gmf_index]
  conf_gmf <- conf_gmf[paired_gmf_index]

  # --- 母系祖辈（外公-外婆）同质婚配 ---
  idx_gpm <- order(as.numeric(scale(gpm_exp)))
  idx_gmm <- order(as.numeric(scale(gmm_exp)) + rnorm(n, 0, noise_sd))

  paired_gmm_index <- integer(n)
  paired_gmm_index[idx_gpm] <- idx_gmm

  gmm_data$snps <- gmm_data$snps[paired_gmm_index, , drop = FALSE]
  gmm_exp <- gmm_exp[paired_gmm_index]
  conf_gmm <- conf_gmm[paired_gmm_index]

  # ===================================================================
  # 3. 父母代（由已配对的祖父母“生”出来）
  # ===================================================================
  confounding_exp_o <- rnorm(n, 0, sd = sqrt(sigma_confounding_exp))
  confounding_exp_f <- rnorm(n, 0, sd = sqrt(sigma_confounding_exp))
  confounding_exp_m <- rnorm(n, 0, sd = sqrt(sigma_confounding_exp))

  f_data <- list(snps = get_transmitted_allele(gpf_data$snps) + get_transmitted_allele(gmf_data$snps))
  m_data <- list(snps = get_transmitted_allele(gpm_data$snps) + get_transmitted_allele(gmm_data$snps))

  # 父母暴露（用于父母层面的二次配对）
  f_data$expose <- generate_phenotype(f_data$snps, gpf_data$snps, gmf_data$snps,
                                      beta_os_to_oe_exp, beta_fs_to_oe_exp, beta_ms_to_oe_exp,
                                      confounding_exp_f, sigma_lon_sq)
  m_data$expose <- generate_phenotype(m_data$snps, gpm_data$snps, gmm_data$snps,
                                      beta_os_to_oe_exp, beta_fs_to_oe_exp, beta_ms_to_oe_exp,
                                      confounding_exp_m, sigma_lon_sq)

  # ===================================================================
  # 3.5 父母层面的同质婚配（与你之前版本一致）
  # ===================================================================
  f_exp_z <- as.numeric(scale(f_data$expose))
  m_exp_z <- as.numeric(scale(m_data$expose))

  idx_f <- order(f_exp_z)
  idx_m <- order(m_exp_z + rnorm(n, mean = 0, sd = noise_sd))

  paired_m_index <- integer(n)
  paired_m_index[idx_f] <- idx_m

  m_data$snps <- m_data$snps[paired_m_index, , drop = FALSE]
  m_data$expose <- m_data$expose[paired_m_index]
  confounding_exp_m <- confounding_exp_m[paired_m_index]
  gpm_data$snps <- gpm_data$snps[paired_m_index, , drop = FALSE]
  gmm_data$snps <- gmm_data$snps[paired_m_index, , drop = FALSE]

  # ===================================================================
  # 4. 形成子代
  # ===================================================================
  offspring_snps <- get_transmitted_allele(f_data$snps) + get_transmitted_allele(m_data$snps)

  # 家庭共享环境（在配对完成后生成）
  correlation_exp_final <- rnorm(n, 0, sd = sqrt(sigma_correlation_exp))
  correlation_out_final <- rnorm(n, 0, sd = sqrt(sigma_correlation_out))

  # ===================================================================
  # 5. 生成最终的暴露和结局
  # ===================================================================
  offspring_expose_no_corr <- generate_phenotype(offspring_snps, f_data$snps, m_data$snps,
                                                 beta_os_to_oe_exp, beta_fs_to_oe_exp, beta_ms_to_oe_exp,
                                                 confounding_exp_o, sigma_lon_sq)
  offspring_expose <- offspring_expose_no_corr + correlation_exp_final

  father_expose <- f_data$expose + correlation_exp_final
  mother_expose <- m_data$expose + correlation_exp_final

  offspring_outcome_no_corr <- generate_phenotype(offspring_snps, f_data$snps, m_data$snps,
                                                  beta_os_to_oe_out, beta_fs_to_oe_out, beta_ms_to_oe_out,
                                                  confounding_exp_o, sigma_psi_sq,
                                                  causal_term = beta_exp_to_out * offspring_expose)
  offspring_outcome <- offspring_outcome_no_corr + correlation_out_final

  father_outcome <- generate_phenotype(f_data$snps, gpf_data$snps, gmf_data$snps,
                                       beta_os_to_oe_out, beta_fs_to_oe_out, beta_ms_to_oe_out,
                                       confounding_exp_f, sigma_psi_sq,
                                       causal_term = beta_exp_to_out * father_expose) + correlation_out_final
  mother_outcome <- generate_phenotype(m_data$snps, gpm_data$snps, gmm_data$snps,
                                       beta_os_to_oe_out, beta_fs_to_oe_out, beta_ms_to_oe_out,
                                       confounding_exp_m, sigma_psi_sq,
                                       causal_term = beta_exp_to_out * mother_expose) + correlation_out_final

  # ===================================================================
  # 6. 返回
  # ===================================================================
  final_data <- tibble::tibble(
    father_snps = I(f_data$snps),
    mother_snps = I(m_data$snps),
    offspring_snps = I(offspring_snps),
    father_expose = father_expose,
    mother_expose = mother_expose,
    offspring_expose = offspring_expose,
    father_outcome = father_outcome,
    mother_outcome = mother_outcome,
    offspring_outcome = offspring_outcome
  )

  list(data = final_data)
}

generate_mr_trio_data <- function(
# 基本参数
n = 1000, seed = NULL,
# --- 暴露(Exposure)的效应系数 ---
beta_os_to_oe_exp = c(0.2, 0.2), # 子女自身SNP
beta_fs_to_oe_exp = c(0.05, 0.05), # 父亲SNP (遗传叠加)
beta_ms_to_oe_exp = c(0.05, 0.05), # 母亲SNP (遗传叠加)
sigma_confounding_exp = 0.1,       # 混杂U的方差
sigma_correlation_exp = 0.1,       # 共享环境C的方差
# --- 结局(Outcome)的效应系数 ---
beta_os_to_oe_out = c(0.1, 0.1),   # 水平多效性
beta_fs_to_oe_out = c(0.02, 0.1),
beta_ms_to_oe_out = c(0.02, 0.1),
sigma_confounding_out = 0.1,       # 混杂U对结局的方差
sigma_correlation_out = 0.1,       # 共享环境C对结局的方差
# --- 直接设定的参数 ---
beta_exp_to_out = 0.4,             # 因果效应
sigma_lon_sq = 1,                  # 暴露的独立残差方差 (基准)
sigma_psi_sq = 1,                  # 结局的独立残差方差 (基准)
# --- 模拟流程控制参数（老参数，沿用） ---
assortative_mating_strength = 1000,
# ===== 新增：是否启用跨性状 & 方向（最小侵入式改动） =====
am_cross_trait = TRUE,
am_cross_direction = c("Fexp_Mout", "Fout_Mexp")[1]
) {
  # ===================================================================
  # 1. 初始化和内置辅助函数
  # ===================================================================
  set.seed(seed)
  n_snps <- length(beta_os_to_oe_exp)
  beta_zero_vector <- rep(0, n_snps)
  .z <- function(x) { s <- stats::sd(x); if (is.na(s) || s == 0) rep(0, length(x)) else as.numeric(scale(x)) }

  generate_snp_hwe_matrix <- function(n_samples, n_snps) {
    mafs_per_snp <- runif(n_snps, min = 0.1, max = 0.5)
    prob_vector <- rep(mafs_per_snp, each = n_samples)
    genotypes <- rbinom(n_samples * n_snps, size = 2, prob = prob_vector)
    matrix(genotypes, nrow = n_samples, ncol = n_snps)
  }

  get_transmitted_allele <- function(parent_snps) {
    transmitted_alleles <- parent_snps / 2
    het_positions <- which(parent_snps == 1)
    if (length(het_positions) > 0) {
      transmitted_alleles[het_positions] <- rbinom(length(het_positions), 1, 0.5)
    }
    transmitted_alleles
  }

  generate_phenotype <- function(snps, snps_f, snps_m,
                                 beta_o, beta_f, beta_m,
                                 confounder, residual_var,
                                 causal_term = 0) {
    genetic_effect <- snps %*% beta_o +
      snps_f %*% beta_f +
      snps_m %*% beta_m
    residual_effect <- rnorm(nrow(snps), mean = 0, sd = sqrt(residual_var))
    as.vector(causal_term +
                genetic_effect +
                confounder +
                residual_effect)
  }

  # 噪声强度（越大越接近完美同质；<=0 近似随机）。保持与旧逻辑一致：只给母方加微噪声
  noise_sd <- if (assortative_mating_strength <= 0) 1e6 else 1 / sqrt(assortative_mating_strength)

  # ===================================================================
  # 2. 生成祖父母代 & 祖父母层配对（已支持跨性状）
  # ===================================================================
  # 生成四组祖父母的 SNP
  gpf_data <- list(snps = generate_snp_hwe_matrix(n, n_snps)) # 父亲的父亲（爷爷）
  gmf_data <- list(snps = generate_snp_hwe_matrix(n, n_snps)) # 父亲的母亲（奶奶）
  gpm_data <- list(snps = generate_snp_hwe_matrix(n, n_snps)) # 母亲的父亲（外公）
  gmm_data <- list(snps = generate_snp_hwe_matrix(n, n_snps)) # 母亲的母亲（外婆）

  # 祖辈层：暴露（仅依赖自身 SNP）
  zeros <- matrix(0, nrow = n, ncol = n_snps)
  conf_gpf <- rnorm(n, 0, sqrt(sigma_confounding_exp))
  conf_gmf <- rnorm(n, 0, sqrt(sigma_confounding_exp))
  conf_gpm <- rnorm(n, 0, sqrt(sigma_confounding_exp))
  conf_gmm <- rnorm(n, 0, sqrt(sigma_confounding_exp))

  gpf_exp <- generate_phenotype(gpf_data$snps, zeros, zeros,
                                beta_os_to_oe_exp, beta_zero_vector, beta_zero_vector,
                                conf_gpf, sigma_lon_sq)
  gmf_exp <- generate_phenotype(gmf_data$snps, zeros, zeros,
                                beta_os_to_oe_exp, beta_zero_vector, beta_zero_vector,
                                conf_gmf, sigma_lon_sq)
  gpm_exp <- generate_phenotype(gpm_data$snps, zeros, zeros,
                                beta_os_to_oe_exp, beta_zero_vector, beta_zero_vector,
                                conf_gpm, sigma_lon_sq)
  gmm_exp <- generate_phenotype(gmm_data$snps, zeros, zeros,
                                beta_os_to_oe_exp, beta_zero_vector, beta_zero_vector,
                                conf_gmm, sigma_lon_sq)

  # 祖辈层：proto outcome（不含共享环境，残差=0；为跨性状配对提供“结局秩”）
  # 这里复用各自的 conf_*，让 U 同时作用于 E & Y（与你父母层做法保持一致）
  gpf_out_proto <- generate_phenotype(gpf_data$snps, zeros, zeros,
                                      beta_os_to_oe_out, beta_zero_vector, beta_zero_vector,
                                      conf_gpf, residual_var = 0,
                                      causal_term = beta_exp_to_out * gpf_exp)
  gmf_out_proto <- generate_phenotype(gmf_data$snps, zeros, zeros,
                                      beta_os_to_oe_out, beta_zero_vector, beta_zero_vector,
                                      conf_gmf, residual_var = 0,
                                      causal_term = beta_exp_to_out * gmf_exp)
  gpm_out_proto <- generate_phenotype(gpm_data$snps, zeros, zeros,
                                      beta_os_to_oe_out, beta_zero_vector, beta_zero_vector,
                                      conf_gpm, residual_var = 0,
                                      causal_term = beta_exp_to_out * gpm_exp)
  gmm_out_proto <- generate_phenotype(gmm_data$snps, zeros, zeros,
                                      beta_os_to_oe_out, beta_zero_vector, beta_zero_vector,
                                      conf_gmm, residual_var = 0,
                                      causal_term = beta_exp_to_out * gmm_exp)

  # --- 父系祖辈（爷爷-奶奶）配对 ---
  if (!am_cross_trait) {
    # 旧逻辑：暴露↔暴露
    idx_gpf <- order(.z(gpf_exp))
    idx_gmf <- order(.z(gmf_exp) + rnorm(n, 0, noise_sd))
  } else {
    am_cross_direction <- match.arg(am_cross_direction)
    if (am_cross_direction == "Fexp_Mout") {
      idx_gpf <- order(.z(gpf_exp))
      idx_gmf <- order(.z(gmf_out_proto) + rnorm(n, 0, noise_sd))
    } else { # "Fout_Mexp"
      idx_gpf <- order(.z(gpf_out_proto) + rnorm(n, mean = 0, sd = noise_sd))
      idx_gmf <- order(.z(gmf_exp) + rnorm(n, 0, noise_sd))
    }
  }
  paired_gmf_index <- integer(n); paired_gmf_index[idx_gpf] <- idx_gmf
  gmf_data$snps <- gmf_data$snps[paired_gmf_index, , drop = FALSE]
  gmf_exp <- gmf_exp[paired_gmf_index]
  conf_gmf <- conf_gmf[paired_gmf_index]
  # （proto可不保留；若调试需要，可一并重排）
  # gmf_out_proto <- gmf_out_proto[paired_gmf_index]

  # --- 母系祖辈（外公-外婆）配对 ---
  if (!am_cross_trait) {
    # 旧逻辑：暴露↔暴露
    idx_gpm <- order(.z(gpm_exp))
    idx_gmm <- order(.z(gmm_exp) + rnorm(n, 0, noise_sd))
  } else {
    if (am_cross_direction == "Fexp_Mout") {
      idx_gpm <- order(.z(gpm_exp))
      idx_gmm <- order(.z(gmm_out_proto) + rnorm(n, 0, noise_sd))
    } else { # "Fout_Mexp"
      idx_gpm <- order(.z(gpm_out_proto) + rnorm(n, mean = 0, sd = noise_sd))
      idx_gmm <- order(.z(gmm_exp) + rnorm(n, 0, noise_sd))
    }
  }
  paired_gmm_index <- integer(n); paired_gmm_index[idx_gpm] <- idx_gmm
  gmm_data$snps <- gmm_data$snps[paired_gmm_index, , drop = FALSE]
  gmm_exp <- gmm_exp[paired_gmm_index]
  conf_gmm <- conf_gmm[paired_gmm_index]
  # gmm_out_proto <- gmm_out_proto[paired_gmm_index]

  # ===================================================================
  # 3. 父母代（由已配对的祖父母“生”出来）
  # ===================================================================
  confounding_exp_o <- rnorm(n, 0, sd = sqrt(sigma_confounding_exp))
  confounding_exp_f <- rnorm(n, 0, sd = sqrt(sigma_confounding_exp))
  confounding_exp_m <- rnorm(n, 0, sd = sqrt(sigma_confounding_exp))

  f_data <- list(snps = get_transmitted_allele(gpf_data$snps) + get_transmitted_allele(gmf_data$snps))
  m_data <- list(snps = get_transmitted_allele(gpm_data$snps) + get_transmitted_allele(gmm_data$snps))

  # 父母暴露（用于父母层面的配对/或作为因果项）
  f_data$expose <- generate_phenotype(f_data$snps, gpf_data$snps, gmf_data$snps,
                                      beta_os_to_oe_exp, beta_fs_to_oe_exp, beta_ms_to_oe_exp,
                                      confounding_exp_f, sigma_lon_sq)
  m_data$expose <- generate_phenotype(m_data$snps, gpm_data$snps, gmm_data$snps,
                                      beta_os_to_oe_exp, beta_fs_to_oe_exp, beta_ms_to_oe_exp,
                                      confounding_exp_m, sigma_lon_sq)

  # ===================================================================
  # 3.5 父母层配对（已支持跨性状）
  # ===================================================================
  if (!am_cross_trait) {
    # ---- 同质（暴露↔暴露）：与你旧代码完全一致 ----
    f_exp_z <- .z(f_data$expose)
    m_exp_z <- .z(m_data$expose)
    idx_f <- order(f_exp_z)
    idx_m <- order(m_exp_z + rnorm(n, mean = 0, sd = noise_sd))
    paired_m_index <- integer(n); paired_m_index[idx_f] <- idx_m
  } else {
    # “proto outcome”（不含共享环境；残差=0）
    f_out_proto <- generate_phenotype(f_data$snps, gpf_data$snps, gmf_data$snps,
                                      beta_os_to_oe_out, beta_fs_to_oe_out, beta_ms_to_oe_out,
                                      confounding_exp_f, residual_var = 0,
                                      causal_term = beta_exp_to_out * f_data$expose)
    m_out_proto <- generate_phenotype(m_data$snps, gpm_data$snps, gmm_data$snps,
                                      beta_os_to_oe_out, beta_fs_to_oe_out, beta_ms_to_oe_out,
                                      confounding_exp_m, residual_var = 0,
                                      causal_term = beta_exp_to_out * m_data$expose)

    am_cross_direction <- match.arg(am_cross_direction)
    if (am_cross_direction == "Fexp_Mout") {
      f_rank <- .z(f_data$expose)
      m_rank <- .z(m_out_proto) + rnorm(n, mean = 0, sd = noise_sd)   # 仅母方加微噪声（与旧逻辑一致）
    } else { # "Fout_Mexp"
      f_rank <- .z(f_out_proto) + rnorm(n, mean = 0, sd = noise_sd)
      m_rank <- .z(m_data$expose) + rnorm(n, mean = 0, sd = noise_sd)
    }
    idx_f <- order(f_rank)
    idx_m <- order(m_rank)
    paired_m_index <- integer(n); paired_m_index[idx_f] <- idx_m
  }

  # 应用父母配对置换到母系及其祖辈
  m_data$snps <- m_data$snps[paired_m_index, , drop = FALSE]
  m_data$expose <- m_data$expose[paired_m_index]
  confounding_exp_m <- confounding_exp_m[paired_m_index]
  gpm_data$snps <- gpm_data$snps[paired_m_index, , drop = FALSE]
  gmm_data$snps <- gmm_data$snps[paired_m_index, , drop = FALSE]

  # ===================================================================
  # 4. 形成子代
  # ===================================================================
  offspring_snps <- get_transmitted_allele(f_data$snps) + get_transmitted_allele(m_data$snps)

  # 家庭共享环境（在配对完成后生成）
  correlation_exp_final <- rnorm(n, 0, sd = sqrt(sigma_correlation_exp))
  correlation_out_final <- rnorm(n, 0, sd = sqrt(sigma_correlation_out))

  # ===================================================================
  # 5. 生成最终的暴露和结局
  # ===================================================================
  offspring_expose_no_corr <- generate_phenotype(offspring_snps, f_data$snps, m_data$snps,
                                                 beta_os_to_oe_exp, beta_fs_to_oe_exp, beta_ms_to_oe_exp,
                                                 confounding_exp_o, sigma_lon_sq)
  offspring_expose <- offspring_expose_no_corr + correlation_exp_final

  father_expose <- f_data$expose + correlation_exp_final
  mother_expose <- m_data$expose + correlation_exp_final

  offspring_outcome_no_corr <- generate_phenotype(offspring_snps, f_data$snps, m_data$snps,
                                                  beta_os_to_oe_out, beta_fs_to_oe_out, beta_ms_to_oe_out,
                                                  confounding_exp_o, sigma_psi_sq,
                                                  causal_term = beta_exp_to_out * offspring_expose)
  offspring_outcome <- offspring_outcome_no_corr + correlation_out_final

  father_outcome <- generate_phenotype(f_data$snps, gpf_data$snps, gmf_data$snps,
                                       beta_os_to_oe_out, beta_fs_to_oe_out, beta_ms_to_oe_out,
                                       confounding_exp_f, sigma_psi_sq,
                                       causal_term = beta_exp_to_out * father_expose) + correlation_out_final
  mother_outcome <- generate_phenotype(m_data$snps, gpm_data$snps, gmm_data$snps,
                                       beta_os_to_oe_out, beta_fs_to_oe_out, beta_ms_to_oe_out,
                                       confounding_exp_m, sigma_psi_sq,
                                       causal_term = beta_exp_to_out * mother_expose) + correlation_out_final

  # ===================================================================
  # 6. 返回
  # ===================================================================
  final_data <- tibble::tibble(
    father_snps = I(f_data$snps),
    mother_snps = I(m_data$snps),
    offspring_snps = I(offspring_snps),
    father_expose = father_expose,
    mother_expose = mother_expose,
    offspring_expose = offspring_expose,
    father_outcome = father_outcome,
    mother_outcome = mother_outcome,
    offspring_outcome = offspring_outcome
  )

  list(data = final_data)
}

generate_mr_trio_data_am <- function(
# 基本参数
n = 1000, seed = NULL,
# --- 暴露(Exposure)的效应系数 ---
beta_os_to_oe_exp = c(0.2, 0.2), # 子女自身SNP
beta_fs_to_oe_exp = c(0.05, 0.05), # 父亲SNP (遗传叠加)
beta_ms_to_oe_exp = c(0.05, 0.05), # 母亲SNP (遗传叠加)
sigma_confounding_exp = 0.1, # 混杂U的方差
sigma_correlation_exp = 0.1, # 共享环境C的方差
# --- 结局(Outcome)的效应系数 ---
beta_os_to_oe_out = c(0.1, 0.1), # 水平多效性
beta_fs_to_oe_out = c(0.02, 0.1),
beta_ms_to_oe_out = c(0.02, 0.1),
sigma_confounding_out = 0.1, # 混杂U对结局的方差
sigma_correlation_out = 0.1, # 共享环境C对结局的方差
# --- 直接设定的参数 ---
beta_exp_to_out = 0.4, # 因果效应
sigma_lon_sq = 1, # 暴露的独立残差方差 (基准)
sigma_psi_sq = 1, # 结局的独立残差方差 (基准)
# --- 模拟流程控制参数 ---
assortative_mating_strength = 1000) {
  # ===================================================================
  # 1. 初始化和内置辅助函数
  # ===================================================================
  set.seed(seed)
  n_snps <- length(beta_os_to_oe_exp)
  beta_zero_vector <- rep(0, n_snps) # 用于无父代效应的场景

  # --- 内置函数 1: 生成SNP矩阵 (修正了之前缺失的问题) ---
  generate_snp_hwe_matrix <- function(n_samples, n_snps) {
    # 1. 为每一个SNP生成一个在[0.1, 0.5]区间内均匀分布的随机MAF
    #    这将创建一个长度为 n_snps 的向量，每个元素都是一个独立的MAF值
    mafs_per_snp <- runif(n_snps, min = 0.1, max = 0.5)

    # 2. 为rbinom()函数准备概率向量
    #    rbinom需要一个长度为 n_samples * n_snps 的概率向量。
    #    我们使用rep()函数，将每个SNP的MAF重复n_samples次，
    #    这样可以确保同一列（同一个SNP）的所有样本都使用相同的MAF进行抽样。
    prob_vector <- rep(mafs_per_snp, each = n_samples)

    # 3. 使用二项分布生成基因型数据
    #    size=2 代表每个位点有两个等位基因
    genotypes <- rbinom(n_samples * n_snps, size = 2, prob = prob_vector)

    # 4. 将生成的向量重塑为矩阵
    matrix(genotypes, nrow = n_samples, ncol = n_snps)
  }

  # --- 内置函数 2: 模拟减数分裂传递等位基因 ---
  get_transmitted_allele <- function(parent_snps) {
    transmitted_alleles <- parent_snps / 2
    het_positions <- which(parent_snps == 1)
    if (length(het_positions) > 0) {
      transmitted_alleles[het_positions] <- rbinom(length(het_positions), 1, 0.5)
    }
    return(transmitted_alleles)
  }

  # --- 内置函数 3: 生成表型 (暴露/结局) ---
  generate_phenotype <- function(snps, snps_f, snps_m,
                                 beta_o, beta_f, beta_m,
                                 confounder, residual_var,
                                 causal_term = 0) {
    genetic_effect <- snps %*% beta_o +
      snps_f %*% beta_f +
      snps_m %*% beta_m
    residual_effect <- rnorm(nrow(snps), mean = 0, sd = sqrt(residual_var))

    phenotype <- causal_term +
      genetic_effect +
      confounder +
      residual_effect
    return(as.vector(phenotype))
  }

  # ===================================================================
  # 2. 生成初始人群和混杂因素
  # ===================================================================
  # 生成n个个体的稳定混杂因素U (会被代际传递和选型婚配影响)
  confounding_exp_o <- rnorm(n, 0, sd = sqrt(sigma_confounding_exp))
  confounding_exp_f <- rnorm(n, 0, sd = sqrt(sigma_confounding_exp))
  confounding_exp_m <- rnorm(n, 0, sd = sqrt(sigma_confounding_exp))

  # --- 祖父母代 ---
  gpf_data <- list(
    snps = generate_snp_hwe_matrix(n, n_snps)
  )
  gmf_data <- list(
    snps = generate_snp_hwe_matrix(n, n_snps)
  )
  gpm_data <- list(
    snps = generate_snp_hwe_matrix(n, n_snps)
  )
  gmm_data <- list(
    snps = generate_snp_hwe_matrix(n, n_snps)
  )


  # ===================================================================
  # 3. 第一轮选型婚配 (祖父母 -> 父母)
  # ===================================================================

  # --- 父母代 ---
  # 父母继承了祖父母的基因和混杂U (经过了洗牌)
  f_data <- list(
    snps = get_transmitted_allele(gpf_data$snps) + get_transmitted_allele(gmf_data$snps)
  )
  m_data <- list(
    snps = get_transmitted_allele(gpm_data$snps) + get_transmitted_allele(gmm_data$snps)
  )

  # 为父母生成暴露 (用于他们之间的婚配排序)
  f_data$expose <- generate_phenotype(f_data$snps, gpf_data$snps, gmf_data$snps, beta_os_to_oe_exp, beta_fs_to_oe_exp, beta_ms_to_oe_exp, confounding_exp_f, sigma_lon_sq)
  m_data$expose <- generate_phenotype(m_data$snps, gpm_data$snps, gmm_data$snps, beta_os_to_oe_exp, beta_fs_to_oe_exp, beta_ms_to_oe_exp, confounding_exp_m, sigma_lon_sq)

  # ===================================================================
  # 4. 第二轮选型婚配 (父母 -> 子女)
  # ===================================================================

  # --- 子女代 ---
  offspring_snps <- get_transmitted_allele(f_data$snps) + get_transmitted_allele(m_data$snps)

  # !!! 逻辑修正: 在父母配对完成后，为新家庭生成共享环境C !!!
  correlation_exp_final <- rnorm(n, 0, sd = sqrt(sigma_correlation_exp))
  correlation_out_final <- rnorm(n, 0, sd = sqrt(sigma_correlation_out))

  # ===================================================================
  # 5. 生成最终的暴露和结局数据
  # ===================================================================
  # --- 暴露 ---
  offspring_expose_no_corr <- generate_phenotype(offspring_snps, f_data$snps, m_data$snps, beta_os_to_oe_exp, beta_fs_to_oe_exp, beta_ms_to_oe_exp, confounding_exp_o, sigma_lon_sq)
  offspring_expose <- offspring_expose_no_corr + correlation_exp_final

  father_expose <- f_data$expose + correlation_exp_final
  mother_expose <- m_data$expose + correlation_exp_final

  # --- 结局 ---
  offspring_outcome_no_corr <- generate_phenotype(offspring_snps, f_data$snps, m_data$snps, beta_os_to_oe_out, beta_fs_to_oe_out, beta_ms_to_oe_out, confounding_exp_o, sigma_psi_sq, causal_term = beta_exp_to_out * offspring_expose)
  offspring_outcome <- offspring_outcome_no_corr + correlation_out_final

  father_outcome <- generate_phenotype(f_data$snps, gpf_data$snps, gmf_data$snps, beta_os_to_oe_out, beta_fs_to_oe_out, beta_ms_to_oe_out, confounding_exp_f, sigma_psi_sq, causal_term = beta_exp_to_out * father_expose) + correlation_out_final
  mother_outcome <- generate_phenotype(m_data$snps, gpm_data$snps, gmm_data$snps, beta_os_to_oe_out, beta_fs_to_oe_out, beta_ms_to_oe_out, confounding_exp_m, sigma_psi_sq, causal_term = beta_exp_to_out * mother_expose) + correlation_out_final


  # ===================================================================
  # 7. 最终返回结果
  # ===================================================================
  # --- 创建最终的数据集 (修正了之前data.frame的问题) ---
  final_data <- tibble(
    father_snps = f_data$snps,
    mother_snps = m_data$snps,
    offspring_snps = I(offspring_snps),
    father_expose = father_expose,
    mother_expose = mother_expose,
    offspring_expose = offspring_expose,
    father_outcome = father_outcome,
    mother_outcome = mother_outcome,
    offspring_outcome = offspring_outcome
  )

  return(list(
    data = final_data
  ))
}

# %% 系数计算函数

generate_mr_trio_data_matrix_ultra <- function(
# 基本参数
n = 1000, seed = NULL,
# --- 暴露(Exposure)的效应系数 ---
beta_os_to_oe_exp = c(0.2, 0.2), # 子女自身SNP
beta_fs_to_oe_exp = c(0.05, 0.05), # 父亲SNP (遗传叠加)
beta_ms_to_oe_exp = c(0.05, 0.05), # 母亲SNP (遗传叠加)
sigma_confounding_exp = 0.1, # 混杂U的方差
sigma_correlation_exp = 0.1, # 共享环境C的方差
# --- 暴露(Exposure)的效应系数（异质性） ---
h_beta_os_to_oe_exp = c(0.2, 0.2), # 子女自身SNP
h_beta_fs_to_oe_exp = c(0.05, 0.05), # 父亲SNP (遗传叠加)
h_beta_ms_to_oe_exp = c(0.05, 0.05), # 母亲SNP (遗传叠加)
# --- 结局(Outcome)的效应系数 ---
beta_os_to_oe_out = c(0.1, 0.1), # 水平多效性
beta_fs_to_oe_out = c(0.02, 0.1),
beta_ms_to_oe_out = c(0.02, 0.1),
sigma_confounding_out = 0.1, # 混杂U对结局的方差
sigma_correlation_out = 0.1, # 共享环境C对结局的方差
# --- 直接设定的参数 ---
beta_exp_to_out = 0.4, # 因果效应
sigma_lon_sq = 1, # 暴露的独立残差方差 (基准)
sigma_psi_sq = 1, # 结局的独立残差方差 (基准)
# --- 模拟流程控制参数 ---
assortative_mating_strength = 1000,
# ===== 新增：是否启用跨性状 & 方向（最小侵入式改动） =====
am_cross_trait = TRUE,
am_cross_direction = c("Fexp_Mout", "Fout_Mexp")[1]) {
  # --- 1. 参数长度自动调整 (新增功能) ---
  # 确定目标长度（以 beta_os_to_oe_exp 为基准）
  target_length <- length(beta_os_to_oe_exp)

  # 定义需要调整长度的向量参数及其当前值
  vector_params <- list(
    beta_fs_to_oe_exp = beta_fs_to_oe_exp,
    beta_ms_to_oe_exp = beta_ms_to_oe_exp,
    h_beta_os_to_oe_exp = h_beta_os_to_oe_exp,
    h_beta_fs_to_oe_exp = h_beta_fs_to_oe_exp,
    h_beta_ms_to_oe_exp = h_beta_ms_to_oe_exp,
    beta_os_to_oe_out = beta_os_to_oe_out,
    beta_fs_to_oe_out = beta_fs_to_oe_out,
    beta_ms_to_oe_out = beta_ms_to_oe_out
  )

  # 对每个向量参数进行长度调整
  adjusted_params <- list()
  adjusted_params$beta_os_to_oe_exp <- beta_os_to_oe_exp # 基准参数保持不变

  for (param_name in names(vector_params)) {
    current_vec <- vector_params[[param_name]]
    current_length <- length(current_vec)

    if (current_length < target_length) {
      # 用最后一个值填补到目标长度
      last_value <- current_vec[current_length]
      extended_vec <- c(current_vec, rep(last_value, target_length - current_length))
      adjusted_params[[param_name]] <- extended_vec
      message(paste("  -", param_name, "从长度", current_length, "扩展到", target_length))
    } else if (current_length > target_length) {
      # 如果长度超过目标，截断到目标长度
      adjusted_params[[param_name]] <- current_vec[1:target_length]
      message(paste("  -", param_name, "从长度", current_length, "截断到", target_length))
    } else {
      # 长度相等，保持不变
      adjusted_params[[param_name]] <- current_vec
    }
  }

  # --- 2. 生成两个数据 ---

  data_exp <- generate_mr_trio_data(
    # 基本参数
    n = n, seed = seed,
    # --- 暴露(Exposure)的效应系数 ---
    beta_os_to_oe_exp = adjusted_params$beta_os_to_oe_exp, # 子女自身SNP
    beta_fs_to_oe_exp = adjusted_params$beta_fs_to_oe_exp, # 父亲SNP (遗传叠加)
    beta_ms_to_oe_exp = adjusted_params$beta_ms_to_oe_exp, # 母亲SNP (遗传叠加)
    sigma_confounding_exp = sigma_confounding_exp, # 混杂U的方差
    sigma_correlation_exp = sigma_correlation_exp, # 共享环境C的方差
    # --- 结局(Outcome)的效应系数 ---
    beta_os_to_oe_out = adjusted_params$beta_os_to_oe_out, # 水平多效性
    beta_fs_to_oe_out = adjusted_params$beta_fs_to_oe_out,
    beta_ms_to_oe_out = adjusted_params$beta_ms_to_oe_out,
    sigma_confounding_out = sigma_confounding_out, # 混杂U对结局的方差
    sigma_correlation_out = sigma_correlation_out, # 共享环境C对结局的方差
    # --- 直接设定的参数 ---
    beta_exp_to_out = beta_exp_to_out, # 因果效应
    sigma_lon_sq = sigma_lon_sq, # 暴露的独立残差方差 (基准)
    sigma_psi_sq = sigma_psi_sq, # 结局的独立残差方差 (基准)
    # --- 模拟流程控制参数 ---
    assortative_mating_strength = assortative_mating_strength,
    am_cross_trait = am_cross_trait,
    am_cross_direction = am_cross_direction
  )

  data_out <- generate_mr_trio_data(
    # 基本参数
    n = n, seed = seed,
    # --- 暴露(Exposure)的效应系数 ---
    beta_os_to_oe_exp = adjusted_params$h_beta_os_to_oe_exp, # 子女自身SNP
    beta_fs_to_oe_exp = adjusted_params$h_beta_fs_to_oe_exp, # 父亲SNP (遗传叠加)
    beta_ms_to_oe_exp = adjusted_params$h_beta_ms_to_oe_exp, # 母亲SNP (遗传叠加)
    sigma_confounding_exp = sigma_confounding_exp, # 混杂U的方差
    sigma_correlation_exp = sigma_correlation_exp, # 共享环境C的方差
    # --- 结局(Outcome)的效应系数 ---
    beta_os_to_oe_out = adjusted_params$beta_os_to_oe_out, # 水平多效性
    beta_fs_to_oe_out = adjusted_params$beta_fs_to_oe_out,
    beta_ms_to_oe_out = adjusted_params$beta_ms_to_oe_out,
    sigma_confounding_out = sigma_confounding_out, # 混杂U对结局的方差
    sigma_correlation_out = sigma_correlation_out, # 共享环境C对结局的方差
    # --- 直接设定的参数 ---
    beta_exp_to_out = beta_exp_to_out, # 因果效应
    sigma_lon_sq = sigma_lon_sq, # 暴露的独立残差方差 (基准)
    sigma_psi_sq = sigma_psi_sq, # 结局的独立残差方差 (基准)
    # --- 模拟流程控制参数 ---
    assortative_mating_strength = assortative_mating_strength,
    am_cross_trait = am_cross_trait,
    am_cross_direction = am_cross_direction
  )

  results <- list(data_exp = data_exp, data_out = data_out)
  return(results)
}

if (FALSE) {
  test_1 <- generate_mr_trio_data_matrix_ultra()

  phase_two_data_analysis_exp <- fgwas_for_data_matrix(test_1$data_exp$data,
                                                       processing_func = FMR_trio_ols, predicted_outcome = "expose"
  )
  phase_two_data_analysis_out <- fgwas_for_data_matrix(test_1$data_out$data,
                                                       processing_func = FMR_trio_ols, predicted_outcome = "outcome"
  )
}
