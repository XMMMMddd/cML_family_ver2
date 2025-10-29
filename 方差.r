calculate_alpha_variance_internal_two <- function(
  alpha_hat,
  beta_hat_out, beta_hat_exp,
  beta_sigma_out, beta_sigma_exp,
  S_f, S_t) {
  J <- nrow(beta_hat_out)
  S_combin <- intersect(S_f, S_t)
  S_fdt <- setdiff(S_f, S_t)
  S_tdf <- setdiff(S_t, S_f)
  l_1 <- 0
  l_2 <- 0
  l_3 <- 0
  for (j in 1:J) {
    # 第一种情况
    if (j %in% S_combin) {
      beta_sigma_out_j <- beta_sigma_out[[j]]
      beta_sigma_exp_j <- beta_sigma_exp[[j]]
      beta_hat_exp_j <- beta_hat_exp[j,]
      u_j <- beta_hat_out[j,] - alpha_hat * beta_hat_exp_j
      Sigma_j_alpha <- beta_sigma_out_j + alpha_hat^2 * beta_sigma_exp_j
      Sigma_j_alpha_inv <- solve(Sigma_j_alpha)

      A_j <- Sigma_j_alpha_inv %*%
        beta_sigma_exp_j %*%
        Sigma_j_alpha_inv

      term1 <- beta_hat_exp_j %*%
        Sigma_j_alpha_inv %*%
        beta_hat_exp_j - u_j %*% A_j %*% u_j
      term2 <- 4 * alpha_hat * beta_hat_exp_j %*% A_j %*% u_j
      term3 <- 2 *
        alpha_hat^2 *
        u_j %*%
          (A_j %*% beta_sigma_exp_j %*% Sigma_j_alpha_inv + Sigma_j_alpha_inv %*% beta_sigma_exp_j %*% A_j) %*%
          u_j
      l_1 <- term1 + term2 + term3 + l_1

    }
    # 第二种情况
    if (j %in% S_fdt) {
      beta_hat_out_o <- beta_hat_out[j, 1]
      beta_hat_exp_o <- beta_hat_exp[j, 1]
      u_j <- beta_hat_out_o - alpha_hat * beta_hat_exp_o
      beta_sigma_out_o <- beta_sigma_out[[j]][1, 1]
      beta_sigma_exp_o <- beta_sigma_exp[[j]][1, 1]
      v_j <- beta_sigma_out_o + alpha_hat^2 * beta_sigma_exp_o

      term1 <- beta_hat_exp_o^2 / v_j
      term2 <- (4 *
        alpha_hat *
        beta_hat_exp_o *
        beta_sigma_exp_o *
        u_j) / v_j^2
      term3 <- (beta_sigma_exp_o * u_j^2) / v_j^2
      term4 <- (4 * alpha_hat^2 * beta_sigma_exp_o^2 * u_j^2) / v_j^3
      l_2 <- term1 + term2 - term3 + term4 + l_2
    }
    if (j %in% S_tdf) {
      beta_sigma_out_j <- beta_sigma_out[[j]][2:3, 2:3]
      beta_sigma_exp_j <- beta_sigma_exp[[j]][2:3, 2:3]
      beta_hat_exp_j <- beta_hat_exp[j, 2:3]
      u_j <- beta_hat_out[j, 2:3] - alpha_hat * beta_hat_exp_j
      Sigma_j_alpha <- beta_sigma_out_j + alpha_hat^2 * beta_sigma_exp_j
      Sigma_j_alpha_inv <- solve(Sigma_j_alpha)

      A_j <- Sigma_j_alpha_inv %*%
        beta_sigma_exp_j %*%
        Sigma_j_alpha_inv

      term1 <- beta_hat_exp_j %*%
        Sigma_j_alpha_inv %*%
        beta_hat_exp_j - u_j %*% A_j %*% u_j
      term2 <- 4 * alpha_hat * beta_hat_exp_j %*% A_j %*% u_j
      term3 <- 2 *
        alpha_hat^2 *
        u_j %*%
          (A_j %*% beta_sigma_exp_j %*% Sigma_j_alpha_inv + Sigma_j_alpha_inv %*% beta_sigma_exp_j %*% A_j) %*%
          u_j
      l_3 <- term1 + term2 + term3 + l_3

    }
  }
  l <- l_1 + l_2 + l_3
  l
  se <- 1 / sqrt(l)
  return(list(variance = se^2, std_error = se))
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

  # 噪声强度
  noise_sd <- if (assortative_mating_strength <= 0) 1e6 else 1 / sqrt(assortative_mating_strength)

  # ===================================================================
  # 2. 生成祖父母代 & 祖父母层配对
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


  # ===================================================================
  # 3. 父母代
  # ===================================================================
  confounding_exp_o <- rnorm(n, 0, sd = sqrt(sigma_confounding_exp))
  confounding_exp_f <- rnorm(n, 0, sd = sqrt(sigma_confounding_exp))
  confounding_exp_m <- rnorm(n, 0, sd = sqrt(sigma_confounding_exp))

  f_data <- list(snps = get_transmitted_allele(gpf_data$snps) + get_transmitted_allele(gmf_data$snps))
  m_data <- list(snps = get_transmitted_allele(gpm_data$snps) + get_transmitted_allele(gmm_data$snps))

  # 父母暴露
  f_data$expose <- generate_phenotype(f_data$snps, gpf_data$snps, gmf_data$snps,
                                      beta_os_to_oe_exp, beta_fs_to_oe_exp, beta_ms_to_oe_exp,
                                      confounding_exp_f, sigma_lon_sq)
  m_data$expose <- generate_phenotype(m_data$snps, gpm_data$snps, gmm_data$snps,
                                      beta_os_to_oe_exp, beta_fs_to_oe_exp, beta_ms_to_oe_exp,
                                      confounding_exp_m, sigma_lon_sq)

  # ===================================================================
  # 3.5 父母层配对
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

  # 家庭共享环境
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
am_cross_trait = TRUE,
am_cross_direction = c("Fexp_Mout", "Fout_Mexp")[1]) {
  # --- 1. 参数长度自动调整 ---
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