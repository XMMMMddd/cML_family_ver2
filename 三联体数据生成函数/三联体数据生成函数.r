library(tibble)
library(stats)

# ==========================================
# 1. 核心生成函数 (增加 R2 计算)
# ==========================================

generate_mr_trio_data <- function(
  # 基本参数
  n = 1000, seed = NULL,
  # --- 暴露(Exposure)的效应系数 ---
  beta_os_to_oe_exp = c(0.2, 0.2), # 子女自身SNP
  beta_fs_to_oe_exp = c(0.05, 0.05), # 父亲SNP (遗传叠加)
  beta_ms_to_oe_exp = c(0.05, 0.05), # 母亲SNP (遗传叠加)
  sigma_confounding_exp = 0.1, # 混杂U的方差(对Exposure)
  sigma_correlation_exp = 0.1, # 共享环境C(Exposure)
  # --- 结局(Outcome)的效应系数 ---
  beta_os_to_oe_out = c(0.1, 0.1), # 水平多效性(对子代)
  beta_fs_to_oe_out = c(0.02, 0.1),
  beta_ms_to_oe_out = c(0.02, 0.1),
  sigma_confounding_out = 0.1, # 混杂U(对Outcome)
  sigma_correlation_out = 0.1, # 共享环境C(Outcome)
  # --- 直接设定的参数 ---
  beta_exp_to_out = 0.4, # 因果效应
  sigma_lon_sq = 1, # 暴露的独立残差方差
  sigma_psi_sq = 1, # 结局的独立残差方差
  # --- 模拟流程控制参数 ---
  assortative_mating_strength = 1000,
  # ===== 新增：是否启用跨性状 & 方向 =====
  am_cross_trait = FALSE,
  am_cross_direction = c("Fexp_Mout", "Fout_Mexp")[1]
) {
    set.seed(seed)
    n_snps <- length(beta_os_to_oe_exp)
    beta_zero_vector <- rep(0, n_snps)

    .z <- function(x) {
        s <- stats::sd(x)
        if (is.na(s) || s == 0) rep(0, length(x)) else as.numeric(scale(x))
    }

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
        as.vector(causal_term + genetic_effect + confounder + residual_effect)
    }

    # 噪声强度
    noise_sd <- if (assortative_mating_strength <= 0) 1e6 else 1 / sqrt(assortative_mating_strength)

    # =========================
    # 2. 生成祖父母代 & 配对
    # =========================
    gpf_data <- list(snps = generate_snp_hwe_matrix(n, n_snps))
    gmf_data <- list(snps = generate_snp_hwe_matrix(n, n_snps))
    gpm_data <- list(snps = generate_snp_hwe_matrix(n, n_snps))
    gmm_data <- list(snps = generate_snp_hwe_matrix(n, n_snps))

    zeros <- matrix(0, nrow = n, ncol = n_snps)

    conf_gpf_E <- rnorm(n, 0, sqrt(sigma_confounding_exp))
    conf_gmf_E <- rnorm(n, 0, sqrt(sigma_confounding_exp))
    conf_gpm_E <- rnorm(n, 0, sqrt(sigma_confounding_exp))
    conf_gmm_E <- rnorm(n, 0, sqrt(sigma_confounding_exp))

    # 祖辈暴露
    gpf_exp <- generate_phenotype(gpf_data$snps, zeros, zeros, beta_os_to_oe_exp, beta_zero_vector, beta_zero_vector, conf_gpf_E, sigma_lon_sq)
    gmf_exp <- generate_phenotype(gmf_data$snps, zeros, zeros, beta_os_to_oe_exp, beta_zero_vector, beta_zero_vector, conf_gmf_E, sigma_lon_sq)
    gpm_exp <- generate_phenotype(gpm_data$snps, zeros, zeros, beta_os_to_oe_exp, beta_zero_vector, beta_zero_vector, conf_gpm_E, sigma_lon_sq)
    gmm_exp <- generate_phenotype(gmm_data$snps, zeros, zeros, beta_os_to_oe_exp, beta_zero_vector, beta_zero_vector, conf_gmm_E, sigma_lon_sq)

    # 祖辈结局
    gpf_out0 <- generate_phenotype(gpf_data$snps, zeros, zeros, beta_os_to_oe_out, beta_zero_vector, beta_zero_vector, conf_gpf_E, sigma_psi_sq, causal_term = beta_exp_to_out * gpf_exp)
    gmf_out0 <- generate_phenotype(gmf_data$snps, zeros, zeros, beta_os_to_oe_out, beta_zero_vector, beta_zero_vector, conf_gmf_E, sigma_psi_sq, causal_term = beta_exp_to_out * gmf_exp)
    gpm_out0 <- generate_phenotype(gpm_data$snps, zeros, zeros, beta_os_to_oe_out, beta_zero_vector, beta_zero_vector, conf_gpm_E, sigma_psi_sq, causal_term = beta_exp_to_out * gpm_exp)
    gmm_out0 <- generate_phenotype(gmm_data$snps, zeros, zeros, beta_os_to_oe_out, beta_zero_vector, beta_zero_vector, conf_gmm_E, sigma_psi_sq, causal_term = beta_exp_to_out * gmm_exp)

    # --- 父系祖辈配对 ---
    if (!am_cross_trait) {
        idx_gpf <- order(.z(gpf_exp))
        idx_gmf <- order(.z(gmf_exp) + rnorm(n, 0, noise_sd))
    } else if (identical(am_cross_direction, "Fexp_Mout")) {
        idx_gpf <- order(.z(gpf_exp))
        idx_gmf <- order(.z(gmf_out0) + rnorm(n, 0, noise_sd))
    } else { # Fout_Mexp
        idx_gpf <- order(.z(gpf_out0))
        idx_gmf <- order(.z(gmf_exp) + rnorm(n, 0, noise_sd))
    }
    paired_gmf_index <- integer(n)
    paired_gmf_index[idx_gpf] <- idx_gmf
    gmf_data$snps <- gmf_data$snps[paired_gmf_index, , drop = FALSE]

    # --- 母系祖辈配对 ---
    if (!am_cross_trait) {
        idx_gpm <- order(.z(gpm_exp))
        idx_gmm <- order(.z(gmm_exp) + rnorm(n, 0, noise_sd))
    } else if (identical(am_cross_direction, "Fexp_Mout")) {
        idx_gpm <- order(.z(gpm_exp))
        idx_gmm <- order(.z(gmm_out0) + rnorm(n, 0, noise_sd))
    } else { # Fout_Mexp
        idx_gpm <- order(.z(gpm_out0))
        idx_gmm <- order(.z(gmm_exp) + rnorm(n, 0, noise_sd))
    }
    paired_gmm_index <- integer(n)
    paired_gmm_index[idx_gpm] <- idx_gmm
    gmm_data$snps <- gmm_data$snps[paired_gmm_index, , drop = FALSE]

    # =========================
    # 3. 父母代
    # =========================
    confounding_exp_o <- rnorm(n, 0, sd = sqrt(sigma_confounding_exp))
    confounding_exp_f <- rnorm(n, 0, sd = sqrt(sigma_confounding_exp))
    confounding_exp_m <- rnorm(n, 0, sd = sqrt(sigma_confounding_exp))

    f_data <- list(snps = get_transmitted_allele(gpf_data$snps) + get_transmitted_allele(gmf_data$snps))
    m_data <- list(snps = get_transmitted_allele(gpm_data$snps) + get_transmitted_allele(gmm_data$snps))

    f_data$expose <- generate_phenotype(f_data$snps, gpf_data$snps, gmf_data$snps, beta_os_to_oe_exp, beta_fs_to_oe_exp, beta_ms_to_oe_exp, confounding_exp_f, sigma_lon_sq)
    m_data$expose <- generate_phenotype(m_data$snps, gpm_data$snps, gmm_data$snps, beta_os_to_oe_exp, beta_fs_to_oe_exp, beta_ms_to_oe_exp, confounding_exp_m, sigma_lon_sq)

    f_data$outcome0 <- generate_phenotype(f_data$snps, gpf_data$snps, gmf_data$snps, beta_os_to_oe_out, beta_fs_to_oe_out, beta_ms_to_oe_out, confounding_exp_f, sigma_psi_sq, causal_term = beta_exp_to_out * f_data$expose)
    m_data$outcome0 <- generate_phenotype(m_data$snps, gpm_data$snps, gmm_data$snps, beta_os_to_oe_out, beta_fs_to_oe_out, beta_ms_to_oe_out, confounding_exp_m, sigma_psi_sq, causal_term = beta_exp_to_out * m_data$expose)

    # --- 父母配对 ---
    if (!am_cross_trait) {
        idx_f <- order(.z(f_data$expose))
        idx_m <- order(.z(m_data$expose) + rnorm(n, mean = 0, sd = noise_sd))
    } else if (identical(am_cross_direction, "Fexp_Mout")) {
        idx_f <- order(.z(f_data$expose))
        idx_m <- order(.z(m_data$outcome0) + rnorm(n, mean = 0, sd = noise_sd))
    } else { # Fout_Mexp
        idx_f <- order(.z(f_data$outcome0))
        idx_m <- order(.z(m_data$expose) + rnorm(n, mean = 0, sd = noise_sd))
    }
    paired_m_index <- integer(n)
    paired_m_index[idx_f] <- idx_m

    # 重排母亲数据以匹配父亲
    m_data$snps <- m_data$snps[paired_m_index, , drop = FALSE]
    m_data$expose <- m_data$expose[paired_m_index]
    m_data$outcome0 <- m_data$outcome0[paired_m_index]
    confounding_exp_m <- confounding_exp_m[paired_m_index]

    # =========================
    # 4. 子代 & 最终数据
    # =========================
    offspring_snps <- get_transmitted_allele(f_data$snps) + get_transmitted_allele(m_data$snps)

    correlation_exp_final <- rnorm(n, 0, sd = sqrt(sigma_correlation_exp))
    correlation_out_final <- rnorm(n, 0, sd = sqrt(sigma_correlation_out))

    offspring_expose_no_corr <- generate_phenotype(offspring_snps, f_data$snps, m_data$snps, beta_os_to_oe_exp, beta_fs_to_oe_exp, beta_ms_to_oe_exp, confounding_exp_o, sigma_lon_sq)
    offspring_expose <- offspring_expose_no_corr + correlation_exp_final

    offspring_outcome_no_corr <- generate_phenotype(offspring_snps, f_data$snps, m_data$snps, beta_os_to_oe_out, beta_fs_to_oe_out, beta_ms_to_oe_out, confounding_exp_o, sigma_psi_sq, causal_term = beta_exp_to_out * offspring_expose)
    offspring_outcome <- offspring_outcome_no_corr + correlation_out_final

    final_data <- tibble::tibble(
        father_snps = I(f_data$snps),
        mother_snps = I(m_data$snps),
        offspring_snps = I(offspring_snps),
        father_expose = f_data$expose + correlation_exp_final,
        mother_expose = m_data$expose + correlation_exp_final,
        offspring_expose = offspring_expose,
        father_outcome = f_data$outcome0 + correlation_out_final,
        mother_outcome = m_data$outcome0 + correlation_out_final,
        offspring_outcome = offspring_outcome
    )

    # ==========================================
    # 5. 计算解释的变异 (R2) - 新增部分
    # ==========================================
    # 计算暴露的纯遗传成分 (Genetic Score for Exposure)
    gs_exp_pure <- as.vector(
        offspring_snps %*% beta_os_to_oe_exp +
            f_data$snps %*% beta_fs_to_oe_exp +
            m_data$snps %*% beta_ms_to_oe_exp
    )

    # 计算结局的直接遗传成分 (水平多效性部分)
    gs_out_direct <- as.vector(
        offspring_snps %*% beta_os_to_oe_out +
            f_data$snps %*% beta_fs_to_oe_out +
            m_data$snps %*% beta_ms_to_oe_out
    )

    # 计算结局的总遗传成分 (直接 + 通过暴露的中介)
    # 注意：这里计算的是"由SNP驱动的总变异"，包括因果效应传递的部分
    gs_out_total <- gs_out_direct + (beta_exp_to_out * gs_exp_pure)

    # 计算方差解释率 (Variance Explained)
    var_exp_total <- var(offspring_expose)
    var_out_total <- var(offspring_outcome)

    # 避免除以零
    r2_exposure <- if (var_exp_total > 0) var(gs_exp_pure) / var_exp_total else 0
    r2_outcome <- if (var_out_total > 0) var(gs_out_total) / var_out_total else 0

    r2_info <- list(
        var_genetic_exp = var(gs_exp_pure),
        var_total_exp = var_exp_total,
        r2_exp = r2_exposure,
        var_genetic_out_total = var(gs_out_total),
        var_total_out = var_out_total,
        r2_out = r2_outcome
    )

    list(data = final_data, r2_info = r2_info)
}


# ==========================================
# 2. 增强版矩阵生成函数 (整合 R2 输出)
# ==========================================
generate_mr_trio_data_matrix_ultra <- function(
  # 基本参数
  n = 1000, seed = NULL,
  # --- 暴露(Exposure)的效应系数 ---
  beta_os_to_oe_exp = c(0.2, 0.2),
  beta_fs_to_oe_exp = c(0.05, 0.05),
  beta_ms_to_oe_exp = c(0.05, 0.05),
  sigma_confounding_exp = 0.1,
  sigma_correlation_exp = 0.1,
  # --- 暴露(Exposure)的效应系数（异质性） ---
  h_beta_os_to_oe_exp = c(0.2, 0.2),
  h_beta_fs_to_oe_exp = c(0.05, 0.05),
  h_beta_ms_to_oe_exp = c(0.05, 0.05),
  # --- 结局(Outcome)的效应系数 ---
  beta_os_to_oe_out = c(0.1, 0.1),
  beta_fs_to_oe_out = c(0.02, 0.1),
  beta_ms_to_oe_out = c(0.02, 0.1),
  sigma_confounding_out = 0.1,
  sigma_correlation_out = 0.1,
  # --- 直接设定的参数 ---
  beta_exp_to_out = 0.4,
  sigma_lon_sq = 1,
  sigma_psi_sq = 1,
  # --- 模拟流程控制参数 ---
  assortative_mating_strength = 1000,
  am_cross_trait = FALSE,
  am_cross_direction = c("Fexp_Mout", "Fout_Mexp")[1]
) {
    # --- 1. 参数长度自动调整 ---
    target_length <- length(beta_os_to_oe_exp)
    vector_params <- list(
        beta_fs_to_oe_exp = beta_fs_to_oe_exp, beta_ms_to_oe_exp = beta_ms_to_oe_exp,
        h_beta_os_to_oe_exp = h_beta_os_to_oe_exp, h_beta_fs_to_oe_exp = h_beta_fs_to_oe_exp, h_beta_ms_to_oe_exp = h_beta_ms_to_oe_exp,
        beta_os_to_oe_out = beta_os_to_oe_out, beta_fs_to_oe_out = beta_fs_to_oe_out, beta_ms_to_oe_out = beta_ms_to_oe_out
    )
    adjusted_params <- list()
    adjusted_params$beta_os_to_oe_exp <- beta_os_to_oe_exp

    for (param_name in names(vector_params)) {
        current_vec <- vector_params[[param_name]]
        if (length(current_vec) < target_length) {
            adjusted_params[[param_name]] <- c(current_vec, rep(tail(current_vec, 1), target_length - length(current_vec)))
        } else {
            adjusted_params[[param_name]] <- current_vec[1:target_length]
        }
    }

    # --- 2. 生成数据 (Sample 1: Exposure Sample) ---
    res_exp <- generate_mr_trio_data(
        n = n, seed = seed,
        beta_os_to_oe_exp = adjusted_params$beta_os_to_oe_exp,
        beta_fs_to_oe_exp = adjusted_params$beta_fs_to_oe_exp,
        beta_ms_to_oe_exp = adjusted_params$beta_ms_to_oe_exp,
        sigma_confounding_exp = sigma_confounding_exp,
        sigma_correlation_exp = sigma_correlation_exp,
        beta_os_to_oe_out = adjusted_params$beta_os_to_oe_out,
        beta_fs_to_oe_out = adjusted_params$beta_fs_to_oe_out,
        beta_ms_to_oe_out = adjusted_params$beta_ms_to_oe_out,
        sigma_confounding_out = sigma_confounding_out,
        sigma_correlation_out = sigma_correlation_out,
        beta_exp_to_out = beta_exp_to_out,
        sigma_lon_sq = sigma_lon_sq,
        sigma_psi_sq = sigma_psi_sq,
        assortative_mating_strength = assortative_mating_strength,
        am_cross_trait = am_cross_trait,
        am_cross_direction = am_cross_direction
    )

    # --- 3. 生成数据 (Sample 2: Outcome Sample / Heterogeneity) ---
    res_out <- generate_mr_trio_data(
        n = n, seed = seed,
        # 这里使用 h_beta 系列参数
        beta_os_to_oe_exp = adjusted_params$h_beta_os_to_oe_exp,
        beta_fs_to_oe_exp = adjusted_params$h_beta_fs_to_oe_exp,
        beta_ms_to_oe_exp = adjusted_params$h_beta_ms_to_oe_exp,
        # 其余参数保持一致
        sigma_confounding_exp = sigma_confounding_exp,
        sigma_correlation_exp = sigma_correlation_exp,
        beta_os_to_oe_out = adjusted_params$beta_os_to_oe_out,
        beta_fs_to_oe_out = adjusted_params$beta_fs_to_oe_out,
        beta_ms_to_oe_out = adjusted_params$beta_ms_to_oe_out,
        sigma_confounding_out = sigma_confounding_out,
        sigma_correlation_out = sigma_correlation_out,
        beta_exp_to_out = beta_exp_to_out,
        sigma_lon_sq = sigma_lon_sq,
        sigma_psi_sq = sigma_psi_sq,
        assortative_mating_strength = assortative_mating_strength,
        am_cross_trait = am_cross_trait,
        am_cross_direction = am_cross_direction
    )

    # --- 4. 汇总 R2 结果并打印 ---
    print_r2_summary <- function(name, r2_obj) {
        cat(paste0("\n--- ", name, " Summary ---\n"))
        cat(sprintf(
            "Exposure R2 (Heritability): %.4f (Genetic Var: %.3f / Total Var: %.3f)\n",
            r2_obj$r2_exp, r2_obj$var_genetic_exp, r2_obj$var_total_exp
        ))
        cat(sprintf(
            "Outcome R2 (Total Genetic): %.4f (Genetic Var: %.3f / Total Var: %.3f)\n",
            r2_obj$r2_out, r2_obj$var_genetic_out_total, r2_obj$var_total_out
        ))
    }

    print_r2_summary("Sample 1 (Ref/Exposure Data)", res_exp$r2_info)
    print_r2_summary("Sample 2 (Het/Outcome Data)", res_out$r2_info)

    # 返回纯数据列表，保持原有结构方便后续分析调用，但附加 r2_info
    results <- list(
        data_exp = res_exp, # 包含 $data 和 $r2_info
        data_out = res_out
    )
    return(results)
}

if (FALSE) {
    n <- 1000
    seed <- NULL
    beta_os_to_oe_exp <- c(0.2, 0.2)
    # 子女自身SNP
    beta_fs_to_oe_exp <- c(0.05, 0.05)
    # 父亲SNP (遗传叠加)
    beta_ms_to_oe_exp <- c(0.05, 0.05)
    # 母亲SNP (遗传叠加)
    sigma_confounding_exp <- 0.1
    # 混杂U的方差
    sigma_correlation_exp <- 0.1
    # 共享环境C的方差
    # --- 结局(Outcome)的效应系数 ---
    beta_os_to_oe_out <- c(0.1, 0.1)
    # 水平多效性
    beta_fs_to_oe_out <- c(0.02, 0.1)

    beta_ms_to_oe_out <- c(0.02, 0.1)

    sigma_confounding_out <- 0.1
    # 混杂U对结局的方差
    sigma_correlation_out <- 0.1
    # 共享环境C对结局的方差
    # --- 直接设定的参数 ---
    beta_exp_to_out <- 0.4
    # 因果效应
    sigma_lon_sq <- 1
    # 暴露的独立残差方差 (基准)
    sigma_psi_sq <- 1
    # 结局的独立残差方差 (基准)
    # --- 模拟流程控制参数（老参数，沿用） ---
    assortative_mating_strength <- 1000
    # ===== 新增：是否启用跨性状 & 方向（最小侵入式改动） =====
    am_cross_trait <- FALSE
    am_cross_direction <- c("Fexp_Mout", "Fout_Mexp")[1]
}


assortative_correlation_curve <- function(
  S_values = c(1, 2, 5, 10, 20),
  n = 2000,
  reps = 10,
  am_cross_trait = FALSE,
  am_cross_direction = c("Fexp_Mout", "Fout_Mexp")[1],
  method = c("pearson", "spearman"),
  use_pair_metric = FALSE, # ← 新增：是否用“配对用指标”来估相关
  seed = NULL,
  verbose = TRUE,
  # 可选：快速关掉共享环境看看上限
  sigma_correlation_exp = NULL,
  sigma_correlation_out = NULL
) {
    method <- match.arg(method, c("pearson", "spearman"))

    pick_pair <- function(df, am_cross_trait, am_cross_direction, use_pair_metric) {
        if (!am_cross_trait) {
            if (use_pair_metric) {
                list(x = df$father_expose_raw, y = df$mother_expose_raw, label = "Father E(raw) vs Mother E(raw)")
            } else {
                list(x = df$father_expose, y = df$mother_expose, label = "Father E vs Mother E")
            }
        } else if (identical(am_cross_direction, "Fexp_Mout")) {
            if (use_pair_metric) {
                list(x = df$father_expose_raw, y = df$mother_outcome0, label = "Father E(raw) vs Mother Y(0)")
            } else {
                list(x = df$father_expose, y = df$mother_outcome, label = "Father E vs Mother Y")
            }
        } else if (identical(am_cross_direction, "Fout_Mexp")) {
            if (use_pair_metric) {
                list(x = df$father_outcome0, y = df$mother_expose_raw, label = "Father Y(0) vs Mother E(raw)")
            } else {
                list(x = df$father_outcome, y = df$mother_expose, label = "Father Y vs Mother E")
            }
        } else {
            stop("Unknown am_cross_direction: ", am_cross_direction)
        }
    }

    fisher_summarize <- function(r_vec) {
        r_vec <- r_vec[is.finite(r_vec)]
        if (!length(r_vec)) {
            return(list(mean_r = NA_real_, sd_r = NA_real_, lwr = NA_real_, upr = NA_real_))
        }
        z <- atanh(pmax(pmin(r_vec, 0.999999), -0.999999))
        mz <- mean(z)
        sz <- stats::sd(z)
        z_l <- mz - 1.96 * sz / sqrt(length(z))
        z_u <- mz + 1.96 * sz / sqrt(length(z))
        list(mean_r = tanh(mz), sd_r = stats::sd(r_vec), lwr = tanh(z_l), upr = tanh(z_u))
    }

    if (!is.null(seed)) set.seed(seed)
    out_list <- vector("list", length(S_values))

    for (i in seq_along(S_values)) {
        S <- S_values[i]
        if (verbose) message(sprintf("[S=%s] simulate %d reps ...", S, reps))
        r_reps <- numeric(reps)

        for (k in seq_len(reps)) {
            local_seed <- if (is.null(seed)) NULL else (seed + i * 10000 + k)

            sim_call <- list(
                n = n, seed = local_seed,
                am_cross_trait = am_cross_trait,
                am_cross_direction = am_cross_direction,
                assortative_mating_strength = S
            )
            # 可选：覆盖共享环境方差来看“上限”
            if (!is.null(sigma_correlation_exp)) sim_call$sigma_correlation_exp <- sigma_correlation_exp
            if (!is.null(sigma_correlation_out)) sim_call$sigma_correlation_out <- sigma_correlation_out

            sim <- do.call(generate_mr_trio_data, sim_call)$data

            pr <- pick_pair(sim, am_cross_trait, am_cross_direction, use_pair_metric)
            x <- pr$x
            y <- pr$y

            if (!any(is.finite(x)) || !any(is.finite(y)) ||
                stats::sd(x, na.rm = TRUE) == 0 || stats::sd(y, na.rm = TRUE) == 0) {
                r_reps[k] <- NA_real_
            } else {
                r_reps[k] <- suppressWarnings(stats::cor(x, y, use = "pairwise.complete.obs", method = method))
            }
        }

        fs <- fisher_summarize(r_reps)
        out_list[[i]] <- data.frame(
            S = S, method = method,
            am_cross_trait = am_cross_trait,
            am_cross_direction = if (am_cross_trait) am_cross_direction else "none",
            use_pair_metric = use_pair_metric,
            r_mean = fs$mean_r, r_sd = fs$sd_r, r_lwr = fs$lwr, r_upr = fs$upr,
            reps = reps, n_per_rep = n, stringsAsFactors = FALSE
        )
    }

    result <- do.call(rbind, out_list)
    rownames(result) <- NULL
    result
}


plot_assortative_curve <- function(df) {
    stopifnot(all(c("S", "r_mean", "r_lwr", "r_upr") %in% names(df)))
    if (!requireNamespace("ggplot2", quietly = TRUE)) {
        stop("请先安装 ggplot2：install.packages('ggplot2')")
    }
    ggplot2::ggplot(df, ggplot2::aes(x = S, y = r_mean)) +
        ggplot2::geom_ribbon(ggplot2::aes(ymin = r_lwr, ymax = r_upr), alpha = 0.15) +
        ggplot2::geom_line() +
        ggplot2::geom_point() +
        ggplot2::scale_x_continuous(breaks = df$S) +
        ggplot2::labs(
            x = "Assortative mating strength (S)",
            y = sprintf("Partner correlation r (%s)", unique(df$method)),
            title = "Assortative mating calibration curve",
            subtitle = sprintf(
                "am_cross_trait=%s, direction=%s, n=%d, reps=%d",
                unique(df$am_cross_trait), unique(df$am_cross_direction),
                unique(df$n_per_rep), unique(df$reps)
            )
        ) +
        ggplot2::theme_minimal(base_size = 13)
}

# ===== 1) 基础工具函数：总R2与唯一(partial)R2 =====

# 计算总 R^2 和调整 R^2（快速版，用 lm.fit）
fast_r2 <- function(y, X) {
    n <- length(y)
    X1 <- cbind(Intercept = 1, X)
    fit <- lm.fit(X1, y)
    yhat <- drop(X1 %*% fit$coefficients)
    sst <- sum((y - mean(y))^2)
    sse <- sum((y - yhat)^2)
    r2 <- 1 - sse / sst
    # 调整R2
    p <- ncol(X)
    adj_r2 <- 1 - (sse / (n - p - 1)) / (sst / (n - 1))
    list(r2 = max(0, r2), adj_r2 = max(0, adj_r2))
}

# 计算一组X_g对y的唯一(partial) R^2（已剔除X_other的影响）
# 做法：先把y对X_other回归取残差rY，再把X_g每列对X_other回归取残差rX_g，
# 然后计算 rY ~ rX_g 的 R^2，即为X_g的 unique R^2。
partial_r2_unique <- function(y, X_group, X_other) {
    if (is.null(X_group) || ncol(X_group) == 0) {
        return(0)
    }

    # y 对 X_other 残差
    if (!is.null(X_other) && ncol(X_other) > 0) {
        fit_y <- lm.fit(cbind(1, X_other), y)
        rY <- fit_y$residuals
    } else {
        rY <- y - mean(y)
    }

    # X_group 每列对 X_other 残差
    if (!is.null(X_other) && ncol(X_other) > 0) {
        Xg_perp <- sapply(seq_len(ncol(X_group)), function(j) {
            lm.fit(cbind(1, X_other), X_group[, j])$residuals
        })
        Xg_perp <- as.matrix(Xg_perp)
    } else {
        Xg_perp <- scale(X_group, center = TRUE, scale = FALSE)
    }

    fast_r2(rY, Xg_perp)$r2
}

# ===== 2) 主函数：基于 generate_mr_trio_data() 的输出，计算解释比例 =====

# 输入：res <- generate_mr_trio_data(...)
# 返回：一个整洁的 tibble，含
#  - Offspring 暴露：总R2、调整R2，以及三组SNP（子代/父/母）的唯一(partial)R2
#  - Father/Mother 暴露：用各自SNP计算的R2（因祖辈SNP未在返回中，无法纳入）
calc_exposure_r2_from_trio <- function(res) {
    stopifnot(is.list(res), "data" %in% names(res))
    dat <- res$data

    # 提取基因型矩阵
    X_fa <- as.matrix(dat$father_snps)
    X_mo <- as.matrix(dat$mother_snps)
    X_os <- as.matrix(dat$offspring_snps)

    # 提取暴露
    y_off <- dat$offspring_expose
    y_fa <- dat$father_expose
    y_mo <- dat$mother_expose

    # --- 子代暴露：三个来源同时纳入
    X_all <- cbind(X_os, X_fa, X_mo)
    r2_all <- fast_r2(y_off, X_all)

    # partial R^2（唯一贡献）
    r2_os_uniq <- partial_r2_unique(y_off, X_os, cbind(X_fa, X_mo))
    r2_fa_uniq <- partial_r2_unique(y_off, X_fa, cbind(X_os, X_mo))
    r2_mo_uniq <- partial_r2_unique(y_off, X_mo, cbind(X_os, X_fa))

    # --- 父亲/母亲暴露：受限于返回内容，只能用各自SNP估计R2
    r2_fa <- fast_r2(y_fa, X_fa)
    r2_mo <- fast_r2(y_mo, X_mo)

    # 组织输出
    dplyr::bind_rows(
        tibble::tibble(
            role = "offspring_expose",
            total_r2 = r2_all$r2,
            adj_r2 = r2_all$adj_r2,
            uniq_r2_offspring_snp = r2_os_uniq,
            uniq_r2_father_snp = r2_fa_uniq,
            uniq_r2_mother_snp = r2_mo_uniq
        ),
        tibble::tibble(
            role = "father_expose",
            total_r2 = r2_fa$r2,
            adj_r2 = r2_fa$adj_r2,
            uniq_r2_offspring_snp = NA_real_,
            uniq_r2_father_snp = r2_fa$r2, # 只有父SNP纳入
            uniq_r2_mother_snp = NA_real_
        ),
        tibble::tibble(
            role = "mother_expose",
            total_r2 = r2_mo$r2,
            adj_r2 = r2_mo$adj_r2,
            uniq_r2_offspring_snp = NA_real_,
            uniq_r2_father_snp = NA_real_,
            uniq_r2_mother_snp = r2_mo$r2 # 只有母SNP纳入
        )
    )
}

# ===== 3) 适配 generate_mr_trio_data_matrix_ultra() 的便捷包装器 =====
# data_ultra <- generate_mr_trio_data_matrix_ultra(...)
# 这个函数分别对 data_exp 和 data_out 两套数据求一次
calc_exposure_r2_from_ultra <- function(data_ultra) {
    stopifnot(is.list(data_ultra), all(c("data_exp", "data_out") %in% names(data_ultra)))

    r_exp <- calc_exposure_r2_from_trio(data_ultra$data_exp)
    r_out <- calc_exposure_r2_from_trio(data_ultra$data_out)

    r_exp$which_data <- "data_exp"
    r_out$which_data <- "data_out"

    dplyr::bind_rows(r_exp, r_out) |>
        dplyr::relocate(which_data, .before = role)
}

# ===== 4) 使用示例 =====
# set.seed(1)
# res_trio <- generate_mr_trio_data(n = 2000, seed = 1)  # 你的函数
# r2_tbl  <- calc_exposure_r2_from_trio(res_trio)
# r2_tbl
#
# ultra <- generate_mr_trio_data_matrix_ultra(n = 2000, seed = 1)
# r2_ultra <- calc_exposure_r2_from_ultra(ultra)
# r2_ultra
