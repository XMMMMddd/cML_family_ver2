test_function <- function(n_snps, gamma_mu_os, gamma_mu_fs, gamma_mu_ms, alpha_sd, n, p, q,
                          run_index = TRUE, alpha_mu = 0.05, pi_valid_o = 1, pi_valid_p = 1, inside_rho = 0, assortative_mating_strength = 100, beta_true = 0) {
  # 20 个位点
  n_snps <- n_snps

  results <- triplet_family_simulation_once_robust(
    # ======================= 样本量 & 随机性 =======================
    n = n,
    seed = NULL,
    # ======================= 位点与 γ 抽样设定 ======================
    n_snps = n_snps,                       # 三路共用的位点数（每路各 n_snps 个 SNP）
    gamma_mu_os = gamma_mu_os, gamma_sd_os = alpha_sd,   # 子代 γ ~ N(mu, sd^2)
    gamma_mu_fs = gamma_mu_fs, gamma_sd_fs = alpha_sd,   # 父亲 γ
    gamma_mu_ms = gamma_mu_ms, gamma_sd_ms = alpha_sd,   # 母亲 γ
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
    assortative_mating_strength = assortative_mating_strength,
    p = p, q = q,
    # =================== InSIDE 统一控制（相关系数法） ===================
    # 子代 α 与 子代 γ 的相关
    rho_inside_os = inside_rho,
    pi_valid_os = pi_valid_o,
    alpha_os_mu = alpha_mu,
    alpha_os_sd = alpha_sd,
    # 父 α 与 父 γ 的相关
    rho_inside_fs = inside_rho,
    pi_valid_fs = pi_valid_p,
    alpha_fs_mu = alpha_mu,
    alpha_fs_sd = alpha_sd,
    # 母 α 与 母 γ 的相关
    rho_inside_ms = inside_rho,
    pi_valid_ms = pi_valid_p,
    alpha_ms_mu = alpha_mu,
    alpha_ms_sd = alpha_sd, rsq_index = TRUE)


  if (run_index) {

    rsq_os <- gamma_mu_os^2 * var(results$offspring_snps[, 1]) / var(results$offspring_expose)
    rsq_fs <- gamma_mu_fs^2 * var(results$father_snps[, 1]) / var(results$offspring_expose)
    rsq_ms <- gamma_mu_ms^2 * var(results$mother_snps[, 1]) / var(results$offspring_expose)
    vals <- c("孩子" = rsq_os, "父亲" = rsq_fs, "母亲" = rsq_ms)
    for (nm in names(vals)) {
      r2 <- vals[[nm]]
      cat(sprintf("%-4s: 解释比例 = %6.2f%%  (R² = %.4f)\n", nm, 100 * n_snps * r2, r2))
    }


  }else {
    base_params <- list(
      # ======================= 样本量 & 随机性 =======================
      n = n,
      seed = NULL,
      # ======================= 位点与 γ 抽样设定 ======================
      n_snps = n_snps,                       # 三路共用的位点数（每路各 n_snps 个 SNP）
      gamma_mu_os = gamma_mu_os, gamma_sd_os = alpha_sd,   # 子代 γ ~ N(mu, sd^2)
      gamma_mu_fs = gamma_mu_fs, gamma_sd_fs = alpha_sd,   # 父亲 γ
      gamma_mu_ms = gamma_mu_ms, gamma_sd_ms = alpha_sd,   # 母亲 γ
      # 与数据生成器一致的等位基因频率范围（用于理论 E[Var(G)] 计算）
      maf_min = 0.1, maf_max = 0.5,
      # 两样本 MR：第二套样本是否与第一套共用“真 γ”
      use_same_gamma_for_h = TRUE,
      # =================== 混杂/共享环境 & 因果/残差 ==================
      sigma_confounding_exp = 0.1,
      sigma_correlation_exp = 0.1,
      sigma_confounding_out = 0.1,
      sigma_correlation_out = 0.1,
      beta_exp_to_out = beta_true,
      sigma_lon_sq = 1,
      sigma_psi_sq = 1,
      # ============================ 其它 =============================
      assortative_mating_strength = assortative_mating_strength,
      p = p, q = q,
      # =================== InSIDE 统一控制（相关系数法） ===================
      # 子代 α 与 子代 γ 的相关
      rho_inside_os = inside_rho,
      pi_valid_os = pi_valid_o,
      alpha_os_mu = 0.2,
      alpha_os_sd = alpha_sd,
      # 父 α 与 父 γ 的相关
      rho_inside_fs = inside_rho,
      pi_valid_fs = pi_valid_p,
      alpha_fs_mu = alpha_mu,
      alpha_fs_sd = alpha_sd,
      # 母 α 与 母 γ 的相关
      rho_inside_ms = inside_rho,
      pi_valid_ms = pi_valid_p,
      alpha_ms_mu = alpha_mu,
      alpha_ms_sd = alpha_sd
    )

    varying_params_zero <- list(
      n = n
    )

    param_zero <- create_param_combinations_v2(
      base_params,
      varying_params_zero,
      constraints = NULL
    )

    hashes <- run_parallel_simulations_v2(
      param_list = param_zero[1],
      n_replications = 1000,
      output_dir = "simulation_f_2",
      mini_batch_size = 500,        # 极小批次
      max_cores_per_batch = 11,    # 单核心更安全
      save_frequency = 3,         # 频繁保存
      memory_limit_mb = 16000      # 严格内存限制
    )

    test <- summarize_sim_rds(hashes[1])
    # 整洁打印 *_pvalue 的拒绝比例
    print_pvalue_summary <- function(df, method_names, alpha = 0.05, digits = 3) {
      stopifnot(is.data.frame(df), is.numeric(alpha), length(alpha) == 1)

      cols_need <- paste0(names(method_names), "_pvalue")
      avail <- intersect(cols_need, names(df))
      missing <- setdiff(cols_need, names(df))

      if (length(avail) == 0L) {
        stop("在数据中没有找到任何 *_pvalue 列。")
      }

      # 计算每个方法的 p<alpha 比例、有效样本量和 NA 数
      calc_rate <- function(x) {
        n_non_na <- sum(!is.na(x))
        na_cnt <- sum(is.na(x))
        rate <- if (n_non_na > 0) mean(x < alpha, na.rm = TRUE) else NA_real_
        c(prop_reject = rate, n = n_non_na, na = na_cnt)
      }

      mat <- sapply(avail, function(col) calc_rate(df[[col]]))
      res <- as.data.frame(t(mat), stringsAsFactors = FALSE)
      res$method_code <- sub("_pvalue$", "", rownames(res))
      res$method <- unname(method_names[res$method_code])

      # 按 method_names 的顺序排序
      ord <- match(names(method_names), res$method_code)
      res <- res[ord[!is.na(ord)], c("method", "prop_reject", "n", "na")]

      # 格式化与打印
      res$prop_reject <- round(res$prop_reject, digits)
      names(res)[2] <- sprintf("Pr(p < %.3f)", alpha)

      print(res, row.names = FALSE)

      # 提示缺失列
      if (length(missing)) {
        msg <- paste(missing, collapse = ", ")
        message("未在数据中找到以下列：", msg)
      }

      invisible(res)
    }

    # ===== 使用示例 =====
    method_names <- c(
      "a" = "MRcML-family",
      "b" = "MR-family",
      "c" = "MRcML-F",
      "d" = "IVW-F",
      "e" = "MR-Egger-F",
      "f" = "MR-lasso-F",
      "g" = "MRcML",
      "h" = "IVW",
      "i" = "MR-Egger",
      "j" = "MR-lasso"
    )

    # 打印 test[[1]] 的汇总（alpha=0.05）
    print_pvalue_summary(test[[1]], method_names, alpha = 0.05, digits = 3)
    return(test)
  }


}

# n_snps = 20L
# gamma_mu_os = 0.11
# gamma_mu_fs = 0.05
# gamma_mu_ms = 0.07

# n_snps = 10L
# gamma_mu_os = 0.15
# gamma_mu_fs = 0.07
# gamma_mu_ms = 0.1

a <- test_function(n_snps = 10L,
                   gamma_mu_os = 0.15,
                   gamma_mu_fs = 0.07,
                   gamma_mu_ms = 0.1, n = 15000, p = 1, q = 1,
                   run_index = FALSE, alpha_sd = 0.0001, alpha_mu = 0.05,
                   pi_valid_o = 0.7, pi_valid_p = 0.5, inside_rho = 0.3,
                   assortative_mating_strength = 0.0001, beta_true = 0)

mean(na.omit(a$`2760d40fc250`$f_pvalue) < 0.05)

a$`9f8e1d9ee2c8`$b_pvalue
mean(a[[1]]$a_pvalue < 0.05)
mean(a[[1]]$b_pvalue < 0.05)
library(ggplot2)
x <- a[[1]]$a_theta_point
y <- a[[1]]$b_theta_point
df <- data.frame(
  value = c(x, y),
  param = factor(
    c(rep("a_theta_point", length(x)), rep("b_theta_point", length(y))),
    levels = c("a_theta_point", "b_theta_point")
  )
)

ggplot(subset(df, !is.na(value)), aes(x = param, y = value)) +
  geom_boxplot(notch = TRUE, outlier.alpha = 0.4, width = 0.5) +
  geom_jitter(height = 0, width = 0.1, alpha = 0.3, size = 1) +
  labs(x = NULL, y = "Estimate", title = "a_theta_point vs b_theta_point") +
  theme_minimal(base_size = 12)


z <- a[[1]]$b_z
z <- z[is.finite(z)]
df <- data.frame(z = z)

ggplot(df, aes(x = z)) +
  geom_histogram(aes(y = after_stat(density)),
                 bins = max(1, nclass.FD(z)),
                 fill = "grey85", color = "white") +
  geom_density(aes(color = "Kernel density"), linewidth = 1) +
  stat_function(fun = dnorm, args = list(mean = 0, sd = 1),
                aes(color = "N(0,1)"),
                linewidth = 0.9, linetype = "dashed") +
  geom_vline(xintercept = 0, linetype = "dotted", linewidth = 0.6) +
  scale_color_manual(name = NULL,
                     values = c("Kernel density" = "steelblue", "N(0,1)" = "red")) +
  labs(x = "b_z", y = "Density",
       title = "Distribution of b_z with standard normal overlay") +
  theme_minimal(base_size = 12) +
  theme(legend.position = "top")

if (fALSE) {
  n = 1000
  seed = NULL
  # ======================= 位点与 γ 抽样设定 ======================
  n_snps = 20L # 三路共用的位点数（每路各 n_snps 个 SNP）
  gamma_mu_os = 0.10
  gamma_sd_os = 0.0001   # 子代 γ ~ N(mu, sd^2)
  gamma_mu_fs = 0.1
  gamma_sd_fs = 0.0001   # 父亲 γ
  gamma_mu_ms = 0.1
  gamma_sd_ms = 0.0001   # 母亲 γ
  # 与数据生成器一致的等位基因频率范围（用于理论 E[Var(G)] 计算）
  maf_min = 0.1
  maf_max = 0.5
  # 两样本 MR：第二套样本是否与第一套共用“真 γ”
  use_same_gamma_for_h = TRUE
  # =================== 混杂/共享环境 & 因果/残差 ==================
  sigma_confounding_exp = 0.1
  sigma_correlation_exp = 0.1
  sigma_confounding_out = 0.1
  sigma_correlation_out = 0.1
  sigma_lon_sq = 1
  sigma_psi_sq = 1

  # ============================ 其它 =============================
  assortative_mating_strength = 0.5
  p = 1
  q = 1
  beta_exp_to_out = 0
  # =================== InSIDE 统一控制（相关系数法） ===================
  # 子代 α 与 子代 γ 的相关
  rho_inside_os = 0
  pi_valid_os = 1
  alpha_os_mu = 0.0
  alpha_os_sd = 0.05
  # 父 α 与 父 γ 的相关
  rho_inside_fs = 0
  pi_valid_fs = 1
  alpha_fs_mu = 0.0
  alpha_fs_sd = 0.05
  # 母 α 与 母 γ 的相关
  rho_inside_ms = 0
  pi_valid_ms = 1
  alpha_ms_mu = 0.0
  alpha_ms_sd = 0.05
  # 实现 gamma 和 alpha 的计算使用多元正态回归得到


}

test_typeone_function <- function(
  n = 1000,
  seed = NULL,
  # ======================= 位点与 γ 抽样设定 ======================
  n_snps = 20L,                       # 三路共用的位点数（每路各 n_snps 个 SNP）
  gamma_mu_os = 0.1, gamma_sd_os = 0.0001,   # 子代 γ ~ N(mu, sd^2)
  gamma_mu_fs = 0.05, gamma_sd_fs = 0.0001,   # 父亲 γ
  gamma_mu_ms = 0.07, gamma_sd_ms = 0.0001,   # 母亲 γ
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
  alpha_ms_sd = 0.05) {

  gamma_alpha_function <- function(gamma_mu_os, alpha_os_mu, rho_inside_os, gamma_sd_os, alpha_os_sd, n_snps) {
    mu_os_list <- c(rep(gamma_mu_os, n_snps), rep(alpha_os_mu, n_snps))

    Sigma_os <- diag(x = 1, nrow = 2 * n_snps)
    for (i in 1:(n_snps)) {
      j <- i + n_snps
      Sigma_os[i, j] <- rho_inside_os
      Sigma_os[j, i] <- rho_inside_os # 协方差矩阵是对称的
    }
    std_dev_a <- sqrt(gamma_sd_os)
    std_dev_b <- sqrt(alpha_os_sd)
    std_devs <- c(rep(std_dev_a, n_snps), rep(std_dev_b, n_snps))
    Sigma_os <- diag(std_devs) %*% Sigma_os %*% diag(std_devs)
    gamma_os <- mvrnorm(1, mu = mu_os_list, Sigma = Sigma_os)
    return(gamma_os)
  }

  gamma_os <- gamma_alpha_function(gamma_mu_os, alpha_os_mu, rho_inside_os, gamma_sd_os, alpha_os_sd, n_snps)
  gamma_fs <- gamma_alpha_function(gamma_mu_fs, alpha_fs_mu, rho_inside_fs, gamma_sd_fs, alpha_fs_sd, n_snps)
  gamma_ms <- gamma_alpha_function(gamma_mu_ms, alpha_ms_mu, rho_inside_ms, gamma_sd_ms, alpha_ms_sd, n_snps)


  valid_snps <- sample(1:n_snps, n_snps * pi_valid_os)
  gamma_os[(n_snps + valid_snps)] <- 0
  valid_snps <- sample(1:n_snps, n_snps * pi_valid_fs)
  gamma_fs[(n_snps + valid_snps)] <- 0
  gamma_ms[(n_snps + valid_snps)] <- 0

  # =================== 3) 两样本：第二套 γ 的选择 ===================
  if (isTRUE(use_same_gamma_for_h)) {
    h_os <- gamma_os[1:n_snps]
    h_fs <- gamma_fs[1:n_snps]
    h_ms <- gamma_ms[1:n_snps]
  } else {
    # 重抽并按同一目标 R² 方案缩放（与第一套在分布上匹配）
    h_os_base <- rnorm(n_snps, mean = gamma_mu_os, sd = gamma_sd_os)
    h_fs_base <- rnorm(n_snps, mean = gamma_mu_fs, sd = gamma_sd_fs)
    h_ms_base <- rnorm(n_snps, mean = gamma_mu_ms, sd = gamma_sd_ms)
    h_os <- h_os_base
    h_fs <- h_fs_base
    h_ms <- h_ms_base
  }

  # =================== 4) 生成数据（送入你的生成器） ===================
  data <- generate_mr_trio_data_matrix_ultra(
    n = n, seed = seed,
    # 暴露侧 γ（已按目标 R² 缩放）
    beta_os_to_oe_exp = gamma_os[1:n_snps],
    beta_fs_to_oe_exp = gamma_fs[1:n_snps],
    beta_ms_to_oe_exp = gamma_ms[1:n_snps],
    sigma_confounding_exp = sigma_confounding_exp,
    sigma_correlation_exp = sigma_correlation_exp,
    # 第二套（独立样本）的暴露效应
    h_beta_os_to_oe_exp = h_os,
    h_beta_fs_to_oe_exp = h_fs,
    h_beta_ms_to_oe_exp = h_ms,
    # 结局侧多效性 α：完全由 InSIDE 模块生成
    beta_os_to_oe_out = gamma_os[(n_snps + 1):(2 * n_snps)],
    beta_fs_to_oe_out = gamma_fs[(n_snps + 1):(2 * n_snps)],
    beta_ms_to_oe_out = gamma_ms[(n_snps + 1):(2 * n_snps)],
    sigma_confounding_out = sigma_confounding_out,
    sigma_correlation_out = sigma_correlation_out,
    beta_exp_to_out = beta_exp_to_out,
    sigma_lon_sq = sigma_lon_sq,
    sigma_psi_sq = sigma_psi_sq,
    assortative_mating_strength = assortative_mating_strength
  )
  # =================== 5) FGWAS 汇总与随机成员回归 ===================
  data_exp <- fgwas_for_trio_data(data$data_exp$data, predicted_outcome = "expose")
  data_out <- fgwas_for_trio_data(data$data_out$data, predicted_outcome = "outcome")


  beta_hat_exp <- data_exp$beta_hat
  beta_hat_out <- data_out$beta_hat
  beta_sigma_exp <- data_exp$beta_sigma
  beta_sigma_out <- data_out$beta_sigma
  sigma_vector_exp <- sapply(beta_sigma_exp, function(mat) sqrt(mat[1, 1]))
  sigma_vector_out <- sapply(beta_sigma_out, function(mat) sqrt(mat[1, 1]))
  a <- cml_family_new(a_values = 1:nrow(beta_hat_exp), b_values = 1:nrow(beta_hat_exp),
                      beta_hat_exp = beta_hat_exp,
                      beta_hat_out = beta_hat_out,
                      beta_sigma_exp = beta_sigma_exp, beta_sigma_out = beta_sigma_out, q = 1)
  res_a <- mr_cML_Overlap(
    beta_hat_exp[, 1], beta_hat_out[, 1],
    sigma_vector_exp, sigma_vector_out,
    n = n, rho = 0
  )
  print(res_a$MA_BIC_theta)
  print(res_a$MA_BIC_se)
  print(res_a$MA_BIC_p)
  print(head(arrange(a$results_with_weights, bic)))
  print(2 * pnorm(-abs(a$alpha_bma / a$se_bma)))
  return(list(a_p = res_a$MA_BIC_p, b_p = 2 * pnorm(-abs(a$alpha_bma / a$se_bma)), beta_sigma_out))


}

p_list <- rep(0, 300)
for (i in 1:300) {
  a <- test_typeone_function(n = 1000,
                             seed = NULL,
                             # ======================= 位点与 γ 抽样设定 ======================
                             n_snps = 20L,                       # 三路共用的位点数（每路各 n_snps 个 SNP）
                             gamma_mu_os = 0.1, gamma_sd_os = 0.0001,   # 子代 γ ~ N(mu, sd^2)
                             gamma_mu_fs = 0.05, gamma_sd_fs = 0.0001,   # 父亲 γ
                             gamma_mu_ms = 0.07, gamma_sd_ms = 0.0001,   # 母亲 γ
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
                             alpha_ms_sd = 0.05)
  p_list[i] <- a$b_p
}
mean(p_list < 0.05)