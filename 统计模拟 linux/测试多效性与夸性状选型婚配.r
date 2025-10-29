library(tidyverse)

test_triplet_family_simulation_once_robust <- function(
# ======================= 样本量 & 随机性 =======================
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
alpha_ms_sd = 0.05, rsq_index = FALSE, ...
) {
  if (!is.null(seed)) set.seed(seed)

  # ===================== 结果骨架（含诊断与R²） =====================
  results <- list(
    a_theta_point = NA_real_, a_theta_se = NA_real_, a_z = NA_real_,
    a_p_value = NA_real_, a_duration = NA_real_,
    b_theta_point = NA_real_, b_theta_se = NA_real_, b_z = NA_real_,
    b_p_value = NA_real_, b_duration = NA_real_,
    c_theta_point = NA_real_, c_theta_se = NA_real_, c_z = NA_real_,
    c_p_value = NA_real_, c_duration = NA_real_,
    d_theta_point = NA_real_, d_theta_se = NA_real_, d_z = NA_real_,
    d_p_value = NA_real_, d_duration = NA_real_,
    e_theta_point = NA_real_, e_theta_se = NA_real_, e_z = NA_real_,
    e_p_value = NA_real_, e_duration = NA_real_,
    f_theta_point = NA_real_, f_theta_se = NA_real_, f_z = NA_real_,
    f_p_value = NA_real_, f_duration = NA_real_,
    g_theta_point = NA_real_, g_theta_se = NA_real_, g_z = NA_real_,
    g_p_value = NA_real_, g_duration = NA_real_,
    h_theta_point = NA_real_, h_theta_se = NA_real_, h_z = NA_real_,
    h_p_value = NA_real_, h_duration = NA_real_,
    i_theta_point = NA_real_, i_theta_se = NA_real_, i_z = NA_real_,
    i_p_value = NA_real_, i_duration = NA_real_,
    j_theta_point = NA_real_, j_theta_se = NA_real_, j_z = NA_real_,
    j_p_value = NA_real_, j_duration = NA_real_
  )

  # ============================ 小工具 =============================
  sec_diff <- function(t1, t2) as.numeric(difftime(t2, t1, units = "secs"))
  safe_z <- function(est, se) ifelse(is.finite(se) && se > 0, est / se, NA_real_)

  make_mr_input <- function(bx, bxse, by, byse) {
    tryCatch(
      MendelianRandomization::mr_input(
        bx = as.vector(bx), bxse = as.vector(bxse),
        by = as.vector(by), byse = as.vector(byse)
      ),
      error = function(e) NULL
    )
  }

  # E[Var(G)] for G~Binom(2,p), p~Unif[a,b]
  .EVarG_unif <- function(a, b) {
    Ep <- (a + b) / 2
    Ep2 <- (b^3 - a^3) / (3 * (b - a))
    2 * (Ep - Ep2)
  }


  # 实现 gamma 和 alpha 的计算使用多元正态回归得到
  gamma_alpha_function <- function(gamma_mu_os, alpha_os_mu,
                                   rho_inside_os, gamma_sd_os,
                                   alpha_os_sd, n_snps) {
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

  gamma_os <- gamma_alpha_function(gamma_mu_os, alpha_os_mu,
                                   rho_inside_os, gamma_sd_os, alpha_os_sd, n_snps)
  gamma_fs <- gamma_alpha_function(gamma_mu_fs, alpha_fs_mu,
                                   rho_inside_fs, gamma_sd_fs, alpha_fs_sd, n_snps)
  gamma_ms <- gamma_alpha_function(gamma_mu_ms, alpha_ms_mu,
                                   rho_inside_ms, gamma_sd_ms, alpha_ms_sd, n_snps)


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

  data_exp_lm <- fgwas_random_member_regression(data$data_exp$data, predicted_outcome = "expose")
  data_out_lm <- fgwas_random_member_regression(data$data_out$data, predicted_outcome = "outcome")

  beta_hat_exp_lm <- data_exp_lm$beta_hat
  beta_hat_out_lm <- data_out_lm$beta_hat
  sigma_vector_exp_lm <- sapply(data_exp_lm$beta_sigma, function(mat) sqrt(mat[1, 1]))
  sigma_vector_out_lm <- sapply(data_out_lm$beta_sigma, function(mat) sqrt(mat[1, 1]))

  # =================== 6) 方法评估（新顺序） ===================
  # a) cML-family (FGWAS)  [原 b)]
  tryCatch({
    t1 <- Sys.time()
    res_a <- cml_family_new(
      a_values = 1:n_snps, b_values = 0:n_snps,
      beta_hat_exp, beta_hat_out,
      beta_sigma_exp, beta_sigma_out,
      n = n, p = p, q = q
    )
    t2 <- Sys.time()
    results$a_theta_point <- res_a$alpha_bma
    results$a_theta_se <- res_a$se_bma
    results$a_z <- safe_z(res_a$alpha_bma, res_a$se_bma)
    results$a_p_value <- 2 * pnorm(abs(results$a_z), lower.tail = FALSE)
    results$a_duration <- sec_diff(t1, t2)
  }, error = function(e) { results$a_duration <<- NA_real_ })

  # b) MR-family (FGWAS)   [原 j)]
  tryCatch({
    t1 <- Sys.time()
    res_b <- mr_family(
      beta_hat_exp = beta_hat_exp,
      beta_hat_out = beta_hat_out,
      beta_sigma_exp = beta_sigma_exp,
      beta_sigma_out = beta_sigma_out,
      alpha_init = 0.0, max_iter = 100, tol = 1e-6
    )
    t2 <- Sys.time()
    results$b_theta_point <- res_b$alpha_point
    results$b_theta_se <- res_b$alpha_se
    results$b_z <- safe_z(res_b$alpha_point, res_b$alpha_se)
    results$b_p_value <- res_b$p_value
    results$b_duration <- sec_diff(t1, t2)
  }, error = function(e) { results$b_duration <<- NA_real_ })

  # c) cML_Overlap (FGWAS) [原 a)]
  tryCatch({
    t1 <- Sys.time()
    res_c <- mr_cML_Overlap(
      beta_hat_exp[, 1], beta_hat_out[, 1],
      sigma_vector_exp, sigma_vector_out,
      n = n, rho = 0
    )
    t2 <- Sys.time()
    results$c_theta_point <- res_c$MA_BIC_theta
    results$c_theta_se <- res_c$MA_BIC_se
    results$c_z <- safe_z(res_c$MA_BIC_theta, res_c$MA_BIC_se)
    results$c_p_value <- res_c$MA_BIC_p
    results$c_duration <- sec_diff(t1, t2)
  }, error = function(e) { results$c_duration <<- NA_real_ })

  # d) IVW (FGWAS)         [原 c)]
  tryCatch({
    inp <- make_mr_input(
      bx = beta_hat_exp[, 1], bxse = sigma_vector_exp,
      by = beta_hat_out[, 1], byse = sigma_vector_out
    ); if (is.null(inp)) stop("mr_input failed for IVW (FGWAS)")
    t1 <- Sys.time(); res_d <- MendelianRandomization::mr_ivw(inp); t2 <- Sys.time()
    results$d_theta_point <- res_d$Estimate
    results$d_theta_se <- res_d$StdError
    results$d_z <- safe_z(res_d$Estimate, res_d$StdError)
    results$d_p_value <- res_d$Pvalue
    results$d_duration <- sec_diff(t1, t2)
  }, error = function(e) { results$d_duration <<- NA_real_ })

  # e) MR-Egger (FGWAS)    [原 d)]
  tryCatch({
    inp <- make_mr_input(
      bx = beta_hat_exp[, 1], bxse = sigma_vector_exp,
      by = beta_hat_out[, 1], byse = sigma_vector_out
    ); if (is.null(inp)) stop("mr_input failed for Egger (FGWAS)")
    t1 <- Sys.time(); res_e <- MendelianRandomization::mr_egger(inp); t2 <- Sys.time()
    results$e_theta_point <- res_e$Estimate
    results$e_theta_se <- res_e$StdError.Est
    results$e_z <- safe_z(res_e$Estimate, res_e$StdError.Est)
    results$e_p_value <- res_e$Causal.pval
    results$e_duration <- sec_diff(t1, t2)
  }, error = function(e) { results$e_duration <<- NA_real_ })

  # f) MR-Lasso (FGWAS)    [原 e)]
  tryCatch({
    inp <- make_mr_input(
      bx = beta_hat_exp[, 1], bxse = sigma_vector_exp,
      by = beta_hat_out[, 1], byse = sigma_vector_out
    ); if (is.null(inp)) stop("mr_input failed for Lasso (FGWAS)")
    t1 <- Sys.time(); res_f <- MendelianRandomization::mr_lasso(inp); t2 <- Sys.time()
    results$f_theta_point <- res_f$Estimate
    results$f_theta_se <- res_f$StdError
    results$f_z <- safe_z(res_f$Estimate, res_f$StdError)
    results$f_p_value <- res_f$Pvalue
    results$f_duration <- sec_diff(t1, t2)
  }, error = function(e) { results$f_duration <<- NA_real_ })

  # g) cML_Overlap (LM)    [原 f)]
  tryCatch({
    t1 <- Sys.time()
    res_g <- mr_cML_Overlap(
      beta_hat_exp_lm, beta_hat_out_lm,
      sigma_vector_exp_lm, sigma_vector_out_lm,
      n = n, rho = 0
    )
    t2 <- Sys.time()
    results$g_theta_point <- res_g$MA_BIC_theta
    results$g_theta_se <- res_g$MA_BIC_se
    results$g_z <- safe_z(res_g$MA_BIC_theta, res_g$MA_BIC_se)
    results$g_p_value <- res_g$MA_BIC_p
    results$g_duration <- sec_diff(t1, t2)
  }, error = function(e) { results$g_duration <<- NA_real_ })

  # h) IVW (LM)            [原 g)]
  tryCatch({
    inp <- make_mr_input(
      bx = beta_hat_exp_lm, bxse = sigma_vector_exp_lm,
      by = beta_hat_out_lm, byse = sigma_vector_out_lm
    ); if (is.null(inp)) stop("mr_input failed for IVW (LM)")
    t1 <- Sys.time(); res_h <- MendelianRandomization::mr_ivw(inp); t2 <- Sys.time()
    results$h_theta_point <- res_h$Estimate
    results$h_theta_se <- res_h$StdError
    results$h_z <- safe_z(res_h$Estimate, res_h$StdError)
    results$h_p_value <- res_h$Pvalue
    results$h_duration <- sec_diff(t1, t2)
  }, error = function(e) { results$h_duration <<- NA_real_ })

  # i) MR-Egger (LM)       [原 h)]
  tryCatch({
    inp <- make_mr_input(
      bx = beta_hat_exp_lm, bxse = sigma_vector_exp_lm,
      by = beta_hat_out_lm, byse = sigma_vector_out_lm
    ); if (is.null(inp)) stop("mr_input failed for Egger (LM)")
    t1 <- Sys.time(); res_i <- MendelianRandomization::mr_egger(inp); t2 <- Sys.time()
    results$i_theta_point <- res_i$Estimate
    results$i_theta_se <- res_i$StdError.Est
    results$i_z <- safe_z(res_i$Estimate, res_i$StdError.Est)
    results$i_p_value <- res_i$Causal.pval
    results$i_duration <- sec_diff(t1, t2)
  }, error = function(e) { results$i_duration <<- NA_real_ })

  # j) MR-Lasso (LM)       [原 i)]
  tryCatch({
    inp <- make_mr_input(
      bx = beta_hat_exp_lm, bxse = sigma_vector_exp_lm,
      by = beta_hat_out_lm, byse = sigma_vector_out_lm
    ); if (is.null(inp)) stop("mr_input failed for Lasso (LM)")
    t1 <- Sys.time(); res_j <- MendelianRandomization::mr_lasso(inp); t2 <- Sys.time()
    results$j_theta_point <- res_j$Estimate
    results$j_theta_se <- res_j$StdError
    results$j_z <- safe_z(res_j$Estimate, res_j$StdError)
    results$j_p_value <- res_j$Pvalue
    results$j_duration <- sec_diff(t1, t2)
  }, error = function(e) { results$j_duration <<- NA_real_ })
  ve <- data$data_exp$variance_explained
  if (!is.null(ve)) {
    exp_rows <- which(as.character(ve$Variable) == "Exposure")
    if (length(exp_rows)) {
      ve_x <- ve[exp_rows,]

      get_prop <- function(key) {
        idx <- which(grepl(key, ve_x$Component, fixed = TRUE))
        if (length(idx)) as.numeric(ve_x$Proportion[idx[1]]) else NA_real_
      }

      r2_os <- get_prop("Offspring SNPs")
      r2_fs <- get_prop("Father SNPs")
      r2_ms <- get_prop("Mother SNPs")
      results$realized_R2_exp_offspring <- r2_os
      results$realized_R2_exp_father <- r2_fs
      results$realized_R2_exp_mother <- r2_ms
      results$realized_R2_exp_total <- sum(r2_os, r2_fs, r2_ms, na.rm = TRUE)
    }
  }
  if (rsq_index) {
    results$father_snps <- data$data_exp$data$father_snps
    results$mother_snps <- data$data_exp$data$mother_snps
    results$offspring_snps <- data$data_exp$data$offspring_snps
    results$offspring_expose <- data$data_exp$data$offspring_expose
  }
  input_data <- tibble(beta_hat_exp = data_exp$beta_hat,
                       beta_hat_out = data_out$beta_hat,
                       beta_sigma_exp = data_exp$beta_sigma,
                       beta_sigma_out = data_out$beta_sigma,
                       gamma_os_exp = gamma_os[1:n_snps],
                       gamma_fs_exp = gamma_fs[1:n_snps],
                       gamma_ms_exp = gamma_ms[1:n_snps],
                       gamma_os_out = gamma_os[(n_snps + 1):(2 * n_snps)],
                       gamma_fs_out = gamma_fs[(n_snps + 1):(2 * n_snps)],
                       gamma_ms_out = gamma_ms[(n_snps + 1):(2 * n_snps)])
  results <- list(input_data, results, data)
  return(results)
}
n <- 200
pvalue_list <- rep(0, n)
for (i in 1:n) {
  test_1 <- test_triplet_family_simulation_once_robust( # ======================= 样本量 & 随机性 =======================
    n = 10000,
    seed = NULL,
    # ======================= 位点与 γ 抽样设定 ======================
    n_snps = 10L,                       # 三路共用的位点数（每路各 n_snps 个 SNP）
    gamma_mu_os = 0.15, gamma_sd_os = 0.0001,   # 子代 γ ~ N(mu, sd^2)
    gamma_mu_fs = 0.15, gamma_sd_fs = 0.0001,   # 父亲 γ
    gamma_mu_ms = 0.15, gamma_sd_ms = 0.0001,   # 母亲 γ
    # =================== 混杂/共享环境 & 因果/残差 ==================
    beta_exp_to_out = 0,
    # ============================ 其它 =============================
    assortative_mating_strength = 0,
    p = 1, q = 1 / 3,
    # =================== InSIDE 统一控制（相关系数法） ===================
    # 子代 α 与 子代 γ 的相关
    rho_inside_os = 0,
    pi_valid_os = 0.5,
    alpha_os_mu = 500,
    alpha_os_sd = 0.05,
    # 父 α 与 父 γ 的相关
    rho_inside_fs = 0,
    pi_valid_fs = 1,
    alpha_fs_mu = 0.1,
    alpha_fs_sd = 0.05,
    # 母 α 与 母 γ 的相关
    rho_inside_ms = 0,
    pi_valid_ms = 1,
    alpha_ms_mu = 0.1,
    alpha_ms_sd = 0.05, rsq_index = FALSE)
  test_1[[1]]$beta_hat_exp
  test_1[[1]]$beta_hat_out
  test_1[[2]]$a_p_value
  test_1[[1]]$gamma_os_out
  test_1[[1]]$gamma_fs_out
  test_1[[1]]$gamma_ms_out
  test_1[[1]]$gamma_os_exp
  test_1[[1]]$gamma_fs_exp
  test_1[[1]]$gamma_ms_exp


  beta_hat_exp <- test_1[[1]]$beta_hat_exp
  beta_hat_out <- test_1[[1]]$beta_hat_out
  beta_sigma_out <- test_1[[1]]$beta_sigma_out
  beta_sigma_exp <- test_1[[1]]$beta_sigma_exp
  n_snps <- nrow(beta_hat_exp)

  beta_hat_out[, 1]
  beta_hat_out[, 2]
  beta_hat_out[, 3]
  a <- which(beta_hat_out[, 1] > 30)

  point_1 <- mean(beta_hat_out[-a, 1] / beta_hat_exp[-a, 1])
  point_2 <- mean(beta_hat_out[-a, 2] / beta_hat_exp[-a, 2])
  point_3 <- mean(beta_hat_out[-a, 3] / beta_hat_exp[-a, 3])

  test_3 <- mr_family(beta_hat_exp[-a,], beta_hat_out[-a,],
                      beta_sigma_exp[-a], beta_sigma_out[-a])
  pvalue_list[i] <- test_3$p_value
}
mean(pvalue_list < 0.05)


lm(data_exp$data$offspring_outcome ~ data_exp$data$offspring_snps[, 4] +
  data_exp$data$father_snps[, 4] +
  data_exp$data$mother_snps[, 4])


# 基本参数
n = 10000
seed = NULL
# --- 暴露(Exposure)的效应系数 ---
beta_os_to_oe_exp = test_1[[1]]$gamma_os_exp # 子女自身SNP
beta_fs_to_oe_exp = test_1[[1]]$gamma_fs_exp # 父亲SNP (遗传叠加)
beta_ms_to_oe_exp = test_1[[1]]$gamma_ms_exp # 母亲SNP (遗传叠加)
sigma_confounding_exp = 0.1 # 混杂U的方差
sigma_correlation_exp = 0.1 # 共享环境C的方差
# --- 暴露(Exposure)的效应系数（异质性） ---
h_beta_os_to_oe_exp = test_1[[1]]$gamma_os_exp # 子女自身SNP
h_beta_fs_to_oe_exp = test_1[[1]]$gamma_fs_exp  # 父亲SNP (遗传叠加)
h_beta_ms_to_oe_exp = test_1[[1]]$gamma_ms_exp # 母亲SNP (遗传叠加)
# --- 结局(Outcome)的效应系数 ---
beta_os_to_oe_out = test_1[[1]]$gamma_os_out # 水平多效性
beta_fs_to_oe_out = test_1[[1]]$gamma_fs_out
beta_ms_to_oe_out = test_1[[1]]$gamma_ms_out
sigma_confounding_out = 0.1 # 混杂U对结局的方差
sigma_correlation_out = 0.1 # 共享环境C对结局的方差
# --- 直接设定的参数 ---
beta_exp_to_out = 0 # 因果效应
sigma_lon_sq = 1 # 暴露的独立残差方差 (基准)
sigma_psi_sq = 1 # 结局的独立残差方差 (基准)
# --- 模拟流程控制参数 ---
assortative_mating_strength = 100
# ===== 新增：是否启用跨性状 & 方向（最小侵入式改动） =====
am_cross_trait = TRUE
am_cross_direction = c("Fexp_Mout", "Fout_Mexp")[1]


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


idx_gpf <- order(.z(gpf_exp) + rnorm(n, 0, noise_sd))
idx_gmf <- order(.z(gmf_out_proto) + rnorm(n, 0, noise_sd))

paired_gmf_index <- integer(n); paired_gmf_index[idx_gpf] <- idx_gmf
gmf_data$snps <- gmf_data$snps[paired_gmf_index, , drop = FALSE]
gmf_exp <- gmf_exp[paired_gmf_index]
conf_gmf <- conf_gmf[paired_gmf_index]


idx_gpm <- order(.z(gpm_exp) + rnorm(n, 0, noise_sd))
idx_gmm <- order(.z(gmm_out_proto) + rnorm(n, 0, noise_sd))

paired_gmm_index <- integer(n); paired_gmm_index[idx_gpm] <- idx_gmm
gmm_data$snps <- gmm_data$snps[paired_gmm_index, , drop = FALSE]
gmm_exp <- gmm_exp[paired_gmm_index]
conf_gmm <- conf_gmm[paired_gmm_index]
gmm_out_proto <- gmm_out_proto[paired_gmm_index]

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

# “proto outcome”（不含共享环境；残差=0）
f_out_proto <- generate_phenotype(f_data$snps, gpf_data$snps, gmf_data$snps,
                                  beta_os_to_oe_out, beta_fs_to_oe_out, beta_ms_to_oe_out,
                                  confounding_exp_f, residual_var = 0,
                                  causal_term = beta_exp_to_out * f_data$expose)
m_out_proto <- generate_phenotype(m_data$snps, gpm_data$snps, gmm_data$snps,
                                  beta_os_to_oe_out, beta_fs_to_oe_out, beta_ms_to_oe_out,
                                  confounding_exp_m, residual_var = 0,
                                  causal_term = beta_exp_to_out * m_data$expose)


f_rank <- .z(f_data$expose + rnorm(n, mean = 0, sd = noise_sd))
m_rank <- .z(m_out_proto + rnorm(n, mean = 0, sd = noise_sd)) # 仅母方加微噪声（与旧逻辑一致）
idx_f <- order(f_rank)
idx_m <- order(m_rank)
paired_m_index <- integer(n); paired_m_index[idx_f] <- idx_m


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
                                               beta_os_to_oe_exp, beta_fs_to_oe_exp,
                                               beta_ms_to_oe_exp,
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

lm(offspring_outcome ~ offspring_snps[, 8] +
  f_data$snps[, 8] +
  m_data$snps[, 8])