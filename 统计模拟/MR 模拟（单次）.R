# %% 加载必要的函数
library(dplyr)
library(MASS)
library(nlme)
library(parallel)
# library(pbapply)
# install.packages("devtools") # 安装其他代码的包
library(devtools)
# devtools::install_github("xue-hr/MRcML")
library(MRcML) # cML的实现
# devtools::install_github("rondolab/MR-PRESSO") # MR-PRSSO实现
# library(MRPRESSO) # MR_PRESSO 实现
# install.packages("MendelianRandomization")
library(MendelianRandomization)
# devtools::install_github("gqi/MRMix")
# library(MRMix)
# devtools::install_github("noahlorinczcomi/MRBEE")
# install.packages("cmlfamily_0.1.0.tar.gz", repos = NULL, type = "source")
# library(cmlfamily)
# %% 加载必要的包
source("三联体数据生成函数/三联体数据生成函数.r") #
source("FGWAS处理函数/FGWAS.r") # 加载 FGWAS 函数1
source("cML-family/cML-family-new/MRcML_family_MA.r")
source("cML-family/MR-family/MR_family.r")


triplet_family_simulation_once_robust <- function(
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

  return(results)
}

triplet_family_simulation_once_robust_new <- function(
# ======================= 样本量 & 随机性 =======================
n = 1000,
seed = NULL,
# ======================= 位点与 γ 抽样设定 ======================
n_snps = 10L,                       # 三路共用的位点数（每路各 n_snps 个 SNP）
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

  data_exp_lm <- fgwas_random_member_regression(data$data_exp$data, predicted_outcome = "expose")
  data_out_lm <- fgwas_random_member_regression(data$data_out$data, predicted_outcome = "outcome")

  beta_hat_exp_lm <- data_exp_lm$beta_hat
  beta_hat_out_lm <- data_out_lm$beta_hat
  sigma_vector_exp_lm <- sapply(data_exp_lm$beta_sigma, function(mat) sqrt(mat[1, 1]))
  sigma_vector_out_lm <- sapply(data_out_lm$beta_sigma, function(mat) sqrt(mat[1, 1]))

  # =================== 6) 方法评估（新顺序） ===================
  tryCatch({
    t1 <- Sys.time()
    res_b <- MRcML_family_dp(
      a_values = 1:n_snps, b_values = 0:n_snps,
      beta_hat_exp, beta_hat_out,
      beta_sigma_exp, beta_sigma_out,
      n = n, p = p, q = 1 / 3, T = 100
    )
    t2 <- Sys.time()
    results$b_theta_point <- res_b$alpha_bma
    results$b_theta_se <- res_b$se_bma
    results$b_z <- safe_z(res_b$alpha_bma, res_b$se_bma)
    results$b_p_value <- res_b$p_value
    results$b_duration <- sec_diff(t1, t2)
  }, error = function(e) { results$a_duration <<- NA_real_ })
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

  return(results)
}


triplet_family_simulation_once_robust_new_1 <- function(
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
    d_p_value = NA_real_, d_duration = NA_real_
  )

  # ============================ 小工具 =============================
  sec_diff <- function(t1, t2) as.numeric(difftime(t2, t1, units = "secs"))
  safe_z <- function(est, se) ifelse(is.finite(se) && se > 0, est / se, NA_real_)


  # 实现 gamma 和 alpha 的计算使用多元正态回归得到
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


  # =================== 6) 方法评估（新顺序） ===================
  # a) cML-family (FGWAS)  [原 b)]
  tryCatch({
    t1 <- Sys.time()
    res_a <- cml_family_new(
      a_values = 1:n_snps, b_values = 0:n_snps,
      beta_hat_exp, beta_hat_out,
      beta_sigma_exp, beta_sigma_out,
      n = n, p = p, q = 1
    )
    t2 <- Sys.time()
    results$a_theta_point <- res_a$alpha_bma
    results$a_theta_se <- res_a$se_bma
    results$a_z <- safe_z(res_a$alpha_bma, res_a$se_bma)
    results$a_p_value <- 2 * pnorm(abs(results$a_z), lower.tail = FALSE)
    results$a_duration <- sec_diff(t1, t2)
  }, error = function(e) { results$a_duration <<- NA_real_ })

  # b) cML-family (FGWAS)  [原 b)]
  tryCatch({
    t1 <- Sys.time()
    res_b <- cml_family_new(
      a_values = 1:n_snps, b_values = 0:n_snps,
      beta_hat_exp, beta_hat_out,
      beta_sigma_exp, beta_sigma_out,
      n = n, p = p, q = 1 / 2
    )
    t2 <- Sys.time()
    results$b_theta_point <- res_b$alpha_bma
    results$b_theta_se <- res_b$se_bma
    results$b_z <- safe_z(res_b$alpha_bma, res_b$se_bma)
    results$b_p_value <- 2 * pnorm(abs(results$b_z), lower.tail = FALSE)
    results$b_duration <- sec_diff(t1, t2)
  }, error = function(e) { results$a_duration <<- NA_real_ })

  # c) cML-family (FGWAS)  [原 b)]
  tryCatch({
    t1 <- Sys.time()
    res_c <- cml_family_new(
      a_values = 1:n_snps, b_values = 0:n_snps,
      beta_hat_exp, beta_hat_out,
      beta_sigma_exp, beta_sigma_out,
      n = n, p = p, q = 1 / 3
    )
    t2 <- Sys.time()
    results$c_theta_point <- res_c$alpha_bma
    results$c_theta_se <- res_c$se_bma
    results$c_z <- safe_z(res_c$alpha_bma, res_c$se_bma)
    results$c_p_value <- 2 * pnorm(abs(results$c_z), lower.tail = FALSE)
    results$c_duration <- sec_diff(t1, t2)
  }, error = function(e) { results$a_duration <<- NA_real_ })

  # d) cML-family (FGWAS)  [原 b)]
  tryCatch({
    t1 <- Sys.time()
    res_d <- MRcML_family_dp(
      a_values = 1:n_snps, b_values = 0:n_snps,
      beta_hat_exp, beta_hat_out,
      beta_sigma_exp, beta_sigma_out,
      n = n, p = p, q = 1 / 3, T = 300
    )
    t2 <- Sys.time()
    results$d_theta_point <- res_d$alpha_bma
    results$d_theta_se <- res_d$se_bma
    results$d_z <- safe_z(res_d$alpha_bma, res_d$se_bma)
    results$d_p_value <- res_d$p_value
    results$d_duration <- sec_diff(t1, t2)
  }, error = function(e) { results$a_duration <<- NA_real_ })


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
  data_input <- list(beta_hat_exp, beta_hat_out, beta_sigma_exp, beta_sigma_out)
  results <- list(results, data_input)
  return(results)
}


triplet_family_simulation_once_robust_q <- function(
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
    e_p_value = NA_real_, e_duration = NA_real_
  )

  # ============================ 小工具 =============================
  sec_diff <- function(t1, t2) as.numeric(difftime(t2, t1, units = "secs"))
  safe_z <- function(est, se) ifelse(is.finite(se) && se > 0, est / se, NA_real_)


  # 实现 gamma 和 alpha 的计算使用多元正态回归得到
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


  # =================== 6) 方法评估（新顺序） ===================
  # a) cML-family (FGWAS)  [原 b)]
  tryCatch({
    t1 <- Sys.time()
    res_a <- cml_family_new(
      a_values = 1:n_snps, b_values = 0:n_snps,
      beta_hat_exp, beta_hat_out,
      beta_sigma_exp, beta_sigma_out,
      n = n, p = p, q = 1
    )
    t2 <- Sys.time()
    results$a_theta_point <- res_a$alpha_bma
    results$a_theta_se <- res_a$se_bma
    results$a_z <- safe_z(res_a$alpha_bma, res_a$se_bma)
    results$a_p_value <- 2 * pnorm(abs(results$a_z), lower.tail = FALSE)
    results$a_duration <- sec_diff(t1, t2)
  }, error = function(e) { results$a_duration <<- NA_real_ })

  # b) cML-family (FGWAS)  [原 b)]
  tryCatch({
    t1 <- Sys.time()
    res_b <- cml_family_new(
      a_values = 1:n_snps, b_values = 0:n_snps,
      beta_hat_exp, beta_hat_out,
      beta_sigma_exp, beta_sigma_out,
      n = n, p = p, q = 1 / 2
    )
    t2 <- Sys.time()
    results$b_theta_point <- res_b$alpha_bma
    results$b_theta_se <- res_b$se_bma
    results$b_z <- safe_z(res_b$alpha_bma, res_b$se_bma)
    results$b_p_value <- 2 * pnorm(abs(results$b_z), lower.tail = FALSE)
    results$b_duration <- sec_diff(t1, t2)
  }, error = function(e) { results$a_duration <<- NA_real_ })

  # c) cML-family (FGWAS)  [原 b)]
  tryCatch({
    t1 <- Sys.time()
    res_c <- cml_family_new(
      a_values = 1:n_snps, b_values = 0:n_snps,
      beta_hat_exp, beta_hat_out,
      beta_sigma_exp, beta_sigma_out,
      n = n, p = p, q = 1 / 3
    )
    t2 <- Sys.time()
    results$c_theta_point <- res_c$alpha_bma
    results$c_theta_se <- res_c$se_bma
    results$c_z <- safe_z(res_c$alpha_bma, res_c$se_bma)
    results$c_p_value <- 2 * pnorm(abs(results$c_z), lower.tail = FALSE)
    results$c_duration <- sec_diff(t1, t2)
  }, error = function(e) { results$a_duration <<- NA_real_ })

  # d) cML-family (FGWAS)  [原 b)]
  tryCatch({
    t1 <- Sys.time()
    res_d <- cml_family_new(
      a_values = 1:n_snps, b_values = 0:n_snps,
      beta_hat_exp, beta_hat_out,
      beta_sigma_exp, beta_sigma_out,
      n = n, p = p, q = 1 / 4
    )
    t2 <- Sys.time()
    results$d_theta_point <- res_d$alpha_bma
    results$d_theta_se <- res_d$se_bma
    results$d_z <- safe_z(res_d$alpha_bma, res_d$se_bma)
    results$d_p_value <- 2 * pnorm(abs(results$d_z), lower.tail = FALSE)
    results$d_duration <- sec_diff(t1, t2)
  }, error = function(e) { results$a_duration <<- NA_real_ })

  # e) cML-family (FGWAS)  [原 b)]
  tryCatch({
    t1 <- Sys.time()
    res_e <- cml_family_new(
      a_values = 1:n_snps, b_values = 0:n_snps,
      beta_hat_exp, beta_hat_out,
      beta_sigma_exp, beta_sigma_out,
      n = n, p = p, q = 1 / 5
    )
    t2 <- Sys.time()
    results$e_theta_point <- res_e$alpha_bma
    results$e_theta_se <- res_e$se_bma
    results$e_z <- safe_z(res_e$alpha_bma, res_e$se_bma)
    results$e_p_value <- 2 * pnorm(abs(results$e_z), lower.tail = FALSE)
    results$e_duration <- sec_diff(t1, t2)
  }, error = function(e) { results$a_duration <<- NA_real_ })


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

  return(results)
}


# 函数参数
if (FALSE) {
  n = 1000
  seed = NULL
  # ======================= 位点与 γ 抽样设定 ======================
  n_snps = 10L # 三路共用的位点数（每路各 n_snps 个 SNP）
  gamma_mu_os = 0.10
  gamma_sd_os = 0.02   # 子代 γ ~ N(mu, sd^2)
  gamma_mu_fs = 0.05
  gamma_sd_fs = 0.01   # 父亲 γ
  gamma_mu_ms = 0.05
  gamma_sd_ms = 0.01   # 母亲 γ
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
}

if (FALSE) {
  a <- triplet_family_simulation_once_robust()
  a
  pvalue_list <- rep(0, 500)
  for (i in 1:500) {
    results <- triplet_family_simulation_once_robust(
      # ======================= 样本量 & 随机性 =======================
      n = 10000,
      seed = NULL,
      # ======================= 位点与 γ 抽样设定 ======================
      n_snps = 10L,                       # 三路共用的位点数（每路各 n_snps 个 SNP）
      gamma_mu_os = 0.15, gamma_sd_os = 0.0001,   # 子代 γ ~ N(mu, sd^2)
      gamma_mu_fs = 0.15, gamma_sd_fs = 0.0001,   # 父亲 γ
      gamma_mu_ms = 0.15, gamma_sd_ms = 0.0001,   # 母亲 γ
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
    results$b_p_value
    pvalue_list[i] <- results$b_p_value
  }
  mean(pvalue_list < 0.05)
}
# 多核模拟
if (FALSE) {
  library(parallel)

  n_iter <- 500
  # 合理利用 CPU，给系统留 1 核
  cores <- max(1, detectCores() - 1)

  run_one <- function(i) {
    # 把原来的参数原封不动搬过来，只把 seed 设成 i，保证每次不同、整体可复现
    results <- triplet_family_simulation_once_robust(
      # ======================= 样本量 & 随机性 =======================
      n = 20000,
      seed = i,
      # ======================= 位点与 γ 抽样设定 ======================
      n_snps = 20L,
      gamma_mu_os = 0.15, gamma_sd_os = 0.0001,
      gamma_mu_fs = 0.15, gamma_sd_fs = 0.0001,
      gamma_mu_ms = 0.15, gamma_sd_ms = 0.0001,
      maf_min = 0.3, maf_max = 0.5,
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
      assortative_mating_strength = 10000,
      p = 1, q = 1,
      # =================== InSIDE 统一控制（相关系数法） ===================
      rho_inside_os = 0,
      pi_valid_os = 1,
      alpha_os_mu = 0.0,
      alpha_os_sd = 0.0001,
      rho_inside_fs = 0,
      pi_valid_fs = 1,
      alpha_fs_mu = 0.0,
      alpha_fs_sd = 0.0001,
      rho_inside_ms = 0,
      pi_valid_ms = 1,
      alpha_ms_mu = 0.0,
      alpha_ms_sd = 0.0001
    )
    results$b_p_value
  }

  # 并行执行
  pvalue_list <- unlist(
    mclapply(1:n_iter, run_one, mc.cores = cores, mc.preschedule = TRUE)
  )

  # 结果
  mean(pvalue_list < 0.05, na.rm = TRUE)


}