library(dplyr)
library(MASS)
library(nlme)
library(parallel) # library(pbapply)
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
# source("cML-family/cML-family-new/MRcML_family_MA.r")
source("cML-family/cML-family-new/MRcML_family_MA_ver2.r")
source("cML-family/cML-family-new/MRcML_family_MA_ver3.r")
source("cML-family/MR-family/MR_family.r")


make_mr_input <- function(bx, bxse, by, byse) {
    tryCatch(
        MendelianRandomization::mr_input(
            bx = as.vector(bx), bxse = as.vector(bxse),
            by = as.vector(by), byse = as.vector(byse)
        ),
        error = function(e) NULL
    )
}
triplet_family_simulation_once_robust <- function(
  # ======================= 样本量 & 随机性 =======================
  n = 1000,
  seed = NULL,
  # ======================= 位点与 γ 抽样设定 ======================
  n_snps = 20L, # 三路共用的位点数（每路各 n_snps 个 SNP）
  gamma_mu_os = 0.1, gamma_sd_os = 0.0001, # 子代 γ ~ N(mu, sd^2)
  gamma_mu_fs = 0.05, gamma_sd_fs = 0.0001, # 父亲 γ
  gamma_mu_ms = 0.07, gamma_sd_ms = 0.0001, # 母亲 γ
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

    gamma_os <- gamma_alpha_function(
        gamma_mu_os,
        alpha_os_mu, rho_inside_os, gamma_sd_os, alpha_os_sd, n_snps
    )
    gamma_fs <- gamma_alpha_function(
        gamma_mu_fs,
        alpha_fs_mu, rho_inside_fs, gamma_sd_fs, alpha_fs_sd, n_snps
    )
    gamma_ms <- gamma_alpha_function(
        gamma_mu_ms,
        alpha_ms_mu, rho_inside_ms, gamma_sd_ms, alpha_ms_sd, n_snps
    )


    valid_snps <- sample(1:n_snps, n_snps * pi_valid_os)
    gamma_os[(n_snps + valid_snps)] <- 0
    valid_snps <- sample(1:n_snps, n_snps * pi_valid_fs)
    gamma_fs[(n_snps + valid_snps)] <- 0
    gamma_ms[(n_snps + valid_snps)] <- 0

    add_random_offset_10pct_mean <- function(x, offset_sd_factor = 0.2) {
        mu <- mean(x)
        target_mu <- 1.1 * mu # 均值提升 10%

        # 先生成一串以 0 为均值的随机偏移，方差大小可调
        off_raw <- rnorm(length(x), mean = 0, sd = offset_sd_factor * sd(x))

        # 调整这串偏移的均值，让它的均值 = 目标均值 - 原均值
        delta_mu <- target_mu - mu # 这里其实就是 0.1 * mu
        off <- off_raw - mean(off_raw) + delta_mu

        # 返回加了偏移的新向量
        x + off
    }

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
        h_os <- add_random_offset_10pct_mean(h_os_base, offset_sd_factor = 0.2)
        h_fs <- add_random_offset_10pct_mean(h_fs_base, offset_sd_factor = 0.2)
        h_ms <- add_random_offset_10pct_mean(h_ms_base, offset_sd_factor = 0.2)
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
        assortative_mating_strength = assortative_mating_strength,
        am_cross_trait = TRUE,
        am_cross_direction = c("Fexp_Mout", "Fout_Mexp")[1]
    )
    # =================== 5) FGWAS 汇总与随机成员回归 ===================
    data_exp <- fgwas_for_trio_data(data$data_exp$data,
        predicted_outcome = "expose"
    )
    data_out <- fgwas_for_trio_data(data$data_out$data,
        predicted_outcome = "outcome"
    )


    beta_hat_exp <- data_exp$beta_hat
    beta_hat_out <- data_out$beta_hat
    beta_sigma_exp <- data_exp$beta_sigma
    beta_sigma_out <- data_out$beta_sigma

    sigma_vector_exp <- sapply(
        beta_sigma_exp,
        function(mat) sqrt(mat[1, 1])
    )
    sigma_vector_out <- sapply(
        beta_sigma_out,
        function(mat) sqrt(mat[1, 1])
    )

    data_exp_lm <- fgwas_random_member_regression(data$data_exp$data,
        predicted_outcome = "expose"
    )
    data_out_lm <- fgwas_random_member_regression(data$data_out$data,
        predicted_outcome = "outcome"
    )

    beta_hat_exp_lm <- data_exp_lm$beta_hat
    beta_hat_out_lm <- data_out_lm$beta_hat
    sigma_vector_exp_lm <- sapply(
        data_exp_lm$beta_sigma,
        function(mat) sqrt(mat[1, 1])
    )
    sigma_vector_out_lm <- sapply(
        data_out_lm$beta_sigma,
        function(mat) sqrt(mat[1, 1])
    )

    # =================== 6) 方法评估（新顺序） ===================
    # a) cML-family (FGWAS)  [原 b)]
    tryCatch(
        {
            t1 <- Sys.time()
            res_a <- cml_family_new_fast(
                a_values = 1:n_snps, b_values = 0:n_snps,
                beta_hat_exp, beta_hat_out,
                beta_sigma_exp, beta_sigma_out,
                n = n, p = p, q = q
            )
            # arrange(res_a$results_with_weights, bic)
            t2 <- Sys.time()
            results$a_theta_point <- res_a$alpha_bma
            results$a_theta_se <- res_a$se_bma
            results$a_z <- safe_z(res_a$alpha_bma, res_a$se_bma)
            results$a_p_value <- 2 * pnorm(abs(results$a_z),
                lower.tail = FALSE
            )
            results$a_duration <- sec_diff(t1, t2)
        },
        error = function(e) {
            results$a_duration <<- NA_real_
        }
    )

    # b) MR-family (FGWAS)   [原 j)]
    tryCatch(
        {
            t1 <- Sys.time()
            # res_b <- mr_family(
            #   beta_hat_exp = beta_hat_exp,
            #   beta_hat_out = beta_hat_out,
            #   beta_sigma_exp = beta_sigma_exp,
            #   beta_sigma_out = beta_sigma_out,
            #   alpha_init = 0.0, max_iter = 100, tol = 1e-6
            # )
            t2 <- Sys.time()
            results$b_theta_point <- res_b$alpha_point
            results$b_theta_se <- res_b$alpha_se
            results$b_z <- safe_z(res_b$alpha_point, res_b$alpha_se)
            results$b_p_value <- res_b$p_value
            results$b_duration <- sec_diff(t1, t2)
        },
        error = function(e) {
            results$b_duration <<- NA_real_
        }
    )

    # c) cML_Overlap (FGWAS) [原 a)]
    tryCatch(
        {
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
        },
        error = function(e) {
            results$c_duration <<- NA_real_
        }
    )

    # d) IVW (FGWAS)         [原 c)]
    tryCatch(
        {
            inp <- make_mr_input(
                bx = beta_hat_exp[, 1], bxse = sigma_vector_exp,
                by = beta_hat_out[, 1], byse = sigma_vector_out
            )
            if (is.null(inp)) stop("mr_input failed for IVW (FGWAS)")
            t1 <- Sys.time()
            res_d <- MendelianRandomization::mr_ivw(inp)
            t2 <- Sys.time()
            results$d_theta_point <- res_d$Estimate
            results$d_theta_se <- res_d$StdError
            results$d_z <- safe_z(res_d$Estimate, res_d$StdError)
            results$d_p_value <- res_d$Pvalue
            results$d_duration <- sec_diff(t1, t2)
        },
        error = function(e) {
            results$d_duration <<- NA_real_
        }
    )

    # e) MR-Egger (FGWAS)    [原 d)]
    tryCatch(
        {
            inp <- make_mr_input(
                bx = beta_hat_exp[, 1], bxse = sigma_vector_exp,
                by = beta_hat_out[, 1], byse = sigma_vector_out
            )
            if (is.null(inp)) stop("mr_input failed for Egger (FGWAS)")
            t1 <- Sys.time()
            res_e <- MendelianRandomization::mr_egger(inp)
            t2 <- Sys.time()
            results$e_theta_point <- res_e$Estimate
            results$e_theta_se <- res_e$StdError.Est
            results$e_z <- safe_z(res_e$Estimate, res_e$StdError.Est)
            results$e_p_value <- res_e$Causal.pval
            results$e_duration <- sec_diff(t1, t2)
        },
        error = function(e) {
            results$e_duration <<- NA_real_
        }
    )

    # f) MR-Lasso (FGWAS)    [原 e)]
    tryCatch(
        {
            inp <- make_mr_input(
                bx = beta_hat_exp[, 1], bxse = sigma_vector_exp,
                by = beta_hat_out[, 1], byse = sigma_vector_out
            )
            if (is.null(inp)) stop("mr_input failed for Lasso (FGWAS)")
            t1 <- Sys.time()
            res_f <- MendelianRandomization::mr_lasso(inp)
            t2 <- Sys.time()
            results$f_theta_point <- res_f$Estimate
            results$f_theta_se <- res_f$StdError
            results$f_z <- safe_z(res_f$Estimate, res_f$StdError)
            results$f_p_value <- res_f$Pvalue
            results$f_duration <- sec_diff(t1, t2)
        },
        error = function(e) {
            results$f_duration <<- NA_real_
        }
    )

    # g) cML_Overlap (LM)    [原 f)]
    tryCatch(
        {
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
        },
        error = function(e) {
            results$g_duration <<- NA_real_
        }
    )

    # h) IVW (LM)            [原 g)]
    tryCatch(
        {
            inp <- make_mr_input(
                bx = beta_hat_exp_lm, bxse = sigma_vector_exp_lm,
                by = beta_hat_out_lm, byse = sigma_vector_out_lm
            )
            if (is.null(inp)) stop("mr_input failed for IVW (LM)")
            t1 <- Sys.time()
            res_h <- MendelianRandomization::mr_ivw(inp)
            t2 <- Sys.time()
            results$h_theta_point <- res_h$Estimate
            results$h_theta_se <- res_h$StdError
            results$h_z <- safe_z(res_h$Estimate, res_h$StdError)
            results$h_p_value <- res_h$Pvalue
            results$h_duration <- sec_diff(t1, t2)
        },
        error = function(e) {
            results$h_duration <<- NA_real_
        }
    )

    # i) MR-Egger (LM)       [原 h)]
    tryCatch(
        {
            inp <- make_mr_input(
                bx = beta_hat_exp_lm, bxse = sigma_vector_exp_lm,
                by = beta_hat_out_lm, byse = sigma_vector_out_lm
            )
            if (is.null(inp)) stop("mr_input failed for Egger (LM)")
            t1 <- Sys.time()
            res_i <- MendelianRandomization::mr_egger(inp)
            t2 <- Sys.time()
            results$i_theta_point <- res_i$Estimate
            results$i_theta_se <- res_i$StdError.Est
            results$i_z <- safe_z(res_i$Estimate, res_i$StdError.Est)
            results$i_p_value <- res_i$Causal.pval
            results$i_duration <- sec_diff(t1, t2)
        },
        error = function(e) {
            results$i_duration <<- NA_real_
        }
    )

    # j) MR-Lasso (LM)       [原 i)]
    tryCatch(
        {
            inp <- make_mr_input(
                bx = beta_hat_exp_lm, bxse = sigma_vector_exp_lm,
                by = beta_hat_out_lm, byse = sigma_vector_out_lm
            )
            if (is.null(inp)) stop("mr_input failed for Lasso (LM)")
            t1 <- Sys.time()
            res_j <- MendelianRandomization::mr_lasso(inp)
            t2 <- Sys.time()
            results$j_theta_point <- res_j$Estimate
            results$j_theta_se <- res_j$StdError
            results$j_z <- safe_z(res_j$Estimate, res_j$StdError)
            results$j_p_value <- res_j$Pvalue
            results$j_duration <- sec_diff(t1, t2)
        },
        error = function(e) {
            results$j_duration <<- NA_real_
        }
    )
    ve <- data$data_exp$variance_explained
    if (!is.null(ve)) {
        exp_rows <- which(as.character(ve$Variable) == "Exposure")
        if (length(exp_rows)) {
            ve_x <- ve[exp_rows, ]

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
triplet_family_simulation_check_ratios <- function(
  # ======================= 样本量 & 随机性 =======================
  n = 1000,
  seed = NULL,
  # ======================= 位点与 γ 抽样设定 ======================
  n_snps = 20L,
  gamma_mu_os = 0.1, gamma_sd_os = 0.0001,
  gamma_mu_fs = 0.05, gamma_sd_fs = 0.0001,
  gamma_mu_ms = 0.07, gamma_sd_ms = 0.0001,
  maf_min = 0.1, maf_max = 0.5,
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
  p = 1, q = 1 / 3,
  # =================== InSIDE 统一控制 ===================
  rho_inside_os = 0, pi_valid_os = 1, alpha_os_mu = 0.0, alpha_os_sd = 0.05,
  rho_inside_fs = 0, pi_valid_fs = 1, alpha_fs_mu = 0.0, alpha_fs_sd = 0.05,
  rho_inside_ms = 0, pi_valid_ms = 1, alpha_ms_mu = 0.0, alpha_ms_sd = 0.05,
  rsq_index = FALSE
) {
    if (!is.null(seed)) set.seed(seed)

    # =================== 1. Gamma 和 Alpha 生成 ===================
    gamma_alpha_function <- function(gamma_mu, alpha_mu, rho_inside, gamma_sd, alpha_sd, n_snps) {
        mu_list <- c(rep(gamma_mu, n_snps), rep(alpha_mu, n_snps))
        Sigma <- diag(x = 1, nrow = 2 * n_snps)
        for (i in 1:n_snps) {
            j <- i + n_snps
            Sigma[i, j] <- rho_inside
            Sigma[j, i] <- rho_inside
        }
        std_a <- sqrt(gamma_sd)
        std_b <- sqrt(alpha_sd)
        scale_diag <- diag(c(rep(std_a, n_snps), rep(std_b, n_snps)))
        Sigma <- scale_diag %*% Sigma %*% scale_diag
        MASS::mvrnorm(1, mu = mu_list, Sigma = Sigma)
    }

    gamma_os <- gamma_alpha_function(gamma_mu_os, alpha_os_mu, rho_inside_os, gamma_sd_os, alpha_os_sd, n_snps)
    gamma_fs <- gamma_alpha_function(gamma_mu_fs, alpha_fs_mu, rho_inside_fs, gamma_sd_fs, alpha_fs_sd, n_snps)
    gamma_ms <- gamma_alpha_function(gamma_mu_ms, alpha_ms_mu, rho_inside_ms, gamma_sd_ms, alpha_ms_sd, n_snps)

    # =================== 修改重点：固定顺序设置无效位点 ===================
    # 逻辑：前 N * (1 - pi) 个为无效，剩余的强制设为有效 (alpha = 0)

    # --- 设置子代 (OS) ---
    n_invalid_os <- round(n_snps * (1 - pi_valid_os))
    # 如果存在有效位点（即无效数量 < 总数），则将后面的位点 outcome effect 设为 0
    if (n_invalid_os < n_snps) {
        # 对应的索引范围：(n_snps + 第一个有效位点) 到 (2*n_snps)
        idx_start <- n_snps + n_invalid_os + 1
        idx_end <- 2 * n_snps
        gamma_os[idx_start:idx_end] <- 0
    }

    # --- 设置父亲 (FS) ---
    n_invalid_fs <- round(n_snps * (1 - pi_valid_fs))
    if (n_invalid_fs < n_snps) {
        idx_start <- n_snps + n_invalid_fs + 1
        idx_end <- 2 * n_snps
        gamma_fs[idx_start:idx_end] <- 0
    }

    # --- 设置母亲 (MS) ---
    n_invalid_ms <- round(n_snps * (1 - pi_valid_ms))
    if (n_invalid_ms < n_snps) {
        idx_start <- n_snps + n_invalid_ms + 1
        idx_end <- 2 * n_snps
        gamma_ms[idx_start:idx_end] <- 0
    }

    # =================== 2. 两样本设置 & 数据生成 ===================
    add_random_offset_10pct_mean <- function(x, offset_sd_factor = 0.2) {
        mu <- mean(x)
        target_mu <- 1.1 * mu
        off_raw <- rnorm(length(x), mean = 0, sd = offset_sd_factor * sd(x))
        delta_mu <- target_mu - mu
        off <- off_raw - mean(off_raw) + delta_mu
        x + off
    }

    if (isTRUE(use_same_gamma_for_h)) {
        h_os <- gamma_os[1:n_snps]
        h_fs <- gamma_fs[1:n_snps]
        h_ms <- gamma_ms[1:n_snps]
    } else {
        h_os_base <- rnorm(n_snps, mean = gamma_mu_os, sd = gamma_sd_os)
        h_fs_base <- rnorm(n_snps, mean = gamma_mu_fs, sd = gamma_sd_fs)
        h_ms_base <- rnorm(n_snps, mean = gamma_mu_ms, sd = gamma_sd_ms)
        h_os <- add_random_offset_10pct_mean(h_os_base)
        h_fs <- add_random_offset_10pct_mean(h_fs_base)
        h_ms <- add_random_offset_10pct_mean(h_ms_base)
    }

    data <- generate_mr_trio_data_matrix_ultra(
        n = n, seed = seed,
        beta_os_to_oe_exp = gamma_os[1:n_snps], beta_fs_to_oe_exp = gamma_fs[1:n_snps], beta_ms_to_oe_exp = gamma_ms[1:n_snps],
        sigma_confounding_exp = sigma_confounding_exp, sigma_correlation_exp = sigma_correlation_exp,
        h_beta_os_to_oe_exp = h_os, h_beta_fs_to_oe_exp = h_fs, h_beta_ms_to_oe_exp = h_ms,
        beta_os_to_oe_out = gamma_os[(n_snps + 1):(2 * n_snps)], beta_fs_to_oe_out = gamma_fs[(n_snps + 1):(2 * n_snps)], beta_ms_to_oe_out = gamma_ms[(n_snps + 1):(2 * n_snps)],
        sigma_confounding_out = sigma_confounding_out, sigma_correlation_out = sigma_correlation_out, beta_exp_to_out = beta_exp_to_out,
        sigma_lon_sq = sigma_lon_sq, sigma_psi_sq = sigma_psi_sq,
        assortative_mating_strength = assortative_mating_strength,
        am_cross_trait = TRUE, am_cross_direction = c("Fexp_Mout", "Fout_Mexp")[1]
    )

    # =================== 3. 计算 Summary Statistics ===================
    data_exp <- fgwas_for_trio_data(data$data_exp$data, predicted_outcome = "expose")
    data_out <- fgwas_for_trio_data(data$data_out$data, predicted_outcome = "outcome")

    beta_hat_exp <- data_exp$beta_hat
    beta_hat_out <- data_out$beta_hat

    # =================== 4. 计算比值并格式化输出 ===================
    ratio_mat <- beta_hat_out / beta_hat_exp

    results_list <- list()
    for (i in 1:n_snps) {
        # SNP 1 到 SNP K (K = n_snps * (1-pi)) 是无效的
        # SNP K+1 到 SNP N 是有效的
        results_list[[paste0("ratio_os_", i)]] <- ratio_mat[i, 1]
        results_list[[paste0("ratio_fs_", i)]] <- ratio_mat[i, 2]
        results_list[[paste0("ratio_ms_", i)]] <- ratio_mat[i, 3]
    }

    return(results_list)
}


triplet_family_simulation_once_robust_ver3 <- function(
  # ======================= 样本量 & 随机性 =======================
  n = 30000,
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
  assortative_mating_strength = 1,
  p = 1, q = 1 / 3,
  # =================== InSIDE 统一控制（相关系数法） ===================
  # 子代 α 与 子代 γ 的相关
  rho_inside_os = 0,
  pi_valid_os = 0.7,
  alpha_os_mu = 0.2,
  alpha_os_sd = 0.01,
  # 父 α 与 父 γ 的相关
  rho_inside_fs = 0,
  pi_valid_fs = 0.7,
  alpha_fs_mu = 0.2,
  alpha_fs_sd = 0.01,
  # 母 α 与 母 γ 的相关
  rho_inside_ms = 0,
  pi_valid_ms = 0.7,
  alpha_ms_mu = 0.2,
  alpha_ms_sd = 0.01, rsq_index = FALSE, ...
) {
    if (!is.null(seed)) set.seed(seed)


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
    gamma_alpha_function <- function(gamma_mu_os,
                                     alpha_os_mu, rho_inside_os, gamma_sd_os, alpha_os_sd, n_snps) {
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

    gamma_os <- gamma_alpha_function(
        gamma_mu_os,
        alpha_os_mu, rho_inside_os, gamma_sd_os, alpha_os_sd, n_snps
    )
    gamma_fs <- gamma_alpha_function(
        gamma_mu_fs,
        alpha_fs_mu, rho_inside_fs, gamma_sd_fs, alpha_fs_sd, n_snps
    )
    gamma_ms <- gamma_alpha_function(
        gamma_mu_ms,
        alpha_ms_mu, rho_inside_ms, gamma_sd_ms, alpha_ms_sd, n_snps
    )


    valid_snps <- sample(1:n_snps, n_snps * pi_valid_os)
    gamma_os[(n_snps + valid_snps)] <- 0
    valid_snps <- sample(1:n_snps, n_snps * pi_valid_fs)
    gamma_fs[(n_snps + valid_snps)] <- 0
    gamma_ms[(n_snps + valid_snps)] <- 0

    add_random_offset_10pct_mean <- function(x, offset_sd_factor = 0.2) {
        mu <- mean(x)
        target_mu <- 1.1 * mu # 均值提升 10%

        # 先生成一串以 0 为均值的随机偏移，方差大小可调
        off_raw <- rnorm(length(x), mean = 0, sd = offset_sd_factor * sd(x))

        # 调整这串偏移的均值，让它的均值 = 目标均值 - 原均值
        delta_mu <- target_mu - mu # 这里其实就是 0.1 * mu
        off <- off_raw - mean(off_raw) + delta_mu

        # 返回加了偏移的新向量
        x + off
    }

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
        h_os <- add_random_offset_10pct_mean(h_os_base, offset_sd_factor = 0.2)
        h_fs <- add_random_offset_10pct_mean(h_fs_base, offset_sd_factor = 0.2)
        h_ms <- add_random_offset_10pct_mean(h_ms_base, offset_sd_factor = 0.2)
    }

    data <- generate_mr_trio_data_matrix_ultra(
        n = n, seed = seed,
        beta_os_to_oe_exp = gamma_os[1:n_snps], beta_fs_to_oe_exp = gamma_fs[1:n_snps], beta_ms_to_oe_exp = gamma_ms[1:n_snps],
        sigma_confounding_exp = sigma_confounding_exp, sigma_correlation_exp = sigma_correlation_exp,
        h_beta_os_to_oe_exp = h_os, h_beta_fs_to_oe_exp = h_fs, h_beta_ms_to_oe_exp = h_ms,
        beta_os_to_oe_out = gamma_os[(n_snps + 1):(2 * n_snps)], beta_fs_to_oe_out = gamma_fs[(n_snps + 1):(2 * n_snps)], beta_ms_to_oe_out = gamma_ms[(n_snps + 1):(2 * n_snps)],
        sigma_confounding_out = sigma_confounding_out, sigma_correlation_out = sigma_correlation_out, beta_exp_to_out = beta_exp_to_out,
        sigma_lon_sq = sigma_lon_sq, sigma_psi_sq = sigma_psi_sq, assortative_mating_strength = assortative_mating_strength,
        am_cross_trait = TRUE, am_cross_direction = c("Fexp_Mout", "Fout_Mexp")[1]
    )

    data_exp <- fgwas_for_trio_data(data$data_exp$data, predicted_outcome = "expose")
    data_out <- fgwas_for_trio_data(data$data_out$data, predicted_outcome = "outcome")
    beta_hat_exp <- data_exp$beta_hat
    beta_hat_out <- data_out$beta_hat
    beta_sigma_exp <- data_exp$beta_sigma
    beta_sigma_out <- data_out$beta_sigma

    sigma_vector_exp <- sapply(beta_sigma_exp, function(mat) sqrt(mat[1, 1]))
    sigma_vector_out <- sapply(beta_sigma_out, function(mat) sqrt(mat[1, 1]))

    data_exp_lm <- fgwas_random_member_regression(data$data_exp$data,
        predicted_outcome = "expose"
    )
    data_out_lm <- fgwas_random_member_regression(data$data_out$data,
        predicted_outcome = "outcome"
    )
    beta_hat_exp_lm <- data_exp_lm$beta_hat
    beta_hat_out_lm <- data_out_lm$beta_hat
    sigma_vector_exp_lm <- sapply(
        data_exp_lm$beta_sigma,
        function(mat) sqrt(mat[1, 1])
    )
    sigma_vector_out_lm <- sapply(
        data_out_lm$beta_sigma,
        function(mat) sqrt(mat[1, 1])
    )

    # =================== 6) 方法评估 ===================

    # 定义变量用于存储 Method A 的 r_am P值
    p_ram_val <- NA_real_

    # --- a) cML-family (FGWAS) [Ver3] ---
    tryCatch(
        {
            t1 <- Sys.time()
            res_a <- cml_family_fixed_gamma(
                a_values = 1:n_snps, b_values = 0:n_snps,
                beta_hat_exp, beta_hat_out,
                beta_sigma_exp, beta_sigma_out,
                n = n, p = p, q = q
            )
            t2 <- Sys.time()
            results$a_theta_point <- res_a$alpha_bma
            results$a_theta_se <- res_a$se_alpha_bma
            results$a_z <- safe_z(
                res_a$alpha_bma,
                res_a$se_alpha_bm
            )
            results$a_p_value <- 2 * pnorm(abs(results$a_z),
                lower.tail = FALSE
            )
            results$a_duration <- sec_diff(t1, t2)
        },
        error = function(e) {
            results$a_duration <<- NA_real_
        }
    )


    # --- c) cML_Overlap (FGWAS) ---
    tryCatch(
        {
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
        },
        error = function(e) {
            results$c_duration <<- NA_real_
        }
    )

    # --- d) IVW (FGWAS) ---
    tryCatch(
        {
            inp <- make_mr_input(beta_hat_exp[, 1], sigma_vector_exp, beta_hat_out[, 1], sigma_vector_out)
            if (!is.null(inp)) {
                t1 <- Sys.time()
                res_d <- MendelianRandomization::mr_ivw(inp)
                t2 <- Sys.time()
                results$d_theta_point <- res_d$Estimate
                results$d_theta_se <- res_d$StdError
                results$d_z <- safe_z(res_d$Estimate, res_d$StdError)
                results$d_p_value <- res_d$Pvalue
                results$d_duration <- sec_diff(t1, t2)
            }
        },
        error = function(e) {
            results$d_duration <<- NA_real_
        }
    )

    # --- e) MR-Egger (FGWAS) ---
    tryCatch(
        {
            inp <- make_mr_input(beta_hat_exp[, 1], sigma_vector_exp, beta_hat_out[, 1], sigma_vector_out)
            if (!is.null(inp)) {
                t1 <- Sys.time()
                res_e <- MendelianRandomization::mr_egger(inp)
                t2 <- Sys.time()
                results$e_theta_point <- res_e$Estimate
                results$e_theta_se <- res_e$StdError.Est
                results$e_z <- safe_z(res_e$Estimate, res_e$StdError.Est)
                results$e_p_value <- res_e$Causal.pval
                results$e_duration <- sec_diff(t1, t2)
            }
        },
        error = function(e) {
            results$e_duration <<- NA_real_
        }
    )

    # --- f) MR-Lasso (FGWAS) ---
    tryCatch(
        {
            inp <- make_mr_input(beta_hat_exp[, 1], sigma_vector_exp, beta_hat_out[, 1], sigma_vector_out)
            if (!is.null(inp)) {
                t1 <- Sys.time()
                res_f <- MendelianRandomization::mr_lasso(inp)
                t2 <- Sys.time()
                results$f_theta_point <- res_f$Estimate
                results$f_theta_se <- res_f$StdError
                results$f_z <- safe_z(res_f$Estimate, res_f$StdError)
                results$f_p_value <- res_f$Pvalue
                results$f_duration <- sec_diff(t1, t2)
            }
        },
        error = function(e) {
            results$f_duration <<- NA_real_
        }
    )

    # --- g) cML_Overlap (LM) ---
    tryCatch(
        {
            t1 <- Sys.time()
            res_g <- mr_cML_Overlap(beta_hat_exp_lm, beta_hat_out_lm, sigma_vector_exp_lm, sigma_vector_out_lm, n = n, rho = 0)
            t2 <- Sys.time()
            results$g_theta_point <- res_g$MA_BIC_theta
            results$g_theta_se <- res_g$MA_BIC_se
            results$g_z <- safe_z(res_g$MA_BIC_theta, res_g$MA_BIC_se)
            results$g_p_value <- res_g$MA_BIC_p
            results$g_duration <- sec_diff(t1, t2)
        },
        error = function(e) {
            results$g_duration <<- NA_real_
        }
    )

    # --- h) IVW (LM) ---
    tryCatch(
        {
            inp <- make_mr_input(beta_hat_exp_lm, sigma_vector_exp_lm, beta_hat_out_lm, sigma_vector_out_lm)
            if (!is.null(inp)) {
                t1 <- Sys.time()
                res_h <- MendelianRandomization::mr_ivw(inp)
                t2 <- Sys.time()
                results$h_theta_point <- res_h$Estimate
                results$h_theta_se <- res_h$StdError
                results$h_z <- safe_z(res_h$Estimate, res_h$StdError)
                results$h_p_value <- res_h$Pvalue
                results$h_duration <- sec_diff(t1, t2)
            }
        },
        error = function(e) {
            results$h_duration <<- NA_real_
        }
    )

    # --- i) MR-Egger (LM) ---
    tryCatch(
        {
            inp <- make_mr_input(beta_hat_exp_lm, sigma_vector_exp_lm, beta_hat_out_lm, sigma_vector_out_lm)
            if (!is.null(inp)) {
                t1 <- Sys.time()
                res_i <- MendelianRandomization::mr_egger(inp)
                t2 <- Sys.time()
                results$i_theta_point <- res_i$Estimate
                results$i_theta_se <- res_i$StdError.Est
                results$i_z <- safe_z(res_i$Estimate, res_i$StdError.Est)
                results$i_p_value <- res_i$Causal.pval
                results$i_duration <- sec_diff(t1, t2)
            }
        },
        error = function(e) {
            results$i_duration <<- NA_real_
        }
    )

    # --- j) MR-Lasso (LM) ---
    tryCatch(
        {
            inp <- make_mr_input(beta_hat_exp_lm, sigma_vector_exp_lm, beta_hat_out_lm, sigma_vector_out_lm)
            if (!is.null(inp)) {
                t1 <- Sys.time()
                res_j <- MendelianRandomization::mr_lasso(inp)
                t2 <- Sys.time()
                results$j_theta_point <- res_j$Estimate
                results$j_theta_se <- res_j$StdError
                results$j_z <- safe_z(res_j$Estimate, res_j$StdError)
                results$j_p_value <- res_j$Pvalue
                results$j_duration <- sec_diff(t1, t2)
            }
        },
        error = function(e) {
            results$j_duration <<- NA_real_
        }
    )

    # R2 计算 (保持不变)
    ve <- data$data_exp$variance_explained
    if (!is.null(ve)) {
        exp_rows <- which(as.character(ve$Variable) == "Exposure")
        if (length(exp_rows)) {
            ve_x <- ve[exp_rows, ]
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

triplet_family_simulation_once_robust_T <- function(
  # ======================= 样本量 & 随机性 =======================
  n = 1000,
  seed = NULL,
  # ======================= 位点与 γ 抽样设定 ======================
  n_snps = 10L, # 三路共用的位点数（每路各 n_snps 个 SNP）
  gamma_mu_os = 0.15, gamma_sd_os = 0.0001, # 子代 γ ~ N(mu, sd^2)
  gamma_mu_fs = 0.07, gamma_sd_fs = 0.0001, # 父亲 γ
  gamma_mu_ms = 0.1, gamma_sd_ms = 0.0001, # 母亲 γ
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
        assortative_mating_strength = assortative_mating_strength,
        am_cross_trait = TRUE,
        am_cross_direction = c("Fexp_Mout", "Fout_Mexp")[1]
    )
    # =================== 5) FGWAS 汇总与随机成员回归 ===================
    data_exp <- fgwas_for_trio_data(data$data_exp$data,
        predicted_outcome = "expose"
    )
    data_out <- fgwas_for_trio_data(data$data_out$data,
        predicted_outcome = "outcome"
    )


    beta_hat_exp <- data_exp$beta_hat
    beta_hat_out <- data_out$beta_hat
    beta_sigma_exp <- data_exp$beta_sigma
    beta_sigma_out <- data_out$beta_sigma

    sigma_vector_exp <- sapply(
        beta_sigma_exp,
        function(mat) sqrt(mat[1, 1])
    )
    sigma_vector_out <- sapply(
        beta_sigma_out,
        function(mat) sqrt(mat[1, 1])
    )

    data_exp_lm <- fgwas_random_member_regression(data$data_exp$data,
        predicted_outcome = "expose"
    )
    data_out_lm <- fgwas_random_member_regression(data$data_out$data,
        predicted_outcome = "outcome"
    )

    beta_hat_exp_lm <- data_exp_lm$beta_hat
    beta_hat_out_lm <- data_out_lm$beta_hat
    sigma_vector_exp_lm <- sapply(
        data_exp_lm$beta_sigma,
        function(mat) sqrt(mat[1, 1])
    )
    sigma_vector_out_lm <- sapply(
        data_out_lm$beta_sigma,
        function(mat) sqrt(mat[1, 1])
    )

    # =================== 6) 方法评估（新顺序） ===================
    # a) cML-family (FGWAS)  [原 b)]
    tryCatch(
        {
            t1 <- Sys.time()
            res_a <- cml_family_new_T(
                a_values = 1:n_snps, b_values = 0:n_snps,
                beta_hat_exp, beta_hat_out,
                beta_sigma_exp, beta_sigma_out,
                n = n, p = p, q = q, imbalance_target_eff = 150
            )
            # arrange(res_a$results_with_weights, bic)
            t2 <- Sys.time()
            results$a_theta_point <- res_a$alpha_bma
            results$a_theta_se <- res_a$se_bma
            results$a_z <- safe_z(res_a$alpha_bma, res_a$se_bma)
            results$a_p_value <- 2 * pnorm(abs(results$a_z),
                lower.tail = FALSE
            )
            results$a_duration <- sec_diff(t1, t2)
        },
        error = function(e) {
            results$a_duration <<- NA_real_
        }
    )

    # b) MR-family (FGWAS)   [原 j)]
    tryCatch(
        {
            t1 <- Sys.time()
            res_b <- cml_family_new(
                a_values = 1:n_snps, b_values = 0:n_snps,
                beta_hat_exp, beta_hat_out,
                beta_sigma_exp, beta_sigma_out,
                n = n, p = p, q = q
            )
            t2 <- Sys.time()
            results$b_theta_point <- res_b$alpha_bma
            results$b_theta_se <- res_b$se_bma
            results$b_z <- safe_z(res_b$alpha_bma, res_b$se_bma)
            results$b_p_value <- 2 * pnorm(abs(results$a_z),
                lower.tail = FALSE
            )
            results$b_duration <- sec_diff(t1, t2)
        },
        error = function(e) {
            results$b_duration <<- NA_real_
        }
    )

    # c) cML_Overlap (FGWAS) [原 a)]
    tryCatch(
        {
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
        },
        error = function(e) {
            results$c_duration <<- NA_real_
        }
    )

    # d) IVW (FGWAS)         [原 c)]
    tryCatch(
        {
            inp <- make_mr_input(
                bx = beta_hat_exp[, 1], bxse = sigma_vector_exp,
                by = beta_hat_out[, 1], byse = sigma_vector_out
            )
            if (is.null(inp)) stop("mr_input failed for IVW (FGWAS)")
            t1 <- Sys.time()
            res_d <- MendelianRandomization::mr_ivw(inp)
            t2 <- Sys.time()
            results$d_theta_point <- res_d$Estimate
            results$d_theta_se <- res_d$StdError
            results$d_z <- safe_z(res_d$Estimate, res_d$StdError)
            results$d_p_value <- res_d$Pvalue
            results$d_duration <- sec_diff(t1, t2)
        },
        error = function(e) {
            results$d_duration <<- NA_real_
        }
    )

    # e) MR-Egger (FGWAS)    [原 d)]
    tryCatch(
        {
            inp <- make_mr_input(
                bx = beta_hat_exp[, 1], bxse = sigma_vector_exp,
                by = beta_hat_out[, 1], byse = sigma_vector_out
            )
            if (is.null(inp)) stop("mr_input failed for Egger (FGWAS)")
            t1 <- Sys.time()
            res_e <- MendelianRandomization::mr_egger(inp)
            t2 <- Sys.time()
            results$e_theta_point <- res_e$Estimate
            results$e_theta_se <- res_e$StdError.Est
            results$e_z <- safe_z(res_e$Estimate, res_e$StdError.Est)
            results$e_p_value <- res_e$Causal.pval
            results$e_duration <- sec_diff(t1, t2)
        },
        error = function(e) {
            results$e_duration <<- NA_real_
        }
    )

    # f) MR-Lasso (FGWAS)    [原 e)]
    tryCatch(
        {
            inp <- make_mr_input(
                bx = beta_hat_exp[, 1], bxse = sigma_vector_exp,
                by = beta_hat_out[, 1], byse = sigma_vector_out
            )
            if (is.null(inp)) stop("mr_input failed for Lasso (FGWAS)")
            t1 <- Sys.time()
            res_f <- MendelianRandomization::mr_lasso(inp)
            t2 <- Sys.time()
            results$f_theta_point <- res_f$Estimate
            results$f_theta_se <- res_f$StdError
            results$f_z <- safe_z(res_f$Estimate, res_f$StdError)
            results$f_p_value <- res_f$Pvalue
            results$f_duration <- sec_diff(t1, t2)
        },
        error = function(e) {
            results$f_duration <<- NA_real_
        }
    )

    # g) cML_Overlap (LM)    [原 f)]
    tryCatch(
        {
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
        },
        error = function(e) {
            results$g_duration <<- NA_real_
        }
    )

    # h) IVW (LM)            [原 g)]
    tryCatch(
        {
            inp <- make_mr_input(
                bx = beta_hat_exp_lm, bxse = sigma_vector_exp_lm,
                by = beta_hat_out_lm, byse = sigma_vector_out_lm
            )
            if (is.null(inp)) stop("mr_input failed for IVW (LM)")
            t1 <- Sys.time()
            res_h <- MendelianRandomization::mr_ivw(inp)
            t2 <- Sys.time()
            results$h_theta_point <- res_h$Estimate
            results$h_theta_se <- res_h$StdError
            results$h_z <- safe_z(res_h$Estimate, res_h$StdError)
            results$h_p_value <- res_h$Pvalue
            results$h_duration <- sec_diff(t1, t2)
        },
        error = function(e) {
            results$h_duration <<- NA_real_
        }
    )

    # i) MR-Egger (LM)       [原 h)]
    tryCatch(
        {
            inp <- make_mr_input(
                bx = beta_hat_exp_lm, bxse = sigma_vector_exp_lm,
                by = beta_hat_out_lm, byse = sigma_vector_out_lm
            )
            if (is.null(inp)) stop("mr_input failed for Egger (LM)")
            t1 <- Sys.time()
            res_i <- MendelianRandomization::mr_egger(inp)
            t2 <- Sys.time()
            results$i_theta_point <- res_i$Estimate
            results$i_theta_se <- res_i$StdError.Est
            results$i_z <- safe_z(res_i$Estimate, res_i$StdError.Est)
            results$i_p_value <- res_i$Causal.pval
            results$i_duration <- sec_diff(t1, t2)
        },
        error = function(e) {
            results$i_duration <<- NA_real_
        }
    )

    # j) MR-Lasso (LM)       [原 i)]
    tryCatch(
        {
            inp <- make_mr_input(
                bx = beta_hat_exp_lm, bxse = sigma_vector_exp_lm,
                by = beta_hat_out_lm, byse = sigma_vector_out_lm
            )
            if (is.null(inp)) stop("mr_input failed for Lasso (LM)")
            t1 <- Sys.time()
            res_j <- MendelianRandomization::mr_lasso(inp)
            t2 <- Sys.time()
            results$j_theta_point <- res_j$Estimate
            results$j_theta_se <- res_j$StdError
            results$j_z <- safe_z(res_j$Estimate, res_j$StdError)
            results$j_p_value <- res_j$Pvalue
            results$j_duration <- sec_diff(t1, t2)
        },
        error = function(e) {
            results$j_duration <<- NA_real_
        }
    )
    ve <- data$data_exp$variance_explained
    if (!is.null(ve)) {
        exp_rows <- which(as.character(ve$Variable) == "Exposure")
        if (length(exp_rows)) {
            ve_x <- ve[exp_rows, ]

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
  n_snps = 10L, # 三路共用的位点数（每路各 n_snps 个 SNP）
  gamma_mu_os = 0.1, gamma_sd_os = 0.0001, # 子代 γ ~ N(mu, sd^2)
  gamma_mu_fs = 0.05, gamma_sd_fs = 0.0001, # 父亲 γ
  gamma_mu_ms = 0.07, gamma_sd_ms = 0.0001, # 母亲 γ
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
    tryCatch(
        {
            t1 <- Sys.time()
            res_b <- MRcML_family_dp_fast(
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
        },
        error = function(e) {
            results$a_duration <<- NA_real_
        }
    )
    # a) cML-family (FGWAS)  [原 b)]
    tryCatch(
        {
            t1 <- Sys.time()
            res_a <- cml_family_new_fast(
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
        },
        error = function(e) {
            results$a_duration <<- NA_real_
        }
    )

    # c) cML_Overlap (FGWAS) [原 a)]
    tryCatch(
        {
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
        },
        error = function(e) {
            results$c_duration <<- NA_real_
        }
    )

    # d) IVW (FGWAS)         [原 c)]
    tryCatch(
        {
            inp <- make_mr_input(
                bx = beta_hat_exp[, 1], bxse = sigma_vector_exp,
                by = beta_hat_out[, 1], byse = sigma_vector_out
            )
            if (is.null(inp)) stop("mr_input failed for IVW (FGWAS)")
            t1 <- Sys.time()
            res_d <- MendelianRandomization::mr_ivw(inp)
            t2 <- Sys.time()
            results$d_theta_point <- res_d$Estimate
            results$d_theta_se <- res_d$StdError
            results$d_z <- safe_z(res_d$Estimate, res_d$StdError)
            results$d_p_value <- res_d$Pvalue
            results$d_duration <- sec_diff(t1, t2)
        },
        error = function(e) {
            results$d_duration <<- NA_real_
        }
    )

    # e) MR-Egger (FGWAS)    [原 d)]
    tryCatch(
        {
            inp <- make_mr_input(
                bx = beta_hat_exp[, 1], bxse = sigma_vector_exp,
                by = beta_hat_out[, 1], byse = sigma_vector_out
            )
            if (is.null(inp)) stop("mr_input failed for Egger (FGWAS)")
            t1 <- Sys.time()
            res_e <- MendelianRandomization::mr_egger(inp)
            t2 <- Sys.time()
            results$e_theta_point <- res_e$Estimate
            results$e_theta_se <- res_e$StdError.Est
            results$e_z <- safe_z(res_e$Estimate, res_e$StdError.Est)
            results$e_p_value <- res_e$Causal.pval
            results$e_duration <- sec_diff(t1, t2)
        },
        error = function(e) {
            results$e_duration <<- NA_real_
        }
    )

    # f) MR-Lasso (FGWAS)    [原 e)]
    tryCatch(
        {
            inp <- make_mr_input(
                bx = beta_hat_exp[, 1], bxse = sigma_vector_exp,
                by = beta_hat_out[, 1], byse = sigma_vector_out
            )
            if (is.null(inp)) stop("mr_input failed for Lasso (FGWAS)")
            t1 <- Sys.time()
            res_f <- MendelianRandomization::mr_lasso(inp)
            t2 <- Sys.time()
            results$f_theta_point <- res_f$Estimate
            results$f_theta_se <- res_f$StdError
            results$f_z <- safe_z(res_f$Estimate, res_f$StdError)
            results$f_p_value <- res_f$Pvalue
            results$f_duration <- sec_diff(t1, t2)
        },
        error = function(e) {
            results$f_duration <<- NA_real_
        }
    )

    # g) cML_Overlap (LM)    [原 f)]
    tryCatch(
        {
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
        },
        error = function(e) {
            results$g_duration <<- NA_real_
        }
    )

    # h) IVW (LM)            [原 g)]
    tryCatch(
        {
            inp <- make_mr_input(
                bx = beta_hat_exp_lm, bxse = sigma_vector_exp_lm,
                by = beta_hat_out_lm, byse = sigma_vector_out_lm
            )
            if (is.null(inp)) stop("mr_input failed for IVW (LM)")
            t1 <- Sys.time()
            res_h <- MendelianRandomization::mr_ivw(inp)
            t2 <- Sys.time()
            results$h_theta_point <- res_h$Estimate
            results$h_theta_se <- res_h$StdError
            results$h_z <- safe_z(res_h$Estimate, res_h$StdError)
            results$h_p_value <- res_h$Pvalue
            results$h_duration <- sec_diff(t1, t2)
        },
        error = function(e) {
            results$h_duration <<- NA_real_
        }
    )

    # i) MR-Egger (LM)       [原 h)]
    tryCatch(
        {
            inp <- make_mr_input(
                bx = beta_hat_exp_lm, bxse = sigma_vector_exp_lm,
                by = beta_hat_out_lm, byse = sigma_vector_out_lm
            )
            if (is.null(inp)) stop("mr_input failed for Egger (LM)")
            t1 <- Sys.time()
            res_i <- MendelianRandomization::mr_egger(inp)
            t2 <- Sys.time()
            results$i_theta_point <- res_i$Estimate
            results$i_theta_se <- res_i$StdError.Est
            results$i_z <- safe_z(res_i$Estimate, res_i$StdError.Est)
            results$i_p_value <- res_i$Causal.pval
            results$i_duration <- sec_diff(t1, t2)
        },
        error = function(e) {
            results$i_duration <<- NA_real_
        }
    )

    # j) MR-Lasso (LM)       [原 i)]
    tryCatch(
        {
            inp <- make_mr_input(
                bx = beta_hat_exp_lm, bxse = sigma_vector_exp_lm,
                by = beta_hat_out_lm, byse = sigma_vector_out_lm
            )
            if (is.null(inp)) stop("mr_input failed for Lasso (LM)")
            t1 <- Sys.time()
            res_j <- MendelianRandomization::mr_lasso(inp)
            t2 <- Sys.time()
            results$j_theta_point <- res_j$Estimate
            results$j_theta_se <- res_j$StdError
            results$j_z <- safe_z(res_j$Estimate, res_j$StdError)
            results$j_p_value <- res_j$Pvalue
            results$j_duration <- sec_diff(t1, t2)
        },
        error = function(e) {
            results$j_duration <<- NA_real_
        }
    )


    ve <- data$data_exp$variance_explained
    if (!is.null(ve)) {
        exp_rows <- which(as.character(ve$Variable) == "Exposure")
        if (length(exp_rows)) {
            ve_x <- ve[exp_rows, ]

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


triplet_family_simulation_once_robust_q <- function(
  # ======================= 样本量 & 随机性 =======================
  n = 1000,
  seed = NULL,
  # ======================= 位点与 γ 抽样设定 ======================
  n_snps = 20L, # 三路共用的位点数（每路各 n_snps 个 SNP）
  gamma_mu_os = 0.1, gamma_sd_os = 0.0001, # 子代 γ ~ N(mu, sd^2)
  gamma_mu_fs = 0.05, gamma_sd_fs = 0.0001, # 父亲 γ
  gamma_mu_ms = 0.07, gamma_sd_ms = 0.0001, # 母亲 γ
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
    tryCatch(
        {
            t1 <- Sys.time()
            res_a <- cml_family_new_fast(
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
        },
        error = function(e) {
            results$a_duration <<- NA_real_
        }
    )

    # b) cML-family (FGWAS)  [原 b)]
    tryCatch(
        {
            t1 <- Sys.time()
            res_b <- cml_family_new_fast(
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
        },
        error = function(e) {
            results$a_duration <<- NA_real_
        }
    )

    # c) cML-family (FGWAS)  [原 b)]
    tryCatch(
        {
            t1 <- Sys.time()
            res_c <- cml_family_new_fast(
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
        },
        error = function(e) {
            results$a_duration <<- NA_real_
        }
    )

    # d) cML-family (FGWAS)  [原 b)]
    tryCatch(
        {
            t1 <- Sys.time()
            res_d <- cml_family_new_fast(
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
        },
        error = function(e) {
            results$a_duration <<- NA_real_
        }
    )

    # e) cML-family (FGWAS)  [原 b)]
    tryCatch(
        {
            t1 <- Sys.time()
            res_e <- cml_family_new_fast(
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
        },
        error = function(e) {
            results$a_duration <<- NA_real_
        }
    )


    ve <- data$data_exp$variance_explained
    if (!is.null(ve)) {
        exp_rows <- which(as.character(ve$Variable) == "Exposure")
        if (length(exp_rows)) {
            ve_x <- ve[exp_rows, ]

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

triplet_family_simulation_once_robust_am_test <- function(
  # ======================= 样本量 & 随机性 =======================
  n = 1000,
  seed = NULL,
  # ======================= 位点与 γ 抽样设定 ======================
  n_snps = 20L, # 三路共用的位点数（每路各 n_snps 个 SNP）
  gamma_mu_os = 0.1, gamma_sd_os = 0.0001, # 子代 γ ~ N(mu, sd^2)
  gamma_mu_fs = 0.05, gamma_sd_fs = 0.0001, # 父亲 γ
  gamma_mu_ms = 0.07, gamma_sd_ms = 0.0001, # 母亲 γ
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
        a_p_value = NA_real_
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
    tryCatch(
        {
            t1 <- Sys.time()
            res_a <- MRcML_family_dp_core_trend(
                beta_hat_exp, beta_hat_out,
                beta_sigma_exp, beta_sigma_out,
                a_values = 1:n_snps, b_values = 0:n_snps,
                n = n, p = p,
                T = 10, # bootstrap 次数
                q_trend = c(1e-1, 1e-2, 1e-3), # 三个 q，默认 1e-1,1e-2,1e-3
                tol = 1e-12, # 判定严格单调的容差
                verbose = TRUE
            )
            t2 <- Sys.time()
            results$a_p_value <- res_a$test$p_value
        },
        error = function(e) {
            results$a_duration <<- NA_real_
        }
    )


    ve <- data$data_exp$variance_explained
    if (!is.null(ve)) {
        exp_rows <- which(as.character(ve$Variable) == "Exposure")
        if (length(exp_rows)) {
            ve_x <- ve[exp_rows, ]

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


explore_alpha_bma_vs_q_k <- function(
  beta_hat_exp, beta_hat_out,
  beta_sigma_exp, beta_sigma_out,
  n, p,
  k = 15,
  q_low = 0.05,
  q_high = 0.95,
  current_q = 1 / 3,
  mode = c("linear", "log10"),
  descending = FALSE,
  log_x = NULL,
  rel_tol = 0.01, # 相邻相对变化阈值（基于 alpha_bma）
  eps = 1e-12, # 分母保护
  sci_threshold = 1e-3, # < 阈值用科学计数法
  digits = 3, # 小数位
  alpha_extractor = function(res) as.numeric(res$alpha_bma)[1],
  se_extractor = function(res) as.numeric(res$se_bma)[1],
  verbose = TRUE
) {
    mode <- match.arg(mode)
    stopifnot(
        k >= 2, is.numeric(q_low), is.numeric(q_high),
        q_low > 0, q_high < 1, q_low < q_high,
        is.numeric(rel_tol), rel_tol >= 0
    )

    if (!requireNamespace("ggplot2", quietly = TRUE)) {
        stop("请先安装 ggplot2：install.packages('ggplot2')")
    }

    # 数字格式化器：>= 阈值用小数；< 阈值用科学计数法
    format_q_label <- function(x, threshold = sci_threshold, digits_fixed = digits) {
        vapply(x, function(v) {
            if (is.na(v)) {
                return(NA_character_)
            }
            if (abs(v) < threshold) {
                formatC(v, format = "e", digits = digits_fixed)
            } else {
                formatC(v, format = "f", digits = digits_fixed, big.mark = "")
            }
        }, character(1))
    }

    # 1) q 取点
    if (mode == "linear") {
        q_seq <- seq(q_low, q_high, length.out = k)
    } else {
        lo <- log10(q_low)
        hi <- log10(q_high)
        if (!is.finite(lo) || !is.finite(hi)) stop("q_low/q_high 必须 > 0")
        q_seq <- 10^seq(lo, hi, length.out = k)
    }
    if (isTRUE(descending)) q_seq <- rev(q_seq)

    # 2) 逐点计算 alpha_bma / se_bma
    run_one <- function(qi) {
        if (isTRUE(verbose)) message(sprintf("q = %.6g", qi))
        res <- try(
            cml_family_new(1:10, 0:10,
                beta_hat_exp, beta_hat_out,
                beta_sigma_exp, beta_sigma_out,
                n = n, p = p, q = qi
            ),
            silent = TRUE
        )
        if (inherits(res, "try-error")) {
            return(c(NA_real_, NA_real_))
        }
        a <- try(alpha_extractor(res), silent = TRUE)
        s <- try(se_extractor(res), silent = TRUE)
        if (inherits(a, "try-error")) a <- NA_real_
        if (inherits(s, "try-error")) s <- NA_real_
        c(as.numeric(a), as.numeric(s))
    }
    mat <- vapply(q_seq, run_one, numeric(2))
    alpha_vals <- mat[1, ]
    se_vals <- mat[2, ]

    # z / p（p 为原始 p，不取对数）
    safe_div <- function(num, den) ifelse(is.na(num) | is.na(den) | den <= eps, NA_real_, num / den)
    z_vals <- safe_div(alpha_vals, se_vals)
    p_vals <- ifelse(is.na(z_vals), NA_real_, 2 * pnorm(-abs(z_vals)))

    df <- data.frame(
        q = q_seq,
        alpha_bma = alpha_vals,
        se_bma = se_vals,
        z_bma = z_vals,
        p_bma = p_vals
    )

    # 3) 相邻变化（基于 alpha_bma）
    alpha <- df$alpha_bma
    delta_raw <- diff(alpha)
    rel_change_raw <- abs(delta_raw) / pmax(abs(alpha[-length(alpha)]), eps)
    df$delta <- c(NA_real_, delta_raw)
    df$rel_change <- c(NA_real_, rel_change_raw)
    df$small_change <- c(NA, rel_change_raw <= rel_tol)
    bad <- is.na(df$alpha_bma) | c(NA, is.na(df$alpha_bma[-1]))
    df$small_change[bad] <- NA
    df$flag <- factor(
        ifelse(df$small_change %in% TRUE,
            sprintf("相邻变化 ≤ %.2f%%（基于 alpha）", rel_tol * 100),
            "其他"
        ),
        levels = c(sprintf("相邻变化 ≤ %.2f%%（基于 alpha）", rel_tol * 100), "其他")
    )

    small_change_q <- df$q[which(df$small_change %in% TRUE)]
    small_change_df <- df[which(df$small_change %in% TRUE), , drop = FALSE]

    # 4) 单独图（alpha、p原始）
    library(ggplot2)
    p_alpha <- ggplot2::ggplot(df, ggplot2::aes(x = q, y = alpha_bma)) +
        ggplot2::geom_line(na.rm = TRUE, color = "#1f77b4") +
        ggplot2::geom_point(ggplot2::aes(shape = df$flag), na.rm = TRUE, color = "#1f77b4") +
        ggplot2::scale_shape_manual(
            values = c(17, 16),
            breaks = sprintf("相邻变化 ≤ %.2f%%（基于 alpha）", rel_tol * 100),
            name = NULL
        ) +
        ggplot2::geom_vline(xintercept = current_q, linetype = 2) +
        ggplot2::labs(
            title = sprintf(
                "alpha_bma 随 q 变化（%s 等距，k=%d）",
                ifelse(mode == "log10", "log10", "linear"), k
            ),
            subtitle = sprintf(
                "阈值：相邻相对变化 ≤ %.2f%%；竖虚线 q = %s",
                rel_tol * 100, format_q_label(current_q)
            ),
            x = "q", y = "alpha_bma"
        ) +
        ggplot2::theme_minimal(base_size = 13)

    p_p <- ggplot2::ggplot(df, ggplot2::aes(x = q, y = p_bma)) +
        ggplot2::geom_line(na.rm = TRUE, color = "#d62728") +
        ggplot2::geom_point(na.rm = TRUE, size = 1.6, color = "#d62728") +
        ggplot2::geom_hline(yintercept = 0.05, linetype = 3) +
        ggplot2::geom_vline(xintercept = current_q, linetype = 2) +
        ggplot2::labs(
            title = "p 值随 q 变化（原始 p）",
            subtitle = "p = 2*pnorm(-|alpha/se|)（正态近似）",
            x = "q", y = "p"
        ) +
        ggplot2::theme_minimal(base_size = 13)

    # 5) 三曲线合并图：不同颜色；右轴 = 原始 p（0–1）
    # 线性缩放把右轴 p ∈ [pmin, pmax] 映到左轴范围 yL
    yL <- range(c(df$alpha_bma, df$se_bma), na.rm = TRUE)
    pR <- range(df$p_bma, na.rm = TRUE)
    if (!all(is.finite(c(yL, pR))) || diff(pR) <= 0) {
        a <- 1
        b <- 0
    } else {
        a <- diff(yL) / diff(pR)
        b <- yL[1] - a * pR[1]
    }
    df$p_bma_scaled <- a * df$p_bma + b

    p_combined <- ggplot2::ggplot(df, ggplot2::aes(x = q)) +
        ggplot2::geom_line(ggplot2::aes(y = alpha_bma, color = "alpha_bma"), size = 0.9, na.rm = TRUE) +
        ggplot2::geom_line(ggplot2::aes(y = se_bma, color = "se_bma"), size = 0.9, na.rm = TRUE) +
        ggplot2::geom_line(ggplot2::aes(y = p_bma_scaled, color = "p（右轴）"), size = 0.9, na.rm = TRUE) +
        ggplot2::geom_vline(xintercept = current_q, linetype = 2) +
        ggplot2::scale_color_manual(
            values = c("alpha_bma" = "#1f77b4", "se_bma" = "#2ca02c", "p（右轴）" = "#d62728"),
            name = NULL
        ) +
        ggplot2::labs(
            title = "三曲线合并图：alpha_bma、se_bma、p（原始p）",
            subtitle = "右轴（p）已线性缩放匹配左轴范围，便于同图对比",
            x = "q",
            y = "alpha_bma / se_bma"
        ) +
        ggplot2::scale_y_continuous(
            sec.axis = ggplot2::sec_axis(~ (. - b) / a, name = "p")
        ) +
        ggplot2::theme_minimal(base_size = 13)

    # x 轴刻度统一（对数或线性 + 自定义标签）
    if (is.null(log_x)) log_x <- (mode == "log10")
    if (isTRUE(log_x)) {
        p_alpha <- p_alpha + ggplot2::scale_x_log10(labels = function(x) format_q_label(x))
        p_p <- p_p + ggplot2::scale_x_log10(labels = function(x) format_q_label(x))
        p_combined <- p_combined + ggplot2::scale_x_log10(labels = function(x) format_q_label(x))
    } else {
        p_alpha <- p_alpha + ggplot2::scale_x_continuous(labels = function(x) format_q_label(x))
        p_p <- p_p + ggplot2::scale_x_continuous(labels = function(x) format_q_label(x))
        p_combined <- p_combined + ggplot2::scale_x_continuous(labels = function(x) format_q_label(x))
    }

    list(
        data = df,
        plot_alpha = p_alpha, # alpha_bma ~ q
        plot_p = p_p, # 原始 p ~ q
        plot_combined = p_combined, # 三曲线合并图（彩色；右轴原始 p）
        small_change_q = small_change_q,
        small_change_df = small_change_df
    )
}


if (FALSE) {
    theta_list_1 <- rep(0, 1000)
    theta_list_2 <- rep(0, 1000)
    p_list <- rep(0, 1000)
    p_list_1 <- rep(0, 1000)

    for (i in 1:1000) {
        data <- generate_mr_trio_data_matrix_ultra(
            n = 40000, seed = NULL,
            beta_os_to_oe_exp = c(rep(0.7, 10)),
            beta_fs_to_oe_exp = c(rep(0.7, 10)),
            beta_ms_to_oe_exp = c(rep(0.7, 10)),
            sigma_confounding_exp = 0.1,
            sigma_correlation_exp = 0.1,
            h_beta_os_to_oe_exp = c(rep(0.2, 10)),
            h_beta_fs_to_oe_exp = c(rep(0.07, 10)),
            h_beta_ms_to_oe_exp = c(rep(0.1, 10)),
            beta_os_to_oe_out = c(rep(0.2, 3), rep(0, 0), rep(0, 7)),
            beta_fs_to_oe_out = c(rep(0.2, 3), rep(0, 5), rep(0, 2)),
            beta_ms_to_oe_out = c(rep(0.2, 3), rep(0, 5), rep(0, 2)),
            sigma_confounding_out = 0.1,
            sigma_correlation_out = 0.1,
            beta_exp_to_out = 0,
            sigma_lon_sq = 1,
            sigma_psi_sq = 1,
            assortative_mating_strength = 1,
            am_cross_trait = TRUE,
            am_cross_direction = c("Fexp_Mout", "Fout_Mexp")[1]
        )
        cor(
            data$data_exp$data$father_expose,
            data$data_exp$data$mother_outcome
        )


        data_exp <- fgwas_for_trio_data(data$data_exp$data,
            predicted_outcome = "expose"
        )
        data_out <- fgwas_for_trio_data(data$data_out$data,
            predicted_outcome = "outcome"
        )
        beta_hat_exp <- data_exp$beta_hat
        beta_hat_out <- data_out$beta_hat
        beta_sigma_exp <- data_exp$beta_sigma
        beta_sigma_out <- data_out$beta_sigma

        test_3 <- cml_specific_a_b(
            a = 7,
            b = 7,
            beta_hat_exp,
            beta_hat_out,
            beta_sigma_exp,
            beta_sigma_out,
            n = 40000
        )
        test_3$alpha
        test_3$pval_alpha
        arrange(test_3$results_with_weights, bic)
        test_4 <- cml_family_new_fast(
            a_values = 1:10,
            b_values = 0:10,
            beta_hat_exp,
            beta_hat_out,
            beta_sigma_exp,
            beta_sigma_out,
            n = 40000, p = 1, q = 1 / 3
        )
        str(test_3)
        theta_list_1[i] <- test_3$alpha_bma
        theta_list_2[i] <- test_4$alpha_bma
        p_list[i] <- 2 * pnorm(-abs(test_3$alpha_bma / test_3$se_bma))
        2 * pnorm(-abs(test_3$alpha_bma / test_3$se_bma))
        p_list_1[i] <- 2 * pnorm(-abs(test_4$alpha_bma / test_4$se_bma))
    }
    plot_btheta_dist(theta_list_2)
    arrange(test_3$results_with_weights, bic)
    mean(p_list < 0.05)
    mean(p_list_1 < 0.05)
}

if (FALSE) {
    n <- 1000

    seed <- NULL

    # ======================= 位点与 γ 抽样设定 ======================
    n_snps <- 20L
    # 三路共用的位点数（每路各 n_snps 个 SNP）
    gamma_mu_os <- 0.1
    gamma_sd_os <- 0.0001

    gamma_mu_fs <- 0.05
    gamma_sd_fs <- 0.0001
    # 父亲 γ
    gamma_mu_ms <- 0.07
    gamma_sd_ms <- 0.0001
    # 母亲 γ
    # 与数据生成器一致的等位基因频率范围（用于理论 E[Var(G)] 计算）
    maf_min <- 0.1
    maf_max <- 0.5

    # 两样本 MR：第二套样本是否与第一套共用“真 γ”
    use_same_gamma_for_h <- TRUE

    # =================== 混杂/共享环境 & 因果/残差 ==================
    sigma_confounding_exp <- 0.1

    sigma_correlation_exp <- 0.1

    sigma_confounding_out <- 0.1

    sigma_correlation_out <- 0.1

    beta_exp_to_out <- 0

    sigma_lon_sq <- 1

    sigma_psi_sq <- 1

    # ============================ 其它 =============================
    assortative_mating_strength <- 0.5

    p <- 1
    q <- 1

    # =================== InSIDE 统一控制（相关系数法） ===================
    # 子代 α 与 子代 γ 的相关
    rho_inside_os <- 0

    pi_valid_os <- 1

    alpha_os_mu <- 0.0

    alpha_os_sd <- 0.05

    # 父 α 与 父 γ 的相关
    rho_inside_fs <- 0

    pi_valid_fs <- 1

    alpha_fs_mu <- 0.0

    alpha_fs_sd <- 0.05

    # 母 α 与 母 γ 的相关
    rho_inside_ms <- 0

    pi_valid_ms <- 1

    alpha_ms_mu <- 0.0

    alpha_ms_sd <- 0.05
    rsq_index <- FALSE
}

# %% 小模拟

if (FALSE) {
    library(dplyr)
    library(ggplot2)
    library(tidyr)

    # === 模拟设置 ===
    n_sim <- 500 # 模拟次数 (根据电脑性能调整，建议至少 50 次以看清分布)
    true_beta <- 0 # 对应 generate_mr_trio_data_matrix_ultra 中的 beta_exp_to_out = 0

    # 进度条函数
    print_progress <- function(i, total) {
        cat(sprintf("\r[Simulation] Progress: %d / %d (%.1f%%)", i, total, i / total * 100))
        if (i == total) cat("\nDone!\n")
    }

    # === 开始循环 ===
    sim_results_list <- lapply(1:n_sim, function(i) {
        print_progress(i, n_sim)

        tryCatch(
            {
                # 1. 生成数据 (保证随机性)
                # 注意：assortative_mating_strength = 1，这是新方法优势的关键点
                data <- generate_mr_trio_data_matrix_ultra(
                    n = 40000, seed = i,
                    beta_os_to_oe_exp = c(rep(0.2, 10)),
                    beta_fs_to_oe_exp = c(rep(0.07, 10)),
                    beta_ms_to_oe_exp = c(rep(0.1, 10)),
                    sigma_confounding_exp = 0.1,
                    sigma_correlation_exp = 0.1,
                    h_beta_os_to_oe_exp = c(rep(0.1, 10)),
                    h_beta_fs_to_oe_exp = c(rep(0, 10)),
                    h_beta_ms_to_oe_exp = c(rep(0, 10)),
                    beta_os_to_oe_out = c(rep(0.2, 3), rep(0, 0), rep(0, 7)),
                    beta_fs_to_oe_out = c(rep(0, 5), rep(0.2, 3), rep(0, 2)),
                    beta_ms_to_oe_out = c(rep(0, 5), rep(0.2, 3), rep(0, 2)),
                    sigma_confounding_out = 0.1,
                    sigma_correlation_out = 0.1,
                    beta_exp_to_out = true_beta, # H0: 0
                    sigma_lon_sq = 1,
                    sigma_psi_sq = 1,
                    assortative_mating_strength = 1,
                    am_cross_trait = TRUE,
                    am_cross_direction = c("Fexp_Mout", "Fout_Mexp")[1]
                )

                # 2. 计算 Summary Statistics
                data_exp <- fgwas_for_trio_data(data$data_exp$data, predicted_outcome = "expose")
                data_out <- fgwas_for_trio_data(data$data_out$data, predicted_outcome = "outcome")

                beta_hat_exp <- data_exp$beta_hat
                beta_hat_out <- data_out$beta_hat
                beta_sigma_exp <- data_exp$beta_sigma
                beta_sigma_out <- data_out$beta_sigma

                # 3. 运行旧方法 (Old Fast)
                # 使用你提供的参数 q = 1/20
                res_old <- cml_family_new_fast(
                    a_values = 1:10, b_values = 0:10,
                    beta_hat_exp, beta_hat_out, beta_sigma_exp, beta_sigma_out,
                    n = 40000, p = 1, q = 1 / 20
                )

                # 4. 运行新方法 (Ver3)
                # 使用你提供的参数 q = 1/3
                res_new <- cml_family_new_fast_ver3(
                    a_values = 1:10, b_values = 0:10,
                    beta_hat_exp, beta_hat_out, beta_sigma_exp, beta_sigma_out,
                    n = 40000, p = 1, q = 1 / 3
                )

                # 提取新方法中 a=7, b=7 的结果
                res_new_specific <- res_new$results_with_weights %>%
                    filter(a == 7 & b == 7)

                # 提取新方法的 r_am 估计值 (用于检查)
                r_am_val <- if (nrow(res_new_specific) > 0) res_new_specific$r_am_hat else NA

                # 5. 整合单次结果
                data.frame(
                    sim_id = i,
                    Old_BMA = res_old$alpha_bma, # 旧方法的加权平均
                    New_Specific = res_new_specific$alpha_hat, # 新方法的特定点 (a=7, b=7)
                    New_BMA = res_new$alpha_bma, # 新方法的加权平均 (可选对比)
                    New_r_am = r_am_val # 新方法估计出的 r_am
                )
            },
            error = function(e) {
                message(paste("Error in sim", i, ":", e$message))
                return(NULL)
            }
        )
    })

    # 合并结果
    df_compare <- do.call(rbind, sim_results_list)

    # === 统计分析表格 ===
    stats_table <- df_compare %>%
        pivot_longer(cols = c("Old_BMA", "New_Specific", "New_BMA"), names_to = "Method", values_to = "Estimate") %>%
        group_by(Method) %>%
        summarise(
            Mean = mean(Estimate, na.rm = TRUE),
            SD = sd(Estimate, na.rm = TRUE),
            Bias = mean(Estimate - true_beta, na.rm = TRUE),
            MSE = mean((Estimate - true_beta)^2, na.rm = TRUE),
            Valid_Runs = sum(!is.na(Estimate))
        ) %>%
        arrange(MSE) # 按均方误差排序，越小越好

    print(stats_table)

    # === 可视化对比 ===

    # 转换数据格式用于绘图
    df_plot <- df_compare %>%
        dplyr::select(sim_id, Old_BMA, New_Specific) %>% # 只对比你要求的两项
        pivot_longer(cols = -sim_id, names_to = "Method", values_to = "Alpha_Hat")

    # 1. 密度分布对比图
    p_dist <- ggplot(df_plot, aes(x = Alpha_Hat, fill = Method, color = Method)) +
        geom_density(alpha = 0.4, size = 1) +
        geom_vline(xintercept = true_beta, linetype = "dashed", color = "black", size = 0.8) +
        scale_fill_manual(values = c("Old_BMA" = "#F8766D", "New_Specific" = "#00BFC4")) +
        scale_color_manual(values = c("Old_BMA" = "#F8766D", "New_Specific" = "#00BFC4")) +
        labs(
            title = "Comparison of Estimator Distributions",
            subtitle = paste0("Old BMA vs New (a=7, b=7) | True Beta = ", true_beta),
            x = "Estimated Alpha",
            y = "Density"
        ) +
        theme_minimal() +
        theme(legend.position = "top")

    # 2. r_am 估计检查 (验证新方法是否捕捉到了 assortative mating)
    p_ram <- ggplot(df_compare, aes(x = New_r_am)) +
        geom_histogram(bins = 15, fill = "lightgreen", color = "black", alpha = 0.7) +
        geom_vline(xintercept = 0, linetype = "dashed", color = "gray") +
        labs(
            title = "Estimation of Assortative Mating (r_am) in New Method",
            subtitle = "Ideally should deviate from 0 if AM exists",
            x = "Estimated r_am (from a=7, b=7)",
            y = "Count"
        ) +
        theme_minimal()

    print(p_dist)
    print(p_ram)
}
