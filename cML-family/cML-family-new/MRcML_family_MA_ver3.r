Rcpp::sourceCpp("cML-family/cML-family-new/MRcML_family_MA_ver3.cpp")
Rcpp::sourceCpp("cML-family/cML-family-new/MRcML_family_MA_ver4.cpp")

run_cml_ram_single <- function(beta_hat_exp, # J x 3 矩阵 (Child, Father, Mother)
                               beta_hat_out, # J x 3 矩阵
                               sigma_exp_list, # 列表，长度 J，每个元素 3x3 矩阵
                               sigma_out_list, # 列表，长度 J，每个元素 3x3 矩阵
                               a, # 子代有效 IV 数量
                               b, # 父母有效 IV 数量
                               alpha_init = 0, # alpha 初始值
                               r_am_init = 0, # r_am 初始值
                               max_iter = 100, # 最大迭代次数
                               tol = 1e-6, # 收敛阈值
                               verbose = FALSE) { # 是否打印过程

    J <- nrow(beta_hat_exp)

    # 初始化参数
    alpha_k <- alpha_init
    r_am_k <- r_am_init
    gamma_k <- beta_hat_exp # 初始 gamma 设为观测到的 beta_exp

    # 预计算 Sigma_exp 的逆矩阵，避免循环中重复计算
    inv_sigma_exp_list <- lapply(sigma_exp_list, solve)

    converged <- FALSE
    S_f <- integer(0)
    S_t <- integer(0)

    for (iter in 1:max_iter) {
        # ------------------------------------------------------------------
        # [Step 1] IV 筛选 (Selection)
        # ------------------------------------------------------------------
        # 计算有效性评分 (Validity Score)
        # 子代评分基于: beta_out_child - alpha * gamma_child
        # 父母评分基于: beta_out_parents - (alpha + r_am) * gamma_parents

        f_vals <- numeric(J)
        t_vals <- numeric(J)

        coef_par <- alpha_k + r_am_k # 父母的组合系数

        for (j in 1:J) {
            # 1. Child Validity Score
            resid_c <- beta_hat_out[j, 1] - alpha_k * gamma_k[j, 1]
            var_c <- sigma_out_list[[j]][1, 1]
            f_vals[j] <- (resid_c^2) / var_c

            # 2. Parents Validity Score (2维度: 父+母)
            # 获取父母的观测值 (第2、3列) 和 gamma (第2、3列)
            # 注意: as.matrix 转置后变成了列向量
            obs_p <- as.numeric(beta_hat_out[j, 2:3])
            gam_p <- as.numeric(gamma_k[j, 2:3])

            resid_p <- obs_p - coef_par * gam_p
            cov_p <- sigma_out_list[[j]][2:3, 2:3]

            # Mahalanobis distance style: r^T * Cov^-1 * r
            t_vals[j] <- as.numeric(t(resid_p) %*% solve(cov_p) %*% resid_p)
        }

        # 排序并截取前 a 和 b 个最小残差的 IV
        # sort(..., index.return=TRUE) 返回排序后的索引
        if (a > 0) {
            ord_f <- order(f_vals)
            S_f <- ord_f[1:a]
        } else {
            S_f <- integer(0)
        }

        if (b > 0) {
            ord_t <- order(t_vals)
            S_t <- ord_t[1:b]
        } else {
            S_t <- integer(0)
        }

        # 构造逻辑索引向量
        is_Sf <- rep(FALSE, J)
        is_Sf[S_f] <- TRUE
        is_St <- rep(FALSE, J)
        is_St[S_t] <- TRUE

        # ------------------------------------------------------------------
        # [Step 2] 更新 Gamma (Latent True Effect)
        # ------------------------------------------------------------------
        # 使用加权最小二乘更新 gamma_j
        gamma_next <- matrix(0, nrow = J, ncol = 3)

        # 构造 Theta 对角矩阵: diag(alpha, alpha+r, alpha+r)
        Theta <- diag(c(alpha_k, alpha_k + r_am_k, alpha_k + r_am_k))

        for (j in 1:J) {
            # 获取 Outcome 的加权逆协方差矩阵 (W_out)
            W_out <- get_weighted_inv_sigma_out(sigma_out_list[[j]], is_Sf[j], is_St[j])
            W_exp <- inv_sigma_exp_list[[j]]

            # 后验精度矩阵: P = W_exp + Theta^T * W_out * Theta
            # Theta 是对角阵，所以 t(Theta) == Theta
            Prec_mat <- W_exp + Theta %*% W_out %*% Theta
            var_post <- solve(Prec_mat)

            # 后验均值分子: m = W_exp * beta_exp + Theta^T * W_out * beta_out
            vec_exp <- as.numeric(beta_hat_exp[j, ])
            vec_out <- as.numeric(beta_hat_out[j, ])

            mean_num <- W_exp %*% vec_exp + Theta %*% (W_out %*% vec_out)

            # 更新 gamma_j
            gamma_next[j, ] <- as.numeric(var_post %*% mean_num)
        }

        # ------------------------------------------------------------------
        # [Step 3] 更新 Alpha 和 r_am
        # ------------------------------------------------------------------
        # 这是一个线性回归问题: Theta * gamma = D * [alpha, r_am]^T
        # 最小化残差: (beta_out - D*eta)^T * W_out * (beta_out - D*eta)

        A_sum <- matrix(0, 2, 2)
        b_sum <- matrix(0, 2, 1)

        for (j in 1:J) {
            W_out <- get_weighted_inv_sigma_out(sigma_out_list[[j]], is_Sf[j], is_St[j])

            g_o <- gamma_next[j, 1]
            g_f <- gamma_next[j, 2]
            g_m <- gamma_next[j, 3]

            # 构造设计矩阵 D_j (3x2)
            # Row 1 (Child):  alpha * g_o + 0
            # Row 2 (Father): alpha * g_f + r_am * g_f
            # Row 3 (Mother): alpha * g_m + r_am * g_m
            D_j <- matrix(c(
                g_o, 0,
                g_f, g_f,
                g_m, g_m
            ), nrow = 3, byrow = TRUE)

            vec_out <- as.numeric(beta_hat_out[j, ])

            # 累加正规方程组的项
            # A += D^T * W * D
            # b += D^T * W * y
            Dt_W <- t(D_j) %*% W_out

            A_sum <- A_sum + Dt_W %*% D_j
            b_sum <- b_sum + Dt_W %*% vec_out
        }

        # 求解线性方程组 A * eta = b
        # 使用 tryCatch 防止矩阵奇异导致报错
        sol <- tryCatch(
            {
                solve(A_sum, b_sum)
            },
            error = function(e) {
                return(NULL)
            }
        )

        if (is.null(sol)) {
            if (verbose) message("Warning: Singular matrix in alpha/r_am update. Stopping.")
            break
        }

        alpha_next <- sol[1]
        r_am_next <- sol[2]

        # ------------------------------------------------------------------
        # [Check Convergence]
        # ------------------------------------------------------------------
        diff_val <- max(abs(alpha_next - alpha_k), abs(r_am_next - r_am_k))

        if (diff_val < tol) {
            alpha_k <- alpha_next
            r_am_k <- r_am_next
            gamma_k <- gamma_next
            converged <- TRUE
            break
        }

        # 更新状态进入下一次循环
        alpha_k <- alpha_next
        r_am_k <- r_am_next
        gamma_k <- gamma_next
    }

    # 返回结果列表
    return(list(
        alpha = alpha_k,
        r_am = r_am_k,
        gamma = gamma_k,
        S_f = S_f, # 这里的索引是 1-based (R 风格)
        S_t = S_t,
        converged = converged,
        iterations = iter
    ))
}
get_weighted_inv_sigma_out <- function(sigma_j, in_Sf, in_St) {
    # in_Sf: 子代 IV 是否有效 (TRUE/FALSE)
    # in_St: 父母 IV 是否有效 (TRUE/FALSE)

    # 初始化 3x3 零矩阵
    W <- matrix(0, 3, 3)

    if (in_Sf && in_St) {
        # 情况1: 子代和父母都有效 -> 使用完整的逆矩阵
        W <- solve(sigma_j)
    } else if (in_Sf && !in_St) {
        # 情况2: 仅子代有效 -> 仅保留 (1,1) 元素的倒数，其余为 0
        # 注意 R 索引是从 1 开始
        W[1, 1] <- 1.0 / sigma_j[1, 1]
    } else if (!in_Sf && in_St) {
        # 情况3: 仅父母有效 -> 取 (2:3, 2:3) 子矩阵求逆，填入对应位置
        sub_mat <- sigma_j[2:3, 2:3]
        W[2:3, 2:3] <- solve(sub_mat)
    }
    # 情况4: 都无效 -> 保持全 0 矩阵

    return(W)
}

cml_family_new_fast_ver3 <- function(
  a_values,
  b_values,
  beta_hat_exp,
  beta_hat_out,
  beta_sigma_exp,
  beta_sigma_out,
  n = 1000,
  p = 1,
  q = 1 / 3
) {
    # 1. 调用 C++ 核心函数 (调用的是 split 版的 ver3)
    results_df <- tune_cml_grid_majority_cpp_ver3(
        a_vals = a_values,
        b_vals = b_values,
        beta_hat_exp = as.matrix(beta_hat_exp),
        beta_hat_out = as.matrix(beta_hat_out),
        beta_sigma_exp = beta_sigma_exp,
        beta_sigma_out = beta_sigma_out,
        n = n, p = p, q = q,
        n_runs = 5,
        majority_frac = 0.8
    )

    # ----------------------------------------------------------------------------
    # 2. 预处理统计量 (Alpha)
    # ----------------------------------------------------------------------------
    results_df$variance <- results_df$std_error^2
    results_df$p_value <- NA

    valid_idx <- which(is.finite(results_df$alpha_hat) &
        is.finite(results_df$std_error) &
        results_df$std_error > 0)

    if (length(valid_idx) > 0) {
        z <- abs(results_df$alpha_hat[valid_idx] / results_df$std_error[valid_idx])
        results_df$p_value[valid_idx] <- 2 * pnorm(z, lower.tail = FALSE)
    }

    # ----------------------------------------------------------------------------
    # 3. 预处理统计量 (Father r_f)
    # ----------------------------------------------------------------------------
    results_df$variance_rf <- results_df$std_error_rf^2
    results_df$p_value_rf <- NA

    valid_idx_rf <- which(is.finite(results_df$rf_hat) &
        is.finite(results_df$std_error_rf) &
        results_df$std_error_rf > 0)

    if (length(valid_idx_rf) > 0) {
        z_rf <- abs(results_df$rf_hat[valid_idx_rf] / results_df$std_error_rf[valid_idx_rf])
        results_df$p_value_rf[valid_idx_rf] <- 2 * pnorm(z_rf, lower.tail = FALSE)
    }

    # ----------------------------------------------------------------------------
    # 4. 预处理统计量 (Mother r_m)
    # ----------------------------------------------------------------------------
    results_df$variance_rm <- results_df$std_error_rm^2
    results_df$p_value_rm <- NA

    valid_idx_rm <- which(is.finite(results_df$rm_hat) &
        is.finite(results_df$std_error_rm) &
        results_df$std_error_rm > 0)

    if (length(valid_idx_rm) > 0) {
        z_rm <- abs(results_df$rm_hat[valid_idx_rm] / results_df$std_error_rm[valid_idx_rm])
        results_df$p_value_rm[valid_idx_rm] <- 2 * pnorm(z_rm, lower.tail = FALSE)
    }

    # ----------------------------------------------------------------------------
    # 5. BIC 加权 (BMA) - 无截断逻辑 (全量平均)
    # ----------------------------------------------------------------------------
    # 初步筛选：要求 Alpha 和 BIC 有效
    valid_mask <- !is.na(results_df$variance) & is.finite(results_df$variance) &
        !is.na(results_df$bic) & is.finite(results_df$bic) &
        !is.na(results_df$alpha_hat)

    if (!any(valid_mask)) {
        return(list(
            alpha_bma = NA, se_bma = NA,
            rf_bma = NA, se_rf_bma = NA,
            rm_bma = NA, se_rm_bma = NA,
            results_with_weights = results_df
        ))
    }

    # 提取所有有效行，不做额外的 b 值截断
    vr <- results_df[valid_mask, ]

    # === 计算权重 ===
    min_bic <- min(vr$bic)
    delta_bic <- vr$bic - min_bic
    weights <- exp(-0.5 * delta_bic)
    weights <- weights / sum(weights)

    # --- BMA for Alpha ---
    alpha_bma <- sum(weights * vr$alpha_hat)
    within_var <- sum(weights * vr$variance)
    between_var <- sum(weights * (vr$alpha_hat - alpha_bma)^2)
    se_bma <- sqrt(within_var + between_var)

    # --- BMA for Father r_f ---
    safe_rf <- vr$rf_hat
    safe_rf[is.na(safe_rf)] <- 0
    rf_bma <- sum(weights * safe_rf)

    safe_var_rf <- vr$variance_rf
    safe_var_rf[is.na(safe_var_rf)] <- 0
    within_var_rf <- sum(weights * safe_var_rf)
    between_var_rf <- sum(weights * (safe_rf - rf_bma)^2)
    se_rf_bma <- sqrt(within_var_rf + between_var_rf)

    # --- BMA for Mother r_m ---
    safe_rm <- vr$rm_hat
    safe_rm[is.na(safe_rm)] <- 0
    rm_bma <- sum(weights * safe_rm)

    safe_var_rm <- vr$variance_rm
    safe_var_rm[is.na(safe_var_rm)] <- 0
    within_var_rm <- sum(weights * safe_var_rm)
    between_var_rm <- sum(weights * (safe_rm - rm_bma)^2)
    se_rm_bma <- sqrt(within_var_rm + between_var_rm)

    # 将权重写回原数据框
    results_df$weight <- NA
    results_df$weight[valid_mask] <- weights

    # ----------------------------------------------------------------------------
    # 6. 返回结果列表
    # ----------------------------------------------------------------------------
    list(
        alpha_bma = alpha_bma,
        se_bma = se_bma,
        rf_bma = rf_bma, # 父亲选型交配系数
        se_rf_bma = se_rf_bma,
        rm_bma = rm_bma, # 母亲选型交配系数
        se_rm_bma = se_rm_bma,
        results_with_weights = results_df
    )
}

cml_duo_fast_ver3 <- function(
  a_values,
  b_values,
  beta_hat_exp,
  beta_hat_out,
  beta_sigma_exp,
  beta_sigma_out,
  n = 1000,
  p = 1,
  q = 1 / 3,
  parent = c("father", "mother") # 新增参数：选择哪一方父母
) {
    # ============================================================================
    # 1. 数据切片 (Trio -> Duo)
    # ============================================================================
    parent <- match.arg(parent)

    # 确保输入是矩阵
    mat_exp_full <- as.matrix(beta_hat_exp)
    mat_out_full <- as.matrix(beta_hat_out)

    # 确定要提取的列索引
    # 假设 Trio 数据顺序固定为: 1=Child, 2=Father, 3=Mother
    if (parent == "father") {
        target_idx <- c(1, 2) # Child + Father
    } else {
        target_idx <- c(1, 3) # Child + Mother
    }

    # 切片 Beta 矩阵 (变成 J x 2)
    # 这里的切片必须保留矩阵结构 (drop = FALSE)
    beta_hat_exp_duo <- mat_exp_full[, target_idx, drop = FALSE]
    beta_hat_out_duo <- mat_out_full[, target_idx, drop = FALSE]

    # 切片 Sigma 列表 (变成 list of 2x2)
    # 使用 lapply 对每个位点的 3x3 矩阵进行切片
    beta_sigma_exp_duo <- lapply(beta_sigma_exp, function(m) m[target_idx, target_idx, drop = FALSE])
    beta_sigma_out_duo <- lapply(beta_sigma_out, function(m) m[target_idx, target_idx, drop = FALSE])

    # ============================================================================
    # 2. 调用 Duo 版 C++ 核心函数
    # ============================================================================
    # 注意：必须确保你已经编译了 tune_cml_duo_cpp (双人版 C++ 代码)
    # C++ 函数接收 2列数据，把它当做 (Child, Parent) 处理
    results_df <- tune_cml_duo_cpp(
        a_vals = a_values,
        b_vals = b_values,
        beta_hat_exp = beta_hat_exp_duo,
        beta_hat_out = beta_hat_out_duo,
        beta_sigma_exp = beta_sigma_exp_duo,
        beta_sigma_out = beta_sigma_out_duo,
        n = n, p = p, q = q,
        n_runs = 5
    )

    # ============================================================================
    # 3. 后处理：计算方差与 P 值
    # ============================================================================

    # --- A. Alpha (因果效应) ---
    results_df$variance <- results_df$std_error^2
    results_df$p_value <- NA

    valid_idx <- which(is.finite(results_df$alpha_hat) &
        is.finite(results_df$std_error) &
        results_df$std_error > 0)

    if (length(valid_idx) > 0) {
        z <- abs(results_df$alpha_hat[valid_idx] / results_df$std_error[valid_idx])
        results_df$p_value[valid_idx] <- 2 * pnorm(z, lower.tail = FALSE)
    }

    # --- B. Assortative Mating r (对应选定的父母) ---
    results_df$variance_r <- results_df$std_error_r^2
    results_df$p_value_r <- NA

    valid_idx_r <- which(is.finite(results_df$r_hat) &
        is.finite(results_df$std_error_r) &
        results_df$std_error_r > 0)

    if (length(valid_idx_r) > 0) {
        z_r <- abs(results_df$r_hat[valid_idx_r] / results_df$std_error_r[valid_idx_r])
        results_df$p_value_r[valid_idx_r] <- 2 * pnorm(z_r, lower.tail = FALSE)
    }

    # ============================================================================
    # 4. BIC 加权 (BMA)
    # ============================================================================

    valid_mask <- !is.na(results_df$variance) & is.finite(results_df$variance) &
        !is.na(results_df$bic) & is.finite(results_df$bic) &
        !is.na(results_df$alpha_hat)

    if (!any(valid_mask)) {
        return(list(
            alpha_bma = NA, se_bma = NA,
            r_bma = NA, se_r_bma = NA,
            results_with_weights = results_df
        ))
    }

    vr <- results_df[valid_mask, ]

    # 计算权重
    min_bic <- min(vr$bic)
    delta_bic <- vr$bic - min_bic
    weights <- exp(-0.5 * delta_bic)
    weights <- weights / sum(weights)

    # --- BMA: Alpha ---
    alpha_bma <- sum(weights * vr$alpha_hat)
    within_var <- sum(weights * vr$variance)
    between_var <- sum(weights * (vr$alpha_hat - alpha_bma)^2)
    se_bma <- sqrt(within_var + between_var)

    # --- BMA: r (Single Parent) ---
    # 防御性处理 NA
    safe_r <- vr$r_hat
    safe_r[is.na(safe_r)] <- 0
    r_bma <- sum(weights * safe_r)

    safe_var_r <- vr$variance_r
    safe_var_r[is.na(safe_var_r)] <- 0
    within_var_r <- sum(weights * safe_var_r)
    between_var_r <- sum(weights * (safe_r - r_bma)^2)
    se_r_bma <- sqrt(within_var_r + between_var_r)

    # 写回权重
    results_df$weight <- NA
    results_df$weight[valid_mask] <- weights

    # ============================================================================
    # 5. 返回结果
    # ============================================================================
    list(
        alpha_bma = alpha_bma,
        se_bma = se_bma,
        r_bma = r_bma,
        se_r_bma = se_r_bma,
        parent_used = parent, # 记录用了哪个父母
        results_with_weights = results_df
    )
}

cml_specific_a_b <- function(
  a, # 具体的 a 值
  b, # 具体的 b 值
  beta_hat_exp, # 3列数据
  beta_hat_out, # 3列数据
  beta_sigma_exp, # 3x3 协方差
  beta_sigma_out, # 3x3 协方差
  n = 1000,
  p = 1,
  q = 1 / 3,
  n_runs = 5
) {
    cat(sprintf("Calculating for specific a=%d, b=%d...\n", a, b))

    # 调用 C++ 单点计算函数
    res <- fit_cml_single_cpp(
        a = a,
        b = b,
        beta_hat_exp = as.matrix(beta_hat_exp),
        beta_hat_out = as.matrix(beta_hat_out),
        beta_sigma_exp = beta_sigma_exp,
        beta_sigma_out = beta_sigma_out,
        n = n,
        p = p,
        q = q,
        n_runs = n_runs
    )

    if (!res$converged) {
        warning("Optimization did not converge.")
        return(res)
    }

    # 计算 P 值
    params <- c("alpha", "rf1", "rf2")
    for (param in params) {
        est <- res[[param]]
        se <- res[[paste0("se_", param)]]

        if (is.finite(est) && is.finite(se) && se > 1e-12) {
            z_score <- abs(est / se)
            p_val <- 2 * pnorm(z_score, lower.tail = FALSE)
            res[[paste0("pval_", param)]] <- p_val
        } else {
            res[[paste0("pval_", param)]] <- NA
        }
    }

    return(res)
}
