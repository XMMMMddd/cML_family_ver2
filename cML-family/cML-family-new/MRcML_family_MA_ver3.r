Rcpp::sourceCpp("cML-family/cML-family-new/MRcML_family_MA_ver3.cpp")
Rcpp::sourceCpp("cML-family/cML-family-new/MRcML_family_MA_ver4.cpp")
Rcpp::sourceCpp("cML-family/cML-family-new/MRcML_family_MA_lasso_ver5.cpp")
library(ggplot2)
plot_box <- function(...,
                     ylab = "theta",
                     title = "Comparison of theta distributions") {
    # 把 ... 收集成 list
    dots <- list(...)

    if (length(dots) == 0) {
        stop("至少传入一个数值向量")
    }

    # 尝试获取名字：优先用用户给的 names，其次用表达式字符串
    nm <- names(dots)
    call_list <- match.call(expand.dots = FALSE)$...
    expr_names <- vapply(call_list, function(x) deparse(x), character(1))

    if (is.null(nm)) {
        nm <- expr_names
    } else {
        nm[nm == ""] <- expr_names[nm == ""]
    }

    # 拼成长数据框
    btheta_df <- data.frame(
        value = unlist(dots, use.names = FALSE),
        group = factor(rep(nm, times = sapply(dots, length)),
            levels = nm
        )
    )

    # 画箱线图
    ggplot(btheta_df, aes(x = group, y = value)) +
        geom_boxplot() +
        labs(x = "Group", y = ylab, title = title) +
        theme_bw()
}

calc_diff_stats <- function(est1, se1, est2, se2, rho = 0) {
    # 1. 计算差值的点估计
    diff_est <- est1 - est2

    # 2. 计算差值的方差
    # Var(X - Y) = Var(X) + Var(Y) - 2*Cov(X, Y)
    # Cov(X, Y) = rho * se1 * se2
    var_diff <- se1^2 + se2^2 - 2 * rho * se1 * se2

    # 3. 计算差值的标准误
    # 防止浮点数误差导致负数开根号
    var_diff <- pmax(var_diff, 0)
    se_diff <- sqrt(var_diff)

    # 4. 计算 Z 分数 (Wald test)
    z_score <- diff_est / se_diff

    # 5. 计算 P 值 (双尾检验)
    p_value <- 2 * pnorm(abs(z_score), lower.tail = FALSE)

    # 返回结果
    return(data.frame(
        diff_est = diff_est,
        se_diff  = se_diff,
        z_score  = z_score,
        p_value  = p_value
    ))
}
cml_family_CF_native_no_d <- function(
  a_values,
  b_values,
  beta_hat_exp, # 输入: N x 2 (Child, Father)
  beta_hat_out, # 输入: N x 2 (Child, Father)
  beta_sigma_exp, # 输入: list of 2x2 matrices
  beta_sigma_out, # 输入: list of 2x2 matrices
  n = 1000,
  p = 1,
  q = 1 / 3
) {
    # 1. 维度检查
    if (ncol(beta_hat_exp) != 2 || ncol(beta_hat_out) != 2) {
        stop("Input beta matrices must have exactly 2 columns (Child, Father).")
    }

    # 2. 调用新的 C++ 函数 (No d version)
    results_df <- tune_cml_grid_cf_nod(
        a_vals = a_values,
        b_vals = b_values,
        beta_hat_exp = as.matrix(beta_hat_exp),
        beta_hat_out = as.matrix(beta_hat_out),
        beta_sigma_exp = beta_sigma_exp,
        beta_sigma_out = beta_sigma_out,
        n = n, p = p, q = q,
        n_runs = 5
    )

    # 3. 统计量计算 (Alpha)
    results_df$variance <- results_df$std_error^2
    results_df$p_value <- NA

    valid_idx <- which(is.finite(results_df$alpha_hat) &
        is.finite(results_df$std_error) &
        results_df$std_error > 0)

    if (length(valid_idx) > 0) {
        z <- abs(results_df$alpha_hat[valid_idx] / results_df$std_error[valid_idx])
        results_df$p_value[valid_idx] <- 2 * pnorm(z, lower.tail = FALSE)
    }

    # 4. BIC 加权 (BMA) - 仅 Alpha
    valid_mask <- !is.na(results_df$variance) & is.finite(results_df$variance) &
        !is.na(results_df$bic) & is.finite(results_df$bic) &
        !is.na(results_df$alpha_hat)

    if (!any(valid_mask)) {
        return(list(
            alpha_bma = NA, se_bma = NA,
            results_with_weights = results_df
        ))
    }

    vr <- results_df[valid_mask, ]

    # 计算权重
    min_bic <- min(vr$bic)
    delta_bic <- vr$bic - min_bic
    weights <- exp(-0.5 * delta_bic)
    weights <- weights / sum(weights)

    # --- BMA for Alpha ---
    alpha_bma <- sum(weights * vr$alpha_hat)
    within_var <- sum(weights * vr$variance)
    between_var <- sum(weights * (vr$alpha_hat - alpha_bma)^2)
    se_bma <- sqrt(within_var + between_var)

    results_df$weight <- NA
    results_df$weight[valid_mask] <- weights

    list(
        alpha_bma = alpha_bma,
        se_bma = se_bma,
        results_with_weights = results_df
    )
}
cml_family_TRIO_native <- function(
  a_values,
  b_values,
  beta_hat_exp, # 输入: N x 3 (Child, Father, Mother)
  beta_hat_out, # 输入: N x 3 (Child, Father, Mother)
  beta_sigma_exp, # 输入: list of 3x3 matrices
  beta_sigma_out, # 输入: list of 3x3 matrices
  n = 1000,
  p = 1,
  q = 1 / 3,
  lambda = 0.0 # <--- 用户可调节参数，默认 0
) {
    # 1. 维度检查
    if (ncol(beta_hat_exp) != 3 || ncol(beta_hat_out) != 3) {
        stop("Input beta matrices must have exactly 3 columns (Child, Father, Mother).")
    }

    # 2. 调用 C++ 函数
    results_df <- tune_cml_grid_3d(
        a_vals = a_values,
        b_vals = b_values,
        beta_hat_exp = as.matrix(beta_hat_exp),
        beta_hat_out = as.matrix(beta_hat_out),
        beta_sigma_exp = beta_sigma_exp,
        beta_sigma_out = beta_sigma_out,
        n = n, p = p, q = q,
        lambda = lambda,
        n_runs = 5
    )

    # 3. 统计量计算 (Alpha)
    results_df$variance <- results_df$std_error^2
    results_df$p_value <- NA

    valid_idx <- which(is.finite(results_df$alpha_hat) &
        is.finite(results_df$std_error) &
        results_df$std_error > 0)

    if (length(valid_idx) > 0) {
        z <- abs(results_df$alpha_hat[valid_idx] / results_df$std_error[valid_idx])
        results_df$p_value[valid_idx] <- 2 * pnorm(z, lower.tail = FALSE)
    }

    # 4. 统计量计算 (d1)
    results_df$variance_d1 <- results_df$std_error_d1^2
    results_df$p_value_d1 <- NA

    valid_idx_d1 <- which(is.finite(results_df$d1_hat) &
        is.finite(results_df$std_error_d1) &
        results_df$std_error_d1 > 0)

    if (length(valid_idx_d1) > 0) {
        z_d1 <- abs(results_df$d1_hat[valid_idx_d1] / results_df$std_error_d1[valid_idx_d1])
        results_df$p_value_d1[valid_idx_d1] <- 2 * pnorm(z_d1, lower.tail = FALSE)
    }

    # 5. 统计量计算 (d2)
    results_df$variance_d2 <- results_df$std_error_d2^2
    results_df$p_value_d2 <- NA

    valid_idx_d2 <- which(is.finite(results_df$d2_hat) &
        is.finite(results_df$std_error_d2) &
        results_df$std_error_d2 > 0)

    if (length(valid_idx_d2) > 0) {
        z_d2 <- abs(results_df$d2_hat[valid_idx_d2] / results_df$std_error_d2[valid_idx_d2])
        results_df$p_value_d2[valid_idx_d2] <- 2 * pnorm(z_d2, lower.tail = FALSE)
    }

    # 6. BIC 加权 (BMA) - 主关注 Alpha
    valid_mask <- !is.na(results_df$variance) & is.finite(results_df$variance) &
        !is.na(results_df$bic) & is.finite(results_df$bic) &
        !is.na(results_df$alpha_hat)

    if (!any(valid_mask)) {
        return(list(
            alpha_bma = NA, se_bma = NA,
            d1_bma = NA, d2_bma = NA,
            results_with_weights = results_df
        ))
    }

    vr <- results_df[valid_mask, ]

    # 计算权重
    min_bic <- min(vr$bic)
    delta_bic <- vr$bic - min_bic
    weights <- exp(-0.5 * delta_bic)
    weights <- weights / sum(weights)

    # --- BMA for Alpha ---
    alpha_bma <- sum(weights * vr$alpha_hat)
    within_var <- sum(weights * vr$variance)
    between_var <- sum(weights * (vr$alpha_hat - alpha_bma)^2)
    se_bma <- sqrt(within_var + between_var)

    # --- BMA for d1 & d2 ---
    # Helper for BMA
    calc_bma_param <- function(est, var_est, w) {
        safe_est <- est
        safe_est[is.na(safe_est)] <- 0
        safe_var <- var_est
        safe_var[is.na(safe_var)] <- 0

        avg <- sum(w * safe_est)
        w_var <- sum(w * safe_var)
        b_var <- sum(w * (safe_est - avg)^2)
        se <- sqrt(w_var + b_var)
        return(list(val = avg, se = se))
    }

    d1_res <- calc_bma_param(vr$d1_hat, vr$variance_d1, weights)
    d2_res <- calc_bma_param(vr$d2_hat, vr$variance_d2, weights)

    results_df$weight <- NA
    results_df$weight[valid_mask] <- weights

    list(
        alpha_bma = alpha_bma,
        se_bma = se_bma,
        d1_bma = d1_res$val,
        se_d1_bma = d1_res$se,
        d2_bma = d2_res$val,
        se_d2_bma = d2_res$se,
        results_with_weights = results_df
    )
}

cml_family_TRIO_auto_lambda <- function(
  a_values,
  b_values,
  beta_hat_exp,
  beta_hat_out,
  beta_sigma_exp,
  beta_sigma_out,
  n = 1000,
  p = 1,
  q = 1 / 3,
  lambda_seq = c(0, 100, 1000, 10000, 50000, 100000, 500000), # 预设的 Lambda 序列
  auto_select = TRUE # 是否自动输出最佳结果
) {
    # 存储所有 lambda 的运行结果摘要
    summary_list <- list()
    full_results_list <- list()

    cat("Running Lambda Scan...\n")

    for (lam in lambda_seq) {
        cat(sprintf("  -> Testing lambda = %.4f ... ", lam))

        # 调用之前的核心函数
        res <- cml_family_TRIO_native(
            a_values = a_values,
            b_values = b_values,
            beta_hat_exp = beta_hat_exp,
            beta_hat_out = beta_hat_out,
            beta_sigma_exp = beta_sigma_exp,
            beta_sigma_out = beta_sigma_out,
            n = n, p = p, q = q,
            lambda = lam
        )

        # 记录 BMA (贝叶斯模型平均) 后的结果
        # 如果没有有效结果，填 NA
        if (is.na(res$alpha_bma)) {
            cat("Failed.\n")
            summary_list[[as.character(lam)]] <- data.frame(
                lambda = lam, alpha = NA, se = NA, d1 = NA, d2 = NA, avg_bic = NA
            )
        } else {
            # 计算加权平均 BIC (反映模型整体拟合度)
            avg_bic <- sum(res$results_with_weights$weight * res$results_with_weights$bic, na.rm = TRUE)

            cat("Done. Alpha =", round(res$alpha_bma, 4), "SE =", round(res$se_bma, 4), "\n")

            summary_list[[as.character(lam)]] <- data.frame(
                lambda = lam,
                alpha = res$alpha_bma,
                se = res$se_bma,
                d1 = res$d1_bma,
                d2 = res$d2_bma,
                avg_bic = avg_bic
            )

            # 存储完整结果以便后续查看
            res$results_with_weights$lambda <- lam
            full_results_list[[as.character(lam)]] <- res$results_with_weights
        }
    }

    # 合并摘要
    summary_df <- do.call(rbind, summary_list)
    rownames(summary_df) <- NULL

    # --- 自动化选择逻辑 ---
    selected_lambda <- NA

    if (auto_select && any(!is.na(summary_df$alpha))) {
        valid_df <- summary_df[!is.na(summary_df$alpha), ]

        # 策略 1: 寻找 SE 收益递减点 (Elbow Method)
        # 我们希望 SE 尽可能小，但 Lambda 尽可能小 (Bias 小)
        # 简单启发式: 选择 SE 相比 lambda=0 至少下降了 X%，且 alpha 变化不剧烈的点

        base_se <- valid_df$se[valid_df$lambda == 0]
        if (length(base_se) == 0) base_se <- valid_df$se[1]

        # 计算 SE 缩减率
        valid_df$se_reduction <- (base_se - valid_df$se) / base_se

        # 计算 Alpha 变化率 (相对于上一个 lambda)
        valid_df$alpha_diff <- c(0, abs(diff(valid_df$alpha)))

        # 推荐逻辑:
        # 找到第一个 SE 缩减超过 10% 的 lambda，或者如果都很小，取 BIC 最小的
        candidates <- valid_df[valid_df$se_reduction > 0.10, ]

        if (nrow(candidates) > 0) {
            # 在能显著降低方差的候选者中，选 alpha 变化最平稳的或者最小的 lambda
            selected_lambda <- candidates$lambda[1]
            selection_reason <- "First lambda reducing SE by >10%"
        } else {
            # 如果方差缩减都不明显，回退到 lambda = 0
            selected_lambda <- 0
            selection_reason <- "No significant SE reduction found, defaulting to 0"
        }
    }

    # --- 绘图 ---
    p_trace <- ggplot(summary_df, aes(x = lambda, y = alpha)) +
        geom_line() +
        geom_point() +
        geom_errorbar(aes(ymin = alpha - 1.96 * se, ymax = alpha + 1.96 * se), width = 0.01) +
        theme_minimal() +
        labs(
            title = "Ridge Trace: Alpha Estimate vs Lambda",
            subtitle = paste("Suggested Lambda:", selected_lambda),
            y = "Alpha (95% CI)"
        ) +
        scale_x_sqrt() # 使用平方根刻度因为 lambda 通常是指数级增加的

    # 返回结果
    return(list(
        summary = summary_df,
        best_lambda = selected_lambda,
        reason = selection_reason,
        plot = p_trace,
        full_data = do.call(rbind, full_results_list)
    ))
}

cml_family_CF_native_ridge <- function(
  a_values,
  b_values,
  beta_hat_exp, # 输入: N x 2 (Child, Father)
  beta_hat_out, # 输入: N x 2 (Child, Father)
  beta_sigma_exp, # 输入: list of 2x2 matrices
  beta_sigma_out, # 输入: list of 2x2 matrices
  n = 1000,
  p = 1,
  q = 1 / 3,
  lambda = 0.0 # 默认为 0 (不使用 Ridge)
) {
    # 1. 维度检查
    if (ncol(beta_hat_exp) != 2 || ncol(beta_hat_out) != 2) {
        stop("Input beta matrices must have exactly 2 columns (Child, Father).")
    }

    # 2. 调用 C++ 函数
    results_df <- tune_cml_grid_2d(
        a_vals = a_values,
        b_vals = b_values,
        beta_hat_exp = as.matrix(beta_hat_exp),
        beta_hat_out = as.matrix(beta_hat_out),
        beta_sigma_exp = beta_sigma_exp,
        beta_sigma_out = beta_sigma_out,
        n = n, p = p, q = q,
        lambda = lambda,
        n_runs = 5
    )

    # 3. 统计量计算 (Alpha)
    results_df$variance <- results_df$std_error^2
    results_df$p_value <- NA

    valid_idx <- which(is.finite(results_df$alpha_hat) &
        is.finite(results_df$std_error) &
        results_df$std_error > 0)

    if (length(valid_idx) > 0) {
        z <- abs(results_df$alpha_hat[valid_idx] / results_df$std_error[valid_idx])
        results_df$p_value[valid_idx] <- 2 * pnorm(z, lower.tail = FALSE)
    }

    # 4. 统计量计算 (d1)
    results_df$variance_d1 <- results_df$std_error_d1^2
    results_df$p_value_d1 <- NA

    valid_idx_d1 <- which(is.finite(results_df$d1_hat) &
        is.finite(results_df$std_error_d1) &
        results_df$std_error_d1 > 0)

    if (length(valid_idx_d1) > 0) {
        z_d1 <- abs(results_df$d1_hat[valid_idx_d1] / results_df$std_error_d1[valid_idx_d1])
        results_df$p_value_d1[valid_idx_d1] <- 2 * pnorm(z_d1, lower.tail = FALSE)
    }

    # 5. BIC 加权 (BMA) - 主关注 Alpha
    valid_mask <- !is.na(results_df$variance) & is.finite(results_df$variance) &
        !is.na(results_df$bic) & is.finite(results_df$bic) &
        !is.na(results_df$alpha_hat)

    if (!any(valid_mask)) {
        return(list(
            alpha_bma = NA, se_bma = NA,
            d1_bma = NA, se_d1_bma = NA,
            results_with_weights = results_df
        ))
    }

    vr <- results_df[valid_mask, ]

    # 计算权重
    min_bic <- min(vr$bic)
    delta_bic <- vr$bic - min_bic
    weights <- exp(-0.5 * delta_bic)
    weights <- weights / sum(weights)

    # --- BMA for Alpha ---
    alpha_bma <- sum(weights * vr$alpha_hat)
    within_var <- sum(weights * vr$variance)
    between_var <- sum(weights * (vr$alpha_hat - alpha_bma)^2)
    se_bma <- sqrt(within_var + between_var)

    # --- BMA for d1 ---
    calc_bma_param <- function(est, var_est, w) {
        safe_est <- est
        safe_est[is.na(safe_est)] <- 0
        safe_var <- var_est
        safe_var[is.na(safe_var)] <- 0

        avg <- sum(w * safe_est)
        w_var <- sum(w * safe_var)
        b_var <- sum(w * (safe_est - avg)^2)
        se <- sqrt(w_var + b_var)
        return(list(val = avg, se = se))
    }

    d1_res <- calc_bma_param(vr$d1_hat, vr$variance_d1, weights)

    results_df$weight <- NA
    results_df$weight[valid_mask] <- weights

    list(
        alpha_bma = alpha_bma,
        se_bma = se_bma,
        d1_bma = d1_res$val,
        se_d1_bma = d1_res$se,
        results_with_weights = results_df
    )
}
cml_family_CF_auto_scan <- function(
  a_values,
  b_values,
  beta_hat_exp, # N x 2 Matrix
  beta_hat_out, # N x 2 Matrix
  beta_sigma_exp, # List
  beta_sigma_out, # List
  n = 1000,
  p = 1,
  q = 1 / 3,
  # 建议的 Lambda 序列: 涵盖从 0 到大数量级的范围
  lambda_seq = c(0, 10, 100, 500, 1000, 5000, 10000, 50000),
  se_reduction_threshold = 0.10 # 判定阈值: SE 需要下降 10% 才被认为有效
) {
    # --- 1. 初始化容器 ---
    summary_list <- list()
    full_results_list <- list() # 存储每次运行的完整结果，避免重复计算

    cat("========================================================\n")
    cat("Starting Automatic Ridge Regression Scan (Child-Father)\n")
    cat("========================================================\n")

    # --- 2. 循环扫描 Lambda ---
    for (lam in lambda_seq) {
        cat(sprintf("-> Testing Lambda = %-10.1f ... ", lam))

        # 调用 2x2 版本的核心函数 (cml_family_CF_native_ridge)
        # 注意：请确保之前的 C++ 接口函数已加载
        res <- tryCatch(
            {
                cml_family_CF_native_ridge(
                    a_values = a_values,
                    b_values = b_values,
                    beta_hat_exp = beta_hat_exp,
                    beta_hat_out = beta_hat_out,
                    beta_sigma_exp = beta_sigma_exp,
                    beta_sigma_out = beta_sigma_out,
                    n = n, p = p, q = q,
                    lambda = lam
                )
            },
            error = function(e) {
                cat("Error!\n")
                return(NULL)
            }
        )

        if (is.null(res) || is.na(res$alpha_bma)) {
            cat("Failed or No Convergence.\n")
            next
        }

        cat(sprintf("Done. Alpha = %.4f, SE = %.4f\n", res$alpha_bma, res$se_bma))

        # 记录摘要信息
        summary_list[[as.character(lam)]] <- data.frame(
            lambda = lam,
            alpha = res$alpha_bma,
            se = res$se_bma,
            d1 = res$d1_bma,
            # 记录平均 BIC 仅供参考，不用于选择
            avg_bic = sum(res$results_with_weights$weight * res$results_with_weights$bic, na.rm = TRUE)
        )

        # 存储该 Lambda 下的完整结果 dataframe
        # 我们给它打上 lambda 标签方便合并
        res$results_with_weights$lambda_used <- lam
        full_results_list[[as.character(lam)]] <- res
    }

    summary_df <- do.call(rbind, summary_list)
    if (is.null(summary_df) || nrow(summary_df) == 0) stop("All runs failed.")
    rownames(summary_df) <- NULL

    # --- 3. 自动化选择逻辑 (肘部法则) ---
    cat("--------------------------------------------------------\n")
    cat("Analyzing Bias-Variance Trade-off...\n")

    best_lambda <- 0
    reason <- "Default (Baseline)"

    # 获取基准 SE (Lambda = 0)
    base_row <- summary_df[summary_df$lambda == 0, ]
    if (nrow(base_row) == 0) base_row <- summary_df[1, ] # 如果没有0，取第一个

    base_se <- base_row$se

    # 计算相对于基准的 SE 缩减比例
    summary_df$se_reduction <- (base_se - summary_df$se) / base_se

    # 筛选出 SE 下降超过阈值 (默认 10%) 的候选者
    candidates <- summary_df[summary_df$se_reduction >= se_reduction_threshold, ]

    if (nrow(candidates) > 0) {
        # 在满足 SE 下降的前提下，选择 Lambda 最小的那个
        # 理由：最小的 Lambda 意味着引入的 Bias 风险最小
        best_row <- candidates[which.min(candidates$lambda), ]
        best_lambda <- best_row$lambda
        reason <- sprintf(
            "SE reduced by %.1f%% (Threshold > %.0f%%), minimal Bias risk",
            best_row$se_reduction * 100, se_reduction_threshold * 100
        )
    } else {
        reason <- "No significant SE reduction found. Data implies standard GLS is sufficient."
    }

    cat(sprintf("Selected Lambda: %.1f\n", best_lambda))
    cat(sprintf("Reason: %s\n", reason))
    cat("========================================================\n")

    # --- 4. 提取最佳结果 ---
    # 从之前保存的 list 中直接提取，不需要重新运行
    best_result_obj <- full_results_list[[as.character(best_lambda)]]

    # --- 5. 生成岭迹图 ---
    p_trace <- ggplot(summary_df, aes(x = lambda, y = alpha)) +
        geom_hline(yintercept = base_row$alpha, linetype = "dashed", color = "gray", alpha = 0.5) +
        geom_line(color = "#2c3e50", size = 0.8) +
        geom_point(color = "#2c3e50", size = 2) +
        # 添加误差棒 (95% CI)
        geom_errorbar(aes(ymin = alpha - 1.96 * se, ymax = alpha + 1.96 * se),
            width = 0.1, color = "#e74c3c", alpha = 0.6
        ) +
        # 标记选中的点
        geom_point(
            data = summary_df[summary_df$lambda == best_lambda, ],
            aes(x = lambda, y = alpha), color = "blue", size = 4, shape = 1
        ) +
        scale_x_sqrt(breaks = lambda_seq) + # 使用平方根刻度展示宽范围
        labs(
            title = "Ridge Trace: Alpha Stability vs. Lambda",
            subtitle = sprintf("Selected Lambda = %s (Blue Circle)\nReason: %s", best_lambda, reason),
            x = expression(lambda ~ "(Sqrt Scale)"),
            y = expression(hat(alpha) ~ " with 95% CI")
        ) +
        theme_minimal() +
        theme(axis.text.x = element_text(angle = 45, hjust = 1))

    # --- 6. 返回结果列表 ---
    return(list(
        best_lambda = best_lambda, # 推荐的 Lambda 值
        best_summary = summary_df[summary_df$lambda == best_lambda, ], # 最佳点的摘要
        best_full_results = best_result_obj$results_with_weights, # 最佳 Lambda 下所有 a,b 组合的详细表格
        best_bma_results = list( # 最佳 Lambda 下的 BMA 统计量
            alpha = best_result_obj$alpha_bma,
            se = best_result_obj$se_bma,
            d1 = best_result_obj$d1_bma
        ),
        scan_summary = summary_df, # 整个扫描过程的摘要表
        plot = p_trace # 岭迹图对象
    ))
}
cml_family_CF_auto_scan_BIC <- function(
  a_values,
  b_values,
  beta_hat_exp,
  beta_hat_out,
  beta_sigma_exp,
  beta_sigma_out,
  n = 1000,
  p = 1,
  q = 1 / 3,
  lambda_seq = c(0, 10, 100, 1000, 5000, 10000, 50000)
) {
    summary_list <- list()
    full_results_list <- list()

    cat("========================================================\n")
    cat("Starting Automatic Scan (Selection Criteria: Minimum BIC)\n")
    cat("========================================================\n")

    # --- 1. 循环扫描 ---
    for (lam in lambda_seq) {
        cat(sprintf("-> Testing Lambda = %-10.1f ... ", lam))

        # 捕获错误，防止某个 lambda 崩溃导致全盘失败
        res <- tryCatch(
            {
                cml_family_CF_native_ridge(
                    a_values = a_values,
                    b_values = b_values,
                    beta_hat_exp = beta_hat_exp,
                    beta_hat_out = beta_hat_out,
                    beta_sigma_exp = beta_sigma_exp,
                    beta_sigma_out = beta_sigma_out,
                    n = n, p = p, q = q,
                    lambda = lam
                )
            },
            error = function(e) {
                return(NULL)
            }
        )

        if (is.null(res) || is.na(res$alpha_bma)) {
            cat("Failed.\n")
            next
        }

        # *** 关键修改 1: 获取该 Lambda 下的最优 BIC ***
        # 我们不看 BMA 后的 BIC，我们看在该 Lambda 下表现最好的那个 (a,b) 组合的 BIC
        min_bic_for_this_lambda <- min(res$results_with_weights$bic, na.rm = TRUE)

        cat(sprintf("Done. Min BIC = %.4f\n", min_bic_for_this_lambda))

        summary_list[[as.character(lam)]] <- data.frame(
            lambda = lam,
            alpha = res$alpha_bma,
            se = res$se_bma,
            d1 = res$d1_bma,
            min_bic = min_bic_for_this_lambda # 记录最小 BIC
        )

        res$results_with_weights$lambda_used <- lam
        full_results_list[[as.character(lam)]] <- res
    }

    summary_df <- do.call(rbind, summary_list)
    if (is.null(summary_df) || nrow(summary_df) == 0) stop("All runs failed.")
    rownames(summary_df) <- NULL

    # --- 2. 自动化选择逻辑 (基于 BIC) ---
    cat("--------------------------------------------------------\n")
    cat("Selecting Best Lambda based on Minimum BIC...\n")

    # *** 关键修改 2: 找 BIC 最小的那一行 ***
    best_row_index <- which.min(summary_df$min_bic)
    best_row <- summary_df[best_row_index, ]

    best_lambda <- best_row$lambda
    min_bic_val <- best_row$min_bic

    reason <- sprintf("Achieved global minimum BIC (%.4f)", min_bic_val)

    cat(sprintf("Selected Lambda: %.1f\n", best_lambda))
    cat(sprintf("Reason: %s\n", reason))
    cat("========================================================\n")

    # --- 3. 提取结果 ---
    best_result_obj <- full_results_list[[as.character(best_lambda)]]

    # --- 4. 绘图 (岭迹图 + BIC 标记) ---
    # 为了让你看清 BIC 的变化，我在副标题里加了说明
    p_trace <- ggplot(summary_df, aes(x = lambda, y = alpha)) +
        geom_line(color = "#2c3e50", size = 0.8) +
        geom_point(aes(color = min_bic), size = 3) + # 点的颜色深浅代表 BIC 大小
        geom_errorbar(aes(ymin = alpha - 1.96 * se, ymax = alpha + 1.96 * se),
            width = 0.1, color = "#e74c3c", alpha = 0.6
        ) +
        # 标记选中的点 (红圈)
        geom_point(
            data = best_row, aes(x = lambda, y = alpha),
            color = "red", size = 5, shape = 1, stroke = 1.5
        ) +
        scale_x_sqrt(breaks = lambda_seq) +
        scale_color_viridis_c(name = "BIC Value") + # 颜色条
        labs(
            title = "Ridge Trace (Selection by BIC)",
            subtitle = sprintf("Red Circle: Lowest BIC at Lambda = %s\nNote: BIC often favors Lambda=0", best_lambda),
            x = expression(lambda ~ "(Sqrt Scale)"),
            y = expression(hat(alpha) ~ " with 95% CI")
        ) +
        theme_minimal() +
        theme(axis.text.x = element_text(angle = 45, hjust = 1))

    return(list(
        best_lambda = best_lambda,
        best_summary = best_row,
        best_full_results = best_result_obj$results_with_weights,
        best_bma_results = list(
            alpha = best_result_obj$alpha_bma,
            se = best_result_obj$se_bma,
            d1 = best_result_obj$d1_bma
        ),
        scan_summary = summary_df,
        plot = p_trace
    ))
}

cml_smart_fusion <- function(
  a_values, b_values,
  beta_hat_exp, beta_hat_out,
  beta_sigma_exp, beta_sigma_out,
  n = 1000, p = 1, q = 1 / 3
) {
    # --- 1. 运行全参数模型 (Full Model, d 自由估计) ---
    fit_full <- cml_family_CF_native_ridge(
        a_values, b_values,
        beta_hat_exp, beta_hat_out,
        beta_sigma_exp, beta_sigma_out,
        n, p, q,
        lambda = 0
    )

    # 获取全模型的 BIC (加权平均)
    bic_full <- sum(na.omit(fit_full$results_with_weights$weight * fit_full$results_with_weights$bic))

    # --- 2. 运行受限模型 (Restricted Model, 强制 d=0) ---
    fit_restricted <- cml_family_CF_native_ridge(
        a_values, b_values,
        beta_hat_exp, beta_hat_out,
        beta_sigma_exp, beta_sigma_out,
        n, p, q,
        lambda = 1e8 # 巨大的 lambda，强制 d 归零
    )

    # 获取受限模型的原始 BIC
    bic_restricted_raw <- sum(na.omit(fit_restricted$results_with_weights$weight * fit_restricted$results_with_weights$bic))

    # *** 关键修正 ***
    # 受限模型少估计 1 个参数，手动减去 log(n) 罚分
    bic_restricted_corrected <- bic_restricted_raw - log(n)

    # --- 3. 计算后验概率 (Posterior Probabilities) ---
    bics <- c(Full = bic_full, Restricted = bic_restricted_corrected)
    min_bic <- min(bics)

    rel_likelihood <- exp(-0.5 * (bics - min_bic))
    probs <- rel_likelihood / sum(rel_likelihood)

    prob_full <- probs["Full"] # P(d != 0)
    prob_restricted <- probs["Restricted"] # P(d == 0)

    # --- 4. 融合结果 (Model Averaging) ---
    # Alpha 融合
    alpha_final <- prob_full * fit_full$alpha_bma + prob_restricted * fit_restricted$alpha_bma

    # SE 融合 (Law of Total Variance)
    # Var = E[Var|Model] + Var[E|Model]
    var_full <- fit_full$se_bma^2
    var_rest <- fit_restricted$se_bma^2
    mu_full <- fit_full$alpha_bma
    mu_rest <- fit_restricted$alpha_bma

    var_final <- prob_full * (var_full + mu_full^2) +
        prob_restricted * (var_rest + mu_rest^2) -
        alpha_final^2

    se_final <- sqrt(var_final)

    # --- 5. 计算合并 P 值 (Merged P-value) ---
    # 使用标准的 Wald Test: Z = Estimate / SE
    if (is.finite(se_final) && se_final > 0) {
        z_score <- abs(alpha_final / se_final)
        p_value_final <- 2 * pnorm(z_score, lower.tail = FALSE)
    } else {
        z_score <- NA
        p_value_final <- NA
    }

    # --- 6. 输出报告 ---
    cat("========================================================\n")
    cat("Bayesian Smart Fusion Report\n")
    cat("========================================================\n")
    cat(sprintf("Probability that d=0 (Restricted):  %.1f%%\n", prob_restricted * 100))
    cat(sprintf("Probability that d!=0 (Full Model): %.1f%%\n", prob_full * 100))
    cat("--------------------------------------------------------\n")
    cat(sprintf("Alpha (Full):       %.4f (SE: %.4f)\n", mu_full, fit_full$se_bma))
    cat(sprintf("Alpha (Restricted): %.4f (SE: %.4f)\n", mu_rest, fit_restricted$se_bma))
    cat("--------------------------------------------------------\n")
    cat(sprintf("FINAL FUSED ALPHA:   %.4f\n", alpha_final))
    cat(sprintf("FINAL FUSED SE:      %.4f\n", se_final))
    cat(sprintf("FINAL FUSED P-VALUE: %.4e\n", p_value_final)) # 使用科学计数法显示 P 值
    cat("========================================================\n")

    return(list(
        alpha = alpha_final,
        se = se_final,
        p_value = p_value_final, # <--- 新增返回项
        prob_d_is_zero = prob_restricted,
        details_full = fit_full,
        details_restricted = fit_restricted
    ))
}
cml_cross_fitting_inference <- function(
  a_values, b_values,
  beta_hat_exp, beta_hat_out,
  beta_sigma_exp, beta_sigma_out,
  n = 1000, p = 1, q = 1 / 3,
  # 决策阈值：在训练集上 Z_d > threshold 才开启 d
  # 推荐 1.96 (标准) 或 1.0 (保守/倾向于开全模型)
  selection_threshold_z = 1
) {
    # --- 0. 准备工作 ---
    # 将列表转换为向量/矩阵以便切分，或者直接通过索引切分
    total_idx <- 1:n

    # 随机打乱索引
    set.seed(42) # 固定种子保证可复现
    shuffled_idx <- sample(total_idx)

    # 切分点
    split_point <- floor(n / 2)
    idx_fold1 <- shuffled_idx[1:split_point]
    idx_fold2 <- shuffled_idx[(split_point + 1):n]

    # 定义辅助函数：运行单次切分逻辑
    # train_idx: 用来选模型的样本
    # test_idx:  用来算结果的样本
    run_single_fold <- function(train_idx, test_idx) {
        # -------------------------------
        # 步骤 A: 在训练集上做模型选择 (Model Selection)
        # -------------------------------
        # 准备训练数据
        fit_train <- cml_family_CF_native_ridge(
            a_values, b_values,
            beta_hat_exp[train_idx, , drop = FALSE],
            beta_hat_out[train_idx, , drop = FALSE],
            beta_sigma_exp[train_idx],
            beta_sigma_out[train_idx],
            n = length(train_idx), p = p, q = q,
            lambda = 0 # 先跑全模型看看 d 显不显著
        )

        # 检查 d 的显著性
        d_est_train <- fit_train$d1_bma
        d_se_train <- fit_train$se_d1_bma
        z_score_train <- abs(d_est_train / d_se_train)

        # 做出决策
        # 如果 d 显著 -> lambda = 0 (全模型)
        # 如果 d 不显著 -> lambda = 1e8 (受限模型)
        if (z_score_train > selection_threshold_z) {
            chosen_lambda <- 0
            decision_str <- "Full Model"
        } else {
            chosen_lambda <- 1e8
            decision_str <- "Restricted Model"
        }

        # -------------------------------
        # 步骤 B: 在测试集上做推断 (Inference)
        # -------------------------------
        # 关键：使用训练集决定的 chosen_lambda，在测试集上跑
        fit_test <- cml_family_CF_native_ridge(
            a_values, b_values,
            beta_hat_exp[test_idx, , drop = FALSE],
            beta_hat_out[test_idx, , drop = FALSE],
            beta_sigma_exp[test_idx],
            beta_sigma_out[test_idx],
            n = length(test_idx), p = p, q = q,
            lambda = chosen_lambda
        )

        return(list(
            alpha = fit_test$alpha_bma,
            se = fit_test$se_bma,
            decision = decision_str,
            z_train = z_score_train
        ))
    }

    cat("Running 2-Fold Cross-Fitting...\n")

    # --- 1. Fold 1: Train on 1, Test on 2 ---
    cat("  -> Fold 1 (Selection on A, Inference on B)... ")
    res1 <- run_single_fold(idx_fold1, idx_fold2)
    cat(sprintf("Selected: %s, Alpha: %.4f\n", res1$decision, res1$alpha))

    # --- 2. Fold 2: Train on 2, Test on 1 ---
    cat("  -> Fold 2 (Selection on B, Inference on A)... ")
    res2 <- run_single_fold(idx_fold2, idx_fold1)
    cat(sprintf("Selected: %s, Alpha: %.4f\n", res2$decision, res2$alpha))

    # --- 3. 合并结果 (Aggregation) ---
    # 使用 Rubin's Rules 风格的合并，或者简单的平均
    # Chernozhukov (DML) 建议直接平均系数

    alpha_final <- 0.5 * (res1$alpha + res2$alpha)

    # 方差合并: 包含样本内方差和样本间差异
    # Var_total = Mean(Vars) + (1 + 1/K) * Var(Means) -> 这里 K=2
    # 简化版 (Assuming independence which holds due to splitting):
    var_avg <- 0.5 * (res1$se^2 + res2$se^2)
    spread <- (res1$alpha - res2$alpha)^2
    se_final <- sqrt(var_avg + 0.5 * spread)

    # 计算最终 P 值
    z_final <- abs(alpha_final / se_final)
    p_value_final <- 2 * pnorm(z_final, lower.tail = FALSE)

    # --- 4. 输出报告 ---
    cat("========================================================\n")
    cat("Cross-Fitting Inference Report\n")
    cat("========================================================\n")
    cat(sprintf("Fold 1 Decision: %s (Z_train=%.2f)\n", res1$decision, res1$z_train))
    cat(sprintf("Fold 2 Decision: %s (Z_train=%.2f)\n", res2$decision, res2$z_train))
    cat("--------------------------------------------------------\n")
    cat(sprintf("FINAL ALPHA:   %.5f\n", alpha_final))
    cat(sprintf("FINAL SE:      %.5f\n", se_final))
    cat(sprintf("FINAL P-VALUE: %.4e\n", p_value_final))
    cat("========================================================\n")

    return(list(
        alpha = alpha_final,
        se = se_final,
        p_value = p_value_final,
        fold_results = list(fold1 = res1, fold2 = res2)
    ))
}

cml_family_CF_native_ridge_lasso <- function(
  lambda_seq = NULL,
  beta_hat_exp,
  beta_hat_out,
  beta_sigma_exp,
  beta_sigma_out,
  n = 1000,
  p = 1,
  q = 1 / 3,
  ridge_lambda = 0.0,
  plot = TRUE
) {
    # --- 1. 围绕 0 的初始化 ---
    init_alpha_list <- c(0, 0.05, -0.05, 0.1, -0.1, 0.2, -0.2)
    init_d1_list <- rep(0, length(init_alpha_list))

    # --- 2. Lambda 自动生成 (修复版) ---
    if (is.null(lambda_seq)) {
        # 获取平均标准误 (Sigma)，而不是方差
        sigmas <- sapply(beta_sigma_out, function(x) sqrt(x[1, 1]))
        mean_sigma <- mean(sigmas)

        # 估算最大残差 (假设 Alpha=0)
        resid_guess <- abs(beta_hat_out[, 1])
        max_resid <- max(resid_guess)

        # 新的计算公式:
        # 我们希望: max_lambda * mean_sigma ≈ max_resid
        # 所以: max_lambda ≈ max_resid / mean_sigma
        max_lambda <- max_resid / mean_sigma

        # 生成序列:
        # 现在的 max_lambda 大约是 50-100 这个量级，而不是之前的 2000
        # 我们生成从 0.01 到 max_lambda 的序列
        lambda_seq <- exp(seq(log(0.05), log(max_lambda * 1.2), length.out = 50))
        lambda_seq <- sort(lambda_seq)
    }

    # --- 3. 调用 C++ ---
    if (!exists("tune_cml_lasso_cpp")) stop("C++ function not found.")

    results_df <- tune_cml_lasso_cpp(
        lambda_seq = lambda_seq,
        beta_hat_exp = as.matrix(beta_hat_exp),
        beta_hat_out = as.matrix(beta_hat_out),
        beta_sigma_exp = beta_sigma_exp,
        beta_sigma_out = beta_sigma_out,
        init_alpha_list = init_alpha_list,
        init_d1_list = init_d1_list,
        n = n, p = p, q = q,
        ridge_lambda = ridge_lambda
    )

    # --- 4. 统计量与 BMA ---
    results_df$variance <- results_df$std_error^2

    valid_mask <- !is.na(results_df$variance) &
        is.finite(results_df$bic) &
        results_df$n_valid_child > 0

    if (!any(valid_mask)) {
        warning("No valid model found.")
        return(list(results_with_weights = results_df))
    }

    vr <- results_df[valid_mask, ]
    min_bic <- min(vr$bic)
    weights <- exp(-0.5 * (vr$bic - min_bic))
    weights <- weights / sum(weights)

    alpha_bma <- sum(weights * vr$alpha_hat)
    within_var <- sum(weights * vr$variance)
    between_var <- sum(weights * (vr$alpha_hat - alpha_bma)^2)
    se_bma <- sqrt(within_var + between_var)

    # --- 5. 绘图 ---
    plot_objects <- list()
    if (plot) {
        require(ggplot2)
        require(dplyr)
        require(tidyr)
        df_plot <- results_df %>% dplyr::filter(!is.na(alpha_hat))

        if (nrow(df_plot) > 0) {
            best_row <- results_df[which.min(results_df$bic), ]
            best_lam <- best_row$lambda

            # Trace Plot
            df_long <- df_plot %>%
                dplyr::select(lambda, alpha_hat, d1_hat, std_error, std_error_d1) %>%
                tidyr::pivot_longer(cols = c("alpha_hat", "d1_hat"), names_to = "Parameter", values_to = "Estimate") %>%
                dplyr::mutate(
                    SE = ifelse(Parameter == "alpha_hat", std_error, std_error_d1),
                    Parameter = factor(Parameter, labels = c("Alpha (Child)", "d1 (Father)"))
                )

            p1 <- ggplot(df_long, aes(x = log(lambda), y = Estimate, color = Parameter)) +
                geom_ribbon(aes(ymin = Estimate - 1.96 * SE, ymax = Estimate + 1.96 * SE, fill = Parameter),
                    alpha = 0.2, color = NA
                ) +
                geom_line(size = 1) +
                geom_vline(xintercept = log(best_lam), linetype = "dashed", color = "red") +
                labs(title = "Lasso Solution Path (Scale Corrected)", x = "Log(Lambda)", y = "Estimate") +
                theme_minimal() +
                theme(legend.position = "none")

            print(p1)
        }
    }

    list(
        alpha_bma = alpha_bma,
        se_bma = se_bma,
        results_with_weights = results_df
    )
}
cml_family_CF_tlc <- function(
  k_seq = NULL,
  beta_hat_exp,
  beta_hat_out,
  beta_sigma_exp,
  beta_sigma_out,
  n = 1000,
  plot = TRUE
) {
    J <- nrow(beta_hat_exp)

    # 1. 初始化
    # 简单的 IVW 估计作为起点
    w_ivw <- 1 / sapply(beta_sigma_out, function(x) x[1, 1])
    fit_ivw <- lm(beta_hat_out[, 1] ~ 0 + beta_hat_exp[, 1], weights = w_ivw)
    init_alpha <- coef(fit_ivw)[1]
    init_d1 <- 0

    # 2. 生成 K 序列
    if (is.null(k_seq)) {
        # 尝试剔除 0 到 50% 的 SNP
        k_seq <- 0:floor(J * 0.5)
    }

    # 3. 调用 C++
    if (!exists("tune_cml_tlc_cf_cpp")) stop("C++ function 'tune_cml_tlc_cf_cpp' not found.")

    results_df <- tune_cml_tlc_cf_cpp(
        beta_hat_exp = as.matrix(beta_hat_exp),
        beta_hat_out = as.matrix(beta_hat_out),
        beta_sigma_exp = beta_sigma_exp,
        beta_sigma_out = beta_sigma_out,
        k_seq = k_seq,
        init_alpha = c(init_alpha), # 传入向量
        init_d1 = c(init_d1),
        n = n
    )

    # 4. 选择最佳模型 (Min BIC)
    valid_res <- results_df[is.finite(results_df$bic) & !is.na(results_df$std_error), ]

    if (nrow(valid_res) == 0) {
        warning("No valid model found.")
        return(NULL)
    }

    best_idx <- which.min(valid_res$bic)
    best_res <- valid_res[best_idx, ]

    # 5. 绘图
    if (plot) {
        require(ggplot2)
        require(patchwork)

        p1 <- ggplot(valid_res, aes(x = K, y = bic)) +
            geom_line() +
            geom_point() +
            geom_vline(xintercept = best_res$K, color = "red", linetype = "dashed") +
            labs(title = "Model Selection (BIC)", x = "Number of Invalid SNPs (K)", y = "BIC") +
            theme_minimal()

        p2 <- ggplot(valid_res, aes(x = K, y = alpha_hat)) +
            geom_errorbar(aes(ymin = alpha_hat - 1.96 * std_error, ymax = alpha_hat + 1.96 * std_error), width = 0.2, alpha = 0.5) +
            geom_line(color = "blue") +
            geom_point(color = "blue") +
            geom_vline(xintercept = best_res$K, color = "red", linetype = "dashed") +
            labs(title = "Alpha Estimate Trace", x = "K", y = "Alpha") +
            theme_minimal()

        print(p1 + p2)
    }

    return(list(
        best_model = best_res,
        full_results = results_df
    ))
}

if (FALSE) {
    data <- generate_mr_trio_data_matrix_ultra(
        n = 40000, seed = NULL,
        beta_os_to_oe_exp = c(rep(0.05, 30)),
        beta_fs_to_oe_exp = c(rep(0.02, 30)),
        beta_ms_to_oe_exp = c(rep(0.01, 30)),
        sigma_confounding_exp = 0.1,
        sigma_correlation_exp = 0.1,
        h_beta_os_to_oe_exp = c(rep(0.05, 30)),
        h_beta_fs_to_oe_exp = c(rep(0.02, 30)),
        h_beta_ms_to_oe_exp = c(rep(0.01, 30)),
        beta_os_to_oe_out = c(
            rep(0.2, 10), rep(0, 3),
            rep(0, 17)
        ),
        beta_fs_to_oe_out = c(
            rep(0, 10), rep(0, 5),
            rep(0, 2)
        ),
        beta_ms_to_oe_out = c(
            rep(0, 3), rep(0, 5),
            rep(0, 2)
        ),
        sigma_confounding_out = 0.1,
        sigma_correlation_out = 0.1,
        beta_exp_to_out = 0,
        sigma_lon_sq = 1,
        sigma_psi_sq = 1,
        assortative_mating_strength = 0,
        am_cross_trait = TRUE,
        am_cross_direction = c("Fexp_Mout", "Fout_Mexp")[1]
    )

    cor(
        data$data_exp$data$father_expose,
        data$data_exp$data$mother_outcome
    )
    cor(
        data$data_exp$data$father_outcome,
        data$data_exp$data$mother_expose
    )


    data_exp <- fgwas_for_trio_data(data$data_exp$data,
        predicted_outcome = "expose", sum_parents = FALSE
    )
    data_out <- fgwas_for_trio_data(data$data_out$data,
        predicted_outcome = "outcome", sum_parents = FALSE
    )
    beta_hat_exp <- data_exp$beta_hat
    beta_hat_out <- data_out$beta_hat
    beta_sigma_exp <- data_exp$beta_sigma
    beta_sigma_out <- data_out$beta_sigma
    test_6 <- cml_family_CF_tlc(
        k_seq = NULL,
        beta_hat_exp, beta_hat_out, beta_sigma_exp,
        beta_sigma_out, n = 40000
    )
    test_6$alpha_bma

    test_5 <- cml_smart_fusion(
        a_values = 1:30,
        b_values = 0:30,
        beta_hat_exp, beta_hat_out, beta_sigma_exp,
        beta_sigma_out, n = 40000, p = 1, q = 1 / 3
    )
    test_5$alpha
    test_5$se
    lambda_zoom <- seq(1, 2000, length.out = 50)

    # 2. 重新运行模型
    test_zoom <- cml_family_CF_native_ridge_lasso(
        lambda_seq = NULL, # 使用手动聚焦的序列
        beta_hat_exp = beta_hat_exp,
        beta_hat_out = beta_hat_out,
        beta_sigma_exp = beta_sigma_exp,
        beta_sigma_out = beta_sigma_out,
        n = 40000,
        p = 1,
        q = 1 / 3,
        plot = TRUE # 记得开启绘图，这次图会很好看
    )

    round(test_zoom$results_with_weights, 3)

    plot_dist(beta_hat_out[, 2])
    plot_dist(beta_hat_out[, 3])
    plot_box(beta_hat_out[, 2])
    plot_box(beta_hat_out[, 3])


    plot_box(beta_hat_out[, 2] - test_4$d1_bma * beta_hat_exp[, 1])
    plot_box(beta_hat_out[, 3] - test_4$d2_bma * beta_hat_exp[, 1])
}
