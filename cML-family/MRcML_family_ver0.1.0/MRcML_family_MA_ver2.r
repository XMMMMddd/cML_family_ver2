# 载入编译后的 C++ 函数
Rcpp::sourceCpp("cML-family/cML-family-new/MRcML_family_MA_ver2.cpp")

# ---------------------------------------------------------------
# 辅助函数：将 List of Matrices 转换为 适合 Rcpp Field 的结构
# 在 RcppArmadillo 中，R 的 List(matrix, matrix) 自动映射为 field<mat>
# 只要保证 list 里全是 matrix 即可
# ---------------------------------------------------------------

cml_family_new_fast <- function(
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
    # 调用带 Majority Voting 的 C++ 函数
    results_df <- tune_cml_grid_majority_cpp(
        a_vals = a_values,
        b_vals = b_values,
        beta_hat_exp = as.matrix(beta_hat_exp),
        beta_hat_out = as.matrix(beta_hat_out),
        beta_sigma_exp = beta_sigma_exp,
        beta_sigma_out = beta_sigma_out,
        n = n, p = p, q = q,
        n_runs = 5, # 内部迭代5次
        majority_frac = 0.8 # 多数票门槛
    )

    # 后续 BIC 加权逻辑（向量化极速版）
    results_df$variance <- results_df$std_error^2

    # 计算 p-value，处理 NA
    results_df$p_value <- NA
    valid_idx <- which(is.finite(results_df$alpha_hat) & is.finite(results_df$std_error) & results_df$std_error > 0)
    if (length(valid_idx) > 0) {
        z <- abs(results_df$alpha_hat[valid_idx] / results_df$std_error[valid_idx])
        results_df$p_value[valid_idx] <- 2 * pnorm(z, lower.tail = FALSE)
    }

    # BIC 加权 (BMA)
    valid_mask <- !is.na(results_df$variance) &
        is.finite(results_df$variance) &
        !is.na(results_df$bic) &
        is.finite(results_df$bic)

    if (!any(valid_mask)) {
        return(list(alpha_bma = NA, se_bma = NA, results_with_weights = results_df))
    }

    vr <- results_df[valid_mask, ]
    min_bic <- min(vr$bic)
    delta_bic <- vr$bic - min_bic
    weights <- exp(-0.5 * delta_bic)
    weights <- weights / sum(weights)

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

# ---------------------------------------------------------------
# 高速 DP/Bootstrap 函数
# ---------------------------------------------------------------
MRcML_family_dp_fast <- function(
  a_values,
  b_values,
  beta_hat_exp,
  beta_hat_out,
  beta_sigma_exp,
  beta_sigma_out,
  T = 100,
  n = 1000,
  p = 1,
  q = 1 / 3
) {
    n_snps <- nrow(beta_hat_exp)

    # 1. 原始数据全量估计
    main_res <- cml_family_new_fast(a_values, b_values, beta_hat_exp, beta_hat_out, beta_sigma_exp, beta_sigma_out, n, p, q)
    alpha_ma <- main_res$alpha_bma
    se_ma <- main_res$se_bma
    bic_list <- main_res$results_with_weights
    # 2. Bootstrap / DP 循环
    # 由于内部已经是 C++ 极速版，这里直接用 R 循环也不会太慢
    # 如果想更快，可以用 parallel::mclapply

    theta_list <- numeric(T)
    theta_se_list <- numeric(T)

    # 预生成随机索引矩阵，避免循环内 sample 开销
    idx_mat <- matrix(sample.int(n_snps, n_snps * T, replace = TRUE), nrow = T)

    for (i in 1:T) {
        sel <- idx_mat[i, ]

        # Subset list overhead in R is unavoidable but small relative to calc
        # 关键优化：不需要在循环内重新 check 数据类型
        res <- cml_family_new_fast(
            a_values, b_values,
            beta_hat_exp[sel, , drop = FALSE],
            beta_hat_out[sel, , drop = FALSE],
            beta_sigma_exp[sel],
            beta_sigma_out[sel],
            n, p, q
        )

        theta_list[i] <- res$alpha_bma
        theta_se_list[i] <- res$se_bma
    }

    # 3. 结果整合 (逻辑保持不变)
    valid <- is.finite(theta_list)
    theta_list <- theta_list[valid]
    theta_se_list <- theta_se_list[valid]

    theta_var <- var(theta_list)
    theta_sd <- sqrt(theta_var)
    mean_se <- mean(theta_se_list)

    # Z-test logic
    z_num <- mean_se - theta_sd
    z_den <- sqrt(var(theta_se_list) + 2 / (length(theta_list) - 1) * theta_var^2) # 近似公式
    z_score <- abs(z_num / z_den)
    z_p <- pnorm(z_score, lower.tail = FALSE)

    se_final <- NA
    if (!is.na(se_ma) && !is.na(theta_sd)) {
        if (se_ma > theta_sd) {
            se_final <- if (z_p < 0.05) max(se_ma, theta_sd) else se_ma
        } else {
            se_final <- theta_sd
        }
    }

    p_final <- 2 * pnorm(abs(alpha_ma / se_final), lower.tail = FALSE)

    # data.frame(
    #   theta_list = theta_list,
    #   alpha_bma = alpha_ma,
    #   se_bma = se_final,
    #   p_value = p_final,
    #   bic_list = bic_list
    # )
    data.frame(
        alpha_bma = alpha_ma,
        se_bma = se_final,
        p_value = p_final
    )
}
MRcML_family_dp_fast_core <- function(
  a_values,
  b_values,
  beta_hat_exp,
  beta_hat_out,
  beta_sigma_exp,
  beta_sigma_out,
  T = 100,
  n = 1000,
  p = 1,
  q = 1 / 3
) {
    n_snps <- nrow(beta_hat_exp)

    # 1. 原始数据全量估计
    main_res <- cml_family_new_fast(a_values, b_values, beta_hat_exp, beta_hat_out, beta_sigma_exp, beta_sigma_out, n, p, q)
    alpha_ma <- main_res$alpha_bma
    se_ma <- main_res$se_bma
    bic_list <- main_res$results_with_weights
    # 2. Bootstrap / DP 循环
    # 由于内部已经是 C++ 极速版，这里直接用 R 循环也不会太慢
    # 如果想更快，可以用 parallel::mclapply

    theta_list <- numeric(T)
    theta_se_list <- numeric(T)

    # 预生成随机索引矩阵，避免循环内 sample 开销
    idx_mat <- matrix(sample.int(n_snps, n_snps * T, replace = TRUE), nrow = T)

    for (i in 1:T) {
        sel <- idx_mat[i, ]

        # Subset list overhead in R is unavoidable but small relative to calc
        # 关键优化：不需要在循环内重新 check 数据类型
        res <- cml_family_new_fast(
            a_values, b_values,
            beta_hat_exp[sel, , drop = FALSE],
            beta_hat_out[sel, , drop = FALSE],
            beta_sigma_exp[sel],
            beta_sigma_out[sel],
            n, p, q
        )

        theta_list[i] <- res$alpha_bma
        theta_se_list[i] <- res$se_bma
    }

    # 3. 结果整合 (逻辑保持不变)
    valid <- is.finite(theta_list)
    theta_list <- theta_list[valid]
    theta_se_list <- theta_se_list[valid]

    theta_var <- var(theta_list)
    theta_sd <- sqrt(theta_var)
    mean_se <- mean(theta_se_list)

    # Z-test logic
    z_num <- mean_se - theta_sd
    z_den <- sqrt(var(theta_se_list) + 2 / (length(theta_list) - 1) * theta_var^2) # 近似公式
    z_score <- abs(z_num / z_den)
    z_p <- pnorm(z_score, lower.tail = FALSE)

    se_final <- NA
    if (!is.na(se_ma) && !is.na(theta_sd)) {
        if (se_ma > theta_sd) {
            se_final <- if (z_p < 0.05) max(se_ma, theta_sd) else se_ma
        } else {
            se_final <- theta_sd
        }
    }

    p_final <- 2 * pnorm(abs(alpha_ma / se_final), lower.tail = FALSE)
    results <- c(list(
        alpha_bma = alpha_ma,
        se_bma = se_final,
        p_value = p_final
    ), list(theta_list = theta_list, bic_list = bic_list))
    return(results)
}
MRcML_family_dp_ver2 <- function(
  a_values,
  b_values,
  beta_hat_exp,
  beta_hat_out,
  beta_sigma_exp,
  beta_sigma_out,
  T = 100,
  n = 1000,
  p = 1,
  q = 1 / 3
) {
    core_res <- MRcML_family_dp_fast_core(
        a_values = a_values,
        b_values = b_values,
        beta_hat_exp = beta_hat_exp,
        beta_hat_out = beta_hat_out,
        beta_sigma_exp = beta_sigma_exp,
        beta_sigma_out = beta_sigma_out,
        T = T,
        n = n,
        p = p,
        q = q
    )

    # --- 颜色 & 主题设置 (和你原来保持一致) ---
    col_primary <- "#4061a0"
    col_secondary <- "#77bbdd"
    col_accent <- "#eeb8c4"
    col_danger <- "#d0574e"
    col_shade <- "#b3cde3"

    theme_pub <- ggplot2::theme_minimal(base_size = 13) +
        ggplot2::theme(
            panel.grid.minor = ggplot2::element_blank(),
            plot.title       = ggplot2::element_text(face = "bold"),
            axis.title       = ggplot2::element_text(face = "bold")
        )

    ########## 图1: theta_list 的分布 ##########
    x <- core_res$theta_list
    x <- x[is.finite(x)]
    mu <- mean(x)
    med <- stats::median(x)
    s <- stats::sd(x)
    qs <- stats::quantile(x, c(0.025, 0.975), na.rm = TRUE)

    dens <- stats::density(x, adjust = 1.0, n = 2048)
    df_dens <- data.frame(x = dens$x, y = dens$y)
    df_hist <- data.frame(x = x)
    df_shade <- df_dens[df_dens$x >= qs[1] & df_dens$x <= qs[2], , drop = FALSE]

    y_mu <- approx(df_dens$x, df_dens$y, xout = mu)$y
    y_med <- approx(df_dens$x, df_dens$y, xout = med)$y

    plot_density <- ggplot2::ggplot(df_hist, ggplot2::aes(x)) +
        ggplot2::geom_histogram(
            ggplot2::aes(y = ggplot2::after_stat(density)),
            bins = 40,
            fill = col_secondary,
            alpha = 0.35,
            color = NA
        ) +
        ggplot2::geom_area(
            data = df_shade,
            ggplot2::aes(x, y),
            alpha = 0.25,
            fill = col_shade
        ) +
        ggplot2::geom_line(
            data = df_dens,
            ggplot2::aes(x, y),
            linewidth = 1.1,
            color = col_primary
        ) +
        ggplot2::geom_rug(alpha = 0.35, sides = "b") +
        ggplot2::geom_vline(
            xintercept = mu,
            linewidth = 0.8,
            linetype = "solid",
            color = col_danger
        ) +
        ggplot2::geom_vline(
            xintercept = med,
            linewidth = 0.8,
            linetype = "dashed",
            color = "#6a4c93"
        ) +
        ggplot2::labs(
            title = "MRcML-family-MA-DP — Sampling Distribution",
            subtitle = sprintf(
                "T = %d, mean = %.3f, median = %.3f, sd = %.3f; 95%% sample interval [%.3f, %.3f]",
                length(x), mu, med, s, qs[1], qs[2]
            ),
            x = NULL,
            y = "Density"
        ) +
        theme_pub +
        ggplot2::annotate(
            "label",
            x = mu,
            y = y_mu * 0.85,
            label = sprintf("Mean = %.3f", mu),
            size = 3.5,
            alpha = 0.9
        ) +
        ggplot2::annotate(
            "label",
            x = med,
            y = y_med * 1.15,
            label = sprintf("Median = %.3f", med),
            size = 3.5,
            alpha = 0.9
        )

    ########## 图2: BIC landscape over (a,b) ##########
    a_tbl <- core_res$bic_list
    # 只保留我们需要的列
    abic_all <- data.frame(
        a   = as.integer(a_tbl$a),
        b   = as.integer(a_tbl$b),
        bic = a_tbl$bic
    )

    # 有效 (a,b) 点
    abic_obs <- abic_all[is.finite(abic_all$bic), , drop = FALSE]

    if (nrow(abic_obs) == 0) {
        # 没有 BIC -> 给占位图
        plot_bic <- ggplot2::ggplot() +
            ggplot2::annotate(
                "text",
                x = 0, y = 0,
                label = "BIC 不可用 / 无非空BIC值",
                fontface = "bold",
                size = 5,
                colour = col_danger
            ) +
            ggplot2::theme_void() +
            ggplot2::labs(title = "BIC Landscape over (a, b)")
    } else {
        # 最优 (a,b)
        best_idx <- which.min(abic_obs$bic)
        best <- abic_obs[best_idx, , drop = FALSE]

        a_vals_full <- sort(unique(abic_all$a))
        b_vals_full <- sort(unique(abic_all$b))

        # 构建完整网格 (a,b)，并 merge BIC
        full_grid <- merge(
            expand.grid(a = a_vals_full, b = b_vals_full),
            abic_all,
            by = c("a", "b"),
            all.x = TRUE,
            sort = FALSE
        )

        mid_bic <- stats::median(abic_obs$bic, na.rm = TRUE)

        best_label <- sprintf(
            "min BIC'(%d, %d) = %.3f",
            best$a, best$b, best$bic
        )

        choose_breaks_smart <- function(uvals, max_n = 10L) {
            if (length(uvals) <= max_n) {
                uvals
            } else {
                step <- ceiling(length(uvals) / max_n)
                uvals[seq(1, length(uvals), by = step)]
            }
        }

        bx <- choose_breaks_smart(a_vals_full, max_n = 10L)
        by <- choose_breaks_smart(b_vals_full, max_n = 10L)

        axis_len <- max(length(a_vals_full), length(b_vals_full))
        txt_sz <- if (axis_len > 20) {
            6
        } else if (axis_len > 10) {
            7
        } else {
            10
        }

        plot_bic <- ggplot2::ggplot() +
            # 背景格：即使 bic == NA 也画浅格
            ggplot2::geom_tile(
                data = full_grid,
                ggplot2::aes(x = a, y = b),
                fill = "white",
                alpha = 0.4,
                color = "grey90"
            ) +
            # 有 BIC 的格子上色
            ggplot2::geom_tile(
                data = abic_obs,
                ggplot2::aes(x = a, y = b, fill = bic),
                color = "grey90"
            ) +
            ggplot2::scale_fill_gradient2(
                name = "BIC' (lower is better)",
                low = col_primary,
                mid = col_secondary,
                high = col_accent,
                midpoint = mid_bic,
                guide = "colorbar"
            ) +
            ggplot2::geom_point(
                data = best,
                ggplot2::aes(x = a, y = b),
                size = 3.2,
                shape = 21,
                fill = col_danger,
                color = "black"
            ) +
            ggplot2::geom_text(
                data = best,
                ggplot2::aes(x = a, y = b, label = best_label),
                vjust = -1,
                fontface = 2,
                size = 3.5
            ) +
            ggplot2::scale_x_continuous(breaks = bx) +
            ggplot2::scale_y_continuous(breaks = by) +
            ggplot2::coord_fixed() +
            ggplot2::labs(
                title = "BIC Landscape over (a, b)",
                x     = "a",
                y     = "b"
            ) +
            theme_pub +
            ggplot2::theme(
                legend.position = "right",
                axis.text.x = ggplot2::element_text(
                    angle = 0,
                    hjust = 0.5,
                    vjust = 0.5,
                    size  = txt_sz
                ),
                axis.text.y = ggplot2::element_text(size = txt_sz)
            )
    }

    # ---- 返回结构 ----
    result_df <- data.frame(
        alpha_bma = core_res$alpha_bma,
        se_bma    = core_res$se_bma,
        p_value   = core_res$p_value
    )

    list(
        results      = result_df,
        theta_list   = core_res$theta_list,
        plot_density = plot_density,
        plot_bic     = plot_bic
    )
}
