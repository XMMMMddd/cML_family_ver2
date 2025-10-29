Rcpp::sourceCpp("cML-family/cML-family-new/alpha_variance.cpp")
Rcpp::sourceCpp("cML-family/cML-family-new/MRcML_family_MA.cpp")

############################################################
## 1. 小工具 / 复用部件
############################################################

# 为了稳健：优先调用 C++ 版本的方差计算，如果不可用就 fallback 到 R 版本
.get_alpha_var_results <- function(alpha_hat,
                                   beta_hat_out, beta_hat_exp,
                                   beta_sigma_out, beta_sigma_exp,
                                   S_f, S_t) {
  out <- tryCatch(
  {
    calculate_alpha_variance_internal_two_cpp(
      alpha_hat = alpha_hat,
      beta_hat_out = beta_hat_out,
      beta_hat_exp = beta_hat_exp,
      beta_sigma_out = beta_sigma_out,
      beta_sigma_exp = beta_sigma_exp,
      S_f = S_f,
      S_t = S_t
    )
  },
    error = function(e) {
      calculate_alpha_variance_internal_two(
        alpha_hat = alpha_hat,
        beta_hat_out = beta_hat_out,
        beta_hat_exp = beta_hat_exp,
        beta_sigma_out = beta_sigma_out,
        beta_sigma_exp = beta_sigma_exp,
        S_f = S_f,
        S_t = S_t
      )
    }
  )
  out
}

# 计算 (a,b) 网格下的所有估计，带多数投票控制 (controller)
# 这个是 tune_cml_family_ab_forloop_robust 的高效重写版
tune_cml_family_grid_fast <- function(
  a_values,
  b_values,
  beta_hat_exp,
  beta_hat_out,
  beta_sigma_exp,
  beta_sigma_out,
  n = 1000,
  p = 1,
  q = 1 / 3,
  inv_beta_sigma_exp_precomp = NULL,  # 允许外部传入，避免重复求逆
  controller = cml_majority_controller_ag,
  controller_args = list(
    n_runs = 5,
    alpha_inits = NULL,
    max_iter = 100,
    tol = 1e-6,
    alpha_tol = NULL,
    gamma_tol = NULL,
    majority_frac = 0.8,
    verbose = FALSE
  )
) {

  # 只算一次 inv_beta_sigma_exp，后续循环一直复用
  inv_beta_sigma_exp <- if (is.null(inv_beta_sigma_exp_precomp)) {
    lapply(beta_sigma_exp, solve)
  } else {
    inv_beta_sigma_exp_precomp
  }

  na <- length(a_values)
  nb <- length(b_values)
  n_pairs <- na * nb

  results_list <- vector("list", n_pairs)
  idx <- 1L

  for (ia in seq_len(na)) {
    a_cur <- a_values[ia]
    for (ib in seq_len(nb)) {
      b_cur <- b_values[ib]

      # --- 1) 多起点 + 多数投票控制，得到 (alpha, gamma, S_f, S_t)
      est_results <- tryCatch(
        do.call(
          controller,
          c(list(
            beta_hat_exp = beta_hat_exp,
            beta_hat_out = beta_hat_out,
            inv_beta_sigma_exp = inv_beta_sigma_exp,
            beta_sigma_out = beta_sigma_out,
            a = a_cur,
            b = b_cur
          ), controller_args)
        ),
        error = function(e) NULL
      )

      # 如果控制器失败或没收敛，直接给 NA 行
      if (is.null(est_results) || !is.list(est_results)) {
        results_list[[idx]] <- data.frame(
          a = a_cur,
          b = b_cur,
          alpha_hat = NA_real_,
          variance = NA_real_,
          std_error = NA_real_,
          p_value = NA_real_,
          bic = NA_real_
        )
        idx <- idx + 1L
        next
      }

      # --- 2) 方差 / SE 估计
      var_results <- tryCatch(
        .get_alpha_var_results(
          alpha_hat = est_results$alpha,
          beta_hat_out = beta_hat_out,
          beta_hat_exp = beta_hat_exp,
          beta_sigma_out = beta_sigma_out,
          beta_sigma_exp = beta_sigma_exp,
          S_f = est_results$S_f,
          S_t = est_results$S_t
        ),
        error = function(e) list(variance = NA_real_, std_error = NA_real_)
      )

      alpha_hat_val <- suppressWarnings(as.numeric(est_results$alpha[1]))
      se_hat_val <- suppressWarnings(as.numeric(var_results$std_error[1]))
      if (!is.finite(alpha_hat_val)) alpha_hat_val <- NA_real_
      if (!is.finite(se_hat_val))    se_hat_val <- NA_real_

      p_val <- if (is.finite(alpha_hat_val) &&
        is.finite(se_hat_val) &&
        se_hat_val > 0) {
        2 * pnorm(abs(alpha_hat_val / se_hat_val), lower.tail = FALSE)
      } else {
        NA_real_
      }

      # --- 3) BIC 计算
      bic_val <- tryCatch(
        calculate_bic(
          alpha_hat = est_results$alpha,
          gamma_hat = est_results$gamma,
          beta_hat_out = beta_hat_out,
          beta_hat_exp = beta_hat_exp,
          inv_beta_sigma_exp = inv_beta_sigma_exp,
          beta_sigma_out = beta_sigma_out,
          S_f = est_results$S_f,
          S_t = est_results$S_t,
          n = n,
          p = p,
          q = q
        ),
        error = function(e) NA_real_
      )

      # --- 4) 存结果
      results_list[[idx]] <- data.frame(
        a = a_cur,
        b = b_cur,
        alpha_hat = alpha_hat_val,
        variance = suppressWarnings(as.numeric(var_results$variance[1])),
        std_error = se_hat_val,
        p_value = p_val,
        bic = bic_val
      )

      idx <- idx + 1L
    }
  }

  results_df <- do.call(rbind, results_list)
  rownames(results_df) <- NULL
  results_df
}


# 计算 BIC 加权 (BMA)：保持你的原函数逻辑，但它本来就不依赖 tidyverse
# 返回:
#   alpha_bma
#   se_bma
#   results_with_weights (原 df + weight 列)
calculate_bic_weighted_estimates_fast <- function(results_df) {
  stopifnot(is.data.frame(results_df))

  valid_mask <- with(results_df,
                     !is.na(variance) &
                       is.finite(variance) &
                       !is.na(bic) &
                       is.finite(bic) &
                       !is.na(alpha_hat) &
                       is.finite(alpha_hat)
  )

  # 拷贝并加 weight 列以便可视化
  results_with_weights <- results_df
  results_with_weights$weight <- NA_real_

  if (!any(valid_mask)) {
    warning("No rows have non-NA variance/bic/alpha_hat. Returning NA for BMA.")
    return(list(
      alpha_bma = NA_real_,
      se_bma = NA_real_,
      results_with_weights = results_with_weights
    ))
  }

  vr <- results_df[valid_mask, , drop = FALSE]

  min_bic <- min(vr$bic)
  delta_bic <- vr$bic - min_bic
  exp_term <- exp(-0.5 * delta_bic)

  denom <- sum(exp_term)
  if (!is.finite(denom) || denom <= 0) {
    warning("Numerical issue computing BIC weights.")
    return(list(
      alpha_bma = NA_real_,
      se_bma = NA_real_,
      results_with_weights = results_with_weights
    ))
  }

  weights <- exp_term / denom
  results_with_weights$weight[valid_mask] <- weights

  alpha_bma <- sum(weights * vr$alpha_hat)

  within_model_var <- sum(weights * vr$variance)
  between_model_var <- sum(weights * (vr$alpha_hat - alpha_bma)^2)

  total_var <- within_model_var + between_model_var
  if (!is.finite(total_var) || total_var < 0) total_var <- NA_real_

  se_bma <- if (is.na(total_var)) NA_real_ else sqrt(total_var)

  list(
    alpha_bma = alpha_bma,
    se_bma = se_bma,
    results_with_weights = results_with_weights
  )
}


############################################################
## 2. cml_family_new()  高速 & 轻依赖版
############################################################
# 这个函数现在：
# - 负责一次性算 inv_beta_sigma_exp
# - 调 grid (a,b) 拟合
# - 做 BIC-BMA 加权
# - 返回和你之前一样风格的列表：
#     $alpha_bma
#     $se_bma
#     $results_with_weights  (含 a,b,bic,weight ...)
#
cml_family_new <- function(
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
  # 1) 预先计算 inv_beta_sigma_exp，只做一次
  inv_beta_sigma_exp <- lapply(beta_sigma_exp, solve)

  # 2) 在 (a,b) 网格上运行多数投票+拟合
  grid_fit <- tune_cml_family_grid_fast(
    a_values = a_values,
    b_values = b_values,
    beta_hat_exp = beta_hat_exp,
    beta_hat_out = beta_hat_out,
    beta_sigma_exp = beta_sigma_exp,
    beta_sigma_out = beta_sigma_out,
    n = n,
    p = p,
    q = q,
    inv_beta_sigma_exp_precomp = inv_beta_sigma_exp
  )

  # 3) BIC-BMA 加权，得到 alpha_bma / se_bma
  bic_weighted <- calculate_bic_weighted_estimates_fast(grid_fit)

  # 返回和你之前一样的结构
  bic_weighted
}


############################################################
## 3. Bootstrap / DP 核心
############################################################
# 这个核心函数做所有数值工作，但不画图。
# 它会被 MRcML_family_dp() 和 MRcML_family_dp_ver2() 复用。
#
MRcML_family_dp_core <- function(
  a_values,
  b_values,
  beta_hat_exp,
  beta_hat_out,
  beta_sigma_exp,
  beta_sigma_out,
  T = 100,   # bootstrap / DP 次数
  n = 1000,
  p = 1,
  q = 1 / 3
) {
  n_snps <- nrow(beta_hat_exp)

  # 如果用户没传 grid，就用默认 (和你原本写死的一样)
  if (missing(a_values) || is.null(a_values)) {
    a_values <- seq_len(n_snps)
  }
  if (missing(b_values) || is.null(b_values)) {
    b_values <- 0:n_snps
  }

  # ---- 1. 全数据拟合（主估计）----
  alpha_full <- cml_family_new(
    a_values = a_values,
    b_values = b_values,
    beta_hat_exp = beta_hat_exp,
    beta_hat_out = beta_hat_out,
    beta_sigma_exp = beta_sigma_exp,
    beta_sigma_out = beta_sigma_out,
    n = n,
    p = p,
    q = q
  )
  # alpha_full$alpha_bma, alpha_full$se_bma, alpha_full$results_with_weights

  # ---- 2. 构建 bootstrap 抽样索引矩阵 (T x n_snps) ----
  # 预先生成，减少循环里的 sample() 调用开销
  idx_mat <- matrix(
    sample.int(n_snps, T * n_snps, replace = TRUE),
    nrow = T,
    ncol = n_snps
  )

  theta_list <- numeric(T)
  theta_se_list <- numeric(T)

  # ---- 3. bootstrap / DP 重复拟合 ----
  for (i in seq_len(T)) {
    sel <- idx_mat[i,]

    # 对子样本重跑 cml_family_new
    sub_fit <- cml_family_new(
      a_values = a_values,
      b_values = b_values,
      beta_hat_exp = beta_hat_exp[sel, , drop = FALSE],
      beta_hat_out = beta_hat_out[sel, , drop = FALSE],
      beta_sigma_exp = beta_sigma_exp[sel],
      beta_sigma_out = beta_sigma_out[sel],
      n = n,
      p = p,
      q = q
    )

    theta_list[i] <- sub_fit$alpha_bma
    theta_se_list[i] <- sub_fit$se_bma
  }

  # ---- 4. DP 式不确定性整合逻辑 ----
  theta_var <- stats::var(theta_list)
  theta_sd <- sqrt(theta_var)
  mean_theta_se <- mean(theta_se_list)
  var_theta_se <- stats::var(theta_se_list)

  # z 检验: 看 bootstrap 方差和模型内部SE之间是否一致
  z_num <- mean_theta_se - theta_sd
  z_den <- sqrt(var_theta_se + 2 / (T - 1) * theta_var^2)
  z <- abs(z_num / z_den)
  z_p <- stats::pnorm(z, lower.tail = FALSE)

  alpha_hat_main <- alpha_full$alpha_bma
  se_main <- alpha_full$se_bma

  # 最终 alpha 是主估计的 alpha_bma
  alpha_final <- alpha_hat_main
  se_final <- NA_real_
  p_final <- NA_real_

  # case A / B 分支，沿用你原来的逻辑（但写得更明确）
  if (se_main > theta_sd) {
    # case A
    if (z_p < 0.05) {
      # 极端不可靠 -> NA
      se_final <- NA_real_
      p_final <- NA_real_
    } else {
      # 用主估计的 SE / p
      se_final <- se_main
      p_final <- 2 * stats::pnorm(abs(alpha_hat_main / se_main), lower.tail = FALSE)
    }
  } else {
    # case B
    if (z_p < 0.05) {
      # 用 bootstrap 方差
      se_final <- theta_sd
      p_final <- 2 * stats::pnorm(abs(alpha_hat_main / theta_sd), lower.tail = FALSE)
    } else {
      # 混合策略（保持你原始实现：SE 用 bootstrap SD，但 p 值用主 SE）
      se_final <- theta_sd
      p_final <- 2 * stats::pnorm(abs(alpha_hat_main / se_main), lower.tail = FALSE)
    }
  }

  list(
    alpha_final = alpha_final,
    se_final = se_final,
    p_final = p_final,
    theta_list = theta_list,
    theta_se_list = theta_se_list,
    alpha_full = alpha_full    # 包含 BIC landscape 用到的 results_with_weights
  )
}


############################################################
## 4. MRcML_family_dp() 轻量版 (无绘图依赖)
############################################################
# 这个版本只返回估计量，不画图，不加载 ggplot2 / tidyverse
MRcML_family_dp <- function(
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
  core_res <- MRcML_family_dp_core(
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

  data.frame(
    alpha_bma = core_res$alpha_final,
    se_bma = core_res$se_final,
    p_value = core_res$p_final
  )
}


############################################################
## 5. MRcML_family_dp_ver2() 带图版
############################################################
# 这个版本 = 上面的 core 结果 + 两张图：
#   1. theta_list 的分布 (直方图 + 核密度)
#   2. BIC landscape over (a,b)
#
# 除 ggplot2 外，不再依赖 dplyr / tibble / tidyr。
#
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
  core_res <- MRcML_family_dp_core(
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
      plot.title = ggplot2::element_text(face = "bold"),
      axis.title = ggplot2::element_text(face = "bold")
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
  a_tbl <- core_res$alpha_full$results_with_weights
  # 只保留我们需要的列
  abic_all <- data.frame(
    a = as.integer(a_tbl$a),
    b = as.integer(a_tbl$b),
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
        x = "a",
        y = "b"
      ) +
      theme_pub +
      ggplot2::theme(
        legend.position = "right",
        axis.text.x = ggplot2::element_text(
          angle = 0,
          hjust = 0.5,
          vjust = 0.5,
          size = txt_sz
        ),
        axis.text.y = ggplot2::element_text(size = txt_sz)
      )
  }

  # ---- 返回结构 ----
  result_df <- data.frame(
    alpha_bma = core_res$alpha_final,
    se_bma = core_res$se_final,
    p_value = core_res$p_final
  )

  list(
    results = result_df,
    theta_list = core_res$theta_list,
    plot_density = plot_density,
    plot_bic = plot_bic
  )
}