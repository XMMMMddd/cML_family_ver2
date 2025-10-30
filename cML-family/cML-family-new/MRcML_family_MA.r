# %% 载入要用到的包
# Rcpp::sourceCpp("cML-family/cML-family-new/run_cml_family_internal_rcpp.cpp")
Rcpp::sourceCpp("cML-family/cML-family-new/alpha_variance.cpp")
# Rcpp::sourceCpp("cML-family/cML-family-new/run_cml_family_internal_rcpp.cpp")
Rcpp::sourceCpp("cML-family/cML-family-new/MRcML_family_MA.cpp")
# %% 定义函数
inv_M_j <- function(M_j, beta_sigma) {
  beta_sigma_clean <- M_j %*% beta_sigma %*% M_j
  if (all(beta_sigma_clean == 0)) {
    return(matrix(0, ncol = 3, nrow = 3))
  }
  non_zero_rows <- rowSums(abs(beta_sigma_clean)) > 0
  non_zero_cols <- colSums(abs(beta_sigma_clean)) > 0
  indices_to_keep <- non_zero_rows & non_zero_cols
  beta_sigma_clean <- beta_sigma_clean[indices_to_keep, indices_to_keep]
  inv_results <- matrix(0, ncol = 3, nrow = 3)
  inv_results[indices_to_keep, indices_to_keep] <- solve(beta_sigma_clean)
  return(inv_beta_sigma = inv_results)
}

run_cml_family_internal <- function(
  beta_hat_exp, beta_hat_out,
  inv_beta_sigma_exp,
  beta_sigma_out, # 仍然需要原始矩阵来提取对角元和子矩阵
  a, b, alpha_init, max_iter, tol) {
  J <- nrow(beta_hat_exp)
  alpha_k <- alpha_init
  gamma_k <- beta_hat_exp

  for (k in 1:max_iter) {
    # --- Step 1 ---
    f_values <- numeric(J)
    t_values <- numeric(J)
    for (j in 1:J) {
      sigma_beta_o_sq <- beta_sigma_out[[j]][1, 1]
      f_values[j] <- (beta_hat_out[j, 1] -
        alpha_k * gamma_k[j, 1])^2 / sigma_beta_o_sq
      d_fm <- beta_hat_out[j, 2:3] - alpha_k * gamma_k[j, 2:3]
      sigma_beta_fm <- beta_sigma_out[[j]][2:3, 2:3]
      inv_sigma_beta_fm <- solve(sigma_beta_fm)
      t_values[j] <- as.numeric(t(d_fm) %*% inv_sigma_beta_fm %*% d_fm)
    }
    sf_indices <- order(f_values)
    st_indices <- order(t_values)
    S_f <- sf_indices[1:a]
    S_t <- st_indices[1:b]
    if (a == 0) {
      S_f <- NULL
    }
    if (b == 0) {
      S_t <- NULL
    }

    # --- Step 2 ---
    gamma_k_plus_1 <- matrix(0, nrow = J, ncol = 3)
    for (j in 1:J) {
      M_j <- diag(c(
        ifelse(j %in% S_f, 1, 0),
        ifelse(j %in% S_t, 1, 0),
        ifelse(j %in% S_t, 1, 0)
      ))
      inv_beta_sigma_out_j <- inv_M_j(M_j, beta_sigma_out[[j]])
      term1_inv <- inv_beta_sigma_exp[[j]] +
        (alpha_k^2) * inv_beta_sigma_out_j
      term1 <- solve(term1_inv)
      term2 <- (inv_beta_sigma_exp[[j]] %*% beta_hat_exp[j,]) +
        (alpha_k *
          (inv_beta_sigma_out_j
            %*% beta_hat_out[j,]))
      gamma_k_plus_1[j,] <- term1 %*% term2
    }

    # --- Step 3 ---
    numerator <- 0.0
    denominator <- 0.0
    for (j in 1:J) {
      M_j <- diag(c(
        ifelse(j %in% S_f, 1, 0),
        ifelse(j %in% S_t, 1, 0),
        ifelse(j %in% S_t, 1, 0)
      ))
      gamma_j <- gamma_k_plus_1[j,]
      inv_beta_simga_out_j <- inv_M_j(M_j, beta_sigma_out[[j]])
      term_middle <- inv_beta_simga_out_j
      numerator <- numerator + as.numeric(t(gamma_j) %*%
                                            term_middle %*%
                                            beta_hat_out[j,])
      denominator <- denominator + as.numeric(t(gamma_j) %*%
                                                term_middle %*%
                                                gamma_j)
    }

    if (denominator == 0) break
    alpha_k_plus_1 <- numerator / denominator

    if (abs(alpha_k_plus_1 - alpha_k) < tol) {
      alpha_k <- alpha_k_plus_1
      gamma_k <- gamma_k_plus_1
      break
    }
    alpha_k <- alpha_k_plus_1
    gamma_k <- gamma_k_plus_1
  }

  return(list(alpha = alpha_k, gamma = gamma_k, S_f = S_f, S_t = S_t))
}

run_cml_family <- function(
  beta_hat_exp,
  beta_hat_out, beta_sigma_exp, beta_sigma_out,
  a = 10, b = 10, alpha_init = 0.0,
  max_iter = 100, tol = 1e-6) {
  if (abs(a) + abs(b) == 0) {
    stop()
  }

  # 在这里进行一次性求逆
  inv_beta_sigma_exp <- lapply(beta_sigma_exp, solve)
  inv_beta_sigma_out <- lapply(beta_sigma_out, solve)

  # 调用内部函数进行计算
  run_cml_family_internal(
    beta_hat_exp = beta_hat_exp, beta_hat_out = beta_hat_out,
    inv_beta_sigma_exp = inv_beta_sigma_exp,
    inv_beta_sigma_out = inv_beta_sigma_out,
    beta_sigma_out = beta_sigma_out,
    a = a, b = b, alpha_init = alpha_init, max_iter = max_iter, tol = tol
  )
}

run_cml_family_rcpp <- function(beta_hat_exp,
                                beta_hat_out,
                                beta_sigma_exp, beta_sigma_out,
                                a = 10, b = 10, alpha_init = 0.0, max_iter = 100, tol = 1e-6) {
  if (a < 0 || b < 0 || (a == 0 && b == 0)) {
    stop("a 和 b 必须为非负整数, 且至少一个不为零。")
  }

  # 一次性求逆 (仅对 inv_beta_sigma_exp)
  inv_beta_sigma_exp <- lapply(beta_sigma_exp, solve)

  # 调用 Rcpp 内部函数
  # 注意：Rcpp 函数不需要 inv_beta_sigma_out，所以不传递它
  run_cml_family_internal_rcpp(
    beta_hat_exp = beta_hat_exp,
    beta_hat_out = beta_hat_out,
    inv_beta_sigma_exp = inv_beta_sigma_exp,
    beta_sigma_out = beta_sigma_out,
    a = a,
    b = b,
    alpha_init = alpha_init,
    max_iter = max_iter,
    tol = tol
  )
}

calculate_alpha_variance_internal <- function(
  alpha_hat, gamma_hat,
  beta_hat_out,
  beta_sigma_out, inv_beta_sigma_exp,
  S_f, S_t) {

  J <- nrow(gamma_hat)
  H_matrix <- matrix(0, ncol = 3 * J + 1, nrow = 3 * J + 1)

  # d2l/dalpha^2
  d2l_d_alpha2 <- 0
  for (j in 1:J) {
    M_j <- diag(c(
      ifelse(j %in% S_f, 1, 0),
      ifelse(j %in% S_t, 1, 0),
      ifelse(j %in% S_t, 1, 0)
    ))
    gamma_j <- gamma_hat[j,]
    term2 <- inv_M_j(M_j, beta_sigma_out[[j]])

    d2l_d_alpha2 <- d2l_d_alpha2 + as.numeric(t(gamma_j) %*% term2 %*% gamma_j)
  }
  H_matrix[1, 1] <- d2l_d_alpha2

  # 组装 Hessian 其余块
  for (j in 1:J) {
    gamma_j <- gamma_hat[j,]
    hat_beta_j <- beta_hat_out[j,]
    inv_s_gamma <- inv_beta_sigma_exp[[j]]

    M_j <- diag(c(
      ifelse(j %in% S_f, 1, 0),
      ifelse(j %in% S_t, 1, 0),
      ifelse(j %in% S_t, 1, 0)
    ))
    inv_beta_sigma_out_j <- inv_M_j(M_j, beta_sigma_out[[j]])

    H_gg <- inv_s_gamma + (alpha_hat^2) * inv_beta_sigma_out_j
    term_common <- inv_beta_sigma_out_j
    H_ga <- -term_common %*% hat_beta_j + 2 * alpha_hat * term_common %*% gamma_j

    idx <- (3 * j - 1):(3 * j + 1)
    H_matrix[idx, 1] <- H_ga
    H_matrix[1, idx] <- t(H_ga)
    H_matrix[idx, idx] <- H_gg
  }

  # --- 稳健增强：solve & 方差检查 ---
  information <- tryCatch(solve(H_matrix),
                          error = function(e) NULL)

  if (is.null(information)) {
    # Hessian 不可逆 → 返回 NA
    return(list(variance = NA_real_, std_error = NA_real_))
  }

  variance <- information[1, 1]

  # 若方差为负或非有限 → 返回 NA
  if (!is.finite(variance) || variance < 0) {
    return(list(variance = NA_real_, std_error = NA_real_))
  }

  std_error <- sqrt(variance)
  if (!is.finite(std_error)) {
    return(list(variance = NA_real_, std_error = NA_real_))
  }

  list(variance = variance, std_error = std_error)
}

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

calculate_alpha_variance <- function(
  alpha_hat, gamma_hat, beta_hat_out,
  beta_sigma_out, beta_sigma_exp, S_f, S_t) {
  inv_beta_sigma_exp <- lapply(beta_sigma_exp, solve)
  calculate_alpha_variance_internal(
    alpha_hat = alpha_hat, gamma_hat = gamma_hat,
    beta_hat_out = beta_hat_out, beta_sigma_out = beta_sigma_out,
    inv_beta_sigma_exp = inv_beta_sigma_exp,
    S_f = S_f, S_t = S_t
  )
}


calculate_bic <- function(
  alpha_hat, gamma_hat,
  beta_hat_out, beta_hat_exp,
  inv_beta_sigma_exp, # <--- 接收预计算的逆矩阵
  beta_sigma_out,
  S_f, S_t, n = 1000, p = 1, q = 1 / 3 * p) {
  J <- nrow(beta_hat_out)
  term1 <- 0
  term2 <- 0
  a <- length(S_f)
  b <- length(S_t)
  for (j in 1:J) {
    M_j <- diag(c(
      ifelse(j %in% S_f, 1, 0),
      ifelse(j %in% S_t, 1, 0), ifelse(j %in% S_t, 1, 0)
    ))
    inv_beta_sigma_out_j <- inv_M_j(M_j, beta_sigma_out[[j]])
    inv_beta_sigma_exp_j <- inv_beta_sigma_exp[[j]]
    term1 <- 1 / 2 * ((beta_hat_exp[j,] - gamma_hat[j,]) %*%
      inv_beta_sigma_exp_j %*%
      (beta_hat_exp[j,] - gamma_hat[j,])) + term1
    term21 <- (beta_hat_out[j,] - alpha_hat * gamma_hat[j,])
    term2 <- 1 / 2 * term21 %*% inv_beta_sigma_out_j %*% term21 + term2
  }
  penalty <- log(n) * 2 * J +
    log(n) * q * (2 * (J - b)) +
    log(n) * p * ((J - a))
  bic_weight <- penalty + 2 * (term1 + term2)
  return(bic_weight)
}

# 多起点重启 + 多数一致性，仅比较 alpha 与 gamma
cml_majority_controller_ag <- function(
  beta_hat_exp, beta_hat_out, inv_beta_sigma_exp, beta_sigma_out,
  a, b,
  n_runs = 5,
  alpha_inits = NULL,         # 若为 NULL，将自动生成等距起点
  max_iter = 100,
  tol = 1e-6,         # 传给单次迭代函数
  alpha_tol = NULL,         # 判定同一解用的容差；默认 5*tol
  gamma_tol = NULL,         # 判定同一解用的容差；默认 5*tol
  majority_frac = 0.6,        # “大多数”的阈值（>=0.5 合理）
  verbose = FALSE
) {
  # 默认容差：略大于算法内部 tol
  if (is.null(alpha_tol)) alpha_tol <- 5 * tol
  if (is.null(gamma_tol)) gamma_tol <- 5 * tol

  # 生成多起点
  if (is.null(alpha_inits)) {
    alpha_inits <- seq(-1, 1, length.out = n_runs)
  } else {
    n_runs <- length(alpha_inits)
  }

  res_list <- vector("list", n_runs)
  AG <- matrix(NA_real_, n_runs, 2L, dimnames = list(NULL, c("alpha", "gamma")))
  ok <- rep(FALSE, n_runs)

  # 多次运行单次迭代
  for (i in seq_len(n_runs)) {
    res <- tryCatch(
      run_cml_family_internal_rcpp(
        beta_hat_exp = beta_hat_exp,
        beta_hat_out = beta_hat_out,
        inv_beta_sigma_exp = inv_beta_sigma_exp,
        beta_sigma_out = beta_sigma_out,
        a = a, b = b,
        alpha_init = alpha_inits[i],
        max_iter = max_iter,
        tol = tol
      ),
      error = function(e) NULL
    )
    res_list[[i]] <- res

    a_i <- suppressWarnings(as.numeric(if (!is.null(res)) res$alpha[1] else NA_real_))
    g_i <- suppressWarnings(as.numeric(if (!is.null(res)) res$gamma[1] else NA_real_))
    if (is.finite(a_i) && is.finite(g_i)) {
      AG[i,] <- c(a_i, g_i)
      ok[i] <- TRUE
    } else if (verbose) {
      message(sprintf("run %d failed or produced non-finite alpha/gamma", i))
    }
  }

  # 没有任何有效结果
  if (!any(ok)) return(NA)

  AG_ok <- AG[ok, , drop = FALSE]
  idx_ok <- which(ok)
  m <- nrow(AG_ok)

  # 单个有效结果：只有在门槛允许时才算“多数”
  if (m == 1L) {
    if (1 >= ceiling(majority_frac * 1)) return(res_list[[idx_ok[1L]]])
    return(NA)
  }

  # 两两相似（属于同一簇）的判定：矩形阈值 |Δalpha|≤alpha_tol & |Δgamma|≤gamma_tol
  sim <- matrix(FALSE, m, m)
  for (i in seq_len(m)) {
    for (j in i:m) {
      same_cluster <- (abs(AG_ok[i, 1] - AG_ok[j, 1]) <= alpha_tol) &&
        (abs(AG_ok[i, 2] - AG_ok[j, 2]) <= gamma_tol)
      sim[i, j] <- same_cluster
      sim[j, i] <- same_cluster
    }
  }

  # 连通分量聚类（BFS）
  labels <- rep(NA_integer_, m)
  lab <- 0L
  for (i in seq_len(m)) {
    if (is.na(labels[i])) {
      lab <- lab + 1L
      q <- i
      labels[i] <- lab
      while (length(q)) {
        k <- q[1]; q <- q[-1]
        nbrs <- which(sim[k,] & is.na(labels))
        labels[nbrs] <- lab
        q <- c(q, nbrs)
      }
    }
  }

  # 取最大簇并检查是否达到“多数”
  tab <- sort(table(labels), decreasing = TRUE)
  best_lab <- as.integer(names(tab)[1L])
  size_best <- as.integer(tab[1L])
  prop_best <- size_best / m

  if (prop_best < majority_frac) {
    if (verbose) message(sprintf("no majority cluster (%.1f%% < %.1f%%)",
                                 100 * prop_best, 100 * majority_frac))
    return(NA)
  }

  # 从多数簇中选代表：对 (alpha,gamma) 与簇中心的 L1 距离最小的那个 run
  idx_in <- which(labels == best_lab)
  idx_runs_in <- idx_ok[idx_in]
  center <- colMeans(AG_ok[idx_in, , drop = FALSE])
  dists <- apply(AG_ok[idx_in, , drop = FALSE], 1,
                 function(r) sum(abs(r - center)))
  rep_local <- which.min(dists)
  rep_run <- idx_runs_in[rep_local]

  # 返回：代表 run 的完整结果（结构与单次函数一致：含 alpha/gamma/S_f/S_t）
  res_list[[rep_run]]
}

# 不调用多起点函数
tune_cml_family_ab_forloop <- function(
  a_values,
  b_values,
  beta_hat_exp,
  beta_hat_out,
  beta_sigma_exp,
  beta_sigma_out,
  n = 1000,
  p = 1,
  q = 1 / 3 * 1) {
  # --- 关键优化：在所有循环开始前，只计算一次逆矩阵 ---
  inv_beta_sigma_exp <- lapply(beta_sigma_exp, solve)
  inv_beta_sigma_out <- lapply(beta_sigma_out, solve)

  # 创建参数网格
  param_grid <- expand.grid(a = a_values, b = b_values)


  # --- 1. 初始化一个列表来存储结果 ---
  # 预先分配列表大小可以略微提高效率
  results_list <- vector("list", nrow(param_grid))

  # --- 2. 使用标准的 for 循环进行迭代 ---
  for (i in 1:nrow(param_grid)) {
    current_a <- param_grid$a[i]
    current_b <- param_grid$b[i]

    # 调用内部函数，传入预计算好的逆矩阵

    est_results <- run_cml_family_internal_rcpp(
      beta_hat_exp = beta_hat_exp,
      beta_hat_out = beta_hat_out,
      inv_beta_sigma_exp = inv_beta_sigma_exp,
      beta_sigma_out = beta_sigma_out,
      a = current_a, b = current_b,
      alpha_init = 0.0, max_iter = 100, tol = 1e-6
    )
    # 调用内部函数，传入预计算好的逆矩阵
    var_results <- calculate_alpha_variance_internal_two(
      alpha_hat = est_results$alpha,
      beta_hat_out = beta_hat_out,
      beta_hat_exp = beta_hat_exp,
      beta_sigma_out = beta_sigma_out,
      beta_sigma_exp = beta_sigma_exp,
      S_f = est_results$S_f, S_t = est_results$S_t
    )
    p_value <- 2 * pnorm(abs(est_results$alpha /
                               var_results$std_error), lower.tail = FALSE)

    bic <- calculate_bic(
      alpha_hat = est_results$alpha,
      gamma_hat = est_results$gamma,
      beta_hat_out = beta_hat_out,
      beta_hat_exp = beta_hat_exp,
      inv_beta_sigma_exp = inv_beta_sigma_exp,
      beta_sigma_out = beta_sigma_out,
      S_f = est_results$S_f, S_t = est_results$S_t,
      n = 1000, p = p, q = q
    )

    # 创建一个单行数据框作为本次循环的结果
    result_row <- data.frame(
      a = current_a, b = current_b,
      alpha_hat = est_results$alpha,
      variance = var_results$variance,
      std_error = var_results$std_error,
      p_value = p_value, bic = bic
    )

    # 将本次循环的结果存入列表
    results_list[[i]] <- result_row
  }

  # --- 3. 在循环结束后，将列表中的所有数据框高效地合并 ---
  results_df <- do.call(rbind, results_list)

  return(results_df)
}

# 依赖：cml_majority_controller_ag()
# 若你使用不同名字的控制函数，把 controller 替换掉即可
tune_cml_family_ab_forloop_robust <- function(
  a_values,
  b_values,
  beta_hat_exp,
  beta_hat_out,
  beta_sigma_exp,
  beta_sigma_out,
  n = 1000,
  p = 1,
  q = 1 / 3,
  # 控制函数与其参数：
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
  # --- 关键优化：在所有循环开始前，只计算一次逆矩阵 ---
  inv_beta_sigma_exp <- lapply(beta_sigma_exp, solve)
  inv_beta_sigma_out <- lapply(beta_sigma_out, solve)  # 目前未用到，保留以便扩展

  # 参数网格
  param_grid <- expand.grid(a = a_values, b = b_values)

  # 结果列表
  results_list <- vector("list", nrow(param_grid))

  # 工具函数：生成一行全 NA 的占位结果
  na_row <- function(a, b) {
    data.frame(
      a = a, b = b,
      alpha_hat = NA_real_,
      variance = NA_real_,
      std_error = NA_real_,
      p_value = NA_real_,
      bic = NA_real_
    )
  }

  # 循环
  for (i in seq_len(nrow(param_grid))) {
    current_a <- param_grid$a[i]
    current_b <- param_grid$b[i]

    # --- 用控制函数进行稳健拟合（可能返回 NA） ---
    est_results <- tryCatch(
      do.call(controller, c(list(
        beta_hat_exp = beta_hat_exp,
        beta_hat_out = beta_hat_out,
        inv_beta_sigma_exp = inv_beta_sigma_exp,
        beta_sigma_out = beta_sigma_out,
        a = current_a, b = current_b
      ), controller_args)),
      error = function(e) NA
    )

    # 控制函数失败：直接写入 NA 行并继续
    if (is.null(est_results) ||
      (is.atomic(est_results) &&
        length(est_results) == 1L &&
        is.na(est_results)) ||
      !is.list(est_results)) {
      results_list[[i]] <- na_row(current_a, current_b)
      next
    }

    # --- 计算方差与标准误（出错则 NA） ---
    var_results <- tryCatch(
      calculate_alpha_variance_internal_two_cpp(
        alpha_hat = est_results$alpha,
        beta_hat_out = beta_hat_out,
        beta_hat_exp = beta_hat_exp,
        beta_sigma_out = beta_sigma_out,
        beta_sigma_exp = beta_sigma_exp,
        S_f = est_results$S_f, S_t = est_results$S_t
      ),
      error = function(e) list(variance = NA_real_, std_error = NA_real_)
    )

    # 提取标量 alpha 与 se（若是向量，取第一个；非有限值则 NA）
    alpha_hat <- suppressWarnings(as.numeric(est_results$alpha[1]))
    se <- suppressWarnings(as.numeric(var_results$std_error[1]))
    if (!is.finite(alpha_hat)) alpha_hat <- NA_real_
    if (!is.finite(se))        se <- NA_real_

    # p 值：se>0 且数值有限才计算
    p_value <- if (is.finite(alpha_hat) && is.finite(se) && se > 0) {
      2 * pnorm(abs(alpha_hat / se), lower.tail = FALSE)
    } else NA_real_

    # --- 计算 BIC（出错则 NA）---
    bic_val <- tryCatch(
      calculate_bic(
        alpha_hat = est_results$alpha,
        gamma_hat = est_results$gamma,
        beta_hat_out = beta_hat_out,
        beta_hat_exp = beta_hat_exp,
        inv_beta_sigma_exp = inv_beta_sigma_exp,
        beta_sigma_out = beta_sigma_out,
        S_f = est_results$S_f, S_t = est_results$S_t,
        n = n, p = p, q = q
      ),
      error = function(e) NA_real_
    )

    # 组装结果行
    result_row <- data.frame(
      a = current_a, b = current_b,
      alpha_hat = alpha_hat,
      variance = suppressWarnings(as.numeric(var_results$variance[1])),
      std_error = se,
      p_value = p_value,
      bic = bic_val
    )

    results_list[[i]] <- result_row
  }

  # 合并
  results_df <- do.call(rbind, results_list)
  rownames(results_df) <- NULL
  results_df
}

# 调用多起点函数

calculate_bic_weighted_estimates <- function(results_df) {
  stopifnot(is.data.frame(results_df))
  # 标记可参与加权的行：三项都非 NA（也可顺带要求是有限数）
  valid_mask <- with(results_df,
                     !is.na(variance) &
                       is.finite(variance) &
                       !is.na(bic) &
                       is.finite(bic) &
                       !is.na(alpha_hat) &
                       is.finite(alpha_hat))

  # 先拷贝一份，新增 weight 列（默认 NA）
  results_with_weights <- results_df
  results_with_weights$weight <- NA_real_

  # 若没有任何可加权的行
  if (!any(valid_mask)) {
    warning("No rows have non-NA variance, bic, and alpha_hat. Returning NA for BMA.")
    return(list(
      alpha_bma = NA_real_,
      se_bma = NA_real_,
      results_with_weights = results_with_weights
    ))
  }

  # 仅在有效子集上计算 BIC 权重
  vr <- results_df[valid_mask, , drop = FALSE]
  min_bic <- min(vr$bic)
  delta_bic <- vr$bic - min_bic
  exp_term <- exp(-0.5 * delta_bic)

  denom <- sum(exp_term)
  if (!is.finite(denom) || denom <= 0) {
    warning("Numerical issue when computing BIC weights. Returning NA for BMA.")
    return(list(
      alpha_bma = NA_real_,
      se_bma = NA_real_,
      results_with_weights = results_with_weights
    ))
  }

  weights <- exp_term / denom
  # 把权重写回到完整数据框的对应行；其它行保持 NA
  results_with_weights$weight[valid_mask] <- weights

  # --- 用有效子集做 BMA 统计 ---
  alpha_bma <- sum(weights * vr$alpha_hat)

  # 模型内方差
  within_model_var <- sum(weights * vr$variance)

  # 模型间方差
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


cml_family_new <- function(
  a_values,
  b_values,
  beta_hat_exp,
  beta_hat_out,
  beta_sigma_exp,
  beta_sigma_out,
  n = 1000,
  p = 1,
  q = 1 / 3 * 1) {
  term1 <- tune_cml_family_ab_forloop_robust(
    a_values,
    b_values,
    beta_hat_exp,
    beta_hat_out,
    beta_sigma_exp,
    beta_sigma_out,
    n = 1000,
    p = p,
    q = q
  )
  term2 <- calculate_bic_weighted_estimates(term1)
  return(term2)
}


# MRcML_family_dp


MRcML_family_dp_ver2 <- function(a_values,
                                 b_values,
                                 beta_hat_exp,
                                 beta_hat_out,
                                 beta_sigma_exp,
                                 beta_sigma_out,
                                 T = 100, # 重复次数
                                 n = 1000,
                                 p = 1,
                                 q = 1 / 3 * 1) {

  # ---- Palette & Theme (统一风格) ----
  col_primary <- "#4061a0"   # 主色（线/等高线/密度线）
  col_secondary <- "#77bbdd"   # 浅蓝（直方图/中位色/渐变中点）
  col_accent <- "#eeb8c4"   # 粉（另一端渐变）
  col_danger <- "#d0574e"   # 高亮点
  col_shade <- "#b3cde3"   # 阴影

  theme_pub <- ggplot2::theme_minimal(base_size = 13) +
    ggplot2::theme(
      panel.grid.minor = ggplot2::element_blank(),
      plot.title = ggplot2::element_text(face = "bold"),
      axis.title = ggplot2::element_text(face = "bold")
    )

  # ========= 1. 主估计（不重采样）+ bootstrap-like 重采样 =========
  n_snps <- nrow(beta_hat_exp)

  # 原始整体估计，用全部 SNP
  alpha_ma <- cml_family_new(
    a_values = 1:n_snps,
    b_values = 0:n_snps,
    beta_hat_exp,
    beta_hat_out,
    beta_sigma_exp,
    beta_sigma_out,
    n = n,
    p = p,
    q = q
  )

  # bagging / DP 重采样
  sample_idx <- sample(1:n_snps, T * n_snps, replace = TRUE)
  theta_list <- numeric(T)
  theta_se_list <- numeric(T)

  for (i in 1:T) {
    index <- n_snps * (i - 1) + 1
    sel <- sample_idx[index:(index + n_snps - 1)]

    point_t <- cml_family_new(
      a_values = 1:n_snps,
      b_values = 0:n_snps,
      beta_hat_exp[sel,],
      beta_hat_out[sel,],
      beta_sigma_exp[sel],
      beta_sigma_out[sel],
      n = n,
      p = p,
      q = q
    )

    theta_list[i] <- point_t$alpha_bma
    theta_se_list[i] <- point_t$se_bma
  }

  # ========= 2. DP 方差整合 / 不确定性判断，得到最终 alpha, se, p =========
  theta_var <- var(theta_list)

  z_fenzi <- mean(theta_se_list) - sqrt(theta_var)
  z_fenmu <- sqrt(var(theta_se_list) + 2 / (T - 1) * theta_var^2)
  z <- abs(z_fenzi / z_fenmu)
  z_p_value <- pnorm(z, lower.tail = FALSE)

  # 我们最后要返回的三个量，先初始化为 NA
  alpha_final <- alpha_ma$alpha_bma
  se_final <- NA_real_
  p_final <- NA_real_

  # 分情况决定 se_final / p_final
  if (alpha_ma$se_bma > sqrt(theta_var)) {
    # case A
    if (z_p_value < 0.05) {
      # 极端不可靠：SE 和 p 直接为 NA
      se_final <- NA_real_
      p_final <- NA_real_
    } else {
      # 用 alpha_ma 的不确定性
      se_final <- alpha_ma$se_bma
      p_final <- 2 * pnorm(abs(alpha_ma$alpha_bma / alpha_ma$se_bma),
                           lower.tail = FALSE)
    }
  } else {
    # case B
    if (z_p_value < 0.05) {
      # 用 bootstrap 方差给 SE
      se_final <- sqrt(theta_var)
      p_final <- 2 * pnorm(abs(alpha_ma$alpha_bma / sqrt(theta_var)),
                           lower.tail = FALSE)
    } else {
      # 这个分支里，原代码用 sqrt(theta_var) 当 se，但 p-value 用 alpha_ma$se_bma
      se_final <- sqrt(theta_var)
      p_final <- 2 * pnorm(abs(alpha_ma$alpha_bma / alpha_ma$se_bma),
                           lower.tail = FALSE)
    }
  }

  # 组装主结果 tibble（即使是 NA 也会被带回去）
  result <- tibble::tibble(
    alpha_bma = alpha_final,
    se_bma = se_final,
    p_value = p_final
  )

  # ========= 3. 画图 part 1：theta_list 的分布图 (plot_density) =========
  x <- theta_list
  x <- x[is.finite(x)]
  stopifnot(is.numeric(x), length(x) > 1)

  mu <- mean(x)
  med <- median(x)
  s <- stats::sd(x)
  qs <- stats::quantile(x, c(0.025, 0.975), na.rm = TRUE)

  dens <- stats::density(x, adjust = 1.0, n = 2048)
  df_dens <- data.frame(x = dens$x, y = dens$y)
  df_hist <- data.frame(x = x)
  df_shade <- subset(df_dens, x >= qs[1] & x <= qs[2])

  # y 值位置用来放 label
  y_mu <- approx(df_dens$x, df_dens$y, xout = mu)$y
  y_med <- approx(df_dens$x, df_dens$y, xout = med)$y

  if (!requireNamespace("ggplot2", quietly = TRUE)) install.packages("ggplot2")
  library(ggplot2)

  plot_density <- ggplot(df_hist, aes(x)) +
    geom_histogram(
      aes(y = after_stat(density)),
      bins = 40,
      fill = col_secondary,
      alpha = 0.35,
      color = NA
    ) +
    geom_area(
      data = df_shade,
      aes(x, y),
      alpha = 0.25,
      fill = col_shade
    ) +
    geom_line(
      data = df_dens,
      aes(x, y),
      linewidth = 1.1,
      color = col_primary
    ) +
    geom_rug(alpha = 0.35, sides = "b") +
    geom_vline(xintercept = mu,
               linewidth = 0.8,
               linetype = "solid",
               color = col_danger) +
    geom_vline(xintercept = med,
               linewidth = 0.8,
               linetype = "dashed",
               color = "#6a4c93") +
    labs(
      title = "MRcML-family-MA-DP — Sampling Distribution",
      subtitle = sprintf(
        "T = %d, mean = %.3f, median = %.3f, sd = %.3f; 95%% sample interval [%.3f, %.3f]",
        length(x), mu, med, s, qs[1], qs[2]
      ),
      x = NULL,
      y = "Density"
    ) +
    theme_pub +
    annotate(
      "label",
      x = mu, y = y_mu * 0.85,
      label = sprintf("Mean = %.3f", mu),
      size = 3.5,
      alpha = 0.9
    ) +
    annotate(
      "label",
      x = med, y = y_med * 1.15,
      label = sprintf("Median = %.3f", med),
      size = 3.5,
      alpha = 0.9
    )

  # ========= 4. 画图 part 2：BIC landscape (plot_bic) =========
  # alpha_ma$results_with_weights 里含有 a, b, bic
  a_tbl <- alpha_ma$results_with_weights

  abic_all <- a_tbl %>%
    dplyr::select(a, b, bic) %>%
    dplyr::mutate(
      a = as.integer(a),
      b = as.integer(b)
    )

  abic_obs <- abic_all %>%
    dplyr::filter(!is.na(bic))

  # 兜底分支：如果没有任何 BIC 数值，就给一张占位图，避免报错
  if (nrow(abic_obs) == 0) {
    plot_bic <- ggplot() +
      annotate("text",
               x = 0, y = 0,
               label = "BIC 不可用 / 无非空BIC值",
               fontface = "bold",
               size = 5,
               colour = col_danger) +
      theme_void() +
      labs(title = "BIC Landscape over (a, b)")
  } else {
    # 有 BIC 的正常情况
    best <- abic_obs %>%
      dplyr::slice_min(bic, n = 1, with_ties = FALSE)

    a_vals_full <- sort(unique(abic_all$a))
    b_vals_full <- sort(unique(abic_all$b))

    # 笛卡尔积，确保整张网格都画出来
    full_grid <- tidyr::expand_grid(
      a = a_vals_full,
      b = b_vals_full
    ) %>%
      dplyr::left_join(abic_all, by = c("a", "b"))

    mid_bic <- stats::median(abic_obs$bic, na.rm = TRUE)

    best_label <- sprintf(
      "min BIC'(%d, %d) = %.3f",
      best$a, best$b, best$bic
    )

    choose_breaks_smart <- function(uvals, max_n = 10) {
      if (length(uvals) <= max_n) {
        uvals
      } else {
        step <- ceiling(length(uvals) / max_n)
        uvals[seq(1, length(uvals), by = step)]
      }
    }

    bx <- choose_breaks_smart(a_vals_full, max_n = 10)
    by <- choose_breaks_smart(b_vals_full, max_n = 10)

    axis_len <- max(length(a_vals_full), length(b_vals_full))
    txt_sz <- if (axis_len > 20) {
      6
    } else if (axis_len > 10) {
      7
    } else {
      10
    }

    plot_bic <- ggplot() +
      # 背景格：即使 bic==NA 也画浅格
      geom_tile(
        data = full_grid,
        aes(x = a, y = b),
        fill = "white",
        alpha = 0.4,
        color = "grey90"
      ) +
      # 有 BIC 的格子用渐变上色
      geom_tile(
        data = abic_obs,
        aes(x = a, y = b, fill = bic),
        color = "grey90"
      ) +
      scale_fill_gradient2(
        name = "BIC' (lower is better)",
        low = col_primary,
        mid = col_secondary,
        high = col_accent,
        midpoint = mid_bic,
        guide = "colorbar"
      ) +
      geom_point(
        data = best,
        aes(x = a, y = b),
        size = 3.2,
        shape = 21,
        fill = col_danger,
        color = "black"
      ) +
      geom_text(
        data = best,
        aes(x = a, y = b, label = best_label),
        vjust = -1,
        fontface = 2,
        size = 3.5
      ) +
      scale_x_continuous(breaks = bx) +
      scale_y_continuous(breaks = by) +
      coord_fixed() +
      labs(
        title = "BIC Landscape over (a, b)",
        x = "a",
        y = "b"
      ) +
      theme_pub +
      theme(
        legend.position = "right",
        axis.text.x = element_text(
          angle = 0,
          hjust = 0.5,
          vjust = 0.5,
          size = txt_sz
        ),
        axis.text.y = element_text(size = txt_sz)
      )
  }

  # ========= 5. 返回（无论 result 里是不是 NA，全都返回）=========
  return(list(
    results = result,
    theta_list = theta_list,
    plot_density = plot_density,
    plot_bic = plot_bic
  ))
}

MRcML_family_dp <- function(a_values,
                            b_values,
                            beta_hat_exp,
                            beta_hat_out,
                            beta_sigma_exp,
                            beta_sigma_out,
                            T = 100, # 重复次数
                            n = 1000,
                            p = 1,
                            q = 1 / 3 * 1) {
  n_snps <- nrow(beta_hat_exp)
  sample_idx <- sample(1:n_snps, T * n_snps, replace = TRUE)
  theta_list <- rep(0, T)
  theta_se_list <- rep(0, T)
  alpha_ma <- cml_family_new(a_values = 1:n_snps,
                             b_values = 0:n_snps,
                             beta_hat_exp,
                             beta_hat_out,
                             beta_sigma_exp,
                             beta_sigma_out,
                             n = n,
                             p = p,
                             q = q)

  for (i in 1:T) {
    index <- n_snps * (i - 1) + 1
    point_t <- cml_family_new(a_values = 1:n_snps,
                              b_values = 0:n_snps,
                              beta_hat_exp[sample_idx[index:(index + n_snps - 1)],],
                              beta_hat_out[sample_idx[index:(index + n_snps - 1)],],
                              beta_sigma_exp[sample_idx[index:(index + n_snps - 1)]],
                              beta_sigma_out[sample_idx[index:(index + n_snps - 1)]],
                              n = n,
                              p = p,
                              q = q)
    theta_list[i] <- point_t$alpha_bma
    theta_se_list[i] <- point_t$se_bma
  }
  theta_var <- var(theta_list)
  sqrt(var(theta_list))
  mean(theta_se_list)
  z_fenzi <- mean(theta_se_list) - sqrt(var(theta_list))
  z_fenmu <- sqrt(var(theta_se_list) + 2 / (T - 1) * var(theta_list)^2)
  z <- abs(z_fenzi / z_fenmu)
  z_p_value <- pnorm(z, lower.tail = FALSE)
  if (alpha_ma$se_bma > sqrt(var(theta_list))) {
    if (z_p_value < 0.05) {
      results <- data_frame(alpha_bma = NA,
                            se_bma = NA, p_value = NA)
      return(results)
    }else {
      p_value <- 2 * pnorm(abs(alpha_ma$alpha_bma / alpha_ma$se_bma), lower.tail = FALSE)
      theta_se <- alpha_ma$se_bma
    }
  }else {
    if (z_p_value < 0.05) {
      theta_se <- sqrt(var(theta_list))
      p_value <- 2 * pnorm(abs(alpha_ma$alpha_bma / sqrt(theta_var)), lower.tail = FALSE)
    }else {
      theta_se <- sqrt(var(theta_list))
      p_value <- 2 * pnorm(abs(alpha_ma$alpha_bma / alpha_ma$se_bma), lower.tail = FALSE) }

  }
  result <- data_frame(alpha_bma = alpha_ma$alpha_bma,
                       se_bma = theta_se, p_value = p_value)
  return(result)
}

 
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
          a          = a_cur,
          b          = b_cur,
          alpha_hat  = NA_real_,
          variance   = NA_real_,
          std_error  = NA_real_,
          p_value    = NA_real_,
          bic        = NA_real_
        )
        idx <- idx + 1L
        next
      }

      # --- 2) 方差 / SE 估计
      var_results <- tryCatch(
        .get_alpha_var_results(
          alpha_hat      = est_results$alpha,
          beta_hat_out   = beta_hat_out,
          beta_hat_exp   = beta_hat_exp,
          beta_sigma_out = beta_sigma_out,
          beta_sigma_exp = beta_sigma_exp,
          S_f            = est_results$S_f,
          S_t            = est_results$S_t
        ),
        error = function(e) list(variance = NA_real_, std_error = NA_real_)
      )

      alpha_hat_val <- suppressWarnings(as.numeric(est_results$alpha[1]))
      se_hat_val    <- suppressWarnings(as.numeric(var_results$std_error[1]))
      if (!is.finite(alpha_hat_val)) alpha_hat_val <- NA_real_
      if (!is.finite(se_hat_val))    se_hat_val    <- NA_real_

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
          alpha_hat          = est_results$alpha,
          gamma_hat          = est_results$gamma,
          beta_hat_out       = beta_hat_out,
          beta_hat_exp       = beta_hat_exp,
          inv_beta_sigma_exp = inv_beta_sigma_exp,
          beta_sigma_out     = beta_sigma_out,
          S_f = est_results$S_f,
          S_t = est_results$S_t,
          n   = n,
          p   = p,
          q   = q
        ),
        error = function(e) NA_real_
      )

      # --- 4) 存结果
      results_list[[idx]] <- data.frame(
        a          = a_cur,
        b          = b_cur,
        alpha_hat  = alpha_hat_val,
        variance   = suppressWarnings(as.numeric(var_results$variance[1])),
        std_error  = se_hat_val,
        p_value    = p_val,
        bic        = bic_val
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
    !is.na(variance) & is.finite(variance) &
      !is.na(bic) & is.finite(bic) &
      !is.na(alpha_hat) & is.finite(alpha_hat)
  )

  # 拷贝并加 weight 列以便可视化
  results_with_weights <- results_df
  results_with_weights$weight <- NA_real_

  if (!any(valid_mask)) {
    warning("No rows have non-NA variance/bic/alpha_hat. Returning NA for BMA.")
    return(list(
      alpha_bma            = NA_real_,
      se_bma               = NA_real_,
      results_with_weights = results_with_weights
    ))
  }

  vr <- results_df[valid_mask, , drop = FALSE]

  min_bic   <- min(vr$bic)
  delta_bic <- vr$bic - min_bic
  exp_term  <- exp(-0.5 * delta_bic)

  denom <- sum(exp_term)
  if (!is.finite(denom) || denom <= 0) {
    warning("Numerical issue computing BIC weights.")
    return(list(
      alpha_bma            = NA_real_,
      se_bma               = NA_real_,
      results_with_weights = results_with_weights
    ))
  }

  weights <- exp_term / denom
  results_with_weights$weight[valid_mask] <- weights

  alpha_bma <- sum(weights * vr$alpha_hat)

  within_model_var  <- sum(weights * vr$variance)
  between_model_var <- sum(weights * (vr$alpha_hat - alpha_bma)^2)

  total_var <- within_model_var + between_model_var
  if (!is.finite(total_var) || total_var < 0) total_var <- NA_real_

  se_bma <- if (is.na(total_var)) NA_real_ else sqrt(total_var)

  list(
    alpha_bma            = alpha_bma,
    se_bma               = se_bma,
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
    a_values                  = a_values,
    b_values                  = b_values,
    beta_hat_exp              = beta_hat_exp,
    beta_hat_out              = beta_hat_out,
    beta_sigma_exp            = beta_sigma_exp,
    beta_sigma_out            = beta_sigma_out,
    n                         = n,
    p                         = p,
    q                         = q,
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
    a_values        = a_values,
    b_values        = b_values,
    beta_hat_exp    = beta_hat_exp,
    beta_hat_out    = beta_hat_out,
    beta_sigma_exp  = beta_sigma_exp,
    beta_sigma_out  = beta_sigma_out,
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

  theta_list    <- numeric(T)
  theta_se_list <- numeric(T)

  # ---- 3. bootstrap / DP 重复拟合 ----
  for (i in seq_len(T)) {
    sel <- idx_mat[i, ]

    # 对子样本重跑 cml_family_new
    sub_fit <- cml_family_new(
      a_values        = a_values,
      b_values        = b_values,
      beta_hat_exp    = beta_hat_exp[sel, , drop = FALSE],
      beta_hat_out    = beta_hat_out[sel, , drop = FALSE],
      beta_sigma_exp  = beta_sigma_exp[sel],
      beta_sigma_out  = beta_sigma_out[sel],
      n = n,
      p = p,
      q = q
    )

    theta_list[i]    <- sub_fit$alpha_bma
    theta_se_list[i] <- sub_fit$se_bma
  }

  # ---- 4. DP 式不确定性整合逻辑 ----
  theta_var      <- stats::var(theta_list)
  theta_sd       <- sqrt(theta_var)
  mean_theta_se  <- mean(theta_se_list)
  var_theta_se   <- stats::var(theta_se_list)

  # z 检验: 看 bootstrap 方差和模型内部SE之间是否一致
  z_num <- mean_theta_se - theta_sd
  z_den <- sqrt(var_theta_se + 2 / (T - 1) * theta_var^2)
  z     <- abs(z_num / z_den)
  z_p   <- stats::pnorm(z, lower.tail = FALSE)

  alpha_hat_main <- alpha_full$alpha_bma
  se_main        <- alpha_full$se_bma

  # 最终 alpha 是主估计的 alpha_bma
  alpha_final <- alpha_hat_main
  se_final    <- NA_real_
  p_final     <- NA_real_

  # case A / B 分支，沿用你原来的逻辑（但写得更明确）
  if (se_main > theta_sd) {
    # case A
    if (z_p < 0.05) {
      # 极端不可靠 -> NA
      se_final <- NA_real_
      p_final  <- NA_real_
    } else {
      # 用主估计的 SE / p
      se_final <- se_main
      p_final  <- 2 * stats::pnorm(abs(alpha_hat_main / se_main), lower.tail = FALSE)
    }
  } else {
    # case B
    if (z_p < 0.05) {
      # 用 bootstrap 方差
      se_final <- theta_sd
      p_final  <- 2 * stats::pnorm(abs(alpha_hat_main / theta_sd), lower.tail = FALSE)
    } else {
      # 混合策略（保持你原始实现：SE 用 bootstrap SD，但 p 值用主 SE）
      se_final <- theta_sd
      p_final  <- 2 * stats::pnorm(abs(alpha_hat_main / se_main), lower.tail = FALSE)
    }
  }

  list(
    alpha_final   = alpha_final,
    se_final      = se_final,
    p_final       = p_final,
    theta_list    = theta_list,
    theta_se_list = theta_se_list,
    alpha_full    = alpha_full    # 包含 BIC landscape 用到的 results_with_weights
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
    a_values        = a_values,
    b_values        = b_values,
    beta_hat_exp    = beta_hat_exp,
    beta_hat_out    = beta_hat_out,
    beta_sigma_exp  = beta_sigma_exp,
    beta_sigma_out  = beta_sigma_out,
    T = T,
    n = n,
    p = p,
    q = q
  )

  data.frame(
    alpha_bma = core_res$alpha_final,
    se_bma    = core_res$se_final,
    p_value   = core_res$p_final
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
    a_values        = a_values,
    b_values        = b_values,
    beta_hat_exp    = beta_hat_exp,
    beta_hat_out    = beta_hat_out,
    beta_sigma_exp  = beta_sigma_exp,
    beta_sigma_out  = beta_sigma_out,
    T = T,
    n = n,
    p = p,
    q = q
  )

  # --- 颜色 & 主题设置 (和你原来保持一致) ---
  col_primary   <- "#4061a0"
  col_secondary <- "#77bbdd"
  col_accent    <- "#eeb8c4"
  col_danger    <- "#d0574e"
  col_shade     <- "#b3cde3"

  theme_pub <- ggplot2::theme_minimal(base_size = 13) +
    ggplot2::theme(
      panel.grid.minor = ggplot2::element_blank(),
      plot.title       = ggplot2::element_text(face = "bold"),
      axis.title       = ggplot2::element_text(face = "bold")
    )

  ########## 图1: theta_list 的分布 ##########
  x <- core_res$theta_list
  x <- x[is.finite(x)]
  mu   <- mean(x)
  med  <- stats::median(x)
  s    <- stats::sd(x)
  qs   <- stats::quantile(x, c(0.025, 0.975), na.rm = TRUE)

  dens     <- stats::density(x, adjust = 1.0, n = 2048)
  df_dens  <- data.frame(x = dens$x, y = dens$y)
  df_hist  <- data.frame(x = x)
  df_shade <- df_dens[df_dens$x >= qs[1] & df_dens$x <= qs[2], , drop = FALSE]

  y_mu  <- approx(df_dens$x, df_dens$y, xout = mu)$y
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
      title    = "MRcML-family-MA-DP — Sampling Distribution",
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
    best     <- abic_obs[best_idx, , drop = FALSE]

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
        fill  = "white",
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
        low  = col_primary,
        mid  = col_secondary,
        high = col_accent,
        midpoint = mid_bic,
        guide = "colorbar"
      ) +
      ggplot2::geom_point(
        data = best,
        ggplot2::aes(x = a, y = b),
        size  = 3.2,
        shape = 21,
        fill  = col_danger,
        color = "black"
      ) +
      ggplot2::geom_text(
        data = best,
        ggplot2::aes(x = a, y = b, label = best_label),
        vjust    = -1,
        fontface = 2,
        size     = 3.5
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
    alpha_bma = core_res$alpha_final,
    se_bma    = core_res$se_final,
    p_value   = core_res$p_final
  )

  list(
    results      = result_df,
    theta_list   = core_res$theta_list,
    plot_density = plot_density,
    plot_bic     = plot_bic
  )
}
