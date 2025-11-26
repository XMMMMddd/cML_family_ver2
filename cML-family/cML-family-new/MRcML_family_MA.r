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
  a, b, alpha_init, max_iter, tol
) {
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
      term2 <- (inv_beta_sigma_exp[[j]] %*% beta_hat_exp[j, ]) +
        (alpha_k *
          (inv_beta_sigma_out_j
          %*% beta_hat_out[j, ]))
      gamma_k_plus_1[j, ] <- term1 %*% term2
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
      gamma_j <- gamma_k_plus_1[j, ]
      inv_beta_simga_out_j <- inv_M_j(M_j, beta_sigma_out[[j]])
      term_middle <- inv_beta_simga_out_j
      numerator <- numerator + as.numeric(t(gamma_j) %*%
        term_middle %*%
        beta_hat_out[j, ])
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
  max_iter = 100, tol = 1e-6
) {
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
  S_f, S_t
) {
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
    gamma_j <- gamma_hat[j, ]
    term2 <- inv_M_j(M_j, beta_sigma_out[[j]])

    d2l_d_alpha2 <- d2l_d_alpha2 + as.numeric(t(gamma_j) %*% term2 %*% gamma_j)
  }
  H_matrix[1, 1] <- d2l_d_alpha2

  # 组装 Hessian 其余块
  for (j in 1:J) {
    gamma_j <- gamma_hat[j, ]
    hat_beta_j <- beta_hat_out[j, ]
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
    error = function(e) NULL
  )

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
  S_f, S_t
) {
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
      beta_hat_exp_j <- beta_hat_exp[j, ]
      u_j <- beta_hat_out[j, ] - alpha_hat * beta_hat_exp_j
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
  beta_sigma_out, beta_sigma_exp, S_f, S_t
) {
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
  S_f, S_t, n = 1000, p = 1, q = 1 / 3 * p
) {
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
    term1 <- 1 / 2 * ((beta_hat_exp[j, ] - gamma_hat[j, ]) %*%
      inv_beta_sigma_exp_j %*%
      (beta_hat_exp[j, ] - gamma_hat[j, ])) + term1
    term21 <- (beta_hat_out[j, ] - alpha_hat * gamma_hat[j, ])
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
  alpha_inits = NULL, # 若为 NULL，将自动生成等距起点
  max_iter = 100,
  tol = 1e-6, # 传给单次迭代函数
  alpha_tol = NULL, # 判定同一解用的容差；默认 5*tol
  gamma_tol = NULL, # 判定同一解用的容差；默认 5*tol
  majority_frac = 0.6, # “大多数”的阈值（>=0.5 合理）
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
      AG[i, ] <- c(a_i, g_i)
      ok[i] <- TRUE
    } else if (verbose) {
      message(sprintf("run %d failed or produced non-finite alpha/gamma", i))
    }
  }

  # 没有任何有效结果
  if (!any(ok)) {
    return(NA)
  }

  AG_ok <- AG[ok, , drop = FALSE]
  idx_ok <- which(ok)
  m <- nrow(AG_ok)

  # 单个有效结果：只有在门槛允许时才算“多数”
  if (m == 1L) {
    if (1 >= ceiling(majority_frac * 1)) {
      return(res_list[[idx_ok[1L]]])
    }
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
        k <- q[1]
        q <- q[-1]
        nbrs <- which(sim[k, ] & is.na(labels))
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
    if (verbose) {
      message(sprintf(
        "no majority cluster (%.1f%% < %.1f%%)",
        100 * prop_best, 100 * majority_frac
      ))
    }
    return(NA)
  }

  # 从多数簇中选代表：对 (alpha,gamma) 与簇中心的 L1 距离最小的那个 run
  idx_in <- which(labels == best_lab)
  idx_runs_in <- idx_ok[idx_in]
  center <- colMeans(AG_ok[idx_in, , drop = FALSE])
  dists <- apply(
    AG_ok[idx_in, , drop = FALSE], 1,
    function(r) sum(abs(r - center))
  )
  rep_local <- which.min(dists)
  rep_run <- idx_runs_in[rep_local]

  # 返回：代表 run 的完整结果（结构与单次函数一致：含 alpha/gamma/S_f/S_t）
  res_list[[rep_run]]
}

cml_bic_weighted_controller_ag <- function(
  beta_hat_exp,
  beta_hat_out,
  inv_beta_sigma_exp,
  beta_sigma_out,
  a, b,
  n_runs = 5,
  alpha_inits = NULL, # 若为 NULL，将自动生成等距起点
  max_iter = 100,
  tol = 1e-6, # 传给单次迭代函数
  alpha_tol = NULL, # 判定同一解用的容差；默认 5*tol
  gamma_tol = NULL, # 判定同一解用的容差；默认 5*tol
  q = 1 / 3,
  n = 1000,
  p = 1
) {
  J <- nrow(beta_hat_out)
  cand_list <- vector("list", n_runs)
  bic_vec <- rep(NA_real_, n_runs)

  for (r in seq_len(n_runs)) {
    if (is.null(alpha_inits)) {
      alpha_inits <- seq(-1, 1, length.out = n_runs)
    } else {
      n_runs <- length(alpha_inits)
    }
    fit_r <- tryCatch(
      run_cml_family_internal_rcpp(
        beta_hat_exp = beta_hat_exp,
        beta_hat_out = beta_hat_out,
        inv_beta_sigma_exp = inv_beta_sigma_exp,
        beta_sigma_out = beta_sigma_out,
        a = a, b = b,
        alpha_init = alpha_inits[r], max_iter = max_iter, tol = tol
      ),
      error = function(e) NULL
    )

    if (is.null(fit_r) || !is.list(fit_r) ||
      is.null(fit_r$alpha) || is.null(fit_r$gamma) ||
      is.null(fit_r$S_f) || is.null(fit_r$S_t)) {
      cand_list[[r]] <- NULL
      bic_vec[r] <- NA_real_
      next
    }

    bic_r <- tryCatch(
      calculate_bic(
        alpha_hat = fit_r$alpha,
        gamma_hat = fit_r$gamma,
        beta_hat_out = beta_hat_out,
        beta_hat_exp = beta_hat_exp,
        inv_beta_sigma_exp = inv_beta_sigma_exp,
        beta_sigma_out = beta_sigma_out,
        S_f = fit_r$S_f,
        S_t = fit_r$S_t,
        n = n, p = p, q = q
      ),
      error = function(e) NA_real_
    )

    cand_list[[r]] <- fit_r
    bic_vec[r] <- bic_r
  }

  ok <- which(is.finite(bic_vec))
  if (length(ok) == 0L) {
    return(NULL)
  }

  # —— 按你给的公式计算权重 —— #
  bic_ok <- bic_vec[ok]
  min_bic <- min(bic_ok)
  delta_bic <- bic_ok - min_bic
  exp_term <- exp(-0.5 * delta_bic)
  denom <- sum(exp_term)

  if (!is.finite(denom) || denom <= 0) {
    warning("BIC 权重归一化出现数值问题。")
    return(NULL)
  }

  weights <- as.numeric(exp_term / denom)

  # 加权 alpha、gamma（集合仍取最优 BIC 那组，保证后续方差/矩阵构造一致）
  alpha_w <- 0
  gamma_w <- matrix(0, nrow = J, ncol = 3)
  for (i in seq_along(ok)) {
    r <- ok[i]
    wi <- weights[i]
    alpha_w <- alpha_w + wi * as.numeric(cand_list[[r]]$alpha[1])
    gamma_w <- gamma_w + wi * as.matrix(cand_list[[r]]$gamma)
  }

  best_idx <- ok[which.min(bic_ok)]
  Sf_best <- cand_list[[best_idx]]$S_f
  St_best <- cand_list[[best_idx]]$S_t

  out <- list(
    alpha   = alpha_w,
    gamma   = gamma_w,
    S_f     = Sf_best,
    S_t     = St_best,
    bic_vec = bic_vec,
    weights = setNames(rep(NA_real_, length(bic_vec)), paste0("run", seq_along(bic_vec)))
  )
  out$weights[ok] <- weights
  out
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
  q = 1 / 3 * 1
) {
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
  controller = cml_majority_controller_ag ,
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
  inv_beta_sigma_out <- lapply(beta_sigma_out, solve) # 目前未用到，保留以便扩展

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
    if (!is.finite(se)) se <- NA_real_

    # p 值：se>0 且数值有限才计算
    p_value <- if (is.finite(alpha_hat) && is.finite(se) && se > 0) {
      2 * pnorm(abs(alpha_hat / se), lower.tail = FALSE)
    } else {
      NA_real_
    }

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
  valid_mask <- with(
    results_df,
    !is.na(variance) &
      is.finite(variance) &
      !is.na(bic) &
      is.finite(bic) &
      !is.na(alpha_hat) &
      is.finite(alpha_hat)
  )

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
  q = 1 / 3 * 1
) {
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
  col_primary <- "#4061a0" # 主色（线/等高线/密度线）
  col_secondary <- "#77bbdd" # 浅蓝（直方图/中位色/渐变中点）
  col_accent <- "#eeb8c4" # 粉（另一端渐变）
  col_danger <- "#d0574e" # 高亮点
  col_shade <- "#b3cde3" # 阴影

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
      beta_hat_exp[sel, ],
      beta_hat_out[sel, ],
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
        lower.tail = FALSE
      )
    }
  } else {
    # case B
    if (z_p_value < 0.05) {
      # 用 bootstrap 方差给 SE
      se_final <- sqrt(theta_var)
      p_final <- 2 * pnorm(abs(alpha_ma$alpha_bma / sqrt(theta_var)),
        lower.tail = FALSE
      )
    } else {
      # 这个分支里，原代码用 sqrt(theta_var) 当 se，但 p-value 用 alpha_ma$se_bma
      se_final <- sqrt(theta_var)
      p_final <- 2 * pnorm(abs(alpha_ma$alpha_bma / alpha_ma$se_bma),
        lower.tail = FALSE
      )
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
    geom_vline(
      xintercept = mu,
      linewidth = 0.8,
      linetype = "solid",
      color = col_danger
    ) +
    geom_vline(
      xintercept = med,
      linewidth = 0.8,
      linetype = "dashed",
      color = "#6a4c93"
    ) +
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
        colour = col_danger
      ) +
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

  for (i in 1:T) {
    index <- n_snps * (i - 1) + 1
    point_t <- cml_family_new(
      a_values = 1:n_snps,
      b_values = 0:n_snps,
      beta_hat_exp[sample_idx[index:(index + n_snps - 1)], ],
      beta_hat_out[sample_idx[index:(index + n_snps - 1)], ],
      beta_sigma_exp[sample_idx[index:(index + n_snps - 1)]],
      beta_sigma_out[sample_idx[index:(index + n_snps - 1)]],
      n = n,
      p = p,
      q = q
    )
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
      results <- data_frame(
        alpha_bma = NA,
        se_bma = NA, p_value = NA
      )
      return(results)
    } else {
      p_value <- 2 * pnorm(abs(alpha_ma$alpha_bma / alpha_ma$se_bma), lower.tail = FALSE)
      theta_se <- alpha_ma$se_bma
    }
  } else {
    if (z_p_value < 0.05) {
      theta_se <- sqrt(var(theta_list))
      p_value <- 2 * pnorm(abs(alpha_ma$alpha_bma / sqrt(theta_var)), lower.tail = FALSE)
    } else {
      theta_se <- sqrt(var(theta_list))
      p_value <- 2 * pnorm(abs(alpha_ma$alpha_bma / alpha_ma$se_bma), lower.tail = FALSE)
    }
  }
  result <- data_frame(
    alpha_bma = alpha_ma$alpha_bma,
    se_bma = theta_se, p_value = p_value
  )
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
  inv_beta_sigma_exp_precomp = NULL, # 允许外部传入，避免重复求逆
  controller = cml_bic_weighted_controller_ag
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

      # --- 1) 运行控制器，得到 (alpha, gamma, S_f, S_t)
      est_results <- tryCatch(
        cml_bic_weighted_controller_ag(
          beta_hat_exp = beta_hat_exp,
          beta_hat_out = beta_hat_out,
          inv_beta_sigma_exp = inv_beta_sigma_exp,
          beta_sigma_out = beta_sigma_out,
          a = a_cur,
          b = b_cur,
          n_runs = 5,
          alpha_inits = NULL,
          max_iter = 100,
          tol = 1e-06,
          alpha_tol = NULL,
          gamma_tol = NULL,
          q = q, n = n,
          p = p
        ),
        error = function(e) NULL
      )

      # 如果控制器失败或没收敛，直接给 NA 行（含 S_f/S_t 的 NA list 占位）
      if (is.null(est_results) || !is.list(est_results)) {
        results_list[[idx]] <- data.frame(
          a          = a_cur,
          b          = b_cur,
          alpha_hat  = NA_real_,
          variance   = NA_real_,
          std_error  = NA_real_,
          p_value    = NA_real_,
          bic        = NA_real_,
          S_f        = I(list(NA_integer_)),
          S_t        = I(list(NA_integer_))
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
      se_hat_val <- suppressWarnings(as.numeric(var_results$std_error[1]))
      if (!is.finite(alpha_hat_val)) alpha_hat_val <- NA_real_
      if (!is.finite(se_hat_val)) se_hat_val <- NA_real_

      p_val <- if (is.finite(alpha_hat_val) && is.finite(se_hat_val) && se_hat_val > 0) {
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

      # --- 4) 存结果（S_f/S_t 用 list-column 保留集合）
      results_list[[idx]] <- data.frame(
        a          = a_cur,
        b          = b_cur,
        alpha_hat  = alpha_hat_val,
        variance   = suppressWarnings(as.numeric(var_results$variance[1])),
        std_error  = se_hat_val,
        p_value    = p_val,
        bic        = bic_val,
        S_f        = I(list(est_results$S_f)),
        S_t        = I(list(est_results$S_t))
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
calculate_bic_weighted_estimates_fast_1 <- function(results_df) {
  stopifnot(is.data.frame(results_df))

  # 兼容列名：S_f/S_t 或 s_f/s_t
  col_Sf <- if ("S_f" %in% names(results_df)) "S_f" else if ("s_f" %in% names(results_df)) "s_f" else NULL
  col_St <- if ("S_t" %in% names(results_df)) "S_t" else if ("s_t" %in% names(results_df)) "s_t" else NULL

  valid_mask <- with(
    results_df,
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
      results_with_weights = results_with_weights,
      s_f_best             = if (!is.null(col_Sf)) NA else NULL,
      s_t_best             = if (!is.null(col_St)) NA else NULL,
      best_row_index       = NA_integer_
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
      alpha_bma            = NA_real_,
      se_bma               = NA_real_,
      results_with_weights = results_with_weights,
      s_f_best             = if (!is.null(col_Sf)) NA else NULL,
      s_t_best             = if (!is.null(col_St)) NA else NULL,
      best_row_index       = NA_integer_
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

  # —— 取 BIC 最小行（在原始 results_df 中的行号）——
  local_best_idx <- which.min(vr$bic) # 在子集 vr 里的位置
  global_indices <- which(valid_mask) # 映射回原表
  best_row_index <- global_indices[local_best_idx]

  # 提取最优行的 S_f / S_t（若存在该列）
  s_f_best <- if (!is.null(col_Sf)) results_df[[col_Sf]][[best_row_index]] else NULL
  s_t_best <- if (!is.null(col_St)) results_df[[col_St]][[best_row_index]] else NULL

  list(
    alpha_bma            = alpha_bma,
    se_bma               = se_bma,
    results_with_weights = results_with_weights,
    s_f_best             = s_f_best,
    s_t_best             = s_t_best,
    best_row_index       = best_row_index
  )
}

calculate_bic_weighted_estimates_fast <- function(results_df) {
  stopifnot(is.data.frame(results_df))

  # 兼容列名：集合列可能是 list-column（每行一个向量），也可能是已经存好的计数
  col_Sf <- if ("S_f" %in% names(results_df)) "S_f" else if ("s_f" %in% names(results_df)) "s_f" else NULL
  col_St <- if ("S_t" %in% names(results_df)) "S_t" else if ("s_t" %in% names(results_df)) "s_t" else NULL

  # 把“集合元素”转成“基数”的小工具（对单行取基数）
  sf_count_at <- function(col, idx) {
    if (is.null(col)) {
      return(NA_integer_)
    }
    el <- col[[idx]]
    if (is.null(el)) {
      return(0L)
    }
    # 若本来就是已存好的非负整数计数
    if (length(el) == 1 && is.numeric(el) && is.finite(el) && el >= 0 && abs(el - round(el)) < 1e-8) {
      return(as.integer(round(el)))
    }
    # 常见：list-column 里存放的是一个原子向量（如 integer/numeric/character）
    if (is.atomic(el)) {
      return(sum(!is.na(el)))
    }
    # 退而求其次：是个 list，就取长度
    if (is.list(el)) {
      return(length(el))
    }
    NA_integer_
  }

  valid_mask <- with(
    results_df,
    !is.na(variance) & is.finite(variance) &
      !is.na(bic) & is.finite(bic) &
      !is.na(alpha_hat) & is.finite(alpha_hat)
  )

  results_with_weights <- results_df
  results_with_weights$weight <- NA_real_

  if (!any(valid_mask)) {
    warning("No rows have non-NA variance/bic/alpha_hat. Returning NA for BMA.")
    return(list(
      alpha_bma              = NA_real_,
      se_bma                 = NA_real_,
      results_with_weights   = results_with_weights,
      s_f_best               = if (!is.null(col_Sf)) NA else NULL,
      s_t_best               = if (!is.null(col_St)) NA else NULL,
      s_f_best_count         = if (!is.null(col_Sf)) NA_integer_ else NULL,
      s_t_best_count         = if (!is.null(col_St)) NA_integer_ else NULL,
      best_row_index         = NA_integer_
    ))
  }

  # —— 全局最优行（在 valid_mask 内 BIC 最小）——
  vr_valid <- results_df[valid_mask, , drop = FALSE]
  local_best_idx <- which.min(vr_valid$bic)
  global_indices <- which(valid_mask)
  best_row_index <- global_indices[local_best_idx]

  # —— 取最优行的 S_f / S_t（原值 + 基数）——
  s_f_best_raw <- if (!is.null(col_Sf)) results_df[[col_Sf]][[best_row_index]] else NULL
  s_t_best_raw <- if (!is.null(col_St)) results_df[[col_St]][[best_row_index]] else NULL
  s_f_best_count <- if (!is.null(col_Sf)) sf_count_at(results_df[[col_Sf]], best_row_index) else NA_integer_
  s_t_best_count <- if (!is.null(col_St)) sf_count_at(results_df[[col_St]], best_row_index) else NA_integer_

  # —— 若 |S_f|=0，则仅保留 |S_f|==0 的行参与 BMA；NA 视为未知，保守地剔除 ——
  effective_mask <- valid_mask
  if (!is.null(col_Sf) && isTRUE(!is.na(s_f_best_count) && s_f_best_count == 0L)) {
    # 为每一行计算 |S_f|
    sf_count_vec <- vapply(
      seq_len(nrow(results_df)),
      function(i) sf_count_at(results_df[[col_Sf]], i),
      integer(1)
    )
    keep_sf0 <- (!is.na(sf_count_vec) & sf_count_vec == 0L)
    effective_mask <- valid_mask & keep_sf0

    if (!any(effective_mask)) {
      warning("After filtering (|S_f|=0 -> keep only |S_f|==0), no rows remain. Returning NA.")
      return(list(
        alpha_bma              = NA_real_,
        se_bma                 = NA_real_,
        results_with_weights   = results_with_weights,
        s_f_best               = s_f_best_raw,
        s_t_best               = s_t_best_raw,
        s_f_best_count         = s_f_best_count,
        s_t_best_count         = s_t_best_count,
        best_row_index         = best_row_index
      ))
    }
  }

  # —— 在有效集合上计算 BIC 权重 ——
  vr <- results_df[effective_mask, , drop = FALSE]

  min_bic <- min(vr$bic)
  delta_bic <- vr$bic - min_bic
  exp_term <- exp(-0.5 * delta_bic)
  denom <- sum(exp_term)

  if (!is.finite(denom) || denom <= 0) {
    warning("Numerical issue computing BIC weights.")
    return(list(
      alpha_bma              = NA_real_,
      se_bma                 = NA_real_,
      results_with_weights   = results_with_weights,
      s_f_best               = s_f_best_raw,
      s_t_best               = s_t_best_raw,
      s_f_best_count         = s_f_best_count,
      s_t_best_count         = s_t_best_count,
      best_row_index         = best_row_index
    ))
  }

  weights <- exp_term / denom
  results_with_weights$weight[effective_mask] <- weights

  # BMA 计算
  alpha_bma <- sum(weights * vr$alpha_hat)
  within_model_var <- sum(weights * vr$variance)
  between_model_var <- sum(weights * (vr$alpha_hat - alpha_bma)^2)
  total_var <- within_model_var + between_model_var
  if (!is.finite(total_var) || total_var < 0) total_var <- NA_real_
  se_bma <- if (is.na(total_var)) NA_real_ else sqrt(total_var)

  list(
    alpha_bma              = alpha_bma,
    se_bma                 = se_bma,
    results_with_weights   = results_with_weights,
    s_f_best               = s_f_best_raw, # 原始集合（或已存计数）
    s_t_best               = s_t_best_raw,
    s_f_best_count         = s_f_best_count, # 基数
    s_t_best_count         = s_t_best_count, # 基数
    best_row_index         = best_row_index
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


cml_family_new_T <- function(
  a_values, b_values,
  beta_hat_exp, beta_hat_out,
  beta_sigma_exp, beta_sigma_out,
  n = 1000, p = 1,
  q = 1e-9,
  ratio_cols = c(2, 3),
  do_sign_test = TRUE,
  alpha_sig_level = 0.05,
  # —— 基线改为 overlap ——
  baseline_method = c("overlap", "grid"), # 默认 overlap
  baseline_q = 1e-9, # 仅在 grid 基线时用
  baseline_overlap_col = 1, # 调用 overlap 用哪一列的 beta_hat
  baseline_overlap_n = NULL, # 不设则用 n
  baseline_overlap_rho = 0, # 你的例子里用 0
  # —— 自举控制（“有效样本数”终止）——
  imbalance_boot_T = 200, # 若没设目标就按固定次数
  imbalance_target_eff = NULL, # 有效样本（>+<）目标
  imbalance_max_T = 10000, # 安全上限
  imbalance_batch = 1, # 批量自举个数
  verbose = TRUE
) {
  baseline_method <- match.arg(baseline_method)
  if (is.null(baseline_overlap_n)) baseline_overlap_n <- n

  a_user <- if (missing(a_values) || is.null(a_values)) NULL else a_values
  b_user <- if (missing(b_values) || is.null(b_values)) NULL else b_values

  .normalize_indices <- function(idx, n_rows) {
    if (is.null(idx)) {
      return(integer(0))
    }
    if (is.list(idx)) idx <- idx[[1]]
    if (is.character(idx) && length(idx) == 1L && grepl(",", idx)) {
      idx <- as.numeric(strsplit(idx, ",")[[1]])
    }
    if (is.logical(idx)) idx <- which(idx)
    idx <- as.integer(unique(idx))
    idx <- idx[is.finite(idx) & !is.na(idx) & idx >= 1L & idx <= n_rows]
    idx
  }
  .sd11 <- function(x) {
    if (is.matrix(x) || is.array(x)) {
      return(sqrt(x[1, 1]))
    }
    as.numeric(x)
  }

  n_snps <- nrow(beta_hat_exp)

  # 网格跑一次（当前 q 或 grid 基线时用）
  run_once_grid <- function(q_run, sel = NULL) {
    bhe <- if (is.null(sel)) beta_hat_exp else beta_hat_exp[sel, , drop = FALSE]
    bho <- if (is.null(sel)) beta_hat_out else beta_hat_out[sel, , drop = FALSE]
    bse <- if (is.null(sel)) beta_sigma_exp else beta_sigma_exp[sel]
    bso <- if (is.null(sel)) beta_sigma_out else beta_sigma_out[sel]

    n_rows <- nrow(bhe)
    a_eff <- if (is.null(sel)) {
      if (is.null(a_user)) seq_len(n_rows) else a_user
    } else {
      seq_len(n_rows)
    }
    b_eff <- if (is.null(sel)) {
      if (is.null(b_user)) 0:n_rows else b_user
    } else {
      0:n_rows
    }

    inv_bse <- lapply(bse, solve)

    grid_fit <- tune_cml_family_grid_fast(
      a_values = a_eff, b_values = b_eff,
      beta_hat_exp = bhe, beta_hat_out = bho,
      beta_sigma_exp = bse, beta_sigma_out = bso,
      n = n, p = p, q = q_run,
      inv_beta_sigma_exp_precomp = inv_bse
    )
    bw <- calculate_bic_weighted_estimates_fast(grid_fit)
    bw$q <- q_run
    bw$.__sel <- sel
    bw
  }

  # overlap 计算一次 alpha & se（全量或子样本都用）
  run_once_overlap <- function(sel = NULL) {
    row_idx <- if (is.null(sel)) seq_len(n_snps) else sel
    x_exp <- beta_hat_exp[row_idx, baseline_overlap_col]
    x_out <- beta_hat_out[row_idx, baseline_overlap_col]
    s_exp <- sapply(beta_sigma_exp[row_idx], .sd11)
    s_out <- sapply(beta_sigma_out[row_idx], .sd11)

    res <- mr_cML_Overlap(
      x_exp, x_out,
      s_exp, s_out,
      n = baseline_overlap_n, rho = baseline_overlap_rho
    )
    list(
      theta = unname(res$MA_BIC_theta),
      se = if (!is.null(res$MA_BIC_se)) unname(res$MA_BIC_se) else NA_real_
    )
  }

  # ========== 1) 先算“当前 q 的全量” ==========
  if (isTRUE(verbose)) message(sprintf("[当前-全量] q=%.6g 全量拟合", q))
  res_cur_full <- run_once_grid(q)

  # ========== 2) 决定“全量基线”的取法 ==========
  if (baseline_method == "overlap") {
    if (isTRUE(verbose)) message("[基线-全量] 使用 mr_cML_Overlap() 计算 MA_BIC_theta")
    ovl_full <- run_once_overlap(NULL)
    res_base_full <- list(
      alpha_bma = ovl_full$theta,
      se_bma = ovl_full$se,
      q = NA_real_, # overlap 基线没有 q
      results_with_weights = NULL,
      s_f_best = NULL, s_t_best = NULL,
      best_row_index = NA_integer_,
      .__sel = NULL
    )
  } else { # grid
    if (isTRUE(verbose)) message(sprintf("[基线-全量] grid 基线 q=%.6g", baseline_q))
    res_base_full <- run_once_grid(baseline_q)
  }
  alpha_baseline_full <- res_base_full$alpha_bma

  # ========== 3) 自举不平衡检验（每次子样本都“重算当次基线”） ==========
  imbalance_flag <- FALSE
  imbalance_message <- NULL
  imbalance_counts <- NULL
  imbalance_test <- NULL
  indices_used_all <- list()
  total_gt <- total_lt <- total_tie <- total_used <- total_invalid <- 0L

  if (isTRUE(do_sign_test)) {
    if (any(ratio_cols < 1) || any(ratio_cols > ncol(beta_hat_out)) ||
      any(ratio_cols > ncol(beta_hat_exp))) {
      warning("ratio_cols 超出矩阵列范围，跳过不平衡检验。")
    } else {
      target_eff <- if (is.null(imbalance_target_eff)) Inf else as.integer(imbalance_target_eff)

      if (isTRUE(verbose)) {
        if (is.finite(target_eff)) {
          message(sprintf(
            "[不平衡检验] 目标有效样本=%d，最大轮数=%d，batch=%d；基线=%s",
            target_eff, imbalance_max_T, imbalance_batch, baseline_method
          ))
        } else {
          message(sprintf(
            "[不平衡检验] 固定自举次数 T=%d，batch=%d；基线=%s",
            imbalance_boot_T, imbalance_batch, baseline_method
          ))
        }
      }

      t <- 0L
      while ((if (is.finite(target_eff)) (total_gt + total_lt) < target_eff else t < imbalance_boot_T) &&
        t < imbalance_max_T) {
        for (b in seq_len(imbalance_batch)) {
          t <- t + 1L
          sel <- sample.int(n_snps, n_snps, replace = TRUE)

          # 当前 q 的子样本（仍走 grid，因为你的当前模型在 grid 框架）
          res_sub_cur <- try(run_once_grid(q, sel = sel), silent = TRUE)
          if (inherits(res_sub_cur, "try-error")) next

          # 当次“基线”的子样本
          if (baseline_method == "overlap") {
            ovl_t <- try(run_once_overlap(sel), silent = TRUE)
            if (inherits(ovl_t, "try-error")) next
            alpha_baseline_t <- ovl_t$theta
          } else {
            res_sub_base <- try(run_once_grid(baseline_q, sel = sel), silent = TRUE)
            if (inherits(res_sub_base, "try-error")) next
            alpha_baseline_t <- res_sub_base$alpha_bma
          }

          idx_sub <- .normalize_indices(res_sub_cur$s_t_best, length(sel))
          if (length(idx_sub) == 0L) next
          idx_global <- sel[idx_sub]
          indices_used_all[[length(indices_used_all) + 1L]] <- idx_global

          make_ratio <- function(j) beta_hat_out[idx_global, j] / beta_hat_exp[idx_global, j]
          ratio <- unlist(lapply(ratio_cols, make_ratio), use.names = FALSE)

          valid <- is.finite(ratio) & !is.na(ratio) & is.finite(alpha_baseline_t) & !is.na(alpha_baseline_t)
          ratio_ok <- ratio[valid]

          total_gt <- total_gt + sum(ratio_ok > alpha_baseline_t)
          total_lt <- total_lt + sum(ratio_ok < alpha_baseline_t)
          total_tie <- total_tie + sum(ratio_ok == alpha_baseline_t)
          total_used <- total_used + length(ratio_ok)
          total_invalid <- total_invalid + sum(!valid)
        }

        if (isTRUE(verbose)) {
          goal <- if (is.finite(target_eff)) target_eff else imbalance_boot_T
          step <- max(1L, floor(goal / 10))
          if (t %% step == 0L) {
            message(sprintf(
              "  进度 t=%d: 有效(>+<)=%d, >alpha=%d, <alpha=%d, ties=%d",
              t, total_gt + total_lt, total_gt, total_lt, total_tie
            ))
          }
        }
      }

      n2 <- total_gt + total_lt
      imbalance_counts <- c(
        greater_sum = total_gt, less_sum = total_lt,
        ties_sum = total_tie, total_used_sum = total_used,
        invalid_sum = total_invalid, T_run = t
      )
      if (n2 > 0) {
        bt <- binom.test(total_gt, n2, p = 0.5, alternative = "two.sided")
        imbalance_test <- list(
          two_sided_p = bt$p.value,
          prop_greater_hat = as.numeric(bt$estimate),
          ci_95 = as.numeric(bt$conf.int),
          counts_used = c(greater = total_gt, less = total_lt, ties_excluded = total_tie)
        )
        if (bt$p.value < alpha_sig_level) {
          imbalance_flag <- TRUE
          imbalance_message <- sprintf(
            "不平衡（每次 DP 用 %s 基线；符号检验 p=%.4g < %.3f）",
            baseline_method, bt$p.value, alpha_sig_level
          )
          if (isTRUE(verbose)) message(imbalance_message)
        }
      } else {
        imbalance_test <- list(message = "全为平局（等于当次基线 alpha），无法做符号检验。")
      }
    }
  }

  # ========== 4) 不平衡 & q!=基线 时回退 ==========
  out <- res_cur_full
  fallback_to_baseline <- FALSE
  used_q_final <- q

  if (isTRUE(imbalance_flag) && !(baseline_method == "overlap" && isTRUE(is.na(q))) &&
    !(baseline_method == "grid" && isTRUE(all.equal(q, baseline_q)))) {
    fallback_to_baseline <- TRUE
    used_q_final <- if (baseline_method == "grid") baseline_q else NA_real_

    # 保留“原始当前值”
    out$raw_alpha_bma <- res_cur_full$alpha_bma
    out$raw_se_bma <- res_cur_full$se_bma
    out$raw_q <- res_cur_full$q
    out$raw_results_with_weights <- res_cur_full$results_with_weights
    out$raw_s_f_best <- res_cur_full$s_f_best
    out$raw_s_t_best <- res_cur_full$s_t_best
    out$raw_best_row_index <- res_cur_full$best_row_index

    # 用“基线”的 alpha / se 覆盖
    out$alpha_bma <- res_base_full$alpha_bma
    out$se_bma <- res_base_full$se_bma

    # 如果是 grid 基线，能替换更多结构化结果；overlap 基线就只换 alpha/se
    if (baseline_method == "grid") {
      out$results_with_weights <- res_base_full$results_with_weights
      out$s_f_best <- res_base_full$s_f_best
      out$s_t_best <- res_base_full$s_t_best
      out$best_row_index <- res_base_full$best_row_index
      out$q <- res_base_full$q
    }
  }

  # ========== 5) 附加信息 ==========
  out$alpha_from_baseline <- if (baseline_method == "overlap") {
    sprintf(
      "overlap(MA_BIC_theta; 列=%d; n=%s; rho=%s; 每次DP重算用于检验)",
      baseline_overlap_col, as.character(baseline_overlap_n), as.character(baseline_overlap_rho)
    )
  } else {
    sprintf("grid(baseline_q=%.6g, 每次DP重算用于检验)", baseline_q)
  }
  out$alpha_baseline_full <- alpha_baseline_full
  out$imbalance_flag <- imbalance_flag
  out$imbalance_message <- imbalance_message
  out$imbalance_counts <- imbalance_counts
  out$imbalance_test <- imbalance_test
  out$indices_used_list <- indices_used_all
  out$ratio_cols <- ratio_cols
  out$fallback_to_baseline <- fallback_to_baseline
  out$used_q_final <- used_q_final
  out$baseline_q <- if (baseline_method == "grid") baseline_q else NA_real_
  out$baseline_method <- baseline_method
  out$baseline_overlap_col <- baseline_overlap_col
  out$baseline_overlap_n <- baseline_overlap_n
  out$baseline_overlap_rho <- baseline_overlap_rho
  out$imbalance_boot_T <- imbalance_boot_T
  out$imbalance_target_eff <- imbalance_target_eff
  out$imbalance_max_T <- imbalance_max_T
  out$imbalance_batch <- imbalance_batch
  out
}


# ---- 包装器：固定跑一次基线 q=1e-9，再跑用户提供的一组 q（去重掉 1e-9） ----
cml_family_with_qs <- function(
  a_values, b_values,
  beta_hat_exp, beta_hat_out,
  beta_sigma_exp, beta_sigma_out,
  n = 1000, p = 1,
  q_vec = numeric(0), # 用户自选，如 c(1/3, 1e-2, 1e-3)
  ratio_cols = c(2, 3),
  do_sign_test = TRUE,
  alpha_sig_level = 0.05
) {
  # 先跑基线
  res_baseline <- cml_family_new(
    a_values, b_values,
    beta_hat_exp, beta_hat_out, beta_sigma_exp, beta_sigma_out,
    n = n, p = p, q = 1e-9,
    ratio_cols = ratio_cols, do_sign_test = do_sign_test,
    alpha_sig_level = alpha_sig_level
  )

  # 用户 q 列表（去重并去掉 1e-9）
  q_user <- unique(q_vec[is.finite(q_vec) & !is.na(q_vec)])
  q_user <- q_user[q_user != 1e-9]

  res_list <- list(baseline = res_baseline)
  if (length(q_user) > 0) {
    for (qq in q_user) {
      res_list[[paste0("q_", format(qq, digits = 6, scientific = TRUE))]] <-
        cml_family_new(
          a_values, b_values,
          beta_hat_exp, beta_hat_out, beta_sigma_exp, beta_sigma_out,
          n = n, p = p, q = qq,
          ratio_cols = ratio_cols, do_sign_test = do_sign_test,
          alpha_sig_level = alpha_sig_level
        )
    }
  }

  # 简要对比表（alpha_bma、se_bma、imbalance_flag）
  summary_df <- do.call(rbind, lapply(res_list, function(x) {
    data.frame(
      q = x$q,
      alpha_bma = x$alpha_bma,
      se_bma = x$se_bma,
      imbalance_flag = isTRUE(x$imbalance_flag),
      imbalance_p = if (!is.null(x$imbalance_test) && !is.null(x$imbalance_test$two_sided_p)) {
        x$imbalance_test$two_sided_p
      } else {
        NA_real_
      }
    )
  }))
  rownames(summary_df) <- names(res_list)

  list(
    results = res_list,
    summary = summary_df
  )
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
  T = 100, # bootstrap / DP 次数
  n = 1000,
  p = 1,
  q = 1 / 3, # 主分析的 q
  verbose = TRUE
) {
  # ——— 基础与默认网格 ———
  n_snps <- nrow(beta_hat_exp)
  if (missing(a_values) || is.null(a_values)) a_values <- seq_len(n_snps)
  if (missing(b_values) || is.null(b_values)) b_values <- 0:n_snps

  as_num1 <- function(x) suppressWarnings(as.numeric(x)[1])

  if (isTRUE(verbose)) {
    message(sprintf("[主分析 q] = %.6g; n_snps = %d; T = %d", q, n_snps, T))
  }

  # ——— 1) 全数据拟合（主 q）———
  if (isTRUE(verbose)) message("全数据拟合：主 q")
  fit_full <- cml_family_new(
    a_values = a_values, b_values = b_values,
    beta_hat_exp = beta_hat_exp, beta_hat_out = beta_hat_out,
    beta_sigma_exp = beta_sigma_exp, beta_sigma_out = beta_sigma_out,
    n = n, p = p, q = q
  )

  alpha_hat_main <- as_num1(fit_full$alpha_bma)
  se_main <- as_num1(fit_full$se_bma)

  # ——— 2) 预生成 bootstrap 抽样索引（同分布、成组）———
  # 保护性处理：确保 n_snps/T 是单个正整数
  T <- as.integer(T)
  if (!is.finite(n_snps) || n_snps < 1) {
    stop("n_snps 无效：请检查 beta_hat_exp 的行数。")
  }
  if (!is.finite(T) || T < 1) {
    stop("T 无效：必须为 >= 1 的整数。")
  }

  if (isTRUE(verbose)) message(sprintf("构建 bootstrap 抽样矩阵: T=%d, n_snps=%d", T, n_snps))
  idx_mat <- matrix(
    sample.int(n_snps, T * n_snps, replace = TRUE),
    nrow = T, ncol = n_snps
  )

  theta_list <- numeric(T)
  theta_se <- numeric(T)

  # ——— 3) bootstrap：每次拟合主 q ———
  if (isTRUE(verbose)) message("开始 bootstrap 重复拟合（主 q） ...")
  for (i in seq_len(T)) {
    sel <- idx_mat[i, ]

    sub_fit <- try(
      cml_family_new(
        a_values = a_values, b_values = b_values,
        beta_hat_exp = beta_hat_exp[sel, , drop = FALSE],
        beta_hat_out = beta_hat_out[sel, , drop = FALSE],
        beta_sigma_exp = beta_sigma_exp[sel],
        beta_sigma_out = beta_sigma_out[sel],
        n = n, p = p, q = q
      ),
      silent = TRUE
    )

    if (!inherits(sub_fit, "try-error")) {
      theta_list[i] <- as_num1(sub_fit$alpha_bma)
      theta_se[i] <- as_num1(sub_fit$se_bma)
    } else {
      theta_list[i] <- NA_real_
      theta_se[i] <- NA_real_
    }

    if (isTRUE(verbose) && (i %% max(1, floor(T / 10)) == 0)) {
      message(sprintf("  进度: %d / %d 完成", i, T))
    }
  }

  # ——— 4) DP 合成（仅主 q）———
  eps <- 1e-12
  good_mask <- is.finite(theta_list)

  if (sum(good_mask) >= 2) {
    theta_var <- stats::var(theta_list[good_mask])
    theta_sd <- sqrt(theta_var)
  } else {
    theta_var <- NA_real_
    theta_sd <- NA_real_
  }

  mean_theta_se <- mean(theta_se, na.rm = TRUE)
  var_theta_se <- stats::var(theta_se, na.rm = TRUE)

  # z 检验：比较 bootstrap 的散度(theta_sd) 与 平均单次SE(mean_theta_se)
  z_num <- mean_theta_se - theta_sd
  z_den <- sqrt(
    var_theta_se + if (is.finite(theta_var) && sum(good_mask) > 1) 2 / (sum(good_mask) - 1) * theta_var^2 else 0
  )
  z <- abs(z_num / z_den)
  z_p <- stats::pnorm(z, lower.tail = FALSE)

  alpha_final <- alpha_hat_main
  se_final <- NA_real_
  p_final <- NA_real_


  if (is.finite(se_main) && is.finite(theta_sd)) {
    if (se_main > theta_sd) {
      if (z_p < 0.05) {
        se_candidates <- c(se_main, res$dp_diag$theta_sd)
        se_candidates <- se_candidates[is.finite(se_candidates)]
        if (length(se_candidates) == 0L) {
          se_final <- NA_real_
          p_final <- NA_real_
        } else {
          se_final <- max(se_candidates) # 保守取大
          p_final <- 2 * stats::pnorm(abs(alpha_hat_main / se_final), lower.tail = FALSE)
        }
      } else {
        # 以全数据 SE 为准
        se_final <- se_main
        p_final <- 2 * stats::pnorm(abs(alpha_hat_main / se_main), lower.tail = FALSE)
      }
    } else {
      if (z_p < 0.05) {
        # 以 bootstrap SD 为准
        se_final <- theta_sd
        p_final <- 2 * stats::pnorm(abs(alpha_hat_main / theta_sd), lower.tail = FALSE)
      } else {
        # 保守取大（按你的原逻辑，这里保持与原实现一致）
        se_final <- theta_sd
        p_final <- 2 * stats::pnorm(abs(alpha_hat_main / se_main), lower.tail = FALSE)
      }
    }
  }

  # ——— 5) 返回（仅主分析）———
  list(
    # 主 q 的 DP 合成结果
    alpha_final = alpha_final,
    se_final = se_final,
    p_final = p_final,

    # 全数据点估计（便于复核）
    full_main = list(
      q = q,
      alpha_bma = alpha_hat_main,
      se_bma = se_main,
      obj = fit_full
    ),

    # bootstrap 样本（主 q）
    boot_main = list(
      theta = theta_list,
      se    = theta_se,
      idx   = idx_mat
    ),

    # 诊断/中间量
    dp_diag = list(
      theta_sd      = theta_sd,
      mean_theta_se = mean_theta_se,
      var_theta_se  = var_theta_se,
      z             = z,
      z_p           = z_p,
      n_boot_ok     = sum(good_mask)
    )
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

# 基准 = mr_cML_Overlap(... )$MA_BIC_theta（全量数据一次性）
# 与不同 q 的 alpha_bma（DP 抽样得到的分布）做比较与检验
MRcML_compare_q_to_overlap_baseline <- function(
  beta_hat_exp, # 矩阵/数据框，行=SNP，列=曝光通道(取你需要的那列)
  beta_hat_out, # 矩阵/数据框，行=SNP，列=结局通道(取你需要的那列)
  beta_sigma_exp, # 向量或列表：每个 SNP 的 1x1/2x2 协方差矩阵；会取 sqrt(mat[1,1])
  beta_sigma_out, # 同上
  a_values = NULL,
  b_values = NULL,
  T = 200, # DP 次数
  n = 40000, p = 1,
  q_trend = c(1e-1, 1e-2, 1e-3),
  seed = NULL,
  plot_type = c("density", "violin"),
  verbose = TRUE
) {
  plot_type <- match.arg(plot_type)

  # --- 基础检查与整理 ---
  beta_hat_exp <- as.matrix(beta_hat_exp)
  beta_hat_out <- as.matrix(beta_hat_out)
  stopifnot(nrow(beta_hat_exp) == nrow(beta_hat_out))

  # 允许输入为 list/向量：统一成数值 SE 向量
  to_se_vec <- function(x) {
    if (is.list(x)) {
      sapply(x, function(mat) sqrt(mat[1, 1]))
    } else {
      as.numeric(x)
    }
  }
  sigma_vector_exp <- to_se_vec(beta_sigma_exp)
  sigma_vector_out <- to_se_vec(beta_sigma_out)
  stopifnot(
    length(sigma_vector_exp) == nrow(beta_hat_exp),
    length(sigma_vector_out) == nrow(beta_hat_out)
  )

  n_snps <- nrow(beta_hat_exp)
  if (is.null(a_values)) a_values <- seq_len(n_snps)
  if (is.null(b_values)) b_values <- 0:n_snps
  if (!is.null(seed)) set.seed(seed)

  # --- 1) 全量 Overlap 基准 ---
  if (isTRUE(verbose)) message("计算基准（全量 Overlap）：mr_cML_Overlap(... )$MA_BIC_theta")
  ov_full <- mr_cML_Overlap(
    b_exp = beta_hat_exp[, 1],
    b_out = beta_hat_out[, 1],
    se_exp = sigma_vector_exp,
    se_out = sigma_vector_out,
    n = n
  )
  baseline <- as.numeric(ov_full$MA_BIC_theta)[1]
  if (!is.finite(baseline)) stop("mr_cML_Overlap 全量基准的 MA_BIC_theta 不是有限数。")

  # --- 2) 预生成 DP 抽样索引（有放回） ---
  n_draw <- max(a_values)
  stopifnot(n_draw >= 1L, n_draw <= n_snps, n_draw == as.integer(n_draw))
  if (isTRUE(verbose)) {
    message(sprintf("构建 DP 抽样索引: T=%d, n_snps=%d, n_draw=%d", T, n_snps, n_draw))
  }
  idx_mat <- matrix(sample.int(n_snps, T * n_draw, replace = TRUE), nrow = T, ncol = n_draw)

  # --- 3) 为每个 q 计算 alpha_bma；同时为每个子样本计算 Overlap ---
  q_labels <- paste0("q=", format(q_trend, scientific = TRUE))
  alpha_mat <- matrix(NA_real_, nrow = T, ncol = length(q_trend), dimnames = list(NULL, q_labels))
  overlap_dp <- rep(NA_real_, T) # 每个 DP 子样本一条 Overlap 结果（与 q 无关）

  for (i in seq_len(T)) {
    sel <- idx_mat[i, ]

    # 3a) 该子样本的 Overlap
    ov_i <- try(
      mr_cML_Overlap(
        b_exp = beta_hat_exp[sel, 1, drop = TRUE],
        b_out = beta_hat_out[sel, 1, drop = TRUE],
        se_exp = sigma_vector_exp[sel],
        se_out = sigma_vector_out[sel],
        n = n
      ),
      silent = TRUE
    )
    if (!inherits(ov_i, "try-error")) {
      overlap_dp[i] <- suppressWarnings(as.numeric(ov_i$MA_BIC_theta)[1])
    }

    # 3b) 该子样本上不同 q 的 cML-BMA
    for (j in seq_along(q_trend)) {
      qj <- q_trend[j]
      fit <- try(
        cml_family_new(
          a_values = a_values, b_values = b_values,
          beta_hat_exp = beta_hat_exp[sel, , drop = FALSE],
          beta_hat_out = beta_hat_out[sel, , drop = FALSE],
          beta_sigma_exp = beta_sigma_exp[sel],
          beta_sigma_out = beta_sigma_out[sel],
          n = n, p = p, q = qj
        ),
        silent = TRUE
      )
      if (!inherits(fit, "try-error")) {
        alpha_mat[i, j] <- suppressWarnings(as.numeric(fit$alpha_bma)[1])
      }
    }

    if (isTRUE(verbose) && (i %% max(1, floor(T / 10)) == 0)) {
      message(sprintf("  进度: %d / %d", i, T))
    }
  }

  # --- 4) 统计：两类比较 ---
  tests_vs_baseline <- vector("list", length(q_trend)) # alpha_bma(q) vs 全量 baseline
  tests_paired_dp <- vector("list", length(q_trend)) # alpha_bma(q) vs 同子样本 overlap_dp（配对）

  names(tests_vs_baseline) <- q_labels
  names(tests_paired_dp) <- q_labels

  for (j in seq_along(q_trend)) {
    x <- alpha_mat[, j]
    ok1 <- is.finite(x)
    # 4a) 与全量基准的单样本均值检验
    if (sum(ok1) >= 2) {
      t_res <- stats::t.test(x[ok1], mu = baseline)
      w_res <- try(stats::wilcox.test(x[ok1], mu = baseline, exact = FALSE), silent = TRUE)
      tests_vs_baseline[[j]] <- list(
        n_eff = sum(ok1),
        mean_alpha = mean(x[ok1]),
        baseline = baseline,
        mean_diff = mean(x[ok1] - baseline),
        t_test = list(
          statistic = unname(t_res$statistic),
          p_value = unname(t_res$p.value),
          conf_int = unname(t_res$conf.int),
          estimate = unname(t_res$estimate),
          method = t_res$method
        ),
        wilcoxon = if (!inherits(w_res, "try-error")) {
          list(statistic = unname(w_res$statistic), p_value = unname(w_res$p.value), method = w_res$method)
        } else {
          list(statistic = NA_real_, p_value = NA_real_, method = "Wilcoxon failed")
        }
      )
    } else {
      tests_vs_baseline[[j]] <- list(
        n_eff = sum(ok1),
        mean_alpha = if (any(ok1)) mean(x[ok1]) else NA_real_,
        baseline = baseline,
        mean_diff = NA_real_,
        t_test = list(statistic = NA_real_, p_value = NA_real_, conf_int = c(NA_real_, NA_real_), estimate = NA_real_, method = "Insufficient data"),
        wilcoxon = list(statistic = NA_real_, p_value = NA_real_, method = "Insufficient data")
      )
    }

    # 4b) 与同子样本 Overlap 的配对检验
    y <- overlap_dp
    ok2 <- is.finite(x) & is.finite(y)
    if (sum(ok2) >= 2) {
      # 配对 t 检验与配对 Wilcoxon（符号秩）检验
      t_pair <- stats::t.test(x[ok2], y[ok2], paired = TRUE)
      w_pair <- try(stats::wilcox.test(x[ok2], y[ok2], paired = TRUE, exact = FALSE), silent = TRUE)
      tests_paired_dp[[j]] <- list(
        n_pair = sum(ok2),
        mean_alpha = mean(x[ok2]),
        mean_overlap = mean(y[ok2]),
        mean_diff = mean(x[ok2] - y[ok2]),
        t_test = list(
          statistic = unname(t_pair$statistic),
          p_value = unname(t_pair$p.value),
          conf_int = unname(t_pair$conf.int),
          estimate = unname(t_pair$estimate), # 配对差的均值
          method = t_pair$method
        ),
        wilcoxon = if (!inherits(w_pair, "try-error")) {
          list(statistic = unname(w_pair$statistic), p_value = unname(w_pair$p.value), method = w_pair$method)
        } else {
          list(statistic = NA_real_, p_value = NA_real_, method = "Wilcoxon failed")
        }
      )
    } else {
      tests_paired_dp[[j]] <- list(
        n_pair = sum(ok2),
        mean_alpha = if (any(ok2)) mean(x[ok2]) else NA_real_,
        mean_overlap = if (any(ok2)) mean(y[ok2]) else NA_real_,
        mean_diff = NA_real_,
        t_test = list(statistic = NA_real_, p_value = NA_real_, conf_int = c(NA_real_, NA_real_), estimate = NA_real_, method = "Insufficient data"),
        wilcoxon = list(statistic = NA_real_, p_value = NA_real_, method = "Insufficient data")
      )
    }
  }

  # --- 5) 作图数据：同分面展示 cML-BMA 与 Overlap；并加全量基准虚线 ---
  if (!requireNamespace("ggplot2", quietly = TRUE)) stop("需要安装 ggplot2")
  library(ggplot2)

  # 长表：每个 q 下有两行方法（cML-BMA、Overlap）
  plot_df <- do.call(rbind, lapply(seq_along(q_trend), function(j) {
    data.frame(
      iter = seq_len(T),
      value = c(alpha_mat[, j], overlap_dp),
      method = factor(rep(c("cML-BMA", "Overlap"), each = T), levels = c("cML-BMA", "Overlap")),
      q_lab = factor(rep(q_labels[j], times = 2 * T), levels = q_labels)
    )
  }))

  if (plot_type == "density") {
    p <- ggplot(plot_df, aes(x = value, linetype = method)) +
      geom_density(na.rm = TRUE) +
      geom_vline(xintercept = baseline, linetype = 2) +
      facet_wrap(~q_lab, scales = "free_y") +
      labs(
        x = expression(theta),
        y = "density",
        title = "DP 子样本：cML-BMA vs Overlap 的分布（每列为一个 q）；虚线 = 全量 Overlap 基准"
      ) +
      theme_bw(base_size = 12)
  } else {
    p <- ggplot(plot_df, aes(x = method, y = value)) +
      geom_violin(trim = FALSE, na.rm = TRUE) +
      geom_boxplot(width = 0.18, outlier.shape = NA, na.rm = TRUE) +
      geom_hline(yintercept = baseline, linetype = 2) +
      facet_wrap(~q_lab, scales = "free_y") +
      labs(
        x = NULL,
        y = expression(theta),
        title = "DP 子样本：cML-BMA vs Overlap 的分布（每列为一个 q）；虚线 = 全量 Overlap 基准"
      ) +
      theme_bw(base_size = 12)
  }

  # --- 返回 ---
  list(
    baseline_overlap = baseline, # 标量：全量 Overlap MA_BIC_theta
    overlap_dp = overlap_dp, # 长度 T：每个子样本的 Overlap 估计
    alphas = alpha_mat, # T x |q|：每个 q 的 cML-BMA
    q_trend = q_trend,
    tests_vs_baseline = tests_vs_baseline, # alpha_bma(q) vs 全量基准
    tests_paired_dp = tests_paired_dp, # alpha_bma(q) vs 同子样本 Overlap（配对）
    plot = p,
    long = plot_df # 作图用长表：列含 iter,value,method,q_lab
  )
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
      plot.title       = ggplot2::element_text(face = "bold"),
      axis.title       = ggplot2::element_text(face = "bold")
    )

  ########## 图1: theta_list 的分布 ##########
  x <- core_res$boot_main$theta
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
  a_tbl <- core_res$full_main$obj$results_with_weights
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

# 依赖：ggplot2（仅在需要画图时）
# install.packages("ggplot2")

track_alpha_bma_over_q <- function(
  a_values, b_values,
  beta_hat_exp, beta_hat_out,
  beta_sigma_exp, beta_sigma_out,
  n = 40000, p = 1,
  q_open_interval = c(1e-4, 0.5), # 开区间 (a, b)，要求 0 < a < b < 1
  n_points = 20, # 采样点个数（不含端点）
  scale = c("log", "linear"), # q 的采样刻度
  make_plot = TRUE, # 是否输出折线图
  verbose = TRUE # 是否打印进度
) {
  scale <- match.arg(scale)

  stopifnot(length(q_open_interval) == 2)
  a <- q_open_interval[1]
  b <- q_open_interval[2]
  if (!(is.finite(a) && is.finite(b) && a > 0 && b < 1 && a < b)) {
    stop("q_open_interval 必须满足 0 < a < b < 1 且为有限数。")
  }
  if (n_points < 1) stop("n_points 必须 >= 1。")

  # 在开区间 (a, b) 内采样（严格排除端点）
  if (scale == "linear") {
    grid_all <- seq(a, b, length.out = n_points + 2L)
    q_grid <- grid_all[-c(1L, length(grid_all))] # 去除端点
  } else {
    # 对数间隔：在 log 尺度上等距，再映射回原尺度；同样去除端点
    log_a <- log(a)
    log_b <- log(b)
    grid_all <- exp(seq(log_a, log_b, length.out = n_points + 2L))
    q_grid <- grid_all[-c(1L, length(grid_all))]
  }

  # 为了“随着 q 降低”便于观察，按 q 从大到小排序
  q_grid <- sort(q_grid, decreasing = TRUE)

  # 逐点评估
  out <- vector("list", length(q_grid))
  any_error <- FALSE
  for (i in seq_along(q_grid)) {
    q_i <- q_grid[i]
    if (verbose) message(sprintf("[%.0f%%] q=%.6g", 100 * i / length(q_grid), q_i))
    res <- try(
      cml_family_new(
        a_values, b_values,
        beta_hat_exp, beta_hat_out,
        beta_sigma_exp, beta_sigma_out,
        n = n, p = p, q = q_i
      ),
      silent = TRUE
    )
    if (inherits(res, "try-error")) {
      any_error <- TRUE
      out[[i]] <- data.frame(
        q = q_i,
        alpha_bma = NA_real_,
        se_bma = NA_real_,
        z = NA_real_,
        p_value = NA_real_,
        error = TRUE,
        msg = as.character(res)
      )
    } else {
      alpha <- res$alpha_bma
      se <- res$se_bma
      z <- alpha / se
      pval <- 2 * pnorm(abs(z), lower.tail = FALSE)
      out[[i]] <- data.frame(
        q = q_i,
        alpha_bma = alpha,
        se_bma = se,
        z = z,
        p_value = pval,
        error = FALSE,
        msg = NA_character_
      )
    }
  }

  df <- do.call(rbind, out)

  # 画图（上：alpha_bma vs q；下：-log10(p) vs q）
  plots <- NULL
  if (make_plot) {
    if (!requireNamespace("ggplot2", quietly = TRUE)) {
      stop("需要 ggplot2 来画图：install.packages('ggplot2')")
    }

    library(ggplot2)

    p1 <- ggplot(df, aes(x = q, y = alpha_bma)) +
      geom_line() +
      geom_point() +
      labs(
        x = "q", y = "alpha_bma",
        title = "alpha_bma 随 q（从大到小）变化"
      ) +
      theme_minimal()

    p2 <- ggplot(df, aes(x = q, y = -log10(p_value))) +
      geom_line() +
      geom_point() +
      labs(
        x = "q", y = expression(-log[10](p)),
        title = "显著性强度（-log10 p）随 q 变化"
      ) +
      theme_minimal()

    if (scale == "log") {
      p1 <- p1 + scale_x_log10()
      p2 <- p2 + scale_x_log10()
    }

    # 简单返回列表，便于用户自行排版
    plots <- list(alpha_plot = p1, p_plot = p2)
  }

  if (any_error && verbose) {
    message("注意：部分 q 评估报错（已在结果表中标注 error=TRUE 并保留错误信息 msg）。")
  }

  return(list(
    q_grid = q_grid,
    summary = df, # 含 q, alpha_bma, se_bma, z, p_value
    plots = plots
  ))
}




.normalize_indices <- function(idx, n_rows) {
  if (is.null(idx)) {
    return(integer(0))
  }
  # 若是 list 只取第一个元素（常见每次只需一个最优集合）
  if (is.list(idx)) idx <- idx[[1]]
  # 若是字符形如 "1,3,5" -> 转为数字
  if (is.character(idx) && length(idx) == 1L && grepl(",", idx)) {
    idx <- as.numeric(strsplit(idx, ",")[[1]])
  }
  # 逻辑向量 -> which
  if (is.logical(idx)) idx <- which(idx)
  # 数值向量清洗
  idx <- as.integer(unique(idx))
  idx <- idx[is.finite(idx) & !is.na(idx) & idx >= 1L & idx <= n_rows]
  idx
}

# 基础：用给定索引集合 idx（用于两列拼接），与给定 alpha 统计 >,<,= 并做符号检验
compare_ratio_to_alpha_by_indices <- function(beta_hat_out, beta_hat_exp,
                                              alpha, idx,
                                              cols = c(2, 3),
                                              do_sign_test = TRUE) {
  stopifnot(length(alpha) == 1, is.finite(alpha) || is.na(alpha))
  stopifnot(all(cols >= 1), all(cols <= ncol(beta_hat_out)), all(cols <= ncol(beta_hat_exp)))

  n_rows <- nrow(beta_hat_out)
  idx <- .normalize_indices(idx, n_rows)

  if (length(idx) == 0) {
    return(list(
      message = "索引集合为空，未进行比较。",
      counts  = c(greater = 0, less = 0, equal = 0, total_used = 0, invalid = 0)
    ))
  }

  # 计算 ratio: 按给定两列分别取 idx，再拼接
  make_ratio <- function(j) beta_hat_out[idx, j] / beta_hat_exp[idx, j]
  ratio <- unlist(lapply(cols, make_ratio), use.names = FALSE)

  # 过滤非法值
  valid <- is.finite(ratio) & !is.na(ratio) & is.finite(alpha) & !is.na(alpha)
  ratio_ok <- ratio[valid]

  n_gt <- sum(ratio_ok > alpha)
  n_lt <- sum(ratio_ok < alpha)
  n_eq <- sum(ratio_ok == alpha)

  res_counts <- c(
    greater = n_gt, less = n_lt, equal = n_eq,
    total_used = length(ratio_ok), invalid = sum(!valid)
  )

  # 可选：符号检验（忽略等于 alpha 的平局）
  test_out <- NULL
  if (isTRUE(do_sign_test)) {
    x <- ratio_ok[ratio_ok != alpha]
    n_gt2 <- sum(x > alpha)
    n_lt2 <- sum(x < alpha)
    n2 <- n_gt2 + n_lt2
    if (n2 > 0) {
      bt <- binom.test(n_gt2, n2, p = 0.5, alternative = "two.sided")
      test_out <- list(
        two_sided_p = bt$p.value,
        prop_greater_hat = as.numeric(bt$estimate),
        ci_95 = as.numeric(bt$conf.int),
        counts_used = c(greater = n_gt2, less = n_lt2, ties_excluded = length(ratio_ok) - n2)
      )
    } else {
      test_out <- list(message = "全为平局（等于 alpha），无法做符号检验。")
    }
  }

  list(
    counts = res_counts,
    alpha = alpha,
    indices_used = idx,
    ratios_used = ratio_ok,
    sign_test = test_out
  )
}

# 便捷包装：直接使用 test$alpha_bma 与 test_2$s_t_best
compare_using_tests <- function(beta_hat_out, beta_hat_exp, test, test_2,
                                cols = c(2, 3), do_sign_test = TRUE) {
  alpha <- test$alpha_bma
  idx <- test_2$s_t_best
  compare_ratio_to_alpha_by_indices(beta_hat_out, beta_hat_exp,
    alpha = alpha, idx = idx,
    cols = cols, do_sign_test = do_sign_test
  )
}

# 需要：stats（基 R 自带）
MRcML_family_dp_compare_alpha_1 <- function(
  a_values, b_values,
  beta_hat_exp, beta_hat_out,
  beta_sigma_exp, beta_sigma_out,
  T = 100, # DP/Bootstrap 次数
  n = 1000, p = 1,
  q_main = 1 / 3, # 用户设定的 q
  q_compare = 1e-9, # 对照 q
  verbose = TRUE
) {
  as_num1 <- function(x) suppressWarnings(as.numeric(x)[1])

  # SNP 数量与默认 a/b 网格
  n_snps <- as.integer(nrow(beta_hat_exp))
  if (missing(a_values) || is.null(a_values)) a_values <- seq_len(n_snps)
  if (missing(b_values) || is.null(b_values)) b_values <- 0:n_snps

  if (isTRUE(verbose)) {
    message(sprintf(
      "[q_main]=%.6g vs [q_compare]=%.6g; T=%d; n_snps=%d",
      q_main, q_compare, T, n_snps
    ))
    message("全数据拟合（两种 q）...")
  }

  # 全量拟合（参考，不参与计数）
  fit_full_main <- cml_family_new(
    a_values = a_values, b_values = b_values,
    beta_hat_exp = beta_hat_exp, beta_hat_out = beta_hat_out,
    beta_sigma_exp = beta_sigma_exp, beta_sigma_out = beta_sigma_out,
    n = n, p = p, q = q_main
  )
  fit_full_cmp <- cml_family_new(
    a_values = a_values, b_values = b_values,
    beta_hat_exp = beta_hat_exp, beta_hat_out = beta_hat_out,
    beta_sigma_exp = beta_sigma_exp, beta_sigma_out = beta_sigma_out,
    n = n, p = p, q = q_compare
  )
  s_f <- fit_full_main$s_f_best
  s_t <- fit_full_main$s_t_best
  a <- intersect(s_f, s_t)
  beta_hat_exp <- beta_hat_exp[a, ]
  beta_hat_out <- beta_hat_out[a, ]
  beta_sigma_exp <- beta_sigma_exp[a]
  beta_sigma_out <- beta_sigma_out[a]

  n_snps <- nrow(beta_hat_exp)
  # 预生成同一套 bootstrap 索引（成对）
  if (isTRUE(verbose)) message("构建 bootstrap 抽样索引矩阵...")
  idx_mat <- matrix(
    sample.int(n_snps, T * n_snps, replace = TRUE),
    nrow = T, ncol = n_snps
  )

  # 容器
  alpha_main <- se_main <- alpha_cmp <- se_cmp <- rep(NA_real_, T)

  # 主循环
  if (isTRUE(verbose)) message("开始 DP/Bootstrap 抽样逐次拟合（双 q 同索引）...")
  for (i in seq_len(T)) {
    sel <- idx_mat[i, ]

    # q_main
    fit_m <- try(cml_family_new(
      a_values = a_values, b_values = b_values,
      beta_hat_exp = beta_hat_exp[sel, , drop = FALSE],
      beta_hat_out = beta_hat_out[sel, , drop = FALSE],
      beta_sigma_exp = beta_sigma_exp[sel],
      beta_sigma_out = beta_sigma_out[sel],
      n = n, p = p, q = q_main
    ), silent = TRUE)
    if (!inherits(fit_m, "try-error")) {
      alpha_main[i] <- as_num1(fit_m$alpha_bma)
      se_main[i] <- as_num1(fit_m$se_bma)
    }

    # q_compare
    fit_c <- try(cml_family_new(
      a_values = a_values, b_values = b_values,
      beta_hat_exp = beta_hat_exp[sel, , drop = FALSE],
      beta_hat_out = beta_hat_out[sel, , drop = FALSE],
      beta_sigma_exp = beta_sigma_exp[sel],
      beta_sigma_out = beta_sigma_out[sel],
      n = n, p = p, q = q_compare
    ), silent = TRUE)
    if (!inherits(fit_c, "try-error")) {
      alpha_cmp[i] <- as_num1(fit_c$alpha_bma)
      se_cmp[i] <- as_num1(fit_c$se_bma)
    }

    if (isTRUE(verbose) && (i %% max(1, floor(T / 10)) == 0)) {
      message(sprintf(" 进度: %d / %d", i, T))
    }
  }
  results <- data.frame(
    x_1 = alpha_main,
    x_2 = alpha_cmp, se_1 = se_main,
    se_2 = se_cmp
  )

  return(results)
}




MRcML_family_dp_compare_alpha <- function(
  a_values,
  b_values,
  beta_hat_exp,
  beta_hat_out,
  beta_sigma_exp,
  beta_sigma_out,
  T = 100, # DP/Bootstrap 次数
  n = 1000,
  p = 1,
  q_main = 1 / 3, # 用户设定的 q
  q_compare = 1e-9, # 对照 q（MR-cML 极小 q）
  compare_metric = c("alpha", "z", "p"), # 比较 alpha_bma / z / p（p 用 -log10(p)）
  alpha_sig_level = 0.05, # 判据显著性水平
  # —— 新增：每轮 DP 只用少量 SNP 计算 ——
  dp_subset_k = NULL, # 例如 10；NULL 表示不裁剪
  dp_subset_strategy = c("unique", "without_replacement", "raw_head", "random"),
  verbose = TRUE
) {
  compare_metric <- match.arg(compare_metric)
  dp_subset_strategy <- match.arg(dp_subset_strategy)
  as_num1 <- function(x) suppressWarnings(as.numeric(x)[1])

  n_snps <- as.integer(nrow(beta_hat_exp))
  if (missing(a_values) || is.null(a_values)) a_values <- seq_len(n_snps)
  if (missing(b_values) || is.null(b_values)) b_values <- 0:n_snps

  # 规范化 k
  if (!is.null(dp_subset_k)) {
    dp_subset_k <- as.integer(dp_subset_k)
    if (!is.finite(dp_subset_k) || dp_subset_k <= 0) {
      warning("dp_subset_k 非法，已忽略（按全量运行）。")
      dp_subset_k <- NULL
    } else {
      dp_subset_k <- min(dp_subset_k, n_snps)
    }
  }

  if (isTRUE(verbose)) {
    msg1 <- sprintf(
      "[q_main]=%.6g vs [q_compare]=%.6g; T=%d; n_snps=%d",
      q_main, q_compare, T, n_snps
    )
    if (is.null(dp_subset_k)) {
      msg2 <- "DP 每轮使用全体自举样本（不裁剪）"
    } else {
      msg2 <- sprintf("DP 每轮仅使用 ≤ %d 个 SNP（strategy=%s）", dp_subset_k, dp_subset_strategy)
    }
    message(msg1)
    message(msg2)
    message("全数据拟合（两种 q）...")
  }

  # —— 全量拟合作为候选最终输出 ——
  fit_full_main <- cml_family_new(
    a_values = a_values, b_values = b_values,
    beta_hat_exp = beta_hat_exp, beta_hat_out = beta_hat_out,
    beta_sigma_exp = beta_sigma_exp, beta_sigma_out = beta_sigma_out,
    n = n, p = p, q = q_main
  )
  fit_full_cmp <- cml_family_new(
    a_values = a_values, b_values = b_values,
    beta_hat_exp = beta_hat_exp, beta_hat_out = beta_hat_out,
    beta_sigma_exp = beta_sigma_exp, beta_sigma_out = beta_sigma_out,
    n = n, p = p, q = q_compare
  )

  # —— 帮助函数：把一轮自举索引裁剪到 ≤ k ——
  reduce_indices <- function(sel_full, k) {
    # sel_full: 长度 n_snps 的有放回抽样索引
    if (is.null(k)) {
      return(sel_full)
    } # 不裁剪
    if (dp_subset_strategy == "unique") {
      u <- unique(sel_full)
      if (length(u) > k) {
        return(sort(sample(u, k, replace = FALSE)))
      } else {
        return(sort(u))
      }
    } else if (dp_subset_strategy == "without_replacement") {
      # 直接在 [1..n_snps] 上无放回抽样 k 个（不依赖 sel_full 的频次）
      return(sort(sample.int(n_snps, k, replace = FALSE)))
    } else if (dp_subset_strategy == "raw_head") {
      # 按 sel_full 出现顺序取前 k 个位置（包含重复），保持长度 ≤ k
      return(sel_full[seq_len(min(k, length(sel_full)))])
    } else { # "random"
      # 在 sel_full 内随机取 k 个位置（包含重复），保持来自该轮的“权重”频次
      return(sort(sample(sel_full, size = min(k, length(sel_full)), replace = FALSE)))
    }
  }

  # 容器
  alpha_main <- se_main <- alpha_cmp <- se_cmp <- rep(NA_real_, T)
  used_k_vec <- integer(T)

  if (isTRUE(verbose)) message("开始 DP/Bootstrap 抽样逐次拟合（双 q 同索引 + 可能裁剪）...")
  for (i in seq_len(T)) {
    # 先做标准有放回抽样
    sel_full <- sample.int(n_snps, n_snps, replace = TRUE)
    # 再根据策略压缩到 ≤ k
    sel_use <- reduce_indices(sel_full, dp_subset_k)
    used_k_vec[i] <- length(sel_use)

    # 针对子样本行数，重置 a/b 网格（避免索引错位）
    a_eff <- seq_len(used_k_vec[i])
    b_eff <- 0:used_k_vec[i]

    # q_main
    fit_m <- try(
      cml_family_new(
        a_values = a_eff, b_values = b_eff,
        beta_hat_exp = beta_hat_exp[sel_use, , drop = FALSE],
        beta_hat_out = beta_hat_out[sel_use, , drop = FALSE],
        beta_sigma_exp = beta_sigma_exp[sel_use],
        beta_sigma_out = beta_sigma_out[sel_use],
        n = n, p = p, q = q_main
      ),
      silent = TRUE
    )
    if (!inherits(fit_m, "try-error")) {
      alpha_main[i] <- as_num1(fit_m$alpha_bma)
      se_main[i] <- as_num1(fit_m$se_bma)
    }

    # q_compare
    fit_c <- try(
      cml_family_new(
        a_values = a_eff, b_values = b_eff,
        beta_hat_exp = beta_hat_exp[sel_use, , drop = FALSE],
        beta_hat_out = beta_hat_out[sel_use, , drop = FALSE],
        beta_sigma_exp = beta_sigma_exp[sel_use],
        beta_sigma_out = beta_sigma_out[sel_use],
        n = n, p = p, q = q_compare
      ),
      silent = TRUE
    )
    if (!inherits(fit_c, "try-error")) {
      alpha_cmp[i] <- as_num1(fit_c$alpha_bma)
      se_cmp[i] <- as_num1(fit_c$se_bma)
    }

    if (isTRUE(verbose) && (i %% max(1, floor(T / 10)) == 0)) {
      message(sprintf("  进度: %d / %d (本轮使用 %d SNP)", i, T, used_k_vec[i]))
    }
  }

  # —— 指标构造 ——
  metric_main <- metric_cmp <- rep(NA_real_, T)
  if (compare_metric == "alpha") {
    metric_main <- alpha_main
    metric_cmp <- alpha_cmp
  } else if (compare_metric == "z") {
    metric_main <- alpha_main / se_main
    metric_cmp <- alpha_cmp / se_cmp
  } else { # "p"
    p_main <- 2 * pnorm(abs(alpha_main / se_main), lower.tail = FALSE)
    p_cmp <- 2 * pnorm(abs(alpha_cmp / se_cmp), lower.tail = FALSE)
    metric_main <- -log10(p_main)
    metric_cmp <- -log10(p_cmp)
  }

  ok <- is.finite(metric_main) & is.finite(metric_cmp)
  x <- metric_main[ok]
  y <- metric_cmp[ok]
  n_pair <- length(x)

  per_iter <- data.frame(
    iter = seq_len(T),
    used_k = used_k_vec,
    alpha_main = alpha_main,
    se_main = se_main,
    alpha_cmp = alpha_cmp,
    se_cmp = se_cmp,
    metric_main = metric_main,
    metric_cmp = metric_cmp,
    diff = metric_main - metric_cmp,
    valid_pair = ok
  )

  # —— 计数与检验 ——
  greater <- sum(x > y)
  equal <- sum(x == y)
  less <- sum(x < y)
  prop_greater <- if (n_pair > 0) greater / n_pair else NA_real_

  gt_mask <- x > y
  lt_mask <- x < y
  n_strict <- sum(gt_mask | lt_mask)
  binom <- if (n_strict >= 1) {
    stats::binom.test(sum(gt_mask), n_strict, p = 0.5, alternative = "two.sided")
  } else {
    NULL
  }

  ttest_paired <- if (n_pair >= 2 && sd(x - y) > 0) stats::t.test(x, y, paired = TRUE) else NULL
  wilcox_paired <- if (n_pair >= 1 && sum(x != y) >= 1) suppressWarnings(stats::wilcox.test(x, y, paired = TRUE, exact = FALSE)) else NULL

  cmp_summary <- list(
    q_main = q_main,
    q_compare = q_compare,
    compare_metric = compare_metric,
    dp_subset_k = dp_subset_k,
    dp_subset_strategy = dp_subset_strategy,
    counts = list(
      T = T,
      n_valid_pairs = n_pair,
      greater = greater, equal = equal, less = less,
      prop_greater = prop_greater
    ),
    tests = list(
      sign_test = if (!is.null(binom)) {
        list(
          successes = unname(binom$statistic),
          trials = unname(binom$parameter),
          p_value = binom$p.value,
          conf_int = unname(binom$conf.int),
          estimate = unname(binom$estimate),
          method = binom$method
        )
      } else {
        list(method = "Binomial sign test 不适用（严格不等次数=0）")
      },
      ttest_paired = if (!is.null(ttest_paired)) {
        list(
          statistic = unname(ttest_paired$statistic),
          df = unname(ttest_paired$parameter),
          p_value = ttest_paired$p.value,
          mean_diff = mean(x - y),
          conf_int = unname(ttest_paired$conf_int),
          method = ttest_paired$method,
          n_pairs = n_pair
        )
      } else {
        list(method = "Paired t-test 不适用")
      },
      wilcoxon_paired = if (!is.null(wilcox_paired)) {
        list(
          statistic = unname(wilcox_paired$statistic),
          p_value = wilcox_paired$p.value,
          method = wilcox_paired$method,
          n_pairs = n_pair
        )
      } else {
        list(method = "Paired Wilcoxon 不适用")
      }
    ),
    full_fit = list(
      main = list(
        alpha_bma = as_num1(fit_full_main$alpha_bma),
        se_bma = as_num1(fit_full_main$se_bma),
        q = q_main,
        obj = fit_full_main
      ),
      compare = list(
        alpha_bma = as_num1(fit_full_cmp$alpha_bma),
        se_bma = as_num1(fit_full_cmp$se_bma),
        q = q_compare,
        obj = fit_full_cmp
      )
    )
  )

  # —— 决策：不通过则回退到 q_compare（MR-cML） ——
  sign_p <- if (!is.null(binom)) binom$p.value else NA_real_
  pass <- is.finite(sign_p) && (sign_p > alpha_sig_level)
  if (isTRUE(verbose)) {
    msg <- if (pass) {
      "[决策] 通过：采用 q_main 全量结果"
    } else {
      "[决策] 未通过：回退到 MR-cML (q_compare) 全量结果"
    }
    message(msg, sprintf(
      "（prop_greater=%.3f, sign_p=%s, alpha=%.3f）",
      prop_greater,
      ifelse(is.finite(sign_p), sprintf("%.4g", sign_p), "NA"),
      alpha_sig_level
    ))
  }

  final_fit <- if (pass) cmp_summary$full_fit$main else cmp_summary$full_fit$compare
  decision <- list(
    pass = pass,
    reason = list(
      prop_greater = prop_greater,
      sign_test_p = sign_p,
      alpha_sig_level = alpha_sig_level
    ),
    used_q = final_fit$q,
    used = if (pass) "q_main" else "q_compare(MR-cML)"
  )

  list(
    per_iteration = per_iter,
    summary = cmp_summary,
    decision = decision,
    final = list(
      alpha_bma = final_fit$alpha_bma,
      se_bma = final_fit$se_bma,
      q = final_fit$q,
      obj = final_fit$obj
    )
  )
}
