library(data.table)
library(dplyr)
library(MendelianRandomization)

plot_family_forest_pbars <- function(results_list,
                                     drop_codes = c("b"),
                                     star_index = FALSE) {
    stopifnot(is.list(results_list))

    if (!requireNamespace("ggplot2", quietly = TRUE)) stop("需要安装 ggplot2")
    if (!requireNamespace("dplyr", quietly = TRUE)) stop("需要安装 dplyr")
    if (!requireNamespace("forcats", quietly = TRUE)) stop("需要安装 forcats")
    if (!requireNamespace("cowplot", quietly = TRUE)) stop("需要安装 cowplot")

    library(ggplot2)
    library(dplyr)
    library(forcats)
    library(cowplot)

    # ---- 方法代码/标签/分组/配色 ----
    code_order <- c("a", "b", "c", "d", "e", "f")
    code_use <- setdiff(code_order, drop_codes)

    if (star_index) {
        method_labels <- c(
            "a" = "MRcML-family-MA*",
            "b" = "MRcML-family-DP",
            "c" = "MRcML-F",
            "d" = "MR-IVW-F",
            "e" = "MR-Egger-F",
            "f" = "MR-Lasso-F"
        )
    } else {
        method_labels <- c(
            "a" = "MRcML-family-MA",
            "b" = "MRcML-family-DP",
            "c" = "MRcML-F",
            "d" = "MR-IVW-F",
            "e" = "MR-Egger-F",
            "f" = "MR-Lasso-F"
        )
    }

    group_map <- c(
        "a" = "Family-3×3", "b" = "Family-3×3",
        "c" = "Family-F", "d" = "Family-F", "e" = "Family-F", "f" = "Family-F"
    )
    col_map <- c(
        "Family-3×3" = "#77bbdd",
        "Family-F" = "#eeb8c4"
    )

    # ---- 组装数据 ----
    rows <- lapply(code_use, function(k) {
        est <- results_list[[paste0(k, "_theta_point")]]
        se <- results_list[[paste0(k, "_theta_se")]]
        p <- results_list[[paste0(k, "_p_value")]]

        data.frame(
            Code = k,
            Method = method_labels[[k]],
            est = suppressWarnings(as.numeric(est)),
            se = suppressWarnings(as.numeric(se)),
            p = if (is.null(p)) NA_real_ else suppressWarnings(as.numeric(p)),
            stringsAsFactors = FALSE
        )
    })

    df <- dplyr::bind_rows(rows) %>%
        mutate(
            # 如果没给 p，就用 z 分布自己算双侧 p
            p = ifelse(
                is.na(p) &
                    is.finite(est) &
                    is.finite(se) &
                    se > 0,
                2 * pnorm(abs(est / se), lower.tail = FALSE),
                p
            ),
            ci_low = est - 1.96 * se,
            ci_high = est + 1.96 * se,
            nlog10p = ifelse(is.finite(p) & p > 0, -log10(p), NA_real_),
            Group = unname(group_map[Code]),
            Method = factor(Method, levels = unname(method_labels[code_use]))
        )

    df_plot <- df %>% filter(is.finite(est), is.finite(se))

    # ---- 左侧：点估计+CI 森林图 ----
    p_left <- ggplot(
        df_plot,
        aes(x = est, y = fct_rev(Method), color = Group)
    ) +
        geom_vline(
            xintercept = 0,
            linetype = "dashed", linewidth = 0.6, alpha = 0.6
        ) +
        geom_errorbarh(aes(xmin = ci_low, xmax = ci_high),
            height = 0.18, linewidth = 1
        ) +
        geom_point(size = 2.8, stroke = 0.2) +
        scale_color_manual(values = col_map, name = NULL) +
        labs(x = "point estimation", y = NULL) +
        theme_minimal(base_size = 12) +
        theme(
            panel.grid.major.y = element_blank(),
            legend.position = "none"
        )

    # ---- 右侧：-log10(p) 柱形图（保留 x 轴标题）----
    p_right <- ggplot(
        df_plot,
        aes(x = nlog10p, y = fct_rev(Method), fill = Group)
    ) +
        geom_col(width = 0.6, na.rm = TRUE) +
        geom_vline(
            xintercept = -log10(0.05),
            linetype = "dotted", linewidth = 0.7
        ) +
        scale_fill_manual(values = col_map, name = NULL) +
        labs(x = expression(-log[10](p)), y = NULL) +
        theme_minimal(base_size = 12) +
        theme(
            panel.grid.major.y = element_blank(),
            axis.title.y = element_blank(),
            axis.text.y = element_blank(),
            axis.ticks.y = element_blank(),
            legend.position = "bottom"
        )

    # ---- 提取公共图例 ----
    legend_g <- cowplot::get_legend(
        p_right + theme(legend.position = "bottom")
    )

    # 去掉图例版本
    p_left_nl <- p_left + theme(legend.position = "none")
    p_right_nl <- p_right + theme(legend.position = "none")

    # ---- 主体：左/右并排成一张整块森林图 (不含图例、不含标题) ----
    forest_body <- cowplot::plot_grid(
        p_left_nl,
        p_right_nl,
        nrow = 1,
        align = "h",
        axis = "tb",
        rel_widths = c(2.2, 1.6)
    )

    # 返回：主体 + 图例 分开给外层
    invisible(list(
        data = df,
        forest_body = forest_body, # 这就是“森林大整体”，可以当成一个图
        legend_grob = legend_g # 这个是公共粉/蓝图例
    ))
}

run_family_mr_analysis <- function(
  path_exp,
  path_out,
  p_threshold = 8,
  clump_window_kb = 1000,
  sample_size = 20000,
  p_param = 1,
  q_param = 1 / 3,
  dp_iterations = 100,
  assume_independent_if_missing = FALSE,
  verbose = TRUE,
  cache_dir = "./mr_cache",
  use_cache = TRUE,
  use_proxy = TRUE
) {
    # ========== 缓存相关函数 ==========
    generate_cache_key <- function(path_exp, path_out, p_threshold, clump_window_kb,
                                   sample_size, p_param, q_param, dp_iterations,
                                   assume_independent_if_missing,
                                   use_proxy) {
        # 把所有会影响推断结果的开关都写进 params，
        # 特别是 use_avgNTC_proxy / assume_independent_if_missing / use_proxy
        # 这样不同设定不会错误复用缓存
        exp_info <- file.info(path_exp)
        out_info <- file.info(path_out)
        params <- list(
            exp_path = path_exp,
            exp_mtime = exp_info$mtime,
            exp_size = exp_info$size,
            out_path = path_out,
            out_mtime = out_info$mtime,
            out_size = out_info$size,
            p_threshold = p_threshold,
            clump_window_kb = clump_window_kb,
            sample_size = sample_size,
            p_param = p_param,
            q_param = q_param,
            dp_iterations = dp_iterations,
            assume_independent_if_missing = assume_independent_if_missing,
            use_proxy = use_proxy
        )
        if (requireNamespace("digest", quietly = TRUE)) {
            cache_key <- digest::digest(params, algo = "md5")
        } else {
            cache_key <- paste0(
                basename(path_exp), "_",
                basename(path_out), "_",
                "p", p_threshold, "_",
                "w", clump_window_kb, "_",
                "n", sample_size, "_",
                "indep", assume_independent_if_missing, "_",
                "useprox", use_proxy, "_",
                format(Sys.time(), "%Y%m%d%H%M%S")
            )
        }
        return(cache_key)
    }

    save_cache <- function(results, cache_key, cache_dir) {
        if (!dir.exists(cache_dir)) dir.create(cache_dir, recursive = TRUE)
        cache_file <- file.path(cache_dir, paste0(cache_key, ".rds"))
        cache_data <- list(results = results, timestamp = Sys.time(), cache_key = cache_key)
        saveRDS(cache_data, cache_file)
        if (verbose) message(sprintf("\n[缓存] 结果已保存到: %s", cache_file))
        return(cache_file)
    }

    load_cache <- function(cache_key, cache_dir) {
        cache_file <- file.path(cache_dir, paste0(cache_key, ".rds"))
        if (file.exists(cache_file)) readRDS(cache_file) else NULL
    }

    # ========== 检查缓存 ==========
    if (use_cache) {
        cache_key <- generate_cache_key(
            path_exp, path_out, p_threshold, clump_window_kb,
            sample_size, p_param, q_param, dp_iterations,
            assume_independent_if_missing,
            use_proxy
        )
        if (verbose) message(sprintf("\n[缓存] 缓存键: %s", cache_key))
        cached_data <- load_cache(cache_key, cache_dir)
        if (!is.null(cached_data)) {
            if (verbose) {
                message("\n[缓存] 发现已有分析结果!")
                message(sprintf("  缓存时间: %s", cached_data$timestamp))
                message("  直接返回缓存结果，跳过分析")
            }
            cached_data$results$from_cache <- TRUE
            cached_data$results$cache_timestamp <- cached_data$timestamp
            return(cached_data$results) # 返回完整 final_results
        } else {
            if (verbose) message("\n[缓存] 未发现缓存，将执行新的分析...")
        }
    }

    # ========== 辅助函数 ==========
    make_mr_input <- function(bx, bxse, by, byse) {
        tryCatch(
            MendelianRandomization::mr_input(
                bx = as.vector(bx), bxse = as.vector(bxse),
                by = as.vector(by), byse = as.vector(byse)
            ),
            error = function(e) NULL
        )
    }

    distance_clump <- function(df,
                               chr_col = "chromosome",
                               pos_col = "pos",
                               snp_col = "SNP",
                               log10p_col = "direct_log10_P",
                               window_kb = 1000,
                               drop_na_score = TRUE,
                               verbose = TRUE) {
        stopifnot(all(c(chr_col, pos_col, snp_col, log10p_col) %in% names(df)))
        win <- as.integer(window_kb * 1000L)

        input_dt <- data.table::as.data.table(df)
        input_dt <- input_dt[!is.na(get(chr_col)) &
            !is.na(get(pos_col)) &
            !is.na(get(snp_col))]

        work <- data.table::copy(input_dt)
        work[, score := get(log10p_col)]
        if (drop_na_score) work[!is.finite(score), score := -Inf]

        work[, idx := .I]
        data.table::setorderv(work, cols = c("score", chr_col, pos_col), order = c(-1L, 1L, 1L))

        drop_flag <- rep(FALSE, nrow(work))
        keep_idx <- integer()

        for (i in seq_len(nrow(work))) {
            if (drop_flag[i]) next
            keep_idx <- c(keep_idx, work$idx[i])
            lead_chr <- work[[chr_col]][i]
            lead_pos <- work[[pos_col]][i]
            in_win <- (work[[chr_col]] == lead_chr) & (abs(work[[pos_col]] - lead_pos) <= win)
            drop_flag <- drop_flag | in_win
        }

        kept <- input_dt[keep_idx]
        data.table::setorderv(kept, cols = c(chr_col, pos_col), order = c(1L, 1L))
        if (verbose) {
            message(sprintf(
                "[distance_clump] 输入 %d，保留 %d，窗口 = %d kb（按 %s 最大优先）。",
                nrow(input_dt), nrow(kept), window_kb, log10p_col
            ))
        }
        return(tibble::as_tibble(kept[]))
    }

    make_sigma3_row <- function(row_df,
                                use_proxy = TRUE,
                                assume_indep = FALSE,
                                fallback_corr = -0.5) {
        # row_df: 单行数据框/列表
        # use_proxy: 是否允许用推导公式近似
        # assume_indep: 是否把缺的协方差设为0
        # fallback_corr: 兜底相关系数

        x <- as.list(row_df)

        # --- 1. 提取 standard errors ---
        d_se <- x$direct_SE
        pf_se <- x$paternal_SE
        pm_se <- x$maternal_SE

        # 提取平均 NTC 的 SE
        ntc_se <- x$avg_NTC_SE

        # 如果 ntc_se 缺失但有 r_pm，尝试补算一下（为了后续计算更加稳健）
        r_pm <- x$r_paternal_maternal
        if ((is.null(ntc_se) || is.na(ntc_se)) && !is.na(pf_se) && !is.na(pm_se) && !is.na(r_pm)) {
            ntc_se <- sqrt(0.25 * (pf_se^2 + pm_se^2 + 2 * r_pm * pf_se * pm_se))
        }

        v_d <- d_se^2
        v_pf <- pf_se^2
        v_pm <- pm_se^2

        # --- 2. Cov(paternal, maternal) ---
        c_pfpm <- if (!is.na(r_pm)) {
            r_pm * pf_se * pm_se
        } else {
            NA_real_
        }

        # --- 3. Cov(delta, paternal) / Cov(delta, maternal) ---
        # 先尝试直接读取
        c_dpf <- if (!is.null(x$r_direct_paternal) && !is.na(x$r_direct_paternal)) {
            x$r_direct_paternal * d_se * pf_se
        } else {
            NA_real_
        }

        c_dpm <- if (!is.null(x$r_direct_maternal) && !is.na(x$r_direct_maternal)) {
            x$r_direct_maternal * d_se * pm_se
        } else {
            NA_real_
        }

        # --- 4. 更加精准的 Proxy 计算 (基于相关系数相同假设) ---
        if (use_proxy && (is.na(c_dpf) || is.na(c_dpm))) {
            r_da <- x$r_direct_avg_NTC # Corr(delta, average NTC)

            # 情况 A: 有具体的 avg_NTC_SE 数据 -> 使用精确缩放公式
            if (!is.null(r_da) && !is.na(r_da) && !is.null(ntc_se) && !is.na(ntc_se) &&
                !is.na(pf_se) && pf_se > 0 && !is.na(pm_se) && pm_se > 0) {
                # === 修改重点 ===
                # 假设相关系数相同：rho_of = rho_om = rho_common
                # 推导公式：rho_common = r_da * (2 * SE_ntc) / (SE_p + SE_m)

                rho_common <- r_da * (2 * ntc_se) / (pf_se + pm_se)

                # 计算与父亲的协方差: Cov = rho * SE_d * SE_p
                if (is.na(c_dpf)) {
                    c_dpf <- rho_common * d_se * pf_se
                }

                # 计算与母亲的协方差: Cov = rho * SE_d * SE_m
                if (is.na(c_dpm)) {
                    c_dpm <- rho_common * d_se * pm_se
                }
            } else if (!is.null(r_da) && !is.na(r_da) && !is.na(r_pm)) {
                # 情况 B: 没有 avg_NTC_SE，退回到基于方差齐性假设的理论公式
                # 此时 rho_of = rho_om = r_da * sqrt(0.5*(1+r_pm))
                tmp <- 0.5 * (1 + r_pm)
                rho_est <- r_da * sqrt(tmp)

                if (is.na(c_dpf)) c_dpf <- rho_est * d_se * pf_se
                if (is.na(c_dpm)) c_dpm <- rho_est * d_se * pm_se
            }
        }

        # --- 5. assume_indep: 剩余 NA 直接设成0 ---
        if (assume_indep) {
            if (is.na(c_dpf)) c_dpf <- 0
            if (is.na(c_dpm)) c_dpm <- 0
            if (is.na(c_pfpm)) c_pfpm <- 0
        }

        # Fallback (最后防线，通常不会触发，除非上面逻辑全漏了)
        if (is.na(c_dpf) && !is.na(d_se) && !is.na(pf_se)) c_dpf <- fallback_corr * d_se * pf_se
        if (is.na(c_dpm) && !is.na(d_se) && !is.na(pm_se)) c_dpm <- fallback_corr * d_se * pm_se

        # --- 6. 组装 3x3 协方差矩阵 ---
        out_mat <- matrix(
            c(
                v_d, c_dpf, c_dpm,
                c_dpf, v_pf, c_pfpm,
                c_dpm, c_pfpm, v_pm
            ),
            nrow = 3, ncol = 3, byrow = TRUE,
            dimnames = list(
                c("direct", "paternal", "maternal"),
                c("direct", "paternal", "maternal")
            )
        )

        return(out_mat)
    }

    # ========== 主流程 ==========
    if (verbose) message("\n[步骤1] 读取并筛选暴露变量数据...")
    dt_exp <- tibble::as_tibble(data.table::fread(path_exp))
    df_exp <- dt_exp |>
        dplyr::arrange(dplyr::desc(direct_log10_P)) |>
        dplyr::filter(direct_log10_P > p_threshold &
            maternal_log10_P > 0 &
            paternal_log10_P > 0)

    if (verbose) message(sprintf("  筛选后SNP数量: %d", nrow(df_exp)))

    if (verbose) message("\n[步骤2] 执行SNP clumping...")
    df_exp <- distance_clump(
        df = df_exp,
        chr_col = "chromosome",
        pos_col = "pos",
        snp_col = "SNP",
        log10p_col = "direct_log10_P",
        window_kb = clump_window_kb,
        verbose = verbose
    )

    # === (可选) 计算每个被选择 SNP 的 F 统计量 ===
    if (verbose) message("\n[步骤3a] 计算每个被选择SNP的 F 统计量（direct 对暴露）...")
    df_exp <- df_exp |>
        dplyr::mutate(
            Z_direct = ifelse(is.finite(direct_SE) & direct_SE > 0, direct_Beta / direct_SE, NA_real_),
            F_direct = Z_direct^2,
            weak_iv_flag = F_direct < 10
        )

    if (verbose) {
        f_ok <- df_exp$F_direct[is.finite(df_exp$F_direct)]
        if (length(f_ok)) {
            message(sprintf(
                "  F 统计量概览：中位数 = %.2f，最小值 = %.2f，最大值 = %.2f；弱IV(F<10)个数 = %d",
                stats::median(f_ok), min(f_ok), max(f_ok), sum(df_exp$weak_iv_flag, na.rm = TRUE)
            ))
        } else {
            message("  警告：无法计算有效的 F 统计量（direct_SE 可能缺失或非正）。")
        }
    }

    if (verbose) message("\n[步骤3] 构造暴露变量的协方差矩阵和效应矩阵...")
    Sigma3_exp <- lapply(
        seq_len(nrow(df_exp)),
        function(i) {
            make_sigma3_row(
                df_exp[i, , drop = FALSE],
                use_proxy = use_proxy, # 这里仍沿用你之前的逻辑
                assume_indep = assume_independent_if_missing
            )
        }
    )

    beta_hat_exp <- df_exp |>
        dplyr::transmute(
            direct = direct_Beta,
            paternal = paternal_Beta,
            maternal = maternal_Beta
        ) |>
        as.matrix()
    storage.mode(beta_hat_exp) <- "double"

    if (verbose) message("\n[步骤4] 读取并匹配结局变量数据...")
    dt_out <- tibble::as_tibble(data.table::fread(path_out))
    df_out <- df_exp |>
        dplyr::select(SNP) |>
        dplyr::left_join(dt_out, by = "SNP")

    if (verbose) message(sprintf("  匹配到的SNP数量: %d", sum(!is.na(df_out$direct_Beta))))

    if (verbose) message("\n[步骤5] 构造结局变量的协方差矩阵和效应矩阵...")
    Sigma3_out <- lapply(
        seq_len(nrow(df_out)),
        function(i) {
            make_sigma3_row(
                df_out[i, , drop = FALSE],
                use_proxy = use_proxy,
                assume_indep = assume_independent_if_missing
            )
        }
    )

    beta_hat_out <- df_out |>
        dplyr::transmute(
            direct = direct_Beta,
            paternal = paternal_Beta,
            maternal = maternal_Beta
        ) |>
        as.matrix()
    storage.mode(beta_hat_out) <- "double"
    n_snps <- nrow(beta_hat_out)

    # ========== 执行各种MR方法 ==========
    results <- list(
        a_theta_point = NA_real_, a_theta_se = NA_real_, a_p_value = NA_real_,
        b_theta_point = NA_real_, b_theta_se = NA_real_, b_p_value = NA_real_,
        c_theta_point = NA_real_, c_theta_se = NA_real_, c_p_value = NA_real_,
        d_theta_point = NA_real_, d_theta_se = NA_real_, d_p_value = NA_real_,
        e_theta_point = NA_real_, e_theta_se = NA_real_, e_p_value = NA_real_,
        f_theta_point = NA_real_, f_theta_se = NA_real_, f_p_value = NA_real_
    )

    if (verbose) message("\n[步骤6] 执行MR分析...")

    # 方法A
    if (verbose) message("  - 方法A: cML_family_new")
    tryCatch(
        {
            res_1 <- cml_family_new_fast(
                a_values = 1:n_snps, b_values = 0:n_snps,
                beta_hat_exp = beta_hat_exp,
                beta_hat_out = beta_hat_out,
                beta_sigma_exp = Sigma3_exp,
                beta_sigma_out = Sigma3_out,
                n = sample_size, p = p_param, q = q_param
            )
            results$a_theta_point <- res_1$alpha_bma
            results$a_theta_se <- res_1$se_bma
            results$a_p_value <- 2 * pnorm(abs(res_1$alpha_bma / res_1$se_bma), lower.tail = FALSE)
        },
        error = function(e) warning("方法A执行失败: ", e$message)
    )

    # 方法B
    if (verbose) message("  - 方法B: MRcML_family_dp")
    tryCatch(
        {
            res_2 <- MRcML_family_dp_ver2(
                a_values = 1:n_snps, b_values = 0:n_snps,
                beta_hat_exp = beta_hat_exp,
                beta_hat_out = beta_hat_out,
                beta_sigma_exp = Sigma3_exp,
                beta_sigma_out = Sigma3_out,
                n = sample_size, p = p_param, q = q_param, T = dp_iterations
            )
            results$b_theta_point <- res_2[[1]]$alpha_bma
            results$b_theta_se <- res_2[[1]]$se_bma
            results$b_p_value <- res_2[[1]]$p_value
        },
        error = function(e) warning("方法B执行失败: ", e$message)
    )

    # 方法C
    if (verbose) message("  - 方法C: mr_cML_Overlap")
    tryCatch(
        {
            res_b <- mr_cML_Overlap(
                beta_hat_exp[, 1], beta_hat_out[, 1],
                df_exp$direct_SE, df_out$direct_SE,
                n = sample_size, rho = 0
            )
            results$c_theta_point <- res_b$MA_BIC_theta
            results$c_theta_se <- res_b$MA_BIC_se
            results$c_p_value <- res_b$MA_BIC_p
        },
        error = function(e) warning("方法C执行失败: ", e$message)
    )

    # 方法D
    if (verbose) message("  - 方法D: IVW")
    tryCatch(
        {
            inp <- make_mr_input(
                bx = beta_hat_exp[, 1], bxse = df_exp$direct_SE,
                by = beta_hat_out[, 1], byse = df_out$direct_SE
            )
            if (!is.null(inp)) {
                res_c <- MendelianRandomization::mr_ivw(inp)
                results$d_theta_point <- res_c$Estimate
                results$d_theta_se <- res_c$StdError
                results$d_p_value <- res_c$Pvalue
            }
        },
        error = function(e) warning("方法D执行失败: ", e$message)
    )

    # 方法E
    if (verbose) message("  - 方法E: MR-Egger")
    tryCatch(
        {
            inp <- make_mr_input(
                bx = beta_hat_exp[, 1], bxse = df_exp$direct_SE,
                by = beta_hat_out[, 1], byse = df_out$direct_SE
            )
            if (!is.null(inp)) {
                res_d <- MendelianRandomization::mr_egger(inp)
                results$e_theta_point <- res_d$Estimate
                results$e_theta_se <- res_d$StdError.Est
                results$e_p_value <- res_d$Causal.pval
            }
        },
        error = function(e) warning("方法E执行失败: ", e$message)
    )

    # 方法F
    if (verbose) message("  - 方法F: MR-Lasso")
    tryCatch(
        {
            inp <- make_mr_input(
                bx = beta_hat_exp[, 1], bxse = df_exp$direct_SE,
                by = beta_hat_out[, 1], byse = df_out$direct_SE
            )
            if (!is.null(inp)) {
                res_e <- MendelianRandomization::mr_lasso(inp)
                results$f_theta_point <- res_e$Estimate
                results$f_theta_se <- res_e$StdError
                results$f_p_value <- res_e$Pvalue
            }
        },
        error = function(e) warning("方法F执行失败: ", e$message)
    )

    if (verbose) message("\n[完成] 所有MR分析完成!")

    # === 把最终入模的 SNP 信息也带出去 ===
    selected_snps_table <- df_exp |>
        dplyr::select(
            SNP, chromosome, pos,
            direct_Beta, direct_SE, paternal_Beta, paternal_SE, maternal_Beta, maternal_SE,
            direct_log10_P, paternal_log10_P, maternal_log10_P,
            Z_direct, F_direct, weak_iv_flag
        ) |>
        dplyr::bind_cols(
            df_out |>
                dplyr::transmute(
                    direct_Beta_out = direct_Beta,
                    direct_SE_out = direct_SE,
                    paternal_Beta_out = paternal_Beta,
                    paternal_SE_out = paternal_SE,
                    maternal_Beta_out = maternal_Beta,
                    maternal_SE_out = maternal_SE,
                    direct_log10_P_out = direct_log10_P,
                    paternal_log10_P_out = paternal_log10_P,
                    maternal_log10_P_out = maternal_log10_P
                )
        )

    final_results <- list(
        results = results,
        n_snps_final = n_snps,
        df_exp = df_exp,
        df_out = df_out,
        beta_hat_exp = beta_hat_exp,
        beta_hat_out = beta_hat_out,
        Sigma3_exp = Sigma3_exp,
        Sigma3_out = Sigma3_out,
        selected_snps_table = selected_snps_table,
        from_cache = FALSE,
        cache_timestamp = NA,
        res_MRcml_family_MA = res_1,
        res_MRcml_family_MA_DP = res_2
    )

    # 保存到缓存
    if (use_cache) {
        # 注意：这里用的 cache_key 变量是在前面 (use_cache==TRUE) 分支里定义过的
        save_cache(final_results, cache_key, cache_dir)
    }

    return(final_results)
}

plot_group <- function(p_forest, p_dens, p_bic,
                       title = "BMI_to_Education.pdf",
                       width = 21, height = 16.5) {
    # 2) 版式拼接：上排 A 跨两列；下排 B|C，并自动角标 a/b/c --------------------
    design <- "
  AA
  CD
  "
    p_combined <- p_forest +
        p_dens +
        p_bic +
        plot_layout(design = design) +
        plot_annotation(tag_levels = "a") & # 自动 a, b, c
        theme(
            plot.tag = element_text(face = "bold", size = 20),
            plot.tag.position = c(0.01, 0.99) # 左上角
        )
    ggsave(title, p_combined,
        width = 21, height = 16.5, units = "in",
        device = dev_fun,
        # 只有在 device=pdf 时才会用到 useDingbats
        if (!use_cairo) list(useDingbats = FALSE) else NULL
    )
}


#' 列出所有缓存文件
list_mr_cache <- function(cache_dir = "./mr_cache") {
    if (!dir.exists(cache_dir)) {
        message("缓存目录不存在")
        return(NULL)
    }

    cache_files <- list.files(cache_dir, pattern = "\\.rds$", full.names = TRUE)

    if (length(cache_files) == 0) {
        message("没有找到缓存文件")
        return(NULL)
    }

    cache_info <- lapply(cache_files, function(f) {
        data <- readRDS(f)
        data.frame(
            file = basename(f),
            cache_key = data$cache_key,
            timestamp = as.character(data$timestamp),
            n_snps = data$results$n_snps_final,
            stringsAsFactors = FALSE
        )
    })

    do.call(rbind, cache_info)
}

#' 清除所有缓存
clear_mr_cache <- function(cache_dir = "./mr_cache", confirm = TRUE) {
    if (!dir.exists(cache_dir)) {
        message("缓存目录不存在")
        return(invisible(NULL))
    }

    cache_files <- list.files(cache_dir, pattern = "\\.rds$", full.names = TRUE)

    if (length(cache_files) == 0) {
        message("没有找到缓存文件")
        return(invisible(NULL))
    }

    if (confirm) {
        response <- readline(prompt = sprintf(
            "确定要删除 %d 个缓存文件吗? (yes/no): ",
            length(cache_files)
        ))
        if (tolower(response) != "yes") {
            message("操作已取消")
            return(invisible(NULL))
        }
    }

    file.remove(cache_files)
    message(sprintf("已删除 %d 个缓存文件", length(cache_files)))
}

#' 清除特定的缓存文件
clear_specific_cache <- function(cache_key, cache_dir = "./mr_cache") {
    cache_file <- file.path(cache_dir, paste0(cache_key, ".rds"))

    if (file.exists(cache_file)) {
        file.remove(cache_file)
        message(sprintf("已删除缓存: %s", cache_key))
    } else {
        message("缓存文件不存在")
    }
}

analysis_function_pipeline_landscape <- function(
  path_exp = "~/桌面/cML_family_ver2/FGWAS分析/GWASsummarydata/guan_2025_unified_bmi.gz",
  path_out = "~/桌面/cML_family_ver2/FGWAS分析/GWASsummarydata/guan_2025_unified_ea.gz",
  fig_title = "BMI to Education",
  # 运行参数（透传给 run_family_mr_analysis）
  p_threshold = 6,
  clump_window_kb = 10000,
  sample_size = 35259,
  p_param = 1,
  q_param = 1 / 3,
  dp_iterations = 100,
  verbose = TRUE,
  use_cache = FALSE,
  # 画图与导出
  drop_codes = c("b"),
  out_pdf = "BMI_to_Education_combined_21x16.5_landscape.pdf",
  width_cm = 21, height_cm = 16.5, # 实际按英寸导出
  heights = c(1.15, 1), # 行1(森林) : 行2(密度+BIC)
  tag_levels = "A", # "a" -> a/b/c; "A" -> A/B/C; "1" -> 1/2/3
  seed = NULL,
  use_proxy = TRUE
) {
    # 依赖
    if (!requireNamespace("ggplot2", quietly = TRUE)) stop("需要安装 ggplot2")
    if (!requireNamespace("patchwork", quietly = TRUE)) stop("需要安装 patchwork")
    if (!requireNamespace("cowplot", quietly = TRUE)) stop("需要安装 cowplot")
    library(ggplot2)
    library(patchwork)
    library(cowplot)

    if (!is.null(seed)) set.seed(seed)

    # 小工具：安全的“x %||% y”
    `%||%` <- function(x, y) if (is.null(x)) y else x

    # 小工具：根据起始 tag_levels 生成 a/b/c 或 A/B/C 或 1/2/3
    make_tags <- function(first = "a", n = 3) {
        if (first %in% letters) {
            idx <- match(first, letters)
            return(letters[idx + 0:(n - 1)])
        } else if (first %in% LETTERS) {
            idx <- match(first, LETTERS)
            return(LETTERS[idx + 0:(n - 1)])
        } else if (grepl("^[0-9]+$", first)) {
            start <- as.integer(first)
            return(as.character(start + 0:(n - 1)))
        } else {
            # fallback
            return(letters[1:n])
        }
    }

    # 小工具：把某个 ggplot/cowplot 对象加上角标标签
    tag_single_plot <- function(p, tag_char) {
        if (!inherits(p, "ggplot")) {
            # cowplot::plot_grid 也是 "gg"/"ggplot"，但防一手
            return(
                ggplot() +
                    theme_void() +
                    labs(tag = tag_char) +
                    annotate("text",
                        x = 0.5, y = 0.5,
                        label = "plot unavailable",
                        size = 5, fontface = 2
                    ) +
                    theme(
                        plot.tag = element_text(face = "bold", size = 20),
                        plot.tag.position = c(0.01, 0.99)
                    )
            )
        }

        p +
            labs(tag = tag_char) +
            theme(
                plot.tag = element_text(face = "bold", size = 20),
                plot.tag.position = c(0.01, 0.99)
            )
    }

    # —— 跑主分析 ——
    result_1 <- tryCatch(
        run_family_mr_analysis(
            path_exp = path_exp,
            path_out = path_out,
            p_threshold = p_threshold,
            clump_window_kb = clump_window_kb,
            sample_size = sample_size,
            p_param = p_param,
            q_param = q_param,
            dp_iterations = dp_iterations,
            verbose = verbose,
            use_cache = use_cache,
            use_proxy = use_proxy
        ),
        error = function(e) stop("run_family_mr_analysis 失败：", conditionMessage(e))
    )

    # —— 判断要不要展示DP版本(b)并给a加星号 ——
    star_index <- isTRUE(result_1$results$a_p_value != result_1$results$b_p_value)

    decide_drop <- function(base_drop, show_dp) {
        base <- unique(c(base_drop %||% character(), "b")) # 默认隐藏 b
        if (isTRUE(show_dp)) setdiff(base, "b") else base
    }

    drop_codes_effective <- decide_drop(drop_codes, show_dp = star_index)

    # —— 森林块 + 蓝/粉 Family 图例（返回主体和Family图例）——
    pf_ret <- plot_family_forest_pbars(
        results_list = result_1$results,
        drop_codes = drop_codes_effective,
        star_index = star_index
    )
    p_forest_body <- pf_ret$forest_body # cowplot::plot_grid(...) -> ggplot对象
    legend_family <- pf_ret$legend_grob # Family-3×3 / Family-F 的离散图例

    # —— 密度 / BIC，带健壮fallback ——
    get_safe_plot <- function(p, label) {
        if (inherits(p, "ggplot")) {
            return(p)
        }
        ggplot() +
            theme_void() +
            annotate("text",
                x = 0.5, y = 0.5,
                label = paste(label, "unavailable"),
                size = 5, fontface = 2
            )
    }

    # 约定：result_1$res_MRcml_family_MA_DP[[3]] = 密度图
    #       result_1$res_MRcml_family_MA_DP[[4]] = BIC图 (带颜色legend)
    p_dens <- get_safe_plot(result_1$res_MRcml_family_MA_DP[[3]], "Density")

    p_bic_full <- get_safe_plot(result_1$res_MRcml_family_MA_DP[[4]], "BIC")

    # 分离BIC的legend
    legend_bic <- cowplot::get_legend(
        p_bic_full + theme(legend.position = "bottom")
    )
    p_bic_nolegend <- p_bic_full + theme(legend.position = "none")

    # —— 合并两个图例成一行 ——
    legends_row <- cowplot::plot_grid(
        legend_family,
        legend_bic,
        nrow = 1,
        rel_widths = c(1, 1),
        align = "h"
    )

    # ====== 打子图角标（a,b,c 或 A,B,C 或 1,2,3）======
    tags_vec <- make_tags(first = tag_levels, n = 3)

    p_forest_tagged <- tag_single_plot(p_forest_body, tags_vec[1])
    p_dens_tagged <- tag_single_plot(p_dens, tags_vec[2])
    p_bic_tagged <- tag_single_plot(p_bic_nolegend, tags_vec[3])

    # ===== 主体三块的 patchwork 布局 =====
    # 行1: 森林块跨两列 "AA"
    # 行2: 左=密度 右=BIC  "BC"
    design_main <- "
AA
BC
"

    main_body_patch <- p_forest_tagged +
        p_dens_tagged +
        p_bic_tagged +
        plot_layout(
            design = design_main,
            guides = "keep",
            heights = heights
        )

    # 主体 + 图例行（图例行不应该有角标，我们没有给它 labs(tag=...) 就不会有）
    page_without_title <- main_body_patch / legends_row +
        plot_layout(heights = c(1, 0.14))

    # ===== 整页加标题 =====
    p_final <- page_without_title +
        plot_annotation(
            title = fig_title,
            theme = theme(
                plot.title = element_text(
                    face = "bold",
                    size = 13,
                    hjust = 0.5,
                    margin = margin(b = 5)
                )
            )
        )

    # ====== 导出 PDF ======
    use_cairo <- isTRUE(capabilities("cairo"))
    if (use_cairo) {
        ggsave(
            out_pdf, p_final,
            width = width_cm,
            height = height_cm,
            units = "in",
            device = grDevices::cairo_pdf
        )
    } else {
        ggsave(
            out_pdf, p_final,
            width = width_cm,
            height = height_cm,
            units = "in",
            device = grDevices::pdf,
            useDingbats = FALSE
        )
    }

    # ====== 回传一些对象方便你调试 ======
    result_1$forest_plot_body <- p_forest_body
    result_1$dens_plot <- p_dens
    result_1$bic_plot <- p_bic_nolegend
    result_1$legend_family <- legend_family
    result_1$legend_bic <- legend_bic
    result_1$legends_row <- legends_row
    result_1$combined_plot <- p_final
    result_1$pdf_path <- normalizePath(out_pdf, mustWork = FALSE)
    result_1$star_index <- star_index

    return(result_1)
}

plot_1 <- analysis_function_pipeline_landscape(
    path_exp = "~/桌面/cML_family_ver2/FGWAS分析/GWASsummarydata/guan_2025_unified_bmi.gz",
    path_out = "~/桌面/cML_family_ver2/FGWAS分析/GWASsummarydata/guan_2025_unified_ea.gz",
    fig_title = "BMI to Education",
    p_threshold = 6,
    clump_window_kb = 10000,
    sample_size = 35259,
    p_param = 1,
    q_param = 1 / 3,
    dp_iterations = 100,
    use_cache = TRUE,
    out_pdf = "计算相关系数/BMI_to_Education.pdf",
    use_proxy = TRUE
)
plot_1$n_snps_final
write.csv(plot_1$selected_snps_table, "bmi_to_education.csv")
plot_1$combined_plot
plot_1$results

plot_2 <- analysis_function_pipeline_landscape(
    path_exp = "~/桌面/cML_family_ver2/FGWAS分析/GWASsummarydata/guan_2025_unified_ea.gz",
    path_out = "~/桌面/cML_family_ver2/FGWAS分析/GWASsummarydata/guan_2025_unified_bmi.gz",
    fig_title = "Education to BMI",
    p_threshold = 4,
    clump_window_kb = 10000,
    sample_size = 35259,
    p_param = 1,
    q_param = 1 / 3,
    dp_iterations = 100,
    use_cache = TRUE,
    out_pdf = "计算相关系数/Education_to_BMI.pdf",
    use_proxy = TRUE
)
plot_2$results
plot_2$res_MRcml_family_MA_DP$se_bma
plot_2$combined_plot
write.csv(plot_2$selected_snps_table, "education_to_bmi.csv")


plot_5 <- analysis_function_pipeline_landscape(
    path_exp = "~/桌面/cML_family_ver2/FGWAS分析/GWASsummarydata/guan_2025_unified_height.gz",
    path_out = "FGWAS分析/GWASsummarydata/guan_2025_unified_bmi.gz",
    fig_title = "Height to BMI",
    p_threshold = 6,
    clump_window_kb = 10000,
    sample_size = 35259,
    p_param = 1,
    q_param = 1 / 3,
    dp_iterations = 100,
    use_cache = TRUE,
    out_pdf = "计算相关系数/height_to_bmi.pdf",
    use_proxy = TRUE
)
plot_5$results
write.csv(plot_5$selected_snps_table, "height_to_bmi.csv")

plot_6 <- analysis_function_pipeline_landscape(
    path_exp = "~/桌面/cML_family_ver2/FGWAS分析/GWASsummarydata/guan_2025_unified_bmi.gz",
    path_out = "FGWAS分析/GWASsummarydata/guan_2025_unified_height.gz",
    fig_title = "BMI to Height",
    p_threshold = 6,
    clump_window_kb = 10000,
    sample_size = 35259,
    p_param = 1,
    q_param = 1 / 3,
    dp_iterations = 100,
    use_cache = TRUE,
    out_pdf = "计算相关系数/bmi_to_height.pdf",
    use_proxy = TRUE
)
plot_6$combined_plot
write.csv(plot_6$selected_snps_table, "bmi_to_height.csv")


plot_1 <- analysis_function_pipeline_landscape(
    path_exp = "~/桌面/cML_family_ver2/FGWAS分析/GWASsummarydata/guan_2025_unified_bmi.gz",
    path_out = "~/桌面/cML_family_ver2/FGWAS分析/GWASsummarydata/guan_2025_unified_ea.gz",
    fig_title = "BMI to Education",
    p_threshold = 6,
    clump_window_kb = 10000,
    sample_size = 35259,
    p_param = 1,
    q_param = 1 / 3,
    dp_iterations = 100,
    use_cache = TRUE,
    out_pdf = "期望相关系数/BMI_to_Education2.pdf",
    use_proxy = TRUE
)

write.csv(plot_1$selected_snps_table, "bmi_to_education.csv")
plot_1$combined_plot

plot_2 <- analysis_function_pipeline_landscape(
    path_exp = "~/桌面/cML_family_ver2/FGWAS分析/GWASsummarydata/guan_2025_unified_ea.gz",
    path_out = "~/桌面/cML_family_ver2/FGWAS分析/GWASsummarydata/guan_2025_unified_bmi.gz",
    fig_title = "Education to BMI",
    p_threshold = 4,
    clump_window_kb = 10000,
    sample_size = 35259,
    p_param = 1,
    q_param = 1 / 3,
    dp_iterations = 100,
    use_cache = TRUE,
    out_pdf = "期望相关系数/Education_to_BMI2.pdf",
    use_proxy = FALSE
)
plot_2$combined_plot
write.csv(plot_2$selected_snps_table, "education_to_bmi.csv")

plot_3 <- analysis_function_pipeline_landscape(
    path_exp = "~/桌面/cML_family_ver2/FGWAS分析/GWASsummarydata/guan_2025_unified_height.gz",
    path_out = "~/桌面/cML_family_ver2/FGWAS分析/GWASsummarydata/guan_2025_unified_ea.gz",
    fig_title = "Height to Education",
    p_threshold = 6,
    clump_window_kb = 10000,
    sample_size = 35259,
    p_param = 1,
    q_param = 1 / 3,
    dp_iterations = 100,
    use_cache = TRUE,
    out_pdf = "期望相关系数/height_to_Education2.pdf",
    use_proxy = FALSE
)
write.csv(plot_3$selected_snps_table, "height_to_education.csv")

plot_4 <- analysis_function_pipeline_landscape(
    path_exp = "~/桌面/cML_family_ver2/FGWAS分析/GWASsummarydata/guan_2025_unified_ea.gz",
    path_out = "~/桌面/cML_family_ver2/FGWAS分析/GWASsummarydata/guan_2025_unified_height.gz",
    fig_title = "Education to Height",
    p_threshold = 4,
    clump_window_kb = 10000,
    sample_size = 35259,
    p_param = 1,
    q_param = 1 / 3,
    dp_iterations = 100,
    use_cache = TRUE,
    out_pdf = "期望相关系数/Education_to_height2.pdf",
    use_proxy = FALSE
)
write.csv(plot_4$selected_snps_table, "education_to_height.csv")

plot_5 <- analysis_function_pipeline_landscape(
    path_exp = "~/桌面/cML_family_ver2/FGWAS分析/GWASsummarydata/guan_2025_unified_height.gz",
    path_out = "FGWAS分析/GWASsummarydata/guan_2025_unified_bmi.gz",
    fig_title = "Height to BMI",
    p_threshold = 6,
    clump_window_kb = 10000,
    sample_size = 35259,
    p_param = 1,
    q_param = 1 / 3,
    dp_iterations = 100,
    use_cache = TRUE,
    out_pdf = "期望相关系数/height_to_bmi2.pdf",
    use_proxy = FALSE
)


plot_6 <- analysis_function_pipeline_landscape(
    path_exp = "~/桌面/cML_family_ver2/FGWAS分析/GWASsummarydata/guan_2025_unified_bmi.gz",
    path_out = "FGWAS分析/GWASsummarydata/guan_2025_unified_height.gz",
    fig_title = "BMI to Height",
    p_threshold = 6,
    clump_window_kb = 10000,
    sample_size = 35259,
    p_param = 1,
    q_param = 1 / 3,
    dp_iterations = 100,
    use_cache = TRUE,
    out_pdf = "期望相关系数/bmi_to_height2.pdf",
    use_proxy = FALSE
)
