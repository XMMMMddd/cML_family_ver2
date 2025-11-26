# %% 函数测试

base_params_10 <- list(
    # ======================= 样本量 & 随机性 =======================
    n = 1000,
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
    assortative_mating_strength = 0.0001,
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
    alpha_fs_mu = 0.1,
    alpha_fs_sd = 0.01,
    # 母 α 与 母 γ 的相关
    rho_inside_ms = 0,
    pi_valid_ms = 0.7,
    alpha_ms_mu = 0.1,
    alpha_ms_sd = 0.01
)


varying_params_zero_test <- list(
    n = c(40001),
    beta_exp_to_out = c(0),
    gamma_mu_os = c(0.2),
    gamma_mu_fs = c(0.07),
    gamma_mu_ms = c(0.1),
    pi_valid_ms = c(0.9),
    pi_valid_fs = c(0.9),
    pi_valid_os = c(0.7),
    assortative_mating_strength = c(1),
    alpha_ms_mu = c(0.2),
    alpha_fs_mu = c(0.2),
    alpha_os_mu = c(0.2),
    rho_inside_ms = c(0),
    rho_inside_fs = c(0),
    rho_inside_os = c(0),
    alpha_fs_sd = c(0.01),
    alpha_os_sd = c(0.01),
    alpha_ms_sd = c(0.01),
    q = c(1 / 3)
)


constraints_valid <- list(
    index_constraints = list(
        list(params = c(
            "pi_valid_fs", "pi_valid_ms",
            "pi_valid_os", "rho_inside_ms",
            "rho_inside_fs", "rho_inside_os"
        ), condition = "same_index"),
        list(params = c("gamma_mu_fs", "gamma_mu_ms"), condition = "same_index"),
        list(params = c(
            "alpha_fs_mu", "alpha_ms_mu",
            "alpha_os_mu"
        ), condition = "same_index")
    )
)

param_zero <- create_param_combinations_v2(
    base_params_10,
    varying_params_zero_test,
    constraints = constraints_valid
)

set_triplet_preload(
    sim_function_name = "triplet_family_simulation_once_robust_ver3",
    preload_scripts = c("统计模拟/MR 模拟（单次）.R"),
    rep_index_arg = NULL # 如果你的单次函数需要知道“第几次”，否则可留空
)

hashes <- run_parallel_simulations_v2(
    param_list = param_zero,
    n_replications = 1000,
    output_dir = "../simulation_f_2",
    mini_batch_size = 1000, # 极小批次
    max_cores_per_batch = 11, # 单核心更安全
    save_frequency = 3, # 频繁保存
    memory_limit_mb = 16000 # 严格内存限制
)


calculate_ratio_means <- function(theta_list, snp_indices) {
    # theta_list: 包含 ratio_os_X, ratio_fs_X, ratio_ms_X 的列表
    # snp_indices: 你想计算均值的 SNP 序号向量，例如 1:3 或 c(1, 3, 5)

    # 1. 构造键名
    keys_os <- paste0("ratio_os_", snp_indices)
    keys_fs <- paste0("ratio_fs_", snp_indices)
    keys_ms <- paste0("ratio_ms_", snp_indices)

    # 2. 提取数值 (unlist 确保转为数值向量，并移除可能的 NULL)
    # 使用 [ ] 提取可以保持顺序，如果不存在会返回 NULL 或 NA
    vals_os <- unlist(theta_list[keys_os])
    vals_fs <- unlist(theta_list[keys_fs])
    vals_ms <- unlist(theta_list[keys_ms])

    # 3. 计算均值 (na.rm = TRUE 防止个别 NA 导致结果为空)
    mean_os <- mean(vals_os, na.rm = TRUE)
    mean_fs <- mean(vals_fs, na.rm = TRUE)
    mean_ms <- mean(vals_ms, na.rm = TRUE)

    # 4. 组装结果
    res <- c(
        Offspring_Mean = mean_os,
        Father_Mean    = mean_fs,
        Mother_Mean    = mean_ms,
        # 顺便计算一下该集合的 SNP 数量
        Count          = length(vals_os)
    )

    return(res)
}

library(ggplot2)

plot_btheta_dist <- function(theta_list, role_name = "Effect", trim_percent = 0.05) {
    # theta_list: 包含比值数据的列表或向量
    # role_name: 角色名称 (用于标题，如 "Father", "Mother")
    # trim_percent: 切除比例，0.05 表示去掉头部 2.5% 和尾部 2.5%

    # 1. 数据清洗
    vals <- unlist(theta_list)
    vals <- vals[is.finite(vals)] # 去除 NA, Inf, NaN

    total_n <- length(vals)

    # 2. 计算分位数边界
    # 下界 (例如 2.5%)
    lower_bound <- quantile(vals, probs = trim_percent / 2, na.rm = TRUE)
    # 上界 (例如 97.5%)
    upper_bound <- quantile(vals, probs = 1 - (trim_percent / 2), na.rm = TRUE)

    # 3. 剔除极端值
    clean_vals <- vals[vals >= lower_bound & vals <= upper_bound]
    removed_n <- total_n - length(clean_vals)

    # 4. 绘图
    df <- data.frame(Theta = clean_vals)

    mean_val <- mean(clean_vals)
    sd_val <- sd(clean_vals)

    p <- ggplot(df, aes(x = Theta)) +
        # 直方图背景
        geom_histogram(aes(y = ..density..), bins = 40, fill = "lightblue", color = "white", alpha = 0.6) +
        # 密度曲线
        geom_density(color = "darkblue", size = 1) +
        # 0 线 (参考线)
        geom_vline(xintercept = 0, color = "red", linetype = "dashed", size = 0.8) +
        # 均值线
        geom_vline(xintercept = mean_val, color = "black", linetype = "dotted", size = 0.8) +
        labs(
            title = paste("Distribution of", role_name, "Estimates"),
            subtitle = sprintf(
                "Trimmed top/bottom %.1f%% | Mean=%.3f, SD=%.3f | Range: [%.2f, %.2f]",
                (trim_percent / 2) * 100, mean_val, sd_val, lower_bound, upper_bound
            ),
            x = expression(hat(theta) ~ (beta[out] / beta[exp])),
            y = "Density"
        ) +
        theme_minimal() +
        theme(plot.title = element_text(face = "bold"))

    print(p)
}


# %% 小测试
plot_btheta_dist <- function(x,
                             type = c("density", "prob", "cdf"),
                             binwidth = NULL,
                             bins = NULL,
                             title = NULL,
                             show_mean = TRUE,
                             show_median = TRUE) {
    stopifnot(is.numeric(x))
    x <- x[is.finite(x)]
    if (length(x) == 0) stop("输入向量没有有效数值。")
    type <- match.arg(type)
    df <- data.frame(x = x)

    # 选桶策略：优先 binwidth，其次 bins；都没给则用 Freedman–Diaconis 规则
    if (is.null(binwidth) && is.null(bins)) {
        fd_bw <- 2 * IQR(x) / (length(x)^(1 / 3))
        if (!is.finite(fd_bw) || fd_bw <= 0) {
            rng <- diff(range(x))
            fd_bw <- if (is.finite(rng) && rng > 0) rng / 50 else 1
        }
        binwidth <- fd_bw
    }

    if (is.null(title)) {
        title <- switch(type,
            density = "b_theta_point 的概率分布（密度直方图 + 核密度）",
            prob    = "b_theta_point 的概率直方图（柱高为概率）",
            cdf     = "b_theta_point 的累积分布（CDF）"
        )
    }

    library(ggplot2)

    if (type == "density") {
        p <- ggplot(df, aes(x = x)) +
            geom_histogram(aes(y = after_stat(density)),
                binwidth = binwidth, bins = bins,
                color = "white", fill = "#4C97F7"
            ) +
            geom_density(linewidth = 1)
        if (show_mean) p <- p + geom_vline(xintercept = mean(x), linetype = "dashed")
        if (show_median) p <- p + geom_vline(xintercept = median(x), linetype = "dotted")
        p <- p + labs(title = title, x = "b_theta_point", y = "密度") +
            theme_minimal(base_size = 14)
        return(p)
    }

    if (type == "prob") {
        p <- ggplot(df, aes(x = x)) +
            geom_histogram(aes(y = after_stat(count / sum(count))),
                binwidth = binwidth, bins = bins,
                color = "white", fill = "#7EC8A7"
            )
        if (show_mean) p <- p + geom_vline(xintercept = mean(x), linetype = "dashed")
        if (show_median) p <- p + geom_vline(xintercept = median(x), linetype = "dotted")
        p <- p + labs(title = title, x = "b_theta_point", y = "概率") +
            theme_minimal(base_size = 14)
        return(p)
    }

    if (type == "cdf") {
        p <- ggplot(df, aes(x = x)) +
            stat_ecdf(geom = "step", linewidth = 1) +
            labs(title = title, x = "b_theta_point", y = "F(x)") +
            theme_minimal(base_size = 14)
        return(p)
    }
}

test <- summarize_sim_rds(hashes)


a <- test[[1]]
plot_btheta_dist(a$a_theta_point, trim_percent=0.7)
plot_btheta_dist(a$b_theta_point)
plot_btheta_dist(a$c_theta_point)
mean(a$a_theta_point)
mean(a$c_theta_point)
mean(na.omit(a$a_pvalue < 0.05))
mean(na.omit(a$c_pvalue < 0.05))
hist()

method_names <- c(
    "a" = "MRcML-family-MA",
    "b" = "MRcML-family-MA-DP",
    "c" = "MRcML-F",
    "d" = "MR-IVW-F",
    "e" = "MR-Egger-F",
    "f" = "MR-lasso-F",
    "g" = "MRcML",
    "h" = "MR-IVW",
    "i" = "MR-Egger",
    "j" = "MR-lasso"
)
# —— 线型（linetype）：6 种够用，循环复用 ——
linetype_vals <- c(
    "MRcML-family-MA" = "solid",
    "MRcML-family-MA-DP" = "dashed",
    "MRcML-F" = "dotted",
    "MR-IVW-F" = "dotdash",
    "MR-Egger-F" = "longdash",
    "MR-lasso-F" = "twodash",
    "MRcML" = "solid",
    "MR-IVW" = "dashed",
    "MR-Egger" = "dotted",
    "MR-lasso" = "dotdash"
)

# —— 点形（shape）：优先实心/可填充，兼顾区分度 ——
# 16,17,15,18,19 实心；21–25 可填充（支持 fill）
shape_vals <- c(
    "MRcML-family-MA" = 16,
    "MRcML-family-MA-DP" = 17,
    "MRcML-F" = 15,
    "MR-IVW-F" = 18,
    "MR-Egger-F" = 19,
    "MR-lasso-F" = 21,
    "MRcML" = 22,
    "MR-IVW" = 23,
    "MR-Egger" = 24,
    "MR-lasso" = 25
)

run_extreme_invalidity_pipeline <- function(
  base_params_10,
  constraints_valid,
  # ---- simulation core control ----
  n_replications = 700,
  output_dir = "../simulation_f_2",
  mini_batch_size = 50,
  max_cores_per_batch = 11,
  save_frequency = 3,
  memory_limit_mb = 16000,
  # ---- scenario-level constants (shared across the 3 runs) ----
  n_val = 10002,
  beta_grid = c(-0.2, -0.1, 0, 0.1, 0.2),
  gamma_mu_fs_val = 0.1,
  gamma_mu_ms_val = 0.07,
  alpha_fs_mu_val = 0,
  alpha_ms_mu_val = 0,
  # ---- plotting cosmetics ----
  method_names,
  colors_new,
  linetype_vals,
  shape_vals,
  blue_methods = c("a", "b"),
  point_size = 3,
  point_stroke = 0.3,
  line_alpha = 0.70,
  point_alpha = 0.75,
  ribbon_alpha = 0,
  legend_title = "Methods",
  tag_levels = "A",
  # ---- final layout / save ----
  a4_width_mm = 210,
  a4_height_mm = 297,
  pdf_file = "极端情况有间接遗传效应.pdf",
  alpha_level = 0.05
) {
    # ---------- helper: run one scenario ----------
    run_one_scenario <- function(pi_valid_ms_val,
                                 pi_valid_fs_val,
                                 pi_valid_os_val,
                                 panel_title) {
        # 1) define varying params for this scenario
        varying_params <- list(
            n = c(n_val),
            beta_exp_to_out = beta_grid,
            gamma_mu_fs = c(gamma_mu_fs_val),
            gamma_mu_ms = c(gamma_mu_ms_val),
            pi_valid_ms = c(pi_valid_ms_val),
            pi_valid_fs = c(pi_valid_fs_val),
            pi_valid_os = c(pi_valid_os_val),
            alpha_fs_mu = c(alpha_fs_mu_val),
            alpha_ms_mu = c(alpha_ms_mu_val)
        )

        # 2) expand param combos
        param_list <- create_param_combinations_v2(
            base_params_10,
            varying_params,
            constraints = constraints_valid
        )

        # 3) preload (so each worker knows which single-run sim to call)
        set_triplet_preload(
            sim_function_name = "triplet_family_simulation_once_robust_new",
            preload_scripts = c("统计模拟/MR 模拟（单次）.R"),
            rep_index_arg = NULL
        )

        # 4) run the batch of simulations for all combinations in param_list
        hashes <- run_parallel_simulations_v2(
            param_list = param_list,
            n_replications = n_replications,
            output_dir = output_dir,
            mini_batch_size = mini_batch_size,
            max_cores_per_batch = max_cores_per_batch,
            save_frequency = save_frequency,
            memory_limit_mb = memory_limit_mb
        )

        # 5) summarize
        summary_df <- summarize_sim_rds(hashes)

        # 6) compute rejection curve
        ref_df <- compute_rejection_curve(
            summary_df,
            alpha = alpha_level,
            true_values = beta_grid,
            scenario_labels = beta_grid
        )

        # 7) make the plot
        p_obj <- plot_rejection_curve(
            ref_df,
            method_names = method_names,
            colors = colors_new,
            title = panel_title,
            blue_methods = blue_methods,
            point_size = point_size,
            point_stroke = point_stroke,
            linetype_vals = linetype_vals,
            shape_vals = shape_vals,
            line_alpha = line_alpha,
            point_alpha = point_alpha,
            ribbon_alpha = ribbon_alpha,
            legend_title = legend_title
        )

        # 有些实现会返回 list(plot=..., data=...)
        if (inherits(p_obj, "ggplot")) {
            plt <- p_obj
        } else if (is.list(p_obj) && !is.null(p_obj$plot)) {
            plt <- p_obj$plot
        } else {
            plt <- p_obj
        }

        list(
            param_list = param_list,
            summary_df = summary_df,
            ref_df = ref_df,
            plot_object = plt
        )
    }

    # ---------- run the 3 scenarios ----------
    # 1. 双亲 & 子代 全都 50% invalid
    res_both <- run_one_scenario(
        pi_valid_ms_val = 0.5,
        pi_valid_fs_val = 0.5,
        pi_valid_os_val = 0.5,
        panel_title = "50% invalid (both), n = 10000"
    )

    # 2. 父母全valid, 子代50% invalid
    res_offspring <- run_one_scenario(
        pi_valid_ms_val = 1,
        pi_valid_fs_val = 1,
        pi_valid_os_val = 0.5,
        panel_title = "50% invalid (offspring), n = 10000"
    )

    # 3. 子代全valid, 父母各50% invalid
    res_parent <- run_one_scenario(
        pi_valid_ms_val = 0.5,
        pi_valid_fs_val = 0.5,
        pi_valid_os_val = 1,
        panel_title = "50% invalid (parent), n = 10000"
    )

    # ---------- safety check ----------
    # helper
    is_plot <- function(x) inherits(x, c("ggplot", "patchwork"))
    if (!is_plot(res_both$plot_object)) stop("res_both$plot_object 不是 plot")
    if (!is_plot(res_offspring$plot_object)) stop("res_offspring$plot_object 不是 plot")
    if (!is_plot(res_parent$plot_object)) stop("res_parent$plot_object 不是 plot")

    # ---------- combine with patchwork ----------
    if (!requireNamespace("patchwork", quietly = TRUE)) {
        stop("需要安装 patchwork")
    }
    if (!requireNamespace("ggplot2", quietly = TRUE)) {
        stop("需要安装 ggplot2")
    }

    library(ggplot2)
    library(patchwork)

    combined_plot <-
        patchwork::wrap_plots(
            list(
                res_both$plot_object + theme(legend.position = "bottom"),
                res_offspring$plot_object + theme(legend.position = "bottom"),
                res_parent$plot_object + theme(legend.position = "bottom")
            ),
            ncol = 1,
            guides = "collect"
        ) +
            plot_annotation(tag_levels = tag_levels) &
            theme(
                legend.position = "bottom",
                plot.tag = element_text(face = "bold", size = 12),
                plot.tag.position = c(0, 1)
            )

    # ---------- save ----------
    ggsave(
        filename = pdf_file,
        plot = combined_plot,
        width = a4_width_mm,
        height = a4_height_mm,
        units = "mm",
        device = "pdf" # or cairo_pdf if you want
    )

    # ---------- return everything ----------
    invisible(list(
        scenario_results = list(
            both = res_both,
            offspring = res_offspring,
            parent = res_parent
        ),
        combined_plot = combined_plot,
        pdf_file = pdf_file
    ))
}


library(ggplot2)
library(patchwork)
library(dplyr)


run_sim_and_plot <- function(
  varying_params_update, # 本次场景特有的参数列表
  plot_title, # 图片标题
  output_dir = "../simulation_f_2",
  base_params = base_params_10,
  constraints = constraints_valid,
  method_map = method_names # 确保 method_names 在环境中已定义
) {
    # A. 合并参数：将本次更新的参数覆盖基础参数
    # 注意：这里假设 varying_params_update 里的值已经是 list 格式
    # 如果传入的是完整 list，直接用即可；如果需要 merge，请根据您的 create_param 函数调整

    # 生成参数组合
    param_list <- create_param_combinations_v2(
        base_params,
        varying_params_update,
        constraints = constraints
    )

    # B. 预加载配置 (保持原有逻辑)
    set_triplet_preload(
        sim_function_name = "triplet_family_simulation_once_robust_new",
        preload_scripts = c("统计模拟/MR 模拟（单次）.R"),
        rep_index_arg = NULL
    )

    # C. 运行模拟 (包含缓存机制)
    hashes <- run_parallel_simulations_v2(
        param_list = param_list,
        n_replications = 700,
        output_dir = output_dir,
        mini_batch_size = 50,
        max_cores_per_batch = 11,
        save_frequency = 3,
        memory_limit_mb = 16000
    )

    # D. 汇总结果
    test_res <- summarize_sim_rds(hashes)

    # E. 计算拒绝率
    ref_res <- compute_rejection_curve(test_res,
        alpha = 0.05,
        true_values = c(-0.2, -0.1, 0, 0.1, 0.2),
        scenario_labels = c(-0.2, -0.1, 0, 0.1, 0.2)
    )

    # F. 绘图
    p <- plot_rejection_curve_clean(
        rejection_df = ref_res,
        highlight_method = "MRcML-family-MA-DP", # 主角
        blue_methods = c("MRcML-family-MA", "MRcML-family-MA-DP"), # 蓝色组
        blue_base = "#4989aa",
        pink_base = "#da778d",
        method_names = method_map,
        title = plot_title
    )

    # 提取 ggplot 对象 (兼容返回 list 或 plot 的情况)
    if (!inherits(p, "ggplot")) p <- p$plot

    return(p)
}


# 提取公共参数，减少重复
common_params <- list(
    n = c(10005),
    beta_exp_to_out = c(-0.2, -0.1, 0, 0.1, 0.2),
    assortative_mating_strength = c(0.0001),
    alpha_ms_mu = c(0), alpha_fs_mu = c(0), alpha_os_mu = c(0),
    rho_inside_ms = c(0.6), rho_inside_fs = c(0.6), rho_inside_os = c(0.6),
    alpha_fs_sd = c(0.5), alpha_os_sd = c(0.5), alpha_ms_sd = c(0.5),
    q = 1 / 3
)

# 场景 A1: 两个都无效 (Both Invalid) - Indirect
params_A1 <- c(common_params, list(
    gamma_mu_fs = c(0.07), gamma_mu_ms = c(0.1), # 有间接效应
    pi_valid_ms = c(0.5), pi_valid_fs = c(0.5), pi_valid_os = c(0.5) # 全部 50% 有效
))

# 场景 A2: 后代无效 (Offspring Invalid) - Indirect
params_A2 <- c(common_params, list(
    gamma_mu_fs = c(0.07), gamma_mu_ms = c(0.1),
    pi_valid_ms = c(1), pi_valid_fs = c(1), pi_valid_os = c(0.5) # 父母完全有效，后代 50%
))

# 场景 A3: 父母无效 (Parents Invalid) - Indirect
params_A3 <- c(common_params, list(
    gamma_mu_fs = c(0.07), gamma_mu_ms = c(0.1),
    pi_valid_ms = c(0.5), pi_valid_fs = c(0.5), pi_valid_os = c(1) # 父母 50%，后代完全有效
))

# --- 批量运行 A 组 ---
plot_A1 <- run_sim_and_plot(params_A1, "50% Invalid Instruments (Both)")
plot_A2 <- run_sim_and_plot(params_A2, "50% Invalid Instruments (Offspring)")
plot_A3 <- run_sim_and_plot(params_A3, "50% Invalid Instruments (Parents)")

# --- 拼图与保存 A 组 ---
combined_plot_A <- patchwork::wrap_plots(list(
    plot_A1 + theme(legend.position = "bottom"),
    plot_A2 + theme(legend.position = "bottom"),
    plot_A3 + theme(legend.position = "bottom")
), ncol = 1, guides = "collect") +
    plot_annotation(tag_levels = "A") &
    theme(legend.position = "bottom", plot.tag = element_text(face = "bold"))

ggsave("极端情况有间接遗传效应.pdf", combined_plot_A, width = 210, height = 297, units = "mm")



# 场景 B1: 两个都无效 (Both Invalid) - No Indirect
params_B1 <- c(common_params, list(
    gamma_mu_fs = c(0), gamma_mu_ms = c(0), # 无间接效应
    pi_valid_ms = c(0.5), pi_valid_fs = c(0.5), pi_valid_os = c(0.5)
))

# 场景 B2: 后代无效 (Offspring Invalid) - No Indirect
params_B2 <- c(common_params, list(
    gamma_mu_fs = c(0), gamma_mu_ms = c(0),
    pi_valid_ms = c(1), pi_valid_fs = c(1), pi_valid_os = c(0.5)
))

# 场景 B3: 父母无效 (Parents Invalid) - No Indirect
params_B3 <- c(common_params, list(
    gamma_mu_fs = c(0), gamma_mu_ms = c(0),
    pi_valid_ms = c(0.5), pi_valid_fs = c(0.5), pi_valid_os = c(1) # 父母 50%，后代有效
))

# --- 批量运行 B 组 ---
plot_B1 <- run_sim_and_plot(params_B1, "50% Invalid Instruments (Both)")
plot_B2 <- run_sim_and_plot(params_B2, "50% Invalid Instruments (Offspring)")
# 注意：您原来的代码这里标题写错了写成了Both，这里已自动修正为 Parents
plot_B3 <- run_sim_and_plot(params_B3, "50% Invalid Instruments (Parents)")

# --- 拼图与保存 B 组 ---
combined_plot_B <- patchwork::wrap_plots(list(
    plot_B1 + theme(legend.position = "bottom"),
    plot_B2 + theme(legend.position = "bottom"),
    plot_B3 + theme(legend.position = "bottom")
), ncol = 1, guides = "collect") +
    plot_annotation(tag_levels = "A") &
    theme(legend.position = "bottom", plot.tag = element_text(face = "bold"))

ggsave("极端情况没有间接遗传效应.pdf", combined_plot_B, width = 210, height = 297, units = "mm")
