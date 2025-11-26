library(ggplot2)
library(dplyr)
library(stringr)
library(patchwork)
library(grid)
library(cowplot)
# install.packages("patchwork")
source("统计模拟 linux/cML_linux_para.R")
source("统计模拟 linux/cML_linux.r.R")
source("统计模拟 linux/参数.r")


# 寻找解释比例
if (FALSE) {
    data <- generate_mr_trio_data_1(
        # 基本参数
        n = 1000, seed = NULL,
        # --- 暴露(Exposure)的效应系数 ---
        beta_os_to_oe_exp = rep(0.1, 20), # 子女自身SNP
        beta_fs_to_oe_exp = rep(0.05, 20), # 父亲SNP (遗传叠加)
        beta_ms_to_oe_exp = rep(0.07, 20), # 母亲SNP (遗传叠加)
        sigma_confounding_exp = 0.1, # 混杂U的方差
        sigma_correlation_exp = 0.1, # 共享环境C的方差
        # --- 结局(Outcome)的效应系数 ---
        beta_os_to_oe_out = rep(0.1, 20), # 水平多效性
        beta_fs_to_oe_out = rep(0.05, 20),
        beta_ms_to_oe_out = rep(0.1, 20),
        sigma_confounding_out = 0.1, # 混杂U对结局的方差
        sigma_correlation_out = 0.1, # 共享环境C对结局的方差
        # --- 直接设定的参数 ---
        beta_exp_to_out = 0, # 因果效应
        sigma_lon_sq = 1, # 暴露的独立残差方差 (基准)
        sigma_psi_sq = 1, # 结局的独立残差方差 (基准)
        # --- 模拟流程控制参数 ---
        assortative_mating_strength = 1000
    )
    data$variance_explained$Proportion
}
if (FALSE) {
    # 10 个位点 300 代表随机婚配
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
        assortative_mating_strength = 0.01,
        p = 1, q = 1 / 3,
        # =================== InSIDE 统一控制（相关系数法） ===================
        # 子代 α 与 子代 γ 的相关
        rho_inside_os = 0.3,
        pi_valid_os = 1,
        alpha_os_mu = 0.2,
        alpha_os_sd = 0.01,
        # 父 α 与 父 γ 的相关
        rho_inside_fs = 0.3,
        pi_valid_fs = 1,
        alpha_fs_mu = 0.2,
        alpha_fs_sd = 0.01,
        # 母 α 与 母 γ 的相关
        rho_inside_ms = 0.3,
        pi_valid_ms = 1,
        alpha_ms_mu = 0.2,
        alpha_ms_sd = 0.01
    )
    varying_params_zero <- list(
        n = c(40000),
        beta_exp_to_out = c(0),
        gamma_mu_fs = c(0),
        gamma_mu_ms = c(0),
        pi_valid_os = c(0.7),
        pi_valid_fs = c(0.7),
        pi_valid_ms = c(0.7),
        assortative_mating_strength = c(0.0001),
        alpha_fs_mu = c(0.1),
        alpha_ms_mu = c(0.1)
    )
    constraints_valid <- list(
        index_constraints = list(
            list(params = c("pi_valid_fs", "pi_valid_ms"), condition = "same_index"),
            list(params = c("gamma_mu_fs", "gamma_mu_ms"), condition = "same_index"),
            list(params = c("alpha_fs_mu", "alpha_ms_mu"), condition = "same_index")
        )
    )

    param_zero_10 <- create_param_combinations_v2(
        base_params_10,
        varying_params_zero,
        constraints = constraints_valid
    )
    set_triplet_preload(
        sim_function_name = "triplet_family_simulation_once_robust",
        preload_scripts = c("/home/jiahaomai/桌面/cML_family_ver2/统计模拟/MR 模拟（单次）.R"),
        rep_index_arg = NULL # 如果你的单次函数需要知道“第几次”，否则可留空
    )

    hashes <- run_parallel_simulations_v2(
        param_list = param_zero_10,
        n_replications = 1000,
        output_dir = "simulation_f_2",
        mini_batch_size = 1000, # 极小批次
        max_cores_per_batch = 11, # 单核心更安全
        save_frequency = 3, # 频繁保存
        memory_limit_mb = 16000 # 严格内存限制
    )
    test <- summarize_sim_rds(hashes)
    mean(test[[1]]$a_pvalue < 0.05)
}


# ---- 工具 ----
safe_mean <- function(x) if (all(is.na(x))) NA_real_ else mean(x, na.rm = TRUE)

detect_method_keys <- function(df) {
    nm <- names(df)
    hits <- grep("^[a-z]_(theta_point|theta_se|z|p_value|duration)$", nm, value = TRUE)
    unique(sub("_.*$", "", hits))
}

summarize_sim_wide <- function(df, method_names, alpha = 0.05, theta_true = NULL) {
    keys_all <- detect_method_keys(df)
    if (length(keys_all) == 0) stop("未检测到形如 'a_p_value' 的方法列。")

    desired_keys <- names(method_names)
    keys <- intersect(desired_keys, keys_all) # 严格按映射顺序挑选

    if (!is.null(theta_true)) {
        if (length(theta_true) == 1) theta_true <- setNames(rep(theta_true, length(desired_keys)), desired_keys)
        if (is.null(names(theta_true))) stop("theta_true 需具名（如 c(a=0, b=0, ...)）或给单一数值。")
    }

    do.call(rbind, lapply(keys, function(k) {
        pv <- df[[paste0(k, "_p_value")]]
        dur <- df[[paste0(k, "_duration")]]
        th <- df[[paste0(k, "_theta_point")]]
        se <- df[[paste0(k, "_theta_se")]]

        power <- mean(pv < alpha, na.rm = TRUE)
        mean_dur <- safe_mean(dur)
        theta_mean <- safe_mean(th)
        se_mean <- safe_mean(se)

        bias <- rmse <- coverage <- NA_real_
        if (!is.null(theta_true) && !is.na(theta_true[[k]])) {
            t0 <- theta_true[[k]]
            bias <- theta_mean - t0
            rmse <- sqrt(mean((th - t0)^2, na.rm = TRUE))
            lower <- th - 1.96 * se
            upper <- th + 1.96 * se
            coverage <- mean(lower <= t0 & t0 <= upper, na.rm = TRUE)
        }

        data.frame(
            Method_Key = k,
            Method_Name = unname(method_names[[k]]),
            Power = power,
            Mean_Duration = mean_dur,
            Mean_Theta = theta_mean,
            Mean_SE = se_mean,
            Bias = bias,
            RMSE = rmse,
            Coverage = coverage,
            stringsAsFactors = FALSE
        )
    }))
}

# ---- 画图：横轴=方法名、无图例、柱顶标数值 ----
# 依赖：ggplot2
create_grouped_type1_power_plot <- function(
  df_list_type1,
  df_list_power1,
  df_list_power2 = NULL, # 第二组真值下的 power（可选）
  method_names, # 具名向量，如 c(a="MRcML-family-MA", b="MR-family", ...)
  alpha = 0.05,
  ci_level = 0.95, # 一类错误的接受域置信度
  title = "Type I Error vs Power",
  subtitle = NULL,
  colors = NULL, # 兼容保留：不再使用
  darken_factor = 0.15, # 兼容保留：不再使用
  grey_color = "grey60", # 单一 power 情况下的灰色（向后兼容）
  power_colors = c("grey40", "grey70"), # 兼容保留：不再使用（新的配色逻辑已替代）
  power_labels = c("cause effect = 0.025", "cause effect = 0.05"),
  label_digits = 3,
  y_limits = NULL,
  reference_line_type1 = NULL, # 默认画在 alpha
  reference_line_power = NULL, # 可选的 power 参考线
  x_angle = 40, x_face = "italic", x_hjust = 1, x_vjust = 1,
  legend_position = "top",
  # --- 控制项 ---
  draw_ci = FALSE, # 是否画每根柱子的二项精确置信区间
  ci_level_metric = 0.95, # 柱子的 CI 置信度（区分于接受域 ci_level）
  show_accept_region = FALSE, # 是否在 Type I 柱子上画“接受域”误差线
  ci_linewidth = 0.5,
  accept_linewidth = 0.7,
  ci_width = 0.25, # 误差线“帽檐”宽度
  bar_width = 0.7,
  dodge_width = 0.8,
  text_size = 1,
  show_labels = FALSE, # 是否在柱子上显示数值标签
  aspect_ratio = 1,
  # --- 新增：方法筛选与配色控制 ---
  exclude_methods = c("b"), # ★ 默认不画 b 方法
  method_key_for_blue = "a", # ★ 这一方法用蓝色系
  blue_base = "#77bbdd", # ★ a 方法色系基色
  pink_base = "#eeb8c4" # ★ 其他方法色系基色
) {
    stopifnot(!is.null(names(method_names)), all(names(method_names) != ""))

    # ---- helpers ----
    as_df <- function(x) {
        if (is.data.frame(x)) {
            return(x)
        }
        if (is.list(x)) {
            dfs <- Filter(is.data.frame, x)
            if (length(dfs) == 0) stop("list 中不含 data.frame。")
            do.call(rbind, dfs)
        } else {
            stop("输入应为 data.frame 或含 data.frame 的 list。")
        }
    }

    get_col <- function(df, k, suffix) {
        nm <- paste0(k, "_", suffix)
        if (nm %in% names(df)) df[[nm]] else rep(NA_real_, nrow(df))
    }

    binom_ci_exact <- function(k, n, level = 0.95) {
        if (!is.finite(n) || n <= 0 || is.na(k)) {
            return(c(NA_real_, NA_real_))
        }
        a <- 1 - level
        lo <- if (k == 0) 0 else stats::qbeta(a / 2, k, n - k + 1)
        hi <- if (k == n) 1 else stats::qbeta(1 - a / 2, k + 1, n - k)
        c(lo, hi)
    }

    mix_col <- function(col1, col2, t) {
        c1 <- grDevices::col2rgb(col1) / 255
        c2 <- grDevices::col2rgb(col2) / 255
        m <- (1 - t) * c1 + t * c2
        grDevices::rgb(m[1], m[2], m[3])
    }

    make_tones <- function(base_col, n, max_light = 0.70) {
        if (n <= 1) {
            return(rep(base_col, n))
        }

        tvals <- seq(0, max_light, length.out = n) # 0…<=0.70 向白过渡
        vapply(tvals, function(t) mix_col(base_col, "#FFFFFF", t), character(1))
    }

    # 先滤掉不想画的方法
    if (!is.null(exclude_methods) && length(exclude_methods)) {
        method_names <- method_names[!(names(method_names) %in% exclude_methods)]
    }
    if (!length(method_names)) stop("过滤后无可用的方法。")

    # 统计
    compute_stats <- function(df, method_names, alpha, with_accept = FALSE, ci_level = 0.95) {
        keys_in_data <- names(method_names)[vapply(names(method_names), function(k) {
            any(startsWith(names(df), paste0(k, "_")))
        }, logical(1))]
        if (length(keys_in_data) == 0) stop("在数据中未找到与 method_names 对应的方法列。")

        rows <- lapply(keys_in_data, function(k) {
            pval <- get_col(df, k, "pvalue")
            z <- get_col(df, k, "z")
            se <- get_col(df, k, "theta_se")
            dur <- get_col(df, k, "duration")

            n_eff <- sum(!is.na(pval))
            rej_k <- if (n_eff == 0) NA_integer_ else sum(pval < alpha, na.rm = TRUE)
            rej_rt <- if (n_eff == 0) NA_real_ else rej_k / n_eff

            if (with_accept && n_eff > 0) {
                lo_k <- stats::qbinom((1 - ci_level) / 2, size = n_eff, prob = alpha)
                hi_k <- stats::qbinom((1 + ci_level) / 2, size = n_eff, prob = alpha)
                acc_lo <- lo_k / n_eff
                acc_hi <- hi_k / n_eff
                within <- !is.na(rej_rt) &&
                    rej_rt >= acc_lo &&
                    rej_rt <= acc_hi
            } else {
                acc_lo <- NA_real_
                acc_hi <- NA_real_
                within <- NA
            }

            ci_lohi <- if (n_eff > 0 && is.finite(rej_k)) binom_ci_exact(rej_k, n_eff, level = ci_level_metric) else c(NA_real_, NA_real_)

            data.frame(
                Method_Key = k,
                Method_Name = unname(method_names[[k]]),
                RejectRate = rej_rt,
                Reject_Count = rej_k,
                n_sims = n_eff,
                CI_Low = ci_lohi[1],
                CI_High = ci_lohi[2],
                Accept_Low = acc_lo,
                Accept_High = acc_hi,
                Within_Accept = within,
                Mean_Z = if (all(is.na(z))) NA_real_ else mean(z, na.rm = TRUE),
                Mean_SE = if (all(is.na(se))) NA_real_ else mean(se, na.rm = TRUE),
                Mean_Duration = if (all(is.na(dur))) NA_real_ else mean(dur, na.rm = TRUE),
                stringsAsFactors = FALSE
            )
        })
        stats <- do.call(rbind, rows)
        ord_keys <- names(method_names)[names(method_names) %in% stats$Method_Key] # 保序
        lvl_names <- unname(method_names[ord_keys])
        stats <- stats[match(ord_keys, stats$Method_Key), , drop = FALSE]
        stats$Method_Name <- factor(stats$Method_Name, levels = lvl_names)
        stats
    }

    # ---- prep data ----
    df_type1 <- as_df(df_list_type1)
    df_power1 <- as_df(df_list_power1)
    has_power2 <- !is.null(df_list_power2)

    stats_type1 <- compute_stats(df_type1, method_names, alpha, with_accept = TRUE, ci_level = ci_level)
    stats_power1 <- compute_stats(df_power1, method_names, alpha, with_accept = FALSE)
    stats_power2 <- NULL
    if (has_power2) {
        df_power2 <- as_df(df_list_power2)
        stats_power2 <- compute_stats(df_power2, method_names, alpha, with_accept = FALSE)
    }

    # 水平与标签
    if (has_power2) {
        stopifnot(length(power_labels) == 2)
        lvl_vec <- c("Type I Error", power_labels[1], power_labels[2])
        p1_label <- power_labels[1]
        p2_label <- power_labels[2]
    } else {
        lvl_vec <- c("Type I Error", "Power")
        p1_label <- "Power"
        p2_label <- NULL
    }

    # 组合成长表
    type1_df <- transform(stats_type1,
        Metric = factor("Type I Error", levels = lvl_vec),
        Value = as.numeric(RejectRate),
        Lower = as.numeric(CI_Low),
        Upper = as.numeric(CI_High)
    )
    power1_df <- transform(stats_power1,
        Metric = factor(p1_label, levels = lvl_vec),
        Value = as.numeric(RejectRate),
        Lower = as.numeric(CI_Low),
        Upper = as.numeric(CI_High)
    )
    if (has_power2) {
        power2_df <- transform(stats_power2,
            Metric = factor(p2_label, levels = lvl_vec),
            Value = as.numeric(RejectRate),
            Lower = as.numeric(CI_Low),
            Upper = as.numeric(CI_High)
        )
        plot_df <- rbind(type1_df, power1_df, power2_df)
    } else {
        plot_df <- rbind(type1_df, power1_df)
    }

    # Type I 接受域复制到总表
    plot_df$Accept_Low <- NA_real_
    plot_df$Accept_High <- NA_real_
    idx_type1 <- plot_df$Metric == "Type I error rate"
    plot_df$Accept_Low[idx_type1] <- stats_type1$Accept_Low[match(
        plot_df$Method_Key[idx_type1],
        stats_type1$Method_Key
    )]
    plot_df$Accept_High[idx_type1] <- stats_type1$Accept_High[match(plot_df$Method_Key[idx_type1], stats_type1$Method_Key)]

    # y 轴范围
    if (is.null(y_limits)) {
        vmax <- suppressWarnings(max(plot_df$Upper, plot_df$Value, na.rm = TRUE))
        if (!is.finite(vmax)) vmax <- 1
        y_limits <- c(0, max(1, vmax) + 0.05)
    }

    # 参考线
    if (is.null(reference_line_type1)) reference_line_type1 <- alpha

    # 文本标签
    label_str <- formatC(plot_df$Value, digits = label_digits, format = "f")

    # === 新：按方法分组的配色（a 用蓝系，其余用粉系） ===
    plot_df$Group <- ifelse(plot_df$Method_Key == method_key_for_blue, "A", "Other")
    # 为每个组在每个 Metric 上生成色阶
    n_metrics <- length(lvl_vec)
    tones_blue <- make_tones(blue_base, n_metrics)
    names(tones_blue) <- lvl_vec
    tones_pink <- make_tones(pink_base, n_metrics)
    names(tones_pink) <- lvl_vec

    # 组合键：Metric__Group
    plot_df$FillKey <- paste0(as.character(plot_df$Metric), "__", plot_df$Group)
    fill_vals <- c(
        setNames(paste0(tones_blue[levels(plot_df$Metric)]), paste0(levels(plot_df$Metric), "__A")),
        setNames(paste0(tones_pink[levels(plot_df$Metric)]), paste0(levels(plot_df$Metric), "__Other"))
    )
    # —— 固定展示顺序：先 Type I，再两个 power；且每个都按 蓝(A)→粉(Other) ——
    metric_lvls <- levels(plot_df$Metric) # 已按 lvl_vec = c("Type I Error", power1, power2) 定义
    fill_levels <- as.vector(rbind(
        paste0(metric_lvls, "__A"),
        paste0(metric_lvls, "__Other")
    ))
    # 图例标签（你要“蓝色那批 / 红色那批”都出现——这里给出简短后缀）
    labels_all <- as.vector(rbind(
        paste0(metric_lvls, "（蓝）"),
        paste0(metric_lvls, "（粉）")
    ))

    # 关键：把 FillKey 变成 factor，并按 fill_levels 固定顺序
    plot_df$FillKey <- factor(plot_df$FillKey, levels = fill_levels)
    # ---- 绘图 ----
    dodge <- ggplot2::position_dodge(width = dodge_width)
    p <- ggplot2::ggplot(
        plot_df,
        ggplot2::aes(x = Method_Name, y = Value, fill = FillKey)
    ) +
        ggplot2::geom_col(position = dodge, width = bar_width, show.legend = TRUE) +
        {
            if (draw_ci) {
                ggplot2::geom_errorbar(ggplot2::aes(ymin = Lower, ymax = Upper),
                    position = dodge, width = ci_width, linewidth = ci_linewidth
                )
            }
        } +
        {
            if (show_accept_region) {
                ggplot2::geom_errorbar(
                    data = subset(plot_df, Metric == "Type I Error" &
                        is.finite(Accept_Low) &
                        is.finite(Accept_High)),
                    ggplot2::aes(ymin = Accept_Low, ymax = Accept_High),
                    position = dodge, width = ci_width, linewidth = accept_linewidth,
                    linetype = "longdash", color = "black"
                )
            }
        } +
        {
            if (isTRUE(show_labels)) {
                ggplot2::geom_text(ggplot2::aes(label = label_str),
                    position = dodge, vjust = -0.35, size = text_size
                )
            }
        } +
        {
            # —— 固定图例顺序：第一排蓝（__A），第二排粉（__Other）——
            metric_lvls <- levels(plot_df$Metric) # c("Type I Error", power1, power2)
            fill_levels_blue <- paste0(metric_lvls, "__A") # 蓝排：Type I, power1, power2
            fill_levels_pink <- paste0(metric_lvls, "__Other") # 粉排：Type I, power1, power2
            fill_levels <- c(fill_levels_blue, fill_levels_pink)

            # 可选：标签是否加后缀（同名会显示两次没问题）
            labels_all <- c(metric_lvls, metric_lvls) # 或 c(paste0(metric_lvls,"（蓝）"), paste0(metric_lvls,"（粉）"))

            # 关键：把 FillKey 设为 factor 并锁定顺序（也影响柱子并列顺序）
            plot_df$FillKey <- factor(plot_df$FillKey, levels = fill_levels)

            ggplot2::scale_fill_manual(
                values = fill_vals,
                limits = fill_levels, # 决定顺序
                breaks = fill_levels, # 全部显示（蓝排在前，粉排在后）
                labels = labels_all,
                guide = ggplot2::guide_legend(title = NULL, nrow = 2, byrow = TRUE)
                # 如需让方块更清晰，可加：override.aes = list(colour = "grey40")
            )
        } +
        ggplot2::scale_y_continuous(
            limits = y_limits,
            expand = ggplot2::expansion(mult = c(0, 0.05))
        ) +
        {
            if (!is.null(reference_line_type1) && is.finite(reference_line_type1)) {
                ggplot2::geom_hline(
                    yintercept = reference_line_type1,
                    linetype = "dashed", color = "black", linewidth = 0.6
                )
            }
        } +
        {
            if (!is.null(reference_line_power) && is.finite(reference_line_power)) {
                ggplot2::geom_hline(
                    yintercept = reference_line_power,
                    linetype = "dotted", color = "black", linewidth = 0.6
                )
            }
        } +
        ggplot2::labs(title = title, subtitle = subtitle, x = NULL, y = NULL) +
        ggplot2::scale_x_discrete(drop = FALSE) +
        ggplot2::coord_cartesian(clip = "off") +
        ggplot2::theme_classic(base_size = 12) +
        ggplot2::theme(
            aspect.ratio = aspect_ratio,
            # —— 轴文字样式 ——
            axis.text.x = ggplot2::element_text(angle = x_angle, hjust = x_hjust, vjust = x_vjust, face = x_face),
            axis.title.x = ggplot2::element_blank(),
            axis.title.y = ggplot2::element_blank(),
            # —— 背景与网格（去灰背景）——
            panel.background = ggplot2::element_rect(fill = "white", colour = NA),
            plot.background = ggplot2::element_rect(fill = "white", colour = NA),
            panel.grid.major = ggplot2::element_blank(),
            panel.grid.minor = ggplot2::element_blank(),
            # —— 图例 ——
            legend.position = legend_position,
            legend.background = ggplot2::element_blank(),
            legend.key = ggplot2::element_blank(),
            # —— 其他 ——
            plot.title = ggplot2::element_text(hjust = 0.5),
            plot.margin = ggplot2::margin(t = 10, r = 10, b = 30, l = 10)
        )

    violate_methods <- as.character(stats_type1$Method_Name[!is.na(stats_type1$Within_Accept) & !stats_type1$Within_Accept])

    # 输出
    out <- list(
        plot = p,
        stats_type1 = stats_type1[, c(
            "Method_Key", "Method_Name", "RejectRate", "Reject_Count", "n_sims",
            "CI_Low", "CI_High",
            "Accept_Low", "Accept_High", "Within_Accept",
            "Mean_Z", "Mean_SE", "Mean_Duration"
        )],
        stats_power1 = stats_power1[, c(
            "Method_Key", "Method_Name", "RejectRate", "Reject_Count", "n_sims",
            "CI_Low", "CI_High",
            "Mean_Z", "Mean_SE", "Mean_Duration"
        )],
        violated_methods = violate_methods,
        excluded_methods = exclude_methods,
        palette_used = fill_vals
    )
    if (has_power2) {
        out$stats_power2 <- stats_power2[, c(
            "Method_Key", "Method_Name", "RejectRate", "Reject_Count", "n_sims",
            "CI_Low", "CI_High",
            "Mean_Z", "Mean_SE", "Mean_Duration"
        )]
    }
    out
}
create_grouped_type1_power_plot <- function(
  df_list_type1,
  df_list_power1,
  df_list_power2 = NULL, # 第二组真值下的 power（可选）
  method_names, # 具名向量，如 c(a="MRcML-family-MA", b="MR-family", ...)
  alpha = 0.05,
  ci_level = 0.95, # 一类错误接受域置信度（仅用于 show_accept_region）
  title = "Type I Error vs Power",
  subtitle = NULL,
  colors = NULL, # 兼容保留：不再使用
  darken_factor = 0.15, # 兼容保留：不再使用
  grey_color = "grey60", # 单一 power 情况下的灰色（向后兼容）
  power_colors = c("grey40", "grey70"), # 兼容保留：不再使用（新的配色逻辑已替代）
  power_labels = c("cause effect = 0.025", "cause effect = 0.05"),
  label_digits = 3,
  y_limits = NULL,
  reference_line_type1 = NULL, # 若为 NULL，则自动画在 alpha
  reference_line_power = NULL, # 可选的 power 参考线
  x_angle = 40, x_face = "italic", x_hjust = 1, x_vjust = 1,
  legend_position = "top",
  # --- 控制项 ---
  draw_ci = FALSE, # 是否画每根柱子的二项精确置信区间
  ci_level_metric = 0.95, # 柱子的 CI 置信度
  show_accept_region = FALSE, # 是否在 Type I 柱子上画“接受域”误差线
  ci_linewidth = 0.5,
  accept_linewidth = 0.7,
  ci_width = 0.25, # 误差线“帽檐”宽度
  bar_width = 0.7,
  dodge_width = 0.8,
  text_size = 1,
  show_labels = FALSE, # 是否在柱子上显示数值标签
  aspect_ratio = 1,
  # --- 方法筛选与配色控制 ---
  exclude_methods = c("b"), # ★ 默认不画 b 方法
  method_key_for_blue = "a", # ★ 这一方法用蓝色系
  blue_base = "#77bbdd", # ★ a 方法色系基色
  pink_base = "#eeb8c4" # ★ 其他方法色系基色
) {
    stopifnot(!is.null(names(method_names)), all(names(method_names) != ""))

    # ---- helpers ----
    as_df <- function(x) {
        if (is.data.frame(x)) {
            return(x)
        }
        if (is.list(x)) {
            dfs <- Filter(is.data.frame, x)
            if (length(dfs) == 0) stop("list 中不含 data.frame。")
            do.call(rbind, dfs)
        } else {
            stop("输入应为 data.frame 或含 data.frame 的 list。")
        }
    }

    get_col <- function(df, k, suffix) {
        nm <- paste0(k, "_", suffix)
        if (nm %in% names(df)) df[[nm]] else rep(NA_real_, nrow(df))
    }

    binom_ci_exact <- function(k, n, level = 0.95) {
        if (!is.finite(n) || n <= 0 || is.na(k)) {
            return(c(NA_real_, NA_real_))
        }
        a <- 1 - level
        lo <- if (k == 0) 0 else stats::qbeta(a / 2, k, n - k + 1)
        hi <- if (k == n) 1 else stats::qbeta(1 - a / 2, k + 1, n - k)
        c(lo, hi)
    }

    mix_col <- function(col1, col2, t) {
        c1 <- grDevices::col2rgb(col1) / 255
        c2 <- grDevices::col2rgb(col2) / 255
        m <- (1 - t) * c1 + t * c2
        grDevices::rgb(m[1], m[2], m[3])
    }

    make_tones <- function(base_col, n, max_light = 0.70) {
        if (n <= 1) {
            return(rep(base_col, n))
        }
        tvals <- seq(0, max_light, length.out = n)
        vapply(tvals, function(t) mix_col(base_col, "#FFFFFF", t), character(1))
    }

    # 先滤掉不想画的方法
    if (!is.null(exclude_methods) && length(exclude_methods)) {
        method_names <- method_names[!(names(method_names) %in% exclude_methods)]
    }
    if (!length(method_names)) stop("过滤后无可用的方法。")

    # 统计
    compute_stats <- function(df, method_names, alpha, with_accept = FALSE, ci_level = 0.95) {
        keys_in_data <- names(method_names)[vapply(names(method_names), function(k) {
            any(startsWith(names(df), paste0(k, "_")))
        }, logical(1))]
        if (length(keys_in_data) == 0) stop("在数据中未找到与 method_names 对应的方法列。")

        rows <- lapply(keys_in_data, function(k) {
            pval <- get_col(df, k, "pvalue")
            z <- get_col(df, k, "z")
            se <- get_col(df, k, "theta_se")
            dur <- get_col(df, k, "duration")

            n_eff <- sum(!is.na(pval))
            rej_k <- if (n_eff == 0) NA_integer_ else sum(pval < alpha, na.rm = TRUE)
            rej_rt <- if (n_eff == 0) NA_real_ else rej_k / n_eff

            if (with_accept && n_eff > 0) {
                lo_k <- stats::qbinom((1 - ci_level) / 2, size = n_eff, prob = alpha)
                hi_k <- stats::qbinom((1 + ci_level) / 2, size = n_eff, prob = alpha)
                acc_lo <- lo_k / n_eff
                acc_hi <- hi_k / n_eff
                within <- !is.na(rej_rt) &&
                    rej_rt >= acc_lo &&
                    rej_rt <= acc_hi
            } else {
                acc_lo <- NA_real_
                acc_hi <- NA_real_
                within <- NA
            }

            ci_lohi <- if (n_eff > 0 && is.finite(rej_k)) binom_ci_exact(rej_k, n_eff, level = ci_level_metric) else c(NA_real_, NA_real_)

            data.frame(
                Method_Key = k,
                Method_Name = unname(method_names[[k]]),
                RejectRate = rej_rt,
                Reject_Count = rej_k,
                n_sims = n_eff,
                CI_Low = ci_lohi[1],
                CI_High = ci_lohi[2],
                Accept_Low = acc_lo,
                Accept_High = acc_hi,
                Within_Accept = within,
                Mean_Z = if (all(is.na(z))) NA_real_ else mean(z, na.rm = TRUE),
                Mean_SE = if (all(is.na(se))) NA_real_ else mean(se, na.rm = TRUE),
                Mean_Duration = if (all(is.na(dur))) NA_real_ else mean(dur, na.rm = TRUE),
                stringsAsFactors = FALSE
            )
        })
        stats <- do.call(rbind, rows)
        ord_keys <- names(method_names)[names(method_names) %in% stats$Method_Key]
        lvl_names <- unname(method_names[ord_keys])
        stats <- stats[match(ord_keys, stats$Method_Key), , drop = FALSE]
        stats$Method_Name <- factor(stats$Method_Name, levels = lvl_names)
        stats
    }

    # ---- prep data ----
    df_type1 <- as_df(df_list_type1)
    df_power1 <- as_df(df_list_power1)
    has_power2 <- !is.null(df_list_power2)

    stats_type1 <- compute_stats(df_type1,
        method_names, alpha,
        with_accept = TRUE, ci_level = ci_level
    )
    stats_power1 <- compute_stats(df_power1,
        method_names, alpha,
        with_accept = FALSE
    )
    stats_power2 <- NULL
    if (has_power2) {
        df_power2 <- as_df(df_list_power2)
        stats_power2 <- compute_stats(df_power2, method_names, alpha, with_accept = FALSE)
    }

    # 水平与标签 —— 全部统一用 "Type I error rate"
    if (has_power2) {
        stopifnot(length(power_labels) == 2)
        lvl_vec <- c("Type I error rate", power_labels[1], power_labels[2])
        p1_label <- power_labels[1]
        p2_label <- power_labels[2]
    } else {
        lvl_vec <- c("Type I error rate", "Power")
        p1_label <- "Power"
        p2_label <- NULL
    }

    # 组合成长表
    type1_df <- transform(stats_type1,
        Metric = factor("Type I error rate", levels = lvl_vec),
        Value = as.numeric(RejectRate),
        Lower = as.numeric(CI_Low),
        Upper = as.numeric(CI_High)
    )
    power1_df <- transform(stats_power1,
        Metric = factor(p1_label, levels = lvl_vec),
        Value = as.numeric(RejectRate),
        Lower = as.numeric(CI_Low),
        Upper = as.numeric(CI_High)
    )
    if (has_power2) {
        power2_df <- transform(stats_power2,
            Metric = factor(p2_label, levels = lvl_vec),
            Value = as.numeric(RejectRate),
            Lower = as.numeric(CI_Low),
            Upper = as.numeric(CI_High)
        )
        plot_df <- rbind(type1_df, power1_df, power2_df)
    } else {
        plot_df <- rbind(type1_df, power1_df)
    }

    # Type I 接受域复制到总表（按每个方法自己的 n_sims）
    plot_df$Accept_Low <- NA_real_
    plot_df$Accept_High <- NA_real_
    idx_type1 <- !is.na(plot_df$Metric) & plot_df$Metric == "Type I error rate"
    plot_df$Accept_Low[idx_type1] <- stats_type1$Accept_Low[match(
        plot_df$Method_Key[idx_type1],
        stats_type1$Method_Key
    )]
    plot_df$Accept_High[idx_type1] <- stats_type1$Accept_High[match(
        plot_df$Method_Key[idx_type1],
        stats_type1$Method_Key
    )]

    # y 轴范围
    if (is.null(y_limits)) {
        vmax <- suppressWarnings(max(plot_df$Upper, plot_df$Value, na.rm = TRUE))
        if (!is.finite(vmax)) vmax <- 1
        y_limits <- c(0, max(1, vmax) + 0.05)
    }

    # 若参考线未指定，则默认画在 alpha
    if (is.null(reference_line_type1)) {
        reference_line_type1 <- alpha
    }

    # 文本标签
    label_str <- formatC(plot_df$Value, digits = label_digits, format = "f")

    # === 按方法分组的配色（a 用蓝系，其余用粉系） ===
    plot_df$Group <- ifelse(plot_df$Method_Key == method_key_for_blue, "A", "Other")
    n_metrics <- length(lvl_vec)
    tones_blue <- make_tones(blue_base, n_metrics)
    names(tones_blue) <- lvl_vec
    tones_pink <- make_tones(pink_base, n_metrics)
    names(tones_pink) <- lvl_vec

    # 组合键：Metric__Group
    plot_df$FillKey <- paste0(as.character(plot_df$Metric), "__", plot_df$Group)
    fill_vals <- c(
        setNames(paste0(tones_blue[levels(plot_df$Metric)]), paste0(levels(plot_df$Metric), "__A")),
        setNames(paste0(tones_pink[levels(plot_df$Metric)]), paste0(levels(plot_df$Metric), "__Other"))
    )
    metric_lvls <- levels(plot_df$Metric)
    fill_levels <- as.vector(rbind(
        paste0(metric_lvls, "__A"),
        paste0(metric_lvls, "__Other")
    ))
    plot_df$FillKey <- factor(plot_df$FillKey, levels = fill_levels)

    # ---- 绘图 ----
    dodge <- ggplot2::position_dodge(width = dodge_width)
    p <- ggplot2::ggplot(
        plot_df,
        ggplot2::aes(x = Method_Name, y = Value, fill = FillKey)
    ) +
        ggplot2::geom_col(
            position = dodge,
            width = bar_width,
            show.legend = TRUE,
            colour = "black", # 每个条都有黑色边框
            linewidth = 0.25
        ) +
        {
            if (draw_ci) {
                ggplot2::geom_errorbar(
                    ggplot2::aes(ymin = Lower, ymax = Upper),
                    position = dodge, width = ci_width, linewidth = ci_linewidth
                )
            }
        } +
        {
            if (show_accept_region) {
                ggplot2::geom_errorbar(
                    data = subset(
                        plot_df,
                        !is.na(Metric) &
                            Metric == "Type I error rate" &
                            is.finite(Accept_Low) &
                            is.finite(Accept_High)
                    ),
                    ggplot2::aes(ymin = Accept_Low, ymax = Accept_High),
                    position = dodge, width = ci_width, linewidth = accept_linewidth,
                    linetype = "longdash", color = "black"
                )
            }
        } +
        {
            if (isTRUE(show_labels)) {
                ggplot2::geom_text(
                    ggplot2::aes(label = label_str),
                    position = dodge, vjust = -0.35, size = text_size
                )
            }
        } +
        {
            # 图例顺序：蓝排在前，粉排在后
            metric_lvls <- levels(plot_df$Metric)
            fill_levels_blue <- paste0(metric_lvls, "__A")
            fill_levels_pink <- paste0(metric_lvls, "__Other")
            fill_levels <- c(fill_levels_blue, fill_levels_pink)
            labels_all <- c(metric_lvls, metric_lvls)

            plot_df$FillKey <- factor(plot_df$FillKey, levels = fill_levels)

            ggplot2::scale_fill_manual(
                values = fill_vals,
                limits = fill_levels,
                breaks = fill_levels,
                labels = labels_all,
                guide = ggplot2::guide_legend(title = NULL, nrow = 2, byrow = TRUE)
            )
        } +
        ggplot2::scale_y_continuous(
            limits = y_limits,
            expand = ggplot2::expansion(mult = c(0, 0.05))
        ) +
        {
            # ★ 这里画一条 alpha=0.05 的参考线（若 alpha=0.05）
            if (!is.null(reference_line_type1) && is.finite(reference_line_type1)) {
                ggplot2::geom_hline(
                    yintercept = reference_line_type1,
                    linetype = "dashed", color = "black", linewidth = 0.6
                )
            }
        } +
        {
            if (!is.null(reference_line_power) && is.finite(reference_line_power)) {
                ggplot2::geom_hline(
                    yintercept = reference_line_power,
                    linetype = "dotted", color = "black", linewidth = 0.6
                )
            }
        } +
        ggplot2::labs(title = title, subtitle = subtitle, x = NULL, y = NULL) +
        ggplot2::scale_x_discrete(drop = FALSE) +
        ggplot2::coord_cartesian(clip = "off") +
        ggplot2::theme_classic(base_size = 12) +
        ggplot2::theme(
            aspect.ratio = aspect_ratio,
            axis.text.x = ggplot2::element_text(angle = x_angle, hjust = x_hjust, vjust = x_vjust, face = x_face),
            axis.title.x = ggplot2::element_blank(),
            axis.title.y = ggplot2::element_blank(),
            panel.background = ggplot2::element_rect(fill = "white", colour = NA),
            plot.background = ggplot2::element_rect(fill = "white", colour = NA),
            panel.grid.major = ggplot2::element_blank(),
            panel.grid.minor = ggplot2::element_blank(),
            legend.position = legend_position,
            legend.background = ggplot2::element_blank(),
            legend.key = ggplot2::element_blank(),
            plot.title = ggplot2::element_text(hjust = 0.5),
            plot.margin = ggplot2::margin(t = 10, r = 10, b = 30, l = 10)
        )

    violate_methods <- as.character(
        stats_type1$Method_Name[!is.na(stats_type1$Within_Accept) & !stats_type1$Within_Accept]
    )

    out <- list(
        plot = p,
        stats_type1 = stats_type1[, c(
            "Method_Key", "Method_Name", "RejectRate", "Reject_Count", "n_sims",
            "CI_Low", "CI_High",
            "Accept_Low", "Accept_High", "Within_Accept",
            "Mean_Z", "Mean_SE", "Mean_Duration"
        )],
        stats_power1 = stats_power1[, c(
            "Method_Key", "Method_Name", "RejectRate", "Reject_Count", "n_sims",
            "CI_Low", "CI_High",
            "Mean_Z", "Mean_SE", "Mean_Duration"
        )],
        violated_methods = violate_methods,
        excluded_methods = exclude_methods,
        palette_used = fill_vals
    )
    if (has_power2) {
        out$stats_power2 <- stats_power2[, c(
            "Method_Key", "Method_Name", "RejectRate", "Reject_Count", "n_sims",
            "CI_Low", "CI_High",
            "Mean_Z", "Mean_SE", "Mean_Duration"
        )]
    }
    out
}
if (FALSE) {
    set_triplet_preload(
        sim_function_name = "triplet_family_simulation_once_robust",
        preload_scripts = c("/home/jiahaomai/桌面/cML_family_ver2/统计模拟/MR 模拟（单次）.R"),
        rep_index_arg = NULL # 如果你的单次函数需要知道“第几次”，否则可留空
    )
    hashes <- run_parallel_simulations_v2(
        param_list = param_list,
        n_replications = 1000,
        output_dir = "simulation_f",
        mini_batch_size = 1000, # 极小批次
        max_cores_per_batch = 11, # 单核心更安全
        save_frequency = 3, # 频繁保存
        memory_limit_mb = 16000 # 严格内存限制
    )
    comb_test <- "comb_00020"


    test <- summarize_sim_rds(hashes[20])
    mean(test[[1]]$a_pvalue < 0.05)
    mean(test[[1]]$b_pvalue < 0.05)


    # 子集分析
    if (FALSE) {
        filtered <- filter_param_combinations(
            combs = param_InSide,
            filter_fun = function(comb) {
                with(
                    comb,
                    n %in% 30000 &&
                        rho_inside_os %in% c(0.3, 0.6, 0) &&
                        rho_inside_fs %in% c(0.3, 0.6, 0) &&
                        rho_inside_ms %in% c(0.3, 0.6, 0) &&
                        beta_exp_to_out %in% c(0, 0.1) &&
                        pi_valid_os %in% c(0.7, 0.9) &&
                        pi_valid_fs %in% c(0.7, 0.9)
                )
            }
        )
        length(filtered)
        filtered[1]
        hashes <- run_parallel_simulations_v2(
            param_list = filtered,
            n_replications = 1000,
            output_dir = "simulation_f",
            mini_batch_size = 500, # 极小批次
            max_cores_per_batch = 11, # 单核心更安全
            save_frequency = 3, # 频繁保存
            memory_limit_mb = 16000 # 严格内存限制
        )
        test <- summarize_sim_rds(hashes)
    }


    test$d9ee3fa42816
    colors_new <- c(
        Tomori_Takamatsu = "#77bbdd", # MyGO
        Anon_Chihaya = "#ff8899", # MyGO
        Soyo_Nagasaki = "#ffdd88", # MyGO
        Taki_Shiina = "#7777aa", # MyGO
        Raana_Kaname = "#77dd77", # MyGO
        Hitori_Gotoh = "#eeb8c4", # Bocchi
        Ryo_Yamada = "#4061a0", # Bocchi
        Ikuyo_Kita = "#d0574e", # Bocchi
        Nijika_Ijichi = "#e6d47b", # Bocchi
        Kikuri_Hiroi = "#b784a7" # Bocchi（按“mauve pink”发色做的近似值）
    )

    colors_new <- c(
        "#77bbdd", # MyGO
        "#ff8899", # MyGO
        "#ffdd88", # MyGO
        "#7777aa", # MyGO
        "#77dd77", # MyGO
        "#eeb8c4", # Bocchi
        "#4061a0", # Bocchi
        "#d0574e", # Bocchi
        "#e6d47b", # Bocchi
        "#b784a7" # Bocchi（按“mauve pink”发色做的近似值）
    )


    method_names <- c(
        "b" = "MRcML-family",
        "a" = "MRcML-F",
        "c" = "IVW-F",
        "d" = "MR-Egger-F",
        "e" = "MR-lasso-F",
        "f" = "MRcML",
        "g" = "IVW",
        "h" = "MR-Egger",
        "i" = "MR-lasso"
    )

    filtered$comb_00017
    plot_1 <- create_grouped_type1_power_plot(
        df_list_type1 = test$`783ee4599f5d`, df_list_power = test$`06bb1c363509`,
        method_names, # 必填：具名向量，如 c(a="方法A", b="方法B", ...)
        alpha = 0.05,
        title = "Type I Error vs Power",
        subtitle = NULL,
        colors = colors_new, # 可选：基色；power 会自动加深
        darken_factor = 0.5, # power 加深力度（0~1）
        label_digits = 2,
        y_limits = NULL,
        reference_line_type1 = NULL, # 默认画在 alpha
        reference_line_power = NULL, # 默认为空（不画）
        x_angle = 40, x_face = "italic", x_hjust = 1, x_vjust = 1
    )
    plot_1$plot
    ggsave("my_plot.png", plot_1$plot)

    test_2 <- create_plot_wide(
        df_wide = test$`783ee4599f5d`,
        title = "Power (α=0.05)",
        metric_col = "Power",
        colors = colors,
        method_names = method_names,
        alpha = 0.05
    )
    str(test)
    test_2$plot
    p_ab <- wrap_plots(
        plotlist = list(test_1$plot, test_2$plot),
        nrow = 1, ncol = 2
    ) +
        plot_annotation(
            tag_levels = "A", # 自动生成 A, B, C, ...
            theme = theme(
                plot.tag = element_text(face = "bold", size = 14),
                plot.tag.position = c(0.01, 0.98) # 左上角（x=0.01, y=0.98）
            )
        )
    p_ab
}

# 主绘图
if (FALSE) {
    method_names <- c(
        "a" = "MRcML-family-MA",
        "b" = "MR-family",
        "c" = "MRcML-F",
        "d" = "MR-IVW-F",
        "e" = "MR-Egger-F",
        "f" = "MR-lasso-F",
        "g" = "MRcML",
        "h" = "MR-IVW",
        "i" = "MR-Egger",
        "j" = "MR-lasso"
    )

    plot_box_function <- function(param_list, filter_fun, title = "test") {
        # ---- 1) 按条件筛选参数组合 ----
        plot_1_data_index <- filter_param_combinations(
            combs = param_list,
            filter_fun = filter_fun
        )

        # 若筛选结果为空，直接提示过滤参数有问题
        if (is.null(plot_1_data_index) || length(plot_1_data_index) == 0) {
            stop("过滤参数设置错误：没有匹配到任何参数组合。")
        }

        # ---- 2) 运行仿真（加错误捕获，便于诊断）----
        plot_1_data <- tryCatch(
            run_parallel_simulations_v2(
                param_list = plot_1_data_index,
                n_replications = 1000,
                output_dir = "simulation_f_2",
                mini_batch_size = 500, # 极小批次
                max_cores_per_batch = 11, # 单核心更安全（此处保留原值）
                save_frequency = 3, # 频繁保存
                memory_limit_mb = 16000 # 严格内存限制
            ),
            error = function(e) {
                stop(sprintf("仿真执行失败：%s", conditionMessage(e)))
            }
        )

        # ---- 3) 汇总结果 ----
        plot_1_data_summary <- summarize_sim_rds(plot_1_data)

        # 判空：list 为 NULL / 长度为 0，或其中元素为空数据帧/空列表
        is_empty_obj <- function(x) {
            is.null(x) ||
                (is.data.frame(x) && nrow(x) == 0) ||
                (is.list(x) && length(x) == 0)
        }

        if (is.null(plot_1_data_summary) ||
            length(plot_1_data_summary) == 0 ||
            all(vapply(plot_1_data_summary, is_empty_obj, logical(1)))) {
            stop("过滤参数设置错误：汇总结果为空（可能是筛选过严或无有效仿真输出）。")
        }

        # 可进一步确保结构满足 create_grouped_type1_power_plot 的预期
        if (length(plot_1_data_summary) < 2) {
            stop("过滤参数设置错误：汇总结果结构不完整。")
        }

        # ---- 4) 画图 ----
        plot_1 <- create_grouped_type1_power_plot(
            df_list_type1 = plot_1_data_summary[[1]],
            df_list_power1 = plot_1_data_summary[[2]],
            df_list_power2 = plot_1_data_summary[[3]],
            title = title,
            method_names = method_names,
            show_labels = FALSE
        )

        return(plot_1)
    }

    test_plot_1$plot

    test_plot_1 <- plot_box_function(param_list, filter_fun = function(comb) {
        with(comb, n_snps %in% 10L &&
            n %in% c(20000) &&
            gamma_mu_fs %in% c(0.07) &&
            gamma_mu_ms %in% c(0.1) &&
            rho_inside_os %in% c(0) &&
            rho_inside_fs %in% c(0) &&
            rho_inside_ms %in% c(0) &&
            beta_exp_to_out %in% c(0, 0.025, 0.05) &&
            pi_valid_os %in% c(0.9) &&
            pi_valid_fs %in% c(0.9))
    }, title = "10% invalid, InSIDE Hold, n = 20000")
    test_plot_2 <- plot_box_function(param_list, filter_fun = function(comb) {
        with(comb, n_snps %in% 10L &&
            n %in% c(30000) &&
            gamma_mu_fs %in% c(0.07) &&
            gamma_mu_ms %in% c(0.1) &&
            rho_inside_os %in% c(0) &&
            rho_inside_fs %in% c(0) &&
            rho_inside_ms %in% c(0) &&
            beta_exp_to_out %in% c(0, 0.025, 0.05) &&
            pi_valid_os %in% c(0.9) &&
            pi_valid_fs %in% c(0.9))
    }, title = "10% invalid, InSIDE Hold, n = 30000")
    test_plot_3 <- plot_box_function(param_list, filter_fun = function(comb) {
        with(comb, n_snps %in% 10L &&
            n %in% c(40000) &&
            gamma_mu_fs %in% c(0.07) &&
            gamma_mu_ms %in% c(0.1) &&
            rho_inside_os %in% c(0) &&
            rho_inside_fs %in% c(0) &&
            rho_inside_ms %in% c(0) &&
            beta_exp_to_out %in% c(0, 0.025, 0.05) &&
            pi_valid_os %in% c(0.9) &&
            pi_valid_fs %in% c(0.9))
    }, title = "10% invalid, InSIDE Hold, n = 40000")

    test_plot_4 <- plot_box_function(param_list, filter_fun = function(comb) {
        with(comb, n_snps %in% 10L &&
            n %in% c(20000) &&
            gamma_mu_fs %in% c(0.07) &&
            gamma_mu_ms %in% c(0.1) &&
            rho_inside_os %in% c(0.3) &&
            rho_inside_fs %in% c(0.3) &&
            rho_inside_ms %in% c(0.3) &&
            beta_exp_to_out %in% c(0, 0.025, 0.05) &&
            pi_valid_os %in% c(0.9) &&
            pi_valid_fs %in% c(0.9))
    }, title = "10% invalid, InSIDE Unhold, n = 20000")
    test_plot_5 <- plot_box_function(param_list, filter_fun = function(comb) {
        with(comb, n_snps %in% 10L &&
            n %in% c(30000) &&
            gamma_mu_fs %in% c(0.07) &&
            gamma_mu_ms %in% c(0.1) &&
            rho_inside_os %in% c(0.3) &&
            rho_inside_fs %in% c(0.3) &&
            rho_inside_ms %in% c(0.3) &&
            beta_exp_to_out %in% c(0, 0.025, 0.05) &&
            pi_valid_os %in% c(0.9) &&
            pi_valid_fs %in% c(0.9))
    }, title = "10% invalid, InSIDE Unhold, n = 30000")
    test_plot_6 <- plot_box_function(param_list, filter_fun = function(comb) {
        with(comb, n_snps %in% 10L &&
            n %in% c(40000) &&
            gamma_mu_fs %in% c(0.07) &&
            gamma_mu_ms %in% c(0.1) &&
            rho_inside_os %in% c(0.3) &&
            rho_inside_fs %in% c(0.3) &&
            rho_inside_ms %in% c(0.3) &&
            beta_exp_to_out %in% c(0, 0.025, 0.05) &&
            pi_valid_os %in% c(0.9) &&
            pi_valid_fs %in% c(0.9))
    }, title = "10% invalid, InSIDE Unhold, n = 40000")

    test_plot_7 <- plot_box_function(param_list, filter_fun = function(comb) {
        with(comb, n_snps %in% 10L &&
            n %in% c(20000) &&
            gamma_mu_fs %in% c(0.07) &&
            gamma_mu_ms %in% c(0.1) &&
            rho_inside_os %in% c(0) &&
            rho_inside_fs %in% c(0) &&
            rho_inside_ms %in% c(0) &&
            beta_exp_to_out %in% c(0, 0.025, 0.05) &&
            pi_valid_os %in% c(0.7) &&
            pi_valid_fs %in% c(0.7))
    }, title = "30% invalid, InSIDE Hold, n = 20000")
    test_plot_8 <- plot_box_function(param_list, filter_fun = function(comb) {
        with(comb, n_snps %in% 10L &&
            n %in% c(30000) &&
            gamma_mu_fs %in% c(0.07) &&
            gamma_mu_ms %in% c(0.1) &&
            rho_inside_os %in% c(0) &&
            rho_inside_fs %in% c(0) &&
            rho_inside_ms %in% c(0) &&
            beta_exp_to_out %in% c(0, 0.025, 0.05) &&
            pi_valid_os %in% c(0.7) &&
            pi_valid_fs %in% c(0.7))
    }, title = "30% invalid, InSIDE Hold, n = 30000")
    test_plot_9 <- plot_box_function(param_list, filter_fun = function(comb) {
        with(comb, n_snps %in% 10L &&
            n %in% c(40000) &&
            gamma_mu_fs %in% c(0.07) &&
            gamma_mu_ms %in% c(0.1) &&
            rho_inside_os %in% c(0) &&
            rho_inside_fs %in% c(0) &&
            rho_inside_ms %in% c(0) &&
            beta_exp_to_out %in% c(0, 0.025, 0.05) &&
            pi_valid_os %in% c(0.7) &&
            pi_valid_fs %in% c(0.7))
    }, title = "30% invalid, InSIDE Hold, n = 40000")

    test_plot_10 <- plot_box_function(param_list, filter_fun = function(comb) {
        with(comb, n_snps %in% 10L &&
            n %in% c(20000) &&
            gamma_mu_fs %in% c(0.07) &&
            gamma_mu_ms %in% c(0.1) &&
            rho_inside_os %in% c(0.3) &&
            rho_inside_fs %in% c(0.3) &&
            rho_inside_ms %in% c(0.3) &&
            beta_exp_to_out %in% c(0, 0.025, 0.05) &&
            pi_valid_os %in% c(0.7) &&
            pi_valid_fs %in% c(0.7))
    }, title = "30% invalid, InSIDE Unhold, n = 20000")
    test_plot_11 <- plot_box_function(param_list, filter_fun = function(comb) {
        with(comb, n_snps %in% 10L &&
            n %in% c(30000) &&
            gamma_mu_fs %in% c(0.07) &&
            gamma_mu_ms %in% c(0.1) &&
            rho_inside_os %in% c(0.3) &&
            rho_inside_fs %in% c(0.3) &&
            rho_inside_ms %in% c(0.3) &&
            beta_exp_to_out %in% c(0, 0.025, 0.05) &&
            pi_valid_os %in% c(0.7) &&
            pi_valid_fs %in% c(0.7))
    }, title = "30% invalid, InSIDE Unhold, n = 30000")
    test_plot_12 <- plot_box_function(param_list, filter_fun = function(comb) {
        with(comb, n_snps %in% 10L &&
            n %in% c(40000) &&
            gamma_mu_fs %in% c(0.07) &&
            gamma_mu_ms %in% c(0.1) &&
            rho_inside_os %in% c(0.3) &&
            rho_inside_fs %in% c(0.3) &&
            rho_inside_ms %in% c(0.3) &&
            beta_exp_to_out %in% c(0, 0.025, 0.05) &&
            pi_valid_os %in% c(0.7) &&
            pi_valid_fs %in% c(0.7))
    }, title = "30% invalid, InSIDE Unhold, n = 40000")
    ## 样本量为 30000 部分


    # ---- 0) 依赖 ----
    pkgs <- c("ggplot2", "patchwork")
    to_install <- setdiff(pkgs, rownames(installed.packages()))
    if (length(to_install)) install.packages(to_install)
    library(ggplot2)
    library(patchwork)

    # ---- 1) 参数（可按需修改）----
    base_name <- "test_plot_" # 基础对象名前缀
    idx <- 1:12 # 有多少个就写多少个
    ncol_grid <- 3 # 每行放几个：15 个图通常 5 列 x 3 行
    per_w_in <- 5.8 # 单个小图的宽（英寸）
    per_h_in <- 5.8 # 单个小图的高（英寸）
    outfile <- "绘图文件夹/两个都有多效性/SNPs为10且都有间接遗传效应的条形图.pdf"

    # ---- 2) 收集 ggplot 对象（从每个对象的 $plot 取出）----
    obj_names <- sprintf("%s%d", base_name, idx)
    objs <- mget(obj_names, ifnotfound = list(NULL), inherits = TRUE)

    plots <- lapply(objs, function(x) {
        if (is.null(x)) {
            return(NULL)
        }
        # 只接受真正的 ggplot 对象
        p <- tryCatch(x$plot, error = function(e) NULL)
        if (inherits(p, "ggplot")) p else NULL
    })

    # 丢掉缺失的
    plots <- Filter(Negate(is.null), plots)
    if (length(plots) == 0) stop("没有找到任何 ggplot 对象（检查 test_plot_i$plot 是否存在）。")

    # 统一边距，避免拼接后挤在一起（可选）
    plots <- lapply(plots, function(p) p + theme(plot.margin = margin(4, 4, 4, 4)))

    # ---- 3) 拼图（合并图例到底部）----
    # ---- 3) 拼图（合并图例 + 左上角 A/B/C... 标签）----
    # 先拼好
    combined <- wrap_plots(plots, ncol = ncol_grid, guides = "collect")

    # 给每个子图自动加标签 A, B, C, ...
    combined <- combined + plot_annotation(
        tag_levels = "A", # A, B, C...
        tag_prefix = "", # 不要括号
        tag_suffix = ""
    )

    # 统一样式：标签放左上角、加粗；图例在底部
    combined <- combined & theme(
        legend.position = "bottom",
        plot.tag = element_text(face = "bold", size = 12),
        plot.tag.position = c(0.01, 0.98) # 左上角（x, y），0~1 相对坐标
    )

    # ---- 4) 保存 PDF ----
    nrow_grid <- ceiling(length(plots) / ncol_grid)
    total_w <- ncol_grid * per_w_in
    total_h <- nrow_grid * per_h_in

    # 使用 cairo_pdf 以获得更好的字体/矢量输出（若报错，可去掉 device 参数）
    ggsave(
        filename = outfile,
        plot = combined,
        width = total_w,
        height = total_h,
        units = "in",
        dpi = 300,
        device = cairo_pdf
    )

    message(sprintf("已保存：%s (尺寸：%.1f x %.1f in)", outfile, total_w, total_h))

    # 没有间接遗传效应h
    test_plot_13 <- plot_box_function(param_list, filter_fun = function(comb) {
        with(comb, n_snps %in% 10L &&
            n %in% c(20000) &&
            gamma_mu_fs %in% c(0) &&
            gamma_mu_ms %in% c(0) &&
            rho_inside_os %in% c(0) &&
            rho_inside_fs %in% c(0) &&
            rho_inside_ms %in% c(0) &&
            beta_exp_to_out %in% c(0, 0.025, 0.05) &&
            pi_valid_os %in% c(0.9) &&
            pi_valid_fs %in% c(0.9))
    }, title = "10% invalid, InSIDE Hold, n = 20000")
    test_plot_14 <- plot_box_function(param_list, filter_fun = function(comb) {
        with(comb, n_snps %in% 10L &&
            n %in% c(30000) &&
            gamma_mu_fs %in% c(0) &&
            gamma_mu_ms %in% c(0) &&
            rho_inside_os %in% c(0) &&
            rho_inside_fs %in% c(0) &&
            rho_inside_ms %in% c(0) &&
            beta_exp_to_out %in% c(0, 0.025, 0.05) &&
            pi_valid_os %in% c(0.9) &&
            pi_valid_fs %in% c(0.9))
    }, title = "10% invalid, InSIDE Hold, n = 30000")
    test_plot_15 <- plot_box_function(param_list, filter_fun = function(comb) {
        with(comb, n_snps %in% 10L &&
            n %in% c(40000) &&
            gamma_mu_fs %in% c(0) &&
            gamma_mu_ms %in% c(0) &&
            rho_inside_os %in% c(0) &&
            rho_inside_fs %in% c(0) &&
            rho_inside_ms %in% c(0) &&
            beta_exp_to_out %in% c(0, 0.025, 0.05) &&
            pi_valid_os %in% c(0.9) &&
            pi_valid_fs %in% c(0.9))
    }, title = "10% invalid, InSIDE Hold, n = 40000")

    test_plot_16 <- plot_box_function(param_list, filter_fun = function(comb) {
        with(comb, n_snps %in% 10L &&
            n %in% c(20000) &&
            gamma_mu_fs %in% c(0) &&
            gamma_mu_ms %in% c(0) &&
            rho_inside_os %in% c(0.3) &&
            rho_inside_fs %in% c(0.3) &&
            rho_inside_ms %in% c(0.3) &&
            beta_exp_to_out %in% c(0, 0.025, 0.05) &&
            pi_valid_os %in% c(0.9) &&
            pi_valid_fs %in% c(0.9))
    }, title = "10% invalid, InSIDE Unhold, n = 20000")
    test_plot_17 <- plot_box_function(param_list, filter_fun = function(comb) {
        with(comb, n_snps %in% 10L &&
            n %in% c(30000) &&
            gamma_mu_fs %in% c(0) &&
            gamma_mu_ms %in% c(0) &&
            rho_inside_os %in% c(0.3) &&
            rho_inside_fs %in% c(0.3) &&
            rho_inside_ms %in% c(0.3) &&
            beta_exp_to_out %in% c(0, 0.025, 0.05) &&
            pi_valid_os %in% c(0.9) &&
            pi_valid_fs %in% c(0.9))
    }, title = "10% invalid, InSIDE Unhold, n = 30000")
    test_plot_18 <- plot_box_function(param_list, filter_fun = function(comb) {
        with(comb, n_snps %in% 10L &&
            n %in% c(40000) &&
            gamma_mu_fs %in% c(0) &&
            gamma_mu_ms %in% c(0) &&
            rho_inside_os %in% c(0.3) &&
            rho_inside_fs %in% c(0.3) &&
            rho_inside_ms %in% c(0.3) &&
            beta_exp_to_out %in% c(0, 0.025, 0.05) &&
            pi_valid_os %in% c(0.9) &&
            pi_valid_fs %in% c(0.9))
    }, title = "10% invalid, InSIDE Unhold, n = 40000")

    test_plot_19 <- plot_box_function(param_list, filter_fun = function(comb) {
        with(comb, n_snps %in% 10L &&
            n %in% c(20000) &&
            gamma_mu_fs %in% c(0) &&
            gamma_mu_ms %in% c(0) &&
            rho_inside_os %in% c(0) &&
            rho_inside_fs %in% c(0) &&
            rho_inside_ms %in% c(0) &&
            beta_exp_to_out %in% c(0, 0.025, 0.05) &&
            pi_valid_os %in% c(0.7) &&
            pi_valid_fs %in% c(0.7))
    }, title = "30% invalid, InSIDE Hold, n = 20000")
    test_plot_20 <- plot_box_function(param_list, filter_fun = function(comb) {
        with(comb, n_snps %in% 10L &&
            n %in% c(30000) &&
            gamma_mu_fs %in% c(0) &&
            gamma_mu_ms %in% c(0) &&
            rho_inside_os %in% c(0) &&
            rho_inside_fs %in% c(0) &&
            rho_inside_ms %in% c(0) &&
            beta_exp_to_out %in% c(0, 0.025, 0.05) &&
            pi_valid_os %in% c(0.7) &&
            pi_valid_fs %in% c(0.7))
    }, title = "30% invalid, InSIDE Hold, n = 30000")
    test_plot_21 <- plot_box_function(param_list, filter_fun = function(comb) {
        with(comb, n_snps %in% 10L &&
            n %in% c(40000) &&
            gamma_mu_fs %in% c(0) &&
            gamma_mu_ms %in% c(0) &&
            rho_inside_os %in% c(0) &&
            rho_inside_fs %in% c(0) &&
            rho_inside_ms %in% c(0) &&
            beta_exp_to_out %in% c(0, 0.025, 0.05) &&
            pi_valid_os %in% c(0.7) &&
            pi_valid_fs %in% c(0.7))
    }, title = "30% invalid, InSIDE Hold, n = 40000")

    test_plot_22 <- plot_box_function(param_list, filter_fun = function(comb) {
        with(comb, n_snps %in% 10L &&
            n %in% c(20000) &&
            gamma_mu_fs %in% c(0) &&
            gamma_mu_ms %in% c(0) &&
            rho_inside_os %in% c(0.3) &&
            rho_inside_fs %in% c(0.3) &&
            rho_inside_ms %in% c(0.3) &&
            beta_exp_to_out %in% c(0, 0.025, 0.05) &&
            pi_valid_os %in% c(0.7) &&
            pi_valid_fs %in% c(0.7))
    }, title = "30% invalid, InSIDE Unhold, n = 20000")
    test_plot_23 <- plot_box_function(param_list, filter_fun = function(comb) {
        with(comb, n_snps %in% 10L &&
            n %in% c(30000) &&
            gamma_mu_fs %in% c(0) &&
            gamma_mu_ms %in% c(0) &&
            rho_inside_os %in% c(0.3) &&
            rho_inside_fs %in% c(0.3) &&
            rho_inside_ms %in% c(0.3) &&
            beta_exp_to_out %in% c(0, 0.025, 0.05) &&
            pi_valid_os %in% c(0.7) &&
            pi_valid_fs %in% c(0.7))
    }, title = "30% invalid, InSIDE Unhold, n = 30000")
    test_plot_24 <- plot_box_function(param_list, filter_fun = function(comb) {
        with(comb, n_snps %in% 10L &&
            n %in% c(40000) &&
            gamma_mu_fs %in% c(0) &&
            gamma_mu_ms %in% c(0) &&
            rho_inside_os %in% c(0.3) &&
            rho_inside_fs %in% c(0.3) &&
            rho_inside_ms %in% c(0.3) &&
            beta_exp_to_out %in% c(0, 0.025, 0.05) &&
            pi_valid_os %in% c(0.7) &&
            pi_valid_fs %in% c(0.7))
    }, title = "30% invalid, InSIDE Unhold, n = 40000")
    ## 样本量为 30000 部分


    # ---- 1) 按条件筛选参数组合 ----
    plot_1_data_index <- filter_param_combinations(
        combs = param_list,
        filter_fun = function(comb) {
            with(comb, n_snps %in% 10L &&
                n %in% c(40000) &&
                gamma_mu_fs %in% c(0) &&
                gamma_mu_ms %in% c(0) &&
                rho_inside_os %in% c(0.3) &&
                rho_inside_fs %in% c(0.3) &&
                rho_inside_ms %in% c(0.3) &&
                beta_exp_to_out %in% c(0, 0.025, 0.05) &&
                pi_valid_os %in% c(0.7) &&
                pi_valid_fs %in% c(0.7))
        }
    )

    # ---- 2) 运行仿真（加错误捕获，便于诊断）----
    plot_1_data <- tryCatch(
        run_parallel_simulations_v2(
            param_list = plot_1_data_index,
            n_replications = 1000,
            output_dir = "simulation_f_2",
            mini_batch_size = 500, # 极小批次
            max_cores_per_batch = 11, # 单核心更安全（此处保留原值）
            save_frequency = 3, # 频繁保存
            memory_limit_mb = 16000 # 严格内存限制
        ),
        error = function(e) {
            stop(sprintf("仿真执行失败：%s", conditionMessage(e)))
        }
    )

    # ---- 3) 汇总结果 ----
    plot_1_data_summary <- summarize_sim_rds(plot_1_data)

    mean(plot_1_data_summary[[1]]$a_pvalue < 0.05)


    # ---- 1) 参数（可按需修改）----
    base_name <- "test_plot_" # 基础对象名前缀
    idx <- 13:24 # 有多少个就写多少个
    ncol_grid <- 3 # 每行放几个：15 个图通常 5 列 x 3 行
    per_w_in <- 5.9 # 单个小图的宽（英寸）
    per_h_in <- 5.9 # 单个小图的高（英寸）
    outfile <- "绘图文件夹/两个都有多效性/SNPs为10且都没有间接遗传效应的条形图.pdf"

    # ---- 2) 收集 ggplot 对象（从每个对象的 $plot 取出）----
    obj_names <- sprintf("%s%d", base_name, idx)
    objs <- mget(obj_names, ifnotfound = list(NULL), inherits = TRUE)

    plots <- lapply(objs, function(x) {
        if (is.null(x)) {
            return(NULL)
        }
        # 只接受真正的 ggplot 对象
        p <- tryCatch(x$plot, error = function(e) NULL)
        if (inherits(p, "ggplot")) p else NULL
    })

    # 丢掉缺失的
    plots <- Filter(Negate(is.null), plots)
    if (length(plots) == 0) stop("没有找到任何 ggplot 对象（检查 test_plot_i$plot 是否存在）。")

    # 统一边距，避免拼接后挤在一起（可选）
    plots <- lapply(plots, function(p) p + theme(plot.margin = margin(4, 4, 4, 4)))

    # ---- 3) 拼图（合并图例到底部）----
    # ---- 3) 拼图（合并图例 + 左上角 A/B/C... 标签）----
    # 先拼好
    combined <- wrap_plots(plots, ncol = ncol_grid, guides = "collect")

    # 给每个子图自动加标签 A, B, C, ...
    combined <- combined + plot_annotation(
        tag_levels = "A", # A, B, C...
        tag_prefix = "", # 不要括号
        tag_suffix = ""
    )

    # 统一样式：标签放左上角、加粗；图例在底部
    combined <- combined & theme(
        legend.position = "bottom",
        plot.tag = element_text(face = "bold", size = 12),
        plot.tag.position = c(0.01, 0.98) # 左上角（x, y），0~1 相对坐标
    )

    # ---- 4) 保存 PDF ----
    nrow_grid <- ceiling(length(plots) / ncol_grid)
    total_w <- ncol_grid * per_w_in
    total_h <- nrow_grid * per_h_in

    # 使用 cairo_pdf 以获得更好的字体/矢量输出（若报错，可去掉 device 参数）
    ggsave(
        filename = outfile,
        plot = combined,
        width = total_w,
        height = total_h,
        units = "in",
        dpi = 300,
        device = cairo_pdf
    )

    message(sprintf("已保存：%s (尺寸：%.1f x %.1f in)", outfile, total_w, total_h))


    # 20个SNPs有间接遗传效应
    test_plot_25 <- plot_box_function(param_list, filter_fun = function(comb) {
        with(comb, n_snps %in% 20L &&
            n %in% c(20000) &&
            gamma_mu_fs %in% c(0.05) &&
            gamma_mu_ms %in% c(0.07) &&
            rho_inside_os %in% c(0) &&
            rho_inside_fs %in% c(0) &&
            rho_inside_ms %in% c(0) &&
            beta_exp_to_out %in% c(0, 0.025, 0.05) &&
            pi_valid_os %in% c(0.9) &&
            pi_valid_fs %in% c(0.9))
    }, title = "10% invalid, InSIDE Hold, n = 20000")
    test_plot_26 <- plot_box_function(param_list, filter_fun = function(comb) {
        with(comb, n_snps %in% 20L &&
            n %in% c(30000) &&
            gamma_mu_fs %in% c(0.05) &&
            gamma_mu_ms %in% c(0.07) &&
            rho_inside_os %in% c(0) &&
            rho_inside_fs %in% c(0) &&
            rho_inside_ms %in% c(0) &&
            beta_exp_to_out %in% c(0, 0.025, 0.05) &&
            pi_valid_os %in% c(0.9) &&
            pi_valid_fs %in% c(0.9))
    }, title = "10% invalid, InSIDE Hold, n = 30000")
    test_plot_27 <- plot_box_function(param_list, filter_fun = function(comb) {
        with(comb, n_snps %in% 20L &&
            n %in% c(40000) &&
            gamma_mu_fs %in% c(0.05) &&
            gamma_mu_ms %in% c(0.07) &&
            rho_inside_os %in% c(0) &&
            rho_inside_fs %in% c(0) &&
            rho_inside_ms %in% c(0) &&
            beta_exp_to_out %in% c(0, 0.025, 0.05) &&
            pi_valid_os %in% c(0.9) &&
            pi_valid_fs %in% c(0.9))
    }, title = "10% invalid, InSIDE Hold, n = 40000")


    test_plot_28 <- plot_box_function(param_list, filter_fun = function(comb) {
        with(comb, n_snps %in% 20L &&
            n %in% c(20000) &&
            gamma_mu_fs %in% c(0.05) &&
            gamma_mu_ms %in% c(0.07) &&
            rho_inside_os %in% c(0.3) &&
            rho_inside_fs %in% c(0.3) &&
            rho_inside_ms %in% c(0.3) &&
            beta_exp_to_out %in% c(0, 0.025, 0.05) &&
            pi_valid_os %in% c(0.9) &&
            pi_valid_fs %in% c(0.9))
    }, title = "10% invalid, InSIDE Unhold, n = 20000")
    test_plot_29 <- plot_box_function(param_list, filter_fun = function(comb) {
        with(comb, n_snps %in% 20L &&
            n %in% c(30000) &&
            gamma_mu_fs %in% c(0.05) &&
            gamma_mu_ms %in% c(0.07) &&
            rho_inside_os %in% c(0.3) &&
            rho_inside_fs %in% c(0.3) &&
            rho_inside_ms %in% c(0.3) &&
            beta_exp_to_out %in% c(0, 0.025, 0.05) &&
            pi_valid_os %in% c(0.9) &&
            pi_valid_fs %in% c(0.9))
    }, title = "10% invalid, InSIDE Unhold, n = 30000")
    test_plot_30 <- plot_box_function(param_list, filter_fun = function(comb) {
        with(comb, n_snps %in% 20L &&
            n %in% c(40000) &&
            gamma_mu_fs %in% c(0.05) &&
            gamma_mu_ms %in% c(0.07) &&
            rho_inside_os %in% c(0.3) &&
            rho_inside_fs %in% c(0.3) &&
            rho_inside_ms %in% c(0.3) &&
            beta_exp_to_out %in% c(0, 0.025, 0.05) &&
            pi_valid_os %in% c(0.9) &&
            pi_valid_fs %in% c(0.9))
    }, title = "10% invalid, InSIDE Unhold, n = 40000")

    test_plot_31 <- plot_box_function(param_list, filter_fun = function(comb) {
        with(comb, n_snps %in% 20L &&
            n %in% c(20000) &&
            gamma_mu_fs %in% c(0.05) &&
            gamma_mu_ms %in% c(0.07) &&
            rho_inside_os %in% c(0) &&
            rho_inside_fs %in% c(0) &&
            rho_inside_ms %in% c(0) &&
            beta_exp_to_out %in% c(0, 0.025, 0.05) &&
            pi_valid_os %in% c(0.7) &&
            pi_valid_fs %in% c(0.7))
    }, title = "30% invalid, InSIDE Hold, n = 20000")
    test_plot_32 <- plot_box_function(param_list, filter_fun = function(comb) {
        with(comb, n_snps %in% 20L &&
            n %in% c(30000) &&
            gamma_mu_fs %in% c(0.05) &&
            gamma_mu_ms %in% c(0.07) &&
            rho_inside_os %in% c(0) &&
            rho_inside_fs %in% c(0) &&
            rho_inside_ms %in% c(0) &&
            beta_exp_to_out %in% c(0, 0.025, 0.05) &&
            pi_valid_os %in% c(0.7) &&
            pi_valid_fs %in% c(0.7))
    }, title = "30% invalid, InSIDE Hold, n = 30000")
    test_plot_33 <- plot_box_function(param_list, filter_fun = function(comb) {
        with(comb, n_snps %in% 20L &&
            n %in% c(40000) &&
            gamma_mu_fs %in% c(0.05) &&
            gamma_mu_ms %in% c(0.07) &&
            rho_inside_os %in% c(0) &&
            rho_inside_fs %in% c(0) &&
            rho_inside_ms %in% c(0) &&
            beta_exp_to_out %in% c(0, 0.025, 0.05) &&
            pi_valid_os %in% c(0.7) &&
            pi_valid_fs %in% c(0.7))
    }, title = "30% invalid, InSIDE Hold, n = 40000")

    test_plot_34 <- plot_box_function(param_list, filter_fun = function(comb) {
        with(comb, n_snps %in% 20L &&
            n %in% c(20000) &&
            gamma_mu_fs %in% c(0.05) &&
            gamma_mu_ms %in% c(0.07) &&
            rho_inside_os %in% c(0.3) &&
            rho_inside_fs %in% c(0.3) &&
            rho_inside_ms %in% c(0.3) &&
            beta_exp_to_out %in% c(0, 0.025, 0.05) &&
            pi_valid_os %in% c(0.7) &&
            pi_valid_fs %in% c(0.7))
    }, title = "30% invalid, InSIDE Unhold, n = 20000")
    test_plot_35 <- plot_box_function(param_list, filter_fun = function(comb) {
        with(comb, n_snps %in% 20L &&
            n %in% c(30000) &&
            gamma_mu_fs %in% c(0.05) &&
            gamma_mu_ms %in% c(0.07) &&
            rho_inside_os %in% c(0.3) &&
            rho_inside_fs %in% c(0.3) &&
            rho_inside_ms %in% c(0.3) &&
            beta_exp_to_out %in% c(0, 0.025, 0.05) &&
            pi_valid_os %in% c(0.7) &&
            pi_valid_fs %in% c(0.7))
    }, title = "30% invalid, InSIDE Unhold, n = 30000")
    test_plot_36 <- plot_box_function(param_list, filter_fun = function(comb) {
        with(comb, n_snps %in% 20L &&
            n %in% c(40000) &&
            gamma_mu_fs %in% c(0.05) &&
            gamma_mu_ms %in% c(0.07) &&
            rho_inside_os %in% c(0.3) &&
            rho_inside_fs %in% c(0.3) &&
            rho_inside_ms %in% c(0.3) &&
            beta_exp_to_out %in% c(0, 0.025, 0.05) &&
            pi_valid_os %in% c(0.7) &&
            pi_valid_fs %in% c(0.7))
    }, title = "30% invalid, InSIDE Unhold, n = 40000")


    # ---- 0) 依赖 ----
    pkgs <- c("ggplot2", "patchwork")
    to_install <- setdiff(pkgs, rownames(installed.packages()))
    if (length(to_install)) install.packages(to_install)
    library(ggplot2)
    library(patchwork)

    # ---- 1) 参数（可按需修改）----
    base_name <- "test_plot_" # 基础对象名前缀
    idx <- 25:36 # 有多少个就写多少个
    ncol_grid <- 3 # 每行放几个：15 个图通常 5 列 x 3 行
    per_w_in <- 5.8 # 单个小图的宽（英寸）
    per_h_in <- 5.8 # 单个小图的高（英寸）
    outfile <- "绘图文件夹/两个都有多效性/SNPs为20且都有间接遗传效应的条形图.pdf"

    # ---- 2) 收集 ggplot 对象（从每个对象的 $plot 取出）----
    obj_names <- sprintf("%s%d", base_name, idx)
    objs <- mget(obj_names, ifnotfound = list(NULL), inherits = TRUE)

    plots <- lapply(objs, function(x) {
        if (is.null(x)) {
            return(NULL)
        }
        # 只接受真正的 ggplot 对象
        p <- tryCatch(x$plot, error = function(e) NULL)
        if (inherits(p, "ggplot")) p else NULL
    })

    # 丢掉缺失的
    plots <- Filter(Negate(is.null), plots)
    if (length(plots) == 0) stop("没有找到任何 ggplot 对象（检查 test_plot_i$plot 是否存在）。")

    # 统一边距，避免拼接后挤在一起（可选）
    plots <- lapply(plots, function(p) p + theme(plot.margin = margin(4, 4, 4, 4)))

    # ---- 3) 拼图（合并图例到底部）----
    # ---- 3) 拼图（合并图例 + 左上角 A/B/C... 标签）----
    # 先拼好
    combined <- wrap_plots(plots, ncol = ncol_grid, guides = "collect")

    # 给每个子图自动加标签 A, B, C, ...
    combined <- combined + plot_annotation(
        tag_levels = "A", # A, B, C...
        tag_prefix = "", # 不要括号
        tag_suffix = ""
    )

    # 统一样式：标签放左上角、加粗；图例在底部
    combined <- combined & theme(
        legend.position = "bottom",
        plot.tag = element_text(face = "bold", size = 12),
        plot.tag.position = c(0.01, 0.98) # 左上角（x, y），0~1 相对坐标
    )

    # ---- 4) 保存 PDF ----
    nrow_grid <- ceiling(length(plots) / ncol_grid)
    total_w <- ncol_grid * per_w_in
    total_h <- nrow_grid * per_h_in

    # 使用 cairo_pdf 以获得更好的字体/矢量输出（若报错，可去掉 device 参数）
    ggsave(
        filename = outfile,
        plot = combined,
        width = total_w,
        height = total_h,
        units = "in",
        dpi = 300,
        device = cairo_pdf
    )

    message(sprintf("已保存：%s (尺寸：%.1f x %.1f in)", outfile, total_w, total_h))


    # 20个SNPs没有间接遗传效应
    test_plot_37 <- plot_box_function(param_list, filter_fun = function(comb) {
        with(comb, n_snps %in% 20L &&
            n %in% c(20000) &&
            gamma_mu_fs %in% c(0) &&
            gamma_mu_ms %in% c(0) &&
            rho_inside_os %in% c(0) &&
            rho_inside_fs %in% c(0) &&
            rho_inside_ms %in% c(0) &&
            beta_exp_to_out %in% c(0, 0.025, 0.05) &&
            pi_valid_os %in% c(0.9) &&
            pi_valid_fs %in% c(0.9))
    }, title = "10% invalid, InSIDE Hold, n = 20000")
    test_plot_38 <- plot_box_function(param_list, filter_fun = function(comb) {
        with(comb, n_snps %in% 20L &&
            n %in% c(30000) &&
            gamma_mu_fs %in% c(0) &&
            gamma_mu_ms %in% c(0) &&
            rho_inside_os %in% c(0) &&
            rho_inside_fs %in% c(0) &&
            rho_inside_ms %in% c(0) &&
            beta_exp_to_out %in% c(0, 0.025, 0.05) &&
            pi_valid_os %in% c(0.9) &&
            pi_valid_fs %in% c(0.9))
    }, title = "10% invalid, InSIDE Hold, n = 30000")
    test_plot_39 <- plot_box_function(param_list, filter_fun = function(comb) {
        with(comb, n_snps %in% 20L &&
            n %in% c(40000) &&
            gamma_mu_fs %in% c(0) &&
            gamma_mu_ms %in% c(0) &&
            rho_inside_os %in% c(0) &&
            rho_inside_fs %in% c(0) &&
            rho_inside_ms %in% c(0) &&
            beta_exp_to_out %in% c(0, 0.025, 0.05) &&
            pi_valid_os %in% c(0.9) &&
            pi_valid_fs %in% c(0.9))
    }, title = "10% invalid, InSIDE Hold, n = 40000")

    test_plot_40 <- plot_box_function(param_list, filter_fun = function(comb) {
        with(comb, n_snps %in% 20L &&
            n %in% c(20000) &&
            gamma_mu_fs %in% c(0) &&
            gamma_mu_ms %in% c(0) &&
            rho_inside_os %in% c(0.3) &&
            rho_inside_fs %in% c(0.3) &&
            rho_inside_ms %in% c(0.3) &&
            beta_exp_to_out %in% c(0, 0.025, 0.05) &&
            pi_valid_os %in% c(0.9) &&
            pi_valid_fs %in% c(0.9))
    }, title = "10% invalid, InSIDE Unhold, n = 20000")
    test_plot_41 <- plot_box_function(param_list, filter_fun = function(comb) {
        with(comb, n_snps %in% 20L &&
            n %in% c(30000) &&
            gamma_mu_fs %in% c(0) &&
            gamma_mu_ms %in% c(0) &&
            rho_inside_os %in% c(0.3) &&
            rho_inside_fs %in% c(0.3) &&
            rho_inside_ms %in% c(0.3) &&
            beta_exp_to_out %in% c(0, 0.025, 0.05) &&
            pi_valid_os %in% c(0.9) &&
            pi_valid_fs %in% c(0.9))
    }, title = "10% invalid, InSIDE Unhold, n = 30000")
    test_plot_42 <- plot_box_function(param_list, filter_fun = function(comb) {
        with(comb, n_snps %in% 20L &&
            n %in% c(40000) &&
            gamma_mu_fs %in% c(0) &&
            gamma_mu_ms %in% c(0) &&
            rho_inside_os %in% c(0.3) &&
            rho_inside_fs %in% c(0.3) &&
            rho_inside_ms %in% c(0.3) &&
            beta_exp_to_out %in% c(0, 0.025, 0.05) &&
            pi_valid_os %in% c(0.9) &&
            pi_valid_fs %in% c(0.9))
    }, title = "10% invalid, InSIDE Unhold, n = 40000")

    test_plot_43 <- plot_box_function(param_list, filter_fun = function(comb) {
        with(comb, n_snps %in% 20L &&
            n %in% c(20000) &&
            gamma_mu_fs %in% c(0) &&
            gamma_mu_ms %in% c(0) &&
            rho_inside_os %in% c(0) &&
            rho_inside_fs %in% c(0) &&
            rho_inside_ms %in% c(0) &&
            beta_exp_to_out %in% c(0, 0.025, 0.05) &&
            pi_valid_os %in% c(0.7) &&
            pi_valid_fs %in% c(0.7))
    }, title = "30% invalid, InSIDE Hold, n = 20000")
    test_plot_44 <- plot_box_function(param_list, filter_fun = function(comb) {
        with(comb, n_snps %in% 20L &&
            n %in% c(30000) &&
            gamma_mu_fs %in% c(0) &&
            gamma_mu_ms %in% c(0) &&
            rho_inside_os %in% c(0) &&
            rho_inside_fs %in% c(0) &&
            rho_inside_ms %in% c(0) &&
            beta_exp_to_out %in% c(0, 0.025, 0.05) &&
            pi_valid_os %in% c(0.7) &&
            pi_valid_fs %in% c(0.7))
    }, title = "30% invalid, InSIDE Hold, n = 30000")
    test_plot_45 <- plot_box_function(param_list, filter_fun = function(comb) {
        with(comb, n_snps %in% 20L &&
            n %in% c(40000) &&
            gamma_mu_fs %in% c(0) &&
            gamma_mu_ms %in% c(0) &&
            rho_inside_os %in% c(0) &&
            rho_inside_fs %in% c(0) &&
            rho_inside_ms %in% c(0) &&
            beta_exp_to_out %in% c(0, 0.025, 0.05) &&
            pi_valid_os %in% c(0.7) &&
            pi_valid_fs %in% c(0.7))
    }, title = "30% invalid, InSIDE Hold, n = 40000")

    test_plot_46 <- plot_box_function(param_list, filter_fun = function(comb) {
        with(comb, n_snps %in% 20L &&
            n %in% c(20000) &&
            gamma_mu_fs %in% c(0) &&
            gamma_mu_ms %in% c(0) &&
            rho_inside_os %in% c(0.3) &&
            rho_inside_fs %in% c(0.3) &&
            rho_inside_ms %in% c(0.3) &&
            beta_exp_to_out %in% c(0, 0.025, 0.05) &&
            pi_valid_os %in% c(0.7) &&
            pi_valid_fs %in% c(0.7))
    }, title = "30% invalid, InSIDE Unhold, n = 20000")
    test_plot_47 <- plot_box_function(param_list, filter_fun = function(comb) {
        with(comb, n_snps %in% 20L &&
            n %in% c(30000) &&
            gamma_mu_fs %in% c(0) &&
            gamma_mu_ms %in% c(0) &&
            rho_inside_os %in% c(0.3) &&
            rho_inside_fs %in% c(0.3) &&
            rho_inside_ms %in% c(0.3) &&
            beta_exp_to_out %in% c(0, 0.025, 0.05) &&
            pi_valid_os %in% c(0.7) &&
            pi_valid_fs %in% c(0.7))
    }, title = "30% invalid, InSIDE Unhold, n = 30000")
    test_plot_48 <- plot_box_function(param_list, filter_fun = function(comb) {
        with(comb, n_snps %in% 20L &&
            n %in% c(40000) &&
            gamma_mu_fs %in% c(0) &&
            gamma_mu_ms %in% c(0) &&
            rho_inside_os %in% c(0.3) &&
            rho_inside_fs %in% c(0.3) &&
            rho_inside_ms %in% c(0.3) &&
            beta_exp_to_out %in% c(0, 0.025, 0.05) &&
            pi_valid_os %in% c(0.7) &&
            pi_valid_fs %in% c(0.7))
    }, title = "30% invalid, InSIDE Unhold, n = 40000")
    ## 样本量为 30000 部分


    # ---- 0) 依赖 ----
    pkgs <- c("ggplot2", "patchwork")
    to_install <- setdiff(pkgs, rownames(installed.packages()))
    if (length(to_install)) install.packages(to_install)
    library(ggplot2)
    library(patchwork)

    # ---- 1) 参数（可按需修改）----
    base_name <- "test_plot_" # 基础对象名前缀
    idx <- 37:48 # 有多少个就写多少个
    ncol_grid <- 3 # 每行放几个：15 个图通常 5 列 x 3 行
    per_w_in <- 5.8 # 单个小图的宽（英寸）
    per_h_in <- 5.8 # 单个小图的高（英寸）
    outfile <- "绘图文件夹/两个都有多效性/SNPs为20且都没有间接遗传效应的条形图.pdf"

    # ---- 2) 收集 ggplot 对象（从每个对象的 $plot 取出）----
    obj_names <- sprintf("%s%d", base_name, idx)
    objs <- mget(obj_names, ifnotfound = list(NULL), inherits = TRUE)

    plots <- lapply(objs, function(x) {
        if (is.null(x)) {
            return(NULL)
        }
        # 只接受真正的 ggplot 对象
        p <- tryCatch(x$plot, error = function(e) NULL)
        if (inherits(p, "ggplot")) p else NULL
    })

    # 丢掉缺失的
    plots <- Filter(Negate(is.null), plots)
    if (length(plots) == 0) stop("没有找到任何 ggplot 对象（检查 test_plot_i$plot 是否存在）。")

    # 统一边距，避免拼接后挤在一起（可选）
    plots <- lapply(plots, function(p) p + theme(plot.margin = margin(4, 4, 4, 4)))

    # ---- 3) 拼图（合并图例到底部）----
    # ---- 3) 拼图（合并图例 + 左上角 A/B/C... 标签）----
    # 先拼好
    combined <- wrap_plots(plots, ncol = ncol_grid, guides = "collect")

    # 给每个子图自动加标签 A, B, C, ...
    combined <- combined + plot_annotation(
        tag_levels = "A", # A, B, C...
        tag_prefix = "", # 不要括号
        tag_suffix = ""
    )

    # 统一样式：标签放左上角、加粗；图例在底部
    combined <- combined & theme(
        legend.position = "bottom",
        plot.tag = element_text(face = "bold", size = 12),
        plot.tag.position = c(0.01, 0.98) # 左上角（x, y），0~1 相对坐标
    )

    # ---- 4) 保存 PDF ----
    nrow_grid <- ceiling(length(plots) / ncol_grid)
    total_w <- ncol_grid * per_w_in
    total_h <- nrow_grid * per_h_in

    # 使用 cairo_pdf 以获得更好的字体/矢量输出（若报错，可去掉 device 参数）
    ggsave(
        filename = outfile,
        plot = combined,
        width = total_w,
        height = total_h,
        units = "in",
        dpi = 300,
        device = cairo_pdf
    )

    message(sprintf("已保存：%s (尺寸：%.1f x %.1f in)", outfile, total_w, total_h))
}
if (FALSE) {
    # ============================================================
    # Optimized scenario runner + plot combiner
    # — 将大量手写 test_plot_* 重复代码抽象为可配置网格
    # — 自动生成 filter_fun、标题、批量运行、拼图与保存
    # — 更稳健的错误处理、缓存友好、可控并发、统一样式
    # ============================================================

    # -----------------------------
    # 0) 依赖（不自动安装，缺啥请先行安装）
    # -----------------------------
    need_pkgs <- c("ggplot2", "patchwork")
    missing <- need_pkgs[!vapply(need_pkgs, requireNamespace, logical(1), quietly = TRUE)]
    if (length(missing)) stop(sprintf("缺少R包: %s\n请先安装后再运行。", paste(missing, collapse = ", ")))

    library(ggplot2)
    library(patchwork)

    # 可选：限制 BLAS 线程，避免过度并行（若可用）
    if (requireNamespace("RhpcBLASctl", quietly = TRUE)) {
        RhpcBLASctl::blas_set_num_threads(1)
        RhpcBLASctl::omp_set_num_threads(1)
    }

    # -----------------------------
    # 1) 方法标签（保持与上游一致）
    # -----------------------------
    method_names <- c(
        "a" = "MRcML-family-MA",
        "b" = "MR-family",
        "c" = "MRcML-F",
        "d" = "MR-IVW-F",
        "e" = "MR-Egger-F",
        "f" = "MR-lasso-F",
        "g" = "MRcML",
        "h" = "MR-IVW",
        "i" = "MR-Egger",
        "j" = "MR-lasso"
    )

    # （可选）若你的 create_grouped_type1_power_plot 支持自定义颜色，这里也可传：
    # method_colors <- c(
    #   "MRcML-family-MA" = "#4061a0",
    #   "MR-family"       = "#eeb8c4",
    #   ...
    # )

    # -----------------------------
    # 2) 运行单个场景 + 画图的封装
    # -----------------------------
    # 依赖你已有的函数：
    #   filter_param_combinations(combs, filter_fun)
    #   run_parallel_simulations_v2(...)
    #   summarize_sim_rds(paths_or_list)
    #   create_grouped_type1_power_plot(...)
    #
    # 注意：这里不改变你的仿真逻辑，只把“筛选-运行-汇总-作图”打包稳健化。
    # -----------------------------
    plot_box_function <- function(param_list,
                                  filter_fun,
                                  title = "Scenario",
                                  n_replications = 1000,
                                  output_dir = "simulation_f_2",
                                  mini_batch_size = 500,
                                  max_cores_per_batch = 11,
                                  save_frequency = 3,
                                  memory_limit_mb = 16000,
                                  verbose = TRUE) {
        # 1) 筛选
        idx <- filter_param_combinations(combs = param_list, filter_fun = filter_fun)
        if (is.null(idx) || length(idx) == 0) {
            stop("过滤参数设置错误：没有匹配到任何参数组合。")
        }
        if (verbose) message(sprintf("筛选到 %d 个参数组合。", length(idx)))

        # 2) 运行仿真（捕获错误，便于诊断）
        sim_res <- tryCatch(
            run_parallel_simulations_v2(
                param_list = idx,
                n_replications = n_replications,
                output_dir = output_dir,
                mini_batch_size = mini_batch_size,
                max_cores_per_batch = max_cores_per_batch,
                save_frequency = save_frequency,
                memory_limit_mb = memory_limit_mb
            ),
            error = function(e) {
                stop(sprintf("仿真执行失败：%s", conditionMessage(e)))
            }
        )

        # 3) 汇总
        summary_list <- summarize_sim_rds(sim_res)

        is_empty_obj <- function(x) {
            is.null(x) ||
                (is.data.frame(x) && nrow(x) == 0) ||
                (is.list(x) && length(x) == 0)
        }

        if (is.null(summary_list) ||
            length(summary_list) == 0 ||
            all(vapply(summary_list, is_empty_obj, logical(1)))) {
            stop("汇总结果为空：可能筛选过严或无有效仿真输出。")
        }
        if (length(summary_list) < 2) stop("汇总结构不完整：至少需要 type1 与 power 列表。")

        # 4) 画图（保持你原先接口）
        p <- create_grouped_type1_power_plot(
            df_list_type1 = summary_list[[1]],
            df_list_power1 = summary_list[[2]],
            df_list_power2 = summary_list[[3]], # 允许为 NULL
            title = title,
            method_names = method_names,
            show_labels = FALSE
            # , colors = method_colors  # 若你的函数支持
        )

        # 主动 GC，长跑更稳
        gc()
        list(plot = p, raw = summary_list)
    }

    # -----------------------------
    # 3) 场景网格：自动生成所有你之前手写的48个场景
    # -----------------------------
    # 维度：
    #   n_snps   ∈ {10, 20}
    #   n        ∈ {20000, 30000, 40000}
    #   pi_valid ∈ {0.9(=10% invalid), 0.7(=30% invalid)}  —— 对子代与父代同取
    #   rho      ∈ {0, 0.3}
    #   IGE(父母多效性均非零) ∈ {TRUE(有间接遗传效应), FALSE(无)}
    #   gamma 取值：
    #       若 IGE=TRUE 且 n_snps=10: (fs, ms) = (0.07, 0.10)
    #       若 IGE=TRUE 且 n_snps=20: (fs, ms) = (0.05, 0.07)
    #       若 IGE=FALSE:              (0, 0)
    # -----------------------------
    make_gamma <- function(n_snps, has_ige) {
        if (!has_ige) {
            return(c(fs = 0, ms = 0))
        }
        if (n_snps == 10L) {
            return(c(fs = 0.07, ms = 0.10))
        }
        if (n_snps == 20L) {
            return(c(fs = 0.05, ms = 0.07))
        }
        stop("未覆盖的 n_snps")
    }

    scenario_grid <- (
        expand.grid(
            n_snps = c(10L, 20L),
            n = c(20000L, 30000L, 40000L),
            pi_valid = c(0.9, 0.7), # 10% / 30% invalid
            rho = c(0, 0.3), # InSIDE Hold / Unhold
            has_ige = c(TRUE, FALSE),
            stringsAsFactors = FALSE
        )
    )

    # 为每行补充 gamma 设置与标题文本
    scenario_grid$gamma_fs <- NA_real_
    scenario_grid$gamma_ms <- NA_real_
    scenario_grid$title <- NA_character_

    for (i in seq_len(nrow(scenario_grid))) {
        r <- scenario_grid[i, ]
        g <- make_gamma(r$n_snps, r$has_ige)
        scenario_grid$gamma_fs[i] <- g[["fs"]]
        scenario_grid$gamma_ms[i] <- g[["ms"]]

        invalid_txt <- if (r$pi_valid == 0.9) "10% invalid" else "30% invalid"
        inside_txt <- if (r$rho == 0) "InSIDE Hold" else if (r$has_ige) "InSIDE Unhold (both)" else "InSIDE Unhold"
        scenario_grid$title[i] <- sprintf("%s, %s, n = %d", invalid_txt, inside_txt, r$n)
    }

    # 按你之前的分组逻辑排序（四大块 × 每块 12 图）
    #   1-12:  n_snps=10, has_ige=TRUE
    #  13-24:  n_snps=10, has_ige=FALSE
    #  25-36:  n_snps=20, has_ige=TRUE
    #  37-48:  n_snps=20, has_ige=FALSE
    ord <- with(scenario_grid, order(n_snps, !has_ige, n, rho, pi_valid, decreasing = FALSE))
    scenario_grid <- scenario_grid[ord, , drop = FALSE]
    row.names(scenario_grid) <- NULL

    # -----------------------------
    # 4) 自动构造 filter_fun
    # -----------------------------
    make_filter_fun <- function(n_snps, n, pi_valid, rho, gamma_fs, gamma_ms) {
        force(n_snps)
        force(n)
        force(pi_valid)
        force(rho)
        force(gamma_fs)
        force(gamma_ms)
        function(comb) {
            with(
                comb,
                n_snps %in% n_snps &&
                    n %in% n &&
                    gamma_mu_fs %in% gamma_fs &&
                    gamma_mu_ms %in% gamma_ms &&
                    rho_inside_os %in% rho &&
                    rho_inside_fs %in% rho &&
                    rho_inside_ms %in% rho &&
                    beta_exp_to_out %in% c(0, 0.025, 0.05) &&
                    pi_valid_os %in% pi_valid &&
                    pi_valid_fs %in% pi_valid
            )
        }
    }

    # -----------------------------
    # 5) 批量运行所有场景
    # -----------------------------
    run_all_scenarios <- function(param_list,
                                  output_root = "figs", # 统一输出根目录
                                  n_replications = 1000,
                                  mini_batch_size = 500,
                                  max_cores_per_batch = 11,
                                  save_frequency = 3,
                                  memory_limit_mb = 16000,
                                  per_plot_width_in = 5.8,
                                  per_plot_height_in = 5.8,
                                  ncol_grid = 3,
                                  device_cairo = TRUE,
                                  verbose = TRUE) {
        if (!dir.exists(output_root)) dir.create(output_root, recursive = TRUE)

        plots <- vector("list", nrow(scenario_grid))

        for (i in seq_len(nrow(scenario_grid))) {
            r <- scenario_grid[i, ]
            if (verbose) {
                message(sprintf(
                    "[%02d/%02d] n_snps=%d | n=%d | pi_valid=%.1f | rho=%.1f | IGE=%s",
                    i, nrow(scenario_grid), r$n_snps, r$n, r$pi_valid, r$rho, r$has_ige
                ))
            }

            ff <- make_filter_fun(
                n_snps = r$n_snps,
                n = r$n,
                pi_valid = r$pi_valid,
                rho = r$rho,
                gamma_fs = r$gamma_fs,
                gamma_ms = r$gamma_ms
            )

            # 输出子目录按大块组织
            sub_dir <- file.path(output_root, sprintf(
                "nSnps%d_%sIGE",
                r$n_snps, if (isTRUE(r$has_ige)) "with" else "no"
            ))
            if (!dir.exists(sub_dir)) dir.create(sub_dir, recursive = TRUE)

            res <- plot_box_function(
                param_list = param_list,
                filter_fun = ff,
                title = r$title,
                n_replications = n_replications,
                output_dir = file.path(sub_dir, "sim_cache"),
                mini_batch_size = mini_batch_size,
                max_cores_per_batch = max_cores_per_batch,
                save_frequency = save_frequency,
                memory_limit_mb = memory_limit_mb,
                verbose = verbose
            )

            plots[[i]] <- res$plot
        }

        # 组装四个大块并分别输出成 PDF（自动分页）
        out_files <- list()
        block_idx <- list(
            `nSnps10_withIGE` = which(scenario_grid$n_snps == 10L & scenario_grid$has_ige),
            `nSnps10_noIGE` = which(scenario_grid$n_snps == 10L & !scenario_grid$has_ige),
            `nSnps20_withIGE` = which(scenario_grid$n_snps == 20L & scenario_grid$has_ige),
            `nSnps20_noIGE` = which(scenario_grid$n_snps == 20L & !scenario_grid$has_ige)
        )

        save_block <- function(id, idxs, file_cn_default) {
            block_plots <- plots[idxs]
            block_plots <- Filter(inherits, block_plots, what = "ggplot")
            if (!length(block_plots)) {
                return(invisible(NULL))
            }

            # 自动分页（每页 ncol_grid * nrow_grid 个）
            per_page <- ncol_grid * 4 # 默认每页 3×4=12 张，可改
            n_pages <- ceiling(length(block_plots) / per_page)

            # 文件名：偏好中文名；若系统不友好，可改为英文
            suggested <- switch(id,
                nSnps10_withIGE = "../两个都有多效性/SNPs为10且都有间接遗传效应的条形图.pdf",
                nSnps10_noIGE = "../两个都有多效性/SNPs为10且都没有间接遗传效应的条形图.pdf",
                nSnps20_withIGE = "../两个都有多效性/SNPs为20且都有间接遗传效应的条形图.pdf",
                nSnps20_noIGE = "../两个都有多效性/SNPs为20且都没有间接遗传效应的条形图.pdf",
                file_cn_default
            )

            outfile_base <- file.path(output_root, suggested)

            # 保存函数
            safe_save <- function(plot, filename, width, height, device_cairo) {
                if (device_cairo && capabilities("cairo")) {
                    ggsave(
                        filename = filename, plot = plot, width = width, height = height,
                        units = "in", dpi = 300, device = cairo_pdf
                    )
                } else {
                    ggsave(
                        filename = filename, plot = plot, width = width, height = height,
                        units = "in", dpi = 300
                    )
                }
            }

            out_each <- c()
            for (p in seq_len(n_pages)) {
                start <- (p - 1) * per_page + 1
                end <- min(p * per_page, length(block_plots))
                page_plots <- block_plots[start:end]

                # 统一边距
                page_plots <- lapply(page_plots, function(pp) pp + theme(plot.margin = margin(4, 4, 4, 4)))

                comb <- wrap_plots(page_plots, ncol = ncol_grid, guides = "collect") +
                    plot_annotation(tag_levels = "A", tag_prefix = "", tag_suffix = "")
                comb <- comb & theme(
                    legend.position = "bottom",
                    plot.tag = element_text(face = "bold", size = 12),
                    plot.tag.position = c(0.01, 0.98)
                )

                nrow_grid <- ceiling(length(page_plots) / ncol_grid)
                total_w <- ncol_grid * per_plot_width_in
                total_h <- nrow_grid * per_plot_height_in

                outfile <- if (n_pages == 1) outfile_base else sub("\\.pdf$", sprintf("_page%02d.pdf", p), outfile_base)
                safe_save(comb, outfile, total_w, total_h, device_cairo)
                message(sprintf("已保存：%s (尺寸：%.1f x %.1f in)", outfile, total_w, total_h))
                out_each <- c(out_each, outfile)
            }
            out_each
        }

        out_files[[1]] <- save_block("nSnps10_withIGE", block_idx[[1]], "combined_12_plots_A.pdf")
        out_files[[2]] <- save_block("nSnps10_noIGE", block_idx[[2]], "combined_12_plots_B.pdf")
        out_files[[3]] <- save_block("nSnps20_withIGE", block_idx[[3]], "combined_12_plots_C.pdf")
        out_files[[4]] <- save_block("nSnps20_noIGE", block_idx[[4]], "combined_12_plots_D.pdf")

        invisible(list(plots = plots, files = unlist(out_files)))
    }

    # -----------------------------
    # 6) 使用示例（请按需取消注释执行）
    # -----------------------------
    # 假设你已有 param_list 对象
    # res <- run_all_scenarios(
    #   param_list = param_list,
    #   output_root = "figs",
    #   n_replications = 1000,
    #   mini_batch_size = 500,
    #   max_cores_per_batch = 11,
    #   save_frequency = 3,
    #   memory_limit_mb = 16000,
    #   per_plot_width_in = 5.8,
    #   per_plot_height_in = 5.8,
    #   ncol_grid = 3,
    #   device_cairo = TRUE,
    #   verbose = TRUE
    # )
    # str(res$files)
}


# 补充文图库
if (FALSE) {
    method_names <- c(
        "a" = "MRcML-family-MA",
        "b" = "MR-family",
        "c" = "MRcML-F",
        "d" = "MR-IVW-F",
        "e" = "MR-Egger-F",
        "f" = "MR-lasso-F",
        "g" = "MRcML",
        "h" = "MR-IVW",
        "i" = "MR-Egger",
        "j" = "MR-lasso"
    )

    plot_box_function <- function(param_list, filter_fun, title = "test") {
        # ---- 1) 按条件筛选参数组合 ----
        plot_1_data_index <- filter_param_combinations(
            combs = param_list,
            filter_fun = filter_fun
        )

        # 若筛选结果为空，直接提示过滤参数有问题
        if (is.null(plot_1_data_index) || length(plot_1_data_index) == 0) {
            stop("过滤参数设置错误：没有匹配到任何参数组合。")
        }

        # ---- 2) 运行仿真（加错误捕获，便于诊断）----
        plot_1_data <- tryCatch(
            run_parallel_simulations_v2(
                param_list = plot_1_data_index,
                n_replications = 1000,
                output_dir = "simulation_f_2",
                mini_batch_size = 500, # 极小批次
                max_cores_per_batch = 11, # 单核心更安全（此处保留原值）
                save_frequency = 3, # 频繁保存
                memory_limit_mb = 16000 # 严格内存限制
            ),
            error = function(e) {
                stop(sprintf("仿真执行失败：%s", conditionMessage(e)))
            }
        )

        # ---- 3) 汇总结果 ----
        plot_1_data_summary <- summarize_sim_rds(plot_1_data)

        # 判空：list 为 NULL / 长度为 0，或其中元素为空数据帧/空列表
        is_empty_obj <- function(x) {
            is.null(x) ||
                (is.data.frame(x) && nrow(x) == 0) ||
                (is.list(x) && length(x) == 0)
        }

        if (is.null(plot_1_data_summary) ||
            length(plot_1_data_summary) == 0 ||
            all(vapply(plot_1_data_summary, is_empty_obj, logical(1)))) {
            stop("过滤参数设置错误：汇总结果为空（可能是筛选过严或无有效仿真输出）。")
        }

        # 可进一步确保结构满足 create_grouped_type1_power_plot 的预期
        if (length(plot_1_data_summary) < 2) {
            stop("过滤参数设置错误：汇总结果结构不完整。")
        }

        # ---- 4) 画图 ----
        plot_1 <- create_grouped_type1_power_plot(
            df_list_type1 = plot_1_data_summary[[1]],
            df_list_power1 = plot_1_data_summary[[2]],
            df_list_power2 = plot_1_data_summary[[3]],
            title = title,
            method_names = method_names,
            show_labels = FALSE
        )

        return(plot_1)
    }

    # 孩子和父母都可以有多效性
    ## 样本量为 20000 部分

    test_plot_1 <- plot_box_function(param_list, filter_fun = function(comb) {
        with(comb, n_snps %in% 10L &&
            n %in% c(20000) &&
            gamma_mu_fs %in% c(0.07) &&
            gamma_mu_ms %in% c(0.1) &&
            rho_inside_os %in% c(0) &&
            rho_inside_fs %in% c(0) &&
            rho_inside_ms %in% c(0) &&
            beta_exp_to_out %in% c(0, 0.025, 0.05) &&
            pi_valid_os %in% c(0.9) &&
            pi_valid_fs %in% c(1))
    }, title = "10% invalid, InSIDE Hold, n = 20000")
    test_plot_2 <- plot_box_function(param_list, filter_fun = function(comb) {
        with(comb, n_snps %in% 10L &&
            n %in% c(30000) &&
            gamma_mu_fs %in% c(0.07) &&
            gamma_mu_ms %in% c(0.1) &&
            rho_inside_os %in% c(0) &&
            rho_inside_fs %in% c(0) &&
            rho_inside_ms %in% c(0) &&
            beta_exp_to_out %in% c(0, 0.025, 0.05) &&
            pi_valid_os %in% c(0.9) &&
            pi_valid_fs %in% c(1))
    }, title = "10% invalid, InSIDE Hold, n = 30000")
    test_plot_3 <- plot_box_function(param_list, filter_fun = function(comb) {
        with(comb, n_snps %in% 10L &&
            n %in% c(40000) &&
            gamma_mu_fs %in% c(0.07) &&
            gamma_mu_ms %in% c(0.1) &&
            rho_inside_os %in% c(0) &&
            rho_inside_fs %in% c(0) &&
            rho_inside_ms %in% c(0) &&
            beta_exp_to_out %in% c(0, 0.025, 0.05) &&
            pi_valid_os %in% c(0.9) &&
            pi_valid_fs %in% c(1))
    }, title = "10% invalid, InSIDE Hold, n = 40000")

    test_plot_4 <- plot_box_function(param_list, filter_fun = function(comb) {
        with(comb, n_snps %in% 10L &&
            n %in% c(20000) &&
            gamma_mu_fs %in% c(0.07) &&
            gamma_mu_ms %in% c(0.1) &&
            rho_inside_os %in% c(0.3) &&
            rho_inside_fs %in% c(0) &&
            rho_inside_ms %in% c(0) &&
            beta_exp_to_out %in% c(0, 0.025, 0.05) &&
            pi_valid_os %in% c(0.9) &&
            pi_valid_fs %in% c(1))
    }, title = "10% invalid, InSIDE Unhold, n = 20000")
    test_plot_5 <- plot_box_function(param_list, filter_fun = function(comb) {
        with(comb, n_snps %in% 10L &&
            n %in% c(30000) &&
            gamma_mu_fs %in% c(0.07) &&
            gamma_mu_ms %in% c(0.1) &&
            rho_inside_os %in% c(0.3) &&
            rho_inside_fs %in% c(0) &&
            rho_inside_ms %in% c(0) &&
            beta_exp_to_out %in% c(0, 0.025, 0.05) &&
            pi_valid_os %in% c(0.9) &&
            pi_valid_fs %in% c(1))
    }, title = "10% invalid, InSIDE Unhold, n = 30000")
    test_plot_6 <- plot_box_function(param_list, filter_fun = function(comb) {
        with(comb, n_snps %in% 10L &&
            n %in% c(40000) &&
            gamma_mu_fs %in% c(0.07) &&
            gamma_mu_ms %in% c(0.1) &&
            rho_inside_os %in% c(0.3) &&
            rho_inside_fs %in% c(0) &&
            rho_inside_ms %in% c(0) &&
            beta_exp_to_out %in% c(0, 0.025, 0.05) &&
            pi_valid_os %in% c(0.9) &&
            pi_valid_fs %in% c(1))
    }, title = "10% invalid, InSIDE Unhold, n = 40000")

    test_plot_7 <- plot_box_function(param_list, filter_fun = function(comb) {
        with(comb, n_snps %in% 10L &&
            n %in% c(20000) &&
            gamma_mu_fs %in% c(0.07) &&
            gamma_mu_ms %in% c(0.1) &&
            rho_inside_os %in% c(0) &&
            rho_inside_fs %in% c(0) &&
            rho_inside_ms %in% c(0) &&
            beta_exp_to_out %in% c(0, 0.025, 0.05) &&
            pi_valid_os %in% c(0.7) &&
            pi_valid_fs %in% c(1))
    }, title = "30% invalid, InSIDE Hold, n = 20000")
    test_plot_8 <- plot_box_function(param_list, filter_fun = function(comb) {
        with(comb, n_snps %in% 10L &&
            n %in% c(30000) &&
            gamma_mu_fs %in% c(0.07) &&
            gamma_mu_ms %in% c(0.1) &&
            rho_inside_os %in% c(0) &&
            rho_inside_fs %in% c(0) &&
            rho_inside_ms %in% c(0) &&
            beta_exp_to_out %in% c(0, 0.025, 0.05) &&
            pi_valid_os %in% c(0.7) &&
            pi_valid_fs %in% c(1))
    }, title = "30% invalid, InSIDE Hold, n = 30000")
    test_plot_9 <- plot_box_function(param_list, filter_fun = function(comb) {
        with(comb, n_snps %in% 10L &&
            n %in% c(40000) &&
            gamma_mu_fs %in% c(0.07) &&
            gamma_mu_ms %in% c(0.1) &&
            rho_inside_os %in% c(0) &&
            rho_inside_fs %in% c(0) &&
            rho_inside_ms %in% c(0) &&
            beta_exp_to_out %in% c(0, 0.025, 0.05) &&
            pi_valid_os %in% c(0.7) &&
            pi_valid_fs %in% c(1))
    }, title = "30% invalid, InSIDE Hold, n = 40000")

    test_plot_10 <- plot_box_function(param_list, filter_fun = function(comb) {
        with(comb, n_snps %in% 10L &&
            n %in% c(20000) &&
            gamma_mu_fs %in% c(0.07) &&
            gamma_mu_ms %in% c(0.1) &&
            rho_inside_os %in% c(0.3) &&
            rho_inside_fs %in% c(0) &&
            rho_inside_ms %in% c(0) &&
            beta_exp_to_out %in% c(0, 0.025, 0.05) &&
            pi_valid_os %in% c(0.7) &&
            pi_valid_fs %in% c(1))
    }, title = "30% invalid, InSIDE Unhold, n = 20000")
    test_plot_11 <- plot_box_function(param_list, filter_fun = function(comb) {
        with(comb, n_snps %in% 10L &&
            n %in% c(30000) &&
            gamma_mu_fs %in% c(0.07) &&
            gamma_mu_ms %in% c(0.1) &&
            rho_inside_os %in% c(0.3) &&
            rho_inside_fs %in% c(0) &&
            rho_inside_ms %in% c(0) &&
            beta_exp_to_out %in% c(0, 0.025, 0.05) &&
            pi_valid_os %in% c(0.7) &&
            pi_valid_fs %in% c(1))
    }, title = "30% invalid, InSIDE Unhold, n = 30000")
    test_plot_12 <- plot_box_function(param_list, filter_fun = function(comb) {
        with(comb, n_snps %in% 10L &&
            n %in% c(40000) &&
            gamma_mu_fs %in% c(0.07) &&
            gamma_mu_ms %in% c(0.1) &&
            rho_inside_os %in% c(0.3) &&
            rho_inside_fs %in% c(0) &&
            rho_inside_ms %in% c(0) &&
            beta_exp_to_out %in% c(0, 0.025, 0.05) &&
            pi_valid_os %in% c(0.7) &&
            pi_valid_fs %in% c(1))
    }, title = "30% invalid, InSIDE Unhold, n = 40000")
    ## 样本量为 30000 部分


    # ---- 0) 依赖 ----
    pkgs <- c("ggplot2", "patchwork")
    to_install <- setdiff(pkgs, rownames(installed.packages()))
    if (length(to_install)) install.packages(to_install)
    library(ggplot2)
    library(patchwork)

    # ---- 1) 参数（可按需修改）----
    base_name <- "test_plot_" # 基础对象名前缀
    idx <- 1:12 # 有多少个就写多少个
    ncol_grid <- 3 # 每行放几个：15 个图通常 5 列 x 3 行
    per_w_in <- 5.8 # 单个小图的宽（英寸）
    per_h_in <- 5.8 # 单个小图的高（英寸）
    outfile <- "绘图文件夹/只有孩子有多效性/SNPs为10且都有间接遗传效应的条形图.pdf"

    # ---- 2) 收集 ggplot 对象（从每个对象的 $plot 取出）----
    obj_names <- sprintf("%s%d", base_name, idx)
    objs <- mget(obj_names, ifnotfound = list(NULL), inherits = TRUE)

    plots <- lapply(objs, function(x) {
        if (is.null(x)) {
            return(NULL)
        }
        # 只接受真正的 ggplot 对象
        p <- tryCatch(x$plot, error = function(e) NULL)
        if (inherits(p, "ggplot")) p else NULL
    })

    # 丢掉缺失的
    plots <- Filter(Negate(is.null), plots)
    if (length(plots) == 0) stop("没有找到任何 ggplot 对象（检查 test_plot_i$plot 是否存在）。")

    # 统一边距，避免拼接后挤在一起（可选）
    plots <- lapply(plots, function(p) p + theme(plot.margin = margin(4, 4, 4, 4)))

    # ---- 3) 拼图（合并图例到底部）----
    # ---- 3) 拼图（合并图例 + 左上角 A/B/C... 标签）----
    # 先拼好
    combined <- wrap_plots(plots, ncol = ncol_grid, guides = "collect")

    # 给每个子图自动加标签 A, B, C, ...
    combined <- combined + plot_annotation(
        tag_levels = "A", # A, B, C...
        tag_prefix = "", # 不要括号
        tag_suffix = ""
    )

    # 统一样式：标签放左上角、加粗；图例在底部
    combined <- combined & theme(
        legend.position = "bottom",
        plot.tag = element_text(face = "bold", size = 12),
        plot.tag.position = c(0.01, 0.98) # 左上角（x, y），0~1 相对坐标
    )

    # ---- 4) 保存 PDF ----
    nrow_grid <- ceiling(length(plots) / ncol_grid)
    total_w <- ncol_grid * per_w_in
    total_h <- nrow_grid * per_h_in

    # 使用 cairo_pdf 以获得更好的字体/矢量输出（若报错，可去掉 device 参数）
    ggsave(
        filename = outfile,
        plot = combined,
        width = total_w,
        height = total_h,
        units = "in",
        dpi = 300,
        device = cairo_pdf
    )

    message(sprintf("已保存：%s (尺寸：%.1f x %.1f in)", outfile, total_w, total_h))

    # 没有间接遗传效应
    test_plot_13 <- plot_box_function(param_list, filter_fun = function(comb) {
        with(comb, n_snps %in% 10L &&
            n %in% c(20000) &&
            gamma_mu_fs %in% c(0) &&
            gamma_mu_ms %in% c(0) &&
            rho_inside_os %in% c(0) &&
            rho_inside_fs %in% c(0) &&
            rho_inside_ms %in% c(0) &&
            beta_exp_to_out %in% c(0, 0.025, 0.05) &&
            pi_valid_os %in% c(0.9) &&
            pi_valid_fs %in% c(1))
    }, title = "10% invalid, InSIDE Hold, n = 20000")
    test_plot_14 <- plot_box_function(param_list, filter_fun = function(comb) {
        with(comb, n_snps %in% 10L &&
            n %in% c(30000) &&
            gamma_mu_fs %in% c(0) &&
            gamma_mu_ms %in% c(0) &&
            rho_inside_os %in% c(0) &&
            rho_inside_fs %in% c(0) &&
            rho_inside_ms %in% c(0) &&
            beta_exp_to_out %in% c(0, 0.025, 0.05) &&
            pi_valid_os %in% c(0.9) &&
            pi_valid_fs %in% c(1))
    }, title = "10% invalid, InSIDE Hold, n = 30000")
    test_plot_15 <- plot_box_function(param_list, filter_fun = function(comb) {
        with(comb, n_snps %in% 10L &&
            n %in% c(40000) &&
            gamma_mu_fs %in% c(0) &&
            gamma_mu_ms %in% c(0) &&
            rho_inside_os %in% c(0) &&
            rho_inside_fs %in% c(0) &&
            rho_inside_ms %in% c(0) &&
            beta_exp_to_out %in% c(0, 0.025, 0.05) &&
            pi_valid_os %in% c(0.9) &&
            pi_valid_fs %in% c(1))
    }, title = "10% invalid, InSIDE Hold, n = 40000")

    test_plot_16 <- plot_box_function(param_list, filter_fun = function(comb) {
        with(comb, n_snps %in% 10L &&
            n %in% c(20000) &&
            gamma_mu_fs %in% c(0) &&
            gamma_mu_ms %in% c(0) &&
            rho_inside_os %in% c(0.3) &&
            rho_inside_fs %in% c(0) &&
            rho_inside_ms %in% c(0) &&
            beta_exp_to_out %in% c(0, 0.025, 0.05) &&
            pi_valid_os %in% c(0.9) &&
            pi_valid_fs %in% c(1))
    }, title = "10% invalid, InSIDE Unhold, n = 20000")
    test_plot_17 <- plot_box_function(param_list, filter_fun = function(comb) {
        with(comb, n_snps %in% 10L &&
            n %in% c(30000) &&
            gamma_mu_fs %in% c(0) &&
            gamma_mu_ms %in% c(0) &&
            rho_inside_os %in% c(0.3) &&
            rho_inside_fs %in% c(0) &&
            rho_inside_ms %in% c(0) &&
            beta_exp_to_out %in% c(0, 0.025, 0.05) &&
            pi_valid_os %in% c(0.9) &&
            pi_valid_fs %in% c(1))
    }, title = "10% invalid, InSIDE Unhold, n = 30000")
    test_plot_18 <- plot_box_function(param_list, filter_fun = function(comb) {
        with(comb, n_snps %in% 10L &&
            n %in% c(40000) &&
            gamma_mu_fs %in% c(0) &&
            gamma_mu_ms %in% c(0) &&
            rho_inside_os %in% c(0.3) &&
            rho_inside_fs %in% c(0) &&
            rho_inside_ms %in% c(0) &&
            beta_exp_to_out %in% c(0, 0.025, 0.05) &&
            pi_valid_os %in% c(0.9) &&
            pi_valid_fs %in% c(1))
    }, title = "10% invalid, InSIDE Unhold, n = 40000")

    test_plot_19 <- plot_box_function(param_list, filter_fun = function(comb) {
        with(comb, n_snps %in% 10L &&
            n %in% c(20000) &&
            gamma_mu_fs %in% c(0) &&
            gamma_mu_ms %in% c(0) &&
            rho_inside_os %in% c(0) &&
            rho_inside_fs %in% c(0) &&
            rho_inside_ms %in% c(0) &&
            beta_exp_to_out %in% c(0, 0.025, 0.05) &&
            pi_valid_os %in% c(0.7) &&
            pi_valid_fs %in% c(1))
    }, title = "30% invalid, InSIDE Hold, n = 20000")
    test_plot_20 <- plot_box_function(param_list, filter_fun = function(comb) {
        with(comb, n_snps %in% 10L &&
            n %in% c(30000) &&
            gamma_mu_fs %in% c(0) &&
            gamma_mu_ms %in% c(0) &&
            rho_inside_os %in% c(0) &&
            rho_inside_fs %in% c(0) &&
            rho_inside_ms %in% c(0) &&
            beta_exp_to_out %in% c(0, 0.025, 0.05) &&
            pi_valid_os %in% c(0.7) &&
            pi_valid_fs %in% c(1))
    }, title = "30% invalid, InSIDE Hold, n = 30000")
    test_plot_21 <- plot_box_function(param_list, filter_fun = function(comb) {
        with(comb, n_snps %in% 10L &&
            n %in% c(40000) &&
            gamma_mu_fs %in% c(0) &&
            gamma_mu_ms %in% c(0) &&
            rho_inside_os %in% c(0) &&
            rho_inside_fs %in% c(0) &&
            rho_inside_ms %in% c(0) &&
            beta_exp_to_out %in% c(0, 0.025, 0.05) &&
            pi_valid_os %in% c(0.7) &&
            pi_valid_fs %in% c(1))
    }, title = "30% invalid, InSIDE Hold, n = 40000")

    test_plot_22 <- plot_box_function(param_list, filter_fun = function(comb) {
        with(comb, n_snps %in% 10L &&
            n %in% c(20000) &&
            gamma_mu_fs %in% c(0) &&
            gamma_mu_ms %in% c(0) &&
            rho_inside_os %in% c(0.3) &&
            rho_inside_fs %in% c(0) &&
            rho_inside_ms %in% c(0) &&
            beta_exp_to_out %in% c(0, 0.025, 0.05) &&
            pi_valid_os %in% c(0.7) &&
            pi_valid_fs %in% c(1))
    }, title = "30% invalid, InSIDE Unhold, n = 20000")
    test_plot_23 <- plot_box_function(param_list, filter_fun = function(comb) {
        with(comb, n_snps %in% 10L &&
            n %in% c(30000) &&
            gamma_mu_fs %in% c(0) &&
            gamma_mu_ms %in% c(0) &&
            rho_inside_os %in% c(0.3) &&
            rho_inside_fs %in% c(0) &&
            rho_inside_ms %in% c(0) &&
            beta_exp_to_out %in% c(0, 0.025, 0.05) &&
            pi_valid_os %in% c(0.7) &&
            pi_valid_fs %in% c(1))
    }, title = "30% invalid, InSIDE Unhold, n = 30000")
    test_plot_24 <- plot_box_function(param_list, filter_fun = function(comb) {
        with(comb, n_snps %in% 10L &&
            n %in% c(40000) &&
            gamma_mu_fs %in% c(0) &&
            gamma_mu_ms %in% c(0) &&
            rho_inside_os %in% c(0.3) &&
            rho_inside_fs %in% c(0) &&
            rho_inside_ms %in% c(0) &&
            beta_exp_to_out %in% c(0, 0.025, 0.05) &&
            pi_valid_os %in% c(0.7) &&
            pi_valid_fs %in% c(1))
    }, title = "30% invalid, InSIDE Unhold, n = 40000")
    ## 样本量为 30000 部分


    # ---- 1) 参数（可按需修改）----
    base_name <- "test_plot_" # 基础对象名前缀
    idx <- 13:24 # 有多少个就写多少个
    ncol_grid <- 3 # 每行放几个：15 个图通常 5 列 x 3 行
    per_w_in <- 5.9 # 单个小图的宽（英寸）
    per_h_in <- 5.9 # 单个小图的高（英寸）
    outfile <- "绘图文件夹/只有孩子有多效性/SNPs为10且都没有间接遗传效应的条形图.pdf"

    # ---- 2) 收集 ggplot 对象（从每个对象的 $plot 取出）----
    obj_names <- sprintf("%s%d", base_name, idx)
    objs <- mget(obj_names, ifnotfound = list(NULL), inherits = TRUE)

    plots <- lapply(objs, function(x) {
        if (is.null(x)) {
            return(NULL)
        }
        # 只接受真正的 ggplot 对象
        p <- tryCatch(x$plot, error = function(e) NULL)
        if (inherits(p, "ggplot")) p else NULL
    })

    # 丢掉缺失的
    plots <- Filter(Negate(is.null), plots)
    if (length(plots) == 0) stop("没有找到任何 ggplot 对象（检查 test_plot_i$plot 是否存在）。")

    # 统一边距，避免拼接后挤在一起（可选）
    plots <- lapply(plots, function(p) p + theme(plot.margin = margin(4, 4, 4, 4)))

    # ---- 3) 拼图（合并图例到底部）----
    # ---- 3) 拼图（合并图例 + 左上角 A/B/C... 标签）----
    # 先拼好
    combined <- wrap_plots(plots, ncol = ncol_grid, guides = "collect")

    # 给每个子图自动加标签 A, B, C, ...
    combined <- combined + plot_annotation(
        tag_levels = "A", # A, B, C...
        tag_prefix = "", # 不要括号
        tag_suffix = ""
    )

    # 统一样式：标签放左上角、加粗；图例在底部
    combined <- combined & theme(
        legend.position = "bottom",
        plot.tag = element_text(face = "bold", size = 12),
        plot.tag.position = c(0.01, 0.98) # 左上角（x, y），0~1 相对坐标
    )

    # ---- 4) 保存 PDF ----
    nrow_grid <- ceiling(length(plots) / ncol_grid)
    total_w <- ncol_grid * per_w_in
    total_h <- nrow_grid * per_h_in

    # 使用 cairo_pdf 以获得更好的字体/矢量输出（若报错，可去掉 device 参数）
    ggsave(
        filename = outfile,
        plot = combined,
        width = total_w,
        height = total_h,
        units = "in",
        dpi = 300,
        device = cairo_pdf
    )

    message(sprintf("已保存：%s (尺寸：%.1f x %.1f in)", outfile, total_w, total_h))


    # 20个SNPs有间接遗传效应
    test_plot_25 <- plot_box_function(param_list, filter_fun = function(comb) {
        with(comb, n_snps %in% 20L &&
            n %in% c(20000) &&
            gamma_mu_fs %in% c(0.05) &&
            gamma_mu_ms %in% c(0.07) &&
            rho_inside_os %in% c(0) &&
            rho_inside_fs %in% c(0) &&
            rho_inside_ms %in% c(0) &&
            beta_exp_to_out %in% c(0, 0.025, 0.05) &&
            pi_valid_os %in% c(0.9) &&
            pi_valid_fs %in% c(1))
    }, title = "10% invalid, InSIDE Hold, n = 20000")
    test_plot_26 <- plot_box_function(param_list, filter_fun = function(comb) {
        with(comb, n_snps %in% 20L &&
            n %in% c(30000) &&
            gamma_mu_fs %in% c(0.05) &&
            gamma_mu_ms %in% c(0.07) &&
            rho_inside_os %in% c(0) &&
            rho_inside_fs %in% c(0) &&
            rho_inside_ms %in% c(0) &&
            beta_exp_to_out %in% c(0, 0.025, 0.05) &&
            pi_valid_os %in% c(0.9) &&
            pi_valid_fs %in% c(1))
    }, title = "10% invalid, InSIDE Hold, n = 30000")
    test_plot_27 <- plot_box_function(param_list, filter_fun = function(comb) {
        with(comb, n_snps %in% 20L &&
            n %in% c(40000) &&
            gamma_mu_fs %in% c(0.05) &&
            gamma_mu_ms %in% c(0.07) &&
            rho_inside_os %in% c(0) &&
            rho_inside_fs %in% c(0) &&
            rho_inside_ms %in% c(0) &&
            beta_exp_to_out %in% c(0, 0.025, 0.05) &&
            pi_valid_os %in% c(0.9) &&
            pi_valid_fs %in% c(1))
    }, title = "10% invalid, InSIDE Hold, n = 40000")


    test_plot_28 <- plot_box_function(param_list, filter_fun = function(comb) {
        with(comb, n_snps %in% 20L &&
            n %in% c(20000) &&
            gamma_mu_fs %in% c(0.05) &&
            gamma_mu_ms %in% c(0.07) &&
            rho_inside_os %in% c(0.3) &&
            rho_inside_fs %in% c(0) &&
            rho_inside_ms %in% c(0) &&
            beta_exp_to_out %in% c(0, 0.025, 0.05) &&
            pi_valid_os %in% c(0.9) &&
            pi_valid_fs %in% c(1))
    }, title = "10% invalid, InSIDE Unhold, n = 20000")
    test_plot_29 <- plot_box_function(param_list, filter_fun = function(comb) {
        with(comb, n_snps %in% 20L &&
            n %in% c(30000) &&
            gamma_mu_fs %in% c(0.05) &&
            gamma_mu_ms %in% c(0.07) &&
            rho_inside_os %in% c(0.3) &&
            rho_inside_fs %in% c(0) &&
            rho_inside_ms %in% c(0) &&
            beta_exp_to_out %in% c(0, 0.025, 0.05) &&
            pi_valid_os %in% c(0.9) &&
            pi_valid_fs %in% c(1))
    }, title = "10% invalid, InSIDE Unhold, n = 30000")
    test_plot_30 <- plot_box_function(param_list, filter_fun = function(comb) {
        with(comb, n_snps %in% 20L &&
            n %in% c(40000) &&
            gamma_mu_fs %in% c(0.05) &&
            gamma_mu_ms %in% c(0.07) &&
            rho_inside_os %in% c(0.3) &&
            rho_inside_fs %in% c(0) &&
            rho_inside_ms %in% c(0) &&
            beta_exp_to_out %in% c(0, 0.025, 0.05) &&
            pi_valid_os %in% c(0.9) &&
            pi_valid_fs %in% c(1))
    }, title = "10% invalid, InSIDE Unhold, n = 40000")

    test_plot_31 <- plot_box_function(param_list, filter_fun = function(comb) {
        with(comb, n_snps %in% 20L &&
            n %in% c(20000) &&
            gamma_mu_fs %in% c(0.05) &&
            gamma_mu_ms %in% c(0.07) &&
            rho_inside_os %in% c(0) &&
            rho_inside_fs %in% c(0) &&
            rho_inside_ms %in% c(0) &&
            beta_exp_to_out %in% c(0, 0.025, 0.05) &&
            pi_valid_os %in% c(0.7) &&
            pi_valid_fs %in% c(1))
    }, title = "30% invalid, InSIDE Hold, n = 20000")
    test_plot_32 <- plot_box_function(param_list, filter_fun = function(comb) {
        with(comb, n_snps %in% 20L &&
            n %in% c(30000) &&
            gamma_mu_fs %in% c(0.05) &&
            gamma_mu_ms %in% c(0.07) &&
            rho_inside_os %in% c(0) &&
            rho_inside_fs %in% c(0) &&
            rho_inside_ms %in% c(0) &&
            beta_exp_to_out %in% c(0, 0.025, 0.05) &&
            pi_valid_os %in% c(0.7) &&
            pi_valid_fs %in% c(1))
    }, title = "30% invalid, InSIDE Hold, n = 30000")
    test_plot_33 <- plot_box_function(param_list, filter_fun = function(comb) {
        with(comb, n_snps %in% 20L &&
            n %in% c(40000) &&
            gamma_mu_fs %in% c(0.05) &&
            gamma_mu_ms %in% c(0.07) &&
            rho_inside_os %in% c(0) &&
            rho_inside_fs %in% c(0) &&
            rho_inside_ms %in% c(0) &&
            beta_exp_to_out %in% c(0, 0.025, 0.05) &&
            pi_valid_os %in% c(0.7) &&
            pi_valid_fs %in% c(1))
    }, title = "30% invalid, InSIDE Hold, n = 40000")

    test_plot_34 <- plot_box_function(param_list, filter_fun = function(comb) {
        with(comb, n_snps %in% 20L &&
            n %in% c(20000) &&
            gamma_mu_fs %in% c(0.05) &&
            gamma_mu_ms %in% c(0.07) &&
            rho_inside_os %in% c(0.3) &&
            rho_inside_fs %in% c(0) &&
            rho_inside_ms %in% c(0) &&
            beta_exp_to_out %in% c(0, 0.025, 0.05) &&
            pi_valid_os %in% c(0.7) &&
            pi_valid_fs %in% c(1))
    }, title = "30% invalid, InSIDE Unhold, n = 20000")
    test_plot_35 <- plot_box_function(param_list, filter_fun = function(comb) {
        with(comb, n_snps %in% 20L &&
            n %in% c(30000) &&
            gamma_mu_fs %in% c(0.05) &&
            gamma_mu_ms %in% c(0.07) &&
            rho_inside_os %in% c(0.3) &&
            rho_inside_fs %in% c(0) &&
            rho_inside_ms %in% c(0) &&
            beta_exp_to_out %in% c(0, 0.025, 0.05) &&
            pi_valid_os %in% c(0.7) &&
            pi_valid_fs %in% c(1))
    }, title = "30% invalid, InSIDE Unhold, n = 30000")
    test_plot_36 <- plot_box_function(param_list, filter_fun = function(comb) {
        with(comb, n_snps %in% 20L &&
            n %in% c(40000) &&
            gamma_mu_fs %in% c(0.05) &&
            gamma_mu_ms %in% c(0.07) &&
            rho_inside_os %in% c(0.3) &&
            rho_inside_fs %in% c(0) &&
            rho_inside_ms %in% c(0) &&
            beta_exp_to_out %in% c(0, 0.025, 0.05) &&
            pi_valid_os %in% c(0.7) &&
            pi_valid_fs %in% c(1))
    }, title = "30% invalid, InSIDE Unhold, n = 40000")


    # ---- 0) 依赖 ----
    pkgs <- c("ggplot2", "patchwork")
    to_install <- setdiff(pkgs, rownames(installed.packages()))
    if (length(to_install)) install.packages(to_install)
    library(ggplot2)
    library(patchwork)

    # ---- 1) 参数（可按需修改）----
    base_name <- "test_plot_" # 基础对象名前缀
    idx <- 25:36 # 有多少个就写多少个
    ncol_grid <- 3 # 每行放几个：15 个图通常 5 列 x 3 行
    per_w_in <- 5.8 # 单个小图的宽（英寸）
    per_h_in <- 5.8 # 单个小图的高（英寸）
    outfile <- "绘图文件夹/只有孩子有多效性/SNPs为20且都有间接遗传效应的条形图.pdf"

    # ---- 2) 收集 ggplot 对象（从每个对象的 $plot 取出）----
    obj_names <- sprintf("%s%d", base_name, idx)
    objs <- mget(obj_names, ifnotfound = list(NULL), inherits = TRUE)

    plots <- lapply(objs, function(x) {
        if (is.null(x)) {
            return(NULL)
        }
        # 只接受真正的 ggplot 对象
        p <- tryCatch(x$plot, error = function(e) NULL)
        if (inherits(p, "ggplot")) p else NULL
    })

    # 丢掉缺失的
    plots <- Filter(Negate(is.null), plots)
    if (length(plots) == 0) stop("没有找到任何 ggplot 对象（检查 test_plot_i$plot 是否存在）。")

    # 统一边距，避免拼接后挤在一起（可选）
    plots <- lapply(plots, function(p) p + theme(plot.margin = margin(4, 4, 4, 4)))

    # ---- 3) 拼图（合并图例到底部）----
    # ---- 3) 拼图（合并图例 + 左上角 A/B/C... 标签）----
    # 先拼好
    combined <- wrap_plots(plots, ncol = ncol_grid, guides = "collect")

    # 给每个子图自动加标签 A, B, C, ...
    combined <- combined + plot_annotation(
        tag_levels = "A", # A, B, C...
        tag_prefix = "", # 不要括号
        tag_suffix = ""
    )

    # 统一样式：标签放左上角、加粗；图例在底部
    combined <- combined & theme(
        legend.position = "bottom",
        plot.tag = element_text(face = "bold", size = 12),
        plot.tag.position = c(0.01, 0.98) # 左上角（x, y），0~1 相对坐标
    )

    # ---- 4) 保存 PDF ----
    nrow_grid <- ceiling(length(plots) / ncol_grid)
    total_w <- ncol_grid * per_w_in
    total_h <- nrow_grid * per_h_in

    # 使用 cairo_pdf 以获得更好的字体/矢量输出（若报错，可去掉 device 参数）
    ggsave(
        filename = outfile,
        plot = combined,
        width = total_w,
        height = total_h,
        units = "in",
        dpi = 300,
        device = cairo_pdf
    )

    message(sprintf("已保存：%s (尺寸：%.1f x %.1f in)", outfile, total_w, total_h))


    # 20个SNPs没有间接遗传效应
    test_plot_37 <- plot_box_function(param_list, filter_fun = function(comb) {
        with(comb, n_snps %in% 20L &&
            n %in% c(20000) &&
            gamma_mu_fs %in% c(0) &&
            gamma_mu_ms %in% c(0) &&
            rho_inside_os %in% c(0) &&
            rho_inside_fs %in% c(0) &&
            rho_inside_ms %in% c(0) &&
            beta_exp_to_out %in% c(0, 0.025, 0.05) &&
            pi_valid_os %in% c(0.9) &&
            pi_valid_fs %in% c(1))
    }, title = "10% invalid, InSIDE Hold, n = 20000")
    test_plot_38 <- plot_box_function(param_list, filter_fun = function(comb) {
        with(comb, n_snps %in% 20L &&
            n %in% c(30000) &&
            gamma_mu_fs %in% c(0) &&
            gamma_mu_ms %in% c(0) &&
            rho_inside_os %in% c(0) &&
            rho_inside_fs %in% c(0) &&
            rho_inside_ms %in% c(0) &&
            beta_exp_to_out %in% c(0, 0.025, 0.05) &&
            pi_valid_os %in% c(0.9) &&
            pi_valid_fs %in% c(1))
    }, title = "10% invalid, InSIDE Hold, n = 30000")
    test_plot_39 <- plot_box_function(param_list, filter_fun = function(comb) {
        with(comb, n_snps %in% 20L &&
            n %in% c(40000) &&
            gamma_mu_fs %in% c(0) &&
            gamma_mu_ms %in% c(0) &&
            rho_inside_os %in% c(0) &&
            rho_inside_fs %in% c(0) &&
            rho_inside_ms %in% c(0) &&
            beta_exp_to_out %in% c(0, 0.025, 0.05) &&
            pi_valid_os %in% c(0.9) &&
            pi_valid_fs %in% c(1))
    }, title = "10% invalid, InSIDE Hold, n = 40000")

    test_plot_40 <- plot_box_function(param_list, filter_fun = function(comb) {
        with(comb, n_snps %in% 20L &&
            n %in% c(20000) &&
            gamma_mu_fs %in% c(0) &&
            gamma_mu_ms %in% c(0) &&
            rho_inside_os %in% c(0.3) &&
            rho_inside_fs %in% c(0) &&
            rho_inside_ms %in% c(0) &&
            beta_exp_to_out %in% c(0, 0.025, 0.05) &&
            pi_valid_os %in% c(0.9) &&
            pi_valid_fs %in% c(1))
    }, title = "10% invalid, InSIDE Unhold, n = 20000")
    test_plot_41 <- plot_box_function(param_list, filter_fun = function(comb) {
        with(comb, n_snps %in% 20L &&
            n %in% c(30000) &&
            gamma_mu_fs %in% c(0) &&
            gamma_mu_ms %in% c(0) &&
            rho_inside_os %in% c(0.3) &&
            rho_inside_fs %in% c(0) &&
            rho_inside_ms %in% c(0) &&
            beta_exp_to_out %in% c(0, 0.025, 0.05) &&
            pi_valid_os %in% c(0.9) &&
            pi_valid_fs %in% c(1))
    }, title = "10% invalid, InSIDE Unhold, n = 30000")
    test_plot_42 <- plot_box_function(param_list, filter_fun = function(comb) {
        with(comb, n_snps %in% 20L &&
            n %in% c(40000) &&
            gamma_mu_fs %in% c(0) &&
            gamma_mu_ms %in% c(0) &&
            rho_inside_os %in% c(0.3) &&
            rho_inside_fs %in% c(0) &&
            rho_inside_ms %in% c(0) &&
            beta_exp_to_out %in% c(0, 0.025, 0.05) &&
            pi_valid_os %in% c(0.9) &&
            pi_valid_fs %in% c(1))
    }, title = "10% invalid, InSIDE Unhold, n = 40000")

    test_plot_43 <- plot_box_function(param_list, filter_fun = function(comb) {
        with(comb, n_snps %in% 20L &&
            n %in% c(20000) &&
            gamma_mu_fs %in% c(0) &&
            gamma_mu_ms %in% c(0) &&
            rho_inside_os %in% c(0) &&
            rho_inside_fs %in% c(0) &&
            rho_inside_ms %in% c(0) &&
            beta_exp_to_out %in% c(0, 0.025, 0.05) &&
            pi_valid_os %in% c(0.7) &&
            pi_valid_fs %in% c(1))
    }, title = "30% invalid, InSIDE Hold, n = 20000")
    test_plot_44 <- plot_box_function(param_list, filter_fun = function(comb) {
        with(comb, n_snps %in% 20L &&
            n %in% c(30000) &&
            gamma_mu_fs %in% c(0) &&
            gamma_mu_ms %in% c(0) &&
            rho_inside_os %in% c(0) &&
            rho_inside_fs %in% c(0) &&
            rho_inside_ms %in% c(0) &&
            beta_exp_to_out %in% c(0, 0.025, 0.05) &&
            pi_valid_os %in% c(0.7) &&
            pi_valid_fs %in% c(1))
    }, title = "30% invalid, InSIDE Hold, n = 30000")
    test_plot_45 <- plot_box_function(param_list, filter_fun = function(comb) {
        with(comb, n_snps %in% 20L &&
            n %in% c(40000) &&
            gamma_mu_fs %in% c(0) &&
            gamma_mu_ms %in% c(0) &&
            rho_inside_os %in% c(0) &&
            rho_inside_fs %in% c(0) &&
            rho_inside_ms %in% c(0) &&
            beta_exp_to_out %in% c(0, 0.025, 0.05) &&
            pi_valid_os %in% c(0.7) &&
            pi_valid_fs %in% c(1))
    }, title = "30% invalid, InSIDE Hold, n = 40000")

    test_plot_46 <- plot_box_function(param_list, filter_fun = function(comb) {
        with(comb, n_snps %in% 20L &&
            n %in% c(20000) &&
            gamma_mu_fs %in% c(0) &&
            gamma_mu_ms %in% c(0) &&
            rho_inside_os %in% c(0.3) &&
            rho_inside_fs %in% c(0) &&
            rho_inside_ms %in% c(0) &&
            beta_exp_to_out %in% c(0, 0.025, 0.05) &&
            pi_valid_os %in% c(0.7) &&
            pi_valid_fs %in% c(1))
    }, title = "30% invalid, InSIDE Unhold, n = 20000")
    test_plot_47 <- plot_box_function(param_list, filter_fun = function(comb) {
        with(comb, n_snps %in% 20L &&
            n %in% c(30000) &&
            gamma_mu_fs %in% c(0) &&
            gamma_mu_ms %in% c(0) &&
            rho_inside_os %in% c(0.3) &&
            rho_inside_fs %in% c(0) &&
            rho_inside_ms %in% c(0) &&
            beta_exp_to_out %in% c(0, 0.025, 0.05) &&
            pi_valid_os %in% c(0.7) &&
            pi_valid_fs %in% c(1))
    }, title = "30% invalid, InSIDE Unhold, n = 30000")
    test_plot_48 <- plot_box_function(param_list, filter_fun = function(comb) {
        with(comb, n_snps %in% 20L &&
            n %in% c(40000) &&
            gamma_mu_fs %in% c(0) &&
            gamma_mu_ms %in% c(0) &&
            rho_inside_os %in% c(0.3) &&
            rho_inside_fs %in% c(0) &&
            rho_inside_ms %in% c(0) &&
            beta_exp_to_out %in% c(0, 0.025, 0.05) &&
            pi_valid_os %in% c(0.7) &&
            pi_valid_fs %in% c(1))
    }, title = "30% invalid, InSIDE Unhold, n = 40000")
    ## 样本量为 30000 部分


    # ---- 0) 依赖 ----
    pkgs <- c("ggplot2", "patchwork")
    to_install <- setdiff(pkgs, rownames(installed.packages()))
    if (length(to_install)) install.packages(to_install)
    library(ggplot2)
    library(patchwork)

    # ---- 1) 参数（可按需修改）----
    base_name <- "test_plot_" # 基础对象名前缀
    idx <- 37:48 # 有多少个就写多少个
    ncol_grid <- 3 # 每行放几个：15 个图通常 5 列 x 3 行
    per_w_in <- 5.8 # 单个小图的宽（英寸）
    per_h_in <- 5.8 # 单个小图的高（英寸）
    outfile <- "绘图文件夹/只有孩子有多效性/SNPs为20且都没有间接遗传效应的条形图.pdf"

    # ---- 2) 收集 ggplot 对象（从每个对象的 $plot 取出）----
    obj_names <- sprintf("%s%d", base_name, idx)
    objs <- mget(obj_names, ifnotfound = list(NULL), inherits = TRUE)

    plots <- lapply(objs, function(x) {
        if (is.null(x)) {
            return(NULL)
        }
        # 只接受真正的 ggplot 对象
        p <- tryCatch(x$plot, error = function(e) NULL)
        if (inherits(p, "ggplot")) p else NULL
    })

    # 丢掉缺失的
    plots <- Filter(Negate(is.null), plots)
    if (length(plots) == 0) stop("没有找到任何 ggplot 对象（检查 test_plot_i$plot 是否存在）。")

    # 统一边距，避免拼接后挤在一起（可选）
    plots <- lapply(plots, function(p) p + theme(plot.margin = margin(4, 4, 4, 4)))

    # ---- 3) 拼图（合并图例到底部）----
    # ---- 3) 拼图（合并图例 + 左上角 A/B/C... 标签）----
    # 先拼好
    combined <- wrap_plots(plots, ncol = ncol_grid, guides = "collect")

    # 给每个子图自动加标签 A, B, C, ...
    combined <- combined + plot_annotation(
        tag_levels = "A", # A, B, C...
        tag_prefix = "", # 不要括号
        tag_suffix = ""
    )

    # 统一样式：标签放左上角、加粗；图例在底部
    combined <- combined & theme(
        legend.position = "bottom",
        plot.tag = element_text(face = "bold", size = 12),
        plot.tag.position = c(0.01, 0.98) # 左上角（x, y），0~1 相对坐标
    )

    # ---- 4) 保存 PDF ----
    nrow_grid <- ceiling(length(plots) / ncol_grid)
    total_w <- ncol_grid * per_w_in
    total_h <- nrow_grid * per_h_in

    # 使用 cairo_pdf 以获得更好的字体/矢量输出（若报错，可去掉 device 参数）
    ggsave(
        filename = outfile,
        plot = combined,
        width = total_w,
        height = total_h,
        units = "in",
        dpi = 300,
        device = cairo_pdf
    )

    message(sprintf("已保存：%s (尺寸：%.1f x %.1f in)", outfile, total_w, total_h))
}
# 只有父母有多效性
if (FALSE) {
    method_names <- c(
        "a" = "MRcML-family-MA",
        "b" = "MR-family",
        "c" = "MRcML-F",
        "d" = "MR-IVW-F",
        "e" = "MR-Egger-F",
        "f" = "MR-lasso-F",
        "g" = "MRcML",
        "h" = "MR-IVW",
        "i" = "MR-Egger",
        "j" = "MR-lasso"
    )

    plot_box_function <- function(param_list, filter_fun, title = "test") {
        # ---- 1) 按条件筛选参数组合 ----
        plot_1_data_index <- filter_param_combinations(
            combs = param_list,
            filter_fun = filter_fun
        )

        # 若筛选结果为空，直接提示过滤参数有问题
        if (is.null(plot_1_data_index) || length(plot_1_data_index) == 0) {
            stop("过滤参数设置错误：没有匹配到任何参数组合。")
        }

        # ---- 2) 运行仿真（加错误捕获，便于诊断）----
        plot_1_data <- tryCatch(
            run_parallel_simulations_v2(
                param_list = plot_1_data_index,
                n_replications = 1000,
                output_dir = "simulation_f_2",
                mini_batch_size = 500, # 极小批次
                max_cores_per_batch = 11, # 单核心更安全（此处保留原值）
                save_frequency = 3, # 频繁保存
                memory_limit_mb = 16000 # 严格内存限制
            ),
            error = function(e) {
                stop(sprintf("仿真执行失败：%s", conditionMessage(e)))
            }
        )

        # ---- 3) 汇总结果 ----
        plot_1_data_summary <- summarize_sim_rds(plot_1_data)

        # 判空：list 为 NULL / 长度为 0，或其中元素为空数据帧/空列表
        is_empty_obj <- function(x) {
            is.null(x) ||
                (is.data.frame(x) && nrow(x) == 0) ||
                (is.list(x) && length(x) == 0)
        }

        if (is.null(plot_1_data_summary) ||
            length(plot_1_data_summary) == 0 ||
            all(vapply(plot_1_data_summary, is_empty_obj, logical(1)))) {
            stop("过滤参数设置错误：汇总结果为空（可能是筛选过严或无有效仿真输出）。")
        }

        # 可进一步确保结构满足 create_grouped_type1_power_plot 的预期
        if (length(plot_1_data_summary) < 2) {
            stop("过滤参数设置错误：汇总结果结构不完整。")
        }

        # ---- 4) 画图 ----
        plot_1 <- create_grouped_type1_power_plot(
            df_list_type1 = plot_1_data_summary[[1]],
            df_list_power1 = plot_1_data_summary[[2]],
            df_list_power2 = plot_1_data_summary[[3]],
            title = title,
            method_names = method_names,
            show_labels = FALSE
        )

        return(plot_1)
    }

    # 孩子和父母都可以有多效性
    ## 样本量为 20000 部分

    test_plot_1 <- plot_box_function(param_list, filter_fun = function(comb) {
        with(comb, n_snps %in% 10L &&
            n %in% c(20000) &&
            gamma_mu_fs %in% c(0.07) &&
            gamma_mu_ms %in% c(0.1) &&
            rho_inside_os %in% c(0) &&
            rho_inside_fs %in% c(0) &&
            rho_inside_ms %in% c(0) &&
            beta_exp_to_out %in% c(0, 0.025, 0.05) &&
            pi_valid_os %in% c(1) &&
            pi_valid_fs %in% c(0.9))
    }, title = "10% invalid, InSIDE Hold, n = 20000")
    test_plot_2 <- plot_box_function(param_list, filter_fun = function(comb) {
        with(comb, n_snps %in% 10L &&
            n %in% c(30000) &&
            gamma_mu_fs %in% c(0.07) &&
            gamma_mu_ms %in% c(0.1) &&
            rho_inside_os %in% c(0) &&
            rho_inside_fs %in% c(0) &&
            rho_inside_ms %in% c(0) &&
            beta_exp_to_out %in% c(0, 0.025, 0.05) &&
            pi_valid_os %in% c(1) &&
            pi_valid_fs %in% c(0.9))
    }, title = "10% invalid, InSIDE Hold, n = 30000")
    test_plot_3 <- plot_box_function(param_list, filter_fun = function(comb) {
        with(comb, n_snps %in% 10L &&
            n %in% c(40000) &&
            gamma_mu_fs %in% c(0.07) &&
            gamma_mu_ms %in% c(0.1) &&
            rho_inside_os %in% c(0) &&
            rho_inside_fs %in% c(0) &&
            rho_inside_ms %in% c(0) &&
            beta_exp_to_out %in% c(0, 0.025, 0.05) &&
            pi_valid_os %in% c(1) &&
            pi_valid_fs %in% c(0.9))
    }, title = "10% invalid, InSIDE Hold, n = 40000")

    test_plot_4 <- plot_box_function(param_list, filter_fun = function(comb) {
        with(comb, n_snps %in% 10L &&
            n %in% c(20000) &&
            gamma_mu_fs %in% c(0.07) &&
            gamma_mu_ms %in% c(0.1) &&
            rho_inside_os %in% c(0) &&
            rho_inside_fs %in% c(0.3) &&
            rho_inside_ms %in% c(0.3) &&
            beta_exp_to_out %in% c(0, 0.025, 0.05) &&
            pi_valid_os %in% c(1) &&
            pi_valid_fs %in% c(0.9))
    }, title = "10% invalid, InSIDE Unhold, n = 20000")
    test_plot_5 <- plot_box_function(param_list, filter_fun = function(comb) {
        with(comb, n_snps %in% 10L &&
            n %in% c(30000) &&
            gamma_mu_fs %in% c(0.07) &&
            gamma_mu_ms %in% c(0.1) &&
            rho_inside_os %in% c(0) &&
            rho_inside_fs %in% c(0.3) &&
            rho_inside_ms %in% c(0.3) &&
            beta_exp_to_out %in% c(0, 0.025, 0.05) &&
            pi_valid_os %in% c(1) &&
            pi_valid_fs %in% c(0.9))
    }, title = "10% invalid, InSIDE Unhold, n = 30000")
    test_plot_6 <- plot_box_function(param_list, filter_fun = function(comb) {
        with(comb, n_snps %in% 10L &&
            n %in% c(40000) &&
            gamma_mu_fs %in% c(0.07) &&
            gamma_mu_ms %in% c(0.1) &&
            rho_inside_os %in% c(0) &&
            rho_inside_fs %in% c(0.3) &&
            rho_inside_ms %in% c(0.3) &&
            beta_exp_to_out %in% c(0, 0.025, 0.05) &&
            pi_valid_os %in% c(1) &&
            pi_valid_fs %in% c(0.9))
    }, title = "10% invalid, InSIDE Unhold, n = 40000")

    test_plot_7 <- plot_box_function(param_list, filter_fun = function(comb) {
        with(comb, n_snps %in% 10L &&
            n %in% c(20000) &&
            gamma_mu_fs %in% c(0.07) &&
            gamma_mu_ms %in% c(0.1) &&
            rho_inside_os %in% c(0) &&
            rho_inside_fs %in% c(0) &&
            rho_inside_ms %in% c(0) &&
            beta_exp_to_out %in% c(0, 0.025, 0.05) &&
            pi_valid_os %in% c(1) &&
            pi_valid_fs %in% c(0.7))
    }, title = "30% invalid, InSIDE Hold, n = 20000")
    test_plot_8 <- plot_box_function(param_list, filter_fun = function(comb) {
        with(comb, n_snps %in% 10L &&
            n %in% c(30000) &&
            gamma_mu_fs %in% c(0.07) &&
            gamma_mu_ms %in% c(0.1) &&
            rho_inside_os %in% c(0) &&
            rho_inside_fs %in% c(0) &&
            rho_inside_ms %in% c(0) &&
            beta_exp_to_out %in% c(0, 0.025, 0.05) &&
            pi_valid_os %in% c(1) &&
            pi_valid_fs %in% c(0.7))
    }, title = "30% invalid, InSIDE Hold, n = 30000")
    test_plot_9 <- plot_box_function(param_list, filter_fun = function(comb) {
        with(comb, n_snps %in% 10L &&
            n %in% c(40000) &&
            gamma_mu_fs %in% c(0.07) &&
            gamma_mu_ms %in% c(0.1) &&
            rho_inside_os %in% c(0) &&
            rho_inside_fs %in% c(0) &&
            rho_inside_ms %in% c(0) &&
            beta_exp_to_out %in% c(0, 0.025, 0.05) &&
            pi_valid_os %in% c(1) &&
            pi_valid_fs %in% c(0.7))
    }, title = "30% invalid, InSIDE Hold, n = 40000")

    test_plot_10 <- plot_box_function(param_list, filter_fun = function(comb) {
        with(comb, n_snps %in% 10L &&
            n %in% c(20000) &&
            gamma_mu_fs %in% c(0.07) &&
            gamma_mu_ms %in% c(0.1) &&
            rho_inside_os %in% c(0.3) &&
            rho_inside_fs %in% c(0.3) &&
            rho_inside_ms %in% c(0.3) &&
            beta_exp_to_out %in% c(0, 0.025, 0.05) &&
            pi_valid_os %in% c(0.7) &&
            pi_valid_fs %in% c(0.7))
    }, title = "30% invalid, InSIDE Unhold, n = 20000")
    test_plot_11 <- plot_box_function(param_list, filter_fun = function(comb) {
        with(comb, n_snps %in% 10L &&
            n %in% c(30000) &&
            gamma_mu_fs %in% c(0.07) &&
            gamma_mu_ms %in% c(0.1) &&
            rho_inside_os %in% c(0) &&
            rho_inside_fs %in% c(0.3) &&
            rho_inside_ms %in% c(0.3) &&
            beta_exp_to_out %in% c(0, 0.025, 0.05) &&
            pi_valid_os %in% c(1) &&
            pi_valid_fs %in% c(0.7))
    }, title = "30% invalid, InSIDE Unhold, n = 30000")
    test_plot_12 <- plot_box_function(param_list, filter_fun = function(comb) {
        with(comb, n_snps %in% 10L &&
            n %in% c(40000) &&
            gamma_mu_fs %in% c(0.07) &&
            gamma_mu_ms %in% c(0.1) &&
            rho_inside_os %in% c(0) &&
            rho_inside_fs %in% c(0.3) &&
            rho_inside_ms %in% c(0.3) &&
            beta_exp_to_out %in% c(0, 0.025, 0.05) &&
            pi_valid_os %in% c(1) &&
            pi_valid_fs %in% c(0.7))
    }, title = "30% invalid, InSIDE Unhold, n = 40000")
    ## 样本量为 30000 部分


    # ---- 0) 依赖 ----
    pkgs <- c("ggplot2", "patchwork")
    to_install <- setdiff(pkgs, rownames(installed.packages()))
    if (length(to_install)) install.packages(to_install)
    library(ggplot2)
    library(patchwork)

    # ---- 1) 参数（可按需修改）----
    base_name <- "test_plot_" # 基础对象名前缀
    idx <- 1:12 # 有多少个就写多少个
    ncol_grid <- 3 # 每行放几个：15 个图通常 5 列 x 3 行
    per_w_in <- 5.8 # 单个小图的宽（英寸）
    per_h_in <- 5.8 # 单个小图的高（英寸）
    outfile <- "绘图文件夹/只有父母有多效性/SNPs为10且都有间接遗传效应的条形图.pdf"

    # ---- 2) 收集 ggplot 对象（从每个对象的 $plot 取出）----
    obj_names <- sprintf("%s%d", base_name, idx)
    objs <- mget(obj_names, ifnotfound = list(NULL), inherits = TRUE)

    plots <- lapply(objs, function(x) {
        if (is.null(x)) {
            return(NULL)
        }
        # 只接受真正的 ggplot 对象
        p <- tryCatch(x$plot, error = function(e) NULL)
        if (inherits(p, "ggplot")) p else NULL
    })

    # 丢掉缺失的
    plots <- Filter(Negate(is.null), plots)
    if (length(plots) == 0) stop("没有找到任何 ggplot 对象（检查 test_plot_i$plot 是否存在）。")

    # 统一边距，避免拼接后挤在一起（可选）
    plots <- lapply(plots, function(p) p + theme(plot.margin = margin(4, 4, 4, 4)))

    # ---- 3) 拼图（合并图例到底部）----
    # ---- 3) 拼图（合并图例 + 左上角 A/B/C... 标签）----
    # 先拼好
    combined <- wrap_plots(plots, ncol = ncol_grid, guides = "collect")

    # 给每个子图自动加标签 A, B, C, ...
    combined <- combined + plot_annotation(
        tag_levels = "A", # A, B, C...
        tag_prefix = "", # 不要括号
        tag_suffix = ""
    )

    # 统一样式：标签放左上角、加粗；图例在底部
    combined <- combined & theme(
        legend.position = "bottom",
        plot.tag = element_text(face = "bold", size = 12),
        plot.tag.position = c(0.01, 0.98) # 左上角（x, y），0~1 相对坐标
    )

    # ---- 4) 保存 PDF ----
    nrow_grid <- ceiling(length(plots) / ncol_grid)
    total_w <- ncol_grid * per_w_in
    total_h <- nrow_grid * per_h_in

    # 使用 cairo_pdf 以获得更好的字体/矢量输出（若报错，可去掉 device 参数）
    ggsave(
        filename = outfile,
        plot = combined,
        width = total_w,
        height = total_h,
        units = "in",
        dpi = 300,
        device = cairo_pdf
    )

    message(sprintf("已保存：%s (尺寸：%.1f x %.1f in)", outfile, total_w, total_h))

    # 没有间接遗传效应
    test_plot_13 <- plot_box_function(param_list, filter_fun = function(comb) {
        with(comb, n_snps %in% 10L &&
            n %in% c(20000) &&
            gamma_mu_fs %in% c(0) &&
            gamma_mu_ms %in% c(0) &&
            rho_inside_os %in% c(0) &&
            rho_inside_fs %in% c(0) &&
            rho_inside_ms %in% c(0) &&
            beta_exp_to_out %in% c(0, 0.025, 0.05) &&
            pi_valid_os %in% c(1) &&
            pi_valid_fs %in% c(0.9))
    }, title = "10% invalid, InSIDE Hold, n = 20000")
    test_plot_14 <- plot_box_function(param_list, filter_fun = function(comb) {
        with(comb, n_snps %in% 10L &&
            n %in% c(30000) &&
            gamma_mu_fs %in% c(0) &&
            gamma_mu_ms %in% c(0) &&
            rho_inside_os %in% c(0) &&
            rho_inside_fs %in% c(0) &&
            rho_inside_ms %in% c(0) &&
            beta_exp_to_out %in% c(0, 0.025, 0.05) &&
            pi_valid_os %in% c(1) &&
            pi_valid_fs %in% c(0.9))
    }, title = "10% invalid, InSIDE Hold, n = 30000")
    test_plot_15 <- plot_box_function(param_list, filter_fun = function(comb) {
        with(comb, n_snps %in% 10L &&
            n %in% c(40000) &&
            gamma_mu_fs %in% c(0) &&
            gamma_mu_ms %in% c(0) &&
            rho_inside_os %in% c(0) &&
            rho_inside_fs %in% c(0) &&
            rho_inside_ms %in% c(0) &&
            beta_exp_to_out %in% c(0, 0.025, 0.05) &&
            pi_valid_os %in% c(1) &&
            pi_valid_fs %in% c(0.9))
    }, title = "10% invalid, InSIDE Hold, n = 40000")

    test_plot_16 <- plot_box_function(param_list, filter_fun = function(comb) {
        with(comb, n_snps %in% 10L &&
            n %in% c(20000) &&
            gamma_mu_fs %in% c(0) &&
            gamma_mu_ms %in% c(0) &&
            rho_inside_os %in% c(0) &&
            rho_inside_fs %in% c(0.3) &&
            rho_inside_ms %in% c(0.3) &&
            beta_exp_to_out %in% c(0, 0.025, 0.05) &&
            pi_valid_os %in% c(1) &&
            pi_valid_fs %in% c(0.9))
    }, title = "10% invalid, InSIDE Unhold, n = 20000")
    test_plot_17 <- plot_box_function(param_list, filter_fun = function(comb) {
        with(comb, n_snps %in% 10L &&
            n %in% c(30000) &&
            gamma_mu_fs %in% c(0) &&
            gamma_mu_ms %in% c(0) &&
            rho_inside_os %in% c(0) &&
            rho_inside_fs %in% c(0.3) &&
            rho_inside_ms %in% c(0.3) &&
            beta_exp_to_out %in% c(0, 0.025, 0.05) &&
            pi_valid_os %in% c(1) &&
            pi_valid_fs %in% c(0.9))
    }, title = "10% invalid, InSIDE Unhold, n = 30000")
    test_plot_18 <- plot_box_function(param_list, filter_fun = function(comb) {
        with(comb, n_snps %in% 10L &&
            n %in% c(40000) &&
            gamma_mu_fs %in% c(0) &&
            gamma_mu_ms %in% c(0) &&
            rho_inside_os %in% c(0) &&
            rho_inside_fs %in% c(0.3) &&
            rho_inside_ms %in% c(0.3) &&
            beta_exp_to_out %in% c(0, 0.025, 0.05) &&
            pi_valid_os %in% c(1) &&
            pi_valid_fs %in% c(0.9))
    }, title = "10% invalid, InSIDE Unhold, n = 40000")

    test_plot_19 <- plot_box_function(param_list, filter_fun = function(comb) {
        with(comb, n_snps %in% 10L &&
            n %in% c(20000) &&
            gamma_mu_fs %in% c(0) &&
            gamma_mu_ms %in% c(0) &&
            rho_inside_os %in% c(0) &&
            rho_inside_fs %in% c(0) &&
            rho_inside_ms %in% c(0) &&
            beta_exp_to_out %in% c(0, 0.025, 0.05) &&
            pi_valid_os %in% c(1) &&
            pi_valid_fs %in% c(0.7))
    }, title = "30% invalid, InSIDE Hold, n = 20000")
    test_plot_20 <- plot_box_function(param_list, filter_fun = function(comb) {
        with(comb, n_snps %in% 10L &&
            n %in% c(30000) &&
            gamma_mu_fs %in% c(0) &&
            gamma_mu_ms %in% c(0) &&
            rho_inside_os %in% c(0) &&
            rho_inside_fs %in% c(0) &&
            rho_inside_ms %in% c(0) &&
            beta_exp_to_out %in% c(0, 0.025, 0.05) &&
            pi_valid_os %in% c(1) &&
            pi_valid_fs %in% c(0.7))
    }, title = "30% invalid, InSIDE Hold, n = 30000")
    test_plot_21 <- plot_box_function(param_list, filter_fun = function(comb) {
        with(comb, n_snps %in% 10L &&
            n %in% c(40000) &&
            gamma_mu_fs %in% c(0) &&
            gamma_mu_ms %in% c(0) &&
            rho_inside_os %in% c(0) &&
            rho_inside_fs %in% c(0) &&
            rho_inside_ms %in% c(0) &&
            beta_exp_to_out %in% c(0, 0.025, 0.05) &&
            pi_valid_os %in% c(1) &&
            pi_valid_fs %in% c(0.7))
    }, title = "30% invalid, InSIDE Hold, n = 40000")

    test_plot_22 <- plot_box_function(param_list, filter_fun = function(comb) {
        with(comb, n_snps %in% 10L &&
            n %in% c(20000) &&
            gamma_mu_fs %in% c(0) &&
            gamma_mu_ms %in% c(0) &&
            rho_inside_os %in% c(0) &&
            rho_inside_fs %in% c(0.3) &&
            rho_inside_ms %in% c(0.3) &&
            beta_exp_to_out %in% c(0, 0.025, 0.05) &&
            pi_valid_os %in% c(1) &&
            pi_valid_fs %in% c(0.7))
    }, title = "30% invalid, InSIDE Unhold, n = 20000")
    test_plot_23 <- plot_box_function(param_list, filter_fun = function(comb) {
        with(comb, n_snps %in% 10L &&
            n %in% c(30000) &&
            gamma_mu_fs %in% c(0) &&
            gamma_mu_ms %in% c(0) &&
            rho_inside_os %in% c(0) &&
            rho_inside_fs %in% c(0.3) &&
            rho_inside_ms %in% c(0.3) &&
            beta_exp_to_out %in% c(0, 0.025, 0.05) &&
            pi_valid_os %in% c(1) &&
            pi_valid_fs %in% c(0.7))
    }, title = "30% invalid, InSIDE Unhold, n = 30000")
    test_plot_24 <- plot_box_function(param_list, filter_fun = function(comb) {
        with(comb, n_snps %in% 10L &&
            n %in% c(40000) &&
            gamma_mu_fs %in% c(0) &&
            gamma_mu_ms %in% c(0) &&
            rho_inside_os %in% c(0) &&
            rho_inside_fs %in% c(0.3) &&
            rho_inside_ms %in% c(0.3) &&
            beta_exp_to_out %in% c(0, 0.025, 0.05) &&
            pi_valid_os %in% c(1) &&
            pi_valid_fs %in% c(0.7))
    }, title = "30% invalid, InSIDE Unhold, n = 40000")
    ## 样本量为 30000 部分


    # ---- 1) 参数（可按需修改）----
    base_name <- "test_plot_" # 基础对象名前缀
    idx <- 13:24 # 有多少个就写多少个
    ncol_grid <- 3 # 每行放几个：15 个图通常 5 列 x 3 行
    per_w_in <- 5.9 # 单个小图的宽（英寸）
    per_h_in <- 5.9 # 单个小图的高（英寸）
    outfile <- "绘图文件夹/只有父母有多效性/SNPs为10且都没有间接遗传效应的条形图.pdf"

    # ---- 2) 收集 ggplot 对象（从每个对象的 $plot 取出）----
    obj_names <- sprintf("%s%d", base_name, idx)
    objs <- mget(obj_names, ifnotfound = list(NULL), inherits = TRUE)

    plots <- lapply(objs, function(x) {
        if (is.null(x)) {
            return(NULL)
        }
        # 只接受真正的 ggplot 对象
        p <- tryCatch(x$plot, error = function(e) NULL)
        if (inherits(p, "ggplot")) p else NULL
    })

    # 丢掉缺失的
    plots <- Filter(Negate(is.null), plots)
    if (length(plots) == 0) stop("没有找到任何 ggplot 对象（检查 test_plot_i$plot 是否存在）。")

    # 统一边距，避免拼接后挤在一起（可选）
    plots <- lapply(plots, function(p) p + theme(plot.margin = margin(4, 4, 4, 4)))

    # ---- 3) 拼图（合并图例到底部）----
    # ---- 3) 拼图（合并图例 + 左上角 A/B/C... 标签）----
    # 先拼好
    combined <- wrap_plots(plots, ncol = ncol_grid, guides = "collect")

    # 给每个子图自动加标签 A, B, C, ...
    combined <- combined + plot_annotation(
        tag_levels = "A", # A, B, C...
        tag_prefix = "", # 不要括号
        tag_suffix = ""
    )

    # 统一样式：标签放左上角、加粗；图例在底部
    combined <- combined & theme(
        legend.position = "bottom",
        plot.tag = element_text(face = "bold", size = 12),
        plot.tag.position = c(0.01, 0.98) # 左上角（x, y），0~1 相对坐标
    )

    # ---- 4) 保存 PDF ----
    nrow_grid <- ceiling(length(plots) / ncol_grid)
    total_w <- ncol_grid * per_w_in
    total_h <- nrow_grid * per_h_in

    # 使用 cairo_pdf 以获得更好的字体/矢量输出（若报错，可去掉 device 参数）
    ggsave(
        filename = outfile,
        plot = combined,
        width = total_w,
        height = total_h,
        units = "in",
        dpi = 300,
        device = cairo_pdf
    )

    message(sprintf("已保存：%s (尺寸：%.1f x %.1f in)", outfile, total_w, total_h))


    # 20个SNPs有间接遗传效应
    test_plot_25 <- plot_box_function(param_list, filter_fun = function(comb) {
        with(comb, n_snps %in% 20L &&
            n %in% c(20000) &&
            gamma_mu_fs %in% c(0.05) &&
            gamma_mu_ms %in% c(0.07) &&
            rho_inside_os %in% c(0) &&
            rho_inside_fs %in% c(0) &&
            rho_inside_ms %in% c(0) &&
            beta_exp_to_out %in% c(0, 0.025, 0.05) &&
            pi_valid_os %in% c(1) &&
            pi_valid_fs %in% c(0.9))
    }, title = "10% invalid, InSIDE Hold, n = 20000")
    test_plot_26 <- plot_box_function(param_list, filter_fun = function(comb) {
        with(comb, n_snps %in% 20L &&
            n %in% c(30000) &&
            gamma_mu_fs %in% c(0.05) &&
            gamma_mu_ms %in% c(0.07) &&
            rho_inside_os %in% c(0) &&
            rho_inside_fs %in% c(0) &&
            rho_inside_ms %in% c(0) &&
            beta_exp_to_out %in% c(0, 0.025, 0.05) &&
            pi_valid_os %in% c(1) &&
            pi_valid_fs %in% c(0.9))
    }, title = "10% invalid, InSIDE Hold, n = 30000")
    test_plot_27 <- plot_box_function(param_list, filter_fun = function(comb) {
        with(comb, n_snps %in% 20L &&
            n %in% c(40000) &&
            gamma_mu_fs %in% c(0.05) &&
            gamma_mu_ms %in% c(0.07) &&
            rho_inside_os %in% c(0) &&
            rho_inside_fs %in% c(0) &&
            rho_inside_ms %in% c(0) &&
            beta_exp_to_out %in% c(0, 0.025, 0.05) &&
            pi_valid_os %in% c(1) &&
            pi_valid_fs %in% c(0.9))
    }, title = "10% invalid, InSIDE Hold, n = 40000")


    test_plot_28 <- plot_box_function(param_list, filter_fun = function(comb) {
        with(comb, n_snps %in% 20L &&
            n %in% c(20000) &&
            gamma_mu_fs %in% c(0.05) &&
            gamma_mu_ms %in% c(0.07) &&
            rho_inside_os %in% c(0) &&
            rho_inside_fs %in% c(0.3) &&
            rho_inside_ms %in% c(0.3) &&
            beta_exp_to_out %in% c(0, 0.025, 0.05) &&
            pi_valid_os %in% c(1) &&
            pi_valid_fs %in% c(0.9))
    }, title = "10% invalid, InSIDE Unhold, n = 20000")
    test_plot_29 <- plot_box_function(param_list, filter_fun = function(comb) {
        with(comb, n_snps %in% 20L &&
            n %in% c(30000) &&
            gamma_mu_fs %in% c(0.05) &&
            gamma_mu_ms %in% c(0.07) &&
            rho_inside_os %in% c(0) &&
            rho_inside_fs %in% c(0.3) &&
            rho_inside_ms %in% c(0.3) &&
            beta_exp_to_out %in% c(0, 0.025, 0.05) &&
            pi_valid_os %in% c(1) &&
            pi_valid_fs %in% c(0.9))
    }, title = "10% invalid, InSIDE Unhold, n = 30000")
    test_plot_30 <- plot_box_function(param_list, filter_fun = function(comb) {
        with(comb, n_snps %in% 20L &&
            n %in% c(40000) &&
            gamma_mu_fs %in% c(0.05) &&
            gamma_mu_ms %in% c(0.07) &&
            rho_inside_os %in% c(0) &&
            rho_inside_fs %in% c(0.3) &&
            rho_inside_ms %in% c(0.3) &&
            beta_exp_to_out %in% c(0, 0.025, 0.05) &&
            pi_valid_os %in% c(1) &&
            pi_valid_fs %in% c(0.9))
    }, title = "10% invalid, InSIDE Unhold, n = 40000")

    test_plot_31 <- plot_box_function(param_list, filter_fun = function(comb) {
        with(comb, n_snps %in% 20L &&
            n %in% c(20000) &&
            gamma_mu_fs %in% c(0.05) &&
            gamma_mu_ms %in% c(0.07) &&
            rho_inside_os %in% c(0) &&
            rho_inside_fs %in% c(0) &&
            rho_inside_ms %in% c(0) &&
            beta_exp_to_out %in% c(0, 0.025, 0.05) &&
            pi_valid_os %in% c(1) &&
            pi_valid_fs %in% c(0.7))
    }, title = "30% invalid, InSIDE Hold, n = 20000")
    test_plot_32 <- plot_box_function(param_list, filter_fun = function(comb) {
        with(comb, n_snps %in% 20L &&
            n %in% c(30000) &&
            gamma_mu_fs %in% c(0.05) &&
            gamma_mu_ms %in% c(0.07) &&
            rho_inside_os %in% c(0) &&
            rho_inside_fs %in% c(0) &&
            rho_inside_ms %in% c(0) &&
            beta_exp_to_out %in% c(0, 0.025, 0.05) &&
            pi_valid_os %in% c(1) &&
            pi_valid_fs %in% c(0.7))
    }, title = "30% invalid, InSIDE Hold, n = 30000")
    test_plot_33 <- plot_box_function(param_list, filter_fun = function(comb) {
        with(comb, n_snps %in% 20L &&
            n %in% c(40000) &&
            gamma_mu_fs %in% c(0.05) &&
            gamma_mu_ms %in% c(0.07) &&
            rho_inside_os %in% c(0) &&
            rho_inside_fs %in% c(0) &&
            rho_inside_ms %in% c(0) &&
            beta_exp_to_out %in% c(0, 0.025, 0.05) &&
            pi_valid_os %in% c(1) &&
            pi_valid_fs %in% c(0.7))
    }, title = "30% invalid, InSIDE Hold, n = 40000")

    test_plot_34 <- plot_box_function(param_list, filter_fun = function(comb) {
        with(comb, n_snps %in% 20L &&
            n %in% c(20000) &&
            gamma_mu_fs %in% c(0.05) &&
            gamma_mu_ms %in% c(0.07) &&
            rho_inside_os %in% c(0) &&
            rho_inside_fs %in% c(0.3) &&
            rho_inside_ms %in% c(0.3) &&
            beta_exp_to_out %in% c(0, 0.025, 0.05) &&
            pi_valid_os %in% c(1) &&
            pi_valid_fs %in% c(0.7))
    }, title = "30% invalid, InSIDE Unhold, n = 20000")
    test_plot_35 <- plot_box_function(param_list, filter_fun = function(comb) {
        with(comb, n_snps %in% 20L &&
            n %in% c(30000) &&
            gamma_mu_fs %in% c(0.05) &&
            gamma_mu_ms %in% c(0.07) &&
            rho_inside_os %in% c(0) &&
            rho_inside_fs %in% c(0.3) &&
            rho_inside_ms %in% c(0.3) &&
            beta_exp_to_out %in% c(0, 0.025, 0.05) &&
            pi_valid_os %in% c(1) &&
            pi_valid_fs %in% c(0.7))
    }, title = "30% invalid, InSIDE Unhold, n = 30000")
    test_plot_36 <- plot_box_function(param_list, filter_fun = function(comb) {
        with(comb, n_snps %in% 20L &&
            n %in% c(40000) &&
            gamma_mu_fs %in% c(0.05) &&
            gamma_mu_ms %in% c(0.07) &&
            rho_inside_os %in% c(0) &&
            rho_inside_fs %in% c(0.3) &&
            rho_inside_ms %in% c(0.3) &&
            beta_exp_to_out %in% c(0, 0.025, 0.05) &&
            pi_valid_os %in% c(1) &&
            pi_valid_fs %in% c(0.7))
    }, title = "30% invalid, InSIDE Unhold, n = 40000")


    # ---- 0) 依赖 ----
    pkgs <- c("ggplot2", "patchwork")
    to_install <- setdiff(pkgs, rownames(installed.packages()))
    if (length(to_install)) install.packages(to_install)
    library(ggplot2)
    library(patchwork)

    # ---- 1) 参数（可按需修改）----
    base_name <- "test_plot_" # 基础对象名前缀
    idx <- 25:36 # 有多少个就写多少个
    ncol_grid <- 3 # 每行放几个：15 个图通常 5 列 x 3 行
    per_w_in <- 5.8 # 单个小图的宽（英寸）
    per_h_in <- 5.8 # 单个小图的高（英寸）
    outfile <- "绘图文件夹/只有父母有多效性/SNPs为20且都有间接遗传效应的条形图.pdf"

    # ---- 2) 收集 ggplot 对象（从每个对象的 $plot 取出）----
    obj_names <- sprintf("%s%d", base_name, idx)
    objs <- mget(obj_names, ifnotfound = list(NULL), inherits = TRUE)

    plots <- lapply(objs, function(x) {
        if (is.null(x)) {
            return(NULL)
        }
        # 只接受真正的 ggplot 对象
        p <- tryCatch(x$plot, error = function(e) NULL)
        if (inherits(p, "ggplot")) p else NULL
    })

    # 丢掉缺失的
    plots <- Filter(Negate(is.null), plots)
    if (length(plots) == 0) stop("没有找到任何 ggplot 对象（检查 test_plot_i$plot 是否存在）。")

    # 统一边距，避免拼接后挤在一起（可选）
    plots <- lapply(plots, function(p) p + theme(plot.margin = margin(4, 4, 4, 4)))

    # ---- 3) 拼图（合并图例到底部）----
    # ---- 3) 拼图（合并图例 + 左上角 A/B/C... 标签）----
    # 先拼好
    combined <- wrap_plots(plots, ncol = ncol_grid, guides = "collect")

    # 给每个子图自动加标签 A, B, C, ...
    combined <- combined + plot_annotation(
        tag_levels = "A", # A, B, C...
        tag_prefix = "", # 不要括号
        tag_suffix = ""
    )

    # 统一样式：标签放左上角、加粗；图例在底部
    combined <- combined & theme(
        legend.position = "bottom",
        plot.tag = element_text(face = "bold", size = 12),
        plot.tag.position = c(0.01, 0.98) # 左上角（x, y），0~1 相对坐标
    )

    # ---- 4) 保存 PDF ----
    nrow_grid <- ceiling(length(plots) / ncol_grid)
    total_w <- ncol_grid * per_w_in
    total_h <- nrow_grid * per_h_in

    # 使用 cairo_pdf 以获得更好的字体/矢量输出（若报错，可去掉 device 参数）
    ggsave(
        filename = outfile,
        plot = combined,
        width = total_w,
        height = total_h,
        units = "in",
        dpi = 300,
        device = cairo_pdf
    )

    message(sprintf("已保存：%s (尺寸：%.1f x %.1f in)", outfile, total_w, total_h))


    # 20个SNPs没有间接遗传效应
    test_plot_37 <- plot_box_function(param_list, filter_fun = function(comb) {
        with(comb, n_snps %in% 20L &&
            n %in% c(20000) &&
            gamma_mu_fs %in% c(0) &&
            gamma_mu_ms %in% c(0) &&
            rho_inside_os %in% c(0) &&
            rho_inside_fs %in% c(0) &&
            rho_inside_ms %in% c(0) &&
            beta_exp_to_out %in% c(0, 0.025, 0.05) &&
            pi_valid_os %in% c(1) &&
            pi_valid_fs %in% c(0.9))
    }, title = "10% invalid, InSIDE Hold, n = 20000")
    test_plot_38 <- plot_box_function(param_list, filter_fun = function(comb) {
        with(comb, n_snps %in% 20L &&
            n %in% c(30000) &&
            gamma_mu_fs %in% c(0) &&
            gamma_mu_ms %in% c(0) &&
            rho_inside_os %in% c(0) &&
            rho_inside_fs %in% c(0) &&
            rho_inside_ms %in% c(0) &&
            beta_exp_to_out %in% c(0, 0.025, 0.05) &&
            pi_valid_os %in% c(1) &&
            pi_valid_fs %in% c(0.9))
    }, title = "10% invalid, InSIDE Hold, n = 30000")
    test_plot_39 <- plot_box_function(param_list, filter_fun = function(comb) {
        with(comb, n_snps %in% 20L &&
            n %in% c(40000) &&
            gamma_mu_fs %in% c(0) &&
            gamma_mu_ms %in% c(0) &&
            rho_inside_os %in% c(0) &&
            rho_inside_fs %in% c(0) &&
            rho_inside_ms %in% c(0) &&
            beta_exp_to_out %in% c(0, 0.025, 0.05) &&
            pi_valid_os %in% c(1) &&
            pi_valid_fs %in% c(0.9))
    }, title = "10% invalid, InSIDE Hold, n = 40000")

    test_plot_40 <- plot_box_function(param_list, filter_fun = function(comb) {
        with(comb, n_snps %in% 20L &&
            n %in% c(20000) &&
            gamma_mu_fs %in% c(0) &&
            gamma_mu_ms %in% c(0) &&
            rho_inside_os %in% c(0) &&
            rho_inside_fs %in% c(0.3) &&
            rho_inside_ms %in% c(0.3) &&
            beta_exp_to_out %in% c(0, 0.025, 0.05) &&
            pi_valid_os %in% c(1) &&
            pi_valid_fs %in% c(0.9))
    }, title = "10% invalid, InSIDE Unhold, n = 20000")
    test_plot_41 <- plot_box_function(param_list, filter_fun = function(comb) {
        with(comb, n_snps %in% 20L &&
            n %in% c(30000) &&
            gamma_mu_fs %in% c(0) &&
            gamma_mu_ms %in% c(0) &&
            rho_inside_os %in% c(0) &&
            rho_inside_fs %in% c(0.3) &&
            rho_inside_ms %in% c(0.3) &&
            beta_exp_to_out %in% c(0, 0.025, 0.05) &&
            pi_valid_os %in% c(1) &&
            pi_valid_fs %in% c(0.9))
    }, title = "10% invalid, InSIDE Unhold, n = 30000")
    test_plot_42 <- plot_box_function(param_list, filter_fun = function(comb) {
        with(comb, n_snps %in% 20L &&
            n %in% c(40000) &&
            gamma_mu_fs %in% c(0) &&
            gamma_mu_ms %in% c(0) &&
            rho_inside_os %in% c(0) &&
            rho_inside_fs %in% c(0.3) &&
            rho_inside_ms %in% c(0.3) &&
            beta_exp_to_out %in% c(0, 0.025, 0.05) &&
            pi_valid_os %in% c(1) &&
            pi_valid_fs %in% c(0.9))
    }, title = "10% invalid, InSIDE Unhold, n = 40000")

    test_plot_43 <- plot_box_function(param_list, filter_fun = function(comb) {
        with(comb, n_snps %in% 20L &&
            n %in% c(20000) &&
            gamma_mu_fs %in% c(0) &&
            gamma_mu_ms %in% c(0) &&
            rho_inside_os %in% c(0) &&
            rho_inside_fs %in% c(0) &&
            rho_inside_ms %in% c(0) &&
            beta_exp_to_out %in% c(0, 0.025, 0.05) &&
            pi_valid_os %in% c(1) &&
            pi_valid_fs %in% c(0.7))
    }, title = "30% invalid, InSIDE Hold, n = 20000")
    test_plot_44 <- plot_box_function(param_list, filter_fun = function(comb) {
        with(comb, n_snps %in% 20L &&
            n %in% c(30000) &&
            gamma_mu_fs %in% c(0) &&
            gamma_mu_ms %in% c(0) &&
            rho_inside_os %in% c(0) &&
            rho_inside_fs %in% c(0) &&
            rho_inside_ms %in% c(0) &&
            beta_exp_to_out %in% c(0, 0.025, 0.05) &&
            pi_valid_os %in% c(1) &&
            pi_valid_fs %in% c(0.7))
    }, title = "30% invalid, InSIDE Hold, n = 30000")
    test_plot_45 <- plot_box_function(param_list, filter_fun = function(comb) {
        with(comb, n_snps %in% 20L &&
            n %in% c(40000) &&
            gamma_mu_fs %in% c(0) &&
            gamma_mu_ms %in% c(0) &&
            rho_inside_os %in% c(0) &&
            rho_inside_fs %in% c(0) &&
            rho_inside_ms %in% c(0) &&
            beta_exp_to_out %in% c(0, 0.025, 0.05) &&
            pi_valid_os %in% c(1) &&
            pi_valid_fs %in% c(0.7))
    }, title = "30% invalid, InSIDE Hold, n = 40000")

    test_plot_46 <- plot_box_function(param_list, filter_fun = function(comb) {
        with(comb, n_snps %in% 20L &&
            n %in% c(20000) &&
            gamma_mu_fs %in% c(0) &&
            gamma_mu_ms %in% c(0) &&
            rho_inside_os %in% c(0) &&
            rho_inside_fs %in% c(0.3) &&
            rho_inside_ms %in% c(0.3) &&
            beta_exp_to_out %in% c(0, 0.025, 0.05) &&
            pi_valid_os %in% c(1) &&
            pi_valid_fs %in% c(0.7))
    }, title = "30% invalid, InSIDE Unhold, n = 20000")
    test_plot_47 <- plot_box_function(param_list, filter_fun = function(comb) {
        with(comb, n_snps %in% 20L &&
            n %in% c(30000) &&
            gamma_mu_fs %in% c(0) &&
            gamma_mu_ms %in% c(0) &&
            rho_inside_os %in% c(0) &&
            rho_inside_fs %in% c(0.3) &&
            rho_inside_ms %in% c(0.3) &&
            beta_exp_to_out %in% c(0, 0.025, 0.05) &&
            pi_valid_os %in% c(1) &&
            pi_valid_fs %in% c(0.7))
    }, title = "30% invalid, InSIDE Unhold, n = 30000")
    test_plot_48 <- plot_box_function(param_list, filter_fun = function(comb) {
        with(comb, n_snps %in% 20L &&
            n %in% c(40000) &&
            gamma_mu_fs %in% c(0) &&
            gamma_mu_ms %in% c(0) &&
            rho_inside_os %in% c(0) &&
            rho_inside_fs %in% c(0.3) &&
            rho_inside_ms %in% c(0.3) &&
            beta_exp_to_out %in% c(0, 0.025, 0.05) &&
            pi_valid_os %in% c(1) &&
            pi_valid_fs %in% c(0.7))
    }, title = "30% invalid, InSIDE Unhold, n = 40000")
    ## 样本量为 30000 部分


    # ---- 0) 依赖 ----
    pkgs <- c("ggplot2", "patchwork")
    to_install <- setdiff(pkgs, rownames(installed.packages()))
    if (length(to_install)) install.packages(to_install)
    library(ggplot2)
    library(patchwork)

    # ---- 1) 参数（可按需修改）----
    base_name <- "test_plot_" # 基础对象名前缀
    idx <- 37:48 # 有多少个就写多少个
    ncol_grid <- 3 # 每行放几个：15 个图通常 5 列 x 3 行
    per_w_in <- 5.8 # 单个小图的宽（英寸）
    per_h_in <- 5.8 # 单个小图的高（英寸）
    outfile <- "绘图文件夹/只有父母有多效性/SNPs为20且都没有间接遗传效应的条形图.pdf"

    # ---- 2) 收集 ggplot 对象（从每个对象的 $plot 取出）----
    obj_names <- sprintf("%s%d", base_name, idx)
    objs <- mget(obj_names, ifnotfound = list(NULL), inherits = TRUE)

    plots <- lapply(objs, function(x) {
        if (is.null(x)) {
            return(NULL)
        }
        # 只接受真正的 ggplot 对象
        p <- tryCatch(x$plot, error = function(e) NULL)
        if (inherits(p, "ggplot")) p else NULL
    })

    # 丢掉缺失的
    plots <- Filter(Negate(is.null), plots)
    if (length(plots) == 0) stop("没有找到任何 ggplot 对象（检查 test_plot_i$plot 是否存在）。")

    # 统一边距，避免拼接后挤在一起（可选）
    plots <- lapply(plots, function(p) p + theme(plot.margin = margin(4, 4, 4, 4)))

    # ---- 3) 拼图（合并图例到底部）----
    # ---- 3) 拼图（合并图例 + 左上角 A/B/C... 标签）----
    # 先拼好
    combined <- wrap_plots(plots, ncol = ncol_grid, guides = "collect")

    # 给每个子图自动加标签 A, B, C, ...
    combined <- combined + plot_annotation(
        tag_levels = "A", # A, B, C...
        tag_prefix = "", # 不要括号
        tag_suffix = ""
    )

    # 统一样式：标签放左上角、加粗；图例在底部
    combined <- combined & theme(
        legend.position = "bottom",
        plot.tag = element_text(face = "bold", size = 12),
        plot.tag.position = c(0.01, 0.98) # 左上角（x, y），0~1 相对坐标
    )

    # ---- 4) 保存 PDF ----
    nrow_grid <- ceiling(length(plots) / ncol_grid)
    total_w <- ncol_grid * per_w_in
    total_h <- nrow_grid * per_h_in

    # 使用 cairo_pdf 以获得更好的字体/矢量输出（若报错，可去掉 device 参数）
    ggsave(
        filename = outfile,
        plot = combined,
        width = total_w,
        height = total_h,
        units = "in",
        dpi = 300,
        device = cairo_pdf
    )

    message(sprintf("已保存：%s (尺寸：%.1f x %.1f in)", outfile, total_w, total_h))
}

