# ==== 1) 计算拒绝率曲线：每个真值 × 每个方法 ====
compute_rejection_curve <- function(
  sim_list, # list，长度=不同真值的场景数；每个元素是 data.frame（含各方法的 p 值列）
  alpha = 0.05,
  true_values = c(-0.5, -0.25, 0, 0.25, 0.5), # 可选：数值向量，长度=length(sim_list)；不传则自动尝试从数据里猜
  scenario_labels = c(-0.5, -0.25, 0, 0.25, 0.5) # 可选：字符向量用于 x 轴刻度标签（不传则用 true_values 或 1..K）
) {
  stopifnot(is.list(sim_list), length(sim_list) > 0)

  # 尝试从每个场景里猜测真值（若没显式提供）
  if (is.null(true_values)) {
    guess_one_true <- function(df) {
      cand <- intersect(
        tolower(names(df)),
        c(
          "theta_true", "true_theta", "alpha_true", "true_alpha",
          "true", "truevalue", "true_value", "beta_true", "effect_true"
        )
      )
      if (length(cand)) {
        v <- df[[cand[1]]]
        if (is.numeric(v) && length(unique(na.omit(v))) == 1) {
          return(as.numeric(v[1]))
        }
      }
      NA_real_
    }

    tv <- vapply(sim_list, function(d) guess_one_true(d), numeric(1))
    if (all(is.na(tv))) tv <- seq_along(sim_list) # 退而求其次：1..K
    true_values <- tv
  }

  # 若未给 labels，用 true_values（或 1..K）
  if (is.null(scenario_labels)) {
    scenario_labels <- if (is.numeric(true_values)) format(true_values) else as.character(true_values)
  }

  # 识别 p 值列：支持 *_pvalue / *_p_value / *.p.value / *_pval / 末尾 _p
  is_pval_col <- function(nm) {
    nm_l <- tolower(nm)
    grepl("(p_value|pvalue|p\\.value|pval|[^a-z0-9]p)$", nm_l, perl = TRUE) ||
      grepl("(_|\\.)p(value|val)?$", nm_l, perl = TRUE)
  }

  # 从 p 值列名中提取方法名（去掉后缀）
  col_to_method <- function(nm) {
    nm2 <- gsub("\\.", "_", tolower(nm))
    nm2 <- sub("(_)?(two_sided|two-sided|twosided)$", "", nm2)
    nm2 <- sub("(_)?(p_value|pvalue|pval|p)$", "", nm2)
    # 如果像 "ivw_theta_pvalue" 这种，再剥掉中间的 _theta
    nm2 <- sub("(_)?(theta|beta|alpha)$", "", nm2)
    # 用原名的前缀（保持大小写更友好）
    prefix <- sub("(_)?(p_value|pvalue|pval|p)$", "", nm, ignore.case = TRUE)
    prefix <- sub("(_)?(theta|beta|alpha)$", "", prefix, ignore.case = TRUE)
    sub("(_|\\.)+$", "", prefix)
  }

  out <- list()
  for (i in seq_along(sim_list)) {
    df <- sim_list[[i]]
    if (!is.data.frame(df)) next
    cols <- names(df)
    pcols <- cols[vapply(cols, is_pval_col, logical(1))]
    if (!length(pcols)) next

    tmp <- lapply(pcols, function(pc) {
      p <- df[[pc]]
      p <- p[!is.na(p)]
      n <- length(p)
      k <- sum(p < alpha)
      if (n == 0) {
        c(rate = NA_real_, n = 0, k = 0, lo = NA_real_, hi = NA_real_)
      } else {
        # Wilson/近似：用 prop.test 给 CI
        ci <- suppressWarnings(prop.test(k, n)$conf.int)
        c(rate = k / n, n = n, k = k, lo = ci[1], hi = ci[2])
      }
    })
    tmp <- as.data.frame(do.call(rbind, tmp))
    tmp$Method <- vapply(pcols, col_to_method, character(1))
    tmp$scenario_index <- i
    tmp$true_value <- true_values[i]
    tmp$scenario_label <- scenario_labels[i]
    out[[i]] <- tmp
  }

  result <- do.call(rbind, out)
  rownames(result) <- NULL
  result
}

plot_rejection_curve <- function(
  rejection_df,
  title = "Rejection Rate vs True Effect",
  method_names = NULL, # 具名向量：raw->label，如 c(a="MRcML-family-MA", b="MRcML-family-MA-DP", ...)
  colors = NULL, # 兼容保留（未使用；颜色由组决定：Blue/Pink）
  alpha_line = 0.05,
  show_legend = TRUE, # 控制“方法(形状+线型)”图例是否显示；颜色/填充图例始终关闭
  blue_methods = c("b"), # 指定哪些方法为蓝色（可用 raw 码或最终标签名）
  blue_base = "#4989aa",
  pink_base = "#da778d",
  point_size = 3.2, # 散点大小
  point_stroke = 0.6, # 散点描边宽度（>0 避免空心形状不可见）
  legend_title = "方法", # 合并图例标题（shape+linetype）
  linetype_vals = NULL, # 可自定义线型映射（名字=最终标签）
  shape_vals = NULL, # 可自定义点形映射（名字=最终标签；优先实心/可填充）
  line_alpha = 0.80, # 线条不透明度（越小越透明）
  point_alpha = 0.85, # 散点不透明度
  ribbon_alpha = 0.15 # 置信带透明度
) {
  stopifnot(is.data.frame(rejection_df))
  if (!requireNamespace("ggplot2", quietly = TRUE)) stop("请先安装 ggplot2")
  library(ggplot2)

  df <- rejection_df
  df <- df[!is.na(df$rate), , drop = FALSE]
  if (!nrow(df)) stop("没有可画的数据（rate 全 NA）")

  # —— 1) 原始方法码集合 ——
  methods_raw <- sort(unique(df$Method), method = "radix")

  # —— 2) raw -> label（最终图例标签）——
  if (is.null(method_names)) {
    method_labels <- stats::setNames(methods_raw, methods_raw)
    method_levels <- unname(method_labels)
  } else {
    method_labels <- method_names
    # 补齐缺失映射
    missing_raw <- setdiff(methods_raw, names(method_labels))
    if (length(missing_raw)) for (m in missing_raw) method_labels[m] <- m
    method_levels <- unname(method_labels[intersect(names(method_labels), methods_raw)])
    extras <- setdiff(unname(method_labels[methods_raw]), method_levels)
    method_levels <- c(method_levels, extras)
  }

  # 标签列与顺序
  df$Method_Label <- factor(unname(method_labels[df$Method]), levels = method_levels)

  # —— 3) 组配色（自定义蓝色方法；其余粉色）——
  if (is.null(blue_methods)) {
    blue_set <- method_levels[seq_len(min(2, length(method_levels)))]
  } else {
    blue_methods <- unique(as.character(blue_methods))
    raw_to_label <- stats::setNames(unname(method_labels[names(method_labels)]), names(method_labels))
    from_raw <- unname(raw_to_label[intersect(blue_methods, names(raw_to_label))])
    from_label <- intersect(blue_methods, method_levels)
    blue_set <- unique(c(from_raw, from_label))
    not_found <- setdiff(blue_methods, c(names(raw_to_label), method_levels))
    if (length(not_found)) message("未匹配到的方法（已忽略）: ", paste(not_found, collapse = ", "))
    if (!length(blue_set)) blue_set <- character(0)
  }
  df$Group <- ifelse(as.character(df$Method_Label) %in% blue_set, "Blue", "Pink")
  df$Group <- factor(df$Group, levels = c("Blue", "Pink"))

  # —— 4) 线型与点形（方法维度）——
  if (is.null(linetype_vals)) {
    lt_pool <- c("solid", "dashed", "dotted", "dotdash", "longdash", "twodash")
    linetype_vals <- rep(lt_pool, length.out = length(method_levels))
    names(linetype_vals) <- method_levels
  } else {
    stopifnot(length(linetype_vals) >= length(method_levels))
    if (is.null(names(linetype_vals))) names(linetype_vals) <- method_levels
    linetype_vals <- linetype_vals[method_levels]
  }

  if (is.null(shape_vals)) {
    # 优先实心/可填充，避免空心+stroke=0 导致不可见
    filled_first <- c(16, 17, 15, 18, 19, 21, 22, 23, 24, 25)
    extras <- c(3, 4, 0, 1, 2, 7, 8, 9, 10, 11, 12, 13, 14)
    base <- c(filled_first, extras)
    shape_vals <- if (length(base) < length(method_levels)) {
      rep(base, length.out = length(method_levels))
    } else {
      base[seq_along(method_levels)]
    }
    names(shape_vals) <- method_levels
  } else {
    stopifnot(length(shape_vals) >= length(method_levels))
    if (is.null(names(shape_vals))) names(shape_vals) <- method_levels
    shape_vals <- shape_vals[method_levels]
  }

  if (point_stroke <= 0 && any(shape_vals %in% c(0, 1, 2, 3, 4, 7, 8, 9, 10, 11, 12, 13, 14))) {
    message("提示：存在空心/线条型点形且 stroke=0，可能导致点不可见。建议将 point_stroke 设为 > 0。")
  }

  # —— 5) x 轴设定 ——（按 true_value 或 scenario_label）
  use_true <- ("true_value" %in% names(df)) && is.numeric(df$true_value)
  if (use_true) {
    x_aes <- aes(x = true_value, y = rate)
    x_scale <- scale_x_continuous(breaks = sort(unique(df$true_value)))
    x_lab <- "True Effect"
  } else {
    df$scenario_label <- factor(df$scenario_label, levels = unique(df$scenario_label))
    x_aes <- aes(x = scenario_label, y = rate)
    x_scale <- scale_x_discrete(drop = FALSE)
    x_lab <- "Scenario"
  }

  # —— 6) 作图 ——（形状+线型区分方法；颜色区分组；颜色图例关闭）
  p <- ggplot(df, x_aes) +
    geom_ribbon(
      aes(
        ymin = pmax(0, lo), ymax = pmin(1, hi),
        fill = Group, group = Method_Label
      ),
      alpha = ribbon_alpha, color = NA, show.legend = FALSE
    ) +
    geom_line(aes(color = Group, linetype = Method_Label, group = Method_Label),
      linewidth = 0.7, alpha = line_alpha, show.legend = TRUE
    ) +
    geom_point(aes(color = Group, fill = Group, shape = Method_Label),
      size = point_size, stroke = point_stroke,
      alpha = point_alpha, show.legend = TRUE
    ) +
    x_scale +
    scale_y_continuous(
      limits = c(0, 1), breaks = seq(0, 1, by = 0.1),
      expand = expansion(mult = c(0.02, 0.05))
    ) +
    scale_color_manual(values = c(Blue = blue_base, Pink = pink_base), guide = "none") +
    scale_fill_manual(values = c(Blue = blue_base, Pink = pink_base), guide = "none") +
    scale_linetype_manual(values = linetype_vals, drop = FALSE, name = legend_title) +
    scale_shape_manual(values = shape_vals, drop = FALSE, name = legend_title) +
    labs(title = title, x = x_lab, y = "Rejection rate (p < 0.05)") +
    theme_classic(base_size = 12) +
    theme(
      legend.position = if (show_legend) "bottom" else "none",
      legend.title = element_text(size = 10, face = "bold"),
      legend.text = element_text(size = 9),
      plot.title = element_text(size = 14, face = "bold", hjust = 0.5),
      axis.title.x = element_text(margin = margin(t = 6)),
      axis.title.y = element_text(margin = margin(r = 6))
    ) +
    guides(
      color = "none", fill = "none",
      # 同名图例会自动合并；图例里 alpha=1 以保证清晰
      linetype = guide_legend(
        order = 1, title = legend_title,
        override.aes = list(color = "black", alpha = 1)
      ),
      shape = guide_legend(
        order = 1, title = legend_title,
        override.aes = list(
          color = "black", fill = "black",
          size = max(2.8, point_size), alpha = 1
        )
      )
    )

  if (!is.null(alpha_line) && is.finite(alpha_line)) {
    p <- p + geom_hline(yintercept = alpha_line, linetype = "dashed")
  }

  print(p)
  invisible(list(
    plot = p,
    data = df,
    method_levels = method_levels,
    blue_set = blue_set,
    linetypes = linetype_vals,
    shapes = shape_vals,
    group_palette = c(Blue = blue_base, Pink = pink_base)
  ))
}

plot_rejection_curve_clean <- function(
  rejection_df,
  title = "Rejection Rate vs True Effect",
  method_names = NULL, # 映射表
  # --- 核心优化参数 ---
  highlight_method = NULL, # 【关键】填入您想高亮的方法名(Label)
  blue_methods = c("b"), # 哪些方法属于蓝色组
  # --- 颜色加深 ---
  blue_base = "#005AB5", # 深蓝
  pink_base = "#DC143C", # 深红
  # --- 视觉层级控制 ---
  size_hero = 1.2, # 高亮方法的线宽
  size_other = 0.6, # 其他方法的线宽
  alpha_hero = 1.0, # 高亮方法的不透明度
  alpha_other = 0.7, # 其他方法的不透明度
  alpha_line = 0.05,
  show_legend = TRUE,
  point_size = 3.0,
  point_stroke = 0.8,
  legend_title = "Methods"
) {
  stopifnot(is.data.frame(rejection_df))
  if (!requireNamespace("ggplot2", quietly = TRUE)) stop("请先安装 ggplot2")
  library(ggplot2)
  library(dplyr)

  df <- rejection_df
  df <- df[!is.na(df$rate), , drop = FALSE]
  if (!nrow(df)) stop("没有数据")

  # —— 1) 处理方法名称映射 ——
  methods_raw <- sort(unique(df$Method))
  if (is.null(method_names)) {
    method_labels <- stats::setNames(methods_raw, methods_raw)
  } else {
    method_labels <- method_names
    missing <- setdiff(methods_raw, names(method_labels))
    if (length(missing) > 0) method_labels[missing] <- missing
  }

  # 创建 Label 列
  df$Method_Label <- factor(unname(method_labels[df$Method]),
    levels = unique(unname(method_labels))
  )
  method_levels <- levels(df$Method_Label)

  # —— 2) 设定分组 (Blue vs Pink) ——
  if (is.null(blue_methods)) {
    blue_set <- method_levels[1]
  } else {
    raw_candidates <- names(method_labels)[names(method_labels) %in% blue_methods]
    label_candidates <- method_levels[method_levels %in% blue_methods]
    mapped_raw <- unname(method_labels[raw_candidates])
    blue_set <- unique(c(mapped_raw, label_candidates))
  }

  df$Group <- ifelse(as.character(df$Method_Label) %in% blue_set, "Blue", "Pink")
  df$Group <- factor(df$Group, levels = c("Blue", "Pink"))

  # —— 3) 设定“主角” (Highlight Logic) ——
  if (is.null(highlight_method)) highlight_method <- method_levels[1]
  df$Is_Hero <- df$Method_Label == highlight_method
  df <- df %>% arrange(Is_Hero) # 主角最后画

  # —— 4) 设定外观 (线型、粗细、透明度、形状) ——
  n_methods <- length(method_levels)

  # 线型：主角 Solid，其他人虚线
  lt_pool <- c("longdash", "dashed", "dotted", "dotdash", "twodash", "F1")
  my_linetypes <- rep(lt_pool, length.out = n_methods)
  names(my_linetypes) <- method_levels
  my_linetypes[highlight_method] <- "solid"

  # 粗细
  my_sizes <- setNames(rep(size_other, n_methods), method_levels)
  my_sizes[highlight_method] <- size_hero

  # 透明度
  my_alphas <- setNames(rep(alpha_other, n_methods), method_levels)
  my_alphas[highlight_method] <- alpha_hero

  # 形状：主角实心点(19)，其他人空心
  sp_pool <- c(1, 2, 0, 5, 6, 3, 4)
  my_shapes <- rep(sp_pool, length.out = n_methods)
  names(my_shapes) <- method_levels
  my_shapes[highlight_method] <- 19

  # —— 5) x 轴设定 ——
  use_true <- ("true_value" %in% names(df)) && is.numeric(df$true_value)
  if (use_true) {
    x_aes <- aes(x = true_value, y = rate)
    x_scale <- scale_x_continuous(breaks = sort(unique(df$true_value)))
    x_lab <- "True Effect"
  } else {
    x_aes <- aes(x = scenario_label, y = rate)
    x_scale <- scale_x_discrete(drop = FALSE)
    x_lab <- "Scenario"
  }

  # —— 6) 作图 (无 Ribbon) ——
  p <- ggplot(df, x_aes) +

    # 线条
    geom_line(aes(
      color = Group, linetype = Method_Label,
      linewidth = Method_Label, alpha = Method_Label, group = Method_Label
    )) +

    # 点
    geom_point(aes(color = Group, shape = Method_Label, alpha = Method_Label),
      size = point_size, stroke = point_stroke
    ) +
    x_scale +
    scale_y_continuous(
      limits = c(0, 1), breaks = seq(0, 1, by = 0.1),
      expand = expansion(mult = c(0.02, 0.05))
    ) +

    # 颜色映射
    scale_color_manual(values = c(Blue = blue_base, Pink = pink_base), guide = "none") +

    # 其他映射
    scale_linetype_manual(values = my_linetypes, name = legend_title) +
    scale_shape_manual(values = my_shapes, name = legend_title) +
    scale_linewidth_manual(values = my_sizes, name = legend_title) +
    scale_alpha_manual(values = my_alphas, name = legend_title) +
    labs(title = title, x = x_lab, y = "Rejection rate (p < 0.05)") +
    theme_classic(base_size = 12) +
    theme(
      legend.position = if (show_legend) "right" else "none",
      legend.title = element_text(size = 10, face = "bold"),
      legend.text = element_text(size = 9),
      plot.title = element_text(size = 14, face = "bold", hjust = 0.5)
    ) +
    geom_hline(yintercept = alpha_line, linetype = "dashed", color = "black", alpha = 0.5)

  print(p)
}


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
  assortative_mating_strength = 0,
  p = 1, q = 1 / 3,
  # =================== InSIDE 统一控制（相关系数法） ===================
  # 子代 α 与 子代 γ 的相关
  rho_inside_os = 0.3,
  pi_valid_os = 0.7,
  alpha_os_mu = 0.2,
  alpha_os_sd = 0.01,
  # 父 α 与 父 γ 的相关
  rho_inside_fs = 0.3,
  pi_valid_fs = 0.7,
  alpha_fs_mu = 0.2,
  alpha_fs_sd = 0.01,
  # 母 α 与 母 γ 的相关
  rho_inside_ms = 0.3,
  pi_valid_ms = 0.7,
  alpha_ms_mu = 0.2,
  alpha_ms_sd = 0.01
)
# c(-0.1, -0.05, 0, 0.05, 0.1)
varying_params_zero <- list(
  n = c(10000),
  beta_exp_to_out = c(0),
  gamma_mu_fs = c(0),
  gamma_mu_ms = c(0),
  pi_valid_ms = c(0.5),
  pi_valid_fs = c(0.5),
  pi_valid_os = c(0.5)
)
varying_params_zero <- list(
  n = c(10000),
  beta_exp_to_out = c(0),
  gamma_mu_fs = c(0.07),
  gamma_mu_ms = c(0.1),
  pi_valid_ms = c(0.5),
  pi_valid_fs = c(0.5),
  pi_valid_os = c(0.5)
)
constraints_valid <- list(
  index_constraints = list(
    list(params = c("pi_valid_fs", "pi_valid_ms", "pi_valid_os"), condition = "same_index"),
    list(params = c("gamma_mu_fs", "gamma_mu_ms"), condition = "same_index")
  )
)

param_zero <- create_param_combinations_v2(
  base_params_10,
  varying_params_zero,
  constraints = constraints_valid
)


set_triplet_preload(
  sim_function_name = "triplet_family_simulation_once_robust_q",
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
test <- summarize_sim_rds(hashes)


# ==== 3) 一把梭：从 test 直接出图 ====
# 假设 test 是 5 个场景的 list，每个 data.frame 里有各方法的 p 值列（如 a_pvalue, ivw_pvalue, ...）
rej <- compute_rejection_curve(test,
  alpha = 0.05,
  # 如果你知道 5 个真值，直接给（示例）：
  true_values = c(-0.1, -0.05, 0, 0.05, 0.1),
  scenario_labels = c(-0.1, -0.05, 0, 0.05, 0.1)
)

method_names_1 <- c(
  "a" = "q = 1",
  "b" = "q = 1/2",
  "c" = "q = 1/3",
  "d" = "q = 1/4",
  "e" = "q = 1/5"
)

plot_1 <- plot_rejection_curve(
  rej,
  title = "30% invalid,  30% IGEs",
  method_names = method_names_1, # ← 和你的云雨图一致
  colors = method_colors, # ← 和你的云雨图一致
  alpha_line = 0.05,
  show_legend = TRUE,
  blue_methods = c("c"),
  point_size = 3, # 散点大小
  point_stroke = 0.3,
  line_alpha = 0.70,
  point_alpha = 0.75,
  ribbon_alpha = 0, legend_title = "Methods"
)

plot_rejection_curve_clean(
  rejection_df = rej,
  highlight_method = "q = 1/3", # 主角
  blue_methods = c("q = 1/3"), # 蓝色组
  blue_base = "#4989aa",
  pink_base = "#da778d",
  method_names = method_names_1,
  title = "plot_title"
)


plot_2_data_index <- filter_param_combinations(
  combs = param_zero,
  filter_fun = function(comb) {
    with(comb, n_snps %in% 10L &&
      n %in% c(20000) &&
      pi_valid_fs %in% c(0.5) &&
      beta_exp_to_out %in% c(-0.1, -0.05, 0, 0.05, 0.1))
  }
)
set_triplet_preload(
  sim_function_name = "triplet_family_simulation_once_robust_q",
  preload_scripts = c("统计模拟/MR 模拟（单次）.R"),
  rep_index_arg = NULL # 如果你的单次函数需要知道“第几次”，否则可留空
)
hashes <- run_parallel_simulations_v2(
  param_list = plot_2_data_index,
  n_replications = 1000,
  output_dir = "../simulation_f_2",
  mini_batch_size = 1000, # 极小批次
  max_cores_per_batch = 11, # 单核心更安全
  save_frequency = 3, # 频繁保存
  memory_limit_mb = 16000 # 严格内存限制
)
test <- summarize_sim_rds(hashes)

rejection_df2 <- compute_rejection_curve(test[1:5],
  alpha = 0.05,
  # 如果你知道 5 个真值，直接给（示例）：
  true_values = c(-0.05, -0.025, 0, 0.025, 0.05),
  scenario_labels = c(-0.05, -0.025, 0, 0.025, 0.05)
)
plot_2 <- plot_rejection_curve(
  rej,
  title = "50% invalid, InSIDE Unhold, n = 20000",
  method_names = method_names_1, # ← 和你的云雨图一致
  colors = method_colors, # ← 和你的云雨图一致
  alpha_line = 0.05,
  show_legend = TRUE,
  blue_methods = c("c"),
  point_size = 3, # 散点大小
  point_stroke = 0.3,
  line_alpha = 0.70,
  point_alpha = 0.75,
  ribbon_alpha = 0, legend_title = "Methods"
)

# ---- 依赖 ----
library(ggplot2)
library(patchwork)

# 小工具：兼容你函数返回的 list(plot=..., data=...) 或直接是 ggplot
.get_plot <- function(x) if (inherits(x, "ggplot")) x else x$plot

p1 <- .get_plot(plot_1)
p2 <- .get_plot(plot_2)

# 去掉 fill 的重复图例，只保留 color 的 Method 图例
p1 <- p1 + guides(fill = "none")
p2 <- p2 + guides(fill = "none")

# 竖向拼接 & 收集合并图例；左上角自动加 A、B 标签
combined_plot <-
  (p1 +
    guides(fill = "none") +
    theme(legend.position = "bottom")) /
    (p2 +
      guides(fill = "none") +
      theme(legend.position = "bottom")) +
    plot_layout(ncol = 1, guides = "collect") +
    plot_annotation(tag_levels = "A") &
    theme(legend.position = "bottom")

# 预览
print(combined_plot)

# 保存为 PDF（尺寸可按需改）
ggsave(
  filename = "rejection_two_panels_q.pdf",
  plot = combined_plot,
  width = 210, # A4 宽
  height = 260, # 稍短于 A4 高，留白更好排版
  units = "mm",
  device = "pdf" # 如果有 Cairo，可用 device = cairo_pdf 更好嵌字
)
