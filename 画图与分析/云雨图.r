plot_estimates_violin_boxplot <- function(
  detailed_results,
  title,
  cloud_side = c("right", "left", "both", "none"),
  cloud_width_right = 0.40,
  cloud_width_left = 0.25,
  density_adjust = 1.0,
  density_n = 512,
  jitter_offset = -0.25,
  box_width = 0.15,
  fix_aspect = FALSE,
  aspect_ratio = 1,
  data_format = c("auto", "wide", "long", "nested"),
  target_param = "theta",
  method_col = NULL, estimate_col = NULL, param_col = NULL,
  type_col = NULL, type_point_values = c("point", "est", "estimate", "theta_point", "beta_point"),
  true_value_col = NULL, scenario_filter = NULL, exclude_methods = NULL,
  method_names = NULL, # raw->label（只做名称映射）
  colors = NULL, # 保留但不使用
  highlight_methods = NULL, # 保留但不使用
  show_legend = FALSE, # 这里只有“蓝/粉”两类图例
  true_value = 0, add_true_line = TRUE,
  point_alpha = 0.6, point_size = 0.8, jitter_width = 0.15,
  violin_alpha = 0.7, show_stats = TRUE, save_plot = FALSE,
  output_file = "estimates_violin_boxplot.png",
  width = 14, height = 8,
  y_limits = c(-0.5, 0.5),
  # —— 新增：分组与配色 ——
  method_key_for_blue = c("a", "b"), # 哪些 raw 方法码归为“蓝组”
  blue_base = "#77bbdd",
  pink_base = "#eeb8c4"
) {
  required_packages <- c("ggplot2", "dplyr", "tidyr")
  for (pkg in required_packages) {
    if (!requireNamespace(pkg, quietly = TRUE)) {
      stop(paste0("请安装必需的包: ", pkg, "  (install.packages('", pkg, "'))"))
    }
  }
  library(ggplot2)
  library(dplyr)
  library(tidyr)
  `%||%` <- function(a, b) if (is.null(a)) b else a

  if (is.null(detailed_results)) stop("detailed_results 为 NULL")
  if (!is.data.frame(detailed_results)) {
    if (is.list(detailed_results) && all(vapply(detailed_results, is.data.frame, logical(1)))) {
      detailed_results <- dplyr::bind_rows(detailed_results, .id = "list_id")
    } else {
      stop("detailed_results 必须是 data.frame 或由 data.frame 组成的 list")
    }
  }
  if (!nrow(detailed_results)) stop("detailed_results 无数据行")

  if (!is.null(scenario_filter) && length(scenario_filter)) {
    for (nm in names(scenario_filter)) {
      if (!nm %in% names(detailed_results)) next
      detailed_results <- detailed_results %>% dplyr::filter(.data[[nm]] %in% scenario_filter[[nm]])
    }
    if (!nrow(detailed_results)) stop("按 scenario_filter 过滤后无数据")
  }

  data_format <- match.arg(data_format)
  guess_rep_cols <- c("simulation_id", "rep", "iter", "seed", "sim_id", "idx")
  if (!any(guess_rep_cols %in% names(detailed_results))) detailed_results$simulation_id <- seq_len(nrow(detailed_results))

  detect_format <- function(df) {
    if (data_format != "auto") {
      return(data_format)
    }
    has_method_like <- any(tolower(names(df)) %in% c("method", "method_label", "方法"))
    has_est_like <- any(tolower(names(df)) %in% c("estimate", "est", "theta", "theta_point", "beta", "beta_point", "值"))
    has_listcol <- any(vapply(df, is.list, logical(1)))
    est_pat <- paste0("(_|\\.)", target_param, "(_point|_hat|_estimate|_est)?$")
    wide_match <- length(grep(est_pat, names(df), ignore.case = TRUE)) > 0
    if (wide_match) {
      return("wide")
    }
    if (has_method_like && has_est_like) {
      return("long")
    }
    if (has_listcol) {
      return("nested")
    }
    "wide"
  }

  fmt <- detect_format(detailed_results)

  to_long <- function(df, fmt) {
    sim_col <- guess_rep_cols[guess_rep_cols %in% names(df)][1]
    if (is.null(sim_col)) {
      sim_col <- "simulation_id"
      df$simulation_id <- seq_len(nrow(df))
    }

    if (fmt == "wide") {
      est_pat <- paste0("(_|\\.)", target_param, "(_point|_hat|_estimate|_est)?$")
      theta_cols <- grep(est_pat, names(df), value = TRUE, ignore.case = TRUE)
      if (!length(theta_cols)) stop("未在 wide 数据中找到匹配目标参数的列（例如 *_", target_param, "_point）")
      strip_method <- function(x) sub(est_pat, "", x, ignore.case = TRUE)
      long <- df %>%
        dplyr::select(all_of(c(sim_col, theta_cols)), dplyr::any_of(true_value_col)) %>%
        tidyr::pivot_longer(
          cols = dplyr::all_of(theta_cols),
          names_to = "Method_Raw", values_to = "Estimate"
        ) %>%
        dplyr::mutate(
          Method = strip_method(.data$Method_Raw),
          Method_Label = Method
        )
      if (!is.null(true_value_col) && true_value_col %in% names(df)) {
        long$TrueValue <- df[[true_value_col]][match(long[[sim_col]], df[[sim_col]])]
      } else {
        long$TrueValue <- NA_real_
      }
      names(long)[names(long) == sim_col] <- "simulation_id"
      return(long %>% dplyr::select(simulation_id, Method, Method_Label, Estimate, TrueValue))
    }

    if (fmt == "long") {
      lc <- tolower(names(df))
      guess <- function(cands) {
        ix <- which(lc %in% tolower(cands))[1]
        if (is.na(ix)) NULL else names(df)[ix]
      }
      mcol <- method_col %||% guess(c("method", "method_label", "方法"))
      ecol <- estimate_col %||% guess(c("estimate", "est", "theta", "theta_point", "beta", "beta_point", "值"))
      pcol <- param_col %||% guess(c("param", "parameter", "stat", "target", "measure"))
      tcol <- type_col %||% guess(c("type", "stat_type", "kind"))
      if (is.null(mcol) || is.null(ecol)) stop("long 格式需要明确 method_col 与 estimate_col")

      long <- df
      if (!is.null(pcol) && pcol %in% names(long)) long <- long %>% dplyr::filter(.data[[pcol]] == target_param)
      if (!is.null(tcol) && tcol %in% names(long)) long <- long %>% dplyr::filter(tolower(.data[[tcol]]) %in% tolower(type_point_values))
      if (!nrow(long)) stop("按 target_param/type 过滤后无数据")
      if (!is.null(true_value_col) && true_value_col %in% names(long)) long <- long %>% dplyr::mutate(TrueValue = .data[[true_value_col]]) else long$TrueValue <- NA_real_
      if (!sim_col %in% names(long)) long[[sim_col]] <- seq_len(nrow(long))
      long <- long %>%
        dplyr::rename(simulation_id = !!sim_col, Method = !!mcol, Estimate = !!ecol) %>%
        dplyr::mutate(Method_Label = as.character(.data$Method)) %>%
        dplyr::select(simulation_id, Method, Method_Label, Estimate, TrueValue)
      return(long)
    }

    if (fmt == "nested") {
      df$simulation_id_std <- df[[guess_rep_cols[guess_rep_cols %in% names(df)][1] %||% "simulation_id"]]
      if (!"simulation_id" %in% names(df)) names(df)[names(df) == "simulation_id_std"] <- "simulation_id"
      list_cols <- names(df)[vapply(df, is.list, logical(1))]
      if (!length(list_cols)) stop("nested 模式下未发现 list 列")

      collected <- list()
      for (lc in list_cols) {
        v <- df[[lc]]
        ok_named_num <- vapply(v, function(x) is.null(x) || (is.numeric(x) && !is.null(names(x))), logical(1))
        if (all(ok_named_num)) {
          tmp <- lapply(seq_along(v), function(i) {
            if (is.null(v[[i]])) {
              return(NULL)
            }
            data.frame(
              simulation_id = df$simulation_id[i],
              Method = names(v[[i]]),
              Estimate = as.numeric(v[[i]]),
              stringsAsFactors = FALSE
            )
          })
          tmp <- dplyr::bind_rows(tmp)
          if (nrow(tmp)) collected[[lc]] <- tmp
          next
        }
        ok_df <- vapply(v, function(x) is.null(x) || is.data.frame(x), logical(1))
        if (all(ok_df)) {
          tmp <- lapply(seq_along(v), function(i) {
            xi <- v[[i]]
            if (is.null(xi) || !nrow(xi)) {
              return(NULL)
            }
            cand_cols <- names(xi)
            pick <- grep(paste0("(^|_|\\.)", target_param, "(_point|_hat|_estimate|_est)?$"),
              cand_cols,
              value = TRUE, ignore.case = TRUE
            )
            if (!length(pick)) pick <- intersect(c("estimate", "est", "theta", "theta_point", "beta", "beta_point"), cand_cols)
            mcol <- intersect(c("method", "Method", "method_label"), names(xi))[1]
            if (is.na(mcol) || !length(pick)) {
              return(NULL)
            }
            data.frame(
              simulation_id = df$simulation_id[i],
              Method = xi[[mcol]],
              Estimate = xi[[pick[1]]],
              stringsAsFactors = FALSE
            )
          })
          tmp <- dplyr::bind_rows(tmp)
          if (nrow(tmp)) collected[[lc]] <- tmp
          next
        }
      }
      if (!length(collected)) stop("无法从 nested 结构中解析出 (Method, Estimate)")
      long <- dplyr::bind_rows(collected, .id = "source_col") %>%
        dplyr::mutate(Method_Label = as.character(Method), TrueValue = NA_real_) %>%
        dplyr::select(simulation_id, Method, Method_Label, Estimate, TrueValue)
      return(long)
    }

    stop("未知数据格式")
  }

  plot_data <- to_long(detailed_results, fmt) %>% dplyr::filter(!is.na(Estimate))
  if (!is.null(exclude_methods) && length(exclude_methods)) {
    plot_data <- plot_data %>% dplyr::filter(!(Method %in% exclude_methods))
  }
  if (!nrow(plot_data)) stop("没有有效的估计值数据")

  methods_raw <- sort(unique(plot_data$Method), method = "radix")

  # raw -> label 顺序
  if (is.null(method_names)) {
    method_labels <- stats::setNames(methods_raw, methods_raw)
    method_levels <- unname(method_labels)
  } else {
    method_labels <- method_names
    missing_raw <- setdiff(methods_raw, names(method_labels))
    if (length(missing_raw)) for (m in missing_raw) method_labels[m] <- m
    method_levels <- unname(method_labels[intersect(names(method_labels), methods_raw)])
    extras <- setdiff(unname(method_labels[methods_raw]), method_levels)
    method_levels <- c(method_levels, extras)
  }

  plot_data <- plot_data %>%
    dplyr::mutate(
      Method_Label = unname(method_labels[Method]),
      Method_Factor = factor(Method_Label, levels = method_levels)
    )

  # —— 分组：蓝（method_key_for_blue）vs 粉（其他） ——
  blue_keys <- intersect(method_key_for_blue, methods_raw)
  plot_data$Group <- ifelse(plot_data$Method %in% blue_keys, "Blue", "Pink")
  plot_data$Group <- factor(plot_data$Group, levels = c("Blue", "Pink"))

  use_true <- if (!all(is.na(plot_data$TrueValue))) TRUE else FALSE
  if (!use_true) plot_data$TrueValue <- true_value

  summary_stats <- plot_data %>%
    dplyr::group_by(Method_Label) %>%
    dplyr::summarise(
      n_sims = dplyr::n(),
      mean_estimate = mean(Estimate, na.rm = TRUE),
      median_estimate = stats::median(Estimate, na.rm = TRUE),
      sd_estimate = stats::sd(Estimate, na.rm = TRUE),
      q25 = stats::quantile(Estimate, 0.25, na.rm = TRUE),
      q75 = stats::quantile(Estimate, 0.75, na.rm = TRUE),
      min_estimate = min(Estimate, na.rm = TRUE),
      max_estimate = max(Estimate, na.rm = TRUE),
      bias = mean(Estimate - TrueValue, na.rm = TRUE),
      .groups = "drop"
    ) %>%
    dplyr::arrange(match(Method_Label, method_levels))

  # —— 绘图 ——
  cloud_side <- match.arg(cloud_side)
  p <- ggplot(plot_data, aes(x = Method_Factor, y = Estimate))

  draw_half_cloud <- function(d, i, side = c("left", "right"), w = 0.4, group_val = "Blue") {
    side <- match.arg(side)
    if (nrow(d) <= 1 || length(unique(d$Estimate)) <= 1) {
      return(NULL)
    }
    dens <- stats::density(d$Estimate, na.rm = TRUE, n = density_n, adjust = density_adjust)
    if (!length(dens$y) || max(dens$y, na.rm = TRUE) <= 0) {
      return(NULL)
    }
    yy <- dens$x
    xx <- dens$y / max(dens$y) * w
    if (side == "right") xx <- i + xx else xx <- i - xx
    data.frame(
      x = c(xx, rev(rep(i, length(xx)))),
      y = c(yy, rev(yy)),
      Group = group_val,
      stringsAsFactors = FALSE
    )
  }

  meth_labs <- method_levels
  for (i in seq_along(meth_labs)) {
    lab <- meth_labs[i]
    md <- plot_data[plot_data$Method_Label == lab, ]
    grp <- unique(as.character(md$Group))[1]
    if (cloud_side %in% c("right", "both")) {
      dfR <- draw_half_cloud(md, i, "right", cloud_width_right, grp)
      if (!is.null(dfR)) {
        p <- p + geom_polygon(
          data = dfR, aes(x = x, y = y, fill = Group), inherit.aes = FALSE,
          alpha = violin_alpha, color = NA
        )
      }
    }
    if (cloud_side %in% c("left", "both")) {
      dfL <- draw_half_cloud(md, i, "left", cloud_width_left, grp)
      if (!is.null(dfL)) {
        p <- p + geom_polygon(
          data = dfL, aes(x = x, y = y, fill = Group), inherit.aes = FALSE,
          alpha = violin_alpha, color = NA
        )
      }
    }
  }

  p <- p +
    geom_point(
      aes(x = as.numeric(Method_Factor) + jitter_offset, color = Group),
      alpha = point_alpha, size = point_size, stroke = 0,
      position = position_jitter(width = jitter_width, height = 0, seed = 123)
    ) +
    geom_boxplot(
      aes(fill = Group),
      alpha = 0.95, width = box_width, outlier.shape = NA,
      color = "black", linewidth = 0.4
    ) +
    labs(title = title, y = "Point Estimate", x = NULL) +
    scale_x_discrete(drop = FALSE) +
    # —— 配色：仅蓝/粉两类 ——
    scale_fill_manual(values = c(Blue = blue_base, Pink = pink_base), drop = FALSE, name = "方法组") +
    scale_color_manual(values = c(Blue = blue_base, Pink = pink_base), drop = FALSE, name = "方法组")

  # —— 主题：去灰底 ——
  base_theme <- theme_classic(base_size = 12) +
    theme(
      axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1, size = 10, lineheight = 0.95),
      axis.text.y = element_text(size = 11),
      plot.title = element_text(size = 14, face = "bold", hjust = 0.5),
      legend.position = if (show_legend) "top" else "none",
      legend.title = element_text(size = 10, face = "bold"),
      legend.text = element_text(size = 9),
      plot.margin = margin(14, 14, 14, 14)
    )
  if (isTRUE(fix_aspect)) base_theme <- base_theme + theme(aspect.ratio = aspect_ratio)
  p <- p + base_theme

  if (!is.null(y_limits)) {
    if (!is.numeric(y_limits) ||
      length(y_limits) != 2 ||
      any(is.na(y_limits))) {
      stop("y_limits 必须是长度为 2 的数值向量，如 c(-0.5, 0.5)")
    }
    p <- p + coord_cartesian(ylim = y_limits)
  } else {
    p <- p + coord_cartesian(ylim = stats::quantile(plot_data$Estimate, c(0.01, 0.99), na.rm = TRUE))
  }

  if (add_true_line) {
    tv <- if (use_true) mean(plot_data$TrueValue, na.rm = TRUE) else true_value
    p <- p + geom_hline(yintercept = tv, linetype = "dashed", color = "black", linewidth = 1, alpha = 0.8)
  }

  print(p)

  if (show_stats) {
    cat("\n=== 统计信息汇总 ===\n")
    if (use_true) {
      cat("真实值: 来自数据列(", true_value_col %||% "TrueValue", ")；bias 按逐行真值计算\n\n", sep = "")
    } else {
      cat("真实值(统一): ", true_value, "\n\n", sep = "")
    }
    fmt4 <- function(x) ifelse(is.na(x), NA_character_, formatC(x, format = "f", digits = 4))
    stats_table_print <- summary_stats %>%
      dplyr::select(Method_Label, n_sims, mean_estimate, median_estimate, sd_estimate, bias) %>%
      dplyr::mutate(dplyr::across(c(mean_estimate, median_estimate, sd_estimate, bias), fmt4))
    print(stats_table_print, row.names = FALSE)
    cat("\n统计说明:\n- Mean: 均值\n- Median: 中位数\n- SD: 标准差\n- Bias: (Estimate - TrueValue) 的均值\n")
  }

  if (save_plot) {
    ggsave(output_file, p, width = width, height = height, dpi = 300)
    cat("图片已保存为:", output_file, "\n")
  }

  invisible(list(
    plot = p,
    plot_data = plot_data,
    summary_stats = summary_stats,
    method_levels = method_levels,
    method_labels = method_labels,
    group_palette = c(Blue = blue_base, Pink = pink_base)
  ))
}


plot_violin_wrapper <- function(
  # ---- 过滤与仿真 ----
  param_list,
  filter_expr = NULL,
  filter_fun = NULL,
  n_replications = 1000,
  output_dir = "simulation_violin",
  mini_batch_size = 500,
  max_cores_per_batch = 11,
  save_frequency = 3,
  memory_limit_mb = 16000,
  # ---- 抽取 detailed 数据（若自动失败可自定义提取器）----
  detailed_extractor = NULL, # function(one_result) -> data.frame (detailed_results)
  detailed_reader = readRDS, # 读取 RDS 的函数
  quiet = FALSE,
  # ---- 传给“云雨图”的主要参数（常用的我都透传了）----
  title = "Estimates (Violin + Box)",
  data_format = "auto",
  target_param = "theta",
  method_col = NULL, estimate_col = NULL, param_col = NULL, type_col = NULL,
  type_point_values = c("point", "est", "estimate", "theta_point", "beta_point"),
  true_value = 0, true_value_col = NULL,
  scenario_filter = NULL, exclude_methods = NULL,
  method_names = NULL, colors = NULL, highlight_methods = NULL,
  show_legend = TRUE, add_true_line = TRUE,
  point_alpha = 0.6, point_size = 0.8, jitter_width = 0.15, violin_alpha = 0.7,
  show_stats = TRUE,
  save_plot = FALSE, output_file = "estimates_violin_boxplot.png",
  width = 14, height = 8, y_limits = c(-0.5, 0.5)
) {
  # ---------- 1) 过滤参数组合 ----------
  filtered_params <- filter_param_combinations(
    combs = param_list,
    filter_expr = filter_expr,
    filter_fun = filter_fun
  )
  if (is.null(filtered_params) || length(filtered_params) == 0) {
    stop("过滤参数设置错误：没有匹配到任何参数组合。")
  }
  if (!quiet) message(sprintf("[过滤] 保留了 %d 组参数", length(filtered_params)))

  # ---------- 2) 运行仿真 ----------
  sims_out <- tryCatch(
    run_parallel_simulations_v2(
      param_list = filtered_params,
      n_replications = n_replications,
      output_dir = output_dir,
      mini_batch_size = mini_batch_size,
      max_cores_per_batch = max_cores_per_batch,
      save_frequency = save_frequency,
      memory_limit_mb = memory_limit_mb
    ),
    error = function(e) stop(sprintf("仿真执行失败：%s", conditionMessage(e)))
  )
  if (!quiet) message("[仿真] 完成")

  # ---------- 3) 抽取/拼接为 detailed_results ----------
  # 3.1 默认抽取器（若未提供）
  .default_extractor <- function(x) {
    # 直接是 data.frame
    if (is.data.frame(x) && nrow(x) > 0) {
      return(x)
    }

    # 常见字段名：detailed_results / estimates / results / detail / detailed
    candidates <- c("detailed_results", "estimates", "results", "detail", "detailed")
    for (nm in candidates) {
      if (!is.null(x[[nm]]) &&
        is.data.frame(x[[nm]]) &&
        nrow(x[[nm]]) > 0) {
        return(x[[nm]])
      }
    }

    # 若是更深一层 list，尝试抓取第一层 data.frame
    if (is.list(x)) {
      dfs <- Filter(function(z) is.data.frame(z) && nrow(z) > 0, x)
      if (length(dfs)) {
        return(dfs[[1]])
      }
    }

    NULL # 未找到
  }

  if (is.null(detailed_extractor)) detailed_extractor <- .default_extractor

  # 3.2 将仿真输出归一化为“元素列表”
  items <- sims_out
  if (is.character(items)) {
    # 直接是 RDS 路径向量
    items <- as.list(items)
  } else if (is.list(items) &&
    length(items) &&
    all(vapply(items, is.character, logical(1)))) {
    # list(路径, 路径, …)
    items <- items
  } else if (!is.list(items)) {
    # 其他结构：包成单元素 list
    items <- list(items)
  }

  # 3.3 逐项抽取 data.frame 并拼接
  detailed_list <- lapply(seq_along(items), function(i) {
    it <- items[[i]]
    obj <- it
    # 如果是路径，先读
    if (is.character(it) &&
      length(it) == 1 &&
      file.exists(it)) {
      obj <- tryCatch(detailed_reader(it), error = function(e) NULL)
    }
    df <- NULL
    if (!is.null(obj)) df <- detailed_extractor(obj)
    # 若失败，尝试 obj 里是否有文件路径再递归读取（容错）
    if (is.null(df) && is.list(obj)) {
      paths <- unlist(obj[vapply(obj, function(z) is.character(z) && length(z) == 1, logical(1))], use.names = FALSE)
      paths <- paths[file.exists(paths)]
      if (length(paths)) {
        for (p in paths) {
          tmp <- tryCatch(detailed_reader(p), error = function(e) NULL)
          if (!is.null(tmp)) {
            df <- detailed_extractor(tmp)
            if (!is.null(df)) break
          }
        }
      }
    }
    if (is.null(df)) {
      return(NULL)
    }
    # 确保有 simulation_id（没有就造一个）
    if (!("simulation_id" %in% names(df))) {
      df$simulation_id <- i
    }
    df
  })

  detailed_results <- dplyr::bind_rows(Filter(Negate(is.null), detailed_list))
  if (!nrow(detailed_results)) {
    stop("未能从仿真结果中解析出 detailed_results。请提供 detailed_extractor 参数。")
  }
  if (!quiet) message(sprintf("[抽取] 合并得到 %d 行记录", nrow(detailed_results)))

  # ---------- 4) 画“云雨图” ----------
  plt <- plot_estimates_violin_boxplot(
    detailed_results = detailed_results,
    title = title,
    data_format = data_format,
    target_param = target_param,
    method_col = method_col, estimate_col = estimate_col,
    param_col = param_col, type_col = type_col,
    type_point_values = type_point_values,
    true_value = true_value, true_value_col = true_value_col,
    scenario_filter = scenario_filter, exclude_methods = exclude_methods,
    method_names = method_names,
    colors = colors, highlight_methods = highlight_methods,
    show_legend = show_legend, add_true_line = add_true_line,
    point_alpha = point_alpha, point_size = point_size,
    jitter_width = jitter_width, violin_alpha = violin_alpha,
    show_stats = show_stats,
    save_plot = save_plot, output_file = output_file,
    width = width, height = height, y_limits = y_limits
  )

  invisible(list(
    plot_obj = plt,
    detailed_results = detailed_results,
    filtered_params = filtered_params,
    raw_sim_output = sims_out
  ))
}

extract_df_from_summary <- function(x) {
  # x 可能是 data.frame 或 list(随机名 = data.frame)
  if (is.data.frame(x)) {
    df <- x
  } else if (is.list(x) &&
    length(x) == 1 &&
    is.data.frame(x[[1]])) {
    df <- x[[1]]
  } else if (is.list(x)) {
    cand <- Filter(function(z) is.data.frame(z) && nrow(z) > 0, x)
    if (!length(cand)) stop("extract_df_from_summary: 未在列表中找到 data.frame")
    df <- cand[[1]]
  } else {
    stop("extract_df_from_summary: 不支持的对象类型")
  }

  # 把 replicate 作为模拟 ID（若已有 simulation_id 则不改）
  if ("replicate" %in% names(df) && !"simulation_id" %in% names(df)) {
    df <- dplyr::rename(df, simulation_id = replicate)
  }
  df
}


plot_violin_function_2 <- function(
  param_list,
  filter_fun,
  title = "Estimates (Violin + Box)",
  # 选取第几个匹配的组合（你的过滤条件若命中多个，这里默认取第 1 个）
  pick = 1,
  # 仿真控制（沿用你原来的默认）
  n_replications = 1000,
  output_dir = "simulation_f_2",
  mini_batch_size = 500,
  max_cores_per_batch = 11,
  save_frequency = 3,
  memory_limit_mb = 16000,
  # 作图控制（需要可按需改）
  y_limits = c(-0.5, 0.5),
  method_names = NULL,
  highlight_methods = NULL,
  colors = NULL
) {
  stopifnot(is.list(param_list))

  # ---- 0) 小工具：抽取 wide 表并规范列 ----
  extract_df_from_summary <- function(x) {
    # x 可能是 data.frame 或 list(随机名 = data.frame) 或 list(data.frame, ...)
    if (is.data.frame(x)) {
      df <- x
    } else if (is.list(x) &&
      length(x) == 1 &&
      is.data.frame(x[[1]])) {
      df <- x[[1]]
    } else if (is.list(x)) {
      cand <- Filter(function(z) is.data.frame(z) && nrow(z) > 0, x)
      if (!length(cand)) stop("未在 summarize 结果中找到 data.frame")
      df <- cand[[1]]
    } else {
      stop("summarize 结果类型不支持")
    }
    # 把 replicate 作为模拟 ID（若尚无 simulation_id）
    if ("replicate" %in% names(df) && !"simulation_id" %in% names(df)) {
      df <- dplyr::rename(df, simulation_id = replicate)
    }
    df
  }

  # ---- 1) 按条件筛选参数组合 ----
  plot_1_data_index <- filter_param_combinations(
    combs = param_list,
    filter_fun = filter_fun
  )
  if (is.null(plot_1_data_index) || length(plot_1_data_index) == 0) {
    stop("过滤参数设置错误：没有匹配到任何参数组合。")
  }
  if (pick < 1 || pick > length(plot_1_data_index)) {
    stop(sprintf("pick=%d 越界；本次共匹配到 %d 个组合。", pick, length(plot_1_data_index)))
  }
  chosen <- plot_1_data_index[[pick]]

  # 取真值（若该组合里含有 beta_exp_to_out 且为数值标量，就用它）
  tv <- 0
  if (!is.null(chosen$beta_exp_to_out) &&
    is.numeric(chosen$beta_exp_to_out) &&
    length(chosen$beta_exp_to_out) == 1) {
    tv <- chosen$beta_exp_to_out
  }

  # ---- 2) 运行仿真 ----
  plot_1_data <- tryCatch(
    run_parallel_simulations_v2(
      param_list = list(chosen), # 只跑一个组合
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

  # ---- 3) 汇总并抽取 wide 结果 ----
  plot_1_data_summary <- summarize_sim_rds(plot_1_data)
  if (is.null(plot_1_data_summary)) {
    stop("汇总结果为空：summarize_sim_rds 返回 NULL")
  }
  detailed_results <- extract_df_from_summary(plot_1_data_summary)
  if (!is.data.frame(detailed_results) || nrow(detailed_results) == 0) {
    stop("未能从汇总结果中抽取到有效的 detailed_results data.frame")
  }

  # ---- 4) 画“云雨图”（wide + theta）----
  plt <- plot_estimates_violin_boxplot(
    detailed_results = detailed_results,
    title = title,
    data_format = "wide", # 你的结构是 wide（a_theta_point ...）
    target_param = "theta", # 匹配 *_theta_point
    true_value = tv, # 用该组合的 beta_exp_to_out 当真值
    y_limits = y_limits,
    method_names = method_names,
    colors = colors,
    highlight_methods = highlight_methods,
    show_legend = FALSE,
    add_true_line = TRUE,
    show_stats = TRUE,
    save_plot = FALSE
  )

  invisible(list(
    plot = plt$plot,
    plot_data = plt$plot_data,
    summary_stats = plt$summary_stats,
    detailed_results = detailed_results,
    chosen_param = chosen
  ))
}


test_plot_1 <- plot_violin_function_2(param_list, filter_fun = function(comb) {
  with(comb, n_snps %in% 10L &&
    n %in% c(20000) &&
    gamma_mu_fs %in% c(0.07) &&
    gamma_mu_ms %in% c(0.1) &&
    rho_inside_os %in% c(0) &&
    rho_inside_fs %in% c(0) &&
    rho_inside_ms %in% c(0) &&
    beta_exp_to_out %in% c(0) &&
    pi_valid_os %in% c(1) &&
    pi_valid_fs %in% c(1))
}, title = "ideal, n = 20000", method_names = method_names, colors = colors_new)
test_plot_2 <- plot_violin_function_2(param_list, filter_fun = function(comb) {
  with(comb, n_snps %in% 10L &&
    n %in% c(30000) &&
    gamma_mu_fs %in% c(0.07) &&
    gamma_mu_ms %in% c(0.1) &&
    rho_inside_os %in% c(0) &&
    rho_inside_fs %in% c(0) &&
    rho_inside_ms %in% c(0) &&
    beta_exp_to_out %in% c(0) &&
    pi_valid_os %in% c(1) &&
    pi_valid_fs %in% c(1))
}, title = "ideal, n = 30000", method_names = method_names, colors = colors_new)
test_plot_3 <- plot_violin_function_2(param_list, filter_fun = function(comb) {
  with(comb, n_snps %in% 10L &&
    n %in% c(40000) &&
    gamma_mu_fs %in% c(0.07) &&
    gamma_mu_ms %in% c(0.1) &&
    rho_inside_os %in% c(0) &&
    rho_inside_fs %in% c(0) &&
    rho_inside_ms %in% c(0) &&
    beta_exp_to_out %in% c(0) &&
    pi_valid_os %in% c(1) &&
    pi_valid_fs %in% c(1))
}, title = "ideal, n = 30000", method_names = method_names, colors = colors_new)

test_plot_4 <- plot_violin_function_2(param_list, filter_fun = function(comb) {
  with(comb, n_snps %in% 10L &&
    n %in% c(20000) &&
    gamma_mu_fs %in% c(0.07) &&
    gamma_mu_ms %in% c(0.1) &&
    rho_inside_os %in% c(0.3) &&
    rho_inside_fs %in% c(0.3) &&
    rho_inside_ms %in% c(0.3) &&
    beta_exp_to_out %in% c(0) &&
    pi_valid_os %in% c(0.7) &&
    pi_valid_fs %in% c(0.7))
}, title = "30% invalid, InSIDE Unhold, n = 20000", method_names = method_names, colors = colors_new)
test_plot_5 <- plot_violin_function_2(param_list, filter_fun = function(comb) {
  with(comb, n_snps %in% 10L &&
    n %in% c(30000) &&
    gamma_mu_fs %in% c(0.07) &&
    gamma_mu_ms %in% c(0.1) &&
    rho_inside_os %in% c(0.3) &&
    rho_inside_fs %in% c(0.3) &&
    rho_inside_ms %in% c(0.3) &&
    beta_exp_to_out %in% c(0) &&
    pi_valid_os %in% c(0.7) &&
    pi_valid_fs %in% c(0.7))
}, title = "30% invalid, InSIDE Unhold, n = 30000", method_names = method_names, colors = colors_new)
test_plot_6 <- plot_violin_function_2(param_list, filter_fun = function(comb) {
  with(comb, n_snps %in% 10L &&
    n %in% c(40000) &&
    gamma_mu_fs %in% c(0.07) &&
    gamma_mu_ms %in% c(0.1) &&
    rho_inside_os %in% c(0.3) &&
    rho_inside_fs %in% c(0.3) &&
    rho_inside_ms %in% c(0.3) &&
    beta_exp_to_out %in% c(0) &&
    pi_valid_os %in% c(0.7) &&
    pi_valid_fs %in% c(0.7))
}, title = "30% invalid, InSIDE Unhold, n = 40000", method_names = method_names, colors = colors_new)


# 依赖
if (!requireNamespace("patchwork", quietly = TRUE)) install.packages("patchwork")
library(ggplot2)
library(patchwork)

# ---- 云雨图拼接：共用一个图例 ----
combine_violin_plots <- function(
  base_name = "test_plot_", # 对象前缀，如 test_plot_1, test_plot_2, ...
  idx = 1:6, # 索引
  ncol_grid = 3, # 每行列数
  per_w_in = 5.8, # 单图宽（英寸）
  per_h_in = 5.8, # 单图高（英寸）
  outfile = "combined_violin_plots.pdf",
  tag_levels = "A", # 角标 A/B/C...
  unify_ylim = NULL # 若想所有子图同一 y 轴，传如 c(-0.5, 0.5)
) {
  obj_names <- sprintf("%s%d", base_name, idx)
  objs <- mget(obj_names, ifnotfound = list(NULL), inherits = TRUE)

  plots <- lapply(objs, function(x) {
    if (is.null(x)) {
      return(NULL)
    }
    p <- tryCatch(x$plot, error = function(e) NULL)
    if (!inherits(p, "ggplot")) {
      return(NULL)
    }
    # 统一边距，避免拼接拥挤
    p <- p + theme(plot.margin = margin(4, 4, 4, 4))
    # 可选：强制统一 y 轴范围
    if (!is.null(unify_ylim)) {
      stopifnot(is.numeric(unify_ylim), length(unify_ylim) == 2)
      p <- p + coord_cartesian(ylim = unify_ylim)
    }
    # 关键：去掉子图图例
    p + theme(legend.position = "none")
  })

  plots <- Filter(Negate(is.null), plots)
  if (!length(plots)) stop("没有找到任何 ggplot 对象（检查 test_plot_i$plot 是否存在）。")

  # 拼接（不收集图例）
  combined <- wrap_plots(plots, ncol = ncol_grid)

  # 左上角 A/B/C... 标签
  combined <- combined + plot_annotation(
    tag_levels = tag_levels,
    tag_prefix = "",
    tag_suffix = ""
  )

  # 统一样式：角标样式；并再次确保无图例
  combined <- combined & theme(
    plot.tag = element_text(face = "bold", size = 20),
    plot.tag.position = c(0.01, 0.98),
    legend.position = "none"
  )

  # 保存 PDF（矢量）
  nrow_grid <- ceiling(length(plots) / ncol_grid)
  total_w <- ncol_grid * per_w_in
  total_h <- nrow_grid * per_h_in

  ggsave(
    filename = outfile,
    plot = combined,
    width = total_w,
    height = total_h,
    units = "in",
    dpi = 300,
    device = cairo_pdf
  )

  invisible(combined)
}

combine_violin_plots(
  base_name = "test_plot_",
  idx = 1:6,
  ncol_grid = 3,
  per_w_in = 5.8,
  per_h_in = 5.8,
  outfile = "combined_12_violin_plots.pdf",
  unify_ylim = NULL # 想统一 y 轴就填如 c(-0.5, 0.5)
)


test_plot_1 <- plot_violin_function_2(param_list, filter_fun = function(comb) {
  with(comb, n_snps %in% 20L &&
    n %in% c(20000) &&
    gamma_mu_fs %in% c(0.05) &&
    gamma_mu_ms %in% c(0.07) &&
    rho_inside_os %in% c(0) &&
    rho_inside_fs %in% c(0) &&
    rho_inside_ms %in% c(0) &&
    beta_exp_to_out %in% c(0) &&
    pi_valid_os %in% c(1) &&
    pi_valid_fs %in% c(1))
}, title = "ideal, n = 20000", method_names = method_names, colors = colors_new)
test_plot_2 <- plot_violin_function_2(param_list, filter_fun = function(comb) {
  with(comb, n_snps %in% 20L &&
    n %in% c(30000) &&
    gamma_mu_fs %in% c(0.05) &&
    gamma_mu_ms %in% c(0.07) &&
    rho_inside_os %in% c(0) &&
    rho_inside_fs %in% c(0) &&
    rho_inside_ms %in% c(0) &&
    beta_exp_to_out %in% c(0) &&
    pi_valid_os %in% c(1) &&
    pi_valid_fs %in% c(1))
}, title = "ideal, n = 20000", method_names = method_names, colors = colors_new)
test_plot_3 <- plot_violin_function_2(param_list, filter_fun = function(comb) {
  with(comb, n_snps %in% 20L &&
    n %in% c(40000) &&
    gamma_mu_fs %in% c(0.05) &&
    gamma_mu_ms %in% c(0.07) &&
    rho_inside_os %in% c(0) &&
    rho_inside_fs %in% c(0) &&
    rho_inside_ms %in% c(0) &&
    beta_exp_to_out %in% c(0) &&
    pi_valid_os %in% c(1) &&
    pi_valid_fs %in% c(1))
}, title = "ideal, n = 20000", method_names = method_names, colors = colors_new)

test_plot_4 <- plot_violin_function_2(param_list, filter_fun = function(comb) {
  with(comb, n_snps %in% 20L &&
    n %in% c(20000) &&
    gamma_mu_fs %in% c(0.05) &&
    gamma_mu_ms %in% c(0.07) &&
    rho_inside_os %in% c(0.3) &&
    rho_inside_fs %in% c(0.3) &&
    rho_inside_ms %in% c(0.3) &&
    beta_exp_to_out %in% c(0) &&
    pi_valid_os %in% c(0.7) &&
    pi_valid_fs %in% c(0.7))
}, title = "30% invalid, InSIDE Unhold, n = 20000", method_names = method_names, colors = colors_new)
test_plot_5 <- plot_violin_function_2(param_list, filter_fun = function(comb) {
  with(comb, n_snps %in% 20L &&
    n %in% c(30000) &&
    gamma_mu_fs %in% c(0.05) &&
    gamma_mu_ms %in% c(0.07) &&
    rho_inside_os %in% c(0.3) &&
    rho_inside_fs %in% c(0.3) &&
    rho_inside_ms %in% c(0.3) &&
    beta_exp_to_out %in% c(0) &&
    pi_valid_os %in% c(0.7) &&
    pi_valid_fs %in% c(0.7))
}, title = "30% invalid, InSIDE Unhold, n = 30000", method_names = method_names, colors = colors_new)
test_plot_6 <- plot_violin_function_2(param_list, filter_fun = function(comb) {
  with(comb, n_snps %in% 20L &&
    n %in% c(40000) &&
    gamma_mu_fs %in% c(0.05) &&
    gamma_mu_ms %in% c(0.07) &&
    rho_inside_os %in% c(0.3) &&
    rho_inside_fs %in% c(0.3) &&
    rho_inside_ms %in% c(0.3) &&
    beta_exp_to_out %in% c(0) &&
    pi_valid_os %in% c(0.7) &&
    pi_valid_fs %in% c(0.7))
}, title = "30% invalid, InSIDE Unhold, n = 40000", method_names = method_names, colors = colors_new)
combine_violin_plots(
  base_name = "test_plot_",
  idx = 1:6,
  ncol_grid = 3,
  per_w_in = 5.8,
  per_h_in = 5.8,
  outfile = "SNPs为20两个都有多效性.pdf",
  unify_ylim = NULL # 想统一 y 轴就填如 c(-0.5, 0.5)
)


test_plot_1 <- plot_violin_function_2(param_list, filter_fun = function(comb) {
  with(comb, n_snps %in% 10L &&
    n %in% c(20000) &&
    gamma_mu_fs %in% c(0.07) &&
    gamma_mu_ms %in% c(0.1) &&
    rho_inside_os %in% c(0) &&
    rho_inside_fs %in% c(0) &&
    rho_inside_ms %in% c(0) &&
    beta_exp_to_out %in% c(0) &&
    pi_valid_os %in% c(1) &&
    pi_valid_fs %in% c(1))
}, title = "ideal, n = 20000", method_names = method_names, colors = colors_new)
test_plot_2 <- plot_violin_function_2(param_list, filter_fun = function(comb) {
  with(comb, n_snps %in% 10L &&
    n %in% c(30000) &&
    gamma_mu_fs %in% c(0.07) &&
    gamma_mu_ms %in% c(0.1) &&
    rho_inside_os %in% c(0) &&
    rho_inside_fs %in% c(0) &&
    rho_inside_ms %in% c(0) &&
    beta_exp_to_out %in% c(0) &&
    pi_valid_os %in% c(1) &&
    pi_valid_fs %in% c(1))
}, title = "ideal, n = 30000", method_names = method_names, colors = colors_new)
test_plot_3 <- plot_violin_function_2(param_list, filter_fun = function(comb) {
  with(comb, n_snps %in% 10L &&
    n %in% c(40000) &&
    gamma_mu_fs %in% c(0.07) &&
    gamma_mu_ms %in% c(0.1) &&
    rho_inside_os %in% c(0) &&
    rho_inside_fs %in% c(0) &&
    rho_inside_ms %in% c(0) &&
    beta_exp_to_out %in% c(0) &&
    pi_valid_os %in% c(1) &&
    pi_valid_fs %in% c(1))
}, title = "ideal, n = 30000", method_names = method_names, colors = colors_new)

test_plot_4 <- plot_violin_function_2(param_list, filter_fun = function(comb) {
  with(comb, n_snps %in% 10L &&
    n %in% c(20000) &&
    gamma_mu_fs %in% c(0.07) &&
    gamma_mu_ms %in% c(0.1) &&
    rho_inside_os %in% c(0.3) &&
    rho_inside_fs %in% c(0.3) &&
    rho_inside_ms %in% c(0.3) &&
    beta_exp_to_out %in% c(0) &&
    pi_valid_os %in% c(0.7) &&
    pi_valid_fs %in% c(0.7))
}, title = "30% invalid, InSIDE Unhold, n = 20000", method_names = method_names, colors = colors_new)
test_plot_5 <- plot_violin_function_2(param_list, filter_fun = function(comb) {
  with(comb, n_snps %in% 10L &&
    n %in% c(30000) &&
    gamma_mu_fs %in% c(0.07) &&
    gamma_mu_ms %in% c(0.1) &&
    rho_inside_os %in% c(0.3) &&
    rho_inside_fs %in% c(0.3) &&
    rho_inside_ms %in% c(0.3) &&
    beta_exp_to_out %in% c(0) &&
    pi_valid_os %in% c(0.7) &&
    pi_valid_fs %in% c(0.7))
}, title = "30% invalid, InSIDE Unhold, n = 30000", method_names = method_names, colors = colors_new)
test_plot_6 <- plot_violin_function_2(param_list, filter_fun = function(comb) {
  with(comb, n_snps %in% 10L &&
    n %in% c(40000) &&
    gamma_mu_fs %in% c(0.07) &&
    gamma_mu_ms %in% c(0.1) &&
    rho_inside_os %in% c(0.3) &&
    rho_inside_fs %in% c(0.3) &&
    rho_inside_ms %in% c(0.3) &&
    beta_exp_to_out %in% c(0) &&
    pi_valid_os %in% c(0.7) &&
    pi_valid_fs %in% c(0.7))
}, title = "30% invalid, InSIDE Unhold, n = 40000", method_names = method_names, colors = colors_new)

combine_violin_plots(
  base_name = "test_plot_",
  idx = 1:6,
  ncol_grid = 3,
  per_w_in = 5.8,
  per_h_in = 5.8,
  outfile = "SNPs为20两个都有多效性.pdf",
  unify_ylim = NULL # 想统一 y 轴就填如 c(-0.5, 0.5)
)
