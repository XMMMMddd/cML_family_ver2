library(data.table)
library(dplyr)
library(MendelianRandomization)

make_mr_input <- function(bx, bxse, by, byse) {
  tryCatch(
    MendelianRandomization::mr_input(
      bx = as.vector(bx), bxse = as.vector(bxse),
      by = as.vector(by), byse = as.vector(byse)
    ),
    error = function(e) NULL
  )
}

results <- list(
  a_theta_point = NA_real_, a_theta_se = NA_real_, a_p_value = NA_real_,
  b_theta_point = NA_real_, b_theta_se = NA_real_, b_p_value = NA_real_,
  c_theta_point = NA_real_, c_theta_se = NA_real_, c_p_value = NA_real_,
  d_theta_point = NA_real_, d_theta_se = NA_real_, d_p_value = NA_real_,
  e_theta_point = NA_real_, e_theta_se = NA_real_, e_p_value = NA_real_,
  f_theta_point = NA_real_, f_theta_se = NA_real_, f_p_value = NA_real_
)

## 1) 读入、筛选、排序
path_exp <- "~/桌面/cML_family_ver2/FGWAS分析/GWASsummarydata/guan_2025_unified_bmi.gz"
dt_exp <- as_tibble(fread(path_exp))
str(dt_exp)
na.omit(dt_exp$maternal_Beta)[2000]
na.omit(dt_exp$paternal_Beta)[2000]
na.omit(dt_exp$avg_NTC_Beta)[2000]



df_exp <- dt_exp %>%
  arrange(direct_log10_P) %>%
  filter(direct_log10_P > 6 &
           maternal_log10_P > 0 &
           paternal_log10_P > 0)
nrow(df_exp)
str(df_exp)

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

  input_dt <- as.data.table(df)
  input_dt <- input_dt[!is.na(get(chr_col)) &
                         !is.na(get(pos_col)) &
                         !is.na(get(snp_col))]

  work <- copy(input_dt)
  work[, score := get(log10p_col)]
  if (drop_na_score) work[!is.finite(score), score := -Inf]

  work[, idx := .I]  # 记录当前（原始）行号
  # ★ 用 setorderv：score 降序，其次 chr/pos 升序
  data.table::setorderv(work, cols = c("score", chr_col, pos_col),
                        order = c(-1L, 1L, 1L))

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
  # 最后按 chr/pos 排个序展示
  data.table::setorderv(kept, cols = c(chr_col, pos_col), order = c(1L, 1L))

  if (verbose) {
    message(sprintf("[distance_clump] 输入 %d，保留 %d，窗口 = %d kb（按 %s 最大优先）。",
                    nrow(input_dt), nrow(kept), window_kb, log10p_col))
  }
  return(kept[])
}


df_exp <- distance_clump(
  df = df_exp,
  chr_col = "chromosome",
  pos_col = "pos",
  snp_col = "SNP",
  log10p_col = "direct_log10_P",  # 你的 -log10(p)
  window_kb = 1000                 # 改成你想要的窗口，如 500/1000/2000
)
str(df_exp)
a <- make_sigma3_row(df_exp[1, , drop = FALSE], use_proxy = FALSE)
a
cov2cor(a)
## 2) 构造 3×3 协方差矩阵（direct, paternal, maternal）
make_sigma3_row <- function(row_df,
                              use_avgNTC_proxy = TRUE,
                              assume_independent_if_missing = FALSE) {
  x <- as.list(row_df)
  d_se <- x$direct_SE; pf_se <- x$paternal_SE; pm_se <- x$maternal_SE
  v_d <- d_se^2; v_pf <- pf_se^2; v_pm <- pm_se^2
  r_pm <- x$r_paternal_maternal
  c_pfpm <- if (!is.na(r_pm)) r_pm * pf_se * pm_se else NA_real_
  c_dpf <- if (!is.null(x$r_direct_paternal) && !is.na(x$r_direct_paternal)) x$r_direct_paternal * d_se * pf_se else NA_real_
  c_dpm <- if (!is.null(x$r_direct_maternal) && !is.na(x$r_direct_maternal)) x$r_direct_maternal * d_se * pm_se else NA_real_

  if (use_avgNTC_proxy && (is.na(c_dpf) || is.na(c_dpm))) {
    if (!is.null(x$r_direct_avg_NTC) && !is.na(x$r_direct_avg_NTC)) {
      v_avg <- 0.25 * (v_pf + v_pm + 2 * c_pfpm)  # Var(avg_NTC)
      a_se <- sqrt(v_avg)
      if (!is.na(a_se)) {
        c_da <- -0.5 * d_se * a_se
        if (is.na(c_dpf)) c_dpf <- c_da
        if (is.na(c_dpm)) c_dpm <- c_da
      }
    }
  }
  if (assume_independent_if_missing) {
    if (is.na(c_dpf)) c_dpf <- 0
    if (is.na(c_dpm)) c_dpm <- 0
    if (is.na(c_pfpm)) c_pfpm <- 0
  }
  matrix(c(
    v_d, c_dpf, c_dpm,
    c_dpf, v_pf, c_pfpm,
    c_dpm, c_pfpm, v_pm
  ), 3, 3, byrow = TRUE,
         dimnames = list(c("direct", "paternal", "maternal"),
                         c("direct", "paternal", "maternal")))
}

Sigma3_exp <- lapply(seq_len(nrow(df_exp)),
                     function(i) make_sigma3_row(df_exp[i, , drop = FALSE], use_avgNTC_proxy = TRUE))

## 3) 构造“效应估计矩阵”（注意：用 Beta，而不是 SE；并转为 numeric matrix）
beta_hat_exp <- as.matrix(df_exp %>%
                            transmute(direct = direct_Beta,
                                      paternal = paternal_Beta,
                                      maternal = maternal_Beta))

storage.mode(beta_hat_exp) <- "double"

## 4) 对应的 OUTCOME 数据按 SNP 左连接并保持同序
path_out <- "~/桌面/cML_family_ver2/FGWAS分析/GWASsummarydata/guan_2025_unified_ea.gz"
dt_out <- as_tibble(fread(path_out))
df_out <- df_exp %>%
  dplyr::select(SNP) %>%
  left_join(dt_out, by = "SNP")   # 这样顺序与 df_exp 一致

## 5) OUT 侧的协方差与 Beta 矩阵
Sigma3_out <- lapply(seq_len(nrow(df_out)),
                     function(i) make_sigma3_row(df_out[i, , drop = FALSE], use_avgNTC_proxy = TRUE))

beta_hat_out <- as.matrix(df_out %>%
                            transmute(direct = direct_Beta,
                                      paternal = paternal_Beta,
                                      maternal = maternal_Beta))
storage.mode(beta_hat_out) <- "double"
n_snps <- nrow(beta_hat_out)
## 6) 调用 Rcpp
res_1 <- cml_family_new(
  a_values = 1:n_snps, b_values = 0:n_snps,
  beta_hat_exp = beta_hat_exp,          # <== 现在是 numeric matrix，而非 tibble/list
  beta_hat_out = beta_hat_out,          # <== 同上
  beta_sigma_exp = Sigma3_exp,           # list of 3x3 double matrix
  beta_sigma_out = Sigma3_out,
  n = 50000, p = 1, q = 1 / 3
)
res_2 <- MRcML_family_dp_ver2(
  a_values = 1:n_snps, b_values = 0:n_snps,
  beta_hat_exp = beta_hat_exp,          # <== 现在是 numeric matrix，而非 tibble/list
  beta_hat_out = beta_hat_out,          # <== 同上
  beta_sigma_exp = Sigma3_exp,           # list of 3x3 double matrix
  beta_sigma_out = Sigma3_out,
  n = 50000, p = 1, q = 1 / 3
)
res_1$plot_density
res_2$results
hist(res_1[[2]])


res_b <- mr_cML_Overlap(
  beta_hat_exp[, 1], beta_hat_out[, 1],
  df_exp$direct_SE, df_out$direct_SE,
  n = 20000, rho = 0
)


# 把这个图的功能移植到函数里面去
a <- res_1$results_with_weights
a[c("a", "b", "bic")]
abic <- a %>%
  dplyr::select(a, b, bic) %>%
  dplyr::filter(!is.na(bic)) %>%
  dplyr::mutate(a = as.integer(a), b = as.integer(b))
best <- abic %>% slice_min(bic, n = 1, with_ties = FALSE)

mid_bic <- median(abic$bic, na.rm = TRUE)

p_3 <- ggplot(abic, aes(x = a, y = b, fill = bic)) +
  geom_tile(color = "grey90") +
  geom_contour(aes(z = bic), color = "#4061a0", alpha = 0.35, binwidth = 2) +
  scale_fill_gradient2(
    name = "BIC (lower is better)",
    low = "#4061a0",      # 更低的 BIC：更深的蓝
    mid = "#77bbdd",      # 中间：浅蓝（与你 3×3 组主色一致）
    high = "#eeb8c4",     # 更高的 BIC：粉
    midpoint = mid_bic,
    guide = "colorbar"
  ) +
  geom_point(data = best, aes(x = a, y = b), size = 3.2,
             shape = 21, fill = "#d0574e", color = "black") +
  geom_text(data = best,
            aes(label = paste0("min BIC=", round(bic, 3))),
            vjust = -1, fontface = 2, size = 3.5) +
  scale_x_continuous(breaks = sort(unique(abic$a))) +
  scale_y_continuous(breaks = sort(unique(abic$b))) +
  coord_fixed() +
  labs(x = "a", y = "b", title = NULL) +
  theme_minimal(base_size = 12) +
  theme(panel.grid = element_blank(),
        plot.title = element_text(face = "bold"))

p_3
library(dplyr)
library(forcats)
library(ggplot2)
library(patchwork)


# —— 1) 结果数据框（保持 Group 用 “×”）——
df <- tibble::tibble(
  Method = c("MRcML-family-MA", "MRcML-family-DP", "MRcML-F",
             "MR-IVW-F", "MR-Egger-F", "MR-Lasso-F"),
  est = c(0.3889354, 0.3889354, 0.02249787,
          0.02857765, 1.272344, 0.02857765),
  se = c(0.1142129, 0.2298794, 0.252356,
         0.2935785, 1.224159, 0.2935785),
  p = c(0.0006607806, 0.09066301, 0.9289617,
        0.9224544, 0.2986363, NA_real_)
) %>%
  mutate(
    p = ifelse(is.na(p), 2 * pnorm(abs(est / se), lower.tail = FALSE), p),
    ci_low = est - 1.96 * se,
    ci_high = est + 1.96 * se,
    nlog10p = ifelse(is.finite(p) & p > 0, -log10(p), NA_real_),
    Group = ifelse(Method %in% c("MRcML-family-MA", "MRcML-family-DP"),
                   "Family-3×3", "Family-F"),
    Method = factor(Method,
                    levels = c("MRcML-family-MA", "MRcML-family-DP", "MRcML-F",
                               "MR-IVW-F", "MR-Egger-F", "MR-Lasso-F"))
  )

# —— 2) 左侧森林图（隐藏图例；保留方法名）——
p1 <- ggplot(df, aes(x = est, y = fct_rev(Method), color = Group)) +
  geom_vline(xintercept = 0, linetype = "dashed", linewidth = 0.6, alpha = 0.6) +
  geom_errorbarh(aes(xmin = ci_low, xmax = ci_high), height = 0.18, linewidth = 1) +
  geom_point(size = 2.8, stroke = 0.2) +
  scale_color_manual(values = c("Family-3×3" = "#4061a0", "Family-F" = "#eeb8c4"),
                     name = NULL) +
  labs(x = "point estimation", y = NULL, title = NULL) +
  theme_minimal(base_size = 12) +
  theme(panel.grid.major.y = element_blank(),
        legend.position = "none",
        plot.title = element_text(face = "bold"))

# —— 3) 右侧 -log10(p) 条形图（移除方法名，只保留图例）——
p2 <- ggplot(df, aes(x = nlog10p, y = fct_rev(Method), fill = Group)) +
  geom_col(width = 0.6) +
  geom_vline(xintercept = -log10(0.05), linetype = "dotted", linewidth = 0.7) +
  scale_fill_manual(values = c("Family-3×3" = "#4061a0", "Family-F" = "#eeb8c4"),
                    name = NULL) +
  labs(x = expression(-log[10](p)), y = NULL, title = NULL) +
  theme_minimal(base_size = 12) +
  theme(
    panel.grid.major.y = element_blank(),
    # 关键：右侧面板不显示方法名/刻度
    axis.title.y = element_blank(),
    axis.text.y = element_blank(),
    axis.ticks.y = element_blank(),
    legend.position = "bottom",
    plot.title = element_text(face = "bold")
  )

# —— 4) 合并并把图例放在正下方（收集合并图例）——
fig <- p1 +
  p2 +
  plot_layout(widths = c(2.2, 1.6), guides = "collect") &
  theme(legend.position = "bottom")
ggsave(outfile, fig, width = width, height = height)

invisible(list(data = df, plot = fig))


p2

# —— 4) 组合并导出 ——
fig <- p1 + p2 + plot_layout(widths = c(2.2, 1.6))
ggsave("mr_results_forest_pbar.pdf", fig, width = 7.8, height = 4.8)

