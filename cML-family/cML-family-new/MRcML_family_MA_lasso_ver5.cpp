// [[Rcpp::depends(RcppArmadillo)]]
#include <RcppArmadillo.h>
#include <cmath>
#include <vector>
#include <algorithm>

using namespace arma;
using namespace Rcpp;

// =================================================================
// 结构体
// =================================================================

struct RunResult {
    double alpha;
    double d1;
    mat gamma_est;       // N x 2
    uvec valid_idx;      // 有效 SNP 的索引
    double rss;          // Residual Sum of Squares (Weighted)
    double bic;
    bool success;
};

// 辅助: 构造转换矩阵 M
mat get_m_matrix(double alpha, double d1) {
    mat M = zeros(2, 2);
    M(0, 0) = alpha;
    M(1, 0) = d1;  M(1, 1) = alpha;
    return M;
}

// 辅助: 构造设计矩阵 H
mat get_design_matrix_H(double go, double gf) {
    mat H = zeros(2, 2);
    H(0, 0) = go;
    H(1, 0) = gf;
    H(1, 1) = go;
    return H;
}

// =================================================================
// 核心算法: 给定 K (无效数量) 进行迭代
// =================================================================

RunResult run_cml_tlc_core(const mat& beta_hat_exp,
                           const mat& beta_hat_out,
                           const field<mat>& sigma_exp,
                           const field<mat>& sigma_out,
                           int K, // Invalid SNP count
                           double alpha_init,
                           double d1_init,
                           int n) {

    int J = beta_hat_exp.n_rows;
    double alpha = alpha_init;
    double d1 = d1_init;
    mat gamma_k = beta_hat_exp; // 初始化 Gamma

    // 状态变量
    uvec valid_indices = linspace<uvec>(0, J-1, J);
    double prev_rss = 1e16;
    bool converged = false;
    double final_rss = 0.0;

    // 迭代 (Iterative Hard Thresholding)
    for(int iter = 0; iter < 100; ++iter) {

        // --- Step 1: 更新 Gamma (GLS) ---
        // 注意：Gamma 的更新理论上应该使用所有数据，
        // 但如果某个点是 invalid，我们通常假设它的 delta 会抵消 outcome 端的误差。
        // 为了稳健，我们对所有点更新 Gamma，但在 Outcome 端如果有 delta，
        // 实际上相当于 Outcome 的信息被 delta 废掉了。
        // 这里简化处理：Gamma 更新依然使用 Sigma_exp，但 Outcome 端的贡献
        // 取决于它是否在 Valid Set 中。

        mat M = get_m_matrix(alpha, d1);

        // 标记哪些是 valid (用于 Gamma 更新中的权重调节，或者全量更新)
        // 标准 CML 算法中，通常先更新 Gamma，再算残差。
        for(int j=0; j<J; ++j) {
            mat Sig_g_inv = inv(sigma_exp(j));
            mat W = inv(sigma_out(j));

            // 构造 GLS
            mat MtW = M.t() * W;
            mat LHS = Sig_g_inv + MtW * M;
            vec RHS = Sig_g_inv * beta_hat_exp.row(j).t() + MtW * beta_hat_out.row(j).t();

            vec g_new;
            solve(g_new, LHS, RHS, solve_opts::fast);
            gamma_k.row(j) = g_new.t();
        }

        // --- Step 2: 筛选 (Selection / Hard Thresholding) ---
        vec chi2_stats(J);

        for(int j=0; j<J; ++j) {
            vec pred = M * gamma_k.row(j).t();
            vec res = beta_hat_out.row(j).t() - pred;
            mat W = inv(sigma_out(j));
            // 计算加权残差平方 (Mahalanobis Distance)
            chi2_stats(j) = as_scalar(res.t() * W * res);
        }

        // 排序找到残差最大的 K 个
        uvec sorted_idx = sort_index(chi2_stats, "descend"); // 降序

        // 剩下的 J-K 个是 Valid Set
        if (K < J) {
            valid_indices = sorted_idx.tail(J - K);
        } else {
            valid_indices.reset(); // 全部无效
        }

        // --- Step 3: 更新 Alpha, d1 (只用 Valid Set) ---
        if (valid_indices.n_elem > 0) {
            mat LHS_theta = zeros(2, 2);
            vec RHS_theta = zeros(2);
            double current_rss = 0.0;

            for(uword idx : valid_indices) {
                int j = (int)idx;
                mat W = inv(sigma_out(j));
                mat H = get_design_matrix_H(gamma_k(j,0), gamma_k(j,1));

                mat HtW = H.t() * W;
                LHS_theta += HtW * H;
                RHS_theta += HtW * beta_hat_out.row(j).t();

                // 累加 RSS (只算 valid 的)
                current_rss += chi2_stats(j);
            }

            vec sol;
            bool solve_ok = solve(sol, LHS_theta, RHS_theta, solve_opts::fast);
            if(solve_ok) {
                alpha = sol(0);
                d1 = sol(1);
            }

            final_rss = current_rss;

            // 检查 RSS 收敛
            if (std::abs(prev_rss - current_rss) < 1e-6) {
                converged = true;
                break;
            }
            prev_rss = current_rss;

        } else {
            // 如果所有点都被剔除 (K=J)，没法算
            final_rss = 0;
            break;
        }
    }

    // --- Step 4: 计算 BIC (按照图中 Eq 7) ---
    // BIC = n * log(RSS/n) + log(n) * K
    // 这里 K 是无效 SNP 的数量，对应图中 ||alpha||_0
    // 注意：这里的 RSS 是加权的，类似于 Likelihood 的一部分

    double bic = 1e16;
    if (valid_indices.n_elem > 0 && final_rss > 1e-10) {
        // 使用图中公式: n * log(RSS/n) + log(n) * K
        // 注意 RSS 是 sum of squared residuals
        bic = n * std::log(final_rss / n) + std::log((double)n) * K;
    } else if (valid_indices.n_elem > 0) {
        // RSS 极小 (过拟合)
        bic = -1e10 + std::log((double)n) * K;
    }

    RunResult res;
    res.alpha = alpha;
    res.d1 = d1;
    res.gamma_est = gamma_k;
    res.valid_idx = valid_indices;
    res.rss = final_rss;
    res.bic = bic;
    res.success = converged;
    return res;
}

// =================================================================
// 导出接口: 遍历 K
// =================================================================
// [[Rcpp::export]]
DataFrame tune_cml_tlc_cf_cpp(
    const mat& beta_hat_exp, const mat& beta_hat_out,
    const field<mat>& beta_sigma_exp, const field<mat>& beta_sigma_out,
    const vec& k_seq, // 整数序列
    const vec& init_alpha, // 初始值列表
    const vec& init_d1,
    int n
) {
    int n_runs = k_seq.n_elem;

    vec res_k(n_runs);
    vec res_alpha(n_runs), res_d1(n_runs);
    vec res_se_alpha(n_runs), res_se_d1(n_runs);
    vec res_bic(n_runs);
    vec res_n_valid(n_runs);

    // 我们只用第一个初始值做起点，或者可以在 R 里做多次调用
    double start_a = init_alpha(0);
    double start_d = init_d1(0);

    for(int i = 0; i < n_runs; ++i) {
        int K = (int)k_seq(i);
        res_k(i) = K;

        RunResult temp = run_cml_tlc_core(
            beta_hat_exp, beta_hat_out,
            beta_sigma_exp, beta_sigma_out,
            K, start_a, start_d, n
        );

        if (temp.valid_idx.n_elem > 0) {
            res_alpha(i) = temp.alpha;
            res_d1(i)    = temp.d1;
            res_bic(i)   = temp.bic;
            res_n_valid(i) = (double)temp.valid_idx.n_elem;

            // 计算 Oracle SE (只基于 Valid Set 的 Fisher Information)
            mat Info = zeros(2, 2);
            mat M = get_m_matrix(temp.alpha, temp.d1);

            for(uword idx : temp.valid_idx) {
                int j = (int)idx;
                mat W_o = inv(beta_sigma_out(j));

                // 这里的 H 矩阵依然依赖于 Gamma
                mat H = get_design_matrix_H(temp.gamma_est(j,0), temp.gamma_est(j,1));

                // 标准 CML 信息矩阵还需要考虑 Gamma 的不确定性
                // 简化起见，我们使用 Robust/Profile Likelihood 近似
                // I_theta = H^T * W * H (Profiled)
                // 更严谨的写法需要减去 correction term，如同之前代码
                // 但在 Oracle Property 下，我们可以直接用 Valid Set 的 Info

                // 加上 Correction Term (Original CML logic)
                mat W_e = inv(beta_sigma_exp(j));
                mat M_sub = M; // 2x2
                mat I_gg = W_e + M_sub.t() * W_o * M_sub;
                mat I_tg = H.t() * W_o * M_sub;
                mat inv_I_gg = inv(I_gg);

                mat I_tt = H.t() * W_o * H;
                Info += I_tt - I_tg * inv_I_gg * I_tg.t();
            }

            mat Cov = pinv(Info);
            if (Cov(0,0) > 0) res_se_alpha(i) = sqrt(Cov(0,0)); else res_se_alpha(i) = NA_REAL;
            if (Cov(1,1) > 0) res_se_d1(i) = sqrt(Cov(1,1)); else res_se_d1(i) = NA_REAL;

        } else {
            res_alpha(i) = NA_REAL;
            res_d1(i) = NA_REAL;
            res_bic(i) = 1e16;
            res_se_alpha(i) = NA_REAL;
            res_se_d1(i) = NA_REAL;
        }
    }

    return DataFrame::create(
        Named("K") = res_k,
        Named("alpha_hat") = res_alpha,
        Named("d1_hat") = res_d1,
        Named("std_error") = res_se_alpha,
        Named("std_error_d1") = res_se_d1,
        Named("bic") = res_bic,
        Named("n_valid") = res_n_valid
    );
}