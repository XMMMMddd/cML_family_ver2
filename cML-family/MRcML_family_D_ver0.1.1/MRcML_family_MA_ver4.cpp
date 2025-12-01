// [[Rcpp::depends(RcppArmadillo)]]
#include <RcppArmadillo.h>
#include <cmath>
#include <vector>
#include <algorithm>

using namespace arma;
using namespace Rcpp;

// =================================================================
// 1. 基础结构
// =================================================================

struct RunResult {
    double alpha;
    double d1;
    double d2;         // 新增 d2
    mat gamma_est;     // N x 3
    uvec Sf;           // Set A
    uvec St;           // Set B
    bool success;
    double bic;
};

// 辅助函数: 获取权重矩阵 W_j (3x3)
// 对应文档 1.1 核心矩阵定义
mat get_weight_matrix(bool in_A, bool in_B, const mat& Sigma) {
    if (in_A && in_B) {
        // A cap B: 全逆矩阵
        return inv(Sigma);
    } else if (in_A && !in_B) {
        // A cap B^c: 仅保留 sigma^{-2}_{beta_o}
        mat out = zeros(3, 3);
        out(0,0) = 1.0 / Sigma(0,0);
        return out;
    } else {
        // A^c: 全 0
        return zeros(3, 3);
    }
}

// 辅助函数: 构造转换矩阵 M_j (3x3)
// 对应文档: M_j(alpha, d)
// [ alpha,  0,     0    ]
// [ d1,     alpha, 0    ]
// [ d2,     0,     alpha]
mat get_m_matrix(double alpha, double d1, double d2) {
    mat M = zeros(3, 3);
    // Row 0 (Child)
    M(0, 0) = alpha;
    // Row 1 (Father)
    M(1, 0) = d1;  M(1, 1) = alpha;
    // Row 2 (Mother)
    M(2, 0) = d2;  M(2, 2) = alpha;
    return M;
}

// 辅助函数: 构造设计矩阵 H_j (3x3)
// 对应文档: 步骤 3 的设计矩阵
// Params Order: [alpha, d1, d2]
// Data Order:   [gamma_o, gamma_f, gamma_m]
mat get_design_matrix_H(bool in_A, bool in_B, const vec& gamma_curr) {
    // gamma_curr: [gamma_o, gamma_f, gamma_m]
    double go = gamma_curr(0);
    double gf = gamma_curr(1);
    double gm = gamma_curr(2);

    mat H = zeros(3, 3);

    if (in_A) {
        // --- Row 0: Beta_o ---
        // Eq: alpha * gamma_o
        H(0, 0) = go; // coeff for alpha
        // d1, d2 coeffs are 0

        if (in_B) {
            // --- Row 1: Beta_f ---
            // Eq: alpha * gamma_f + d1 * gamma_o
            H(1, 0) = gf; // coeff for alpha
            H(1, 1) = go; // coeff for d1

            // --- Row 2: Beta_m ---
            // Eq: alpha * gamma_m + d2 * gamma_o
            H(2, 0) = gm; // coeff for alpha
            H(2, 2) = go; // coeff for d2
        }
    }
    return H;
}

// =================================================================
// 2. BIC 计算 (3D Version)
// =================================================================
double calc_bic_3d(double alpha, double d1, double d2,
                   const mat& gamma_est,
                   const mat& beta_obs,
                   const field<mat>& sigma_out,
                   const uvec& Sf, const uvec& St,
                   int n, double p, double q) {

    if (!std::isfinite(alpha) || !std::isfinite(d1) || !std::isfinite(d2)) return 1e16;

    int J = beta_obs.n_rows;
    double t2 = 0;
    int a = Sf.n_elem, b = St.n_elem;

    std::vector<bool> is_Sf(J, false); for(auto i : Sf) is_Sf[i] = true;
    std::vector<bool> is_St(J, false); for(auto i : St) is_St[i] = true;

    mat M = get_m_matrix(alpha, d1, d2);

    for(int j=0; j<J; ++j) {
        mat W = get_weight_matrix(is_Sf[j], is_St[j], sigma_out(j));
        vec pred = M * gamma_est.row(j).t();
        vec res = beta_obs.row(j).t() - pred; // 3x1
        t2 += 0.5 * as_scalar(res.t() * W * res);
    }

    double ln = std::log((double)n);

    // 惩罚项计算:
    // 3*J: Gamma 潜变量 (每位点3个)
    // p*(J-a): 排除 A 集合 (丢失 Child 信息) -> 实际上这里根据原逻辑保留
    // q*2*(J-b): 排除 B 集合 (丢失 Father & Mother 信息，共2维度)
    double pen = ln*3*J + ln*q*(2*(J-b)) + ln*p*(J-a);

    return pen + 2 * t2;
}

// =================================================================
// 3. 核心迭代算法 (3D + Ridge)
// =================================================================
RunResult run_cml_core_3d(const mat& beta_hat_exp,  // Nx3
                          const mat& beta_hat_out,  // Nx3
                          const field<mat>& sigma_exp, // 3x3
                          const field<mat>& sigma_out, // 3x3
                          int a, int b,
                          double alpha_init,
                          double d1_init, double d2_init,
                          double lambda,  // Ridge Penalty
                          int max_iter,
                          double tol,
                          int n, double p, double q) {

    int J = beta_hat_exp.n_rows;
    double alpha_k = alpha_init;
    double d1_k = d1_init;
    double d2_k = d2_init;

    mat gamma_k = beta_hat_exp; // Nx3
    uvec S_f, S_t;
    bool converged = false;

    // 构造正则化矩阵 P (3x3)
    // Params: [alpha, d1, d2]
    // 只惩罚 d1, d2 (Indices 1, 2)
    mat P_mat = zeros(3, 3);
    P_mat(1, 1) = lambda;
    P_mat(2, 2) = lambda;

    for (int k = 0; k < max_iter; ++k) {

        // --- [Step 1] Selection (A & B) ---
        vec f_val(J), t_val(J);
        mat M = get_m_matrix(alpha_k, d1_k, d2_k);

        for(int j = 0; j < J; ++j) {
            double go = gamma_k(j, 0);

            // 1. Offspring fit (index 0)
            double s_oo = sigma_out(j)(0,0);
            double d_child = beta_hat_out(j,0) - alpha_k * go;
            f_val(j) = (d_child * d_child) / s_oo;

            // 2. Parental fit (indices 1 & 2)
            // 计算残差 res_j (3x1)
            vec pred_full = M * gamma_k.row(j).t();
            vec res_full = beta_hat_out.row(j).t() - pred_full;

            // 提取父母部分的残差 (Rows 1,2)
            vec res_parents = res_full.subvec(1, 2);

            // 提取 W_j 对应父母的子矩阵
            // 注意：这里需要完整的 W_j (假设 j \in A \cap B) 来评估 t_j
            mat W_full = inv(sigma_out(j));
            mat W_sub = W_full.submat(1, 1, 2, 2); // Rows 1-2, Cols 1-2

            t_val(j) = as_scalar(res_parents.t() * W_sub * res_parents);
        }

        uvec f_ord = sort_index(f_val);
        uvec t_ord = sort_index(t_val);
        if (a > 0) S_f = f_ord.head(a); else S_f.reset();
        if (b > 0) S_t = t_ord.head(b); else S_t.reset();

        std::vector<bool> is_Sf(J, false); for(auto idx : S_f) is_Sf[idx] = true;
        std::vector<bool> is_St(J, false); for(auto idx : S_t) is_St[idx] = true;

        // --- [Step 2] Update Gamma (3x3 GLS) ---
        for(int j=0; j<J; ++j) {
            mat Sig_g_inv = inv(sigma_exp(j)); // 3x3
            mat W = get_weight_matrix(is_Sf[j], is_St[j], sigma_out(j)); // 3x3

            mat MtW = M.t() * W;
            mat LHS_g = Sig_g_inv + MtW * M;
            vec RHS_g = Sig_g_inv * beta_hat_exp.row(j).t() + MtW * beta_hat_out.row(j).t();

            vec g_new;
            solve(g_new, LHS_g, RHS_g, solve_opts::fast);
            gamma_k.row(j) = g_new.t();
        }

        // --- [Step 3] Update Parameters (Alpha, d1, d2) ---
        mat LHS_phi(3, 3, fill::zeros);
        vec RHS_phi(3, fill::zeros);

        for(int j = 0; j < J; ++j) {
            mat W = get_weight_matrix(is_Sf[j], is_St[j], sigma_out(j));
            if (accu(abs(W)) < 1e-12) continue;

            // H matrix (3x3)
            mat H = get_design_matrix_H(is_Sf[j], is_St[j], gamma_k.row(j).t());

            mat HtW = H.t() * W;
            LHS_phi += HtW * H;
            RHS_phi += HtW * beta_hat_out.row(j).t();
        }

        // *** Ridge Penalty ***
        LHS_phi += P_mat;

        vec sol;
        bool solve_success = solve(sol, LHS_phi, RHS_phi, solve_opts::fast + solve_opts::no_approx);
        if (!solve_success) sol = pinv(LHS_phi) * RHS_phi;

        double alpha_next = sol(0);
        double d1_next = sol(1);
        double d2_next = sol(2);

        double max_diff = std::max({
            std::abs(alpha_next - alpha_k),
            std::abs(d1_next - d1_k),
            std::abs(d2_next - d2_k)
        });

        alpha_k = alpha_next;
        d1_k = d1_next;
        d2_k = d2_next;

        if (max_diff < tol) {
            converged = true;
            break;
        }
    }

    if (!std::isfinite(alpha_k) || !std::isfinite(d1_k) || !std::isfinite(d2_k)) converged = false;

    RunResult res;
    res.alpha = alpha_k;
    res.d1 = d1_k;
    res.d2 = d2_k;
    res.gamma_est = gamma_k;
    res.Sf = S_f;
    res.St = S_t;
    res.success = converged;
    res.bic = calc_bic_3d(alpha_k, d1_k, d2_k, gamma_k, beta_hat_out, sigma_out, S_f, S_t, n, p, q);

    return res;
}

// =================================================================
// 4. SE 计算 (3D + Lambda Correction)
// =================================================================
vec calc_se_corrected_3d(double alpha_hat, double d1_hat, double d2_hat,
                      const mat& gamma_est,
                      const field<mat>& sigma_exp,
                      const field<mat>& sigma_out,
                      const uvec& Sf, const uvec& St,
                      double lambda) {

    vec out = {NA_REAL, NA_REAL, NA_REAL}; // [se_alpha, se_d1, se_d2]
    if (!std::isfinite(alpha_hat)) return out;

    int J = gamma_est.n_rows;
    std::vector<bool> is_Sf(J, false); for(auto i : Sf) is_Sf[i] = true;
    std::vector<bool> is_St(J, false); for(auto i : St) is_St[i] = true;

    mat Info_theta = zeros(3, 3);
    mat Correction_term = zeros(3, 3);
    mat M = get_m_matrix(alpha_hat, d1_hat, d2_hat);

    for(int j=0; j<J; ++j) {
        bool in_A = is_Sf[j];
        bool in_B = is_St[j];

        uvec idx;
        if (in_A && in_B) idx = {0, 1, 2}; // All 3
        else if (in_A && !in_B) idx = {0}; // Only Child
        else continue;

        mat Sig_o_sub = sigma_out(j).submat(idx, idx);
        mat W_o = inv(Sig_o_sub);
        mat W_e = inv(sigma_exp(j)); // 3x3

        mat M_sub = M.rows(idx);
        mat H_full = get_design_matrix_H(in_A, in_B, gamma_est.row(j).t());
        mat H_sub = H_full.rows(idx); // Rows varies, Cols = 3

        // Block 1: Theta-Theta
        mat I_tt_j = H_sub.t() * W_o * H_sub;
        // Block 2: Gamma-Gamma
        mat I_gg_j = W_e + M_sub.t() * W_o * M_sub;
        // Block 3: Theta-Gamma
        mat I_tg_j = H_sub.t() * W_o * M_sub;

        mat inv_I_gg;
        if (!inv(inv_I_gg, I_gg_j)) inv_I_gg = pinv(I_gg_j);

        mat correction_j = I_tg_j * inv_I_gg * I_tg_j.t();

        Info_theta += I_tt_j;
        Correction_term += correction_j;
    }

    mat Info_final = Info_theta - Correction_term;

    // *** SE Correction with Penalty ***
    mat P_mat = zeros(3, 3);
    P_mat(1, 1) = lambda;
    P_mat(2, 2) = lambda;
    mat Info_penalized = Info_final + P_mat;

    mat Cov;
    if (!inv(Cov, Info_penalized)) Cov = pinv(Info_penalized);

    if (Cov(0,0) > 0) out(0) = std::sqrt(Cov(0,0));
    if (Cov(1,1) > 0) out(1) = std::sqrt(Cov(1,1));
    if (Cov(2,2) > 0) out(2) = std::sqrt(Cov(2,2));

    return out;
}

// =================================================================
// 5. 导出接口 (3D Version)
// =================================================================
// [[Rcpp::export]]
DataFrame tune_cml_grid_3d(
    const vec& a_vals, const vec& b_vals,
    const mat& beta_hat_exp, const mat& beta_hat_out,
    const field<mat>& beta_sigma_exp, const field<mat>& beta_sigma_out,
    int n, double p, double q,
    double lambda, // Lambda input
    int n_runs = 5
) {
    int n_a = a_vals.n_elem;
    int n_b = b_vals.n_elem;
    int n_total = n_a * n_b;

    // Init ranges
    vec start_alpha = linspace(-0.5, 0.5, n_runs);
    vec start_d     = linspace(-0.2, 0.2, n_runs);

    vec res_a(n_total), res_b(n_total);
    vec res_alpha(n_total), res_d1(n_total), res_d2(n_total);
    vec res_se_alpha(n_total), res_se_d1(n_total), res_se_d2(n_total);
    vec res_bic(n_total);

    int idx = 0;

    for(int i = 0; i < n_a; ++i) {
        int a = a_vals[i];
        for(int j = 0; j < n_b; ++j) {
            int b = b_vals[j];

            double best_bic = 1e16;
            RunResult best_res;
            best_res.success = false;

            for(int r = 0; r < n_runs; ++r) {
                double init_a = start_alpha(r % start_alpha.n_elem);
                double init_d1 = start_d(r % start_d.n_elem);
                double init_d2 = init_d1; // Start symmetric

                RunResult temp = run_cml_core_3d(
                    beta_hat_exp, beta_hat_out, beta_sigma_exp, beta_sigma_out,
                    a, b, init_a, init_d1, init_d2,
                    lambda,
                    100, 1e-6, n, p, q
                );

                if(temp.success) {
                    if(temp.bic < best_bic) {
                        best_bic = temp.bic;
                        best_res = temp;
                    }
                }
            }

            res_a(idx) = a;
            res_b(idx) = b;

            if (best_res.success) {
                res_alpha(idx) = best_res.alpha;
                res_d1(idx)    = best_res.d1;
                res_d2(idx)    = best_res.d2;
                res_bic(idx)   = best_res.bic;

                vec se_vec = calc_se_corrected_3d(
                    best_res.alpha, best_res.d1, best_res.d2,
                    best_res.gamma_est,
                    beta_sigma_exp, beta_sigma_out,
                    best_res.Sf, best_res.St,
                    lambda
                );

                res_se_alpha(idx) = se_vec(0);
                res_se_d1(idx)    = se_vec(1);
                res_se_d2(idx)    = se_vec(2);

            } else {
                res_alpha(idx) = NA_REAL; res_d1(idx) = NA_REAL; res_d2(idx) = NA_REAL;
                res_bic(idx) = NA_REAL;
                res_se_alpha(idx) = NA_REAL; res_se_d1(idx) = NA_REAL; res_se_d2(idx) = NA_REAL;
            }
            idx++;
        }
    }

    return DataFrame::create(Named("a") = res_a,
                             Named("b") = res_b,
                             Named("alpha_hat") = res_alpha,
                             Named("d1_hat") = res_d1,
                             Named("d2_hat") = res_d2,
                             Named("std_error") = res_se_alpha,
                             Named("std_error_d1") = res_se_d1,
                             Named("std_error_d2") = res_se_d2,
                             Named("bic") = res_bic);
}