// [[Rcpp::depends(RcppArmadillo)]]
#include <RcppArmadillo.h>
#include <cmath>

using namespace arma;
using namespace Rcpp;

// =================================================================
// 1. 基础结构与辅助函数
// =================================================================

struct RunResult {
    double alpha;
    double r_f;       
    double r_m;       
    uvec Sf;
    uvec St;
    bool success;     
    double bic;       
};

// 辅助函数: 快速求子矩阵逆 (保持不变)
mat inv_M_j_fast(bool in_Sf, bool in_St, const mat& Sigma) {
    if (in_Sf && in_St) {
        return inv(Sigma); 
    } else if (in_Sf && !in_St) {
        mat out = zeros(3, 3);
        out(0,0) = 1.0 / Sigma(0,0);
        return out;
    } else if (!in_Sf && in_St) {
        uvec idx = {1, 2};
        mat sub = Sigma.submat(idx, idx);
        mat out = zeros(3, 3);
        out.submat(idx, idx) = inv(sub);
        return out;
    } else {
        return zeros(3, 3);
    }
}

// =================================================================
// 2. BIC 计算 (Fixed Gamma 版本)
// =================================================================
// 修改点：不再计算 Exposure 的残差 t1，因为 gamma = beta_hat_exp
double calc_bic_fixed(double alpha, double r_f, double r_m, 
                      const mat& beta_exp_fixed, 
                      const mat& bho,
                      const field<mat>& so,
                      const uvec& Sf, const uvec& St,
                      int n, double p, double q) {
    
    if (!std::isfinite(alpha) || !std::isfinite(r_f) || !std::isfinite(r_m)) return 1e16;
    
    int J = beta_exp_fixed.n_rows;
    double t2 = 0; // 只保留 Outcome 的残差项
    int a = Sf.n_elem, b = St.n_elem;
    
    std::vector<bool> is_Sf(J, false); for(auto i : Sf) is_Sf[i] = true;
    std::vector<bool> is_St(J, false); for(auto i : St) is_St[i] = true;
    
    // Theta = diag(alpha, alpha+r_f, alpha+r_m)
    vec theta_vec = {alpha, alpha + r_f, alpha + r_m};
    mat Theta = diagmat(theta_vec);

    for(int j=0; j<J; ++j) {
        // Part 1: Exposure residuals -> 移除，视为 0
        
        // Part 2: Outcome residuals
        // residual = beta_out - Theta * beta_exp
        mat invSo = inv_M_j_fast(is_Sf[j], is_St[j], so(j));
        vec d2 = bho.row(j).t() - Theta * beta_exp_fixed.row(j).t();
        t2 += 0.5 * as_scalar(d2.t() * invSo * d2);
    }
    
    double ln = std::log((double)n);
    // 惩罚项：依然惩罚有效集合的大小
    double pen = ln*2*J + ln*q*(2*(J-b)) + ln*p*(J-a);
    
    return pen + 2 * t2; 
}

// =================================================================
// 3. 核心迭代算法 (Fixed Gamma)
// =================================================================
// 修改点：移除 Gamma 更新步骤，Design Matrix D_j 直接使用 beta_hat_exp
RunResult run_cml_core_fixed(const mat& beta_hat_exp, 
                             const mat& beta_hat_out,
                             const field<mat>& sigma_out,
                             int a, int b, 
                             double alpha_init, 
                             double r_f_init,
                             double r_m_init,
                             int max_iter, 
                             double tol) {
    
    int J = beta_hat_exp.n_rows;
    double alpha_k = alpha_init;
    double rf_k = r_f_init;
    double rm_k = r_m_init;
    
    // Gamma 固定为观测值
    const mat& gamma_fixed = beta_hat_exp; 
    
    uvec S_f, S_t;
    bool converged = false;
    
    for (int k = 0; k < max_iter; ++k) {
        vec theta_vec = {alpha_k, alpha_k + rf_k, alpha_k + rm_k};
        mat Theta = diagmat(theta_vec); // Theta 随参数更新而变化

        // --- [Step 1] 筛选集合 (Selection) ---
        // 使用固定的 gamma_fixed 计算残差得分
        vec f_val(J), t_val(J);
        for(int j = 0; j < J; ++j) {
            // Child validity score
            double s_oo = sigma_out(j)(0,0);
            double d1 = beta_hat_out(j,0) - alpha_k * gamma_fixed(j,0);
            f_val(j) = (d1*d1)/s_oo;
            
            // Parents validity score
            vec d_par(2);
            d_par(0) = beta_hat_out(j,1) - (alpha_k + rf_k) * gamma_fixed(j,1);
            d_par(1) = beta_hat_out(j,2) - (alpha_k + rm_k) * gamma_fixed(j,2);
            
            mat s_fm = sigma_out(j).submat(1,1,2,2);
            t_val(j) = as_scalar(d_par.t() * inv(s_fm) * d_par);
        }
        
        uvec f_ord = sort_index(f_val);
        uvec t_ord = sort_index(t_val);
        if (a > 0) S_f = f_ord.head(a); else S_f.reset();
        if (b > 0) S_t = t_ord.head(b); else S_t.reset();
        
        std::vector<bool> is_Sf(J, false);
        std::vector<bool> is_St(J, false);
        for(auto idx : S_f) is_Sf[idx] = true;
        for(auto idx : S_t) is_St[idx] = true;

        // --- [Step 2] 更新 Gamma --- 
        // **已移除** (Implicitly gamma_next = gamma_fixed)
        
        // --- [Step 3] 更新 Alpha, r_f, r_m ---
        mat A_sum(3, 3, fill::zeros);
        vec b_sum(3, fill::zeros);
        
        for(int j = 0; j < J; ++j) {
            mat inv_S_out = inv_M_j_fast(is_Sf[j], is_St[j], sigma_out(j));
            
            // 使用 beta_hat_exp 构造设计矩阵
            double g_o = gamma_fixed(j, 0);
            double g_f = gamma_fixed(j, 1);
            double g_m = gamma_fixed(j, 2);
            
            // Design Matrix D_j (3x3)
            // Model: b_out ~ D_j * [alpha, rf, rm]^T
            mat D_j(3, 3, fill::zeros);
            D_j(0, 0) = g_o; 
            D_j(1, 0) = g_f; D_j(1, 1) = g_f;
            D_j(2, 0) = g_m; D_j(2, 2) = g_m;
            
            mat Dt_W = D_j.t() * inv_S_out;
            A_sum += Dt_W * D_j;
            b_sum += Dt_W * beta_hat_out.row(j).t();
        }
        
        vec sol;
        bool solve_success = solve(sol, A_sum, b_sum, solve_opts::fast + solve_opts::no_approx);
        
        if (!solve_success) {
            mat A_ridge = A_sum + eye(3, 3) * 1e-6; 
            solve_success = solve(sol, A_ridge, b_sum);
        }
        if (!solve_success) {
            sol = pinv(A_sum) * b_sum;
        }

        double alpha_next = sol(0);
        double rf_next = sol(1);
        double rm_next = sol(2);
        
        // Convergence check
        double max_diff = std::max({
            std::abs(alpha_next - alpha_k),
            std::abs(rf_next - rf_k),
            std::abs(rm_next - rm_k)
        });
        
        if (max_diff < tol) {
            alpha_k = alpha_next;
            rf_k = rf_next;
            rm_k = rm_next;
            converged = true;
            break;
        }
        alpha_k = alpha_next;
        rf_k = rf_next;
        rm_k = rm_next;
    }
    
    if (!arma::is_finite(alpha_k) || !arma::is_finite(rf_k) || !arma::is_finite(rm_k)) {
        converged = false;
    }
    
    RunResult res;
    res.alpha = alpha_k;
    res.r_f = rf_k;
    res.r_m = rm_k;
    // res.gamma 已移除
    res.Sf = S_f;
    res.St = S_t;
    res.success = converged;
    res.bic = 1e16; 
    
    return res;
}

// =================================================================
// 4. SE 计算 (保持原逻辑，只需确保输入正确)
// =================================================================
// 虽然我们固定了 Gamma，但 SE 计算通常考虑 beta_exp 的测量误差（IVW 假设）。
// 原有的 SE 函数计算了 total Variance V = Sigma_out + Theta * Sigma_exp * Theta^T
// 这对于 Fixed Gamma (IVW-style) 依然是合理的近似（考虑了双向测量误差）。
vec calc_se_split_cpp(double alpha_hat, double rf_hat, double rm_hat,
                      const mat& beta_hat_exp, const mat& beta_hat_out, 
                      const field<mat>& sigma_exp, const field<mat>& sigma_out,
                      const uvec& Sf, const uvec& St) {
    
    vec out = {NA_REAL, NA_REAL, NA_REAL};
    if (!std::isfinite(alpha_hat) || !std::isfinite(rf_hat) || !std::isfinite(rm_hat)) return out;

    int J = beta_hat_exp.n_rows;
    std::vector<bool> is_Sf(J, false); for(auto i : Sf) is_Sf[i] = true;
    std::vector<bool> is_St(J, false); for(auto i : St) is_St[i] = true;
    
    mat Info = zeros(3, 3);
    
    vec drf_vec = {0.0, 1.0, 0.0}; mat D_rf = diagmat(drf_vec); 
    vec drm_vec = {0.0, 0.0, 1.0}; mat D_rm = diagmat(drm_vec);
    vec theta_vec = {alpha_hat, alpha_hat + rf_hat, alpha_hat + rm_hat};
    mat Theta = diagmat(theta_vec);

    std::vector<mat> D_params = { eye(3,3), D_rf, D_rm };

    for(int j=0; j<J; ++j) {
        bool f = is_Sf[j], t = is_St[j];
        
        // Slicing Logic (Same as before)
        uvec slice_idx;
        bool valid_slice = false;
        if(f && t) { slice_idx = {0, 1, 2}; valid_slice = true; } 
        else if (f && !t) { slice_idx = {0}; valid_slice = true; } 
        else if (!f && t) { slice_idx = {1, 2}; valid_slice = true; }
        
        if (!valid_slice) continue;
        
        vec be = beta_hat_exp.row(j).subvec(slice_idx(0), slice_idx(slice_idx.n_elem-1)).t();
        vec bo = beta_hat_out.row(j).subvec(slice_idx(0), slice_idx(slice_idx.n_elem-1)).t();
        mat Se = sigma_exp(j).submat(slice_idx, slice_idx);
        mat So = sigma_out(j).submat(slice_idx, slice_idx);
        mat Th_sub = Theta.submat(slice_idx, slice_idx);
        std::vector<mat> Dp_sub(3);
        for(int k=0; k<3; ++k) Dp_sub[k] = D_params[k].submat(slice_idx, slice_idx);
        
        vec u = bo - Th_sub * be;
        mat V = So + Th_sub * Se * Th_sub;
        mat S = inv(V); 
        
        std::vector<vec> d_vecs(3);
        std::vector<mat> M_mats(3);
        for(int k=0; k<3; ++k) {
            d_vecs[k] = -Dp_sub[k] * be;
            M_mats[k] = Se * Dp_sub[k] + Dp_sub[k] * Se; 
        }
        vec Su = S * u;
        for(int r=0; r<3; ++r) {
            for(int c=r; c<3; ++c) {
                vec SMS_u_c = S * M_mats[c] * Su;
                vec SMS_u_r = S * M_mats[r] * Su;
                double t1 = as_scalar(d_vecs[r].t() * S * d_vecs[c]);
                double t2 = -as_scalar(d_vecs[r].t() * SMS_u_c) - as_scalar(d_vecs[c].t() * SMS_u_r);
                double t3 = 0.5 * as_scalar(Su.t() * M_mats[r] * SMS_u_c);
                double val = t1 + t2 + t3;
                Info(r,c) += val;
                if(r != c) Info(c,r) += val;
            }
        }
    }
    
    mat Cov;
    bool success = inv(Cov, Info);
    if(success) {
        if(Cov(0,0) > 0) out(0) = std::sqrt(Cov(0,0)); 
        if(Cov(1,1) > 0) out(1) = std::sqrt(Cov(1,1)); 
        if(Cov(2,2) > 0) out(2) = std::sqrt(Cov(2,2)); 
    }
    return out;
}

// =================================================================
// 5. 导出接口: tune_cml_grid_fixed_gamma
// =================================================================
// [[Rcpp::export]]
DataFrame tune_cml_grid_fixed_gamma(
    const vec& a_vals, const vec& b_vals,
    const mat& beta_hat_exp, const mat& beta_hat_out,
    const field<mat>& beta_sigma_exp, const field<mat>& beta_sigma_out,
    int n, double p, double q,
    int n_runs = 5
) {
    int n_a = a_vals.n_elem;
    int n_b = b_vals.n_elem;
    int n_total = n_a * n_b;
    
    vec start_alpha = linspace(-0.5, 0.5, n_runs); 
    vec start_ram   = linspace(-0.2, 0.2, n_runs);
    
    vec res_a(n_total), res_b(n_total);
    vec res_alpha(n_total);
    vec res_rf(n_total), res_rm(n_total); 
    vec res_se_alpha(n_total), res_se_rf(n_total), res_se_rm(n_total); 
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
                double init_r = start_ram(r % start_ram.n_elem);
                
                // 调用 Fixed Gamma 版本的核心函数
                RunResult temp = run_cml_core_fixed(
                    beta_hat_exp, beta_hat_out, beta_sigma_out,
                    a, b, init_a, init_r, init_r, 100, 1e-6
                );
                
                if(temp.success) {
                    // 调用 Fixed Gamma 版本的 BIC 计算
                    double current_bic = calc_bic_fixed(
                        temp.alpha, temp.r_f, temp.r_m, 
                        beta_hat_exp, // 使用固定的 beta_hat_exp
                        beta_hat_out, 
                        beta_sigma_out, 
                        temp.Sf, temp.St, n, p, q
                    );
                    
                    if(current_bic < best_bic) {
                        best_bic = current_bic;
                        best_res = temp;
                        best_res.bic = current_bic;
                    }
                }
            }
            
            res_a(idx) = a;
            res_b(idx) = b;
            
            if (best_res.success) {
                res_alpha(idx) = best_res.alpha;
                res_rf(idx)    = best_res.r_f;
                res_rm(idx)    = best_res.r_m;
                res_bic(idx)   = best_res.bic;
                
                vec se_vec = calc_se_split_cpp(
                    best_res.alpha, best_res.r_f, best_res.r_m,
                    beta_hat_exp, beta_hat_out,
                    beta_sigma_exp, beta_sigma_out,
                    best_res.Sf, best_res.St
                );
                
                res_se_alpha(idx) = se_vec(0);
                res_se_rf(idx)    = se_vec(1);
                res_se_rm(idx)    = se_vec(2);
                
            } else {
                res_alpha(idx) = NA_REAL;
                res_rf(idx) = NA_REAL; res_rm(idx) = NA_REAL;
                res_bic(idx) = NA_REAL;
                res_se_alpha(idx) = NA_REAL; res_se_rf(idx) = NA_REAL; res_se_rm(idx) = NA_REAL;
            }
            
            idx++;
        }
    }
    
    return DataFrame::create(Named("a") = res_a,
                             Named("b") = res_b,
                             Named("alpha_hat") = res_alpha,
                             Named("rf_hat") = res_rf,
                             Named("rm_hat") = res_rm,
                             Named("std_error") = res_se_alpha,
                             Named("std_error_rf") = res_se_rf,
                             Named("std_error_rm") = res_se_rm,
                             Named("bic") = res_bic);
}