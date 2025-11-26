// [[Rcpp::depends(RcppArmadillo)]]
#include <RcppArmadillo.h>
using namespace Rcpp;
using namespace arma;

// --- 辅助函数 1: 快速求子矩阵逆 (同前) ---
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

// --- 辅助函数 2: 单次运行 cML 迭代 (核心算法) ---
// 返回一个简单的结构体或 List，包含 alpha, gamma, converged
struct RunResult {
    double alpha;
    mat gamma;
    uvec Sf; // 0-based
    uvec St; // 0-based
    bool success; // 是否收敛/有限
};

RunResult run_cml_core(const mat& beta_hat_exp, 
                       const mat& beta_hat_out,
                       const field<mat>& inv_sigma_exp,
                       const field<mat>& sigma_out,
                       int a, int b, 
                       double alpha_init, int max_iter, double tol) {
    
    int J = beta_hat_exp.n_rows;
    double alpha_k = alpha_init;
    mat gamma_k = beta_hat_exp;
    uvec S_f, S_t;
    bool converged = false;
    
    for (int k = 0; k < max_iter; ++k) {
        // [Step 1]
        vec f_val(J), t_val(J);
        for(int j = 0; j < J; ++j) {
            double s_oo = sigma_out(j)(0,0);
            double d1 = beta_hat_out(j,0) - alpha_k * gamma_k(j,0);
            f_val(j) = (d1*d1)/s_oo;
            
            vec d_fm = beta_hat_out.row(j).subvec(1,2).t() - alpha_k * gamma_k.row(j).subvec(1,2).t();
            mat s_fm = sigma_out(j).submat(1,1,2,2);
            t_val(j) = as_scalar(d_fm.t() * inv(s_fm) * d_fm);
        }
        
        uvec f_ord = sort_index(f_val);
        uvec t_ord = sort_index(t_val);
        if (a > 0) S_f = f_ord.head(a); else S_f.reset();
        if (b > 0) S_t = t_ord.head(b); else S_t.reset();
        
        std::vector<bool> is_Sf(J, false);
        std::vector<bool> is_St(J, false);
        for(auto idx : S_f) is_Sf[idx] = true;
        for(auto idx : S_t) is_St[idx] = true;

        // [Step 2]
        mat gamma_next = zeros(J, 3);
        for(int j = 0; j < J; ++j) {
            mat inv_S_out = inv_M_j_fast(is_Sf[j], is_St[j], sigma_out(j));
            mat t1_inv = inv_sigma_exp(j) + (alpha_k*alpha_k)*inv_S_out;
            mat t1 = inv(t1_inv);
            vec t2 = inv_sigma_exp(j)*beta_hat_exp.row(j).t() + alpha_k*(inv_S_out*beta_hat_out.row(j).t());
            gamma_next.row(j) = (t1 * t2).t();
        }
        
        // [Step 3]
        double num = 0, den = 0;
        for(int j = 0; j < J; ++j) {
            mat inv_S_out = inv_M_j_fast(is_Sf[j], is_St[j], sigma_out(j));
            vec g_j = gamma_next.row(j).t();
            num += as_scalar(g_j.t() * inv_S_out * beta_hat_out.row(j).t());
            den += as_scalar(g_j.t() * inv_S_out * g_j);
        }
        
        if (std::abs(den) < 1e-12) break;
        double alpha_next = num / den;
        
        if (std::abs(alpha_next - alpha_k) < tol) {
            alpha_k = alpha_next;
            gamma_k = gamma_next;
            converged = true;
            break;
        }
        alpha_k = alpha_next;
        gamma_k = gamma_next;
    }
    
    // 简单检查结果是否有限
    if (!arma::is_finite(alpha_k) || !gamma_k.is_finite()) converged = false;
    
    return {alpha_k, gamma_k, S_f, S_t, converged};
}

// --- 辅助函数 3: 计算方差 (同前) ---
double calc_se_cpp(double alpha_hat, const mat& beta_hat_exp, const mat& beta_hat_out, 
                   const field<mat>& sigma_exp, const field<mat>& sigma_out,
                   const uvec& Sf, const uvec& St) {
    // 简略版：如果 alpha 不收敛直接返回 NA
    if (!std::isfinite(alpha_hat)) return NA_REAL;

    int J = beta_hat_exp.n_rows;
    std::vector<bool> is_Sf(J, false); for(auto i : Sf) is_Sf[i] = true;
    std::vector<bool> is_St(J, false); for(auto i : St) is_St[i] = true;
    
    double l = 0.0;
    for(int j=0; j<J; ++j) {
        bool f = is_Sf[j], t = is_St[j];
        if(f && t) {
            vec u = beta_hat_out.row(j).t() - alpha_hat*beta_hat_exp.row(j).t();
            mat Sig = sigma_out(j) + alpha_hat*alpha_hat*sigma_exp(j);
            mat Sinv = inv(Sig);
            mat A = Sinv * sigma_exp(j) * Sinv;
            double t1 = as_scalar(beta_hat_exp.row(j)*Sinv*beta_hat_exp.row(j).t() - u.t()*A*u);
            double t2 = 4*alpha_hat*as_scalar(beta_hat_exp.row(j)*A*u);
            mat mid = A*sigma_exp(j)*Sinv + Sinv*sigma_exp(j)*A;
            double t3 = 2*alpha_hat*alpha_hat*as_scalar(u.t()*mid*u);
            l += (t1+t2+t3);
        } else if (f && !t) {
            double u = beta_hat_out(j,0) - alpha_hat*beta_hat_exp(j,0);
            double v = sigma_out(j)(0,0) + alpha_hat*alpha_hat*sigma_exp(j)(0,0);
            double be = beta_hat_exp(j,0), se = sigma_exp(j)(0,0);
            l += (be*be)/v + (4*alpha_hat*be*se*u)/(v*v) - (se*u*u)/(v*v) + (4*alpha_hat*alpha_hat*se*se*u*u)/(pow(v,3));
        } else if (!f && t) {
            uvec idx = {1,2};
            vec u = beta_hat_out.row(j).subvec(1,2).t() - alpha_hat*beta_hat_exp.row(j).subvec(1,2).t();
            mat sub_out = sigma_out(j).submat(idx,idx);
            mat sub_exp = sigma_exp(j).submat(idx,idx);
            vec be = beta_hat_exp.row(j).subvec(1,2).t();
            mat Sig = sub_out + alpha_hat*alpha_hat*sub_exp;
            mat Sinv = inv(Sig);
            mat A = Sinv * sub_exp * Sinv;
            double t1 = as_scalar(be.t()*Sinv*be - u.t()*A*u);
            double t2 = 4*alpha_hat*as_scalar(be.t()*A*u);
            mat mid = A*sub_exp*Sinv + Sinv*sub_exp*A;
            double t3 = 2*alpha_hat*alpha_hat*as_scalar(u.t()*mid*u);
            l += (t1+t2+t3);
        }
    }
    if (l <= 0) return NA_REAL;
    return 1.0 / std::sqrt(l);
}

// --- 辅助函数 4: 计算 BIC (同前) ---
double calc_bic_simple(double alpha, const mat& gamma, 
                       const mat& bhe, const mat& bho,
                       const field<mat>& inv_se, const field<mat>& so,
                       const uvec& Sf, const uvec& St,
                       int n, double p, double q) {
    if (!std::isfinite(alpha)) return NA_REAL;
    
    int J = bhe.n_rows;
    double t1=0, t2=0;
    int a = Sf.n_elem, b = St.n_elem;
    
    std::vector<bool> is_Sf(J, false); for(auto i : Sf) is_Sf[i] = true;
    std::vector<bool> is_St(J, false); for(auto i : St) is_St[i] = true;
    
    for(int j=0; j<J; ++j) {
        vec d1 = bhe.row(j).t() - gamma.row(j).t();
        t1 += 0.5 * as_scalar(d1.t() * inv_se(j) * d1);
        mat invSo = inv_M_j_fast(is_Sf[j], is_St[j], so(j));
        vec d2 = bho.row(j).t() - alpha * gamma.row(j).t();
        t2 += 0.5 * as_scalar(d2.t() * invSo * d2);
    }
    double ln = std::log((double)n);
    double pen = ln*2*J + ln*q*(2*(J-b)) + ln*p*(J-a);
    return pen + 2*(t1+t2);
}

// =================================================================
// 主函数：网格搜索 + 多起点多数投票 (Robust Grid Search)
// =================================================================
// [[Rcpp::export]]
DataFrame tune_cml_grid_majority_cpp(
    const vec& a_vals, const vec& b_vals,
    const mat& beta_hat_exp, const mat& beta_hat_out,
    const field<mat>& beta_sigma_exp, const field<mat>& beta_sigma_out,
    int n, double p, double q,
    int n_runs = 5,              // 新增：重启次数
    int max_iter = 100, 
    double tol = 1e-6,
    double majority_frac = 0.5   // 多数票阈值 (0.5 = >50%)
) {
    int n_a = a_vals.n_elem;
    int n_b = b_vals.n_elem;
    int n_total = n_a * n_b;
    int J = beta_hat_exp.n_rows;
    
    // 预计算逆矩阵
    field<mat> inv_sigma_exp(J);
    for(int j=0; j<J; ++j) inv_sigma_exp(j) = inv(beta_sigma_exp(j));
    
    // 预生成起点 (例如: -1, -0.5, 0, 0.5, 1)
    vec start_points = linspace(-1.0, 1.0, n_runs);
    
    // 结果容器
    vec res_a(n_total), res_b(n_total);
    vec res_alpha(n_total), res_se(n_total), res_bic(n_total);
    
    int idx = 0;
    for(int i = 0; i < n_a; ++i) {
        int a = a_vals[i];
        for(int j = 0; j < n_b; ++j) {
            int b = b_vals[j];
            
            // --- [核心修改] 多起点运行 & 投票 ---
            std::vector<RunResult> runs;
            runs.reserve(n_runs);
            
            // 1. 跑 n_runs 次
            for(int r = 0; r < n_runs; ++r) {
                runs.push_back(run_cml_core(beta_hat_exp, beta_hat_out, inv_sigma_exp, beta_sigma_out,
                                            a, b, start_points(r), max_iter, tol));
            }
            
            // 2. 投票聚类 (简单的两两比较)
            // 定义：如果 |a1-a2| < 5*tol 且 mean(|g1-g2|) < 5*tol，则视为同一类
            double loose_tol = 5.0 * tol;
            ivec votes = zeros<ivec>(n_runs);
            
            for(int r1 = 0; r1 < n_runs; ++r1) {
                if(!runs[r1].success) continue;
                for(int r2 = 0; r2 < n_runs; ++r2) {
                    if(!runs[r2].success) continue;
                    
                    double d_alpha = std::abs(runs[r1].alpha - runs[r2].alpha);
                    double d_gamma = mean(mean(abs(runs[r1].gamma - runs[r2].gamma)));
                    
                    if(d_alpha < loose_tol && d_gamma < loose_tol) {
                        votes(r1)++;
                    }
                }
            }
            
            // 3. 选出票数最多的代表
            int best_idx = -1;
            int max_v = 0;
            for(int r = 0; r < n_runs; ++r) {
                if(votes(r) > max_v) {
                    max_v = votes(r);
                    best_idx = r;
                }
            }
            
            // 检查是否达到多数阈值 (可选，如果不达标就设为 NA)
            // 这里我们采取宽容策略：只要有有效解，就取票数最多的
            // 如果所有都失败，best_idx 仍为 -1
            
            double final_alpha = NA_REAL;
            double final_se = NA_REAL;
            double final_bic = NA_REAL;
            
            if (best_idx != -1 && max_v >= (n_runs * majority_frac)) {
                const RunResult& best_run = runs[best_idx];
                final_alpha = best_run.alpha;
                
                // 仅对胜出者计算 SE 和 BIC
                final_se = calc_se_cpp(final_alpha, beta_hat_exp, beta_hat_out, 
                                       beta_sigma_exp, beta_sigma_out, 
                                       best_run.Sf, best_run.St);
                                       
                final_bic = calc_bic_simple(final_alpha, best_run.gamma, 
                                            beta_hat_exp, beta_hat_out, 
                                            inv_sigma_exp, beta_sigma_out, 
                                            best_run.Sf, best_run.St, 
                                            n, p, q);
            }
            
            res_a(idx) = a;
            res_b(idx) = b;
            res_alpha(idx) = final_alpha;
            res_se(idx) = final_se;
            res_bic(idx) = final_bic;
            
            idx++;
        }
    }
    
    return DataFrame::create(Named("a") = res_a,
                             Named("b") = res_b,
                             Named("alpha_hat") = res_alpha,
                             Named("std_error") = res_se,
                             Named("bic") = res_bic);
}