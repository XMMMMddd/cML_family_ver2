// [[Rcpp::depends(RcppArmadillo)]]
#include <RcppArmadillo.h>

using namespace Rcpp;
using namespace arma;

// =================================================================
// 0. 数据结构
// =================================================================

struct RunResult {
    vec phi;            // [alpha, rf1, rf2]
    mat gamma;          // J x 2
    uvec A_set;         // Index
    uvec B_set;         // Index
    mat InfoMat;        // Fisher Info
    bool converged;
    double obj_val;     // Sum of Squared Errors
};

// =================================================================
// 1. 2维 矩阵构建辅助函数 (不变)
// =================================================================

mat construct_W_j(const mat& Sigma_beta_inv, const mat& Sigma_beta_orig, bool in_A, bool in_B) {
    if (in_A && in_B) {
        return Sigma_beta_inv;
    } else if (!in_A && in_B) {
        mat out = zeros(2, 2);
        out(1, 1) = 1.0 / Sigma_beta_orig(1, 1);
        return out;
    } else if (in_A && !in_B) {
        mat out = zeros(2, 2);
        out(0, 0) = 1.0 / Sigma_beta_orig(0, 0);
        return out;
    } else {
        return zeros(2, 2);
    }
}

mat construct_Theta_j(const vec& phi, bool in_A, bool in_B) {
    double alpha = phi(0);
    double rf1   = phi(1);
    double rf2   = phi(2);

    mat Theta = zeros(2, 2);
    if (in_A && in_B) {
        Theta(0,0) = alpha;
        Theta(1,1) = alpha + rf1;
    } else if (!in_A && in_B) {
        Theta(0,0) = 0;
        Theta(1,1) = alpha + rf2;
    } else if (in_A && !in_B) {
        Theta(0,0) = alpha;
        Theta(1,1) = 0;
    }
    return Theta;
}

mat construct_H_j(const vec& gamma_j, bool in_A, bool in_B) {
    mat H = zeros(2, 3);
    double go = gamma_j(0);
    double gf = gamma_j(1);

    if (in_A && in_B) {
        H(0, 0) = go;
        H(1, 0) = gf; H(1, 1) = gf;
    } else if (!in_A && in_B) {
        H(1, 0) = gf; H(1, 2) = gf;
    } else if (in_A && !in_B) {
        H(0, 0) = go;
    }
    return H;
}

// =================================================================
// 2. 核心优化引擎 (2 Dim) (不变)
// =================================================================

RunResult run_optimization_core(const mat& beta_obs,
                                const mat& gamma_prior,
                                const field<mat>& Sigma_beta,
                                const field<mat>& Sigma_beta_inv,
                                const field<mat>& Sigma_gamma_inv,
                                int a, int b,
                                vec phi_init,
                                int max_iter, double tol) {

    int J = beta_obs.n_rows;
    vec phi = phi_init;
    mat gamma = gamma_prior;

    uvec A_set, B_set;
    bool converged = false;
    double current_obj = 0.0;
    mat Final_InfoMat = zeros(3, 3);
    std::vector<bool> in_A(J, false), in_B(J, false);

    for (int iter = 0; iter < max_iter; ++iter) {
        vec phi_old = phi;

        // Step 1: Update A and B
        vec f_stats(J), t_stats(J);
        double alpha_curr = phi(0);
        double rf_proxy = phi(1);

        for(int j = 0; j < J; ++j) {
            double s_oo = Sigma_beta(j)(0,0);
            double res_o = beta_obs(j,0) - alpha_curr * gamma(j,0);
            f_stats(j) = (res_o * res_o) / s_oo;

            double s_ff = Sigma_beta(j)(1,1);
            double res_f = beta_obs(j,1) - (alpha_curr + rf_proxy) * gamma(j,1);
            t_stats(j) = (res_f * res_f) / s_ff;
        }

        uvec f_ord = sort_index(f_stats);
        uvec t_ord = sort_index(t_stats);

        if(a > 0) A_set = f_ord.head(a); else A_set.reset();
        if(b > 0) B_set = t_ord.head(b); else B_set.reset();

        std::fill(in_A.begin(), in_A.end(), false);
        std::fill(in_B.begin(), in_B.end(), false);
        for(auto i : A_set) in_A[i] = true;
        for(auto i : B_set) in_B[i] = true;

        // Step 2: Update Gamma
        for(int j = 0; j < J; ++j) {
            mat W_j = construct_W_j(Sigma_beta_inv(j), Sigma_beta(j), in_A[j], in_B[j]);
            mat Theta_j = construct_Theta_j(phi, in_A[j], in_B[j]);

            mat Prec = Sigma_gamma_inv(j) + Theta_j.t() * W_j * Theta_j;
            vec rhs = Sigma_gamma_inv(j) * gamma_prior.row(j).t() + Theta_j.t() * W_j * beta_obs.row(j).t();

            gamma.row(j) = solve(Prec, rhs).t();
        }

        // Step 3: Update Phi
        mat H_total = zeros(3, 3);
        vec g_total = zeros(3);
        current_obj = 0.0;

        for(int j = 0; j < J; ++j) {
            mat W_j = construct_W_j(Sigma_beta_inv(j), Sigma_beta(j), in_A[j], in_B[j]);
            mat H_j = construct_H_j(gamma.row(j).t(), in_A[j], in_B[j]);

            H_total += H_j.t() * W_j * H_j;
            g_total += H_j.t() * W_j * beta_obs.row(j).t();

            vec resid = beta_obs.row(j).t() - construct_Theta_j(phi, in_A[j], in_B[j]) * gamma.row(j).t();
            vec dist_prior = gamma_prior.row(j).t() - gamma.row(j).t();

            current_obj += as_scalar(resid.t() * W_j * resid);
            current_obj += as_scalar(dist_prior.t() * Sigma_gamma_inv(j) * dist_prior);
        }

        mat I_reg = eye(3, 3) * 1e-8;
        vec phi_new = solve(H_total + I_reg, g_total);
        phi = phi_new;

        if (norm(phi - phi_old, 2) < tol) {
            Final_InfoMat = H_total;
            converged = true;
            break;
        }
        if (iter == max_iter - 1) Final_InfoMat = H_total;
    }

    return {phi, gamma, A_set, B_set, Final_InfoMat, converged, current_obj};
}

vec calculate_se(const mat& InfoMat) {
    mat Cov;
    bool success = inv_sympd(Cov, InfoMat);
    if (!success) Cov = pinv(InfoMat);
    return sqrt(Cov.diag());
}

// =================================================================
// 3. 接口函数：只计算特定的 A 和 B
// =================================================================

// [[Rcpp::export]]
List fit_cml_single_cpp(
    int a, int b,                     // 指定的 a 和 b (Scalar)
    const mat& beta_hat_exp,          // 3 cols
    const mat& beta_hat_out,          // 3 cols
    const field<mat>& beta_sigma_exp, // 3x3 matrices
    const field<mat>& beta_sigma_out, // 3x3 matrices
    int n, double p, double q,
    int n_runs = 5
) {
    int J = beta_hat_exp.n_rows;

    // --- 内部数据预处理：截取前2维 (Offspring, Father) ---
    mat beta_hat_exp_2d = beta_hat_exp.cols(0, 1);
    mat beta_hat_out_2d = beta_hat_out.cols(0, 1);

    field<mat> Sigma_beta_2d(J);
    field<mat> Sigma_beta_inv_2d(J);
    field<mat> Sigma_gamma_inv_2d(J);

    for(int j=0; j<J; ++j) {
        mat s_out = beta_sigma_out(j).submat(0, 0, 1, 1);
        mat s_exp = beta_sigma_exp(j).submat(0, 0, 1, 1);
        Sigma_beta_2d(j) = s_out;
        Sigma_beta_inv_2d(j) = inv(s_out);
        Sigma_gamma_inv_2d(j) = inv(s_exp);
    }
    // ----------------------------------------------------

    std::vector<RunResult> runs;
    // 仍然运行多次以确保不陷入局部最优
    for(int r = 0; r < n_runs; ++r) {
        double init_alpha = R::runif(0.5, 1.5);
        vec phi_init = zeros(3); phi_init(0) = init_alpha;

        runs.push_back(run_optimization_core(
            beta_hat_out_2d, beta_hat_exp_2d,
            Sigma_beta_2d, Sigma_beta_inv_2d, Sigma_gamma_inv_2d,
            a, b, phi_init, 100, 1e-5
        ));
    }

    int best_idx = -1;
    double min_obj = 1e300;
    for(int r=0; r<n_runs; ++r) {
        if(runs[r].converged && runs[r].obj_val < min_obj) {
            min_obj = runs[r].obj_val;
            best_idx = r;
        }
    }

    if (best_idx != -1) {
        const RunResult& best = runs[best_idx];
        vec se = calculate_se(best.InfoMat);

        double ln_n = std::log((double)n);
        double penalty = ln_n * (2.0 * J + q * 2.0 * (J - b) + p * (J - a));
        double bic = best.obj_val + penalty;

        // 返回详细结果列表
        return List::create(
            Named("converged") = true,
            Named("alpha")     = best.phi(0),
            Named("rf1")       = best.phi(1),
            Named("rf2")       = best.phi(2),
            Named("se_alpha")  = se(0),
            Named("se_rf1")    = se(1),
            Named("se_rf2")    = se(2),
            Named("bic")       = bic,
            Named("obj_val")   = best.obj_val,
            Named("A_set")     = best.A_set + 1, // 转换为 R 的 1-based index
            Named("B_set")     = best.B_set + 1  // 转换为 R 的 1-based index
        );
    } else {
        // 未收敛
        return List::create(
            Named("converged") = false,
            Named("bic")       = NA_REAL
        );
    }
}