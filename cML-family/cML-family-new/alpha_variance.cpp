// [[Rcpp::depends(RcppArmadillo)]]
#include <RcppArmadillo.h>
#include <unordered_set>
using namespace Rcpp;

static inline std::unordered_set<int> to_set(const IntegerVector &v) {
  std::unordered_set<int> s;
  s.reserve(v.size());
  for (int x : v) s.insert(x);
  return s;
}

static inline arma::mat safe_inv(const arma::mat &M) {
  arma::mat invM;
  bool ok = arma::inv_sympd(invM, M);
  if (!ok) invM = arma::inv(M);
  return invM;
}

// [[Rcpp::export]]
Rcpp::List calculate_alpha_variance_internal_two_cpp(
  const double alpha_hat,
  const arma::mat& beta_hat_out,      // J x K
  const arma::mat& beta_hat_exp,      // J x K
  const Rcpp::List& beta_sigma_out,   // length J, each K x K
  const Rcpp::List& beta_sigma_exp,   // length J, each K x K
  const Rcpp::IntegerVector& S_f,
  const Rcpp::IntegerVector& S_t
) {
  const int J = beta_hat_out.n_rows;
  if (J != (int)beta_hat_exp.n_rows)
    stop("beta_hat_out 和 beta_hat_exp 行数不一致");
  if (beta_sigma_out.size() != J || beta_sigma_exp.size() != J)
    stop("beta_sigma_* 的长度必须等于 J");

  const auto set_f = to_set(S_f);
  const auto set_t = to_set(S_t);

  double l_1 = 0.0, l_2 = 0.0, l_3 = 0.0;

  for (int j = 1; j <= J; ++j) {
    const bool in_f = (set_f.find(j) != set_f.end());
    const bool in_t = (set_t.find(j) != set_t.end());
    const int ji = j - 1; // 0-based

    arma::mat Sigma_out_full = Rcpp::as<arma::mat>(beta_sigma_out[ji]);
    arma::mat Sigma_exp_full = Rcpp::as<arma::mat>(beta_sigma_exp[ji]);

    // 情况 1: S_f ∩ S_t
    if (in_f && in_t) {
      arma::colvec b_out = beta_hat_out.row(ji).t();
      arma::colvec b_exp = beta_hat_exp.row(ji).t();
      arma::colvec u = b_out - alpha_hat * b_exp;

      arma::mat Sigma_alpha = Sigma_out_full + alpha_hat * alpha_hat * Sigma_exp_full;
      arma::mat Sigma_inv = safe_inv(Sigma_alpha);
      arma::mat A = Sigma_inv * Sigma_exp_full * Sigma_inv;

      double term1 = arma::as_scalar( b_exp.t() * Sigma_inv * b_exp
                                     - u.t()     * A         * u );
      double term2 = 4.0 * alpha_hat * arma::as_scalar( b_exp.t() * A * u );
      arma::mat M = A * Sigma_exp_full * Sigma_inv + Sigma_inv * Sigma_exp_full * A;
      double term3 = 2.0 * alpha_hat * alpha_hat * arma::as_scalar( u.t() * M * u );

      l_1 += (term1 + term2 + term3);
    }

    // 情况 2: S_f \ S_t
    if (in_f && !in_t) {
      double b_out_o = beta_hat_out(ji, 0);
      double b_exp_o = beta_hat_exp(ji, 0);
      double u = b_out_o - alpha_hat * b_exp_o;

      double sig_out_o = Sigma_out_full(0, 0);
      double sig_exp_o = Sigma_exp_full(0, 0);
      double v = sig_out_o + alpha_hat * alpha_hat * sig_exp_o;

      double term1 = (b_exp_o * b_exp_o) / v;
      double term2 = (4.0 * alpha_hat * b_exp_o * sig_exp_o * u) / (v * v);
      double term3 = (sig_exp_o * u * u) / (v * v);
      double term4 = (4.0 * alpha_hat * alpha_hat * sig_exp_o * sig_exp_o * u * u) / (v * v * v);

      l_2 += (term1 + term2 - term3 + term4);
    }

    // 情况 3: S_t \ S_f
    if (in_t && !in_f) {
      arma::mat Sigma_out = Sigma_out_full.submat(1, 1, 2, 2); // 2x2
      arma::mat Sigma_exp = Sigma_exp_full.submat(1, 1, 2, 2); // 2x2

      // 关键修复：先把 .t() 的结果存到 colvec，再取 rows(1,2)
      arma::colvec b_out_full = beta_hat_out.row(ji).t();
      arma::colvec b_exp_full = beta_hat_exp.row(ji).t();
      arma::colvec b_out = b_out_full.rows(1, 2); // 2x1
      arma::colvec b_exp = b_exp_full.rows(1, 2); // 2x1

      arma::colvec u = b_out - alpha_hat * b_exp;

      arma::mat Sigma_alpha = Sigma_out + alpha_hat * alpha_hat * Sigma_exp;
      arma::mat Sigma_inv = safe_inv(Sigma_alpha);
      arma::mat A = Sigma_inv * Sigma_exp * Sigma_inv;

      double term1 = arma::as_scalar( b_exp.t() * Sigma_inv * b_exp
                                     - u.t()     * A         * u );
      double term2 = 4.0 * alpha_hat * arma::as_scalar( b_exp.t() * A * u );
      arma::mat M = A * Sigma_exp * Sigma_inv + Sigma_inv * Sigma_exp * A;
      double term3 = 2.0 * alpha_hat * alpha_hat * arma::as_scalar( u.t() * M * u );

      l_3 += (term1 + term2 + term3);
    }
  }

  double l = l_1 + l_2 + l_3;
  double se = 1.0 / std::sqrt(l);

  return Rcpp::List::create(
    _["variance"]  = se * se,
    _["std_error"] = se
  );
}