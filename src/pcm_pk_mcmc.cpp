#include <Rcpp.h>
#include <cmath>
#include <limits>
#include <vector>

using namespace Rcpp;

static inline double neg_inf() {
  return -std::numeric_limits<double>::infinity();
}

static inline double wk_get_mcmc(const NumericVector& wk, const IntegerVector& dims,
                                 const int i0, const int k0, const int d0) {
  const int I = dims[0];
  const int Kmax = dims[1];
  return wk[i0 + I * (k0 + Kmax * d0)];
}

static inline void wk_set_mcmc(NumericVector& wk, const IntegerVector& dims,
                               const int i0, const int k0, const int d0,
                               const double value) {
  const int I = dims[0];
  const int Kmax = dims[1];
  wk[i0 + I * (k0 + Kmax * d0)] = value;
}

static inline double dist_get_mcmc(const NumericVector& dist, const IntegerVector& dims,
                                   const int j0, const int i0, const int k0) {
  const int N = dims[0];
  const int I = dims[1];
  return dist[j0 + N * (i0 + I * k0)];
}

static inline void dist_set_mcmc(NumericVector& dist, const IntegerVector& dims,
                                 const int j0, const int i0, const int k0,
                                 const double value) {
  const int N = dims[0];
  const int I = dims[1];
  dist[j0 + N * (i0 + I * k0)] = value;
}

static inline double dist_z_wk_mcmc(const NumericMatrix& z, const int j0,
                                    const NumericVector& wk,
                                    const IntegerVector& wk_dims,
                                    const int i0, const int k0) {
  const int D = z.ncol();
  double ss = 0.0;
  for (int d = 0; d < D; ++d) {
    const double diff = z(j0, d) - wk_get_mcmc(wk, wk_dims, i0, k0, d);
    ss += diff * diff;
  }
  return std::sqrt(ss);
}

static inline double pk_log_prob_dist_values(const int y, const int K,
                                             const double theta_j,
                                             const double slope_i,
                                             const NumericMatrix& beta,
                                             const int i0,
                                             const double gamma,
                                             const std::vector<double>& dvals) {
  const double theta_main = slope_i * theta_j;
  double a_y = 0.0;
  double a = 0.0;
  double max_a = 0.0;
  double d_prev = dvals[0];

  for (int k = 2; k <= K; ++k) {
    const double d_curr = dvals[k - 1];
    a += theta_main + beta(i0, k - 1) - gamma * (d_curr - d_prev);
    if (k == y) a_y = a;
    if (a > max_a) max_a = a;
    d_prev = d_curr;
  }

  double sum_exp = std::exp(0.0 - max_a);
  a = 0.0;
  d_prev = dvals[0];
  for (int k = 2; k <= K; ++k) {
    const double d_curr = dvals[k - 1];
    a += theta_main + beta(i0, k - 1) - gamma * (d_curr - d_prev);
    sum_exp += std::exp(a - max_a);
    d_prev = d_curr;
  }

  return a_y - (max_a + std::log(sum_exp));
}

static inline double pk_log_prob_from_dist(const int y, const int K,
                                           const double theta_j,
                                           const double slope_i,
                                           const NumericMatrix& beta,
                                           const int i0,
                                           const double gamma,
                                           const NumericVector& dist,
                                           const IntegerVector& dist_dims,
                                           const int j0) {
  std::vector<double> dvals(K);
  for (int k0 = 0; k0 < K; ++k0) {
    dvals[k0] = dist_get_mcmc(dist, dist_dims, j0, i0, k0);
  }
  return pk_log_prob_dist_values(y, K, theta_j, slope_i, beta, i0, gamma, dvals);
}

static inline double gamma_to_rho_mcmc(const double gamma, const double upper) {
  if (R_finite(upper)) {
    return std::log(gamma / (upper - gamma));
  }
  return std::log(gamma);
}

static inline double rho_to_gamma_mcmc(const double rho, const double upper) {
  if (R_finite(upper)) {
    if (rho >= 0) {
      const double e = std::exp(-rho);
      return upper / (1.0 + e);
    }
    const double e = std::exp(rho);
    return upper * e / (1.0 + e);
  }
  return std::exp(rho);
}

static inline double log_gamma_jacobian_mcmc(const double rho, const double upper) {
  if (R_finite(upper)) {
    const double gamma = rho_to_gamma_mcmc(rho, upper);
    return std::log(gamma) + std::log(upper - gamma) - std::log(upper);
  }
  return rho;
}

static inline double logprior_gamma_mcmc(const double gamma, const double upper,
                                         const std::string& gamma_prior = "half_normal",
                                         const double gamma_prior_sd = 1.5,
                                         const NumericVector& gamma_ss_mu = NumericVector::create(-5.0, 0.0),
                                         const NumericVector& gamma_ss_sd = NumericVector::create(0.5, 0.75),
                                         const int gamma_sss = 1) {
  if (!R_finite(gamma) || gamma <= 0.0 || gamma >= upper) return neg_inf();
  if (gamma_prior == "lognormal_spike_slab") {
    const int s = (gamma_sss == 2) ? 1 : 0;
    const double log_gamma = std::log(gamma);
    double out = R::dnorm(log_gamma, gamma_ss_mu[s], gamma_ss_sd[s], true) - log_gamma;
    if (R_finite(upper)) {
      out -= R::pnorm(std::log(upper), gamma_ss_mu[s], gamma_ss_sd[s], true, true);
    }
    return out;
  }
  const double log_norm = R_finite(upper)
    ? std::log(R::pnorm(upper, 0.0, gamma_prior_sd, true, false) -
               R::pnorm(0.0, 0.0, gamma_prior_sd, true, false))
    : std::log(1.0 - R::pnorm(0.0, 0.0, gamma_prior_sd, true, false));
  return R::dnorm(gamma, 0.0, gamma_prior_sd, true) - log_norm;
}

static inline bool accept_mcmc(const double log_alpha);

static void update_gamma_spikeslab_mcmc(const double gamma,
                                        int& gamma_sss,
                                        double& gamma_omega,
                                        const NumericVector& gamma_ss_mu,
                                        const NumericVector& gamma_ss_sd,
                                        const NumericVector& gamma_ss_omega_prior) {
  const double log_gamma = std::log(gamma);
  double lp1 = std::log1p(-gamma_omega) +
    R::dnorm(log_gamma, gamma_ss_mu[0], gamma_ss_sd[0], true);
  double lp2 = std::log(gamma_omega) +
    R::dnorm(log_gamma, gamma_ss_mu[1], gamma_ss_sd[1], true);
  const double m = std::max(lp1, lp2);
  lp1 = std::exp(lp1 - m);
  lp2 = std::exp(lp2 - m);
  const double p2 = lp2 / (lp1 + lp2);
  gamma_sss = (R::runif(0.0, 1.0) < p2) ? 2 : 1;
  gamma_omega = R::rbeta(
    gamma_ss_omega_prior[0] + (gamma_sss == 2 ? 1.0 : 0.0),
    gamma_ss_omega_prior[1] + (gamma_sss == 1 ? 1.0 : 0.0)
  );
}

static double sumsq_matrix_mcmc(const NumericMatrix& x) {
  double out = 0.0;
  for (int r = 0; r < x.nrow(); ++r) {
    for (int c = 0; c < x.ncol(); ++c) {
      out += x(r, c) * x(r, c);
    }
  }
  return out;
}

static double sumsq_wk_mcmc(const NumericVector& wk,
                            const IntegerVector& wk_dims,
                            const IntegerVector& Kvec) {
  const int I = Kvec.size();
  const int D = wk_dims[2];
  double out = 0.0;
  for (int i0 = 0; i0 < I; ++i0) {
    for (int k0 = 0; k0 < Kvec[i0]; ++k0) {
      for (int d = 0; d < D; ++d) {
        const double x = wk_get_mcmc(wk, wk_dims, i0, k0, d);
        out += x * x;
      }
    }
  }
  return out;
}

static void scale_matrix_mcmc(NumericMatrix& x, const double scale) {
  for (int r = 0; r < x.nrow(); ++r) {
    for (int c = 0; c < x.ncol(); ++c) {
      x(r, c) *= scale;
    }
  }
}

static void scale_wk_mcmc(NumericVector& wk,
                          const IntegerVector& wk_dims,
                          const IntegerVector& Kvec,
                          const double scale) {
  const int I = Kvec.size();
  const int D = wk_dims[2];
  for (int i0 = 0; i0 < I; ++i0) {
    for (int k0 = 0; k0 < Kvec[i0]; ++k0) {
      for (int d = 0; d < D; ++d) {
        wk_set_mcmc(wk, wk_dims, i0, k0, d,
                    scale * wk_get_mcmc(wk, wk_dims, i0, k0, d));
      }
    }
  }
}

static void scale_vector_mcmc(NumericVector& x, const double scale) {
  for (int i = 0; i < x.size(); ++i) x[i] *= scale;
}

static bool joint_scale_move_pk_mcmc(NumericMatrix& z,
                                     NumericVector& wk,
                                     NumericVector& dist,
                                     double& gamma,
                                     const IntegerVector& wk_dims,
                                     const IntegerVector& Kvec,
                                     const double gamma_upper,
                                     const double scale_sd,
                                     const std::string& gamma_prior = "half_normal",
                                     const double gamma_prior_sd = 1.5,
                                     const NumericVector& gamma_ss_mu = NumericVector::create(-5.0, 0.0),
                                     const NumericVector& gamma_ss_sd = NumericVector::create(0.5, 0.75),
                                     const int gamma_sss = 1) {
  const double eta = R::rnorm(0.0, scale_sd);
  const double c = std::exp(eta);
  if (!R_finite(c) || c <= 0.0) return false;

  const double new_gamma = gamma / c;
  const double old_gamma_lp = logprior_gamma_mcmc(
    gamma, gamma_upper, gamma_prior, gamma_prior_sd, gamma_ss_mu, gamma_ss_sd, gamma_sss
  );
  const double new_gamma_lp = logprior_gamma_mcmc(
    new_gamma, gamma_upper, gamma_prior, gamma_prior_sd, gamma_ss_mu, gamma_ss_sd, gamma_sss
  );
  if (!R_finite(old_gamma_lp) || !R_finite(new_gamma_lp)) return false;

  const double ss = sumsq_matrix_mcmc(z) + sumsq_wk_mcmc(wk, wk_dims, Kvec);
  int n_wk_points = 0;
  for (int i0 = 0; i0 < Kvec.size(); ++i0) n_wk_points += Kvec[i0];
  const int q = z.nrow() * z.ncol() + n_wk_points * wk_dims[2];
  const double log_position_ratio = -0.5 * (c * c - 1.0) * ss;
  const double log_jacobian = (static_cast<double>(q) - 1.0) * eta;
  const double log_alpha = log_position_ratio + new_gamma_lp - old_gamma_lp + log_jacobian;

  if (!accept_mcmc(log_alpha)) return false;
  scale_matrix_mcmc(z, c);
  scale_wk_mcmc(wk, wk_dims, Kvec, c);
  scale_vector_mcmc(dist, c);
  gamma = new_gamma;
  return true;
}

static inline bool accept_mcmc(const double log_alpha) {
  return R_finite(log_alpha) && std::log(R::runif(0.0, 1.0)) < std::min(0.0, log_alpha);
}

static inline double adapt_scale_mcmc(const double scale, const bool accept,
                                      const double target, const int attempt,
                                      const bool adapt, const double offset,
                                      const double exponent) {
  if (!adapt) return scale;
  const double gain = std::pow(static_cast<double>(attempt) + offset, -exponent);
  return std::exp(std::log(scale) + gain * ((accept ? 1.0 : 0.0) - target));
}

static inline void report_progress_mcmc(const std::string& model,
                                        const int chain_id,
                                        const int it,
                                        const int iter,
                                        const int warmup,
                                        const int interval) {
  if (interval <= 0) return;
  if (it != 1 && it != iter && (it % interval) != 0) return;
  Rcpp::checkUserInterrupt();
  const char* phase = it <= warmup ? "warmup" : "sampling";
  const int pct = static_cast<int>(std::floor(100.0 * static_cast<double>(it) /
                                             static_cast<double>(iter)));
  Rcpp::Rcout << "\r" << model << " chain " << chain_id << " [" << phase << "] "
              << it << "/" << iter << " (" << pct << "%)" << std::flush;
  if (it == iter) Rcpp::Rcout << std::endl;
}

static NumericVector make_distance_cache_mcmc(const NumericMatrix& z,
                                              const NumericVector& wk,
                                              const IntegerVector& Kvec) {
  const int N = z.nrow();
  const int I = Kvec.size();
  const int Kmax = max(Kvec);
  const IntegerVector wk_dims = wk.attr("dim");
  NumericVector dist(N * I * Kmax);
  dist.attr("dim") = Dimension(N, I, Kmax);
  const IntegerVector dist_dims = dist.attr("dim");

  for (int j0 = 0; j0 < N; ++j0) {
    for (int i0 = 0; i0 < I; ++i0) {
      for (int k0 = 0; k0 < Kvec[i0]; ++k0) {
        dist_set_mcmc(dist, dist_dims, j0, i0, k0,
                      dist_z_wk_mcmc(z, j0, wk, wk_dims, i0, k0));
      }
    }
  }
  return dist;
}

static NumericMatrix make_loglik_matrix_mcmc(const IntegerMatrix& Y,
                                             const IntegerVector& Kvec,
                                             const NumericVector& theta,
                                             const NumericVector& slope,
                                             const NumericMatrix& beta,
                                             const NumericVector& dist,
                                             const double gamma) {
  const int N = Y.nrow();
  const int I = Y.ncol();
  const IntegerVector dist_dims = dist.attr("dim");
  NumericMatrix log_lik(N, I);

  for (int j0 = 0; j0 < N; ++j0) {
    for (int i0 = 0; i0 < I; ++i0) {
      const int y = Y(j0, i0);
      if (y == NA_INTEGER) continue;
      log_lik(j0, i0) = pk_log_prob_from_dist(y, Kvec[i0], theta[j0], slope[i0], beta,
                                               i0, gamma, dist, dist_dims, j0);
    }
  }
  return log_lik;
}

static inline double sum_row_mcmc(const NumericMatrix& x, const int row0) {
  const int I = x.ncol();
  double out = 0.0;
  for (int i0 = 0; i0 < I; ++i0) out += x(row0, i0);
  return out;
}

static inline double sum_col_mcmc(const NumericMatrix& x, const int col0) {
  const int N = x.nrow();
  double out = 0.0;
  for (int j0 = 0; j0 < N; ++j0) out += x(j0, col0);
  return out;
}

static inline double sum_all_mcmc(const NumericMatrix& x) {
  const int N = x.nrow();
  const int I = x.ncol();
  double out = 0.0;
  for (int j0 = 0; j0 < N; ++j0) {
    for (int i0 = 0; i0 < I; ++i0) out += x(j0, i0);
  }
  return out;
}

static double logpost_rho_mcmc(const IntegerMatrix& Y,
                               const IntegerVector& Kvec,
                               const NumericVector& theta,
                               const NumericVector& slope,
                               const NumericMatrix& beta,
                               const NumericVector& dist,
                               const double rho,
                               const double gamma_upper,
                               const std::string& gamma_prior,
                               const double gamma_prior_sd,
                               const NumericVector& gamma_ss_mu,
                               const NumericVector& gamma_ss_sd,
                               const int gamma_sss) {
  const double gamma = rho_to_gamma_mcmc(rho, gamma_upper);
  const double lp = logprior_gamma_mcmc(
    gamma, gamma_upper, gamma_prior, gamma_prior_sd, gamma_ss_mu, gamma_ss_sd, gamma_sss
  );
  if (!R_finite(lp)) return neg_inf();
  NumericMatrix ll = make_loglik_matrix_mcmc(Y, Kvec, theta, slope, beta, dist, gamma);
  return lp + sum_all_mcmc(ll) + log_gamma_jacobian_mcmc(rho, gamma_upper);
}

static bool slice_update_gamma_mcmc(const IntegerMatrix& Y,
                                    const IntegerVector& Kvec,
                                    const NumericVector& theta,
                                    const NumericVector& slope,
                                    const NumericMatrix& beta,
                                    const NumericVector& dist,
                                    const double gamma_upper,
                                    const double width,
                                    const int max_steps,
                                    const std::string& gamma_prior,
                                    const double gamma_prior_sd,
                                    const NumericVector& gamma_ss_mu,
                                    const NumericVector& gamma_ss_sd,
                                    const int gamma_sss,
                                    double& gamma,
                                    NumericMatrix& log_lik) {
  const double old_rho = gamma_to_rho_mcmc(gamma, gamma_upper);
  const double old_lp = logprior_gamma_mcmc(
    gamma, gamma_upper, gamma_prior, gamma_prior_sd, gamma_ss_mu, gamma_ss_sd, gamma_sss
  ) +
    sum_all_mcmc(log_lik) + log_gamma_jacobian_mcmc(old_rho, gamma_upper);
  const double log_y = old_lp - R::rexp(1.0);
  const double w = std::max(width, 1e-8);

  double left = old_rho - R::runif(0.0, w);
  double right = left + w;
  int left_steps = static_cast<int>(std::floor(R::runif(0.0, max_steps)));
  int right_steps = max_steps - 1 - left_steps;

  while (left_steps > 0 &&
         logpost_rho_mcmc(Y, Kvec, theta, slope, beta, dist, left, gamma_upper,
                          gamma_prior, gamma_prior_sd, gamma_ss_mu, gamma_ss_sd,
                          gamma_sss) > log_y) {
    left -= w;
    --left_steps;
  }
  while (right_steps > 0 &&
         logpost_rho_mcmc(Y, Kvec, theta, slope, beta, dist, right, gamma_upper,
                          gamma_prior, gamma_prior_sd, gamma_ss_mu, gamma_ss_sd,
                          gamma_sss) > log_y) {
    right += w;
    --right_steps;
  }

  for (int tries = 0; tries < 1000; ++tries) {
    const double new_rho = R::runif(left, right);
    const double new_lp = logpost_rho_mcmc(Y, Kvec, theta, slope, beta, dist,
                                           new_rho, gamma_upper,
                                           gamma_prior, gamma_prior_sd,
                                           gamma_ss_mu, gamma_ss_sd, gamma_sss);
    if (new_lp >= log_y) {
      gamma = rho_to_gamma_mcmc(new_rho, gamma_upper);
      log_lik = make_loglik_matrix_mcmc(Y, Kvec, theta, slope, beta, dist, gamma);
      return true;
    }
    if (new_rho < old_rho) {
      left = new_rho;
    } else {
      right = new_rho;
    }
  }
  return false;
}

static std::vector<double> compute_row_dist_mcmc(const NumericMatrix& z,
                                                 const NumericVector& wk,
                                                 const IntegerVector& Kvec,
                                                 const int j0) {
  const int I = Kvec.size();
  const int Kmax = max(Kvec);
  const IntegerVector wk_dims = wk.attr("dim");
  std::vector<double> out(I * Kmax, 0.0);
  for (int i0 = 0; i0 < I; ++i0) {
    for (int k0 = 0; k0 < Kvec[i0]; ++k0) {
      out[i0 + I * k0] = dist_z_wk_mcmc(z, j0, wk, wk_dims, i0, k0);
    }
  }
  return out;
}

static std::vector<double> compute_col_dist_mcmc(const NumericMatrix& z,
                                                 const NumericVector& wk,
                                                 const IntegerVector& Kvec,
                                                 const int i0) {
  const int N = z.nrow();
  const int Kmax = max(Kvec);
  const IntegerVector wk_dims = wk.attr("dim");
  std::vector<double> out(N * Kmax, 0.0);
  for (int j0 = 0; j0 < N; ++j0) {
    for (int k0 = 0; k0 < Kvec[i0]; ++k0) {
      out[j0 + N * k0] = dist_z_wk_mcmc(z, j0, wk, wk_dims, i0, k0);
    }
  }
  return out;
}

static std::vector<double> compute_row_ll_mcmc(const IntegerMatrix& Y,
                                               const IntegerVector& Kvec,
                                               const NumericVector& theta,
                                               const NumericVector& slope,
                                               const NumericMatrix& beta,
                                               const std::vector<double>& row_dist,
                                               const double gamma,
                                               const int j0) {
  const int I = Y.ncol();
  std::vector<double> out(I, 0.0);
  for (int i0 = 0; i0 < I; ++i0) {
    const int y = Y(j0, i0);
    if (y == NA_INTEGER) continue;
    const int K = Kvec[i0];
    std::vector<double> dvals(K);
    for (int k0 = 0; k0 < K; ++k0) dvals[k0] = row_dist[i0 + I * k0];
    out[i0] = pk_log_prob_dist_values(y, K, theta[j0], slope[i0], beta, i0, gamma, dvals);
  }
  return out;
}

static std::vector<double> compute_col_ll_mcmc(const IntegerMatrix& Y,
                                               const IntegerVector& Kvec,
                                               const NumericVector& theta,
                                               const NumericVector& slope,
                                               const NumericMatrix& beta,
                                               const std::vector<double>& col_dist,
                                               const double gamma,
                                               const int i0) {
  const int N = Y.nrow();
  const int K = Kvec[i0];
  std::vector<double> out(N, 0.0);
  for (int j0 = 0; j0 < N; ++j0) {
    const int y = Y(j0, i0);
    if (y == NA_INTEGER) continue;
    std::vector<double> dvals(K);
    for (int k0 = 0; k0 < K; ++k0) dvals[k0] = col_dist[j0 + N * k0];
    out[j0] = pk_log_prob_dist_values(y, K, theta[j0], slope[i0], beta, i0, gamma, dvals);
  }
  return out;
}

// [[Rcpp::export]]
List pcm_pk_run_chain_cpp(IntegerMatrix Y, IntegerVector Kvec,
                          NumericVector theta, NumericMatrix beta,
                          NumericVector slope,
                          LogicalVector slope_estimate,
                          NumericMatrix z, NumericVector wk,
                          double gamma, int iter, int warmup, int thin,
                          double theta_scale, double beta_scale,
                          double slope_scale,
                          double slope_prior_mean,
                          double slope_prior_sd,
                          double z_scale, double wk_scale,
                          double gamma_scale, double gamma_upper,
                          std::string gamma_prior,
                          double gamma_prior_sd,
                          NumericVector gamma_ss_mu,
                          NumericVector gamma_ss_sd,
                          NumericVector gamma_ss_omega_prior,
                          int gamma_ss_init_s,
                          double gamma_ss_init_omega,
                          bool adapt, double adapt_offset,
                          double adapt_exponent,
                          double target_scalar, double target_block,
                          bool wk_diag_adapt,
                          double wk_diag_adapt_epsilon,
                          std::string gamma_update,
                          int gamma_updates,
                          int gamma_slice_max_steps,
                          bool joint_scale_move,
                          double joint_scale_scale,
                          int joint_scale_updates,
                          bool save_log_lik,
                          bool progress,
                          int progress_interval,
                          int chain_id) {
  RNGScope scope;

  const int N = Y.nrow();
  const int I = Y.ncol();
  const int D = z.ncol();
  const int Kmax = max(Kvec);
  const int nsave = static_cast<int>(std::floor(static_cast<double>(iter - warmup) / thin));
  const IntegerVector wk_dims = wk.attr("dim");
  bool any_slope_estimate = false;
  for (int i0 = 0; i0 < I; ++i0) {
    if (slope_estimate[i0]) any_slope_estimate = true;
  }

  NumericVector dist = make_distance_cache_mcmc(z, wk, Kvec);
  const IntegerVector dist_dims = dist.attr("dim");
  NumericMatrix log_lik = make_loglik_matrix_mcmc(Y, Kvec, theta, slope, beta, dist, gamma);

  NumericMatrix theta_out(nsave, N);
  NumericVector beta_out(nsave * I * Kmax);
  beta_out.attr("dim") = Dimension(nsave, I, Kmax);
  NumericMatrix slope_out(nsave, I);
  NumericVector gamma_out(nsave);
  NumericVector z_out(nsave * N * D);
  z_out.attr("dim") = Dimension(nsave, N, D);
  NumericVector wk_out(nsave * I * Kmax * D);
  wk_out.attr("dim") = IntegerVector::create(nsave, I, Kmax, D);
  const bool use_gamma_spikeslab = gamma_prior == "lognormal_spike_slab";
  IntegerVector gamma_sss_out(use_gamma_spikeslab ? nsave : 0);
  NumericVector gamma_omega_out(use_gamma_spikeslab ? nsave : 0);

  int nobs = 0;
  if (save_log_lik) {
    for (int i0 = 0; i0 < I; ++i0) {
      for (int j0 = 0; j0 < N; ++j0) {
        if (Y(j0, i0) != NA_INTEGER) ++nobs;
      }
    }
  }
  NumericMatrix log_lik_out(save_log_lik ? nsave : 0, save_log_lik ? nobs : 0);

  double s_theta = theta_scale;
  double s_beta = beta_scale;
  double s_slope = slope_scale;
  double s_z = z_scale;
  double s_gamma = gamma_scale;
  double s_joint_scale = joint_scale_scale;
  NumericVector s_wk(I, wk_scale);
  gamma_updates = std::max(gamma_updates, 1);
  gamma_slice_max_steps = std::max(gamma_slice_max_steps, 1);
  joint_scale_updates = std::max(joint_scale_updates, 1);
  const bool use_gamma_slice = gamma_update == "slice";
  int gamma_sss = (gamma_ss_init_s == 2) ? 2 : 1;
  double gamma_omega = R_finite(gamma_ss_init_omega)
    ? gamma_ss_init_omega
    : R::rbeta(gamma_ss_omega_prior[0], gamma_ss_omega_prior[1]);
  gamma_omega = std::min(std::max(gamma_omega, 1e-12), 1.0 - 1e-12);

  IntegerVector attempts = IntegerVector::create(
    _["theta"] = 0, _["beta"] = 0, _["slope"] = 0,
    _["z"] = 0, _["wk"] = 0, _["gamma"] = 0, _["joint_scale"] = 0
  );
  IntegerVector accepts = clone(attempts);

  std::vector<int> wk_n(I, 0);
  std::vector< std::vector<double> > wk_mean(I), wk_m2(I), wk_sd(I);
  for (int i0 = 0; i0 < I; ++i0) {
    const int len = Kvec[i0] * D;
    wk_mean[i0].assign(len, 0.0);
    wk_m2[i0].assign(len, 0.0);
    wk_sd[i0].assign(len, 1.0);
  }

  int draw = 0;
  for (int it = 1; it <= iter; ++it) {
    for (int j0 = 0; j0 < N; ++j0) {
      const double old_lp = R::dnorm(theta[j0], 0.0, 1.0, true) + sum_row_mcmc(log_lik, j0);
      const double old = theta[j0];
      theta[j0] = old + R::rnorm(0.0, s_theta);
      std::vector<double> new_row_ll(I, 0.0);
      for (int i0 = 0; i0 < I; ++i0) {
        const int y = Y(j0, i0);
        if (y == NA_INTEGER) continue;
        new_row_ll[i0] = pk_log_prob_from_dist(y, Kvec[i0], theta[j0], slope[i0], beta,
                                                i0, gamma, dist, dist_dims, j0);
      }
      double new_lp = R::dnorm(theta[j0], 0.0, 1.0, true);
      for (int i0 = 0; i0 < I; ++i0) new_lp += new_row_ll[i0];
      const bool acc = accept_mcmc(new_lp - old_lp);
      attempts[0] += 1;
      if (acc) {
        accepts[0] += 1;
        for (int i0 = 0; i0 < I; ++i0) log_lik(j0, i0) = new_row_ll[i0];
      } else {
        theta[j0] = old;
      }
      if (it <= warmup) {
        s_theta = adapt_scale_mcmc(s_theta, acc, target_scalar, attempts[0],
                                   adapt, adapt_offset, adapt_exponent);
      }
    }

    for (int i0 = 0; i0 < I; ++i0) {
      const int K = Kvec[i0];
      double old_lp = sum_col_mcmc(log_lik, i0);
      for (int k = 2; k <= K; ++k) old_lp += R::dnorm(beta(i0, k - 1), 0.0, 5.0, true);
      std::vector<double> old_beta(K - 1);
      for (int k = 2; k <= K; ++k) {
        old_beta[k - 2] = beta(i0, k - 1);
        beta(i0, k - 1) += R::rnorm(0.0, s_beta);
      }
      std::vector<double> new_col_ll(N, 0.0);
      for (int j0 = 0; j0 < N; ++j0) {
        const int y = Y(j0, i0);
        if (y == NA_INTEGER) continue;
        new_col_ll[j0] = pk_log_prob_from_dist(y, K, theta[j0], slope[i0], beta,
                                                i0, gamma, dist, dist_dims, j0);
      }
      double new_lp = 0.0;
      for (int j0 = 0; j0 < N; ++j0) new_lp += new_col_ll[j0];
      for (int k = 2; k <= K; ++k) new_lp += R::dnorm(beta(i0, k - 1), 0.0, 5.0, true);
      const bool acc = accept_mcmc(new_lp - old_lp);
      attempts[1] += 1;
      if (acc) {
        accepts[1] += 1;
        for (int j0 = 0; j0 < N; ++j0) log_lik(j0, i0) = new_col_ll[j0];
      } else {
        for (int k = 2; k <= K; ++k) beta(i0, k - 1) = old_beta[k - 2];
      }
      if (it <= warmup) {
        const double target = ((K - 1) == 1) ? target_scalar : target_block;
        s_beta = adapt_scale_mcmc(s_beta, acc, target, attempts[1],
                                  adapt, adapt_offset, adapt_exponent);
      }
    }

    if (any_slope_estimate) {
      for (int i0 = 0; i0 < I; ++i0) {
        if (!slope_estimate[i0]) continue;
        double old_lp = sum_col_mcmc(log_lik, i0) +
          R::dnorm(slope[i0], slope_prior_mean, slope_prior_sd, true);
        const double old = slope[i0];
        slope[i0] = old + R::rnorm(0.0, s_slope);
        std::vector<double> new_col_ll(N, 0.0);
        for (int j0 = 0; j0 < N; ++j0) {
          const int y = Y(j0, i0);
          if (y == NA_INTEGER) continue;
          new_col_ll[j0] = pk_log_prob_from_dist(y, Kvec[i0], theta[j0], slope[i0],
                                                  beta, i0, gamma, dist, dist_dims, j0);
        }
        double new_lp = R::dnorm(slope[i0], slope_prior_mean, slope_prior_sd, true);
        for (int j0 = 0; j0 < N; ++j0) new_lp += new_col_ll[j0];
        const bool acc = accept_mcmc(new_lp - old_lp);
        attempts[2] += 1;
        if (acc) {
          accepts[2] += 1;
          for (int j0 = 0; j0 < N; ++j0) log_lik(j0, i0) = new_col_ll[j0];
        } else {
          slope[i0] = old;
        }
        if (it <= warmup) {
          s_slope = adapt_scale_mcmc(s_slope, acc, target_scalar, attempts[2],
                                     adapt, adapt_offset, adapt_exponent);
        }
      }
    }

    for (int j0 = 0; j0 < N; ++j0) {
      double old_lp = sum_row_mcmc(log_lik, j0);
      for (int d = 0; d < D; ++d) old_lp += R::dnorm(z(j0, d), 0.0, 1.0, true);
      std::vector<double> old_z(D);
      for (int d = 0; d < D; ++d) {
        old_z[d] = z(j0, d);
        z(j0, d) += R::rnorm(0.0, s_z);
      }
      std::vector<double> new_row_dist = compute_row_dist_mcmc(z, wk, Kvec, j0);
      std::vector<double> new_row_ll = compute_row_ll_mcmc(Y, Kvec, theta, slope, beta,
                                                           new_row_dist, gamma, j0);
      double new_lp = 0.0;
      for (int i0 = 0; i0 < I; ++i0) new_lp += new_row_ll[i0];
      for (int d = 0; d < D; ++d) new_lp += R::dnorm(z(j0, d), 0.0, 1.0, true);
      const bool acc = accept_mcmc(new_lp - old_lp);
      attempts[3] += 1;
      if (acc) {
        accepts[3] += 1;
        for (int i0 = 0; i0 < I; ++i0) {
          log_lik(j0, i0) = new_row_ll[i0];
          for (int k0 = 0; k0 < Kvec[i0]; ++k0) {
            dist_set_mcmc(dist, dist_dims, j0, i0, k0, new_row_dist[i0 + I * k0]);
          }
        }
      } else {
        for (int d = 0; d < D; ++d) z(j0, d) = old_z[d];
      }
      if (it <= warmup) {
        const double target = (D == 1) ? target_scalar : target_block;
        s_z = adapt_scale_mcmc(s_z, acc, target, attempts[3],
                               adapt, adapt_offset, adapt_exponent);
      }
    }

    for (int i0 = 0; i0 < I; ++i0) {
      const int K = Kvec[i0];
      double old_lp = sum_col_mcmc(log_lik, i0);
      for (int k0 = 0; k0 < K; ++k0) {
        for (int d = 0; d < D; ++d) {
          old_lp += R::dnorm(wk_get_mcmc(wk, wk_dims, i0, k0, d), 0.0, 1.0, true);
        }
      }

      std::vector<double> old_wk(K * D);
      int pos = 0;
      for (int k0 = 0; k0 < K; ++k0) {
        for (int d = 0; d < D; ++d) {
          const double old = wk_get_mcmc(wk, wk_dims, i0, k0, d);
          old_wk[pos] = old;
          const double sd = wk_diag_adapt ? wk_sd[i0][pos] : 1.0;
          wk_set_mcmc(wk, wk_dims, i0, k0, d,
                      old + s_wk[i0] * sd * R::rnorm(0.0, 1.0));
          ++pos;
        }
      }

      std::vector<double> new_col_dist = compute_col_dist_mcmc(z, wk, Kvec, i0);
      std::vector<double> new_col_ll = compute_col_ll_mcmc(Y, Kvec, theta, slope, beta,
                                                           new_col_dist, gamma, i0);
      double new_lp = 0.0;
      for (int j0 = 0; j0 < N; ++j0) new_lp += new_col_ll[j0];
      for (int k0 = 0; k0 < K; ++k0) {
        for (int d = 0; d < D; ++d) {
          new_lp += R::dnorm(wk_get_mcmc(wk, wk_dims, i0, k0, d), 0.0, 1.0, true);
        }
      }
      const bool acc = accept_mcmc(new_lp - old_lp);
      attempts[4] += 1;
      if (acc) {
        accepts[4] += 1;
        for (int j0 = 0; j0 < N; ++j0) {
          log_lik(j0, i0) = new_col_ll[j0];
          for (int k0 = 0; k0 < K; ++k0) {
            dist_set_mcmc(dist, dist_dims, j0, i0, k0, new_col_dist[j0 + N * k0]);
          }
        }
      } else {
        pos = 0;
        for (int k0 = 0; k0 < K; ++k0) {
          for (int d = 0; d < D; ++d) {
            wk_set_mcmc(wk, wk_dims, i0, k0, d, old_wk[pos++]);
          }
        }
      }

      if (it <= warmup) {
        if (wk_diag_adapt) {
          wk_n[i0] += 1;
          pos = 0;
          for (int k0 = 0; k0 < K; ++k0) {
            for (int d = 0; d < D; ++d) {
              const double x = wk_get_mcmc(wk, wk_dims, i0, k0, d);
              if (wk_n[i0] == 1) {
                wk_mean[i0][pos] = x;
              } else {
                const double delta = x - wk_mean[i0][pos];
                wk_mean[i0][pos] += delta / static_cast<double>(wk_n[i0]);
                wk_m2[i0][pos] += delta * (x - wk_mean[i0][pos]);
                const double var = wk_m2[i0][pos] / static_cast<double>(wk_n[i0] - 1);
                wk_sd[i0][pos] = std::sqrt(std::max(var, wk_diag_adapt_epsilon * wk_diag_adapt_epsilon));
              }
              ++pos;
            }
          }
        }
        const double target = ((K * D) == 1) ? target_scalar : target_block;
        s_wk[i0] = adapt_scale_mcmc(s_wk[i0], acc, target, attempts[4],
                                    adapt, adapt_offset, adapt_exponent);
      }
    }

    for (int gu = 0; gu < gamma_updates; ++gu) {
      bool acc_gamma = false;
      attempts[5] += 1;
      if (use_gamma_slice) {
        acc_gamma = slice_update_gamma_mcmc(Y, Kvec, theta, slope, beta, dist,
                                            gamma_upper, s_gamma,
                                            gamma_slice_max_steps,
                                            gamma_prior, gamma_prior_sd,
                                            gamma_ss_mu, gamma_ss_sd, gamma_sss,
                                            gamma, log_lik);
      } else {
        const double old_rho = gamma_to_rho_mcmc(gamma, gamma_upper);
        double old_lp = logprior_gamma_mcmc(
          gamma, gamma_upper, gamma_prior, gamma_prior_sd, gamma_ss_mu, gamma_ss_sd,
          gamma_sss
        ) + sum_all_mcmc(log_lik) +
          log_gamma_jacobian_mcmc(old_rho, gamma_upper);
        const double new_rho = old_rho + R::rnorm(0.0, s_gamma);
        const double old_gamma = gamma;
        gamma = rho_to_gamma_mcmc(new_rho, gamma_upper);
        NumericMatrix new_log_lik = make_loglik_matrix_mcmc(Y, Kvec, theta, slope, beta, dist, gamma);
        double new_lp = logprior_gamma_mcmc(
          gamma, gamma_upper, gamma_prior, gamma_prior_sd, gamma_ss_mu, gamma_ss_sd,
          gamma_sss
        ) + sum_all_mcmc(new_log_lik) +
          log_gamma_jacobian_mcmc(new_rho, gamma_upper);
        acc_gamma = accept_mcmc(new_lp - old_lp);
        if (acc_gamma) {
          log_lik = new_log_lik;
        } else {
          gamma = old_gamma;
        }
      }
      if (acc_gamma) accepts[5] += 1;
      if (it <= warmup && !use_gamma_slice) {
        s_gamma = adapt_scale_mcmc(s_gamma, acc_gamma, target_scalar, attempts[5],
                                   adapt, adapt_offset, adapt_exponent);
      }
      if (use_gamma_spikeslab) {
        update_gamma_spikeslab_mcmc(gamma, gamma_sss, gamma_omega,
                                    gamma_ss_mu, gamma_ss_sd, gamma_ss_omega_prior);
      }
    }

    if (joint_scale_move) {
      for (int jsu = 0; jsu < joint_scale_updates; ++jsu) {
        attempts[6] += 1;
        const bool acc_scale = joint_scale_move_pk_mcmc(z, wk, dist, gamma,
                                                        wk_dims, Kvec,
                                                        gamma_upper,
                                                        s_joint_scale,
                                                        gamma_prior,
                                                        gamma_prior_sd,
                                                        gamma_ss_mu,
                                                        gamma_ss_sd,
                                                        gamma_sss);
        if (acc_scale) accepts[6] += 1;
        if (it <= warmup) {
          s_joint_scale = adapt_scale_mcmc(s_joint_scale, acc_scale, target_scalar,
                                           attempts[6], adapt,
                                           adapt_offset, adapt_exponent);
        }
      }
    }

    if (it > warmup && ((it - warmup) % thin == 0)) {
      for (int j0 = 0; j0 < N; ++j0) theta_out(draw, j0) = theta[j0];
      for (int i0 = 0; i0 < I; ++i0) {
        slope_out(draw, i0) = slope[i0];
        for (int k0 = 0; k0 < Kmax; ++k0) {
          beta_out[draw + nsave * (i0 + I * k0)] = beta(i0, k0);
          for (int d = 0; d < D; ++d) {
            wk_out[draw + nsave * (i0 + I * (k0 + Kmax * d))] =
              wk_get_mcmc(wk, wk_dims, i0, k0, d);
          }
        }
      }
      for (int j0 = 0; j0 < N; ++j0) {
        for (int d = 0; d < D; ++d) {
          z_out[draw + nsave * (j0 + N * d)] = z(j0, d);
        }
      }
      gamma_out[draw] = gamma;
      if (use_gamma_spikeslab) {
        gamma_sss_out[draw] = gamma_sss;
        gamma_omega_out[draw] = gamma_omega;
      }
      if (save_log_lik) {
        int obs = 0;
        for (int i0 = 0; i0 < I; ++i0) {
          for (int j0 = 0; j0 < N; ++j0) {
            if (Y(j0, i0) == NA_INTEGER) continue;
            log_lik_out(draw, obs++) = log_lik(j0, i0);
          }
        }
      }
      ++draw;
    }

    if (progress) report_progress_mcmc("PCM PK", chain_id, it, iter, warmup, progress_interval);
  }

  NumericVector final_scales = NumericVector::create(
    _["theta"] = s_theta,
    _["beta"] = s_beta,
    _["slope"] = s_slope,
    _["z"] = s_z,
    _["wk"] = mean(s_wk),
    _["gamma"] = s_gamma,
    _["joint_scale"] = s_joint_scale
  );
  std::vector<std::string> block_names;
  std::vector<int> block_idx;
  block_names.push_back("theta"); block_idx.push_back(0);
  block_names.push_back("beta"); block_idx.push_back(1);
  if (any_slope_estimate) {
    block_names.push_back("slope"); block_idx.push_back(2);
  }
  block_names.push_back("z"); block_idx.push_back(3);
  block_names.push_back("wk"); block_idx.push_back(4);
  block_names.push_back("gamma"); block_idx.push_back(5);
  if (joint_scale_move) {
    block_names.push_back("joint_scale"); block_idx.push_back(6);
  }
  CharacterVector blocks = wrap(block_names);
  const int nb = block_idx.size();
  NumericVector rates(nb);
  IntegerVector attempt_out(nb), accept_out(nb);
  NumericVector scale_out(nb);
  for (int b = 0; b < nb; ++b) {
    const int idx = block_idx[b];
    attempt_out[b] = attempts[idx];
    accept_out[b] = accepts[idx];
    rates[b] = attempt_out[b] > 0 ? static_cast<double>(accept_out[b]) / attempt_out[b] : NA_REAL;
    if (idx == 0) scale_out[b] = s_theta;
    if (idx == 1) scale_out[b] = s_beta;
    if (idx == 2) scale_out[b] = s_slope;
    if (idx == 3) scale_out[b] = s_z;
    if (idx == 4) scale_out[b] = mean(s_wk);
    if (idx == 5) scale_out[b] = s_gamma;
    if (idx == 6) scale_out[b] = s_joint_scale;
  }

  List samples = List::create(
    _["theta"] = theta_out,
    _["beta"] = beta_out,
    _["slope"] = slope_out,
    _["gamma"] = gamma_out,
    _["z"] = z_out,
    _["wk"] = wk_out
  );
  if (save_log_lik) samples["log_lik"] = log_lik_out;
  if (use_gamma_spikeslab) {
    samples["gamma_sss"] = gamma_sss_out;
    samples["gamma_omega"] = gamma_omega_out;
  }

  return List::create(
    _["samples"] = samples,
    _["acceptance"] = DataFrame::create(
      _["block"] = blocks,
      _["attempts"] = attempt_out,
      _["accepts"] = accept_out,
      _["rate"] = rates,
      _["final_scale"] = scale_out,
      _["stringsAsFactors"] = false
    ),
    _["adaptation"] = List::create(
      _["method"] = "C++ Robbins-Monro log-scale adaptation during warmup",
      _["final_scales"] = final_scales,
      _["wk_item_scales"] = s_wk,
      _["target_scalar"] = target_scalar,
      _["target_block"] = target_block,
      _["wk_diag_adapt"] = wk_diag_adapt,
      _["gamma_update"] = gamma_update,
      _["gamma_updates"] = gamma_updates,
      _["gamma_slice_max_steps"] = gamma_slice_max_steps,
      _["joint_scale_move"] = joint_scale_move,
      _["joint_scale_updates"] = joint_scale_updates
    )
  );
}

