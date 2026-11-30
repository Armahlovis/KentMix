#include <Rcpp.h>
using namespace Rcpp;



// Compute eigenvalues (descending) and capped eccentricity for a 3x3 SPD matrix
void wishart_stats_3d(
    const NumericMatrix& W,
    double e_max,
    double& e_capped,
    double& mean_eig_capped
) {
  Function eigen_fn("eigen");
  NumericVector evals = as<NumericVector>(eigen_fn(W, _["symmetric"] = true, _["only.values"] = true));

  // R's eigen returns eigenvalues in decreasing order; sort descending to be certain
  std::vector<double> d(evals.begin(), evals.end());
  std::sort(d.begin(), d.end(), std::greater<double>());

  double d1 = std::max(d[0], 1e-12);
  double d3 = std::max(d[2], 0.0);
  double raw_e = std::sqrt(std::max(0.0, 1.0 - d3 / d1));
  e_capped = std::min(raw_e, e_max);

  double span = d1 - d[2];
  double sum_star = 0.0;
  double e2 = e_max * e_max;

  for (int i = 0; i < 3; ++i) {
    double di_star;
    if (raw_e > e_max && span > 1e-12) {
      di_star = d1 * (1.0 - e2 * (d1 - d[i]) / span);
    } else {
      di_star = d[i];
    }
    sum_star += std::max(di_star, 1e-12);
  }

  mean_eig_capped = sum_star / 3.0;
}

// Build 3x3 matrix A_k = beta_k * (gamma2 %*% t(gamma2) - gamma3 %*% t(gamma3))
NumericMatrix build_A_3d(double beta_val, const NumericVector& g2, const NumericVector& g3) {
  NumericMatrix A(3, 3);
  for (int r = 0; r < 3; ++r) {
    for (int c = 0; c < 3; ++c) {
      A(r, c) = beta_val * (g2[r] * g2[c] - g3[r] * g3[c]);
    }
  }
  return A;
}

// Build 3x1 matrix b_k = kappa_k * mu_k
NumericMatrix build_b_3d(double kappa_val, const NumericVector& mu_val) {
  NumericMatrix b(3, 1);
  b(0, 0) = kappa_val * mu_val[0];
  b(1, 0) = kappa_val * mu_val[1];
  b(2, 0) = kappa_val * mu_val[2];
  return b;
}

} // namespace


// [[Rcpp::export]]
List build_kent_AB_cpp(List mix, std::string prefix = "C") {
  if (!mix.containsElementNamed("A") || !mix.containsElementNamed("b")) {
    stop("mix must contain 'A' and 'b' lists.");
  }

  List A_list = as<List>(mix["A"]);
  List b_list = as<List>(mix["b"]);
  int n = A_list.size();

  if (b_list.size() != n) {
    stop("mix$A and mix$b must have the same length.");
  }

  List out(n);
  CharacterVector nms(n);

  for (int i = 0; i < n; ++i) {
    out[i] = List::create(
      _["A"] = A_list[i],
                     _["b"] = b_list[i]
    );
    nms[i] = prefix + std::to_string(i + 1);
  }

  out.names() = nms;
  return out;
}

// [[Rcpp::export]]
List KentMixSimInit_cpp(
    int K = 2,
    NumericVector kappa_range = NumericVector::create(10.0, 40.0),
    double beta_ratio_max = 0.25,
    double e_max = 0.75,
    int wishart_df = 4,
    double center_pull = 0.0
) {
  if (K < 1) {
    stop("K must be >= 1.");
  }
  if (kappa_range.size() != 2) {
    stop("kappa_range must have length 2.");
  }
  double k_min = std::min(kappa_range[0], kappa_range[1]);
  double k_max = std::max(kappa_range[0], kappa_range[1]);
  if (k_min <= 0.0 || k_max < k_min) {
    stop("kappa_range values must be positive.");
  }
  if (beta_ratio_max < 0.0 || beta_ratio_max >= 0.5) {
    stop("beta_ratio_max should be in [0, 0.5) for valid Kent dispersion.");
  }
  if (e_max < 0.0 || e_max >= 1.0) {
    stop("e_max must be in [0, 1).");
  }
  if (wishart_df < 3) {
    stop("wishart_df must be >= 3 for p = 3.");
  }

  RNGScope scope;

  NumericVector seed_mu = rand_mu_3();

  List mu_list(K);
  List gamma2_list(K);
  List gamma3_list(K);
  NumericVector kappa_vec(K);
  NumericVector beta_vec(K);
  List A_list(K);
  List b_list(K);

  std::vector<double> e_caps(K, 0.0);
  std::vector<double> mean_eigs(K, 1.0);
  double sum_mean_eig = 0.0;

  for (int k = 0; k < K; ++k) {
    NumericVector mu_k = rand_mu_near_3(seed_mu, center_pull);
    List fr = rand_frame_3(mu_k);
    NumericVector g2 = as<NumericVector>(fr["gamma2"]);
    NumericVector g3 = as<NumericVector>(fr["gamma3"]);

    NumericMatrix W_k = draw_wishart_bartlett(3, wishart_df);
    double e_cap = 0.0;
    double d_bar = 1.0;
    wishart_stats_3d(W_k, e_max, e_cap, d_bar);

    mu_list[k] = mu_k;
    gamma2_list[k] = g2;
    gamma3_list[k] = g3;
    e_caps[k] = e_cap;
    mean_eigs[k] = d_bar;
    sum_mean_eig += d_bar;
  }

  double d_ref = sum_mean_eig / static_cast<double>(K);
  double k_mid = 0.5 * (k_min + k_max);

  for (int k = 0; k < K; ++k) {
    // Larger Wishart spread (d_bar > d_ref) lowers kappa within [k_min, k_max]
    double ratio = (d_ref > 1e-12) ? (d_ref / mean_eigs[k]) : 1.0;
    double raw_kappa = k_mid * std::pow(ratio, 0.5);
    double kappa_k = std::min(k_max, std::max(k_min, raw_kappa));

    double beta_max_k = beta_ratio_max * kappa_k;
    double e_norm = (e_max > 1e-12) ? (e_caps[k] / e_max) : 0.0;
    double beta_k = beta_max_k * std::min(1.0, e_norm * e_norm) * R::runif(0.25, 1.0);

    kappa_vec[k] = kappa_k;
    beta_vec[k] = beta_k;
    A_list[k] = build_A_3d(beta_k, as<NumericVector>(gamma2_list[k]), as<NumericVector>(gamma3_list[k]));
    b_list[k] = build_b_3d(kappa_k, as<NumericVector>(mu_list[k]));
  }

  NumericVector pi_vec(K, 1.0 / static_cast<double>(K));

  return List::create(
    _["K"] = K,
    _["p"] = 3,
    _["pi"] = pi_vec,
    _["mu"] = mu_list,
    _["gamma2"] = gamma2_list,
    _["gamma3"] = gamma3_list,
    _["kappa"] = kappa_vec,
    _["beta"] = beta_vec,
    _["A"] = A_list,
    _["b"] = b_list
  );
}
