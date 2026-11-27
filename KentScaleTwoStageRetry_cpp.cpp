#include <Rcpp.h>
#include <algorithm>
#include <chrono>
#include <cmath>
#include <iomanip>
#include <limits>
#include <string>

using namespace Rcpp;
using Clock = std::chrono::high_resolution_clock;

// ============================================================
// Diagnostic & Timing Helper
// ============================================================

struct TimingStats {
  double total_scale_all_ms = 0.0;
  int calls_scale_all = 0;

  double total_scale_nonanchor_ms = 0.0;
  int calls_scale_nonanchor = 0;

  double total_overlap_fn_r_ms = 0.0;
  int calls_overlap_fn_r = 0;

  double total_evaluate_kent_ms = 0.0;
  int calls_evaluate_kent = 0;

  double total_bisect_ms = 0.0;
  int calls_bisect = 0;

  void reset() {
    total_scale_all_ms = 0.0;
    calls_scale_all = 0;
    total_scale_nonanchor_ms = 0.0;
    calls_scale_nonanchor = 0;
    total_overlap_fn_r_ms = 0.0;
    calls_overlap_fn_r = 0;
    total_evaluate_kent_ms = 0.0;
    calls_evaluate_kent = 0;
    total_bisect_ms = 0.0;
    calls_bisect = 0;
  }

  void print_summary(double total_elapsed_ms) const {
    Rcout << "\n==================== TIMING SUMMARY ====================\n";
    Rcout << std::fixed << std::setprecision(3);
    Rcout << "Total elapsed time       : " << total_elapsed_ms << " ms\n";
    Rcout << "--------------------------------------------------------\n";
    Rcout << "evaluate_kent_cpp        : " << total_evaluate_kent_ms << " ms ("
          << calls_evaluate_kent << " calls, avg "
          << (calls_evaluate_kent > 0 ? total_evaluate_kent_ms / calls_evaluate_kent : 0.0)
          << " ms)\n";
    Rcout << "  -> scale_all           : " << total_scale_all_ms << " ms ("
          << calls_scale_all << " calls, avg "
          << (calls_scale_all > 0 ? total_scale_all_ms / calls_scale_all : 0.0)
          << " ms)\n";
    Rcout << "  -> scale_nonanchor     : " << total_scale_nonanchor_ms << " ms ("
          << calls_scale_nonanchor << " calls, avg "
          << (calls_scale_nonanchor > 0 ? total_scale_nonanchor_ms / calls_scale_nonanchor : 0.0)
          << " ms)\n";
    Rcout << "  -> R overlap_fn        : " << total_overlap_fn_r_ms << " ms ("
          << calls_overlap_fn_r << " calls, avg "
          << (calls_overlap_fn_r > 0 ? total_overlap_fn_r_ms / calls_overlap_fn_r : 0.0)
          << " ms)\n";
    Rcout << "bisect_cpp               : " << total_bisect_ms << " ms ("
          << calls_bisect << " calls)\n";
    Rcout << "========================================================\n";
    R_FlushConsole();
  }
};

static TimingStats g_stats;

inline double elapsed_ms(Clock::time_point start) {
  return std::chrono::duration<double, std::milli>(Clock::now() - start).count();
}

inline void diag_msg(bool enabled, const std::string& msg) {
  if (enabled) {
    Rcout << "[DIAG] " << msg << "\n";
    R_FlushConsole();
  }
}


// ============================================================
// Internal evaluation structure
// ============================================================

struct KentEval {
  double baromega;
  double maxomega;
  double anchor_overlap;
  double max_other_overlap;
  List overlaps;
  List scaled_AB;
};


// ============================================================
// Scale a numeric vector or matrix
// Matrix dimensions and other attributes are preserved.
// ============================================================

NumericVector scale_numeric(SEXP x, double c) {
  if (TYPEOF(x) != REALSXP) {
    stop("Kent A and b must be numeric (double).");
  }

  NumericVector out = clone(as<NumericVector>(x));

  for (R_xlen_t i = 0; i < out.size(); ++i) {
    out[i] *= c;
  }

  return out;
}


// ============================================================
// Scale ALL Kent clusters uniformly (Stage 1)
// ============================================================

List scale_all_cpp(List kent_AB, double c) {
  auto t_start = Clock::now();

  List scaled = clone(kent_AB);
  CharacterVector nms = kent_AB.names();

  if (nms.size() != kent_AB.size()) {
    stop("kent_AB must have cluster names.");
  }

  for (int i = 0; i < kent_AB.size(); ++i) {
    List cluster = clone(as<List>(kent_AB[i]));
    cluster["A"] = scale_numeric(cluster["A"], c);
    cluster["b"] = scale_numeric(cluster["b"], c);
    scaled[i] = cluster;
  }

  double dt = elapsed_ms(t_start);
  g_stats.total_scale_all_ms += dt;
  g_stats.calls_scale_all++;

  return scaled;
}


// ============================================================
// Scale non-anchor Kent clusters (Stage 2)
// Anchor clusters remain unchanged.
// ============================================================

List scale_nonanchor_cpp(
    List kent_AB,
    CharacterVector anchor_pair,
    double c
) {
  auto t_start = Clock::now();

  List scaled = clone(kent_AB);
  CharacterVector nms = kent_AB.names();

  if (nms.size() != kent_AB.size()) {
    stop("kent_AB must have cluster names.");
  }

  std::string a1 = as<std::string>(anchor_pair[0]);
  std::string a2 = as<std::string>(anchor_pair[1]);

  for (int i = 0; i < kent_AB.size(); ++i) {
    std::string cl = as<std::string>(nms[i]);

    if (cl == a1 || cl == a2) {
      continue;
    }

    List cluster = clone(as<List>(kent_AB[i]));
    cluster["A"] = scale_numeric(cluster["A"], c);
    cluster["b"] = scale_numeric(cluster["b"], c);
    scaled[i] = cluster;
  }

  double dt = elapsed_ms(t_start);
  g_stats.total_scale_nonanchor_ms += dt;
  g_stats.calls_scale_nonanchor++;

  return scaled;
}


// ============================================================
// Evaluate overlaps at a particular c
// scale_all = true  -> Stage 1 uniform scaling
// scale_all = false -> Stage 2 non-anchor scaling
// ============================================================

KentEval evaluate_kent_cpp(
    List kent_AB,
    CharacterVector anchor_pair,
    double c,
    Function overlap_fn,
    SEXP U,
    std::string method,
    bool scale_all = false,
    bool has_anchor = true,
    bool diag = false
) {
  auto t_eval_start = Clock::now();

  if (diag) {
    Rcout << "  [evaluate_kent_cpp] Starting at c = " << c
          << (scale_all ? " (scale_all)" : " (scale_nonanchor)") << "...\n";
    R_FlushConsole();
  }

  List scaled = scale_all
  ? scale_all_cpp(kent_AB, c)
    : scale_nonanchor_cpp(kent_AB, anchor_pair, c);

  auto t_r_start = Clock::now();
  if (diag) {
    Rcout << "    -> Calling R overlap_fn...\n";
    R_FlushConsole();
  }

  List ov = overlap_fn(
    _["kent_AB"] = scaled,
    _["U"] = U,
    _["method"] = method
  );

  double dt_r = elapsed_ms(t_r_start);
  g_stats.total_overlap_fn_r_ms += dt_r;
  g_stats.calls_overlap_fn_r++;

  double bar = as<double>(ov["BarOmega"]);
  if (!std::isfinite(bar)) {
    stop("Non-finite BarOmega.");
  }

  double max_om = as<double>(ov["MaxOmega"]);

  double anchor_omega = NA_REAL;
  double max_other = -std::numeric_limits<double>::infinity();

  if (has_anchor && anchor_pair.size() == 2) {
    DataFrame pw = as<DataFrame>(ov["pairwise"]);
    CharacterVector class1 = pw["Class1"];
    CharacterVector class2 = pw["Class2"];
    NumericVector omega = pw["Overlap"];

    std::string a1 = as<std::string>(anchor_pair[0]);
    std::string a2 = as<std::string>(anchor_pair[1]);

    int anchor_count = 0;

    for (int i = 0; i < omega.size(); ++i) {

      std::string x = as<std::string>(class1[i]);
      std::string y = as<std::string>(class2[i]);

      bool is_anchor = (
        (x == a1 && y == a2) ||
          (x == a2 && y == a1)
      );

      if (is_anchor) {

        anchor_count++;

        anchor_omega = omega[i];

      } else {

        // if (!std::isfinite(omega[i])) {
        //   max_other = NA_REAL;
        // } else if (std::isfinite(max_other)) {
        //   max_other = std::max(
        //     max_other,
        //     omega[i]
        //   );
        // }

        if (!std::isfinite(omega[i])) {

          max_other = NA_REAL;

        } else {

          if (max_other ==
              -std::numeric_limits<double>::infinity()) {

              max_other = omega[i];

          } else if (std::isfinite(max_other)) {

            max_other = std::max(
              max_other,
              omega[i]
            );

          }

        }

      }

    }

    if (anchor_count != 1) {
      stop("Anchor pair not found uniquely.");
    }

    if (!std::isfinite(anchor_omega)) {
      stop("Non-finite anchor overlap.");
    }

    if (!std::isfinite(max_other) &&
        max_other != -std::numeric_limits<double>::infinity()) {
      stop("Non-finite non-anchor overlap.");
    }
  }

  double dt_eval = elapsed_ms(t_eval_start);
  g_stats.total_evaluate_kent_ms += dt_eval;
  g_stats.calls_evaluate_kent++;

  if (diag) {
    Rcout << std::fixed << std::setprecision(3)
          << "  [evaluate_kent_cpp] Done in " << dt_eval
          << " ms (R overlap_fn: " << dt_r << " ms) | BarOmega="
          << std::setprecision(6) << bar
          << ", MaxOmega=" << max_om;
    if (has_anchor) {
      Rcout << ", max_other=" << max_other;
    }
    Rcout << "\n";
    R_FlushConsole();
  }

  return KentEval{
    bar,
    max_om,
    anchor_omega,
    max_other,
    ov,
    scaled
  };
}


// ============================================================
// C++ bisection for a sign-changing interval
// ============================================================

template <typename F>
double bisect_cpp(
    F objective,
    double lo,
    double hi,
    double tol,
    int max_iter = 200,
    bool diag = false
) {
  auto t_start = Clock::now();
  diag_msg(diag, "[bisect_cpp] Starting bisection on [" +
    std::to_string(lo) + ", " + std::to_string(hi) + "]");

  double flo = objective(lo);
  double fhi = objective(hi);

  if (!std::isfinite(flo) || !std::isfinite(fhi)) {
    stop("Non-finite bisection endpoint.");
  }

  if (flo == 0.0) {
    g_stats.total_bisect_ms += elapsed_ms(t_start);
    g_stats.calls_bisect++;
    return lo;
  }
  if (fhi == 0.0) {
    g_stats.total_bisect_ms += elapsed_ms(t_start);
    g_stats.calls_bisect++;
    return hi;
  }

  if ((flo > 0.0) == (fhi > 0.0)) {
    stop("Bisection interval does not bracket a root.");
  }

  for (int iter = 0; iter < max_iter; ++iter) {
    double mid = lo + (hi - lo) * 0.5;

    if (diag) {
      Rcout << "  [bisect_cpp] iter " << iter << ": mid = " << mid << "\n";
        R_FlushConsole();
    }

    double fm = objective(mid);

    if (!std::isfinite(fm)) {
      stop("Non-finite bisection evaluation.");
    }

    if (std::abs(fm) <= tol ||
        std::abs(hi - lo) <= tol * std::max(1.0, std::abs(mid))) {
      double dt = elapsed_ms(t_start);
      g_stats.total_bisect_ms += dt;
      g_stats.calls_bisect++;
      if (diag) {
        Rcout << "[bisect_cpp] Converged at iter " << iter << " in " << dt << " ms\n";
        R_FlushConsole();
      }
      return mid;
    }

    if ((flo > 0.0) == (fm > 0.0)) {
      lo = mid;
      flo = fm;
    } else {
      hi = mid;
      fhi = fm;
    }
  }

  double dt = elapsed_ms(t_start);
  g_stats.total_bisect_ms += dt;
  g_stats.calls_bisect++;
  if (diag) {
    Rcout << "[bisect_cpp] Reached max_iter in " << dt << " ms\n";
    R_FlushConsole();
  }

  return lo + (hi - lo) * 0.5;
}


// ============================================================
// STAGE 1: Scale all components to achieve target_maxomega
// ============================================================

// [[Rcpp::export]]
List KentScaleMaxOmega_cpp(
    List kent_AB,
    double target_maxomega,
    SEXP U,
    Function overlap_fn,
    std::string method = "LR",
    double lower = 0.25,
    double upper = 10.0,
    double tol = 1e-3,
    bool verbose = true
) {
  auto t_s1_start = Clock::now();
  diag_msg(verbose, ">>> Entering KentScaleMaxOmega_cpp (Stage 1) <<<");

  if (!std::isfinite(lower) || !std::isfinite(upper) ||
      lower <= 0.0 || upper <= lower || tol <= 0.0) {
    stop("Invalid scaling interval or tolerance in Stage 1.");
  }

  CharacterVector empty_anchor;

  KentEval ev_lo;
  KentEval ev_hi;

  try {
    ev_lo = evaluate_kent_cpp(
      kent_AB, empty_anchor, lower, overlap_fn, U, method, true, false, verbose
    );
    ev_hi = evaluate_kent_cpp(
      kent_AB, empty_anchor, upper, overlap_fn, U, method, true, false, verbose
    );
  } catch (...) {
    return List::create(
      _["success"] = false,
      _["reason"] = "Stage 1 endpoint evaluation failed.",
      _["lower"] = lower,
      _["upper"] = upper
    );
  }

  double om_lo = ev_lo.maxomega;
  double om_hi = ev_hi.maxomega;

  if (!std::isfinite(om_lo)) {
    return List::create(
      _["success"] = false,
      _["reason"] = "Lower endpoint returned non-finite MaxOmega.",
      _["lower"] = lower,
      _["upper"] = upper,
      _["omega.lower"] = om_lo,
      _["omega.upper"] = om_hi
    );
  }

  if (!std::isfinite(om_hi)) {
    return List::create(
      _["success"] = false,
      _["reason"] = "Upper endpoint returned non-finite MaxOmega.",
      _["lower"] = lower,
      _["upper"] = upper,
      _["omega.lower"] = om_lo,
      _["omega.upper"] = om_hi
    );
  }

  double om_min = std::min(om_lo, om_hi);
  double om_max = std::max(om_lo, om_hi);

  if (target_maxomega < om_min || target_maxomega > om_max) {
    if (verbose) {
      Rcout << "[DIAG] Stage 1 target " << target_maxomega
            << " outside [" << om_min << ", " << om_max << "]\n";
      R_FlushConsole();
    }
    return List::create(
      _["success"] = false,
      _["reason"] = "Target outside attainable range",
      _["target"] = target_maxomega,
      _["attainable.range"] = NumericVector::create(om_min, om_max),
      _["omega.lower"] = om_lo,
      _["omega.upper"] = om_hi
    );
  }

  auto max_obj = [&](double c) {
    KentEval ev = evaluate_kent_cpp(
      kent_AB, empty_anchor, c, overlap_fn, U, method, true, false, verbose
    );
    return ev.maxomega - target_maxomega;
  };

  double c_star = lower;
  try {
    c_star = bisect_cpp(max_obj, lower, upper, tol, 200, verbose);
  } catch (...) {
    return List::create(
      _["success"] = false,
      _["reason"] = "Stage 1 root finding failed.",
      _["target"] = target_maxomega
    );
  }

  KentEval final_ev;
  try {
    final_ev = evaluate_kent_cpp(
      kent_AB, empty_anchor, c_star, overlap_fn, U, method, true, false, verbose
    );
  } catch (...) {
    return List::create(
      _["success"] = false,
      _["reason"] = "Stage 1 final evaluation failed."
    );
  }

  DataFrame pw = as<DataFrame>(final_ev.overlaps["pairwise"]);
  CharacterVector c1 = pw["Class1"];
  CharacterVector c2 = pw["Class2"];
  NumericVector ov_vec = pw["Overlap"];

  int best_idx = -1;
  double best_val = -std::numeric_limits<double>::infinity();

  for (int i = 0; i < ov_vec.size(); ++i) {
    if (std::isfinite(ov_vec[i]) && ov_vec[i] > best_val) {
      best_val = ov_vec[i];
      best_idx = i;
    }
  }

  if (best_idx < 0) {
    return List::create(
      _["success"] = false,
      _["reason"] = "Could not identify valid anchor pair from pairwise overlaps."
    );
  }

  CharacterVector anchor_pair = CharacterVector::create(
    as<std::string>(c1[best_idx]),
    as<std::string>(c2[best_idx])
  );

  if (anchor_pair[0] == anchor_pair[1]) {
    return List::create(
      _["success"] = false,
      _["reason"] = "Identified anchor pair has identical cluster names."
    );
  }

  if (verbose) {
    Rcout << "[DIAG] Stage 1 completed in " << elapsed_ms(t_s1_start)
          << " ms | c* = " << c_star
          << ", achieved MaxOmega = " << final_ev.maxomega
          << ", anchor = (" << as<std::string>(anchor_pair[0])
          << ", " << as<std::string>(anchor_pair[1]) << ")\n";
    R_FlushConsole();
  }

  return List::create(
    _["success"] = true,
    _["target"] = target_maxomega,
    _["scale"] = c_star,
    _["achieved_maxomega"] = final_ev.maxomega,
    _["achieved_baromega"] = final_ev.baromega,
    _["anchor_pair"] = anchor_pair,
    _["kent_AB"] = final_ev.scaled_AB,
    _["overlaps"] = final_ev.overlaps
  );
}


// ============================================================
// STAGE 2: Scale non-anchor clusters to achieve target_baromega
// while respecting anchor constraint
// ============================================================

// [[Rcpp::export]]
// [[Rcpp::export]]
List KentScaleBarOmega_cpp(
    List kent_AB,
    CharacterVector anchor_pair,
    double target_baromega,
    SEXP U,
    Function overlap_fn,
    std::string method = "LR",
    double lower = 0.05,
    double upper = 2.0,
    double tol = 1e-4,
    int grid_size = 25,
    bool verbose = true,
    bool reset_stats = true
) {
  auto t_main_start = Clock::now();
  if (reset_stats) {
    g_stats.reset();
  }

  diag_msg(verbose, ">>> Entering KentScaleBarOmega_cpp (Stage 2) <<<");

  if (anchor_pair.size() != 2) {
    stop("anchor_pair must contain exactly two clusters.");
  }
  if (anchor_pair[0] == anchor_pair[1]) {
    stop("Anchor clusters must be different.");
  }
  if (!std::isfinite(lower) || !std::isfinite(upper) ||
      lower <= 0.0 || upper <= lower) {
    stop("Invalid scaling interval.");
  }
  if (tol <= 0.0 || grid_size < 2) {
    stop("Invalid tolerance or grid size.");
  }

  auto reject = [&](std::string reason) {
    if (verbose) {
      Rcout << "\nREALIZATION DISCARDED: " << reason << "\n";
      g_stats.print_summary(elapsed_ms(t_main_start));
    }
    return List::create(
      _["success"] = false,
      _["reason"] = reason,
      _["anchor_pair"] = anchor_pair
    );
  };

  // STEP 1: Initial anchor overlap at c = 1.0
  auto t_step1 = Clock::now();
  diag_msg(verbose, "--- STEP 1: Evaluating initial anchor overlap at c = 1.0 ---");

  KentEval initial;
  try {
    initial = evaluate_kent_cpp(
      kent_AB, anchor_pair, 1.0, overlap_fn, U, method, false, true, verbose
    );
  } catch (...) {
    return reject("Initial overlap evaluation failed.");
  }

  const double anchor0 = initial.anchor_overlap;
  if (verbose) {
    Rcout << "[DIAG] STEP 1 completed in " << elapsed_ms(t_step1)
          << " ms (anchor0 = " << anchor0 << ", bar0 = " << initial.baromega << ")\n";
    R_FlushConsole();
  }

  // STEP 2: Find cvee (smallest c >= lower where max_other <= anchor0)
  // Feasible region is [cvee, upper]
  auto t_step2 = Clock::now();
  diag_msg(verbose, "--- STEP 2: Searching for cvee boundary (feasible region [cvee, upper]) ---");

  auto constraint = [&](double c) {
    KentEval ev = evaluate_kent_cpp(
      kent_AB, anchor_pair, c, overlap_fn, U, method, false, true, verbose
    );

    if (!std::isfinite(ev.max_other_overlap) &&
        ev.max_other_overlap != -std::numeric_limits<double>::infinity()) {
      stop("Invalid non-anchor overlap.");
    }

    return ev.max_other_overlap - anchor0;
  };

  // At upper, constraint must be feasible (<= 0)
  double g_upper;
  try {
    g_upper = (upper == 1.0) ? (initial.max_other_overlap - anchor0) : constraint(upper);
  } catch (...) {
    return reject("Constraint evaluation failed at upper.");
  }

  if (g_upper > 0.0) {
    return reject("Anchor constraint violated at upper boundary.");
  }

  // Search downward from upper toward lower on a log-grid to find where g(c) > 0
  double log_lower = std::log(lower);
  double log_upper = std::log(upper);
  double cvee = lower;
  double previous_c = upper;
  bool boundary_found = false;

  for (int i = grid_size - 2; i >= 0; --i) {
    double fraction = static_cast<double>(i) / static_cast<double>(grid_size - 1);
    double current_c = std::exp(log_lower + fraction * (log_upper - log_lower));

    if (verbose) {
      Rcout << "[DIAG] STEP 2 grid testing c = " << current_c << "\n";
      R_FlushConsole();
    }

    double current_g;
    try {
      current_g = constraint(current_c);
    } catch (...) {
      return reject("Constraint evaluation failed during cvee search.");
    }

    if (current_g > 0.0) {
      // Crossed boundary: current_c is infeasible (g > 0), previous_c is feasible (g <= 0)
      auto t_refine = Clock::now();
      diag_msg(verbose, "STEP 2: Boundary crossed! Refining cvee between [" +
        std::to_string(current_c) + ", " + std::to_string(previous_c) + "]...");

      try {
        double lo = current_c;   // infeasible (g > 0)
        double hi = previous_c;  // feasible (g <= 0)

        for (int j = 0; j < 200; ++j) {
          double mid = lo + (hi - lo) * 0.5;

          if (hi - lo <= tol * std::max(1.0, std::abs(mid))) {
            if (verbose) {
              Rcout << "[DIAG] STEP 2 refinement converged at iter " << j
                    << " in " << elapsed_ms(t_refine) << " ms\n";
              R_FlushConsole();
            }
            break;
          }

          if (constraint(mid) <= 0.0) {
            hi = mid;  // still feasible, move lower bound up
          } else {
            lo = mid;  // infeasible, move lower bound up
          }
        }

        cvee = hi;  // smallest feasible c
      } catch (...) {
        return reject("Unable to determine cvee.");
      }

      boundary_found = true;
      break;
    }

    previous_c = current_c;
  }

  // If never violated all the way down to lower, then cvee = lower
  if (!boundary_found) {
    cvee = lower;
  }

  KentEval at_vee;
  try {
    at_vee = evaluate_kent_cpp(
      kent_AB, anchor_pair, cvee, overlap_fn, U, method, false, true, verbose
    );
  } catch (...) {
    return reject("Evaluation at cvee failed.");
  }

  if (std::isfinite(at_vee.max_other_overlap) &&
      at_vee.max_other_overlap > anchor0) {
    return reject("Step 2: cvee violates anchor constraint.");
  }

  double bar_vee = at_vee.baromega;
  if (verbose) {
    Rcout << "[DIAG] STEP 2 completed in " << elapsed_ms(t_step2)
          << " ms (cvee = " << cvee << ", max attainable BarOmega = " << bar_vee << ")\n";
    R_FlushConsole();
  }

  if (bar_vee < target_baromega) {
    return reject("Step 2: Max attainable BarOmega(cvee) = " +
                  std::to_string(bar_vee) + " is below target_baromega = " +
                  std::to_string(target_baromega));
  }

  // STEP 3: Root finding for cstar in [cvee, upper]
  auto t_step3 = Clock::now();
  diag_msg(verbose, "--- STEP 3: Root finding for cstar in [cvee, upper] ---");

  auto objective = [&](double c) {
    KentEval ev = evaluate_kent_cpp(
      kent_AB, anchor_pair, c, overlap_fn, U, method, false, true, verbose
    );
    return ev.baromega - target_baromega;
  };

  double f_vee = bar_vee - target_baromega;
  double f_upper;
  try {
    f_upper = (upper == 1.0) ? (initial.baromega - target_baromega) : objective(upper);
  } catch (...) {
    return reject("Step 3: Objective evaluation at upper failed.");
  }

  if (f_vee == 0.0) {
    // exact hit at cvee
  } else if (f_upper == 0.0) {
    // exact hit at upper
  } else if ((f_vee > 0.0) == (f_upper > 0.0)) {
    return reject("Step 3: target_baromega not bracketed in [cvee, upper].");
  }

  double cstar;
  try {
    if (f_vee == 0.0) {
      cstar = cvee;
    } else if (f_upper == 0.0) {
      cstar = upper;
    } else {
      cstar = bisect_cpp(objective, cvee, upper, tol, 200, verbose);
    }
  } catch (...) {
    return reject("Step 3: Root finding failed.");
  }

  if (verbose) {
    Rcout << "[DIAG] STEP 3 completed in " << elapsed_ms(t_step3)
          << " ms (cstar = " << cstar << ")\n";
    R_FlushConsole();
  }

  // STEP 4: Final evaluation and validity check
  auto t_step4 = Clock::now();
  diag_msg(verbose, "--- STEP 4: Final evaluation and validity check at cstar ---");

  KentEval final_eval;
  try {
    final_eval = evaluate_kent_cpp(
      kent_AB, anchor_pair, cstar, overlap_fn, U, method, false, true, verbose
    );
  } catch (...) {
    return reject("Final overlap evaluation failed.");
  }

  if (final_eval.max_other_overlap > final_eval.anchor_overlap) {
    return reject("Step 4: Another pair exceeds anchor overlap.");
  }

  if (verbose) {
    Rcout << "[DIAG] STEP 4 completed in " << elapsed_ms(t_step4) << " ms\n";
    Rcout << "\nREALIZATION ACCEPTED\n";
    Rcout << "cvee = " << cvee << "\n";
    Rcout << "cstar = " << cstar << "\n";
    Rcout << "Target BarOmega = " << target_baromega << "\n";
    Rcout << "Achieved BarOmega = " << final_eval.baromega << "\n";
    Rcout << "Anchor overlap = " << final_eval.anchor_overlap << "\n";
    g_stats.print_summary(elapsed_ms(t_main_start));
  }

  return List::create(
    _["success"] = true,
    _["reason"] = "Accepted",
    _["anchor_pair"] = anchor_pair,
    _["cvee"] = cvee,
    _["scale"] = cstar,
    _["target_baromega"] = target_baromega,
    _["achieved_baromega"] = final_eval.baromega,
    _["achieved_maxomega"] = as<double>(final_eval.overlaps["MaxOmega"]),
    _["anchor_overlap"] = final_eval.anchor_overlap,
    _["overlaps"] = final_eval.overlaps,
    _["kent_AB"] = final_eval.scaled_AB
  );
}


// ============================================================
// TWO-STAGE RETRY WRAPPER IN C++
// generate_fn() in R should return either:
//   - a named list `kent_AB`, OR
//   - a list with `kent_AB` (and optionally `U`)
// ============================================================

// [[Rcpp::export]]
List KentScaleTwoStageRetry_cpp(
    Nullable<List> init_kent_AB,
    double target_maxomega,
    double target_baromega,
    SEXP U,
    Function overlap_fn,
    Nullable<Function> generate_fn = R_NilValue,
    int max_attempts = 20,
    std::string method = "LR",
    double s1_lower = 0.25,
    double s1_upper = 10.0,
    double s1_tol = 1e-3,
    double s2_lower = 0.1,
    double s2_upper = 2.0,
    double s2_tol = 1e-5,
    int grid_size = 50,
    bool verbose = true
) {
  auto t_total = Clock::now();
  g_stats.reset();

  if (max_attempts < 1) {
    stop("max_attempts must be >= 1.");
  }

  bool has_gen = generate_fn.isNotNull();
  SEXP current_U = U;

  for (int attempt = 1; attempt <= max_attempts; ++attempt) {
    if (verbose) {
      Rcout << "\n==================== ATTEMPT " << attempt
            << " / " << max_attempts << " ====================\n";
      R_FlushConsole();
    }

    List cur_AB;

    if (attempt == 1 && init_kent_AB.isNotNull()) {
      cur_AB = as<List>(init_kent_AB.get());
    } else if (has_gen) {
      Function gen_fn(generate_fn.get());
      SEXP gen_out = gen_fn();

      if (TYPEOF(gen_out) != VECSXP) {
        stop("generate_fn() must return a list (kent_AB or list(kent_AB = ..., U = ...)).");
      }

      List gen_list(gen_out);
      if (gen_list.containsElementNamed("kent_AB")) {
        cur_AB = as<List>(gen_list["kent_AB"]);
        if (gen_list.containsElementNamed("U")) {
          current_U = gen_list["U"];
        }
      } else {
        cur_AB = gen_list;
      }
    } else {
      stop("No init_kent_AB on attempt > 1 and generate_fn is NULL.");
    }

    List s1 = KentScaleMaxOmega_cpp(
      cur_AB,
      target_maxomega,
      current_U,
      overlap_fn,
      method,
      s1_lower,
      s1_upper,
      s1_tol,
      verbose
    );

    if (!as<bool>(s1["success"])) {
      if (verbose) {
        Rcout << "[DIAG] Attempt " << attempt << " failed in Stage 1: "
              << as<std::string>(s1["reason"]) << "\n";
        R_FlushConsole();
      }
      continue;
    }

    List s2 = KentScaleBarOmega_cpp(
      as<List>(s1["kent_AB"]),
      as<CharacterVector>(s1["anchor_pair"]),
      target_baromega,
      current_U,
      overlap_fn,
      method,
      s2_lower,
      s2_upper,
      s2_tol,
      grid_size,
      verbose,
      false
    );

    if (as<bool>(s2["success"])) {
      if (verbose) {
        Rcout << "[DIAG] Two-stage pipeline succeeded on attempt " << attempt << "!\n";
        g_stats.print_summary(elapsed_ms(t_total));
      }
      return List::create(
        _["success"] = true,
        _["attempts_used"] = attempt,
        _["stage1"] = s1,
        _["stage2"] = s2,
        _["kent_AB"] = s2["kent_AB"],
                         _["anchor_pair"] = s2["anchor_pair"],
                                              _["scale_stage1"] = s1["scale"],
                                                                    _["scale_stage2"] = s2["scale"],
                                                                                          _["cvee"] = s2["cvee"],
                                                                                                        _["achieved_maxomega"] = s2["achieved_maxomega"],
                                                                                                                                   _["achieved_baromega"] = s2["achieved_baromega"]
      );
    }

    if (verbose) {
      Rcout << "[DIAG] Attempt " << attempt << " discarded in Stage 2: "
            << as<std::string>(s2["reason"]) << " -> retrying...\n";
      R_FlushConsole();
    }
  }

  if (verbose) {
    Rcout << "\n[DIAG] All " << max_attempts << " attempts exhausted without an accepted realization.\n";
    g_stats.print_summary(elapsed_ms(t_total));
  }

  return List::create(
    _["success"] = false,
    _["attempts_used"] = max_attempts,
    _["reason"] = "Max attempts reached without valid realization."
  );
}
