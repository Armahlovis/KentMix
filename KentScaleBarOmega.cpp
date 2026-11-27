
#include <Rcpp.h>
#include <algorithm>
#include <cmath>
#include <limits>
#include <string>

using namespace Rcpp;


// ============================================================
// Internal evaluation structure
// ============================================================

struct KentEval {

  double baromega;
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
// Scale non-anchor Kent clusters
// Anchor clusters remain unchanged.
// ============================================================

List scale_nonanchor_cpp(
    List kent_AB,
    CharacterVector anchor_pair,
    double c
) {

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

    cluster["A"] = scale_numeric(
      cluster["A"],
             c
    );

    cluster["b"] = scale_numeric(
      cluster["b"],
             c
    );

    scaled[i] = cluster;
  }

  return scaled;
}


// ============================================================
// Evaluate all overlaps at a particular c
//
// calculate_kent_overlaps() remains an R black box.
//
// Expected return:
//   $BarOmega
//   $MaxOmega
//   $pairwise
//
// pairwise columns:
//   Class1, Class2, Overlap
// ============================================================

KentEval evaluate_kent_cpp(
    List kent_AB,
    CharacterVector anchor_pair,
    double c,
    Function overlap_fn,
    SEXP U,
    std::string method
) {

  Rcpp::Rcout
  << "\nanchor_pair = "
  << as<std::string>(anchor_pair[0])
  << ", "
  << as<std::string>(anchor_pair[1])
  << "\n";

  List scaled = scale_nonanchor_cpp(
    kent_AB,
    anchor_pair,
    c
  );

  List ov = overlap_fn(
    _["kent_AB"] = scaled,
    _["U"] = U,
    _["method"] = method
  );

  DataFrame pw = as<DataFrame>(ov["pairwise"]);

  CharacterVector class1 = pw["Class1"];
  CharacterVector class2 = pw["Class2"];

  NumericVector omega = pw["Overlap"];

  std::string a1 = as<std::string>(anchor_pair[0]);
  std::string a2 = as<std::string>(anchor_pair[1]);

  int anchor_count = 0;

  double anchor_omega = NA_REAL;

  double max_other = -std::numeric_limits<double>::infinity();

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

      if (!std::isfinite(omega[i])) {
        max_other = NA_REAL;
      } else if (std::isfinite(max_other)) {
        max_other = std::max(
          max_other,
          omega[i]
        );
      }

    }

  }

  if (anchor_count != 1) {
    stop("Anchor pair not found uniquely.");
  }

  if (!std::isfinite(anchor_omega)) {
    stop("Non-finite anchor overlap.");
  }

  if (!std::isfinite(max_other) && max_other !=
      -std::numeric_limits<double>::infinity()) {
      stop("Non-finite non-anchor overlap.");
  }

  double bar = as<double>(ov["BarOmega"]);

  if (!std::isfinite(bar)) {
    stop("Non-finite BarOmega.");
  }

  return KentEval{
    bar,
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
    int max_iter = 200
) {

  double flo = objective(lo);
  double fhi = objective(hi);

  if (!std::isfinite(flo) || !std::isfinite(fhi)) {
    stop("Non-finite bisection endpoint.");
  }

  if (flo == 0.0) return lo;
  if (fhi == 0.0) return hi;

  if ((flo > 0.0) == (fhi > 0.0)) {
    stop("Bisection interval does not bracket a root.");
  }

  for (int iter = 0; iter < max_iter; ++iter) {

    double mid = lo + (hi - lo) * 0.5;

    double fm = objective(mid);

    if (!std::isfinite(fm)) {
      stop("Non-finite bisection evaluation.");
    }

    if (
        std::abs(fm) <= tol ||
          std::abs(hi - lo) <= tol *
          std::max(1.0, std::abs(mid))
    ) {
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

  return lo + (hi - lo) * 0.5;
}


// ============================================================
// Main scaling algorithm
// ============================================================

// [[Rcpp::export]]
List KentScaleBarOmega_cpp(

    List kent_AB,

    CharacterVector anchor_pair,

    double target_baromega,

    SEXP U,

    Function overlap_fn,

    std::string method = "LR",

    double lower = 1e-6,

    double upper = 10.0,

    double tol = 1e-5,

    int grid_size = 200,

    bool verbose = true

) {

  // --------------------------------------------------------
  // Input checks
  // --------------------------------------------------------

  if (anchor_pair.size() != 2) {
    stop("anchor_pair must contain exactly two clusters.");
  }

  if (anchor_pair[0] == anchor_pair[1]) {
    stop("Anchor clusters must be different.");
  }

  if (
      !std::isfinite(lower) ||
        !std::isfinite(upper) ||
        lower <= 0.0 ||
        upper <= lower
  ) {
    stop("Invalid scaling interval.");
  }

  if (tol <= 0.0 || grid_size < 2) {
    stop("Invalid tolerance or grid size.");
  }

  // --------------------------------------------------------
  // Rejection helper
  // --------------------------------------------------------

  auto reject = [&](std::string reason) {

    if (verbose) {
      Rcout << "\nREALIZATION DISCARDED: "
            << reason << "\n";
    }

    return List::create(
      _["success"] = false,
      _["reason"] = reason,
      _["anchor_pair"] = anchor_pair
    );

  };


  // --------------------------------------------------------
  // STEP 1: Anchor overlap
  // --------------------------------------------------------

  KentEval initial;

  try {

    initial = evaluate_kent_cpp(
      kent_AB,
      anchor_pair,
      1.0,
      overlap_fn,
      U,
      method
    );

  } catch (...) {

    return reject("Initial overlap evaluation failed.");

  }

  const double anchor0 = initial.anchor_overlap;


  // --------------------------------------------------------
  // STEP 2: Find cvee
  //
  // Constraint:
  //
  // max(non-anchor overlaps) <= anchor0
  //
  // Find the first boundary where this constraint
  // becomes violated as c increases.
  // --------------------------------------------------------

  auto constraint = [&](double c) {

    KentEval ev = evaluate_kent_cpp(
      kent_AB,
      anchor_pair,
      c,
      overlap_fn,
      U,
      method
    );

    if (
        !std::isfinite(ev.max_other_overlap) &&
          ev.max_other_overlap !=
          -std::numeric_limits<double>::infinity()
    ) {
      stop("Invalid non-anchor overlap.");
    }

    return ev.max_other_overlap - anchor0;

  };


  double log_lower = std::log(lower);
  double log_upper = std::log(upper);

  double cvee = upper;

  double previous_c = lower;

  double previous_g;

  try {

    previous_g = constraint(lower);

  } catch (...) {

    return reject("Constraint evaluation failed at lower.");

  }


  if (previous_g > 0.0) {

    return reject(
      "Anchor constraint violated at lower boundary."
    );

  }


  bool boundary_found = false;

  for (int i = 1; i < grid_size; ++i) {

    double fraction =
      static_cast<double>(i) /
        static_cast<double>(grid_size - 1);

    double current_c = std::exp(
      log_lower +
        fraction * (log_upper - log_lower)
    );

    double current_g;

    try {

      current_g = constraint(current_c);

    } catch (...) {

      return reject(
        "Constraint evaluation failed during cvee search."
      );

    }


    if (current_g > 0.0) {

      // Refine the first detected boundary.
      try {

        // cvee = bisect_cpp(
        //   constraint,
        //   previous_c,
        //   current_c,
        //   tol
        // );

        // Use the lower, admissible side of
        // the numerical boundary.
        double lo = previous_c;
        double hi = current_c;

        for (int j = 0; j < 200; ++j) {

          double mid = lo + (hi - lo) * 0.5;

          if (hi - lo <= tol *
              std::max(1.0, std::abs(mid))) {
            break;
          }

          if (constraint(mid) <= 0.0) {
            lo = mid;
          } else {
            hi = mid;
          }

        }

        cvee = lo;

      } catch (...) {

        return reject(
          "Unable to determine cvee."
        );

      }

      boundary_found = true;

      break;

    }

    previous_c = current_c;
    previous_g = current_g;

  }

  if (!boundary_found) {

    return reject(
      "No cvee boundary found within search interval. Increase upper."
    );

  }


  // --------------------------------------------------------
  // Verify the cvee constraint
  // --------------------------------------------------------

  KentEval at_vee;

  try {

    at_vee = evaluate_kent_cpp(
      kent_AB,
      anchor_pair,
      cvee,
      overlap_fn,
      U,
      method
    );

  } catch (...) {

    return reject("Evaluation at cvee failed.");

  }


  if (
      std::isfinite(at_vee.max_other_overlap) &&
        at_vee.max_other_overlap > anchor0
  ) {

    return reject(
      "Step 2: cvee violates anchor constraint."
    );

  }


  // --------------------------------------------------------
  // STEP 2: Attainability
  //
  // Reject if:
  //
  // BarOmega(cvee) < target_baromega
  // --------------------------------------------------------

  double bar_vee = at_vee.baromega;

  if (bar_vee < target_baromega) {

    return reject(
      "Step 2: BarOmega(cvee) below target."
    );

  }


  // --------------------------------------------------------
  // STEP 3: Limited scaling
  //
  // Solve:
  //
  // BarOmega(c) - target = 0
  //
  // within (0, cvee).
  // --------------------------------------------------------

  auto objective = [&](double c) {

    KentEval ev = evaluate_kent_cpp(
      kent_AB,
      anchor_pair,
      c,
      overlap_fn,
      U,
      method
    );

    return ev.baromega - target_baromega;

  };


  double f_lower;
  double f_vee;

  try {

    f_lower = objective(lower);
    f_vee = objective(cvee);

  } catch (...) {

    return reject(
      "Step 3: Objective evaluation failed."
    );

  }


  if (f_lower == 0.0) {

    // lower is strictly positive, so it is
    // inside the permitted interval.
    // It is therefore an admissible root.

  } else if (f_vee == 0.0) {

    return reject(
      "Step 3: Target attained only at cvee."
    );

  } else if ((f_lower > 0.0) == (f_vee > 0.0)) {

    return reject(
      "Step 3: Target not bracketed in limited interval."
    );

  }


  double cstar;

  try {

    if (f_lower == 0.0) {

      cstar = lower;

    } else {

      cstar = bisect_cpp(
        objective,
        lower,
        cvee,
        tol
      );

    }

  } catch (...) {

    return reject(
      "Step 3: Root finding failed."
    );

  }


  if (!(cstar > 0.0 && cstar < cvee)) {

    return reject(
      "Step 3: Scaling constant outside (0,cvee)."
    );

  }


  // --------------------------------------------------------
  // Final evaluation
  // --------------------------------------------------------

  KentEval final_eval;

  try {

    final_eval = evaluate_kent_cpp(
      kent_AB,
      anchor_pair,
      cstar,
      overlap_fn,
      U,
      method
    );

  } catch (...) {

    return reject(
      "Final overlap evaluation failed."
    );

  }


  // --------------------------------------------------------
  // STEP 4: Final validity check
  //
  // Reject if:
  //
  // omega_ij(cstar) > omega_anchor
  //
  // for any non-anchor pair.
  // --------------------------------------------------------

  if (
      !std::isfinite(final_eval.anchor_overlap) ||
        !std::isfinite(final_eval.max_other_overlap)
  ) {

    if (
        final_eval.max_other_overlap !=
          -std::numeric_limits<double>::infinity()
    ) {

      return reject(
        "Step 4: Invalid final overlap."
      );

    }

  }


  if (
      final_eval.max_other_overlap >
    final_eval.anchor_overlap
  ) {

    return reject(
      "Step 4: Another pair exceeds anchor overlap."
    );

  }


  // --------------------------------------------------------
  // ACCEPT
  // --------------------------------------------------------

  if (verbose) {

    Rcout << "\nREALIZATION ACCEPTED\n";

    Rcout << "cvee = " << cvee << "\n";

    Rcout << "cstar = " << cstar << "\n";

    Rcout << "Target BarOmega = "
          << target_baromega << "\n";

    Rcout << "Achieved BarOmega = "
          << final_eval.baromega << "\n";

    Rcout << "Anchor overlap = "
          << final_eval.anchor_overlap << "\n";

  }


  return List::create(

    _["success"] = true,

    _["reason"] = "Accepted",

    _["anchor_pair"] = anchor_pair,

    _["cvee"] = cvee,

    _["scale"] = cstar,

    _["target_baromega"] = target_baromega,

    _["achieved_baromega"] =
      final_eval.baromega,

      _["achieved_maxomega"] =
        as<double>(final_eval.overlaps["MaxOmega"]),

        _["anchor_overlap"] =
          final_eval.anchor_overlap,

          _["overlaps"] =
            final_eval.overlaps,

            _["kent_AB"] =
              final_eval.scaled_AB

  );

}
