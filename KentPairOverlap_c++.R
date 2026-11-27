
# ============================================================
# 1. Build sphere grid
# ============================================================

build_sphere_grid_cpp <- function(
    n_u = 100,
    n_theta = 256
) {

  gl <- gauss_legendre(n_u)

  kent_sphere_grid_cpp(
    u = gl$nodes,
    wu = gl$weights,
    n_theta = n_theta
  )
}


# Construct once and reuse throughout the pipeline.
GRID <- build_sphere_grid_cpp(
  n_u = 100,
  n_theta = 256
)


# ============================================================
# 2. Normalizer and CGF setup
# ============================================================

KentPairOverlapSetup <- function(

  A1,
  b1,

  A2,
  b2,

  pi1 = 0.5,
  pi2 = 0.5,

  method = c("LR", "quadrature"),

  U = NULL,

  h = 1e-3

) {

  method <- match.arg(method)

  if (pi1 <= 0 || pi2 <= 0)
    stop("Mixing probabilities must be positive.")

  X <- GRID$X
  surf_w <- GRID$surf_w

  # --------------------------------------------
  # Discriminant objects
  # --------------------------------------------

  M12 <- A2 - A1
  d12 <- b2 - b1

  M21 <- -M12
  d21 <- -d12

  # --------------------------------------------
  # C++ setup: direction 1 -> 2
  # --------------------------------------------

  obj12_cpp <- kent_fb_setup_cpp(
    A = A1,
    b = b1,
    M = M12,
    d = d12,
    X = X,
    surf_w = surf_w
  )

  # --------------------------------------------
  # C++ setup: direction 2 -> 1
  # --------------------------------------------

  obj21_cpp <- kent_fb_setup_cpp(
    A = A2,
    b = b2,
    M = M21,
    d = d21,
    X = X,
    surf_w = surf_w
  )

  C1 <- obj12_cpp$C0
  C2 <- obj21_cpp$C0

  # --------------------------------------------
  # Classification thresholds
  # --------------------------------------------

  g12 <-
    log(pi1) -
    log(pi2) +
    log(C2) -
    log(C1)

  g21 <- -g12

  # --------------------------------------------
  # LR setup
  # --------------------------------------------

  if (method == "LR") {

    make_lr_object <- function(obj) {

      q <- obj$q
      weights <- obj$weights

      # These closures preserve the old object interface.
      K <- function(t) {

        kent_cgf_values_cpp(
          q, weights, t
        )$K

      }

      K1 <- function(t) {

        kent_cgf_values_cpp(
          q, weights, t
        )$K1

      }

      K2 <- function(t) {

        kent_cgf_values_cpp(
          q, weights, t
        )$K2

      }

      list(
        K = K,
        K1 = K1,
        K2 = K2,
        q = q,
        weights = weights,
        C0 = obj$C0
      )
    }

    obj12 <- make_lr_object(obj12_cpp)
    obj21 <- make_lr_object(obj21_cpp)

  } else {

    # Preserve the existing quadrature implementation.
    # This requires your original fbq_cf_setup().

    obj12 <- fbq_cf_setup(
      A = A1,
      b = b1,
      M = M12,
      d = d12
    )

    obj21 <- fbq_cf_setup(
      A = A2,
      b = b2,
      M = M21,
      d = d21
    )
  }

  list(

    method = method,

    g12 = g12,
    g21 = g21,

    C1 = C1,
    C2 = C2,

    obj12 = obj12,
    obj21 = obj21

  )
}


# ============================================================
# 3. Evaluate pair overlap
# ============================================================

KentPairOverlapEvaluate <- function(setup) {

  if (setup$method == "LR") {

    # Both directions evaluated in one C++ call.

    res <- kent_pair_overlap_evaluate_cpp(

      g12 = setup$g12,
      g21 = setup$g21,

      q12 = setup$obj12$q,
      w12 = setup$obj12$weights,

      q21 = setup$obj21$q,
      w21 = setup$obj21$weights

    )

    return(

      list(

        overlap = res$overlap,

        omega12 = res$omega12,

        omega21 = res$omega21

      )

    )
  }

  # Original quadrature evaluation.

  omega12 <- sum(
    setup$obj12$probabilities[
      setup$obj12$Q_grid > setup$g12
    ]
  )

  omega21 <- sum(
    setup$obj21$probabilities[
      setup$obj21$Q_grid > setup$g21
    ]
  )

  overlap <- 0.5 * (
    omega12 + omega21
  )

  list(
    overlap = overlap,
    omega12 = omega12,
    omega21 = omega21
  )
}


# ============================================================
# 4. Main interface
# ============================================================

KentPairOverlap <- function(

  A1,
  b1,

  A2,
  b2,

  pi1 = 0.5,
  pi2 = 0.5,

  method = c("LR", "quadrature"),

  U = NULL,

  h = 1e-3

) {

  setup <- KentPairOverlapSetup(

    A1 = A1,
    b1 = b1,

    A2 = A2,
    b2 = b2,

    pi1 = pi1,
    pi2 = pi2,

    method = method,

    U = U,

    h = h

  )

  res <- KentPairOverlapEvaluate(setup)

  c(setup, res)
}
