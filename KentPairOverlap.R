KentPairOverlapSetup <- function(

  A1,
  b1,

  A2,
  b2,

  pi1 = 0.5,
  pi2 = 0.5,

  method = c(
    "LR",
    "quadrature"
  ),

  U,
  h = 1e-3

){

  method <- match.arg(method)

  ################################################
  # Normalizers
  ################################################

  C1 <- fb_normalizer(
    A1,
    b1
  )

  C2 <- fb_normalizer(
    A2,
    b2
  )

  ################################################
  # Thresholds
  ################################################

  g12 <-

    log(pi1) -
    log(pi2) +

    log(C2) -
    log(C1)

  g21 <- -g12

  ################################################
  # Discriminant objects
  ################################################

  M12 <- A2 - A1

  d12 <- b2 - b1

  M21 <- -M12

  d21 <- -d12

  if(method == "LR"){

    obj12 <- fbq_cgf_setup(

      A = A1,
      b = b1,

      M = M12,
      d = d12,

      U = U,

      h = h

    )

    obj21 <- fbq_cgf_setup(

      A = A2,
      b = b2,

      M = M21,
      d = d21,

      U = U,

      h = h

    )

  } else {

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


KentPairOverlapEvaluate <- function(

  setup

){

  ################################################
  # Direction 1 -> 2
  ################################################

  if(setup$method == "LR"){

    omega12 <-

      fbq_tail_lr(

        c = setup$g12,

        K = setup$obj12$K,

        K1 = setup$obj12$K1,

        K2 = setup$obj12$K2

      )$tail

    omega21 <-

      fbq_tail_lr(

        c = setup$g21,

        K = setup$obj21$K,

        K1 = setup$obj21$K1,

        K2 = setup$obj21$K2

      )$tail

  } else {

    omega12 <-

      sum(

        setup$obj12$probabilities[
          setup$obj12$Q_grid >
            setup$g12
        ]

      )

    omega21 <-

      sum(

        setup$obj21$probabilities[
          setup$obj21$Q_grid >
            setup$g21
        ]

      )

  }

  overlap <-

    0.5 *

    (
      omega12 +
        omega21
    )

  list(

    overlap = overlap,

    omega12 = omega12,

    omega21 = omega21

  )

}



KentPairOverlap <- function(

  A1,
  b1,

  A2,
  b2,

  pi1 = 0.5,
  pi2 = 0.5,

  method = c(
    "LR",
    "quadrature"
  ),

  U,
  h = 1e-3

){

  setup <-

    KentPairOverlapSetup(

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

  res <-

    KentPairOverlapEvaluate(
      setup
    )

  c(

    setup,

    res

  )

}
