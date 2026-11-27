KentMixSimInit <- function(

  K = 2,

  kappa.range = c(10,40),

  beta.ratio.max = 0.25

){

  ################################################
  # Random point on S^2
  ################################################

  rand_mu <- function(){

    z <- rnorm(3)

    z / sqrt(sum(z^2))

  }

  ################################################
  # Random orthonormal frame
  ################################################

  rand_frame <- function(mu){

    v <- rnorm(3)

    v <- v - sum(v*mu)*mu

    v <- v / sqrt(sum(v^2))

    w <- pracma::cross(mu,v)

    list(
      gamma2 = v,
      gamma3 = w
    )
  }

  ################################################
  # Storage
  ################################################

  mu <- vector("list",K)

  gamma2 <- vector("list",K)

  gamma3 <- vector("list",K)

  kappa <- numeric(K)

  beta <- numeric(K)

  A <- vector("list",K)

  b <- vector("list",K)

  ################################################
  # Generate clusters
  ################################################

  for(k in seq_len(K)){

    mu[[k]] <- rand_mu()

    fr <- rand_frame(
      mu[[k]]
    )

    gamma2[[k]] <- fr$gamma2
    gamma3[[k]] <- fr$gamma3

    kappa[k] <- runif(
      1,
      min(kappa.range),
      max(kappa.range)
    )

    beta.max <-
      beta.ratio.max *
      kappa[k]

    beta[k] <-
      runif(
        1,
        0,
        beta.max
      )

    A[[k]] <-

      beta[k] *

      (
        tcrossprod(
          gamma2[[k]]
        ) -

          tcrossprod(
            gamma3[[k]]
          )

      )

    b[[k]] <-

      kappa[k] *
      mu[[k]]

  }

  ################################################
  # Equal mixing proportions
  ################################################

  pi <- rep(
    1/K,
    K
  )

  ################################################
  # Return
  ################################################

  list(

    K = K,

    p = 3,

    pi = pi,

    mu = mu,

    gamma2 = gamma2,

    gamma3 = gamma3,

    kappa = kappa,

    beta = beta,

    A = A,

    b = b

  )

}


fb_normalizer <- function(
    A,
    b,
    n_u = 100,
    n_theta = 256
){

  gl <- gauss_legendre(n_u)

  u <- gl$nodes
  wu <- gl$weights

  theta <- 2*base::pi*
    (0:(n_theta-1))/n_theta

  u_grid <- rep(
    u,
    each = n_theta
  )

  theta_grid <- rep(
    theta,
    times = n_u
  )

  r <- sqrt(
    pmax(
      0,
      1-u_grid^2
    )
  )

  X <- cbind(

    u_grid,

    r*cos(theta_grid),

    r*sin(theta_grid)

  )

  surf_w <-
    rep(wu,each=n_theta) *
    (2*base::pi/n_theta)

  expo <-

    rowSums(
      (X %*% A)*X
    ) +

    drop(X %*% b)

  sum(
    surf_w *
      exp(expo)
  )

}


fbq_cgf_setup <- function(

  A,
  b,

  M,
  d,

  U,

  h = 1e-3

){

  ################################################
  # normalizer
  ################################################

  fb_norm <- function(A,b){

    expo <-

      rowSums(
        (U %*% A) * U
      ) +

      as.vector(U %*% b)

    4*pi * mean(
      exp(expo)
    )

  }

  ################################################
  # base constant
  ################################################

  C0 <- fb_norm(
    A,
    b
  )

  ################################################
  # MGF
  ################################################

  MQ <- function(t){

    fb_norm(

      A + t*M,

      b + t*d

    ) / C0

  }

  ################################################
  # CGF
  ################################################

  K <- function(t)
    log(MQ(t))

  ################################################
  # derivatives
  ################################################

  K1 <- function(t)

    (K(t+h)-K(t-h)) /
    (2*h)

  K2 <- function(t)

    (
      K(t+h) -
        2*K(t) +
        K(t-h)
    ) / h^2

  ################################################
  # return
  ################################################

  list(

    K = K,

    K1 = K1,

    K2 = K2,

    MQ = MQ,

    C0 = C0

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

  method <- match.arg(method)

  ################################################
  # normalizers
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
  # thresholds
  ################################################

  g12 <-

    log(pi1/pi2) +

    log(C2/C1)

  g21 <-

    log(pi2/pi1) +

    log(C1/C2)

  ################################################
  # helper
  ################################################

  overlap_one_direction <- function(

    A,
    b,

    M,
    d,
    U,
    g

  ){

    if(method == "quadrature"){

      obj <- fbq_cf_setup(

        A = A,
        b = b,

        M = M,
        d = d

      )

      return(

        sum(
          obj$probabilities[
            obj$Q_grid > g
          ]
        )

      )

    }

    ################################################
    # LR
    ################################################

    cgf_obj <- fbq_cgf_setup(

      A = A,
      b = b,

      M = M,
      d = d,

      U = U,

      h = h

    )

    tail <- fbq_tail_lr(

      c  = g,

      K  = cgf_obj$K,

      K1 = cgf_obj$K1,

      K2 = cgf_obj$K2

    )$tail

    tail

  }

  ################################################
  # 1 -> 2
  ################################################

  omega12 <- overlap_one_direction(

    A = A1,
    b = b1,
    U=U,

    M = A2 - A1,
    d = b2 - b1,

    g = g12

  )

  ################################################
  # 2 -> 1
  ################################################

  omega21 <- overlap_one_direction(

    A = A2,
    b = b2,

    U=U,

    M = A1 - A2,
    d = b1 - b2,

    g = g21

  )

  ################################################
  # symmetric overlap
  ################################################

  overlap <-

    0.5 *
    (
      omega12 +
        omega21
    )

  ################################################
  # return
  ################################################

  list(

    method = method,

    overlap = overlap,

    omega12 = omega12,

    omega21 = omega21,

    g12 = g12,

    g21 = g21,

    C1 = C1,

    C2 = C2

  )

}



KentScaleOverlap <- function(

  A1,
  b1,

  A2,
  b2,

  target = 0.03,

  U,

  method = "LR",

  lower = 0.25,
  upper = 10,

  tol = 1e-3,

  verbose = TRUE

){

  ################################################
  # Overlap as a function of scale
  ################################################

  overlap_fn <- function(c){

    out <- KentPairOverlap(

      A1 = c*A1,
      b1 = c*b1,

      A2 = c*A2,
      b2 = c*b2,

      U = U,

      method = method

    )

    out$overlap

  }

  ################################################
  # Endpoint overlaps
  ################################################

  ol.lower <- overlap_fn(lower)

  ol.upper <- overlap_fn(upper)

  if(verbose){

    cat(
      "\nOverlap(lower) =",
      ol.lower,
      "\n"
    )

    cat(
      "Overlap(upper) =",
      ol.upper,
      "\n"
    )

    cat(
      "Target =",
      target,
      "\n"
    )

  }

  ################################################
  # Check whether target is attainable
  ################################################

  overlap.min <- min(
    ol.lower,
    ol.upper
  )

  overlap.max <- max(
    ol.lower,
    ol.upper
  )

  if(
    target < overlap.min ||
    target > overlap.max
  ){

    return(

      list(

        success = FALSE,

        target = target,

        overlap.lower = ol.lower,

        overlap.upper = ol.upper,

        attainable.range =
          c(
            overlap.min,
            overlap.max
          )

      )

    )

  }

  ################################################
  # Root-finding objective
  ################################################

  objective <- function(c){

    overlap_fn(c) - target

  }

  ################################################
  # Solve for scale
  ################################################

  root <- uniroot(

    objective,

    c(lower, upper),

    tol = tol

  )

  c.star <- root$root

  ################################################
  # Final overlap
  ################################################

  final <- KentPairOverlap(

    A1 = c.star*A1,
    b1 = c.star*b1,

    A2 = c.star*A2,
    b2 = c.star*b2,

    U = U,

    method = method

  )

  ################################################
  # Return
  ################################################

  list(

    success = TRUE,

    target = target,

    scale = c.star,

    achieved = final$overlap,

    omega12 = final$omega12,

    omega21 = final$omega21,

    A1 = c.star*A1,

    b1 = c.star*b1,

    A2 = c.star*A2,

    b2 = c.star*b2

  )

}


fbq_tail_lr <- function(

  c,

  K,
  K1,
  K2

){

  ################################################
  # Saddlepoint
  ################################################

  sg <- seq(
    -20,
    20,
    length.out = 101
  )

  vals <- sapply(

    sg,

    function(s)
      K1(s) - c

  )

  idx <- which(

    vals[-1] *
      vals[-length(vals)] <= 0

  )

  if(length(idx) == 0){

    return(

      list(

        tail = NA_real_,
        cdf = NA_real_

      )

    )

  }

  i <- idx[1]

  ################################################
  # Root
  ################################################

  s.star <- uniroot(

    function(s)
      K1(s) - c,

    c(
      sg[i],
      sg[i+1]
    )

  )$root

  ################################################
  # LR
  ################################################

  A <- 2*(
    s.star*c -
      K(s.star)
  )

  if(A < 0)
    return(
      list(
        tail = NA_real_,
        cdf  = NA_real_
      )
    )

  w <-

    sign(s.star) *
    sqrt(A)

  u <-

    s.star *
    sqrt(
      K2(s.star)
    )

  cdf <-

    pnorm(w) +

    dnorm(w) *
    (
      1/w -
        1/u
    )

  list(

    tail = 1 - cdf,

    cdf = cdf,

    s.star = s.star,

    w = w,

    u = u

  )

}


KentPairSample <- function(

    mix,

    scale,

    n = 1000

){

  X1 <- rfb(

    n,

    scale * mix$kappa[1],

    mix$mu[[1]],

    scale * mix$A[[1]]

  )

  X2 <- rfb(

    n,

    scale * mix$kappa[2],

    mix$mu[[2]],

    scale * mix$A[[2]]

  )

  list(

    X1 = X1,

    X2 = X2

  )

}


mix <- KentMixSimInit(K=2)

mix





m <- 100000

Z <- matrix(
  rnorm(3*m),
  ncol = 3
)

U <- Z / sqrt(rowSums(Z^2))




system.time(

out.q <- KentPairOverlap(

  A1 = mix$A[[1]],
  b1 = mix$b[[1]],

  A2 = mix$A[[2]],
  b2 = mix$b[[2]],

  U = U,

  method = "quadrature"

)

)



system.time(

out.lr <- KentPairOverlap(

  A1 = mix$A[[1]],
  b1 = mix$b[[1]],

  A2 = mix$A[[2]],
  b2 = mix$b[[2]],

  U = U,

  method = "LR"

)
)



KentPairSample <- function(

  mix,

  scale,

  n = 1000

){

  X1 <- rfb(

    n,

    scale * mix$kappa[1],

    mix$mu[[1]],

    scale * mix$A[[1]]

  )

  X2 <- rfb(

    n,

    scale * mix$kappa[2],

    mix$mu[[2]],

    scale * mix$A[[2]]

  )

  list(

    X1 = X1,

    X2 = X2

  )

}

samp <- KentPairSample(

  mix,

  scale = out$scale,

  n = 1000

)




KentMixSim2 <- function(

  BarOmega = 0.03,

  n = 1000,

  U,

  overlap_tol = 1e-3,

  max_iter = 100,

  method = "LR"

){

  iter <- 1

  repeat {

    ################################################
    # Generate candidate pair
    ################################################

    mix <- KentMixSimInit(
      K = 2
    )

    ################################################
    # Attempt calibration
    ################################################

    fit <- KentScaleOverlap(

      A1 = mix$A[[1]],
      b1 = mix$b[[1]],

      A2 = mix$A[[2]],
      b2 = mix$b[[2]],

      target = BarOmega,

      U = U,

      method = method

    )

    ################################################
    # Realization cannot attain target
    ################################################

    if(!isTRUE(fit$success)){

      iter <- iter + 1

      if(iter > max_iter)
        stop(
          "Unable to find a realizable configuration."
        )

      next
    }

    ################################################
    # Good solution found
    ################################################

    if(
      abs(
        fit$achieved -
        BarOmega
      ) < overlap_tol
    )
      break

    iter <- iter + 1

    if(iter > max_iter)
      stop(
        "Unable to achieve requested overlap."
      )

  }

  ################################################
  # Simulate observations
  ################################################

  X1 <- rfb(

    n,

    fit$scale *
      mix$kappa[1],

    mix$mu[[1]],

    fit$A1

  )

  X2 <- rfb(

    n,

    fit$scale *
      mix$kappa[2],

    mix$mu[[2]],

    fit$A2

  )

  ################################################
  # Return
  ################################################

  list(

    target_overlap = BarOmega,

    achieved_overlap =
      fit$achieved,

    scale =
      fit$scale,

    iterations =
      iter,

    X1 = X1,

    X2 = X2,

    fit = fit,

    mix = mix

  )

}

ValidateKentMixSim <- function(

  targets = c(
    0.00,
    0.01,
    0.03,
    0.05,
    0.10
  ),

  n = 1000,

  U

){

  ################################################
  # Fixed pair
  ################################################

  mix <- KentMixSimInit(K = 2)

  ################################################
  # Storage
  ################################################

  out <- vector(
    "list",
    length(targets)
  )

  ################################################
  # Loop
  ################################################

  for(i in seq_along(targets)){

    alpha <- targets[i]

    sim <- KentMixSim2(

      BarOmega = alpha,

      U = U,

      n = n

    )

    out[[i]] <-

      data.frame(

        Target =
          alpha,

        Predicted =
          sim$achieved_overlap,

        Scale =
          sim$scale

      )

  }

  ################################################
  # Combine
  ################################################

  summary <- do.call(
    rbind,
    out
  )

  ################################################
  # Error columns
  ################################################

  summary$AbsError <-

    abs(

      summary$Predicted -

        summary$Target

    )

  summary$RelError <-

    ifelse(

      summary$Target == 0,

      NA,

      summary$AbsError /
        summary$Target

    )

  ################################################
  # Return
  ################################################

  summary

}



ValidateKentMixSim <- function(

  targets = c(
    0.00,
    0.01,
    0.03,
    0.05,
    0.10
  ),

  n = 1000,

  U

){

  ################################################
  # Storage
  ################################################

  out <- vector(
    "list",
    length(targets)
  )

  ################################################
  # Loop
  ################################################

  for(i in seq_along(targets)){

    alpha <- targets[i]

    sim <- KentMixSim2(

      BarOmega = alpha,

      U = U,

      n = n

    )

    ################################################
    # Combined sample
    ################################################

    X <- rbind(

      sim$X1,

      sim$X2

    )

    truth <- c(

      rep(
        1,
        nrow(sim$X1)
      ),

      rep(
        2,
        nrow(sim$X2)
      )

    )

    ################################################
    # Bayes rule
    ################################################

    A1 <- sim$fit$A1
    b1 <- sim$fit$b1

    A2 <- sim$fit$A2
    b2 <- sim$fit$b2

    M <- A2 - A1
    d <- b2 - b1

    C1 <- fb_normalizer(
      A1,
      b1
    )

    C2 <- fb_normalizer(
      A2,
      b2
    )

    g <- log(C2/C1)

    ################################################
    # Classification
    ################################################

    Q <-

      rowSums(
        (X %*% M) * X
      ) +

      drop(
        X %*% d
      )

    pred <- ifelse(
      Q > g,
      2,
      1
    )

    tau <- mean(
      pred != truth
    )

    ################################################
    # Results
    ################################################

    out[[i]] <-

      data.frame(

        Target =
          alpha,

        Predicted =
          sim$achieved_overlap,

        Misclassification =
          tau,

        Scale =
          sim$scale

      )

  }

  ################################################
  # Combine
  ################################################

  summary <- do.call(
    rbind,
    out
  )

  ################################################
  # Error summaries
  ################################################

  summary$AbsError <-

    abs(
      summary$Predicted -
        summary$Target
    )

  summary$RelError <-

    ifelse(

      summary$Target == 0,

      NA,

      summary$AbsError /
        summary$Target

    )

  summary$MisclassError <-

    abs(

      summary$Misclassification -

        summary$Predicted

    )

  ################################################
  # Return
  ################################################

  summary

}



# ValidateKentMixSim <- function(
#
#   targets = c(
#     0.00,
#     0.01,
#     0.03,
#     0.05,
#     0.10
#   ),
#
#   n = 1000,
#
#   U
#
# ){
#
#   ################################################
#   # Fixed pair
#   ################################################
#
#   mix <- KentMixSimInit(K = 2)
#
#   ################################################
#   # Storage
#   ################################################
#
#   out <- vector(
#     "list",
#     length(targets)
#   )
#
#   ################################################
#   # Loop
#   ################################################
#
#   for(i in seq_along(targets)){
#
#     alpha <- targets[i]
#
#     sim <- KentMixSim2(
#
#       BarOmega = alpha,
#
#       U = U,
#
#       n = n
#
#     )
#
#     out[[i]] <-
#
#       data.frame(
#
#         Target =
#           alpha,
#
#         Predicted =
#           sim$achieved_overlap,
#
#         Scale =
#           sim$scale
#
#       )
#
#   }
#
#   ################################################
#   # Combine
#   ################################################
#
#   summary <- do.call(
#     rbind,
#     out
#   )
#
#   ################################################
#   # Error columns
#   ################################################
#
#   summary$AbsError <-
#
#     abs(
#
#       summary$Predicted -
#
#         summary$Target
#
#     )
#
#   summary$RelError <-
#
#     ifelse(
#
#       summary$Target == 0,
#
#       NA,
#
#       summary$AbsError /
#         summary$Target
#
#     )
#
#   ################################################
#   # Return
#   ################################################
#
#   summary
#
# }


m <- 100000

Z <- matrix(
  rnorm(3*m),
  ncol = 3
)

U <- Z / sqrt(rowSums(Z^2))



validation <- ValidateKentMixSim(

  targets = c(
    0.00,
    0.01,
    0.03,
    0.05,
    0.10
  ),

  U = U

)

validation

library(ggplot2)

# Combine samples
df <- rbind(
  data.frame(
    X1 = samp$X1[, 1],
    X2 = samp$X1[, 2],
    Group = "Distribution 1"
  ),
  data.frame(
    X1 = samp$X2[, 1],
    X2 = samp$X2[, 2],
    Group = "Distribution 2"
  )
)

df$Group <- factor(
  df$Group,
  levels = c("Distribution 1", "Distribution 2")
)

# Plot
ggplot(df, aes(X1, X2, color = Group, fill = Group)) +

  # Density contours
  stat_density_2d(
    aes(fill = Group),
    geom = "polygon",
    alpha = 0.12,
    color = NA,
    contour = TRUE
  ) +

  # Density contour lines
  stat_density_2d(
    linewidth = 0.65,
    alpha = 0.8,
    contour = TRUE
  ) +

  # Observations
  geom_point(
    alpha = 0.45,
    size = 1.5
  ) +

  scale_color_manual(
    values = c(
      "Distribution 1" = "#2166AC",
      "Distribution 2" = "#D73027"
    )
  ) +

  scale_fill_manual(
    values = c(
      "Distribution 1" = "#2166AC",
      "Distribution 2" = "#D73027"
    )
  ) +

  coord_fixed(
    xlim = c(-1, 1),
    ylim = c(-1, 1)
  ) +

  labs(
    title = "Overlap Between Two RBF Distributions",
    subtitle = "Scatterplot with estimated bivariate density contours",
    x = expression(X[1]),
    y = expression(X[2]),
    color = "Sample",
    fill = "Sample"
  ) +

  theme_classic(base_size = 13) +

  theme(
    plot.title = element_text(
      face = "bold",
      size = 15
    ),
    plot.subtitle = element_text(
      color = "gray35"
    ),
    legend.position = "top",
    legend.title = element_text(face = "bold"),
    axis.title = element_text(face = "bold"),
    panel.border = element_rect(
      color = "black",
      fill = NA,
      linewidth = 0.7
    )
  )

rbind(

  Quadrature =
    c(
      overlap = out.q$overlap,
      omega12 = out.q$omega12,
      omega21 = out.q$omega21
    ),

  LR =
    c(
      overlap = out.lr$overlap,
      omega12 = out.lr$omega12,
      omega21 = out.lr$omega21
    )

)


rbind(

  Quadrature = c(
    overlap = out.q$overlap
  ),

  LR = c(
    overlap = out.lr$overlap
  )

)

out


out$target

out$achieved

out$scale

KentScaleOverlap
