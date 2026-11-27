validate_fb_pipeline <- function(
    Ai,
    bi,
    M,
    d,
    Xi,
    U,
    t.grid = seq(-0.2,0.2,length.out=11),
    h = 1e-3
){

  #----------------------------------
  # Q
  #----------------------------------

  Qi <- rowSums((Xi %*% M) * Xi) +
    as.vector(Xi %*% d)

  meanQ <- mean(Qi)
  varQ  <- var(Qi)

  #----------------------------------
  # Normalizer
  #----------------------------------

  C0 <- fb_norm_fixed(Ai, bi, U)

  MQ.th <- function(t){
    fb_norm_fixed(
      Ai + t*M,
      bi + t*d,
      U
    ) / C0
  }

  MQ.mc <- function(t){
    mean(exp(t*Qi))
  }

  K.th <- function(t){
    log(MQ.th(t))
  }

  K.mc <- function(t){
    log(MQ.mc(t))
  }

  K1.th <- function(t){
    (K.th(t+h)-K.th(t-h))/(2*h)
  }

  K1.mc <- function(t){
    (K.mc(t+h)-K.mc(t-h))/(2*h)
  }

  K2.th <- function(t){
    (K.th(t+h)-2*K.th(t)+K.th(t-h))/h^2
  }

  K2.mc <- function(t){
    (K.mc(t+h)-2*K.mc(t)+K.mc(t-h))/h^2
  }

  #----------------------------------
  # MGF comparison
  #----------------------------------

  comparison <- data.frame(
    t  = t.grid,
    mc = sapply(t.grid, MQ.mc),
    th = sapply(t.grid, MQ.th)
  )

  comparison$rel.err <-
    (comparison$th - comparison$mc) /
    comparison$mc

  #----------------------------------
  # Moment checks
  #----------------------------------

  moments <- c(
    meanQ = meanQ,
    K1.mc = K1.mc(0),
    K1.th = K1.th(0),
    varQ  = varQ,
    K2.mc = K2.mc(0),
    K2.th = K2.th(0)
  )

  #----------------------------------
  # Errors
  #----------------------------------

  mgf.errors <- c(
    max_abs =
      max(abs(comparison$rel.err)),
    mean_abs =
      mean(abs(comparison$rel.err)),
    rmse =
      sqrt(mean(comparison$rel.err^2))
  )

  list(
    moments = moments,
    mgf_errors = mgf.errors,
    comparison = comparison,
    Qi = Qi,
    MQ.mc = MQ.mc,
    MQ.th = MQ.th,
    K.th = K.th,
    K1.th = K1.th,
    K2.th = K2.th
  )
}



fb_norm_fixed <- function(A,b,U)
{
  expo <- rowSums((U %*% A) * U) +
    as.vector(U %*% b)

  4*pi * mean(exp(expo))
}


kappa_i <- 1

mu_i <- c(1,0,0)

Ai <- matrix(0,3,3)

bi <- kappa_i * mu_i


M <- diag(c(1,0,0))

d <- c(0,0,0)

Xi <- rfb(
  N,
  kappa_i,
  mu_i,
  Ai
)

result <- validate_fb_pipeline(
  Ai = Ai,
  bi = bi,
  M = M,
  d = d,
  Xi = Xi,
  U  = U
)

result$moments

result$mgf_errors

head(result$comparison)





validate_full_pipeline <- function(
    Ai,
    bi,
    M,
    d,
    Xi,
    U,
    t.grid = seq(-0.2,0.2,length.out = 11),
    h = 1e-3
){

  ##################################################
  # Fisher-Bingham normalizer
  ##################################################

  fb_norm <- function(A,b){

    expo <- rowSums((U %*% A) * U) +
      as.vector(U %*% b)

    4*pi * mean(exp(expo))
  }

  ##################################################
  # Q values
  ##################################################

  Qi <- rowSums((Xi %*% M) * Xi) +
    as.vector(Xi %*% d)

  ##################################################
  # Base normalizer
  ##################################################

  C0 <- fb_norm(Ai, bi)

  ##################################################
  # MGFs
  ##################################################

  MQ.th <- function(t){

    fb_norm(
      Ai + t*M,
      bi + t*d
    ) / C0

  }

  MQ.mc <- function(t){

    mean(exp(t*Qi))

  }

  ##################################################
  # CGFs
  ##################################################

  K.th <- function(t)
    log(MQ.th(t))

  K.mc <- function(t)
    log(MQ.mc(t))

  ##################################################
  # Derivatives
  ##################################################

  K1.th <- function(t)
    (K.th(t+h) - K.th(t-h))/(2*h)

  K1.mc <- function(t)
    (K.mc(t+h) - K.mc(t-h))/(2*h)

  K2.th <- function(t)
    (K.th(t+h)-2*K.th(t)+K.th(t-h))/h^2

  K2.mc <- function(t)
    (K.mc(t+h)-2*K.mc(t)+K.mc(t-h))/h^2

  ##################################################
  # MGF comparison
  ##################################################

  comparison <- data.frame(
    t  = t.grid,
    mc = sapply(t.grid,MQ.mc),
    th = sapply(t.grid,MQ.th)
  )

  comparison$rel.err <-
    (comparison$th-comparison$mc)/
    comparison$mc

  ##################################################
  # Moment checks
  ##################################################

  moments <- c(

    meanQ = mean(Qi),

    K1.mc = K1.mc(0),
    K1.th = K1.th(0),

    varQ  = var(Qi),

    K2.mc = K2.mc(0),
    K2.th = K2.th(0)

  )

  ##################################################
  # Direct exponential-family checks
  ##################################################

  expo <- rowSums((U %*% Ai)*U) +
    as.vector(U %*% bi)

  w <- exp(expo)

  EQ.direct <-
    sum(
      (
        rowSums((U %*% M)*U) +
          as.vector(U %*% d)
      ) * w
    ) / sum(w)

  ##################################################
  # Error summaries
  ##################################################

  mgf.errors <- c(

    max_abs =
      max(abs(comparison$rel.err)),

    mean_abs =
      mean(abs(comparison$rel.err)),

    rmse =
      sqrt(mean(comparison$rel.err^2))

  )

  ##################################################
  # Return everything
  ##################################################

  list(

    moments = moments,

    direct_check = c(
      direct = EQ.direct,
      meanQ  = mean(Qi)
    ),

    mgf_errors = mgf.errors,

    comparison = comparison,

    Qi = Qi,

    MQ.mc = MQ.mc,
    MQ.th = MQ.th,

    K.mc = K.mc,
    K.th = K.th,

    K1.mc = K1.mc,
    K1.th = K1.th,

    K2.mc = K2.mc,
    K2.th = K2.th

  )
}


Ai <- matrix(0,3,3)

bi <- c(1,0,0)

M <- diag(c(1,0,0))

d <- c(0,0,0)

Xi <- rfb(
  N,
  1,
  c(1,0,0),
  Ai
)

result <- validate_full_pipeline(
  Ai, bi, M, d,
  Xi = Xi,
  U  = U
)


result$direct_check
result$moments
result$mgf_errors



################################################
# 0. Common objects
################################################

bi <- kappa_i * mu_i
bj <- kappa_j * mu_j

M <- Aj - Ai
d <- bj - bi

################################################
# 1. Validation pipeline
################################################

result <- validate_kent_pipeline(

  Ai = Ai,
  bi = bi,

  M = M,
  d = d,

  Xi = Xi,

  U = U,

  t.grid = seq(-0.2,0.2,length.out=11),

  h = 1e-3
)

################################################
# 2. Core diagnostics
################################################

cat("\n====================\n")
cat("MOMENTS\n")
cat("====================\n")

print(result$moments)

cat("\n====================\n")
cat("DIRECT CHECK\n")
cat("====================\n")

print(result$direct_check)

cat("\n====================\n")
cat("MGF ERRORS\n")
cat("====================\n")

print(result$mgf_errors)

cat("\n====================\n")
cat("MGF COMPARISON\n")
cat("====================\n")

print(result$comparison)

################################################
# 3. MGF plot
################################################

plot(
  result$comparison$t,
  result$comparison$mc,
  pch = 19,
  col = "red",
  ylim = range(
    c(
      result$comparison$mc,
      result$comparison$th
    )
  ),
  xlab = "t",
  ylab = "MGF",
  main = "MGF Validation"
)

lines(
  result$comparison$t,
  result$comparison$th,
  col = "blue",
  lwd = 3
)

legend(
  "topleft",
  c("MC","Theory"),
  col = c("red","blue"),
  pch = c(19,NA),
  lty = c(NA,1),
  bty = "n"
)

################################################
# 4. Q distribution
################################################

Qi <- result$Qi

hist(
  Qi,
  breaks = 100,
  probability = TRUE,
  main = "Distribution of Q",
  xlab = "Q"
)

################################################
# 5. Sanity checks
################################################

cat("\n====================\n")
cat("PASS / FAIL\n")
cat("====================\n")

pass_mean <-
  abs(
    result$moments["meanQ"]
    -
      result$moments["K1.th"]
  ) < 0.05 * abs(result$moments["meanQ"])

pass_var <-
  abs(
    result$moments["varQ"]
    -
      result$moments["K2.th"]
  ) < 0.05 * abs(result$moments["varQ"])

pass_mgf <-
  result$mgf_errors["max_abs"] < 0.01

print(
  c(
    MeanCheck = pass_mean,
    VarCheck  = pass_var,
    MGFCheck  = pass_mgf
  )
)



################################################
# Kent i
################################################

bi <- kappa_i * mu_i

################################################
# Kent j
################################################

bj <- kappa_j * mu_j

################################################
# Overlap theorem objects
################################################

M <- Aj - Ai

d <- bj - bi

################################################
# Generate sample from class i
################################################

Xi <- rfb(
  N,
  kappa_i,
  mu_i,
  Ai
)

################################################
# Common sphere sample
################################################

Nmc <- 1e6

Z <- matrix(
  rnorm(3 * Nmc),
  ncol = 3
)

U <- Z / sqrt(
  rowSums(Z^2)
)

################################################
# Run validation
################################################

result <- validate_full_pipeline(

  Ai = Ai,
  bi = bi,

  M = M,
  d = d,

  Xi = Xi,
  U  = U,

  t.grid = seq(
    -0.2,
    0.2,
    length.out = 11
  ),

  h = 1e-3
)

################################################
# Report
################################################

result$moments

result$direct_check

result$mgf_errors

head(result$comparison)



s.grid <- seq(-0.5,0.5,length.out=41)

plot(
  s.grid,
  sapply(s.grid, result$K1.th),
  type="l",
  lwd=2
)

abline(
  h = mean(result$Qi),
  col="red"
)

plot(
  s.grid,
  sapply(s.grid, result$K2.th),
  type="l",
  lwd=2
)


q.grid <- quantile(
  result$Qi,
  probs = c(
    .05,.10,.25,.50,.75,.90,.95
  )
)

sapply(q.grid, s.star)



###################################################
# Extract validated objects
###################################################

Qi <- result$Qi

K  <- result$K.th
K1 <- result$K1.th
K2 <- result$K2.th

F.mc <- ecdf(Qi)

###################################################
# Verify root structure
###################################################

q.grid <- quantile(
  Qi,
  probs = c(
    .05,.10,.25,.50,.75,.90,.95
  )
)

s.star <- function(q){

  uniroot(
    function(s) K1(s) - q,
    c(-2,2)
  )$root
}

root.check <- sapply(
  q.grid,
  s.star
)

print(root.check)

###################################################
# Lugannani-Rice
###################################################

LR.cdf <- function(q){

  s <- s.star(q)

  w <- sign(s) *
    sqrt(
      2 * (s*q - K(s))
    )

  u <- s * sqrt(
    K2(s)
  )

  pnorm(w) +
    dnorm(w) *
    (1/w - 1/u)
}

###################################################
# CDF comparison
###################################################

q.compare <- quantile(
  Qi,
  probs = seq(
    0.05,
    0.95,
    by = 0.05
  )
)

F.mc.vec <- F.mc(q.compare)

F.lr.vec <- sapply(
  q.compare,
  LR.cdf
)

###################################################
# Error statistics
###################################################

err <- F.lr.vec - F.mc.vec

cdf.summary <- c(

  max_abs =
    max(abs(err)),

  mean_abs =
    mean(abs(err)),

  rmse =
    sqrt(mean(err^2))

)

print(cdf.summary)

###################################################
# Diagnostic plots
###################################################

par(mfrow=c(1,2))

plot(
  F.mc.vec,
  F.lr.vec,
  pch = 19,
  xlab = "Monte Carlo CDF",
  ylab = "Lugannani-Rice CDF",
  main = "CDF Comparison"
)

abline(
  0,1,
  col="red",
  lwd=2
)

plot(
  F.mc.vec,
  err,
  pch=19,
  xlab="Monte Carlo CDF",
  ylab="LR - MC",
  main="CDF Error"
)

abline(
  h=0,
  col="red",
  lwd=2
)

###################################################
# Full comparison table
###################################################

cdf.table <- data.frame(

  q = as.numeric(q.compare),

  MC = F.mc.vec,

  LR = F.lr.vec,

  Error = err

)

print(cdf.table)




#################################cdf inversion method##########

gauss_legendre <- function(n) {

  if (n < 2L) stop("n must be at least 2.")

  j <- seq_len(n - 1L)

  beta <- j / sqrt(4 * j^2 - 1)

  J <- matrix(0, n, n)

  J[cbind(j, j + 1L)] <- beta
  J[cbind(j + 1L, j)] <- beta

  eig <- eigen(J, symmetric = TRUE)

  ord <- order(eig$values)

  nodes <- eig$values[ord]

  weights <- 2 * eig$vectors[1, ord]^2

  list(
    nodes = nodes,
    weights = weights
  )
}


fbq_cf_setup <- function(
    A,
    b,
    M,
    d = rep(0,3),
    n_u = 100,
    n_theta = 256
) {

  #-----------------------------------------
  # Validation
  #-----------------------------------------

  A <- as.matrix(A)
  M <- as.matrix(M)

  b <- as.numeric(b)
  d <- as.numeric(d)

  if(!all(dim(A) == c(3,3)))
    stop("A must be 3 x 3.")

  if(!all(dim(M) == c(3,3)))
    stop("M must be 3 x 3.")

  if(length(b) != 3)
    stop("b must have length 3.")

  if(length(d) != 3)
    stop("d must have length 3.")

  if(any(!is.finite(A)))
    stop("A contains non-finite values.")

  if(any(!is.finite(M)))
    stop("M contains non-finite values.")

  if(any(!is.finite(b)))
    stop("b contains non-finite values.")

  if(any(!is.finite(d)))
    stop("d contains non-finite values.")

  # Symmetrize

  A <- (A + t(A))/2
  M <- (M + t(M))/2

  #-----------------------------------------
  # Quadrature grid
  #-----------------------------------------

  gl <- gauss_legendre(n_u)

  u <- gl$nodes
  wu <- gl$weights

  theta <- 2*pi*(0:(n_theta-1))/n_theta

  u_grid <- rep(u, each=n_theta)

  theta_grid <- rep(theta, times=n_u)

  r <- sqrt(pmax(0,1-u_grid^2))

  X <- cbind(
    u_grid,
    r*cos(theta_grid),
    r*sin(theta_grid)
  )

  surface_weights <-
    rep(wu, each=n_theta) *
    (2*pi/n_theta)

  #-----------------------------------------
  # Base Fisher-Bingham exponent
  #-----------------------------------------

  base <-
    rowSums((X %*% A) * X) +
    drop(X %*% b)

  #-----------------------------------------
  # Q(x)
  #-----------------------------------------

  g <-
    rowSums((X %*% M) * X) +
    drop(X %*% d)

  #-----------------------------------------
  # Normalized probabilities
  #-----------------------------------------

  log_weights <-
    log(surface_weights) +
    base

  shift <- max(log_weights)

  weights <-
    exp(log_weights - shift)

  probabilities <-
    weights / sum(weights)

  #-----------------------------------------
  # Characteristic function
  #-----------------------------------------

  cf <- function(t){

    vapply(
      t,
      function(tt){

        sum(
          probabilities *
            exp(1i * tt * g)
        )

      },
      complex(1)
    )

  }

  #-----------------------------------------
  # MGF
  #-----------------------------------------

  mgf <- function(t){

    vapply(
      t,
      function(tt){

        sum(
          probabilities *
            exp(tt * g)
        )

      },
      numeric(1)
    )

  }

  #-----------------------------------------
  # Moments
  #-----------------------------------------

  mean_Q <-
    sum(probabilities * g)

  var_Q <-
    sum(
      probabilities *
        (g - mean_Q)^2
    )

  #-----------------------------------------
  # Return
  #-----------------------------------------

  list(

    cf = cf,

    mgf = mgf,

    mean_Q = mean_Q,

    var_Q = var_Q,

    support_grid = range(g),

    Q_grid = g,

    probabilities = probabilities,

    A = A,
    b = b,
    M = M,
    d = d,

    n_u = n_u,
    n_theta = n_theta
  )
}


gil_pelaez_cdf <- function(
    q,
    cf,
    mean_Q,
    T = 100,
    rel.tol = 1e-6,
    abs.tol = 1e-8,
    subdivisions = 2000
) {

  # -----------------------------------------
  # Integrand
  # -----------------------------------------

  integrand <- function(t) {

    vapply(
      t,
      function(tt) {

        if (abs(tt) < 1e-6) {
          return(mean_Q - q)
        }

        phi <- cf(tt)

        Im(exp(-1i * tt * q) * phi) / tt
      },
      numeric(1)
    )
  }

  # -----------------------------------------
  # Numerical integration
  # -----------------------------------------

  result <- integrate(
    integrand,
    lower = 0,
    upper = T,
    rel.tol = rel.tol,
    abs.tol = abs.tol,
    subdivisions = subdivisions,
    stop.on.error = TRUE
  )

  Fq <- 0.5 - result$value / base::pi

  list(
    q = q,
    cdf = Fq,
    integral = result$value,
    integration_error = result$abs.error,
    truncation_limit = T,
    message = result$message
  )
}

################################################
# Base Fisher-Bingham model
################################################

bi <- kappa_i * mu_i
bj <- kappa_j * mu_j

M <- Aj - Ai
d <- bj - bi

cf_obj <- fbq_cf_setup(

  A = Ai,
  b = bi,

  M = M,
  d = d,

  n_u = 100,
  n_theta = 256

)

cf <- cf_obj$cf



cf_check <- c(
  phi_0 = cf(0),
  phi_1 = cf(1),
  phi_5 = cf(5)
)

print(cf_check)

stopifnot(
  abs(cf(0) - 1) < 1e-10,
  all(Mod(cf(c(0, 1, 5, 10))) <= 1 + 1e-10)
)


q.grid <- quantile(
  Qi,
  probs = seq(
    0.05,
    0.95,
    by = 0.05
  )
)

F.mc.vec <- F.mc(q.grid)

F.lr.vec <- sapply(
  q.grid,
  LR.cdf
)


F.cf.vec <- sapply(
  q.grid,
  function(q) {
    gil_pelaez_cdf(
      q = q,
      cf = cf,
      mean_Q = cf_obj$mean_Q,
      T = 100
    )$cdf
  }
)


range(F.cf.vec)


comparison <- data.frame(
  q = as.numeric(q.grid),
  Monte_Carlo = as.numeric(F.mc.vec),
  Lugannani_Rice = as.numeric(F.lr.vec),
  CF_Inversion = as.numeric(F.cf.vec)
)

print(comparison)



###################### Sphere quadrature erroraccuracy##

resolutions <- list(
  c(50, 128),
  c(100, 256),
  c(150, 512),
  c(200, 768)
)

cf_results <- vector("list", length(resolutions))

################################################
# Fisher-Bingham parameters
################################################

bi <- kappa_i * mu_i
bj <- kappa_j * mu_j

################################################
# Overlap statistic
################################################

M <- Aj - Ai
d <- bj - bi

################################################
# Resolution study
################################################

cf_results <- vector(
  "list",
  length(resolutions)
)

for(i in seq_along(resolutions)) {

  cf_results[[i]] <- fbq_cf_setup(

    A = Ai,
    b = bi,

    M = M,
    d = d,

    n_u     = resolutions[[i]][1],
    n_theta = resolutions[[i]][2]

  )

}



T_values <- c(25, 50, 100, 200)

q_test <- as.numeric(
  quantile(Qi, probs = c(0.05, 0.25, 0.50, 0.75, 0.95))
)

truncation_results <- sapply(
  T_values,
  function(Tmax) {

    sapply(
      q_test,
      function(q) {

        gil_pelaez_cdf(
          q = q,
          cf = cf,
          mean_Q = cf_obj$mean_Q,
          T = Tmax
        )$cdf
      }
    )
  }
)

colnames(truncation_results) <- paste0("T_", T_values)

rownames(truncation_results) <- paste0("q_", seq_along(q_test))

print(truncation_results)



########################Beta approximation#################

################################################
# Standalone Beta approximation
################################################

mean_Q <- unname(
  result$moments["meanQ"]
)

var_Q <- unname(
  result$moments["varQ"]
)

################################################
# Support estimate
################################################

qmin <- min(Qi)

qmax <- max(Qi)

################################################
# Construct Beta approximation
################################################

beta_obj <- fbq_beta_setup(

  mean_Q = mean_Q,

  var_Q = var_Q,

  qmin = qmin,

  qmax = qmax

)

qmin <- min(cf_obj$Q_grid)
qmax <- max(cf_obj$Q_grid)

fbq_beta_setup <- function(
    mean_Q,
    var_Q,
    qmin,
    qmax
){

  rng <- qmax - qmin

  m <- (mean_Q - qmin)/rng

  v <- var_Q/(rng^2)

  tmp <- m*(1-m)/v - 1

  alpha <- m*tmp

  gamma <- (1-m)*tmp

  list(
    alpha = alpha,
    gamma = gamma,
    qmin = qmin,
    qmax = qmax
  )
}


fbq_beta_cdf <- function(
    q,
    beta_obj
){

  y <- (q - beta_obj$qmin) /
    (beta_obj$qmax - beta_obj$qmin)

  y <- pmin(
    pmax(y,0),
    1
  )

  pbeta(
    y,
    shape1 = beta_obj$alpha,
    shape2 = beta_obj$gamma
  )
}


fbq_beta_tail <- function(
    x,
    beta_obj
){

  1 - fbq_beta_cdf(
    x,
    beta_obj
  )
}






F.beta.vec <- sapply(

  q.grid,

  function(q)
    fbq_beta_cdf(
      q,
      beta_obj
    )

)


comparison$Beta <- F.beta.vec


comparison$Err_Beta <-
  comparison$Beta -
  comparison$Monte_Carlo

comparison$AbsErr_Beta <-
  abs(comparison$Err_Beta)


performance <- data.frame(

  Method = c(
    "Lugannani-Rice",
    "Beta"
  ),

  MaxAbsError = c(

    max(abs(
      comparison$Lugannani_Rice -
        comparison$Monte_Carlo
    )),

    max(abs(
      comparison$Beta -
        comparison$Monte_Carlo
    ))

  ),

  MeanAbsError = c(

    mean(abs(
      comparison$Lugannani_Rice -
        comparison$Monte_Carlo
    )),

    mean(abs(
      comparison$Beta -
        comparison$Monte_Carlo
    ))

  ),

  RMSE = c(

    sqrt(mean(
      (comparison$Lugannani_Rice -
         comparison$Monte_Carlo)^2
    )),

    sqrt(mean(
      (comparison$Beta -
         comparison$Monte_Carlo)^2
    ))

  )

)

performance








########################reporting############################


fbq_method_report <- function(
    q.grid,
    F.mc.vec,
    F.lr.vec,
    F.cf.vec,
    F.beta.vec
){

  ################################################
  # Assemble
  ################################################

  comparison <- data.frame(

    q = as.numeric(q.grid),

    MonteCarlo = as.numeric(F.mc.vec),

    CF_Inversion = as.numeric(F.cf.vec),

    LugannaniRice = as.numeric(F.lr.vec),

    Beta = as.numeric(F.beta.vec)

  )

  ################################################
  # Errors
  ################################################

  comparison$Err_INV <-
    comparison$CF_Inversion -
    comparison$MonteCarlo

  comparison$Err_LR <-
    comparison$LugannaniRice -
    comparison$MonteCarlo

  comparison$Err_BETA <-
    comparison$Beta -
    comparison$MonteCarlo

  ################################################
  # Metrics
  ################################################

  metrics <- rbind(

    CF_Inversion = c(

      MaxAbs =
        max(abs(comparison$Err_INV)),

      MeanAbs =
        mean(abs(comparison$Err_INV)),

      RMSE =
        sqrt(mean(comparison$Err_INV^2))

    ),

    Lugannani_Rice = c(

      MaxAbs =
        max(abs(comparison$Err_LR)),

      MeanAbs =
        mean(abs(comparison$Err_LR)),

      RMSE =
        sqrt(mean(comparison$Err_LR^2))

    ),

    Beta = c(

      MaxAbs =
        max(abs(comparison$Err_BETA)),

      MeanAbs =
        mean(abs(comparison$Err_BETA)),

      RMSE =
        sqrt(mean(comparison$Err_BETA^2))

    )

  )

  ################################################
  # Recommendation
  ################################################

  best_method <-
    rownames(metrics)[
      which.min(metrics[, "RMSE"])
    ]

  ################################################
  # Figure 1
  # CDF comparison
  ################################################

  oldpar <- par(no.readonly = TRUE)
  on.exit(par(oldpar))

  par(
    mfrow = c(2,2),
    mar = c(4,4,3,1)
  )

  plot(
    comparison$MonteCarlo,
    comparison$CF_Inversion,
    pch = 19,
    col = "black",
    cex = 1.1,
    xlab = "Monte Carlo CDF",
    ylab = "Approximation",
    main = "CF Inversion"
  )

  abline(
    0,1,
    col = "red",
    lwd = 2
  )

  ################################################
  # Figure 2
  ################################################

  plot(
    comparison$MonteCarlo,
    comparison$LugannaniRice,
    pch = 19,
    col = "blue",
    cex = 1.1,
    xlab = "Monte Carlo CDF",
    ylab = "Approximation",
    main = "Lugannani-Rice"
  )

  abline(
    0,1,
    col = "red",
    lwd = 2
  )

  ################################################
  # Figure 3
  ################################################

  plot(
    comparison$MonteCarlo,
    comparison$Beta,
    pch = 19,
    col = "darkgreen",
    cex = 1.1,
    xlab = "Monte Carlo CDF",
    ylab = "Approximation",
    main = "Beta Approximation"
  )

  abline(
    0,1,
    col = "red",
    lwd = 2
  )

  ################################################
  # Figure 4
  ################################################

  plot(
    comparison$MonteCarlo,
    comparison$Err_BETA,
    type = "b",
    pch = 19,
    col = "darkgreen",
    ylim = range(
      c(
        comparison$Err_INV,
        comparison$Err_LR,
        comparison$Err_BETA
      )
    ),
    xlab = "Monte Carlo CDF",
    ylab = "Error",
    main = "Error Comparison"
  )

  lines(
    comparison$MonteCarlo,
    comparison$Err_LR,
    type = "b",
    pch = 17,
    col = "blue"
  )

  lines(
    comparison$MonteCarlo,
    comparison$Err_INV,
    type = "b",
    pch = 15,
    col = "black"
  )

  abline(
    h = 0,
    lwd = 2
  )

  legend(
    "topleft",
    legend = c(
      "CF Inversion",
      "Lugannani-Rice",
      "Beta"
    ),
    col = c(
      "black",
      "blue",
      "darkgreen"
    ),
    pch = c(
      15,
      17,
      19
    ),
    bty = "n"
  )

  ################################################
  # Text Report
  ################################################

  cat("\n")
  cat("=====================================\n")
  cat("FBQ DISTRIBUTION APPROXIMATION REPORT\n")
  cat("=====================================\n\n")

  print(round(metrics, 6))

  cat("\n")

  cat(
    "Recommended method:",
    best_method,
    "\n"
  )

  ################################################
  # Return
  ################################################

  invisible(
    list(
      comparison = comparison,
      metrics = metrics,
      best_method = best_method
    )
  )

}
