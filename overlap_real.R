library(movMF)

set.seed(123)

# ==========================================================
# PARAMETERS
# ==========================================================

kappa_i <- 20
kappa_j <- 5

mu_i <- c(1,0,0)
mu_j <- c(0,1,0)

pi_i <- 0.5
pi_j <- 0.5

N <- 200000

# ==========================================================
# MONTE CARLO
# ==========================================================

X <- rmovMF(N,
            theta = kappa_i * mu_i)

# vMF normalizing constant for S^2
Cp <- function(kappa){
  kappa/(4*pi*sinh(kappa))
}

fi <- function(x){
  Cp(kappa_i) *
    exp(kappa_i * drop(x %*% mu_i))
}

fj <- function(x){
  Cp(kappa_j) *
    exp(kappa_j * drop(x %*% mu_j))
}

misclassified <-
  pi_i * fi(X) <
  pi_j * fj(X)

omega_mc <- mean(misclassified)

# ==========================================================
# THEORETICAL FORMULA
# ==========================================================

a <- kappa_i * mu_i -
  kappa_j * mu_j

b <- log(
  pi_j * Cp(kappa_j) /
    (pi_i * Cp(kappa_i))
)

threshold <- b / sqrt(sum(a^2))

# rotate a to first axis
u <- a / sqrt(sum(a^2))

# choose orthonormal basis
v <- c(-u[2], u[1], 0)
v <- v / sqrt(sum(v^2))

w <- pracma::cross(u,v)

Tmat <- cbind(u,v,w)

Y <- X %*% Tmat

# empirical theorem probability
omega_empirical_theorem <-
  mean(Y[,1] < threshold)

# ==========================================================
# CLOSED FORM CDF ON S^2
#
# F(t)=P(Y1<=t)
#
# f(y)= kappa exp(kappa y)/
#       (2 sinh(kappa))
#
# only valid when mean direction
# aligns with axis 1
# ==========================================================

nu <- drop(t(Tmat) %*% mu_i)

kappa <- kappa_i

# numerical integral
fY1 <- function(y){

  exp(kappa * nu[1] * y) *
    besselI(
      kappa *
        sqrt(1 - nu[1]^2) *
        sqrt(1 - y^2),
      nu = 0
    )
}

denom <- integrate(fY1,
                   -1,1)$value

omega_theory <-
  integrate(
    function(y) fY1(y),
    -1,
    threshold
  )$value / denom

# ==========================================================
# RESULTS
# ==========================================================

cat("\n")
cat("Monte Carlo overlap      :", omega_mc, "\n")

cat("Rotated-theorem overlap  :",
    omega_empirical_theorem,
    "\n")

cat("Theoretical overlap      :",
    omega_theory,
    "\n")







library(movMF)

Cp <- function(kappa){
  if(kappa == 0) return(1/(4*pi))
  kappa/(4*pi*sinh(kappa))
}

vmf_overlap <- function(alpha,
                        kappa_i = 20,
                        kappa_j = 20,
                        N = 100000){

  mu_i <- c(1,0,0)

  mu_j <- c(
    cos(alpha),
    sin(alpha),
    0
  )

  X <- rmovMF(
    N,
    theta = kappa_i * mu_i
  )

  a <- kappa_i * mu_i -
    kappa_j * mu_j

  b <- log(
    Cp(kappa_j) /
      Cp(kappa_i)
  )

  mc <- mean(
    drop(X %*% a) < b
  )

  c(mc = mc)
}

alpha <- seq(
  0.05,
  pi,
  length.out = 40
)

alpha = pi/4

ov <- sapply(
  alpha,
  vmf_overlap
)

plot(
  alpha,
  ov,
  type = "b",
  pch = 19,
  xlab = "Angular separation",
  ylab = expression(omega[j*"|"*i]),
  main = "vMF overlap versus angle"
)

alpha <- seq(0.05, pi, length.out = 200)

omega_gauss <-
  2 * pnorm(
    -sqrt(20) * alpha / 2
  )

lines(
  alpha,
  omega_gauss,
  col = "red",
  lwd = 2
)





###############################step#########################

library(Directional)


# concentration parameters
kappa_i <- 15
beta_i  <- 2

# mean direction
mu_i <- rnorm(3)
mu_i <- mu_i / sqrt(sum(mu_i^2))


tmp <- c(1,0,0)

if(abs(sum(tmp*mu_i)) > .9)
  tmp <- c(0,1,0)

y2_i <- tmp - sum(tmp*mu_i)*mu_i
y2_i <- y2_i / sqrt(sum(y2_i^2))

y3_i <- pracma::cross(mu_i, y2_i)

rbind(mu_i, y2_i, y3_i)

round(rbind(mu_i,y2_i,y3_i) %*%
        t(rbind(mu_i,y2_i,y3_i)),6)


# population j parameters


kappa_j <- 12
beta_j  <- 1

mu_j <- rnorm(3)
mu_j <- mu_j / sqrt(sum(mu_j^2))

tmp <- c(1,0,0)

if(abs(sum(tmp*mu_j)) > .9)
  tmp <- c(0,1,0)

y2_j <- tmp - sum(tmp*mu_j)*mu_j
y2_j <- y2_j / sqrt(sum(y2_j^2))

y3_j <- pracma::cross(mu_j, y2_j)


Ai <- beta_i *
  (tcrossprod(y2_i) -
     tcrossprod(y3_i))

Aj <- beta_j *
  (tcrossprod(y2_j) -
     tcrossprod(y3_j))


# checking symmetry

all.equal(Ai,t(Ai))
all.equal(Aj,t(Aj))


##############################


Ai <- matrix(0,3,3)
bi <- c(1,0,0)

M <- diag(c(1,0,0))
d <- c(0,0,0)

#######################


M <- Aj - Ai

d <- kappa_j*mu_j -
  kappa_i*mu_i


N <- 50000

Xi <- rfb(N,
         kappa_i,
         mu_i,
         Ai)


# 1. Generate Xi from class i

# 2. Compute Qi
Qi <- rowSums((Xi %*% M) * Xi) +
  as.vector(Xi %*% d)

# 3. Estimate cj/ci
cj_over_ci <- mean(exp(Qi))

# 4. Equal priors
pi <- pj <- 0.5

# 5. Classification threshold
gji <- log(pi/pj) + log(cj_over_ci)

# 6. Overlap probability
wij.mc <- mean(Qi > gji)

mean(Qi)
var(Qi)

cj_over_ci
gji

wij.mc



mean(Qi > gji)

mean(Qj > gji)



# Samples from class i
Xi <- rfb(N, kappa_i, mu_i, Ai)

Qi <- rowSums((Xi %*% M) * Xi) +
  as.vector(Xi %*% d)

# Samples from class j
Xj <- rfb(N, kappa_j, mu_j, Aj)

Qj <- rowSums((Xj %*% M) * Xj) +
  as.vector(Xj %*% d)

# Misclassification i -> j
wij <- mean(Qi > gji)

# Correct classification of i
wii <- mean(Qi <= gji)

# Misclassification j -> i
wji <- mean(Qj <= gji)

# Correct classification of j
wjj <- mean(Qj > gji)

c(wii=wii,
  wij=wij,
  wji=wji,
  wjj=wjj)




par(mfrow=c(1,2))

hist(Qi,
     breaks=100,
     prob=TRUE,
     main="Qi",
     xlab="Q")

abline(v=gji,col=2,lwd=3)

hist(Qj,
     breaks=100,
     prob=TRUE,
     main="Qj",
     xlab="Q")

abline(v=gji,col=2,lwd=3)




t.grid <- seq(-0.5,0.5,length.out=21)

mgf.mc <- sapply(
  t.grid,
  function(t) mean(exp(t*Qi))
)



# ============================================================
# METHOD C: EXACT 1D NUMERICAL QUADRATURE
# For the canonical Kent FB5 parameterization
# ============================================================

estimate_fb5_integral <- function(
    kappa,
    beta,
    rel.tol = 1e-10,
    subdivisions = 1000
) {

  if (!is.finite(kappa) || kappa < 0) {
    stop("kappa must be finite and nonnegative.")
  }

  if (!is.finite(beta) || beta < 0) {
    stop("beta must be finite and nonnegative.")
  }

  if (beta > 0 && 2 * beta >= kappa) {
    stop("The Kent FB5 parameter constraint requires 2*beta < kappa.")
  }

  # ----------------------------------------------------------
  # Logarithm of the integrand, excluding the 2*pi factor
  # ----------------------------------------------------------

  log_integrand <- function(u) {

    z <- beta * (1 - u^2)

    # Scaled modified Bessel function:
    # exp(-z) * I_0(z)
    log_I0_scaled <- log(
      besselI(
        z,
        nu = 0,
        expon.scaled = TRUE
      )
    )

    kappa * u +
      z +
      log_I0_scaled
  }

  # ----------------------------------------------------------
  # Numerical scaling
  # ----------------------------------------------------------

  # Locate a good scaling value using a grid and local
  # optimization around its largest value.

  grid <- seq(-1, 1, length.out = 2001)

  grid_values <- vapply(
    grid,
    log_integrand,
    numeric(1)
  )

  index_max <- which.max(grid_values)

  lower <- grid[max(1, index_max - 1)]
  upper <- grid[min(length(grid), index_max + 1)]

  local_max <- if (upper > lower) {
    optimize(
      log_integrand,
      interval = c(lower, upper),
      maximum = TRUE
    )$objective
  } else {
    grid_values[index_max]
  }

  shift <- max(
    grid_values[index_max],
    local_max
  )

  # ----------------------------------------------------------
  # Integrate the scaled function
  # ----------------------------------------------------------

  integral_result <- integrate(
    function(u) {
      exp(vapply(u, log_integrand, numeric(1)) - shift)
    },
    lower = -1,
    upper = 1,
    rel.tol = rel.tol,
    subdivisions = subdivisions,
    stop.on.error = TRUE
  )

  # ----------------------------------------------------------
  # Recover the normalizing constant
  # ----------------------------------------------------------

  log_C <- log(2 * pi) +
    shift +
    log(integral_result$value)

  list(
    method = "Exact one-dimensional numerical integration",
    kappa = kappa,
    beta = beta,
    log_C = log_C,
    C = exp(log_C),
    absolute_error_scaled = integral_result$abs.error,
    relative_tolerance = rel.tol,
    integration_message = integral_result$message
  )
}



# ============================================================
# METHOD A: KENT NORMALIZING CONSTANT
# Kent (1982)
# ============================================================

estimate_fb5_kent <- function(kappa, beta, j = 100) {

  # Parameter validation
  if (!is.numeric(kappa) || length(kappa) != 1 ||
      !is.finite(kappa) || kappa < 0) {
    stop("kappa must be a finite nonnegative scalar.")
  }

  if (!is.numeric(beta) || length(beta) != 1 ||
      !is.finite(beta) || beta < 0) {
    stop("beta must be a finite nonnegative scalar.")
  }

  if (2 * beta >= kappa && beta != 0) {
    stop("The Kent FB5 parameter constraint requires 2*beta < kappa.")
  }

  if (length(j) != 1 || !is.finite(j) ||
      j < 1 || j != as.integer(j)) {
    stop("j must be a positive integer.")
  }

  log_C <- Directional::kent.logcon(
    k = kappa,
    b = beta,
    j = as.integer(j)
  )

  list(
    method = "Kent normalizing-constant expansion",
    kappa = kappa,
    beta = beta,
    terms = as.integer(j),
    log_C = as.numeric(log_C),
    C = exp(as.numeric(log_C))
  )
}



# ============================================================
# COMPARISON OF FB5 NORMALIZING CONSTANT ESTIMATORS
# ============================================================

compare_fb5_normalizers <- function(kappa, beta) {

  # Method A: Kent expansion
  kent_100 <- estimate_fb5_kent(
    kappa, beta, j = 100
  )

  kent_200 <- estimate_fb5_kent(
    kappa, beta, j = 200
  )

  # Method B: Kume-Wood saddlepoint
  saddle <- estimate_fb5_saddle(
    kappa, beta
  )

  # Method C: Exact one-dimensional quadrature
  exact <- estimate_fb5_integral(
    kappa, beta
  )

  data.frame(
    Method = c(
      "Kent expansion (100 terms)",
      "Kent expansion (200 terms)",
      "Exact 1D quadrature"
    ),
    Log_Normalizer = c(
      kent_100$log_C,
      kent_200$log_C,
      exact$log_C
    ),
    Normalizer = c(
      kent_100$C,
      kent_200$C,
      exact$C
    )
  ) -> comparison

  # Extract saddlepoint approximations separately
  saddle_values <- saddle$approximations

  list(
    comparison = comparison,
    saddlepoint = saddle_values,
    quadrature_error = exact$absolute_error_scaled,
    exact_log_C = exact$log_C
  )
}



result <- compare_fb5_normalizers(
  kappa = 10,
  beta = 2
)

# ============================================================
# METHOD B: KUME-WOOD SADDLEPOINT APPROXIMATION
# Kume and Wood (2005)
# ============================================================

estimate_fb5_saddle <- function(kappa, beta) {

  if (!is.finite(kappa) || kappa < 0) {
    stop("kappa must be finite and nonnegative.")
  }

  if (!is.finite(beta) || beta < 0) {
    stop("beta must be finite and nonnegative.")
  }

  if (beta > 0 && 2 * beta >= kappa) {
    stop("The Kent FB5 parameter constraint requires 2*beta < kappa.")
  }

  # Fisher parameter in the eigenvector coordinate system
  gam <- c(kappa, 0, 0)

  # Eigenvalues of the Bingham parameter matrix
  lam <- c(0, beta, -beta)

  result <- Directional::fb.saddle(
    gam = gam,
    lam = lam
  )

  list(
    method = "Kume-Wood saddlepoint approximation",
    kappa = kappa,
    beta = beta,
    gam = gam,
    lam = lam,
    approximations = result
  )
}

print(result$comparison)

cat("\nKume-Wood saddlepoint approximations:\n")

print(result$saddlepoint)


uniform_check <- estimate_fb5_integral(
  kappa = 0,
  beta = 0
)

estimate_fb5_saddle( kappa = 0,
                     beta = 0)

print(uniform_check$C)

stopifnot(
  isTRUE(
    all.equal(
      uniform_check$C,
      4 * pi,
      tolerance = 1e-8
    )
  )
)


compare_fb5_normalizers(kappa = 0.01, beta = 0)
compare_fb5_normalizers(kappa = 0.05, beta = 0)
compare_fb5_normalizers(kappa = 0.10, beta = 0)
compare_fb5_normalizers(kappa = 0.50, beta = 0)


C_quad_full <- function(kappa,beta){
  2*pi*estimate_fb5_integral(
    kappa, beta
  )$C
}


estimate_fb5_integral(kappa, beta)


estimate_fb5_kent(kappa = 0.05, beta = 0)$C

C_quad_full(kappa = 0.05, beta = 0)


fb_normalizer_mc <- function(A, b, N = 1e6)
{
  Z <- matrix(rnorm(3*N), ncol = 3)

  X <- Z / sqrt(rowSums(Z^2))

  expo <- rowSums((X %*% A) * X) +
    as.vector(X %*% b)

  4*pi * mean(exp(expo))
}





A0 <- matrix(0,3,3)
b0 <- c(0,0,0)

fb_normalizer_mc(A0,b0)


bi <- kappa_i * mu_i

C0 <- fb_normalizer_mc(Ai, bi)

MQ.th <- function(t)
{
  fb_normalizer_mc(
    Ai + t*M,
    bi + t*d
  ) / C0
}


MQ.mc <- function(t)
{
  mean(exp(t * Qi))
}

MQ.th(0)
MQ.th(0)
MQ.th(0)
MQ.th(0)




t.grid <- seq(-0.2,0.2,length.out=11)

comparison <- data.frame(
  t = t.grid,
  mc = sapply(t.grid, MQ.mc),
  th = sapply(t.grid, MQ.th)
)

comparison$rel.err <-
  (comparison$th - comparison$mc) /
  comparison$mc

comparison

plot(comparison$t,
     comparison$mc,
     pch=19,
     col="red",
     ylim=range(c(comparison$mc,
                  comparison$th)))

lines(comparison$t,
      comparison$th,
      col="blue",
      lwd=3)



h <- 1e-4

K.th <- function(t) log(MQ.th(t))
K.mc <- function(t) log(MQ.mc(t))

K1.th <- (K.th(h)-K.th(-h))/(2*h)
K1.mc <- (K.mc(h)-K.mc(-h))/(2*h)

K2.th <- (K.th(h)-2*K.th(0)+K.th(-h))/h^2
K2.mc <- (K.mc(h)-2*K.mc(0)+K.mc(-h))/h^2

c(
  meanQ = mean(Qi),
  K1.mc = K1.mc,
  K1.th = K1.th
)

c(
  varQ = var(Qi),
  K2.mc = K2.mc,
  K2.th = K2.th
)


C0 <- fb_normalizer_mc(Ai, bi)

Cp <- fb_normalizer_mc(Ai + 1e-4*M,
                       bi + 1e-4*d)

Cm <- fb_normalizer_mc(Ai - 1e-4*M,
                       bi - 1e-4*d)

log(Cp)
log(C0)
log(Cm)
(log(Cp) - log(Cm))/(2e-4)




h <- 1e-4

# derivative wrt A-direction only

DA <- (
  log(fb_normalizer_mc(Ai+h*M, bi))
  -
    log(fb_normalizer_mc(Ai-h*M, bi))
)/(2*h)

# derivative wrt b-direction only

Db <- (
  log(fb_normalizer_mc(Ai, bi+h*d))
  -
    log(fb_normalizer_mc(Ai, bi-h*d))
)/(2*h)

DA
Db
DA + Db


EQquad <- mean(
  rowSums((Xi %*% M)*Xi)
)

EQlin <- mean(
  Xi %*% d
)

EQquad
EQlin
EQquad + EQlin




A0 <- matrix(0,3,3)
b0 <- c(1,0,0)

h <- 1e-4
e1 <- c(1,0,0)

(log(
  fb_normalizer_mc(A0, b0 + h*e1)
) -
    log(
      fb_normalizer_mc(A0, b0 - h*e1)
    ))/(2*h)



N <- 1e6

Z <- matrix(rnorm(3*N), ncol=3)
U <- Z / sqrt(rowSums(Z^2))



fb_normalizer_fixed <- function(A,b,U)
{
  expo <- rowSums((U %*% A)*U) +
    as.vector(U %*% b)

  4*pi*mean(exp(expo))
}


Cp <- fb_normalizer_fixed(
  A0,
  b0 + h*e1,
  U)

Cm <- fb_normalizer_fixed(
  A0,
  b0 - h*e1,
  U)

(log(Cp)-log(Cm))/(2*h)




N <- 1e6

Z <- matrix(rnorm(3*N), ncol=3)
U <- Z / sqrt(rowSums(Z^2))


fb_norm_fixed <- function(A,b,U)
{
  expo <- rowSums((U %*% A) * U) +
    as.vector(U %*% b)

  4*pi * mean(exp(expo))
}


K.th <- function(t)
{
  log(
    fb_norm_fixed(
      Ai + t*M,
      bi + t*d,
      U
    )
  ) -
    log(
      fb_norm_fixed(
        Ai,
        bi,
        U
      )
    )
}

print(K.th)

h <- 1e-4

K1.th <- (K.th(h)-K.th(-h))/(2*h)

K1.th

K2.th <- (K.th(h)-2*K.th(0)+K.th(-h))/h^2

K2.th

mean(Qi)
var(Qi)


for(h in c(1e-2,1e-3,5e-4)){
  K2 <- (K.th(h)-2*K.th(0)+K.th(-h))/h^2
  print(c(h=h,K2=K2))
}


###########saddle point approximation

K <- function(t)
{
  log(
    fb_norm_fixed(
      Ai + t*M,
      bi + t*d,
      U
    )
  ) -
    log(
      fb_norm_fixed(
        Ai,
        bi,
        U
      )
    )
}


K1 <- function(t,h=1e-3)
{
  (K(t+h)-K(t-h))/(2*h)
}

##### robust version #
K1 <- function(t, h = 1e-3) {

  kp <- K(t + h)
  km <- K(t - h)

  if (!is.finite(kp) || !is.finite(km)) {
    return(NA_real_)
  }

  (kp - km) / (2 * h)
}

K2 <- function(t,h=1e-3)
{
  (K(t+h)-2*K(t)+K(t-h))/h^2
}

K1(0)
K2(0)


mean(Qi)
var(Qi)


F.mc <- ecdf(Qi)


s.star <- function(
    q,
    s0 = 0,
    step = 0.25,
    tol = 1e-8,
    max_expand = 50L,
    maxiter = 100L
) {

  f <- function(s) {
    val <- tryCatch(
      K1(s) - q,
      error = function(e) NA_real_
    )

    if (length(val) != 1L || !is.finite(val)) {
      return(NA_real_)
    }

    as.numeric(val)
  }

  f0 <- f(s0)

  if (!is.finite(f0)) return(NA_real_)
  if (abs(f0) < tol) return(s0)

  current_step <- step

  # ------------------------------------
  # Root lies to the LEFT
  # ------------------------------------

  if (f0 > 0) {

    upper <- s0
    lower <- s0 - current_step

    for (i in seq_len(max_expand)) {

      fl <- f(lower)

      if (!is.finite(fl)) return(NA_real_)

      if (fl <= 0) break

      current_step <- current_step * 2
      lower <- s0 - current_step
    }

  } else {

    # ------------------------------------
    # Root lies to the RIGHT
    # ------------------------------------

    lower <- s0
    upper <- s0 + current_step

    for (i in seq_len(max_expand)) {

      fu <- f(upper)

      if (!is.finite(fu)) return(NA_real_)

      if (fu >= 0) break

      current_step <- current_step * 2
      upper <- s0 + current_step
    }
  }

  # ------------------------------------
  # Verify bracket
  # ------------------------------------

  fl <- f(lower)
  fu <- f(upper)

  if (!is.finite(fl) || !is.finite(fu)) {
    return(NA_real_)
  }

  if (fl > 0 || fu < 0) {
    return(NA_real_)
  }

  # ------------------------------------
  # Solve
  # ------------------------------------

  tryCatch(
    uniroot(
      f,
      interval = c(lower, upper),
      f.lower = fl,
      f.upper = fu,
      tol = tol,
      maxiter = maxiter
    )$root,
    error = function(e) NA_real_
  )

  }

# s.star <- function(q)
# {
#   sg <- seq(-5,5,length=2001)
#
#   vals <- sapply(
#     sg,
#     function(s) K1(s)-q
#   )
#
#   idx <- which(
#     vals[-1] * vals[-length(vals)] <= 0
#   )[1]
#
#   if(is.na(idx))
#     return(NA)
#
#   uniroot(
#     function(s) K1(s)-q,
#     c(sg[idx], sg[idx+1])
#   )$root
# }
#
#

LR.cdf <- function(q)
{
  s <- s.star(q)

  w <- sign(s) *
    sqrt(
      2*(s*q - K(s))
    )

  u <- s * sqrt(K2(s))

  pnorm(w) +
    dnorm(w)*(1/w - 1/u)
}


q.grid <- quantile(
  Qi,
  probs = seq(.01,.99,.01)
)


F.mc.vec <- F.mc(q.grid)

F.lr.vec <- sapply(
  q.grid,
  LR.cdf
)

plot(
  F.mc.vec,
  F.lr.vec,
  pch=19
)

abline(0,1,col="red",lwd=2)


err <- F.lr.vec - F.mc.vec

c(
  max_abs = max(abs(err)),
  mean_abs = mean(abs(err)),
  rmse = sqrt(mean(err^2))
)

plot(F.mc.vec,
     err,
     pch=19)

abline(h=0,col=2)


for(h in c(
  5e-3,
  2e-3,
  1e-3,
  5e-4
))
{
  K2.th <- (K.th(h)-2*K.th(0)+K.th(-h))/h^2

  cat(h, K2.th, "\n")
}



#################################

MQ.mc(t) <- mean(exp(t*Qi))
