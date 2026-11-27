
.kent_match_target <- function(
    kent_AB,
    target,
    U,
    method,
    transform,
    metric = c("MaxOmega", "BarOmega"),
    lower = 0.25,
    upper = 10,
    tol = 1e-10,
    warm_start = NULL,
    verbose = FALSE
) {

  metric <- match.arg(metric)

  cache <- new.env(parent = emptyenv())

  n_eval <- 0L

  # Cache complete overlap calculations
  evaluate <- function(c) {

    key <- sprintf("%.15g", c)

    if (exists(key, envir = cache, inherits = FALSE)) {
      return(get(key, envir = cache))
    }

    candidate <- transform(kent_AB, c)

    result <- calculate_kent_overlaps(
      kent_AB = candidate,
      U = U,
      method = method
    )

    n_eval <<- n_eval + 1L

    ans <- list(
      value = result[[metric]],
      overlaps = result,
      kent_AB = candidate,
      scale = c
    )

    assign(key, ans, envir = cache)

    ans
  }

  # Validate interval
  if (
    !is.finite(lower) ||
    !is.finite(upper) ||
    lower <= 0 ||
    upper <= lower
  ) {
    stop("Invalid scaling interval.")
  }

  # ------------------------------------------------
  # 1. Warm-start search
  # ------------------------------------------------

  if (
    is.null(warm_start) ||
    !is.finite(warm_start)
  ) {
    warm_start <- sqrt(lower * upper)
  }

  c0 <- min(max(warm_start, lower), upper)

  f0 <- evaluate(c0)$value - target

  if (abs(f0) <= tol) {

    root <- c0

  } else {

    bracket <- NULL

    step <- max(
      (upper - lower) / 16,
      abs(c0) * 0.1
    )

    # Expand around previous solution
    for (i in seq_len(12)) {

      lo <- max(lower, c0 - step)
      hi <- min(upper, c0 + step)

      flo <- evaluate(lo)$value - target
      fhi <- evaluate(hi)$value - target

      if (flo * f0 <= 0) {

        bracket <- c(lo, c0)
        break

      }

      if (f0 * fhi <= 0) {

        bracket <- c(c0, hi)
        break

      }

      if (lo == lower && hi == upper) {
        break
      }

      step <- step * 2

    }

    # ------------------------------------------------
    # 2. Full interval fallback
    # ------------------------------------------------

    if (is.null(bracket)) {

      flo <- evaluate(lower)$value - target
      fhi <- evaluate(upper)$value - target

      if (flo * fhi > 0) {

        return(list(
          success = FALSE,
          attainable.range = sort(c(
            evaluate(lower)$value,
            evaluate(upper)$value
          )),
          evaluations = n_eval,
          warm_start = c0
        ))

      }

      bracket <- c(lower, upper)

    }

    # ------------------------------------------------
    # 3. Root solving
    # ------------------------------------------------

    objective <- function(c) {
      evaluate(c)$value - target
    }

    root <- tryCatch(
      uniroot(
        objective,
        interval = bracket,
        tol = tol
      )$root,
      error = function(e) NA_real_
    )

    if (!is.finite(root)) {

      return(list(
        success = FALSE,
        evaluations = n_eval
      ))

    }

  }

  # Retrieve cached final result
  final <- evaluate(root)

  list(
    success = TRUE,
    scale = root,
    achieved = final$value,
    overlaps = final$overlaps,
    kent_AB = final$kent_AB,
    evaluations = n_eval,
    warm_start = root
  )

}




KentScaleMaxOmega <- function(

  kent_AB,

  target_maxomega,

  U,

  method = "LR",

  lower = 0.25,

  upper = 10,

  tol = 1e-3,

  warm_start = NULL,

  verbose = FALSE

) {

  # Scale all components
  scale_all <- function(kent_AB, c) {

    lapply(kent_AB, function(comp) {

      list(
        A = c * comp$A,
        b = c * comp$b
      )

    }) |>
      setNames(names(kent_AB))

  }

  fit <- .kent_match_target(

    kent_AB = kent_AB,

    target = target_maxomega,

    U = U,

    method = method,

    transform = scale_all,

    metric = "MaxOmega",

    lower = lower,

    upper = upper,

    tol = tol,

    warm_start = warm_start

  )

  if (!fit$success) {
    return(fit)
  }

  final <- fit$overlaps

  idx <- which.max(final$pairwise$Overlap)

  anchor_pair <- c(
    final$pairwise$Class1[idx],
    final$pairwise$Class2[idx]
  )

  list(

    success = TRUE,

    target = target_maxomega,

    scale = fit$scale,

    achieved_maxomega = final$MaxOmega,

    achieved_baromega = final$BarOmega,

    anchor_pair = anchor_pair,

    kent_AB = fit$kent_AB,

    overlaps = final,

    evaluations = fit$evaluations

  )

}




KentScaleBarOmega <- function(

  kent_AB,

  anchor_pair,

  target_baromega,

  U,

  method = "LR",

  lower = 0.25,

  upper = 10,

  tol = 1e-4,

  warm_start = NULL,

  verbose = FALSE

) {

  # Validate anchor pair
  if (
    length(anchor_pair) != 2 ||
    !all(anchor_pair %in% names(kent_AB))
  ) {
    stop("Invalid anchor_pair.")
  }

  # Scale non-anchor components only
  scale_nonanchor <- function(kent_AB, c) {

    scaled <- kent_AB

    for (cl in names(scaled)) {

      if (cl %in% anchor_pair) next

      scaled[[cl]]$A <- c * scaled[[cl]]$A

      scaled[[cl]]$b <- c * scaled[[cl]]$b

    }

    scaled

  }

  fit <- .kent_match_target(

    kent_AB = kent_AB,

    target = target_baromega,

    U = U,

    method = method,

    transform = scale_nonanchor,

    metric = "BarOmega",

    lower = lower,

    upper = upper,

    tol = tol,

    warm_start = warm_start

  )

  if (!fit$success) {
    return(fit)
  }

  final <- fit$overlaps

  pairwise <- final$pairwise

  # Locate original anchor pair
  anchor_idx <- which(

    (
      pairwise$Class1 == anchor_pair[1] &
        pairwise$Class2 == anchor_pair[2]
    ) |

      (
        pairwise$Class1 == anchor_pair[2] &
          pairwise$Class2 == anchor_pair[1]
      )

  )

  if (length(anchor_idx) != 1) {

    return(list(
      success = FALSE,
      reason = "Anchor pair not uniquely identified",
      evaluations = fit$evaluations
    ))

  }

  max_idx <- which.max(pairwise$Overlap)

  max_pair <- c(
    pairwise$Class1[max_idx],
    pairwise$Class2[max_idx]
  )

  valid <- setequal(anchor_pair, max_pair)

  list(

    success = valid,

    target = target_baromega,

    scale = fit$scale,

    anchor_pair = anchor_pair,

    anchor_overlap =
      pairwise$Overlap[anchor_idx],

    achieved_baromega = final$BarOmega,

    achieved_maxomega = final$MaxOmega,

    overlaps = final,

    kent_AB = fit$kent_AB,

    evaluations = fit$evaluations,

    reason = if (valid) NULL else
      "Original anchor pair is no longer the maximum-overlap pair"

  )

}



KentMixSimK_n <- function(

  K,

  target_baromega,

  target_maxomega,

  U,

  method = "LR",

  max_attempts = 100,

  verbose = TRUE,

  warm_start = TRUE,

  lower = 0.25,

  upper = 10,

  tol_max = 1e-3,

  tol_bar = 1e-4

) {

  # -----------------------------------------------
  # 1. Input validation
  # -----------------------------------------------

  if (K < 2 || K != as.integer(K)) {
    stop("K must be an integer greater than or equal to 2.")
  }

  if (
    !is.finite(target_baromega) ||
    !is.finite(target_maxomega) ||
    target_baromega < 0 ||
    target_maxomega < 0
  ) {
    stop("Overlap targets must be finite and nonnegative.")
  }

  if (max_attempts < 1) {
    stop("max_attempts must be positive.")
  }

  min_baromega <-
    target_maxomega / choose(K, 2)

  # Necessary theoretical feasibility condition
  if (target_baromega < min_baromega) {

    stop(
      paste0(
        "Infeasible targets. For K = ", K,
        ", minimum BarOmega is ",
        round(min_baromega, 6),
        " for the specified MaxOmega."
      )
    )

  }

  # -----------------------------------------------
  # 2. Warm-start memory
  # -----------------------------------------------

  warm_max <- NULL
  warm_bar <- NULL

  if (!warm_start) {

    warm_max <- sqrt(lower * upper)
    warm_bar <- sqrt(lower * upper)

  }

  # -----------------------------------------------
  # 3. Performance tracking
  # -----------------------------------------------

  total_evaluations <- 0L

  stage1_failures <- 0L
  stage2_failures <- 0L

  best_error <- Inf
  best_attempt <- NA_integer_

  # -----------------------------------------------
  # 4. Main optimization loop
  # -----------------------------------------------

  for (attempt in seq_len(max_attempts)) {

    if (verbose) {

      cat(
        "\nAttempt:", attempt,
        "of", max_attempts, "\n"
      )

    }

    # ---------------------------------------------
    # Generate initial Kent mixture
    # ---------------------------------------------

    mix <- KentMixSimInit(K = K)

    kent_AB <- setNames(

      lapply(seq_along(mix$A), function(i) {

        list(
          A = mix$A[[i]],
          b = mix$b[[i]]
        )

      }),

      paste0("C", seq_along(mix$A))

    )

    # ---------------------------------------------
    # Stage 1: Match MaxOmega
    # ---------------------------------------------

    stage1 <- KentScaleMaxOmega(

      kent_AB = kent_AB,

      target_maxomega = target_maxomega,

      U = U,

      method = method,

      lower = lower,

      upper = upper,

      tol = tol_max,

      warm_start = warm_max,

      verbose = FALSE

    )

    total_evaluations <-
      total_evaluations +
      (stage1$evaluations %||% 0L)

    if (!stage1$success) {

      stage1_failures <- stage1_failures + 1L

      next

    }

    # Update warm-start memory
    warm_max <- stage1$scale

    # ---------------------------------------------
    # Stage 2: Match BarOmega
    # ---------------------------------------------

    stage2 <- KentScaleBarOmega(

      kent_AB = stage1$kent_AB,

      anchor_pair = stage1$anchor_pair,

      target_baromega = target_baromega,

      U = U,

      method = method,

      lower = lower,

      upper = upper,

      tol = tol_bar,

      warm_start = warm_bar,

      verbose = FALSE

    )

    total_evaluations <-
      total_evaluations +
      (stage2$evaluations %||% 0L)

    if (!stage2$success) {

      stage2_failures <- stage2_failures + 1L

      # A scale from an anchor-invalid solution can
      # still provide a useful numerical starting point.
      if (
        !is.null(stage2$scale) &&
        is.finite(stage2$scale)
      ) {
        warm_bar <- stage2$scale
      }

      next

    }

    warm_bar <- stage2$scale

    # ---------------------------------------------
    # Successful realization
    # ---------------------------------------------

    error <- abs(
      stage2$achieved_baromega - target_baromega
    ) +
      abs(
        stage2$achieved_maxomega - target_maxomega
      )

    if (error < best_error) {

      best_error <- error
      best_attempt <- attempt

    }

    if (verbose) {

      cat("\nACCEPTED on attempt:", attempt, "\n")

      cat(
        "Target BarOmega:",
        target_baromega,
        "\n"
      )

      cat(
        "Achieved BarOmega:",
        stage2$achieved_baromega,
        "\n"
      )

      cat(
        "Target MaxOmega:",
        target_maxomega,
        "\n"
      )

      cat(
        "Achieved MaxOmega:",
        stage2$achieved_maxomega,
        "\n"
      )

      cat(
        "Total overlap evaluations:",
        total_evaluations,
        "\n"
      )

    }

    return(list(

      success = TRUE,

      attempt = attempt,

      K = K,

      target_baromega = target_baromega,

      target_maxomega = target_maxomega,

      achieved_baromega =
        stage2$achieved_baromega,

      achieved_maxomega =
        stage2$achieved_maxomega,

      anchor_pair = stage2$anchor_pair,

      overlaps = stage2$overlaps,

      kent_AB = stage2$kent_AB,

      stage1 = stage1,

      stage2 = stage2,

      diagnostics = list(

        total_evaluations = total_evaluations,

        stage1_failures = stage1_failures,

        stage2_failures = stage2_failures,

        best_attempt = best_attempt,

        final_warm_max = warm_max,

        final_warm_bar = warm_bar

      )

    ))

  }

  # -----------------------------------------------
  # No successful realization
  # -----------------------------------------------

  list(

    success = FALSE,

    K = K,

    target_baromega = target_baromega,

    target_maxomega = target_maxomega,

    attempts = max_attempts,

    diagnostics = list(

      total_evaluations = total_evaluations,

      stage1_failures = stage1_failures,

      stage2_failures = stage2_failures,

      final_warm_max = warm_max,

      final_warm_bar = warm_bar

    )

  )

}



`%||%` <- function(x, y) {
  if (is.null(x)) y else x
}



SimKentMixture <- function(

  kent_AB,

  n_per_cluster = 100

){

  ################################################
  # Number of clusters
  ################################################

  K <- length(kent_AB)

  ################################################
  # Simulate each component
  ################################################

  X_list <- vector(
    "list",
    K
  )

  y <- vector(
    "list",
    K
  )

  for(k in seq_len(K)){

    A <- kent_AB[[k]]$A

    b <- kent_AB[[k]]$b

    ################################################
    # Recover kappa and mu
    ################################################

    kappa <- sqrt(
      sum(
        b^2
      )
    )

    mu <- b / kappa

    ################################################
    # Generate observations
    ################################################

    X_list[[k]] <- rfb(

      n_per_cluster,

      kappa,

      mu,

      A

    )

    y[[k]] <- rep(
      k,
      n_per_cluster
    )

  }

  ################################################
  # Combine
  ################################################

  X <- do.call(
    rbind,
    X_list
  )

  class <- factor(
    unlist(y)
  )

  ################################################
  # Return
  ################################################

  list(

    X = X,

    class = class

  )

}


run_table3_experiment <- function(

  K,

  target_baromega,

  target_maxomega,

  B = 25,

  n_per_cluster = 100,

  U,

  seed = 123,

  output_file = "kent_table3_results.csv"

){

  set.seed(seed)

  ################################################
  # Storage
  ################################################

  all_runs <- vector(
    "list",
    B
  )

  ################################################
  # Replications
  ################################################

  for(b in seq_len(B)){

    cat(
      "\nReplication:",
      b,
      "of",
      B,
      "\n"
    )

    ################################################
    # Generate calibrated mixture
    ################################################

    sim <- KentMixSimK_n(

      K = K,

      target_baromega =
        target_baromega,

      target_maxomega =
        target_maxomega,

      U = U

    )

    if(!sim$success){

      next

    }

    ################################################
    # Simulate observations
    ################################################

    dat <- SimKentMixture(

      kent_AB =
        sim$kent_AB,

      n_per_cluster =
        n_per_cluster

    )

    X <- dat$X

    y <- factor(
      dat$class
    )

    ################################################
    # QDA
    ################################################

    qda <- fit_qda_cv(

      X = X,

      y = y

    )

    ################################################
    # Spectral
    ################################################

    spectral <- fit_spectral_sphere(

      X = X,

      y = y

    )

    ################################################
    # Spherical K-Means
    ################################################

    sk <- fit_spherical_kmeans(

      X = X,

      y = y

    )

    ################################################
    # Store replication
    ################################################

    all_runs[[b]] <- data.frame(

      Replication = b,

      K = K,

      TargetBarOmega =
        target_baromega,

      TargetMaxOmega =
        target_maxomega,

      AchievedBarOmega =
        sim$achieved_baromega,

      AchievedMaxOmega =
        sim$achieved_maxomega,

      tau_Q =
        qda$error_rate,

      R_Q =
        qda$ARI,

      tau_S =
        spectral$error_rate,

      R_S =
        spectral$ARI,

      tau_SK =
        sk$error_rate,

      R_SK =
        sk$ARI

    )

  }

  ################################################
  # Combine
  ################################################

  results <- do.call(
    rbind,
    all_runs
  )

  ################################################
  # Summary table
  ################################################

  summary <- data.frame(

    K = K,

    TargetBarOmega =
      target_baromega,

    TargetMaxOmega =
      target_maxomega,

    AchievedBarOmega =
      median(
        results$AchievedBarOmega
      ),

    AchievedMaxOmega =
      median(
        results$AchievedMaxOmega
      ),

    RQ_Median =
      median(
        results$R_Q
      ),

    RQ_IQR =
      IQR(
        results$R_Q
      ),

    RS_Median =
      median(
        results$R_S
      ),

    RS_IQR =
      IQR(
        results$R_S
      ),

    RSK_Median =
      median(
        results$R_SK
      ),

    RSK_IQR =
      IQR(
        results$R_SK
      ),

    tauQ_Median =
      median(
        results$tau_Q
      ),

    tauQ_IQR =
      IQR(
        results$tau_Q
      ),

    tauS_Median =
      median(
        results$tau_S
      ),

    tauS_IQR =
      IQR(
        results$tau_S
      ),

    tauSK_Median =
      median(
        results$tau_SK
      ),

    tauSK_IQR =
      IQR(
        results$tau_SK
      )

  )

  ################################################
  # Append without overwriting
  ################################################

  if(file.exists(output_file)){

    old <- read.csv(
      output_file
    )

    old <- old[!(

      old$K ==
        K &

        abs(
          old$TargetBarOmega -
            target_baromega
        ) < 1e-10 &

        abs(
          old$TargetMaxOmega -
            target_maxomega
        ) < 1e-10

    ), ]

    summary_all <- rbind(
      old,
      summary
    )

  } else {

    summary_all <- summary

  }

  write.csv(

    summary_all,

    output_file,

    row.names = FALSE

  )

  ################################################
  # Return
  ################################################

  list(

    summary = summary,

    replications =
      results

  )

}


run_table3_experiment(

  K = 5,

  target_baromega = 0.05,

  target_maxomega = 0.15,

  B = 3,

  U = U

)


set.seed(123)

sim <- KentMixSimK_n(

  K = 5,

  target_baromega = 0.05,

  target_maxomega = 0.15,

  U = U,

  method = "LR",

  max_attempts = 100,

  warm_start = TRUE,

  verbose = TRUE

)


sim




