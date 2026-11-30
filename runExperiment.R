run_table3_experiment <- function(
    K,
    target_baromega,
    target_maxomega,
    B = 25,
    n_per_cluster = 100,
    U,
    overlap_fn = calculate_kent_overlaps,
    seed = 123,
    output_file = "kent_table3_corrected_results_test.csv",
    method = "LR",
    max_adapt_iter = 6,
    s1_lower = 0.25,
    s1_upper = 10.0,
    s1_tol = 1e-3,
    s2_lower = 0.05,
    s2_upper = 1.0,
    s2_tol = 1e-4,
    grid_size = 5,
    init_kappa_range = NULL,
    init_center_pull = NULL,
    min_kappa_range = c(2.0, 8.0),
    max_kappa_range = c(50.0, 140.0),
    max_center_pull = 0.85,
    beta_ratio_max = 0.25,
    e_max = 0.75,
    wishart_df = 4,
    verbose = TRUE
) {
  set.seed(seed)

  ################################################
  # Regime-aware defaults across K & overlaps
  ################################################
  high_regime <- (target_maxomega >= 0.12) || (target_baromega >= 0.08)
  k_scale <- sqrt(5.0 / max(K, 1))

  if (is.null(init_kappa_range)) {
    base_rng <- if (high_regime) c(4.0, 16.0) else c(10.0, 40.0)
    init_kappa_range <- pmax(min_kappa_range, pmin(max_kappa_range, base_rng * k_scale))
  }

  if (is.null(init_center_pull)) {
    base_pull <- if (target_baromega >= 0.12) {
      0.55
    } else if (high_regime) {
      0.30
    } else {
      0.05
    }
    init_center_pull <- min(max_center_pull, max(0.0, base_pull))
  }

  extract_bar_interval <- function(reason_str) {
    if (!is.character(reason_str) || length(reason_str) == 0 ||
        is.na(reason_str[1]) || !nzchar(reason_str[1])) {
      return(c(NA_real_, NA_real_))
    }
    txt <- reason_str[1]
    m <- regmatches(
      txt,
      regexec(
        "\\[\\s*([-+]?[0-9]*\\.?[0-9]+(?:[eE][-+]?[0-9]+)?)\\s*,\\s*([-+]?[0-9]*\\.?[0-9]+(?:[eE][-+]?[0-9]+)?)\\s*\\]",
        txt
      )
    )[[1]]
    if (length(m) >= 3) {
      vals <- suppressWarnings(as.numeric(c(m[2], m[3])))
      if (all(is.finite(vals))) {
        return(vals)
      }
    }
    c(NA_real_, NA_real_)
  }

  calibrate_mixture <- function() {
    kappa_rng <- init_kappa_range
    pull <- init_center_pull

    for (iter in seq_len(max_adapt_iter)) {
      mix <- KentMixSimInit_cpp(
        K = K,
        kappa_range = kappa_rng,
        beta_ratio_max = beta_ratio_max,
        e_max = e_max,
        wishart_df = wishart_df,
        center_pull = pull
      )
      kent_AB <- build_kent_AB_cpp(mix, prefix = "C")

      # s1 <- KentScaleMaxOmega_cpp(
      #   kent_AB = kent_AB,
      #   target_maxomega = target_maxomega,
      #   U = U,
      #   overlap_fn = overlap_fn,
      #   method = method,
      #   lower = s1_lower,
      #   upper = s1_upper,
      #   tol = s1_tol,
      #   verbose = verbose
      # )

      s1 <- tryCatch(

        KentScaleMaxOmega_cpp(
          kent_AB = kent_AB,
          target_maxomega = target_maxomega,
          U = U,
          overlap_fn = overlap_fn,
          method = method,
          lower = s1_lower,
          upper = s1_upper,
          tol = s1_tol,
          verbose = verbose
        ),

        error = function(e) {

          list(
            success = FALSE,
            reason = paste(
              "Stage 1 exception:",
              conditionMessage(e)
            )
          )

        }

      )

      if (!isTRUE(s1$success)) {
        om_lo <- if (!is.null(s1$`omega.lower`)) {
          suppressWarnings(as.numeric(s1$`omega.lower`[1]))
        } else {
          NA_real_
        }
        if (is.finite(om_lo) && om_lo > target_maxomega) {
          kappa_rng <- pmin(max_kappa_range, kappa_rng * 1.40)
          pull <- max(0.0, pull - 0.10)
        } else {
          kappa_rng <- pmax(min_kappa_range, kappa_rng * 0.80)
          pull <- min(max_center_pull, pull + 0.08)
        }
        next
      }

      # s2 <- KentScaleBarOmega_cpp(
      #   kent_AB = s1$kent_AB,
      #   anchor_pair = s1$anchor_pair,
      #   target_baromega = target_baromega,
      #   U = U,
      #   overlap_fn = overlap_fn,
      #   method = method,
      #   lower = s2_lower,
      #   upper = s2_upper,
      #   tol = s2_tol,
      #   grid_size = grid_size,
      #   verbose = verbose
      # )

      s2 <- tryCatch(

        KentScaleBarOmega_cpp(
          kent_AB = s1$kent_AB,
          anchor_pair = s1$anchor_pair,
          target_baromega = target_baromega,
          U = U,
          overlap_fn = overlap_fn,
          method = method,
          lower = s2_lower,
          upper = s2_upper,
          tol = s2_tol,
          grid_size = grid_size,
          verbose = verbose
        ),

        error = function(e) {

          cat(
            "\nCAUGHT ERROR:\n",
            conditionMessage(e),
            "\n"
          )

          list(
            success = FALSE,
            reason = conditionMessage(e)
          )

        }

      )

      if (isTRUE(s2$success)) {
        return(list(
          success = TRUE,
          kent_AB = s2$kent_AB,
          achieved_baromega = s2$achieved_baromega,
          achieved_maxomega = s2$achieved_maxomega,
          adapt_iter = iter,
          kappa_range = kappa_rng,
          center_pull = pull
        ))
      }

      msg2 <- if (!is.null(s2$reason)) s2$reason else ""
      bounds <- extract_bar_interval(msg2)
      b_min <- min(bounds, na.rm = TRUE)
      b_max <- max(bounds, na.rm = TRUE)


      if (verbose) {
        cat("[ADAPT] Stage 2 fell short: ", msg2, "\n", sep = "")
      }

      if (is.finite(b_min) && b_min > target_baromega) {
        kappa_rng <- pmin(max_kappa_range, kappa_rng * 1.25)
        pull <- max(0.0, pull - 0.05)
      } else if (is.finite(b_max) && b_max < target_baromega) {
        shortfall <- if (target_baromega > 0) max(0, (target_baromega - b_max) / target_baromega) else 0
        k_mult <- if (shortfall > 0.40) 0.75 else 0.85
        p_step <- if (shortfall > 0.40) 0.12 else 0.08
        kappa_rng <- pmax(min_kappa_range, kappa_rng * k_mult)
        pull <- min(max_center_pull, pull + p_step)
      } else {
        kappa_rng <- pmin(max_kappa_range, kappa_rng * 1.125)
      }

      if (verbose) {
        cat("[ADAPT] Using: ", kappa_rng, "\n", sep = "")
        cat("[ADAPT] Using: ", pull, "\n", sep = "")

      }
    }

    list(
      success = FALSE,
      reason = "Reached max_adapt_iter without bracketing target_baromega."
    )
  }

  ################################################
  # Storage
  ################################################
  all_runs <- vector("list", B)

  ################################################
  # Replications
  ################################################
  for (b in seq_len(B)) {
    cat("\nReplication:", b, "of", B, "\n")
    flush.console()

    sim <- calibrate_mixture()

    if (!isTRUE(sim$success)) {
      cat("  -> Skipped replication", b, "(calibration unsuccessful)\n")
      next
    }

    ################################################
    # Simulate observations
    ################################################
    dat <- SimKentMixture(
      kent_AB = sim$kent_AB,
      n_per_cluster = n_per_cluster
    )

    X <- dat$X
    y <- factor(dat$class)

    ################################################
    # Classifiers / clustering methods
    ################################################
    qda <- fit_qda_cv(X = X, y = y)
    spectral <- fit_spectral_sphere(X = X, y = y)
    sk <- fit_spherical_kmeans(X = X, y = y)

    ################################################
    # Store replication
    ################################################
    all_runs[[b]] <- data.frame(
      Replication = b,
      K = K,
      TargetBarOmega = target_baromega,
      TargetMaxOmega = target_maxomega,
      AchievedBarOmega = sim$achieved_baromega,
      AchievedMaxOmega = sim$achieved_maxomega,
      AdaptIter = sim$adapt_iter,
      CenterPull = sim$center_pull,
      tau_Q = qda$error_rate,
      R_Q = qda$ARI,
      tau_S = spectral$error_rate,
      R_S = spectral$ARI,
      tau_SK = sk$error_rate,
      R_SK = sk$ARI,
      stringsAsFactors = FALSE
    )
  }

  ################################################
  # Combine & summarize
  ################################################
  non_null <- all_runs[!vapply(all_runs, is.null, logical(1))]
  results <- if (length(non_null) > 0) do.call(rbind, non_null) else NULL

  med_or_na <- function(x) if (is.null(x) || length(x) == 0) NA_real_ else median(x, na.rm = TRUE)
  iqr_or_na <- function(x) if (is.null(x) || length(x) == 0) NA_real_ else IQR(x, na.rm = TRUE)

  summary <- data.frame(
    K = K,
    TargetBarOmega = target_baromega,
    TargetMaxOmega = target_maxomega,
    N_Success = length(non_null),
    B_Total = B,
    AchievedBarOmega = med_or_na(results$AchievedBarOmega),
    AchievedMaxOmega = med_or_na(results$AchievedMaxOmega),
    RQ_Median = med_or_na(results$R_Q),
    RQ_IQR = iqr_or_na(results$R_Q),
    RS_Median = med_or_na(results$R_S),
    RS_IQR = iqr_or_na(results$R_S),
    RSK_Median = med_or_na(results$R_SK),
    RSK_IQR = iqr_or_na(results$R_SK),
    tauQ_Median = med_or_na(results$tau_Q),
    tauQ_IQR = iqr_or_na(results$tau_Q),
    tauS_Median = med_or_na(results$tau_S),
    tauS_IQR = iqr_or_na(results$tau_S),
    tauSK_Median = med_or_na(results$tau_SK),
    tauSK_IQR = iqr_or_na(results$tau_SK),
    stringsAsFactors = FALSE
  )

  ################################################
  # Append without overwriting
  ################################################
  if (file.exists(output_file)) {
    old <- read.csv(output_file, stringsAsFactors = FALSE)
    old <- old[!(
      old$K == K &
        abs(old$TargetBarOmega - target_baromega) < 1e-10 &
        abs(old$TargetMaxOmega - target_maxomega) < 1e-10
    ), , drop = FALSE]
    summary_all <- rbind(old, summary)
  } else {
    summary_all <- summary
  }

  write.csv(summary_all, output_file, row.names = FALSE)

  list(
    summary = summary,
    replications = results
  )
}


run_table3_experiment_updated <- function(
    K,
    target_baromega,
    target_maxomega,
    B = 5,
    n_per_cluster = 100,
    U,
    overlap_fn = calculate_kent_overlaps,
    seed = 123,
    output_file = "kent_table3_corrected_results_test.csv",
    method = "LR",
    max_adapt_iter = 6,
    s1_lower = 0.25,
    s1_upper = 10.0,
    s1_tol = 1e-3,
    s2_lower = 0.02,
    s2_upper = 1.0,
    s2_tol = 1e-4,
    grid_size = 5,
    init_kappa_range = NULL,
    init_center_pull = NULL,
    min_kappa_range = c(2.0, 8.0),
    max_kappa_range = c(60.0, 150.0),
    max_center_pull = 0.85,
    beta_ratio_max = 0.25,
    e_max = 0.90,
    wishart_df = 4,
    verbose = TRUE
) {
  set.seed(seed)

  ################################################
  # Target-ratio initializations across K & overlaps
  ################################################
  rho <- target_baromega / max(target_maxomega, 1e-4)
  k_factor <- sqrt(5.0 / max(K, 2))

  if (is.null(init_kappa_range)) {
    base_rng <- if (rho >= 0.80) {
      c(3.0, 12.0)
    } else if (rho >= 0.35) {
      c(5.0, 20.0)
    } else {
      c(12.0, 45.0)
    }
    init_kappa_range <- pmax(min_kappa_range, pmin(max_kappa_range, base_rng * k_factor))
  }

  if (is.null(init_center_pull)) {
    base_pull <- if (rho >= 0.80) {
      0.55
    } else if (rho >= 0.35) {
      0.30
    } else {
      0.05
    }
    init_center_pull <- min(max_center_pull, max(0.0, base_pull))
  }

  extract_bar_interval <- function(reason_str) {
    if (!is.character(reason_str) || length(reason_str) == 0 ||
        is.na(reason_str[1]) || !nzchar(reason_str[1])) {
      return(c(NA_real_, NA_real_))
    }
    txt <- reason_str[1]
    m <- regmatches(
      txt,
      regexec(
        "\\[\\s*([-+]?[0-9]*\\.?[0-9]+(?:[eE][-+]?[0-9]+)?)\\s*,\\s*([-+]?[0-9]*\\.?[0-9]+(?:[eE][-+]?[0-9]+)?)\\s*\\]",
        txt
      )
    )[[1]]
    if (length(m) >= 3) {
      vals <- suppressWarnings(as.numeric(c(m[2], m[3])))
      if (all(is.finite(vals))) {
        return(vals)
      }
    }
    c(NA_real_, NA_real_)
  }

  update_init_from_data <- function(kappa_rng, pull, b_min, b_max) {
    has_min <- is.finite(b_min)
    has_max <- is.finite(b_max)

    if (has_min && b_min > target_baromega) {
      ratio <- max(b_min / max(target_baromega, 1e-6), 1.05)
      scale_up <- min(1.6, sqrt(ratio))
      kappa_rng <- pmin(max_kappa_range, pmax(min_kappa_range, kappa_rng * scale_up))
      pull <- max(0.0, pull - min(0.15, 0.25 * (ratio - 1.0)))
    } else if (has_max && b_max < target_baromega) {
      ratio <- max(target_baromega / max(b_max, 1e-6), 1.05)
      scale_dn <- max(0.65, 1.0 / (sqrt(ratio) * k_factor))
      kappa_rng <- pmax(min_kappa_range, pmin(max_kappa_range, kappa_rng * scale_dn))
      pull_gain <- min(0.18, 0.20 * log1p(ratio - 1.0))
      pull <- min(max_center_pull, pull + pull_gain)
    } else {
      mid_target <- c(6.0, 24.0)
      kappa_rng <- pmax(min_kappa_range, pmin(max_kappa_range, 0.75 * kappa_rng + 0.25 * mid_target))
      pull <- max(0.0, min(max_center_pull, pull * 0.9))
    }

    list(kappa_range = kappa_rng, center_pull = pull)
  }

  calibrate_mixture <- function() {
    kappa_rng <- init_kappa_range
    pull <- init_center_pull

    for (iter in seq_len(max_adapt_iter)) {
      mix <- KentMixSimInit_cpp(
        K = K,
        kappa_range = kappa_rng,
        beta_ratio_max = beta_ratio_max,
        e_max = e_max,
        wishart_df = wishart_df,
        center_pull = pull
      )
      kent_AB <- build_kent_AB_cpp(mix, prefix = "C")

      s1 <- tryCatch(

        KentScaleMaxOmega_cpp(
          kent_AB = kent_AB,
          target_maxomega = target_maxomega,
          U = U,
          overlap_fn = overlap_fn,
          method = method,
          lower = s1_lower,
          upper = s1_upper,
          tol = s1_tol,
          verbose = verbose
        ),

        error = function(e) {

          list(
            success = FALSE,
            reason = paste(
              "Stage 1 exception:",
              conditionMessage(e)
            )
          )

        }

      )

      if (!isTRUE(s1$success)) {


        om_lo <- if (!is.null(s1$`omega.lower`)) {
          suppressWarnings(as.numeric(s1$`omega.lower`[1]))
        } else {
          NA_real_
        }
        if (is.finite(om_lo) && om_lo > target_maxomega) {
          kappa_rng <- pmin(max_kappa_range, kappa_rng * 1.35)
          pull <- max(0.0, pull - 0.10)
        } else {
          kappa_rng <- pmax(min_kappa_range, kappa_rng * 0.80)
          pull <- min(max_center_pull, pull + 0.08)
        }
        next
      }

      cat(
        "[S1 UPDATE AFTER]",
        "kappa=[", kappa_rng[1], ",", kappa_rng[2], "]",
        " pull=", pull,
        "\n"
      )


      if (verbose){
        cat(
          "\n[S1 FAIL]",
          "target=", target_maxomega,
          " omega.lower=", om_lo,
          "\n"
        )

        cat(
          "[S1 UPDATE BEFORE]",
          "kappa=[", kappa_rng[1], ",", kappa_rng[2], "]",
          " pull=", pull,
          "\n"
        )
      }

      s2 <- tryCatch(

        KentScaleBarOmega_cpp(
          kent_AB = s1$kent_AB,
          anchor_pair = s1$anchor_pair,
          target_baromega = target_baromega,
          U = U,
          overlap_fn = overlap_fn,
          method = method,
          lower = s2_lower,
          upper = s2_upper,
          tol = s2_tol,
          grid_size = grid_size,
          verbose = verbose
        ),

        error = function(e) {

          cat(
            "\nCAUGHT ERROR:\n",
            conditionMessage(e),
            "\n"
          )

          list(
            success = FALSE,
            reason = conditionMessage(e)
          )

        }

      )

      if (isTRUE(s2$success)) {
        return(list(
          success = TRUE,
          kent_AB = s2$kent_AB,
          achieved_baromega = s2$achieved_baromega,
          achieved_maxomega = s2$achieved_maxomega,
          adapt_iter = iter,
          kappa_range = kappa_rng,
          center_pull = pull
        ))
      }

      msg2 <- if (!is.null(s2$reason)) s2$reason else ""
      bounds <- extract_bar_interval(msg2)
      b_min <- min(bounds, na.rm = TRUE)
      b_max <- max(bounds, na.rm = TRUE)

      updated <- update_init_from_data(kappa_rng, pull, b_min, b_max)
      kappa_rng <- updated$kappa_range
      pull <- updated$center_pull
    }




    if (verbose) {

      cat(
        "\nTARGET     :", target_baromega,
        "\nINTERVAL   : [", round(b_min,6), ", ", round(b_max,6), "]",
        "\nKAPPA      : [", round(kappa_rng[1],2), ", ", round(kappa_rng[2],2), "]",
        "\nPULL       :", round(pull,4),
        "\n"
      )

    }

    list(
      success = FALSE,
      reason = "Reached max_adapt_iter without bracketing target_baromega."
    )
  }

  ################################################
  # Storage
  ################################################
  all_runs <- vector("list", B)

  ################################################
  # Replications
  ################################################
  for (b in seq_len(B)) {
    cat("\nReplication:", b, "of", B, "\n")
    flush.console()

    sim <- calibrate_mixture()

    if (!isTRUE(sim$success)) {
      cat("  -> Skipped replication", b, "(calibration unsuccessful)\n")
      next
    }

    ################################################
    # Simulate observations
    ################################################
    dat <- SimKentMixture(
      kent_AB = sim$kent_AB,
      n_per_cluster = n_per_cluster
    )

    X <- dat$X
    y <- factor(dat$class)

    ################################################
    # Classifiers / clustering methods
    ################################################
    qda <- fit_qda_cv(X = X, y = y)
    spectral <- fit_spectral_sphere(X = X, y = y)
    sk <- fit_spherical_kmeans(X = X, y = y)

    ################################################
    # Store replication
    ################################################
    all_runs[[b]] <- data.frame(
      Replication = b,
      K = K,
      TargetBarOmega = target_baromega,
      TargetMaxOmega = target_maxomega,
      AchievedBarOmega = sim$achieved_baromega,
      AchievedMaxOmega = sim$achieved_maxomega,
      AdaptIter = sim$adapt_iter,
      CenterPull = sim$center_pull,
      tau_Q = qda$error_rate,
      R_Q = qda$ARI,
      tau_S = spectral$error_rate,
      R_S = spectral$ARI,
      tau_SK = sk$error_rate,
      R_SK = sk$ARI,
      stringsAsFactors = FALSE
    )
  }

  ################################################
  # Combine & summarize
  ################################################
  non_null <- all_runs[!vapply(all_runs, is.null, logical(1))]
  results <- if (length(non_null) > 0) do.call(rbind, non_null) else NULL

  med_or_na <- function(x) if (is.null(x) || length(x) == 0) NA_real_ else median(x, na.rm = TRUE)
  iqr_or_na <- function(x) if (is.null(x) || length(x) == 0) NA_real_ else IQR(x, na.rm = TRUE)

  summary <- data.frame(
    K = K,
    TargetBarOmega = target_baromega,
    TargetMaxOmega = target_maxomega,
    N_Success = length(non_null),
    B_Total = B,
    AchievedBarOmega = med_or_na(results$AchievedBarOmega),
    AchievedMaxOmega = med_or_na(results$AchievedMaxOmega),
    RQ_Median = med_or_na(results$R_Q),
    RQ_IQR = iqr_or_na(results$R_Q),
    RS_Median = med_or_na(results$R_S),
    RS_IQR = iqr_or_na(results$R_S),
    RSK_Median = med_or_na(results$R_SK),
    RSK_IQR = iqr_or_na(results$R_SK),
    tauQ_Median = med_or_na(results$tau_Q),
    tauQ_IQR = iqr_or_na(results$tau_Q),
    tauS_Median = med_or_na(results$tau_S),
    tauS_IQR = iqr_or_na(results$tau_S),
    tauSK_Median = med_or_na(results$tau_SK),
    tauSK_IQR = iqr_or_na(results$tau_SK),
    stringsAsFactors = FALSE
  )

  ################################################
  # Append without overwriting
  ################################################
  if (file.exists(output_file)) {
    old <- read.csv(output_file, stringsAsFactors = FALSE)
    old <- old[!(
      old$K == K &
        abs(old$TargetBarOmega - target_baromega) < 1e-10 &
        abs(old$TargetMaxOmega - target_maxomega) < 1e-10
    ), , drop = FALSE]
    summary_all <- rbind(old, summary)
  } else {
    summary_all <- summary
  }

  write.csv(summary_all, output_file, row.names = FALSE)

  list(
    summary = summary,
    replications = results
  )
}


library(Directional)
library(kernlab)

grid_cases <- expand.grid(
  K = c(3),
  pair = list(
    c(max = 0.10, bar = 0.02)
    # c(max = 0.15, bar = 0.10),
    # c(max = 0.15, bar = 0.15)
  ),
  stringsAsFactors = FALSE
)

for (idx in seq_len(nrow(grid_cases))) {
  p <- grid_cases$pair[[idx]]
  run_table3_experiment_updated(
    K = grid_cases$K[idx],
    target_maxomega = p[["max"]],
    target_baromega = p[["bar"]],
    B = 1,
    n_per_cluster = 100,
    U = U,
    seed = 100 + idx,
    output_file = "kent_table3_corrected_results_test.csv"
  )
}



#####################################################################

run_table3_experiment_updated_2 <- function(
    K,
    target_baromega,
    target_maxomega,
    B = 10,
    n_per_cluster = 100,
    U,
    overlap_fn = calculate_kent_overlaps,
    seed = 123,
    output_file = "kent_table3_corrected_results_test.csv",
    method = "LR",
    max_adapt_iter = 10,
    s1_lower = 0.25,
    s1_upper = 10.0,
    s1_tol = 1e-3,
    s2_lower = 0.02,
    s2_upper = 1.0,
    s2_tol = 1e-4,
    grid_size = 25,
    init_kappa_range = NULL,
    init_center_pull = NULL,
    min_kappa_range = c(2.0, 8.0),
    max_kappa_range = c(80.0, 200.0),
    max_center_pull = 0.85,
    beta_ratio_max = 0.25,
    e_max = 0.75,
    wishart_df = 4,
    verbose = TRUE
) {
  set.seed(seed)

  ################################################
  # Conservative starting values so BarOmega does
  # not immediately overshoot target_baromega
  ################################################
  rho <- target_baromega / max(target_maxomega, 1e-4)
  k_factor <- sqrt(5.0 / max(K, 2))

  if (is.null(init_kappa_range)) {
    base_rng <- if (rho >= 0.80) {
      c(8.0, 30.0)
    } else if (rho >= 0.35) {
      c(12.0, 45.0)
    } else {
      c(18.0, 65.0)
    }
    init_kappa_range <- pmax(min_kappa_range, pmin(max_kappa_range, base_rng * k_factor))
  }

  if (is.null(init_center_pull)) {
    base_pull <- if (rho >= 0.80) {
      0.20
    } else if (rho >= 0.35) {
      0.10
    } else {
      0.0
    }
    init_center_pull <- min(max_center_pull, max(0.0, base_pull))
  }

  extract_bar_interval <- function(reason_str) {
    if (!is.character(reason_str) || length(reason_str) == 0 ||
        is.na(reason_str[1]) || !nzchar(reason_str[1])) {
      return(c(NA_real_, NA_real_))
    }
    txt <- reason_str[1]
    m <- regmatches(
      txt,
      regexec(
        "\\[\\s*([-+]?[0-9]*\\.?[0-9]+(?:[eE][-+]?[0-9]+)?)\\s*,\\s*([-+]?[0-9]*\\.?[0-9]+(?:[eE][-+]?[0-9]+)?)\\s*\\]",
        txt
      )
    )[[1]]
    if (length(m) >= 3) {
      vals <- suppressWarnings(as.numeric(c(m[2], m[3])))
      if (all(is.finite(vals))) {
        return(vals)
      }
    }
    c(NA_real_, NA_real_)
  }

  update_init_from_data <- function(kappa_rng, pull, b_min, b_max) {
    has_min <- is.finite(b_min)
    has_max <- is.finite(b_max)

    if (has_min && b_min > target_baromega) {
      # Stage 2 floor already exceeds target -> tighten clusters & disperse centers
      ratio <- max(b_min / max(target_baromega, 1e-6), 1.10)
      scale_up <- min(2.2, max(1.35, ratio))
      kappa_rng <- pmin(max_kappa_range, pmax(min_kappa_range, kappa_rng * scale_up))
      pull_drop <- min(pull, max(0.10, 0.35 * (ratio - 1.0)))
      pull <- max(0.0, pull - pull_drop)
    } else if (has_max && b_max < target_baromega) {
      # Stage 2 ceiling is below target -> widen clusters & pull centers closer
      ratio <- max(target_baromega / max(b_max, 1e-6), 1.05)
      scale_dn <- max(0.65, 1.0 / (sqrt(ratio) * k_factor))
      kappa_rng <- pmax(min_kappa_range, pmin(max_kappa_range, kappa_rng * scale_dn))
      pull_gain <- min(0.15, 0.18 * log1p(ratio - 1.0))
      pull <- min(max_center_pull, pull + pull_gain)
    } else {
      kappa_rng <- pmin(max_kappa_range, pmax(min_kappa_range, kappa_rng * 1.25))
      pull <- max(0.0, pull - 0.05)
    }

    list(kappa_range = kappa_rng, center_pull = pull)
  }

  calibrate_mixture <- function() {
    kappa_rng <- init_kappa_range
    pull <- init_center_pull
    last_bar_miss <- FALSE

    for (iter in seq_len(max_adapt_iter)) {
      mix <- KentMixSimInit_cpp(
        K = K,
        kappa_range = kappa_rng,
        beta_ratio_max = beta_ratio_max,
        e_max = e_max,
        wishart_df = wishart_df,
        center_pull = pull
      )
      kent_AB <- build_kent_AB_cpp(mix, prefix = "C")

      s1 <- KentScaleMaxOmega_cpp(
        kent_AB = kent_AB,
        target_maxomega = target_maxomega,
        U = U,
        overlap_fn = overlap_fn,
        method = method,
        lower = s1_lower,
        upper = s1_upper,
        tol = s1_tol,
        verbose = verbose
      )

      if (!isTRUE(s1$success)) {
        msg1 <- if (!is.null(s1$reason)) s1$reason else ""
        bounds1 <- extract_bar_interval(msg1)
        s1_hi <- max(bounds1, na.rm = TRUE)

        if (is.finite(s1_hi) && s1_hi < target_maxomega) {
          # Stage 1 couldn't reach target_maxomega even at its widest point -> lower kappa, raise pull slightly
          kappa_rng <- pmax(min_kappa_range, kappa_rng * 0.75)
          pull <- min(max_center_pull, pull + 0.08)
        } else if (!last_bar_miss) {
          # Overlaps too high even at upper bound -> tighten kappa gently
          kappa_rng <- pmin(max_kappa_range, kappa_rng * 1.20)
          pull <- max(0.0, pull - 0.05)
        } else {
          # Keep mild downward kappa nudge if we were already chasing a high BarOmega
          kappa_rng <- pmax(min_kappa_range, kappa_rng * 0.90)
        }
        next
      }

      s2 <- KentScaleBarOmega_cpp(
        kent_AB = s1$kent_AB,
        anchor_pair = s1$anchor_pair,
        target_baromega = target_baromega,
        U = U,
        overlap_fn = overlap_fn,
        method = method,
        lower = s2_lower,
        upper = s2_upper,
        tol = s2_tol,
        grid_size = grid_size,
        verbose = verbose
      )

      if (isTRUE(s2$success)) {
        return(list(
          success = TRUE,
          kent_AB = s2$kent_AB,
          achieved_baromega = s2$achieved_baromega,
          achieved_maxomega = s2$achieved_maxomega,
          adapt_iter = iter,
          kappa_range = kappa_rng,
          center_pull = pull
        ))
      }

      msg2 <- if (!is.null(s2$reason)) s2$reason else ""
      bounds <- extract_bar_interval(msg2)
      b_min <- min(bounds, na.rm = TRUE)
      b_max <- max(bounds, na.rm = TRUE)

      cat(sprintf(
        "    [Adapt %d] kappa=[%.1f, %.1f], pull=%.2f -> BarOmega bounds=[%s, %s]\n",
        iter, kappa_rng[1], kappa_rng[2], pull,
        if (is.finite(b_min)) sprintf("%.6f", b_min) else "NA",
        if (is.finite(b_max)) sprintf("%.6f", b_max) else "NA"
      ))
      flush.console()

      if (is.finite(b_min) && b_min > target_baromega) {
        last_bar_miss <- FALSE
        ratio <- max(b_min / max(target_baromega, 1e-6), 1.05)
        scale_up <- min(1.5, sqrt(ratio))
        kappa_rng <- pmin(max_kappa_range, pmax(min_kappa_range, kappa_rng * scale_up))
        pull <- max(0.0, pull - 0.08)
      } else if (is.finite(b_max) && b_max < target_baromega) {
        last_bar_miss <- TRUE
        ratio <- max(target_baromega / max(b_max, 1e-6), 1.05)
        scale_dn <- max(0.70, 1.0 / (sqrt(ratio) * k_factor))
        kappa_rng <- pmax(min_kappa_range, pmin(max_kappa_range, kappa_rng * scale_dn))
        pull <- min(max_center_pull, pull + 0.10)
      } else {
        last_bar_miss <- FALSE
        kappa_rng <- pmax(min_kappa_range, pmin(max_kappa_range, kappa_rng * 0.90))
        pull <- min(max_center_pull, pull + 0.05)
      }
    }

    list(
      success = FALSE,
      reason = "Reached max_adapt_iter without bracketing target_baromega."
    )
  }

  ################################################
  # Storage
  ################################################
  all_runs <- vector("list", B)

  ################################################
  # Replications
  ################################################
  for (b in seq_len(B)) {
    cat("\nReplication:", b, "of", B, "\n")
    flush.console()

    sim <- calibrate_mixture()

    if (!isTRUE(sim$success)) {
      cat("  -> Skipped replication", b, "(calibration unsuccessful)\n")
      next
    }

    ################################################
    # Simulate observations
    ################################################
    dat <- SimKentMixture(
      kent_AB = sim$kent_AB,
      n_per_cluster = n_per_cluster
    )

    X <- dat$X
    y <- factor(dat$class)

    ################################################
    # Classifiers / clustering methods
    ################################################
    qda <- fit_qda_cv(X = X, y = y)
    spectral <- fit_spectral_sphere(X = X, y = y)
    sk <- fit_spherical_kmeans(X = X, y = y)

    ################################################
    # Store replication
    ################################################
    all_runs[[b]] <- data.frame(
      Replication = b,
      K = K,
      TargetBarOmega = target_baromega,
      TargetMaxOmega = target_maxomega,
      AchievedBarOmega = sim$achieved_baromega,
      AchievedMaxOmega = sim$achieved_maxomega,
      AdaptIter = sim$adapt_iter,
      CenterPull = sim$center_pull,
      tau_Q = qda$error_rate,
      R_Q = qda$ARI,
      tau_S = spectral$error_rate,
      R_S = spectral$ARI,
      tau_SK = sk$error_rate,
      R_SK = sk$ARI,
      stringsAsFactors = FALSE
    )
  }

  ################################################
  # Combine & summarize
  ################################################
  non_null <- all_runs[!vapply(all_runs, is.null, logical(1))]
  results <- if (length(non_null) > 0) do.call(rbind, non_null) else NULL

  med_or_na <- function(x) if (is.null(x) || length(x) == 0) NA_real_ else median(x, na.rm = TRUE)
  iqr_or_na <- function(x) if (is.null(x) || length(x) == 0) NA_real_ else IQR(x, na.rm = TRUE)

  summary <- data.frame(
    K = K,
    TargetBarOmega = target_baromega,
    TargetMaxOmega = target_maxomega,
    N_Success = length(non_null),
    B_Total = B,
    AchievedBarOmega = med_or_na(results$AchievedBarOmega),
    AchievedMaxOmega = med_or_na(results$AchievedMaxOmega),
    RQ_Median = med_or_na(results$R_Q),
    RQ_IQR = iqr_or_na(results$R_Q),
    RS_Median = med_or_na(results$R_S),
    RS_IQR = iqr_or_na(results$R_S),
    RSK_Median = med_or_na(results$R_SK),
    RSK_IQR = iqr_or_na(results$R_SK),
    tauQ_Median = med_or_na(results$tau_Q),
    tauQ_IQR = iqr_or_na(results$tau_Q),
    tauS_Median = med_or_na(results$tau_S),
    tauS_IQR = iqr_or_na(results$tau_S),
    tauSK_Median = med_or_na(results$tau_SK),
    tauSK_IQR = iqr_or_na(results$tau_SK),
    stringsAsFactors = FALSE
  )

  ################################################
  # Append without overwriting
  ################################################
  if (file.exists(output_file)) {
    old <- read.csv(output_file, stringsAsFactors = FALSE)
    old <- old[!(
      old$K == K &
        abs(old$TargetBarOmega - target_baromega) < 1e-10 &
        abs(old$TargetMaxOmega - target_maxomega) < 1e-10
    ), , drop = FALSE]
    summary_all <- rbind(old, summary)
  } else {
    summary_all <- summary
  }

  write.csv(summary_all, output_file, row.names = FALSE)

  list(
    summary = summary,
    replications = results
  )
}



library(Directional)
library(kernlab)

grid_cases <- expand.grid(
  K = c(3),
  pair = list(
    c(max = 0.10, bar = 0.02)
    # c(max = 0.15, bar = 0.10),
    # c(max = 0.15, bar = 0.15)
  ),
  stringsAsFactors = FALSE
)

for (idx in seq_len(nrow(grid_cases))) {
  p <- grid_cases$pair[[idx]]
  run_table3_experiment_updated_2(
    K = grid_cases$K[idx],
    target_maxomega = p[["max"]],
    target_baromega = p[["bar"]],
    B = 1,
    n_per_cluster = 100,
    U = U,
    seed = 100 + idx,
    output_file = "kent_table3_corrected_results_test.csv"
  )
}


##############################################last version########################

run_table3_experiment <- function(
    K,
    target_baromega,
    target_maxomega,
    B = 25,
    n_per_cluster = 100,
    U,
    overlap_fn = calculate_kent_overlaps,
    cal_n = min(20000L, nrow(U)),
    seed = 123,
    output_file = "kent_table3_corrected_results_test.csv",
    method = "LR",
    max_adapt_iter = 15,
    s1_lower = 0.10,
    s1_upper = 5.0,
    s1_tol = 1e-3,
    s2_lower = 0.02,
    s2_upper = NULL,
    s2_tol = 1e-4,
    grid_size = 20,
    init_kappa_range = NULL,
    init_center_pull = NULL,
    min_kappa_range = c(3.0, 10.0),
    max_kappa_range = c(80.0, 200.0),
    max_center_pull = 0.75,
    beta_ratio_max = 0.25,
    e_max = 0.75,
    wishart_df = 4,
    verbose = FALSE
) {
  set.seed(seed)

  # --------------------------------------------------
  # Validate overlap targets
  # --------------------------------------------------

  if (K < 2 || K != as.integer(K)) {
    stop("K must be an integer >= 2.")
  }

  if (!is.finite(target_maxomega) ||
      !is.finite(target_baromega) ||
      target_maxomega <= 0 ||
      target_maxomega > 1 ||
      target_baromega <= 0 ||
      target_baromega > 1) {
    stop("Overlap targets must be in (0, 1].")
  }

  n_pairs <- choose(K, 2)

  min_feasible_baromega <- target_maxomega / n_pairs

  if (target_baromega < min_feasible_baromega - 1e-10) {

    stop(sprintf(
      paste0(
        "Infeasible overlap targets for K=%d.\n",
        "Target MaxOmega = %.6f\n",
        "Target BarOmega = %.6f\n",
        "Minimum feasible BarOmega = %.6f\n",
        "Required condition: BarOmega >= MaxOmega / choose(K,2)."
      ),
      K,
      target_maxomega,
      target_baromega,
      min_feasible_baromega
    ))
  }

  if (target_baromega > target_maxomega + 1e-10) {
    stop("Infeasible targets: BarOmega cannot exceed MaxOmega.")
  }

  rho <- target_baromega / max(target_maxomega, 1e-4)
  k_factor <- sqrt(5.0 / max(K, 2))

  if (is.null(s2_upper)) {
    s2_upper <- if (rho < 0.35) {
      6.0
    } else if (rho < 0.80) {
      2.5
    } else {
      1.2
    }
  }

  if (!is.null(cal_n) && is.finite(cal_n) && cal_n > 0 && cal_n < nrow(U)) {
    idx_cal <- sample.int(nrow(U), size = as.integer(cal_n))
    U_cal <- U[idx_cal, , drop = FALSE]
  } else {
    U_cal <- U
  }

  if (is.null(init_kappa_range)) {
    base_rng <- if (rho >= 0.80) {
      c(4.0, 14.0)
    } else if (rho >= 0.35) {
      c(6.0, 22.0)
    } else {
      c(16.0, 50.0)
    }
    init_kappa_range <- pmax(min_kappa_range, pmin(max_kappa_range, base_rng * k_factor))
  }

  if (is.null(init_center_pull)) {
    base_pull <- if (rho >= 0.80) {
      0.45
    } else if (rho >= 0.35) {
      0.25
    } else {
      0.0
    }
    init_center_pull <- min(max_center_pull, max(0.0, base_pull))
  }

  extract_bar_interval <- function(reason_str) {
    if (!is.character(reason_str) || length(reason_str) == 0 ||
        is.na(reason_str[1]) || !nzchar(reason_str[1])) {
      return(c(NA_real_, NA_real_))
    }
    txt <- reason_str[1]
    m <- regmatches(
      txt,
      regexec(
        "\\[\\s*([-+]?[0-9]*\\.?[0-9]+(?:[eE][-+]?[0-9]+)?)\\s*,\\s*([-+]?[0-9]*\\.?[0-9]+(?:[eE][-+]?[0-9]+)?)\\s*\\]",
        txt
      )
    )[[1]]
    if (length(m) >= 3) {
      vals <- suppressWarnings(as.numeric(c(m[2], m[3])))
      if (all(is.finite(vals))) {
        return(vals)
      }
    }
    c(NA_real_, NA_real_)
  }

  calibrate_mixture <- function() {
    kappa_rng <- init_kappa_range
    pull <- init_center_pull

    for (iter in seq_len(max_adapt_iter)) {
      mix <- KentMixSimInit_cpp(
        K = K,
        kappa_range = kappa_rng,
        beta_ratio_max = beta_ratio_max,
        e_max = e_max,
        wishart_df = wishart_df,
        center_pull = pull
      )
      kent_AB <- build_kent_AB_cpp(mix, prefix = "C")

      s1 <- KentScaleMaxOmega_cpp(
        kent_AB = kent_AB,
        target_maxomega = target_maxomega,
        U = U_cal,
        overlap_fn = overlap_fn,
        method = method,
        lower = s1_lower,
        upper = s1_upper,
        tol = s1_tol,
        verbose = verbose
      )

      if (!isTRUE(s1$success)) {
        msg1 <- if (!is.null(s1$reason)) s1$reason else ""
        bounds1 <- extract_bar_interval(msg1)
        s1_hi <- max(bounds1, na.rm = TRUE)

        if (is.finite(s1_hi) && s1_hi < target_maxomega) {
          kappa_rng <- pmax(min_kappa_range, kappa_rng * 0.75)
          pull <- min(max_center_pull, pull + 0.08)
        } else {
          kappa_rng <- pmin(max_kappa_range, kappa_rng * 1.35)
          pull <- max(0.0, pull - 0.08)
        }
        next
      }

      s2 <- KentScaleBarOmega_cpp(
        kent_AB = s1$kent_AB,
        anchor_pair = s1$anchor_pair,
        target_baromega = target_baromega,
        U = U_cal,
        overlap_fn = overlap_fn,
        method = method,
        lower = s2_lower,
        upper = s2_upper,
        tol = s2_tol,
        grid_size = grid_size,
        verbose = verbose
      )

      if (isTRUE(s2$success)) {
        return(list(
          success = TRUE,
          kent_AB = s2$kent_AB,
          achieved_baromega = s2$achieved_baromega,
          achieved_maxomega = s2$achieved_maxomega,
          adapt_iter = iter,
          kappa_range = kappa_rng,
          center_pull = pull
        ))
      }

      msg2 <- if (!is.null(s2$reason)) s2$reason else ""
      bounds <- extract_bar_interval(msg2)
      b_min <- min(bounds, na.rm = TRUE)
      b_max <- max(bounds, na.rm = TRUE)

      cat(sprintf(
        "    [Adapt %d] kappa=[%.1f, %.1f], pull=%.2f -> BarOmega bounds=[%s, %s]\n",
        iter, kappa_rng[1], kappa_rng[2], pull,
        if (is.finite(b_min)) sprintf("%.6f", b_min) else "NA",
        if (is.finite(b_max)) sprintf("%.6f", b_max) else "NA"
      ))
      flush.console()

      # Do not continue adapting when the theoretical
      # lower bound has already been reached.

      if (is.finite(b_min) &&
          b_min <= min_feasible_baromega + 5 * s2_tol &&
          target_baromega < b_min) {

        return(list(
          success = FALSE,
          reason = sprintf(
            paste0(
              "Target BarOmega is below the attainable ",
              "lower bound. Current lower bound = %.6f."
            ),
            b_min
          )
        ))
      }


      # --------------------------------------------------
      # SEPARATED GEOMETRIC / CONCENTRATION ADAPTATION
      # --------------------------------------------------

      if (!is.finite(b_min) || !is.finite(b_max)) {
        next
      }

      if (b_min > target_baromega) {

        # Average overlap is too high.
        # First spread component centers farther apart.

        if (pull > 0) {

          pull <- max(
            0,
            pull - 0.10
          )

        } else {

          # Geometric adjustment exhausted.
          # Increase concentration.

          kappa_rng <- pmin(
            max_kappa_range,
            kappa_rng * 1.25
          )
        }

      } else if (b_max < target_baromega) {

        # Average overlap is too low.
        # First bring component centers closer.

        if (pull < max_center_pull) {

          pull <- min(
            max_center_pull,
            pull + 0.10
          )

        } else {

          # Geometric adjustment exhausted.
          # Reduce concentration.

          kappa_rng <- pmax(
            min_kappa_range,
            kappa_rng / 1.25
          )
        }

      } else {

        # Target lies inside the attainable interval.
        # No adaptation needed.

        next
      }

      # if (is.finite(b_min) && b_min > target_baromega) {
      #   kappa_rng <- pmin(max_kappa_range, kappa_rng * 1.45)
      #   pull <- max(0.0, pull - 0.08)
      # } else if (is.finite(b_max) && b_max < target_baromega) {
      #   kappa_rng <- pmax(min_kappa_range, kappa_rng * 0.80)
      #   pull <- min(max_center_pull, pull + 0.10)
      # } else {
      #   kappa_rng <- pmax(min_kappa_range, pmin(max_kappa_range, kappa_rng * 0.90))
      #   pull <- min(max_center_pull, pull + 0.05)
      # }
    }

    list(
      success = FALSE,
      reason = "Reached max_adapt_iter without bracketing target_baromega."
    )
  }

  all_runs <- vector("list", B)

  for (b in seq_len(B)) {
    cat("\nReplication:", b, "of", B, "\n")
    flush.console()

    sim <- calibrate_mixture()

    if (!isTRUE(sim$success)) {
      cat("  -> Skipped replication", b, "(calibration unsuccessful)\n")
      next
    }

    dat <- SimKentMixture(
      kent_AB = sim$kent_AB,
      n_per_cluster = n_per_cluster
    )

    X <- dat$X
    y <- factor(dat$class)

    qda <- fit_qda_cv(X = X, y = y)
    spectral <- fit_spectral_sphere(X = X, y = y)
    sk <- fit_spherical_kmeans(X = X, y = y)

    all_runs[[b]] <- data.frame(
      Replication = b,
      K = K,
      TargetBarOmega = target_baromega,
      TargetMaxOmega = target_maxomega,
      AchievedBarOmega = sim$achieved_baromega,
      AchievedMaxOmega = sim$achieved_maxomega,
      AdaptIter = sim$adapt_iter,
      CenterPull = sim$center_pull,
      tau_Q = qda$error_rate,
      R_Q = qda$ARI,
      tau_S = spectral$error_rate,
      R_S = spectral$ARI,
      tau_SK = sk$error_rate,
      R_SK = sk$ARI,
      stringsAsFactors = FALSE
    )
  }

  non_null <- all_runs[!vapply(all_runs, is.null, logical(1))]
  results <- if (length(non_null) > 0) do.call(rbind, non_null) else NULL

  med_or_na <- function(x) if (is.null(x) || length(x) == 0) NA_real_ else median(x, na.rm = TRUE)
  iqr_or_na <- function(x) if (is.null(x) || length(x) == 0) NA_real_ else IQR(x, na.rm = TRUE)

  summary <- data.frame(
    K = K,
    TargetBarOmega = target_baromega,
    TargetMaxOmega = target_maxomega,
    N_Success = length(non_null),
    B_Total = B,
    AchievedBarOmega = med_or_na(results$AchievedBarOmega),
    AchievedMaxOmega = med_or_na(results$AchievedMaxOmega),
    RQ_Median = med_or_na(results$R_Q),
    RQ_IQR = iqr_or_na(results$R_Q),
    RS_Median = med_or_na(results$R_S),
    RS_IQR = iqr_or_na(results$R_S),
    RSK_Median = med_or_na(results$R_SK),
    RSK_IQR = iqr_or_na(results$R_SK),
    tauQ_Median = med_or_na(results$tau_Q),
    tauQ_IQR = iqr_or_na(results$tau_Q),
    tauS_Median = med_or_na(results$tau_S),
    tauS_IQR = iqr_or_na(results$tau_S),
    tauSK_Median = med_or_na(results$tau_SK),
    tauSK_IQR = iqr_or_na(results$tau_SK),
    stringsAsFactors = FALSE
  )

  if (file.exists(output_file)) {
    old <- read.csv(output_file, stringsAsFactors = FALSE)
    old <- old[!(
      old$K == K &
        abs(old$TargetBarOmega - target_baromega) < 1e-10 &
        abs(old$TargetMaxOmega - target_maxomega) < 1e-10
    ), , drop = FALSE]
    summary_all <- rbind(old, summary)
  } else {
    summary_all <- summary
  }

  write.csv(summary_all, output_file, row.names = FALSE)

  list(
    summary = summary,
    replications = results
  )
}

grid_cases <- expand.grid(
  K = c(5),
  pair = list(
    c(max = 0.10, bar = 0.05)
    # c(max = 0.15, bar = 0.10),
    # c(max = 0.15, bar = 0.15)
  ),
  stringsAsFactors = FALSE
)

for (idx in seq_len(nrow(grid_cases))) {
  p <- grid_cases$pair[[idx]]
  run_table3_experiment(
    K = grid_cases$K[idx],
    target_maxomega = p[["max"]],
    target_baromega = p[["bar"]],
    B = 25,
    n_per_cluster = 100,
    U = U,
    seed = 100 + idx,
    output_file = "kent_table3_corrected_results_test.csv"
  )
}

