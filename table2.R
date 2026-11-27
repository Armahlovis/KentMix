run_overlap_experiment <- function(

  overlap,

  B = 25,

  n = 500,

  U,

  seed = 123

){

  set.seed(seed)

  ################################################
  # Storage
  ################################################

  results <- vector(
    "list",
    B
  )

  ################################################
  # Replications
  ################################################

  for(b in seq_len(B)){

    cat(
      "\nOverlap:",
      overlap,
      "Replication:",
      b,
      "of",
      B,
      "\n"
    )

    ################################################
    # Generate Kent mixture
    ################################################

    sim <- KentMixSim2(

      BarOmega = overlap,

      n = n,

      U = U,

      method = "LR"

    )

    ################################################
    # Data
    ################################################

    X <- rbind(

      sim$X1,

      sim$X2

    )

    truth <- factor(

      c(

        rep(
          1,
          nrow(sim$X1)
        ),

        rep(
          2,
          nrow(sim$X2)
        )

      )

    )

    ################################################
    # QDA
    ################################################

    qda <- fit_qda_cv(

      X = X,

      y = truth

    )

    ################################################
    # Spectral clustering
    ################################################

    spectral <- fit_spectral_sphere(

      X = X,

      y = truth

    )

    ################################################
    # Spherical K-means
    ################################################

    sk <- fit_spherical_kmeans(

      X = X,

      y = truth

    )

    ################################################
    # Store
    ################################################

    results[[b]] <- data.frame(

      Replication = b,

      TargetOmega = overlap,

      AchievedOmega =
        sim$achieved_overlap,

      ################################################
      # QDA
      ################################################

      tau_Q =
        qda$error_rate,

      R_Q =
        qda$ARI,

      ################################################
      # Spectral
      ################################################

      tau_S =
        spectral$error_rate,

      R_S =
        spectral$ARI,

      ################################################
      # Spherical K-means
      ################################################

      tau_SK =
        sk$error_rate,

      R_SK =
        sk$ARI,

      stringsAsFactors = FALSE

    )

  }

  ################################################
  # Combine
  ################################################

  results_df <- do.call(

    rbind,

    results

  )

  ################################################
  # Table-2 style summary
  ################################################

  summary <- data.frame(

    TargetOmega = overlap,

    AchievedOmega_Median =
      median(
        results_df$AchievedOmega
      ),

    ################################################
    # QDA
    ################################################

    RQ_Median =
      median(
        results_df$R_Q
      ),

    RQ_IQR =
      IQR(
        results_df$R_Q
      ),

    tauQ_Median =
      median(
        results_df$tau_Q
      ),

    tauQ_IQR =
      IQR(
        results_df$tau_Q
      ),

    ################################################
    # Spectral
    ################################################

    RS_Median =
      median(
        results_df$R_S
      ),

    RS_IQR =
      IQR(
        results_df$R_S
      ),

    tauS_Median =
      median(
        results_df$tau_S
      ),

    tauS_IQR =
      IQR(
        results_df$tau_S
      ),

    ################################################
    # Spherical K-means
    ################################################

    RSK_Median =
      median(
        results_df$R_SK
      ),

    RSK_IQR =
      IQR(
        results_df$R_SK
      ),

    tauSK_Median =
      median(
        results_df$tau_SK
      ),

    tauSK_IQR =
      IQR(
        results_df$tau_SK
      )

  )

  ################################################
  # Return
  ################################################

  list(

    overlap = overlap,

    replications = results_df,

    summary = summary

  )

}



OmegaGrid <- c(
  0.001,
  0.01,
  0.05,
  0.10,
  0.15
)

sim_results <- lapply(

  OmegaGrid,

  function(o)

    run_overlap_experiment(

      overlap = o,

      B = 25,

      n = 500,

      U = U

    )

)

table2 <- do.call(

  rbind,

  lapply(
    sim_results,
    `[[`,
    "summary"
  )

)

table2
