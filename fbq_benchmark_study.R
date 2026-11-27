fbq_benchmark_study <- function(

  kappa_grid = c(5,10,20,40),

  beta_grid = c(0,1,2,4),

  theta_grid =
    c(5,10,15,20,30,45)*pi/180,

  N = 50000,

  probs =
    seq(0.05,0.95,0.05)

){

  results <- list()

  row_id <- 1

  for(kappa in kappa_grid){

    for(beta in beta_grid){

      ################################################
      # FB5 validity
      ################################################

      if(2*beta >= kappa)
        next

      for(theta in theta_grid){

        cat(
          "\nScenario:",
          "kappa =", kappa,
          "beta =", beta,
          "theta =", round(
            theta*180/pi,1
          ),
          "degrees\n"
        )

        ################################################
        # Build scenario
        ################################################

        sc <- build_fbq_scenario(
          kappa = kappa,
          beta = beta,
          theta = theta
        )

        ################################################
        # Simulate Xi
        ################################################

        Xi <- rfb(
          N,
          kappa,
          sc$mu_i,
          sc$Ai
        )

        ################################################
        # Validate CGF
        ################################################

        result <- validate_fb_pipeline(

          Ai = sc$Ai,

          bi = sc$bi,

          M = sc$M,

          d = sc$d,

          Xi = Xi,

          U = U

        )

        ################################################
        # Q
        ################################################

        Qi <- result$Qi

        ################################################
        # Monte Carlo CDF
        ################################################

        q.grid <- quantile(
          Qi,
          probs = probs
        )

        F.mc <- ecdf(Qi)

        F.mc.vec <- F.mc(
          q.grid
        )

        ################################################
        # CF Inversion
        ################################################

        cf_obj <- fbq_cf_setup(

          A = sc$Ai,

          b = sc$bi,

          M = sc$M,

          d = sc$d

        )

        cf <- cf_obj$cf

        F.cf.vec <- vapply(

          q.grid,

          function(q){

            gil_pelaez_cdf(

              q = q,

              cf = cf,

              mean_Q =
                cf_obj$mean_Q,

              T = 100

            )$cdf

          },

          numeric(1)

        )

        ################################################
        # Lugannani-Rice
        ################################################

        K <- result$K.th
        K1 <- result$K1.th
        K2 <- result$K2.th

        s.star <- function(q){

          uniroot(
            function(s)
              K1(s)-q,
            c(-2,2)
          )$root

        }

        LR.cdf <- function(q){

          s <- s.star(q)

          w <- sign(s) *
            sqrt(
              2*(s*q-K(s))
            )

          u <- s *
            sqrt(
              K2(s)
            )

          pnorm(w) +
            dnorm(w) *
            (1/w - 1/u)

        }

        F.lr.vec <- vapply(

          q.grid,

          LR.cdf,

          numeric(1)

        )

        ################################################
        # Beta approximation
        ################################################

        beta_obj <- fbq_beta_setup(

          mean_Q =
            unname(
              result$moments["meanQ"]
            ),

          var_Q =
            unname(
              result$moments["varQ"]
            ),

          qmin = min(Qi),

          qmax = max(Qi)

        )

        F.beta.vec <- vapply(

          q.grid,

          function(q)
            fbq_beta_cdf(
              q,
              beta_obj
            ),

          numeric(1)

        )

        ################################################
        # Errors relative to
        # CF inversion benchmark
        ################################################

        err.lr <-
          F.lr.vec -
          F.cf.vec

        err.beta <-
          F.beta.vec -
          F.cf.vec

        ################################################
        # Store
        ################################################

        results[[row_id]] <-
          data.frame(

            kappa = kappa,

            beta = beta,

            theta =
              theta*180/pi,

            Method =
              c(
                "LugannaniRice",
                "Beta"
              ),

            RMSE =
              c(
                sqrt(mean(
                  err.lr^2
                )),
                sqrt(mean(
                  err.beta^2
                ))
              ),

            MaxAbs =
              c(
                max(abs(err.lr)),
                max(abs(err.beta))
              ),

            MeanAbs =
              c(
                mean(abs(err.lr)),
                mean(abs(err.beta))
              )

          )

        row_id <- row_id + 1

      }

    }

  }

  ################################################
  # Combine
  ################################################

  results_df <-
    do.call(
      rbind,
      results
    )

  ################################################
  # Summary
  ################################################

  summary_table <-
    aggregate(

      cbind(
        RMSE,
        MaxAbs,
        MeanAbs
      ) ~ Method,

      results_df,

      mean

    )

  ################################################
  # Winner
  ################################################

  best_method <-

    summary_table$Method[
      which.min(
        summary_table$RMSE
      )
    ]

  ################################################
  # Report
  ################################################

  cat("\n")
  cat(
    "====================================\n"
  )
  cat(
    "FBQ BENCHMARK STUDY SUMMARY\n"
  )
  cat(
    "====================================\n"
  )

  print(summary_table)

  cat(
    "\nRecommended method:",
    best_method,
    "\n"
  )

  ################################################
  # Return
  ################################################

  list(

    scenario_results =
      results_df,

    summary =
      summary_table,

    best_method =
      best_method

  )

}
