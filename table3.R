KentMixSimK <- function(

  K,

  target_baromega,

  target_maxomega,

  U,

  method = "LR",

  max_attempts = 100,

  verbose = TRUE

){

  ################################################
  # Repeat until valid realization found
  ################################################

  #validation

  ###############################################

  min_baromega <- target_maxomega / choose(K, 2)

  if(target_baromega < min_baromega){

    stop(

      paste(

        "Infeasible targets.",

        "For K =", K,

        "the smallest possible BarOmega is",

        round(min_baromega, 6),

        "when MaxOmega =", target_maxomega

      )

    )

  }

  for(attempt in seq_len(max_attempts)){

    if(verbose){

      cat(
        "\nAttempt:",
        attempt,
        "of",
        max_attempts,
        "\n"
      )

    }

    ################################################
    # Step 1:
    # Generate initial realization
    ################################################

    mix <- KentMixSimInit(
      K = K
    )

    ################################################
    # Build kent_AB
    ################################################

    kent_AB <- setNames(

      lapply(

        seq_along(mix$A),

        function(i){

          list(

            A = mix$A[[i]],

            b = mix$b[[i]]

          )

        }

      ),

      paste0(
        "C",
        seq_along(mix$A)
      )

    )

    ################################################
    # Step 2:
    # Target MaxOmega
    ################################################

    stage1 <- KentScaleMaxOmega(

      kent_AB = kent_AB,

      target_maxomega =
        target_maxomega,

      U = U,

      method = method,

      verbose = FALSE

    )



    if(!stage1$success){

      next

    }

    ################################################
    # Step 3:
    # Target BarOmega
    ################################################
    #
    # stage2 <- KentScaleBarOmega(
    #
    #   kent_AB =
    #     stage1$kent_AB,
    #
    #   anchor_pair =
    #     stage1$anchor_pair,
    #
    #   target_baromega =
    #     target_baromega,
    #
    #   U = U,
    #
    #   method = method,
    #
    #   verbose = FALSE
    #
    # )


    stage2 <- KentScaleBarOmega_cpp(

      kent_AB = stage1$kent_AB,

      anchor_pair = stage1$anchor_pair,

      target_baromega = target_baromega,

      U = U,

      overlap_fn = calculate_kent_overlaps,

      method = "LR",

      lower = .10,

      upper = 0.30,

      tol = 1e-5,

      grid_size = 50,

      verbose = TRUE

    )

    ################################################
    # Valid realization?
    ################################################

    if(stage2$success){

      if(verbose){

        cat(
          "\nAccepted on attempt",
          attempt,
          "\n"
        )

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

      }

      return(

        list(

          success = TRUE,

          attempt = attempt,

          K = K,

          target_baromega =
            target_baromega,

          target_maxomega =
            target_maxomega,

          achieved_baromega =
            stage2$achieved_baromega,

          achieved_maxomega =
            stage2$achieved_maxomega,

          anchor_pair =
            stage2$anchor_pair,

          overlaps =
            stage2$overlaps,

          kent_AB =
            stage2$kent_AB,

          stage1 =
            stage1,

          stage2 =
            stage2

        )

      )

    }

  }

  ################################################
  # No valid realization found
  ################################################

  list(

    success = FALSE,

    K = K,

    target_baromega =
      target_baromega,

    target_maxomega =
      target_maxomega,

    attempts =
      max_attempts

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

  verbose = TRUE

){

  ################################################
  # Scale every component
  ################################################

  scale_components <- function(

    kent_AB,

    c

  ){

    lapply(

      kent_AB,

      function(comp){

        list(

          A = c * comp$A,

          b = c * comp$b

        )

      }

    )

  }

  ################################################
  # Maximum overlap function
  ################################################

  maxomega_fn <- function(c){

    scaled <-

      scale_components(

        kent_AB,

        c

      )

    overlaps <-

      calculate_kent_overlaps(

        kent_AB = scaled,

        U = U,

        method = method

      )

    overlaps$MaxOmega

  }

  ################################################
  # Endpoint checks
  ################################################

  om.lower <- maxomega_fn(lower)

  om.upper <- maxomega_fn(upper)

  if(verbose){

    cat(
      "\nMaxOmega(lower) =",
      om.lower,
      "\n"
    )

    cat(
      "MaxOmega(upper) =",
      om.upper,
      "\n"
    )

    cat(
      "Target =",
      target_maxomega,
      "\n"
    )

  }

  ################################################
  # Endpoint checks
  ################################################

  om.lower <- maxomega_fn(lower)

  om.upper <- maxomega_fn(upper)

  if(verbose){

    cat(
      "\n================================================\n"
    )

    cat(
      "KentScaleMaxOmega Diagnostics\n"
    )

    cat(
      "Lower scale:",
      lower,
      "\n"
    )

    cat(
      "Upper scale:",
      upper,
      "\n"
    )

    cat(
      "MaxOmega(lower):",
      om.lower,
      "\n"
    )

    cat(
      "MaxOmega(upper):",
      om.upper,
      "\n"
    )

    cat(
      "Target:",
      target_maxomega,
      "\n"
    )

    cat(
      "================================================\n"
    )

  }

  ################################################
  # Explicit NA handling
  ################################################

  if(!is.finite(om.lower)){

    return(

      list(

        success = FALSE,

        reason =
          "Lower endpoint returned NA",

        lower = lower,

        upper = upper,

        omega.lower = om.lower,

        omega.upper = om.upper

      )

    )

  }

  if(!is.finite(om.upper)){

    return(

      list(

        success = FALSE,

        reason =
          "Upper endpoint returned NA",

        lower = lower,

        upper = upper,

        omega.lower = om.lower,

        omega.upper = om.upper

      )

    )

  }

  ################################################
  # Feasibility
  ################################################

  omega.min <- min(
    om.lower,
    om.upper
  )

  omega.max <- max(
    om.lower,
    om.upper
  )

  if(

    target_maxomega < omega.min ||

    target_maxomega > omega.max

  ){

    return(

      list(

        success = FALSE,

        reason =
          "Target outside attainable range",

        target =
          target_maxomega,

        attainable.range =
          c(
            omega.min,
            omega.max
          ),

        omega.lower =
          om.lower,

        omega.upper =
          om.upper

      )

    )

  }

  ################################################
  # Objective
  ################################################

  objective <- function(c){

    maxomega_fn(c) -
      target_maxomega

  }

  ################################################
  # Solve
  ################################################

  root <- uniroot(

    objective,

    c(
      lower,
      upper
    ),

    tol = tol

  )

  c.star <- root$root

  ################################################
  # Final scaled mixture
  ################################################

  scaled <-

    scale_components(

      kent_AB,

      c.star

    )

  final <-

    calculate_kent_overlaps(

      kent_AB = scaled,

      U = U,

      method = method

    )

  ################################################
  # Identify anchor pair
  ################################################

  idx <- which.max(
    final$pairwise$Overlap
  )

  anchor_pair <-

    c(

      final$pairwise$Class1[idx],

      final$pairwise$Class2[idx]

    )

  ################################################
  # Return
  ################################################

  list(

    success = TRUE,

    target =
      target_maxomega,

    scale =
      c.star,

    achieved_maxomega =
      final$MaxOmega,

    achieved_baromega =
      final$BarOmega,

    anchor_pair =
      anchor_pair,

    kent_AB =
      scaled,

    overlaps =
      final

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

  verbose = TRUE

){

  ################################################
  # Scale NON-anchor clusters only
  ################################################

  scale_nonanchor <- function(

    kent_AB,

    anchor_pair,

    c

  ){

    scaled <- kent_AB

    for(cl in names(kent_AB)){

      if(cl %in% anchor_pair){

        next

      }

      scaled[[cl]]$A <-
        c * scaled[[cl]]$A

      scaled[[cl]]$b <-
        c * scaled[[cl]]$b

    }

    scaled

  }

  ################################################
  # BarOmega(c)
  ################################################

  baromega_fn <- function(c){

    overlaps <-

      calculate_kent_overlaps(

        kent_AB =

          scale_nonanchor(

            kent_AB,

            anchor_pair,

            c

          ),

        U = U,

        method = method

      )

    overlaps$BarOmega

  }

  ################################################
  # Diagnostic grid evaluation
  ################################################

  cat(
    "\n=====================================\n",
    "BarOmega diagnostic grid\n",
    "=====================================\n",
    sep = ""
  )

  grid <- seq(
    lower,
    upper,
    length.out = 20
  )

  grid_vals <- sapply(
    grid,
    baromega_fn
  )

  print(
    data.frame(
      c = round(grid, 6),
      BarOmega = grid_vals
    )
  )

  cat(
    "\nFinite evaluations:",
    sum(is.finite(grid_vals)),
    "of",
    length(grid_vals),
    "\n"
  )


  ################################################
  # Endpoint checks
  ################################################

  bar.lower <- baromega_fn(lower)

  bar.upper <- baromega_fn(upper)

  if(verbose){

    cat(
      "\nBarOmega(lower) =",
      bar.lower,
      "\n"
    )

    cat(
      "BarOmega(upper) =",
      bar.upper,
      "\n"
    )

    cat(
      "Target =",
      target_baromega,
      "\n"
    )

  }

  ################################################
  # Feasibility
  ################################################

  bar.min <- min(
    bar.lower,
    bar.upper
  )

  bar.max <- max(
    bar.lower,
    bar.upper
  )

  if(

    target_baromega < bar.min ||

    target_baromega > bar.max

  ){

    return(

      list(

        success = FALSE,

        target =
          target_baromega,

        attainable.range =

          c(
            bar.min,
            bar.max
          )

      )

    )

  }

  ################################################
  # Root solve
  ################################################

  objective <- function(c){

    baromega_fn(c) -
      target_baromega

  }

  root <- uniroot(

    objective,

    interval = c(
      lower,
      upper
    ),

    tol = tol

  )

  c.star <- root$root

  ################################################
  # Final scaled mixture
  ################################################

  final_AB <-

    scale_nonanchor(

      kent_AB,

      anchor_pair,

      c.star

    )

  final_overlaps <-

    calculate_kent_overlaps(

      kent_AB = final_AB,

      U = U,

      method = method

    )

  ################################################
  # Verify original pair remains maximum
  ################################################

  pairwise <- final_overlaps$pairwise

  anchor_idx <- which(

    (pairwise$Class1 == anchor_pair[1] &
       pairwise$Class2 == anchor_pair[2])

    |

      (pairwise$Class1 == anchor_pair[2] &
         pairwise$Class2 == anchor_pair[1])

  )

  anchor_overlap <-

    pairwise$Overlap[
      anchor_idx
    ]

  max_idx <-

    which.max(
      pairwise$Overlap
    )

  max_pair <- c(

    pairwise$Class1[max_idx],

    pairwise$Class2[max_idx]

  )

  max_overlap <-

    pairwise$Overlap[
      max_idx
    ]

  valid <-

    identical(

      sort(anchor_pair),

      sort(max_pair)

    )


  ################################################
  # Return
  ################################################

  list(

    success = valid,

    anchor_pair =
      anchor_pair,

    scale =
      c.star,

    achieved_baromega =
      final_overlaps$BarOmega,

    achieved_maxomega =
      final_overlaps$MaxOmega,

    anchor_overlap =
      anchor_overlap,

    overlaps =
      final_overlaps,

    kent_AB =
      final_AB

  )

}






