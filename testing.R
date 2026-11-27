

m <- 100000

Z <- matrix(
  rnorm(3*m),
  ncol = 3
)

U <- Z / sqrt(rowSums(Z^2))


mix <- KentMixSimInit(
  K = 5
)

mix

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

names(kent_AB)

kent_AB



fit <- KentScaleMaxOmega(

  kent_AB = kent_AB,

  target_maxomega = 0.10,

  U = U

)

stage2 <- KentScaleBarOmega_cpp(

  kent_AB = fit$kent_AB,

  anchor_pair = fit$anchor_pair,

  target_baromega = 0.02,

  U = U,

  overlap_fn = calculate_kent_overlaps,

  method = "LR",

  lower = 0.1,

  upper = 0.3,

  tol = 1e-5,

  grid_size = 20,

  verbose = TRUE

)



fit


##############test if scaling works####################

lower <- 0.20

kent_test <- fit$kent_AB


anchor_pair <- fit$anchor_pair

anchor_pair

for (cl in names(kent_test)) {

  if (cl %in% anchor_pair) {
    next
  }

  kent_test[[cl]]$A <-
    lower * kent_test[[cl]]$A

  kent_test[[cl]]$b <-
    lower * kent_test[[cl]]$b

}



str(kent_test[[1]])

test_overlap <- calculate_kent_overlaps(
  kent_AB = kent_test,
  U = U,
  method = "LR"
)

str(test_overlap)
str(test)

test_overlap$BarOmega
test_overlap$MaxOmega
test_overlap$pairwise
fit$overlaps$pairwise



########################################################
fit

fit$anchor_pair

stage2 <- KentScaleBarOmega_cpp(

  kent_AB = fit$kent_AB,

  anchor_pair = fit$anchor_pair,

  target_baromega = 0.03,

  U = U,

  overlap_fn = calculate_kent_overlaps,

  method = "LR",

  lower = 0.1,

  upper = 0.3,

  tol = 1e-5,

  grid_size = 100,

  verbose = TRUE

)






test <- calculate_kent_overlaps(

  kent_AB = kent_AB,

  U = U,

  method = "LR"

)



test


KentPairOverlap(
  A1 = kent_AB$C1$A,
  b1 = kent_AB$C1$b,
  A2 = kent_AB$C2$A,
  b2 = kent_AB$C2$b,
  U  = U,
  method = "LR"
)


sqrt(sum(kent_AB$C1$b^2))

test$BarOmega

test$MaxOmega

test$pairwise


fit <- KentScaleMaxOmega(

  kent_AB = kent_AB,

  target_maxomega = 0.15,

  U = U

)


fit

fit$overlaps$pairwise[
  order(
    fit$overlaps$pairwise$Overlap,
    decreasing = TRUE
  ),
]








sim <- KentMixSimK(

  K = 5,

  target_baromega = 0.05,

  target_maxomega = 0.15,

  U = U

)

# sim <- KentMixSimK(
#
#   K = 5,
#
#   target_baromega = 0.01,
#
#   target_maxomega = 0.15,
#
#   U = U
#
# )



sim <- KentMixSimK(

  K = 5,

  target_baromega = 0.10,

  target_maxomega = 0.15,

  U = U

)


# sim
#
#
# fittest <- KentScaleBarOmega(
#
#   kent_AB =
#     sim$kent_AB,
#
#   anchor_pair =
#     sim$anchor_pair,
#
#   target_baromega =
#     0.05,
#
#   U = U
#
# )
#
# fittest
#
#
# kent_AB <- setNames(
#
#   lapply(
#
#     seq_along(mix$A),
#
#     function(i){
#
#       list(
#
#         A = mix$A[[i]],
#
#         b = mix$b[[i]]
#
#       )
#
#     }
#
#   ),
#
#   paste0(
#     "C",
#     seq_along(mix$A)
#   )
#
# )
#
# names(kent_AB)
#
# kent_AB
#
#
# fit1$achieved_baromega
#
# fit1$achieved_maxomega
#
# fit1$anchor_overlap
#
# fit1$success
#
#
# fit1$overlaps$pairwise[
#   order(
#     fit1$overlaps$pairwise$Overlap,
#     decreasing = TRUE
#   ),
# ]
#
# fit$anchor_pair
#
# kent_AB
#
#
# stage2 <- KentScaleBarOmega_cpp(
#
#   kent_AB = kent_AB,
#
#   anchor_pair = fit1$anchor_pair,
#
#   target_baromega = target_baromega,
#
#   U = U,
#
#   overlap_fn = calculate_kent_overlaps,
#
#   method = "LR",
#
#   lower = 1e-6,
#
#   upper = 10,
#
#   tol = 1e-5,
#
#   grid_size = 200,
#
#   verbose = TRUE
#
# )
#


kent_AB

lower <- 0.25

kent_test <- kent_AB

kent_test

anchor_pair <- NA

for (cl in names(kent_test)) {

  if (cl %in% anchor_pair) {
    next
  }

  kent_test[[cl]]$A <-
    lower * kent_test[[cl]]$A

  kent_test[[cl]]$b <-
    lower * kent_test[[cl]]$b

}

str(kent_test[[1]])

test_overlap <- calculate_kent_overlaps(
  kent_AB = kent_test,
  U = U,
  method = "LR"
)

str(test_overlap)
str(test)

test_overlap$BarOmega
test_overlap$MaxOmega
test_overlap$pairwise

test <- calculate_kent_overlaps(

  kent_AB = kent_AB,

  U = U,

  method = "LR"

)

str(test)

test$BarOmega
test$MaxOmega
test$pairwise



KentPairOverlap(
  A1 = kent_test$C1$A,
  b1 = kent_test$C1$b,
  A2 = kent_test$C2$A,
  b2 = kent_test$C2$b,
  U  = U,
  method = "LR"
)



sim <- KentMixSimK(
  K = 5,
  target_baromega = 0.10,
  target_maxomega = 0.15,
  U = U,
  verbose = TRUE
)



run_table3_experiment(

  K = 5,

  target_baromega = 0.05,

  target_maxomega = 0.15,

  B = 3,

  U = U

)

#

set.seed(123)

sim <- KentMixSimK_n(

  K = 5,

  target_baromega = 0.05,

  target_maxomega = 0.15,

  U = U,

  method = "LR",

  max_attempts = 100,

  warm_start = FALSE,

  verbose = TRUE

)


sim


ov <- sim$overlaps$pairwise

ov[order(
  -ov$Overlap
), ]


fit$kent_AB

################################################
# Stage-2 scaling experiment
################################################

anchor_pair <- c("C2", "C5")   # replace with your actual anchor

c_grid <- c(
    0.01,
    0.025,
    0.05,
    0.10,
    0.15,
    0.20,
  0.25,
  0.5,
  1,
  2,
  4,
  8,
  16
)

results <- vector("list", length(c_grid))

for(k in seq_along(c_grid)) {

  cc <- c_grid[k]

  kent_test <- fit$kent_AB

  for(cl in names(kent_test)) {

    if(cl %in% anchor_pair)
      next

    kent_test[[cl]]$A <-
      cc * kent_test[[cl]]$A

    kent_test[[cl]]$b <-
      cc * kent_test[[cl]]$b

  }

  ov <- calculate_kent_overlaps(
    kent_AB = kent_test,
    U = U,
    method = "LR"
  )

  valid_overlap <-
    ov$pairwise$Overlap[
      is.finite(ov$pairwise$Overlap)
    ]

  max_other <-
    max(
      ov$pairwise$Overlap[
        !(
          (ov$pairwise$Class1 == anchor_pair[1] &
             ov$pairwise$Class2 == anchor_pair[2]) |
            (ov$pairwise$Class1 == anchor_pair[2] &
               ov$pairwise$Class2 == anchor_pair[1])
        )
      ],
      na.rm = TRUE
    )

  results[[k]] <- data.frame(

    c = cc,

    BarOmega = ov$BarOmega,

    MaxOmega = ov$MaxOmega,

    MaxOther = max_other,

    NValid =
      sum(
        is.finite(
          ov$pairwise$Overlap
        )
      )

  )

}

results_df <- do.call(
  rbind,
  results
)

print(results_df)


mock_overlap_passing <- function(kent_AB, U, method = "LR") {
  c_val <- kent_AB[["C3"]]$b[1]

  # Increases from 0.020 at c = 0.1 to ~0.035 at c = 0.233333
  bar_omega <- 0.020 + (c_val - 0.1) * (0.040 - 0.020) / (0.3 - 0.1)

  # MaxOther is 0.06 at c = 0.1, crosses 0.10 around c = 0.233333, reaches 0.12 at c = 0.3
  max_other <- 0.06 + (c_val - 0.1) * (0.12 - 0.06) / (0.3 - 0.1)

  anchor_ov <- 0.10
  pw <- data.frame(
    Class1 = c("C1", "C3", "C4"),
    Class2 = c("C2", "C4", "C1"),
    Overlap = c(anchor_ov, max_other, max_other * 0.8),
    stringsAsFactors = FALSE
  )

  list(BarOmega = bar_omega, MaxOmega = max(anchor_ov, max_other), pairwise = pw)
}

res_ok <- KentScaleBarOmega_cpp(
  kent_AB         = kent_AB_test,
  anchor_pair     = anchor_test,
  target_baromega = 0.032,
  U               = U_test,
  overlap_fn      = mock_overlap_passing,
  method          = "LR",
  lower           = 0.1,
  upper           = 0.3,
  tol             = 1e-5,
  grid_size       = 50,
  verbose         = TRUE
)




res <- KentScaleTwoStageRetry_cpp(
  init_kent_AB    = kent_AB,
  target_maxomega = 0.15,
  target_baromega = 0.03,
  U               = U,
  overlap_fn      = calculate_kent_overlaps,
  generate_fn     = KentMixSimInit, # your R generator function
  max_attempts    = 25,
  method          = "LR",
  s1_lower        = 0.25,
  s1_upper        = 10.0,
  s1_tol          = 1e-3,
  s2_lower        = 0.1,
  s2_upper        = 2.0,
  s2_tol          = 1e-5,
  grid_size       = 20,
  verbose         = TRUE
)




# ============================================================
# Quick Stage 2 Diagnostic Script (Single Mixture)
# ============================================================

target_maxomega <- 0.15   # set to your actual target_maxomega
target_baromega <- 0.03   # set to your actual target_baromega
method          <- "LR"

# 1. Run Stage 1 on one mixture (or use your existing `s1` object)
s1 <- KentScaleMaxOmega_cpp(
  kent_AB         = init_kent_AB,
  target_maxomega = target_maxomega,
  U               = U,
  overlap_fn      = calculate_kent_overlaps,
  method          = method,
  lower           = 0.25,
  upper           = 10.0,
  tol             = 1e-3,
  verbose         = TRUE
)


fit



anchor_pair <- fit$anchor_pair
kent_s1     <- fit$kent_AB
anchor_pair


kent_s1

# Helper to scale non-anchor clusters in R and compute max_other
eval_nonanchor_c <- function(c_val) {
  a1 <- anchor_pair[1]
  a2 <- anchor_pair[2]

  scaled_AB <- lapply(names(kent_s1), function(nm) {
    comp <- kent_s1[[nm]]
    if (nm == a1 || nm == a2) {
      comp
    } else {
      list(
        A = c_val * comp$A,
        b = c_val * comp$b
      )
    }
  })
  names(scaled_AB) <- names(kent_s1)

  ov <- calculate_kent_overlaps(
    kent_AB = scaled_AB,
    U       = U,
    method  = method
  )

  pw <- ov$pairwise
  is_anchor <- ((pw$Class1 == a1 & pw$Class2 == a2) |
                  (pw$Class1 == a2 & pw$Class2 == a1))

  anchor_ov <- pw$Overlap[is_anchor]
  other_ov  <- pw$Overlap[!is_anchor]
  max_other <- if (length(other_ov) > 0) max(other_ov, na.rm = TRUE) else -Inf

  data.frame(
    c             = c_val,
    BarOmega      = ov$BarOmega,
    MaxOmega      = ov$MaxOmega,
    anchor_ov     = if (length(anchor_ov) > 0) anchor_ov[1] else NA_real_,
    max_other     = max_other,
    feasible_vs_a0 = (max_other <= anchor_ov[1]),
    stringsAsFactors = FALSE
  )
}

# 2. Test a few scaling factors (adjust vector if you want fewer/different points)
c_grid <- c(1.0, 0.5, 0.25, 0.1)

diag_df <- do.call(rbind, lapply(c_grid, function(cv) {
  t0 <- proc.time()[3]
  row <- eval_nonanchor_c(cv)
  row$sec <- round(proc.time()[3] - t0, 1)
  print(row, row.names = FALSE)
  flush.console()
  row
}))

cat("\n--- Summary Check ---\n")
cat("Target BarOmega:", target_baromega, "\n")
cat("Anchor overlap at c = 1:", diag_df$anchor_ov[1], "\n")
print(diag_df, row.names = FALSE)
