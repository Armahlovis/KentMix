
# ============================================================
# GENERAL PIPELINE: PCA -> UNIT SPHERE -> KENT MLE
# ============================================================

library(Directional)
library(kernlab)

prepare_kent_data <- function(data,
                              class_col,
                              feature_cols = NULL,
                              dataset_name = "Dataset") {

  # ----------------------------------------------------------
  # 1. Extract classification labels and numerical features
  # ----------------------------------------------------------

  if (!class_col %in% names(data)) {
    stop("Classification column not found.")
  }

  labels <- as.factor(data[[class_col]])

  if (is.null(feature_cols)) {
    feature_cols <- setdiff(
      names(data),
      class_col
    )
  }

  X <- as.matrix(
    data[, feature_cols, drop = FALSE]
  )

  storage.mode(X) <- "double"

  # Remove incomplete observations
  keep <- complete.cases(X) & !is.na(labels)

  X <- X[keep, , drop = FALSE]
  labels <- droplevels(labels[keep])

  if (any(!is.finite(X))) {
    stop("Features contain non-finite values.")
  }

  if (ncol(X) < 2) {
    stop("At least two numerical features are required.")
  }

  # ----------------------------------------------------------
  # 2. Standardize measurements
  # ----------------------------------------------------------

  X_scaled <- scale(X)

  if (any(!is.finite(X_scaled))) {
    stop("Constant or invalid feature columns detected.")
  }

  # ----------------------------------------------------------
  # 3. PCA or stereographic embedding
  # ----------------------------------------------------------

  if (ncol(X_scaled) >= 3) {

    pca <- prcomp(
      X_scaled,
      center = FALSE,
      scale. = FALSE
    )

    Z <- pca$x[, 1:3, drop = FALSE]

    embedding_method <- "PCA"

  } else {

    # Ruspini: two-dimensional stereographic embedding
    r2 <- rowSums(X_scaled^2)

    Z <- cbind(
      2 * X_scaled[, 1] / (1 + r2),
      2 * X_scaled[, 2] / (1 + r2),
      (r2 - 1) / (1 + r2)
    )

    pca <- NULL

    embedding_method <- "Stereographic"

  }

  # ----------------------------------------------------------
  # 4. Project onto unit sphere
  # ----------------------------------------------------------

  X_sphere <- Z / sqrt(
    rowSums(Z^2)
  )

  # ----------------------------------------------------------
  # 5. Construct output data frame
  # ----------------------------------------------------------

  sphere_data <- data.frame(
    X1 = X_sphere[, 1],
    X2 = X_sphere[, 2],
    X3 = X_sphere[, 3],
    Class = labels
  )

  rownames(sphere_data) <- rownames(X)

  # ----------------------------------------------------------
  # 6. Return prepared dataset
  # ----------------------------------------------------------

  list(
    name = dataset_name,
    original_data = data,
    original_features = X,
    scaled_features = X_scaled,
    coordinates = X_sphere,
    sphere_data = sphere_data,
    class = labels,
    feature_names = feature_cols,
    embedding = embedding_method,
    pca = pca,
    n = nrow(X),
    p = ncol(X),
    K = nlevels(labels)
  )
}


# ============================================================
# KENT DISTRIBUTION MLE
# ============================================================

fit_kent_species <- function(X) {

  X <- as.matrix(X)

  fit <- Directional::kent.mle(X)

  list(
    kappa = unname(fit$param[1]),
    beta  = unname(fit$param[2]),
    psi   = unname(fit$param[3]),

    mu = fit$G[, 1],
    gamma2 = fit$G[, 2],
    gamma3 = fit$G[, 3],

    G = fit$G,

    loglik = fit$loglik,
    logcon = fit$logcon,

    original_fit = fit
  )
}


# ============================================================
# FIT KENT DISTRIBUTION FOR EVERY CLASS
# ============================================================

fit_kent_by_class <- function(prepared_data) {

  X <- prepared_data$coordinates
  labels <- prepared_data$class

  class_names <- levels(labels)

  kent_fits <- setNames(
    lapply(class_names, function(cl) {

      X_class <- X[
        labels == cl,
        ,
        drop = FALSE
      ]

      if (nrow(X_class) < 5) {
        warning(
          paste("Too few observations in class:", cl)
        )
        return(NULL)
      }

      tryCatch(
        fit_kent_species(X_class),
        error = function(e) {
          warning(
            paste("Kent fitting failed for", cl,
                  ":", conditionMessage(e))
          )
          NULL
        }
      )

    }),
    class_names
  )

  list(
    dataset = prepared_data$name,
    sphere_data = prepared_data$sphere_data,
    kent_fits = kent_fits,
    n = prepared_data$n,
    p = prepared_data$p,
    K = prepared_data$K,
    embedding = prepared_data$embedding
  )
}


# ============================================================
# ONE FUNCTION TO RUN THE ENTIRE PIPELINE
# ============================================================

run_kent_analysis <- function(data,
                              class_col,
                              feature_cols = NULL,
                              dataset_name = "Dataset") {

  prepared <- prepare_kent_data(
    data = data,
    class_col = class_col,
    feature_cols = feature_cols,
    dataset_name = dataset_name
  )

  fitted <- fit_kent_by_class(prepared)

  fitted$prepared <- prepared

  fitted
}



# ============================================================
# LOAD STANDARD CLASSIFICATION DATASETS
# ============================================================

# 1. IRIS
data(iris, package = "datasets")

iris_result <- run_kent_analysis(
  data = iris,
  class_col = "Species",
  dataset_name = "Iris"
)

iris_result


# 2. WINE
# Install once if necessary:
# install.packages("rattle.data")

data(wine, package = "rattle.data")

wine_result <- run_kent_analysis(
  data = wine,
  class_col = "Type",
  dataset_name = "Wine"
)


# 3. CRABS
# MASS contains the crabs dataset

data(crabs, package = "MASS")

crabs$Group <- interaction(
  crabs$sp,
  crabs$sex,
  drop = TRUE
)

crabs_result <- run_kent_analysis(
  data = crabs,
  class_col = "Group",
  feature_cols = c("FL", "RW", "CL", "CW", "BD"),
  dataset_name = "Crabs"
)


# 4. RUSPINI
# Use clues to obtain the original four-group labels.


library(clues)

data(Ruspini, package = "clues")

ruspini_data <- data.frame(
  Ruspini$ruspini,
  Class = factor(Ruspini$ruspini.mem)
)

ruspini_result <- run_kent_analysis(
  data = ruspini_data,
  class_col = "Class",
  feature_cols = c("x", "y"),
  dataset_name = "Ruspini"
)




kent_results <- list(

  #Ruspini = ruspini_result,

  #Wine = wine_result,

  Iris = iris_result,

  Crabs = crabs_result

)




# Access all estimated parameters for Iris
kent_results$Iris$kent_fits

# Access the spherical coordinates
head(kent_results$Iris$sphere_data)

# Access the estimated concentration parameter
kent_results$Iris$kent_fits$setosa$kappa

# Access the estimated orientation matrix
kent_results$Iris$kent_fits$setosa$G



# Access all estimated parameters for Iris
kent_results$Iris$kent_fits

# Access the spherical coordinates
head(kent_results$Iris$sphere_data)

# Access the estimated concentration parameter
kent_results$Iris$kent_fits$setosa$kappa

# Access the estimated orientation matrix
kent_results$Iris$kent_fits$setosa$G


kent_summary <- do.call(
  rbind,
  lapply(names(kent_results), function(d) {

    result <- kent_results[[d]]

    do.call(
      rbind,
      lapply(names(result$kent_fits), function(cl) {

        fit <- result$kent_fits[[cl]]

        if (is.null(fit)) return(NULL)

        data.frame(
          Dataset = d,
          Class = cl,
          n = sum(
            result$sphere_data$Class == cl
          ),
          kappa = fit$kappa,
          beta = fit$beta,
          psi = fit$psi,
          loglik = fit$loglik
        )
      })
    )
  })
)

rownames(kent_summary) <- NULL

kent_summary


# data(iris)
#
# X <- as.matrix(iris[, 1:4])
# y <- iris$Species
#
# result_sk <- fit_spherical_kmeans(
#   X,
#   y,
#   seed = 123,
#   nstart = 30
# )
#
#
#
# table(
#   Actual = y,
#   Predicted = result_sk$predicted
# )




# ============================================================
# QDA: LEAVE-ONE-OUT CROSS-VALIDATION ON UNIT SPHERE
# ============================================================

fit_qda_cv <- function(X, y) {

  X <- as.matrix(X)
  y <- droplevels(as.factor(y))

  fit <- tryCatch(
    MASS::qda(
      x = X,
      grouping = y,
      CV = TRUE
    ),
    error = function(e) NULL
  )

  if (is.null(fit)) {
    return(list(
      predictions = rep(NA_character_, length(y)),
      ARI = NA_real_,
      error_rate = NA_real_
    ))
  }

  predicted <- factor(
    fit$class,
    levels = levels(y)
  )

  list(
    predictions = predicted,
    ARI = mclust::adjustedRandIndex(
      y, predicted
    ),
    error_rate = mean(predicted != y)
  )
}


# ============================================================
# EM: CLUSTER SPHERICAL COORDINATES
# ============================================================

fit_em_sphere <- function(X, y, seed = 123) {

  X <- as.matrix(X)
  y <- factor(y)

  if (nrow(X) != length(y)) {
    stop("The number of observations in X and y must agree.")
  }

  if (any(!is.finite(X))) {
    stop("X contains missing or non-finite values.")
  }

  K <- nlevels(y)

  if (K < 2L) {
    stop("At least two classes are required.")
  }

  if (nrow(X) <= K) {
    stop("There must be more observations than clusters.")
  }

  # --------------------------------------------------
  # 1. Fit Gaussian mixture model using EM
  # --------------------------------------------------

  set.seed(seed)

  em_fit <- mclust::Mclust(
    data = X,
    G = K,
    verbose = FALSE
  )

  if (is.null(em_fit$classification)) {
    stop("EM clustering did not return classifications.")
  }

  cluster <- factor(
    em_fit$classification,
    levels = seq_len(K)
  )

  # --------------------------------------------------
  # 2. Calculate adjusted Rand index
  # --------------------------------------------------

  ARI <- mclust::adjustedRandIndex(
    as.integer(y),
    as.integer(cluster)
  )

  # --------------------------------------------------
  # 3. Calculate classification error after
  #    optimal cluster-to-class matching
  # --------------------------------------------------

  contingency <- table(
    factor(y, levels = levels(y)),
    cluster
  )

  assignment <- clue::solve_LSAP(
    as.matrix(contingency),
    maximum = TRUE
  )

  matched <- sum(
    contingency[
      cbind(
        seq_len(K),
        as.integer(assignment)
      )
    ]
  )

  error_rate <- 1 - matched / length(y)

  # --------------------------------------------------
  # 4. Return results
  # --------------------------------------------------

  list(
    fit = em_fit,
    predicted = cluster,
    ARI = ARI,
    error_rate = error_rate,
    model = em_fit$modelName,
    G = em_fit$G,
    BIC = em_fit$bic
  )
}


# texture_result <- run_kent_analysis(
#   texture_data,
#   class_col = "YOUR_CLASS_COLUMN",
#   feature_cols = your_feature_names,
#   dataset_name = "Texture"
# )





# ============================================================
# KENT PARAMETERIZATION: A AND b
# ============================================================

KentAB <- function(fit) {

  A <- fit$beta * (
    tcrossprod(fit$gamma2) -
      tcrossprod(fit$gamma3)
  )

  b <- fit$kappa * fit$mu

  list(
    A = A,
    b = b
  )
}


# ============================================================
# EXTRACT KENT DIRECTIONS FOR ALL CLASSES
# ============================================================

extract_kent_directions <- function(kent_fits) {

  lapply(kent_fits, function(fit) {

    if (is.null(fit)) return(NULL)

    list(
      mu = fit$mu,
      g2 = fit$gamma2,
      g3 = fit$gamma3
    )
  })
}


# ============================================================
# CONVERT ALL CLASS FITS TO KENT A AND b
# ============================================================

extract_kent_AB <- function(kent_fits) {

  lapply(kent_fits, function(fit) {

    if (is.null(fit)) return(NULL)

    KentAB(fit)
  })
}



# ============================================================
# ALL PAIRWISE KENT OVERLAPS
# ============================================================

calculate_kent_overlaps <- function(
    kent_AB,
    U,
    method = "LR") {

  valid_classes <- names(kent_AB)[
    !vapply(kent_AB, is.null, logical(1))
  ]

  K <- length(valid_classes)

  if (K < 2) {
    return(list(
      pairwise = data.frame(),
      BarOmega = NA_real_,
      MaxOmega = NA_real_
    ))
  }

  pairs <- combn(
    valid_classes,
    2,
    simplify = FALSE
  )

  overlap_results <- lapply(pairs, function(pair) {

    cl1 <- pair[1]
    cl2 <- pair[2]

    fit1 <- kent_AB[[cl1]]
    fit2 <- kent_AB[[cl2]]

    result <- tryCatch(

      KentPairOverlap(
        fit1$A,
        fit1$b,
        fit2$A,
        fit2$b,
        U = U,
        method = method
      ),

      error = function(e) {
        warning(
          paste(
            "Overlap calculation failed:",
            cl1, "vs", cl2,
            conditionMessage(e)
          )
        )
        NULL
      }
    )

    if (is.null(result)) {

      omega <- NA_real_

    } else {

      omega <- as.numeric(result$overlap)

      if (length(omega) != 1 ||
          !is.finite(omega) ||
          omega < 0 ||
          omega > 1) {
        warning(
          paste("Invalid overlap estimate:", cl1, cl2)
        )
        omega <- NA_real_
      }
    }

    data.frame(
      Class1 = cl1,
      Class2 = cl2,
      Overlap = omega
    )
  })

  pairwise_table <- do.call(
    rbind,
    overlap_results
  )

  valid_overlap <- pairwise_table$Overlap[
    is.finite(pairwise_table$Overlap)
  ]

  list(

    pairwise = pairwise_table,

    BarOmega = if (length(valid_overlap)) {
      mean(valid_overlap)
    } else {
      NA_real_
    },

    MaxOmega = if (length(valid_overlap)) {
      max(valid_overlap)
    } else {
      NA_real_
    }
  )
}



fit_spherical_kmeans <- function(
    X,
    y,
    seed = 123,
    nstart = 20,
    max_iter = 300,
    tol = 1e-8
) {

  X <- as.matrix(X)
  y <- factor(y)

  n <- nrow(X)
  p <- ncol(X)
  K <- nlevels(y)

  if (n != length(y))
    stop("X and y must have the same number of observations.")

  if (K > n)
    stop("Number of clusters cannot exceed sample size.")

  if (any(!is.finite(X)))
    stop("X contains non-finite values.")

  ################################################
  # Normalize observations
  ################################################

  norms <- sqrt(rowSums(X^2))

  if (any(norms == 0))
    stop("Zero-length observations detected.")

  X <- X / norms

  set.seed(seed)

  best_objective <- -Inf
  best_cluster <- NULL
  best_centers <- NULL

  ################################################
  # Multiple random starts
  ################################################

  for (s in seq_len(nstart)) {

    centers <- X[
      sample(seq_len(n), K),
      ,
      drop = FALSE
    ]

    for (iter in seq_len(max_iter)) {

      ################################################
      # Cosine similarity
      ################################################

      similarity <- X %*% t(centers)

      cluster <- max.col(
        similarity,
        ties.method = "first"
      )

      ################################################
      # Update centers
      ################################################

      new_centers <- matrix(
        0,
        nrow = K,
        ncol = p
      )

      for (k in seq_len(K)) {

        members <- which(cluster == k)

        if (length(members) == 0) {

          # Reinitialize empty cluster using
          # a poorly represented observation

          quality <- apply(
            similarity,
            1,
            max
          )

          candidate <- which.min(quality)

          new_centers[k, ] <- X[candidate, ]

        } else {

          center <- colMeans(
            X[members, , drop = FALSE]
          )

          center_norm <- sqrt(sum(center^2))

          if (center_norm > 0) {
            new_centers[k, ] <- center / center_norm
          } else {
            new_centers[k, ] <- centers[k, ]
          }
        }
      }

      ################################################
      # Convergence
      ################################################

      change <- max(
        sqrt(rowSums((new_centers - centers)^2))
      )

      centers <- new_centers

      if (change < tol)
        break
    }

    ################################################
    # Final assignments and objective
    ################################################

    similarity <- X %*% t(centers)

    cluster <- max.col(
      similarity,
      ties.method = "first"
    )

    objective <- sum(
      similarity[
        cbind(seq_len(n), cluster)
      ]
    )

    if (objective > best_objective) {

      best_objective <- objective
      best_cluster <- cluster
      best_centers <- centers

    }
  }

  ################################################
  # Evaluation
  ################################################

  cluster <- factor(
    best_cluster,
    levels = seq_len(K)
  )

  ARI <- mclust::adjustedRandIndex(
    as.integer(y),
    as.integer(cluster)
  )

  contingency <- table(
    factor(y, levels = levels(y)),
    cluster
  )

  assignment <- clue::solve_LSAP(
    contingency,
    maximum = TRUE
  )

  matched <- sum(
    contingency[
      cbind(
        seq_len(K),
        as.integer(assignment)
      )
    ]
  )

  error_rate <- 1 - matched / n

  ################################################
  # Return
  ################################################

  list(
    fit = list(
      centers = best_centers,
      objective = best_objective,
      iterations = iter
    ),
    predicted = cluster,
    ARI = ARI,
    error_rate = error_rate
  )
}


fit_spectral_sphere <- function(

  X,
  y,

  sigma = 0.1

){

  K <- length(unique(y))

  S <- tcrossprod(X)

  S[S < 0] <- 0

  spec <- kernlab::specc(

    as.kernelMatrix(S),

    centers = K

  )

  pred <- as.integer(spec)

  ari <- mclust::adjustedRandIndex(
    y,
    pred
  )

  tab <- table(
    y,
    pred
  )

  ord <- clue::solve_LSAP(
    tab,
    maximum = TRUE
  )

  err <-

    1 -

    sum(
      tab[
        cbind(
          seq_len(nrow(tab)),
          ord
        )
      ]
    ) / length(y)

  list(

    labels = pred,

    error_rate = err,

    ARI = ari

  )

}



fit_movMF_sphere <- function(
    X,
    y,
    seed = 123
) {

  X <- as.matrix(X)
  y <- factor(y)

  n <- nrow(X)
  K <- nlevels(y)

  if (n != length(y)) {
    stop("X and y have different numbers of observations.")
  }

  if (any(!is.finite(X))) {
    stop("X contains non-finite values.")
  }

  if (any(rowSums(X^2) == 0)) {
    stop("X contains zero-length observations.")
  }

  set.seed(seed)

  ################################################
  # Fit movMF
  ################################################

  fit <- movMF::movMF(
    X,
    k = K
  )

  ################################################
  # Extract posterior membership probabilities
  ################################################

  posterior <- predict(
    fit,
    newdata = X,
    type = "memberships"
  )

  posterior <- as.matrix(posterior)

  # Verify posterior dimensions
  if (nrow(posterior) != n) {
    stop(
      sprintf(
        "Posterior has %d rows, but X has %d observations.",
        nrow(posterior), n
      )
    )
  }

  if (ncol(posterior) != K) {
    stop("Unexpected number of mixture components.")
  }

  ################################################
  # Assign observations to most likely component
  ################################################

  pred <- max.col(
    posterior,
    ties.method = "first"
  )

  pred <- factor(
    pred,
    levels = seq_len(K)
  )

  ################################################
  # ARI
  ################################################

  if (length(pred) != length(y)) {
    stop("Predicted and true labels have different lengths.")
  }

  ARI <- mclust::adjustedRandIndex(
    as.integer(y),
    as.integer(pred)
  )

  ################################################
  # Classification error
  ################################################

  contingency <- table(
    factor(y, levels = levels(y)),
    pred
  )

  assignment <- clue::solve_LSAP(
    contingency,
    maximum = TRUE
  )

  matched <- sum(
    contingency[
      cbind(
        seq_len(K),
        as.integer(assignment)
      )
    ]
  )

  error_rate <- 1 - matched / n

  ################################################
  # Return
  ################################################

  list(
    fit = fit,
    predicted = pred,
    posterior = posterior,
    ARI = ARI,
    error_rate = error_rate
  )
}



#
# data(iris)
#
# X <- as.matrix(iris[, 1:4])
# y <- iris$Species
#
# result <- fit_movMF_sphere(X, y)
#
# result$ARI
# result$error_rate
#
# table(
#   True = y,
#   Predicted = result$predicted
# )


# ============================================================
# COMPLETE ANALYSIS FOR ONE DATASET
# ============================================================

run_complete_analysis <- function(
    data,
    class_col,
    feature_cols = NULL,
    dataset_name = "Dataset",
    U,
    overlap_method = "LR",
    nstart = 100,
    seed = 123) {

  # ----------------------------------------------------------
  # 1. Prepare data and obtain unit-sphere coordinates
  # ----------------------------------------------------------

  prepared <- prepare_kent_data(
    data = data,
    class_col = class_col,
    feature_cols = feature_cols,
    dataset_name = dataset_name
  )

  X_sphere <- prepared$coordinates
  y <- prepared$class

  # ----------------------------------------------------------
  # 2. Fit Kent distribution within each class
  # ----------------------------------------------------------

  kent <- fit_kent_by_class(prepared)

  kent_fits <- kent$kent_fits

  # ----------------------------------------------------------
  # 3. Extract directional parameters
  # ----------------------------------------------------------

  kent_directions <- extract_kent_directions(
    kent_fits
  )

  # ----------------------------------------------------------
  # 4. Construct Kent A and b parameters
  # ----------------------------------------------------------

  kent_AB <- extract_kent_AB(
    kent_fits
  )

  # ----------------------------------------------------------
  # 5. Calculate all pairwise Kent overlaps
  # ----------------------------------------------------------

  overlaps <- calculate_kent_overlaps(
    kent_AB = kent_AB,
    U = U,
    method = overlap_method
  )

  # ----------------------------------------------------------
  # 7. QDA on unit-sphere coordinates
  # ----------------------------------------------------------

  qda <- fit_qda_cv(
    X = X_sphere,
    y = y
  )

  # ----------------------------------------------------------
  # 7. EM on unit-sphere coordinates
  # ----------------------------------------------------------


  # em_result <- fit_em_sphere(
  #   X = X_sphere,
  #   y = y,
  #   seed = seed
  # )


  # movmf_result <- fit_movMF_sphere(
  #
  #   X = X_sphere,
  #
  #   y = y,
  #
  #   seed = seed
  #
  # )

  spectral_result <- fit_spectral_sphere(

    X = X_sphere,

    y = y

  )

  sk_result <- fit_spherical_kmeans(

    X = X_sphere,

    y = y
  )



  # ----------------------------------------------------------
  # 8. Construct the dataset-level summary
  # ----------------------------------------------------------


  summary <- data.frame(

    Dataset = dataset_name,

    n = prepared$n,

    p = prepared$p,

    K = prepared$K,

    BarOmega = overlaps$BarOmega,

    MaxOmega = overlaps$MaxOmega,

    # QDA
    tau_Q = qda$error_rate,
    R_Q = qda$ARI,

    # EM
    # tau_E = em_result$error_rate,
    # R_E = em_result$ARI,

    # movMF
    # tau_M = movmf_result$error_rate,
    # R_M = movmf_result$ARI,

    # Spectral clustering
    tau_S = spectral_result$error_rate,
    R_S = spectral_result$ARI,

    # Spherical K-means
    tau_SK = sk_result$error_rate,
    R_SK = sk_result$ARI,

    stringsAsFactors = FALSE

  )


  output_file <- "clustering_summary.csv"

  if (file.exists(output_file)) {

    previous_summary <- read.csv(output_file)

    # Replace an existing dataset result if rerunning it
    previous_summary <- previous_summary[
      previous_summary$Dataset != dataset_name,
      ,
      drop = FALSE
    ]

    summary_all <- rbind(
      previous_summary,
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


  # ----------------------------------------------------------
  # 9. Return complete results
  # ----------------------------------------------------------

  list(

    dataset = dataset_name,

    prepared = prepared,

    kent = kent,

    kent_fits = kent_fits,

    kent_directions = kent_directions,

    kent_AB = kent_AB,

    overlaps = overlaps,

    # EM = em_result,

    qda = qda,

    # movMF = movmf_result,

    spectral = spectral_result,

    sphericial = sk_result,

    summary = summary
  )
}



# ============================================================
# MASTER PIPELINE: MULTIPLE DATASETS
# ============================================================


# ============================================================
# MASTER PIPELINE: ALL DATASETS
# ============================================================

run_all_datasets <- function(
    dataset_list,
    U,
    overlap_method = "LR",
    nstart = 100,
    seed = 123) {

  results <- lapply(
    names(dataset_list),
    function(d) {

      spec <- dataset_list[[d]]

      message(
        "\nProcessing dataset: ", d
      )

      run_complete_analysis(

        data = spec$data,

        class_col = spec$class_col,

        feature_cols = spec$feature_cols,

        dataset_name = d,

        U = U,

        overlap_method = overlap_method,

        nstart = nstart,

        seed = seed
      )
    }
  )

  names(results) <- names(dataset_list)

  # ----------------------------------------------------------
  # Combine all dataset summaries
  # ----------------------------------------------------------

  summary_table <- do.call(
    rbind,
    lapply(results, function(x) x$summary)
  )

  rownames(summary_table) <- NULL

  list(

    results = results,

    summary = summary_table

  )
}

# ============================================================
# LOAD DATASETS
# ============================================================

data(iris, package = "datasets")
data(crabs, package = "MASS")
#data(wine, package = "rattle.data")
#data(Ruspini, package = "clues")


# Ruspini: construct labelled data
# ruspini_data <- data.frame(
#   x = Ruspini$ruspini[, 1],
#   y = Ruspini$ruspini[, 2],
#   Class = factor(Ruspini$ruspini.mem)
# )


# Crabs: construct four groups
crabs$Group <- interaction(
  crabs$sp,
  crabs$sex,
  drop = TRUE
)


# ============================================================
# DATASET SPECIFICATIONS
# ============================================================

datasets <- list(

  SMS = list(
    data = sms_numeric,
    class_col = "Class",
    feature_cols = setdiff(
      names(sms_numeric),
      c("Class", "Split")
    )
  ),

  bbc_dataset = list(
    data = bbc_numeric,
    class_col = "Class",
    feature_cols = bbc_feature_cols
  )

)


datasets


# ============================================================
# RUN EVERYTHING
# ============================================================

library(MASS)
library(Directional)
library(mclust)
library(clue)

# U must already be defined for your KentPairOverlap function.
m <- 100000

Z <- matrix(
  rnorm(3*m),
  ncol = 3
)

U <- Z / sqrt(rowSums(Z^2))


all_results <- run_all_datasets(
  dataset_list = datasets,
  U = U,
  overlap_method = "LR",
  nstart = 100,
  seed = 123
)


# Main results
all_results$summary


# ============================================================
# CLASS-SPECIFIC KENT PARAMETER TABLE
# ============================================================

kent_parameter_table <- function(all_results) {

  output <- lapply(
    names(all_results$results),
    function(d) {

      fits <- all_results$results[[d]]$kent$kent_fits

      do.call(
        rbind,
        lapply(names(fits), function(cl) {

          fit <- fits[[cl]]

          if (is.null(fit)) return(NULL)

          data.frame(
            Dataset = d,
            Class = cl,
            kappa = fit$kappa,
            beta = fit$beta,
            psi = fit$psi,
            loglik = fit$loglik
          )
        })
      )
    }
  )

  output <- Filter(Negate(is.null), output)

  if (!length(output)) return(data.frame())

  result <- do.call(rbind, output)

  rownames(result) <- NULL

  result
}


kent_table <- kent_parameter_table(
  all_results
)

kent_table




# ============================================================
# PUBLICATION TABLE 1: CLASSIFICATION AND CLUSTERING
# ============================================================

install.packages("kableExtra")

library(knitr)
library(kableExtra)

publication_table <- read.csv("clustering_summary.csv")

publication_table

publication_table <- publication_table[, c(
  "Dataset",
  "n",
  "p",
  "K",
  "BarOmega",
  "MaxOmega",
  "tau_Q",
  "R_Q",
  "tau_S",
  "R_S",
  "tau_SK",
  "R_SK"
)]

publication_table_latex <- kable(
  publication_table,
  format = "latex",
  booktabs = TRUE,
  digits = 3,
  escape = FALSE,
  align = c(
    "l",  # Dataset
    "r",  # n
    "r",  # p
    "r",  # K
    "r",  # BarOmega
    "r",  # MaxOmega
    "r",  # tau_Q
    "r",  # R_Q
    "r",  # tau_S
    "r",  # R_S
    "r",  # tau_SK
    "r"   # R_SK
  ),
  col.names = c(
    "Dataset",
    "$n$",
    "$p$",
    "$K$",
    "$\\bar{\\Omega}$",
    "$\\check{\\Omega}$",
    "$\\tau_Q$",
    "$R_Q$",
    "$\\tau_S$",
    "$R_S$",
    "$\\tau_{SK}$",
    "$R_{SK}$"
  ),
  caption = paste(
    "Summary overlap characteristics and clustering performance.",
    "$\\bar{\\Omega}$ and $\\check{\\Omega}$ denote the average",
    "and maximum pairwise Fisher--Bingham overlap, respectively.",
    "$\\tau$ denotes classification error and $R$ denotes the",
    "adjusted Rand index."
  ),
  label = "tab:classification_results"
) %>%
  kable_styling(
    latex_options = c("hold_position"),
    full_width = FALSE,
    position = "center"
  )

cat(publication_table_latex)


# Save directly for Overleaf
writeLines(
  publication_table_latex,
  "classification_results.tex"
)

?movMF



