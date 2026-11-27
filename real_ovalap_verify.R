# Install if necessary
if (!requireNamespace("Directional", quietly = TRUE)) {
  install.packages("Directional")
}

library(Directional)

data(iris)

# Four original measurements
X <- as.matrix(iris[, 1:4])

# Standardize measurements
X_scaled <- scale(X)

# PCA: retain three principal components
pca <- prcomp(
  X_scaled,
  center = FALSE,
  scale. = FALSE
)

Z <- pca$x[, 1:3]

# Project onto the unit sphere
X_sphere <- Z / sqrt(rowSums(Z^2))

# Check unit-length constraint
range(sqrt(rowSums(X_sphere^2)))

# Attach species
iris_sphere <- data.frame(
  X1 = X_sphere[, 1],
  X2 = X_sphere[, 2],
  X3 = X_sphere[, 3],
  Species = iris$Species
)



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

# Fit each species
species_names <- levels(iris$Species)

kent_fits <- setNames(
  lapply(species_names, function(sp) {

    Xsp <- X_sphere[
      iris$Species == sp,
      ,
      drop = FALSE
    ]

    fit_kent_species(Xsp)

  }),
  species_names
)


kent_summary <- do.call(
  rbind,
  lapply(names(kent_fits), function(sp) {

    fit <- kent_fits[[sp]]

    data.frame(
      Species = sp,
      Kappa = fit$kappa,
      Beta = fit$beta,
      Beta_Kappa_Ratio = fit$beta / fit$kappa,
      Psi = fit$psi,
      LogLik = fit$loglik
    )

  })
)

print(kent_summary, digits = 4)


mean_directions <- do.call(
  rbind,
  lapply(names(kent_fits), function(sp) {

    data.frame(
      Species = sp,
      Direction1 = kent_fits[[sp]]$mu[1],
      Direction2 = kent_fits[[sp]]$mu[2],
      Direction3 = kent_fits[[sp]]$mu[3]
    )

  })
)

print(mean_directions, digits = 4)



library(ggplot2)

ggplot(
  iris_sphere,
  aes(X1, X2, color = Species)
) +

  geom_point(
    size = 2.5,
    alpha = 0.75
  ) +

  stat_ellipse(
    aes(fill = Species),
    geom = "polygon",
    alpha = 0.10,
    linewidth = 0.7,
    level = 0.90
  ) +

  scale_color_manual(
    values = c(
      "setosa" = "#2166AC",
      "versicolor" = "#D6604D",
      "virginica" = "#1B7837"
    )
  ) +

  scale_fill_manual(
    values = c(
      "setosa" = "#2166AC",
      "versicolor" = "#D6604D",
      "virginica" = "#1B7837"
    )
  ) +

  coord_equal() +

  labs(
    title = "Iris Species in Directional Space",
    subtitle = "Three-dimensional PCA projection onto the unit sphere",
    x = "PC1",
    y = "PC2"
  ) +

  theme_classic(base_size = 13) +

  theme(
    legend.position = "top",
    plot.title = element_text(face = "bold")
  )


library(dplyr)
library(ggplot2)

axis_length <- 0.8

kent_axes <- do.call(
  rbind,
  lapply(names(kent_fits), function(sp) {

    G <- kent_fits[[sp]]$G

    data.frame(
      Species = sp,

      Axis = c(
        "Mean direction",
        "Major axis",
        "Minor axis"
      ),

      X = 0,
      Y = 0,

      Xend = axis_length * G[1, ],
      Yend = axis_length * G[2, ]
    )
  })
)

kent_axes$Species <- factor(
  kent_axes$Species,
  levels = levels(iris$Species)
)

kent_fits


###################real data#####################

kent_directions <- lapply(
  kent_fits,
  function(fit) {

    list(
      mu = fit$G[, 1],
      g2 = fit$G[, 2],
      g3 = fit$G[, 3]
    )

  }
)

# Extract individual species
mu.setosa <- kent_directions$setosa$mu
g2.setosa <- kent_directions$setosa$g2
g3.setosa <- kent_directions$setosa$g3

mu.setosa
g2.setosa
g3.setosa


# Setosa
kappa.setosa <- kent_fits[["setosa"]]$kappa
beta.setosa  <- kent_fits[["setosa"]]$beta

# Versicolor
kappa.versicolor <- kent_fits[["versicolor"]]$kappa
beta.versicolor  <- kent_fits[["versicolor"]]$beta

# Virginica
kappa.virginica <- kent_fits[["virginica"]]$kappa
beta.virginica  <- kent_fits[["virginica"]]$beta

A.setosa <-

  beta.setosa *

  (

    tcrossprod(
      g2.setosa
    )

    -

      tcrossprod(
        g3.setosa
      )

  )

b.setosa <-

  kappa.setosa *
  mu.setosa



A.setosa

b.setosa



KentAB <- function(fit){

  A <-

    fit$beta *

    (

      tcrossprod(
        fit$gamma2
      )

      -

        tcrossprod(
          fit$gamma3
        )

    )

  b <-

    fit$kappa *
    fit$mu

  list(

    A = A,

    b = b

  )

}



setosa     <- KentAB(kent_fits$setosa)
versicolor <- KentAB(kent_fits$versicolor)
virginica  <- KentAB(kent_fits$virginica)


setosa

versicolor


ov12 <- KentPairOverlap(
  setosa$A,
  setosa$b,
  versicolor$A,
  versicolor$b,
  U = U,
  method = "LR"
)

ov13 <- KentPairOverlap(
  setosa$A,
  setosa$b,
  virginica$A,
  virginica$b,
  U = U,
  method = "LR" #"quadrature"
)

ov23 <- KentPairOverlap(
  versicolor$A,
  versicolor$b,
  virginica$A,
  virginica$b,
  U = U,
  method = "LR"
)


#"quadrature"


c(
  setosa_versicolor = ov12$overlap,
  setosa_virginica  = ov13$overlap,
  versicolor_virginica = ov23$overlap
)


BarOmega <- mean(
  c(
    ov12$overlap,
    ov13$overlap,
    ov23$overlap
  )
)

MaxOmega <- max(
  c(
    ov12$overlap,
    ov13$overlap,
    ov23$overlap
  )
)



BarOmega
MaxOmega
