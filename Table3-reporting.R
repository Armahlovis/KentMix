###############################################################################
# AUTOMATIC PUBLICATION TABLE
#
# Produces a paper-style table with:
#
#  - Top columns grouped by K
#  - Target overlap design
#  - Achieved overlap design
#  - Algorithm blocks
#       * Spherical Q-means
#       * Spherical K-means
#       * EM-Kent
#  - Compact reporting: Median (IQR)
#
# Input:
#   clustering_summary.csv
#
# Output:
#   classification_results.tex
###############################################################################

library(dplyr)
library(kableExtra)

###############################################################################
# Read results
###############################################################################

tab <- read.csv(
  "kent_table3_results.csv",
  check.names = FALSE
)

###############################################################################
# Formatting helper
###############################################################################

fmt <- function(x, digits = 3){
  sprintf(
    paste0("%.", digits, "f"),
    x
  )
}

median_iqr <- function(med, iqr){

  paste0(
    fmt(med),
    " (",
    fmt(iqr),
    ")"
  )
}

###############################################################################
# Extract levels automatically
###############################################################################

Ks <- sort(unique(tab$K))

OmegaBarLevels <-
  sort(
    unique(tab$TargetBarOmega),
    decreasing = TRUE
  )

ncols <- length(Ks) * length(OmegaBarLevels)

###############################################################################
# Row labels
###############################################################################

row_labels <- c(

  "Target $\\bar{\\Omega}$",
  "Target $\\check{\\Omega}$",

  "Achieved $\\bar{\\Omega}$",
  "Achieved $\\check{\\Omega}$",

  "\\addlinespace[0.5em]",
  "\\multicolumn{10}{l}{\\textit{Spherical Q-means}}",

  "$R_Q$",
  "$\\tau_Q$",

  "\\addlinespace[0.5em]",
  "\\multicolumn{10}{l}{\\textit{Spherical K-means}}",

  "$R_S$",
  "$\\tau_S$",

  "\\addlinespace[0.5em]",
  "\\multicolumn{10}{l}{\\textit{EM--Kent}}",

  "$R_{SK}$",
  "$\\tau_{SK}$"
)

###############################################################################
# Build table matrix
###############################################################################

tbl <- matrix(
  "",
  nrow = length(row_labels),
  ncol = ncols + 1
)

tbl[,1] <- row_labels

col_id <- 2

for(K0 in Ks){

  for(OB in OmegaBarLevels){

    s <- tab %>%
      filter(
        K == K0,
        abs(TargetBarOmega - OB) < 1e-12
      )

    if(nrow(s) == 0){

      tbl[,col_id] <- ""

      col_id <- col_id + 1

      next
    }

    tbl[,col_id] <- c(

      ################################################################
      # Target overlap design
      ################################################################

      fmt(s$TargetBarOmega[1]),
      fmt(s$TargetMaxOmega[1]),

      ################################################################
      # Achieved overlap design
      ################################################################

      fmt(s$AchievedBarOmega[1]),
      fmt(s$AchievedMaxOmega[1]),

      ################################################################
      # Spherical Q-means
      ################################################################

      "",
      "",

      median_iqr(
        s$RQ_Median[1],
        s$RQ_IQR[1]
      ),

      median_iqr(
        s$tauQ_Median[1],
        s$tauQ_IQR[1]
      ),

      ################################################################
      # Spherical K-means
      ################################################################

      "",
      "",

      median_iqr(
        s$RS_Median[1],
        s$RS_IQR[1]
      ),

      median_iqr(
        s$tauS_Median[1],
        s$tauS_IQR[1]
      ),

      ################################################################
      # EM-Kent
      ################################################################

      "",
      "",

      median_iqr(
        s$RSK_Median[1],
        s$RSK_IQR[1]
      ),

      median_iqr(
        s$tauSK_Median[1],
        s$tauSK_IQR[1]
      )
    )

    col_id <- col_id + 1
  }
}

###############################################################################
# Convert to dataframe
###############################################################################

publication_table <- as.data.frame(
  tbl,
  stringsAsFactors = FALSE
)

colnames(publication_table) <-
  c(
    "",
    rep("", ncols)
  )

###############################################################################
# Build K headers automatically
###############################################################################

header_top <- c(" " = 1)

for(K0 in Ks){

  header_top[
    paste0("$K=", K0, "$")
  ] <- length(OmegaBarLevels)

}

###############################################################################
# Generate LaTeX
###############################################################################

publication_table_latex <-

  kable(
    publication_table,
    format = "latex",
    escape = FALSE,
    booktabs = TRUE,
    align = c(
      "l",
      rep(
        "c",
        ncols
      )
    ),
    caption = paste(
      "Target and achieved overlap characteristics",
      "together with clustering performance.",
      "$\\bar{\\Omega}$ and $\\check{\\Omega}$",
      "denote average and maximum pairwise overlap,",
      "respectively. Entries for clustering methods are",
      "reported as Median (IQR)."
    ),
    label = "tab:classification_results"
  ) %>%

  add_header_above(
    header_top
  ) %>%

  kable_styling(
    latex_options = c(
      "hold_position"
    ),
    full_width = FALSE,
    position = "center"
  )

###############################################################################
# Save for Overleaf
###############################################################################

writeLines(
  publication_table_latex,
  "classification_results.tex"
)

###############################################################################
# Preview in console
###############################################################################

cat(
  publication_table_latex
)




###############################################################################
# KENT MIXTURE OVERLAP ANALYSIS REPORT
#
# Reads clustering_summary.csv
#
# Produces publication-quality figures:
#
#  Figure 1  Target vs Achieved Overlaps
#  Figure 2  ARI vs Average Overlap
#  Figure 3  Error vs Average Overlap
#  Figure 4  ARI vs Maximum Overlap
#  Figure 5  Error vs Maximum Overlap
#  Figure 6  Heatmaps
#  Figure 7  Performance by K
#  Figure 8  Importance of BarOmega vs MaxOmega
#
# Output:
#   figures/
#       overlap_fidelity.pdf
#       ari_vs_baromega.pdf
#       error_vs_baromega.pdf
#       ari_vs_maxomega.pdf
#       error_vs_maxomega.pdf
#       heatmap_ari.pdf
#       performance_by_k.pdf
#       overlap_importance.pdf
#
###############################################################################

library(tidyverse)
library(patchwork)
library(scales)

###############################################################################
# Read data
###############################################################################

dat <- read.csv(
  "clustering_summary.csv",
  check.names = FALSE
)

###############################################################################
# Long format
###############################################################################

ari_long <-

  bind_rows(

    dat %>%
      transmute(
        K,
        TargetBarOmega,
        TargetMaxOmega,
        AchievedBarOmega,
        AchievedMaxOmega,
        Method = "Kent-QDA",
        ARI = RQ_Median,
        Error = tauQ_Median
      ),

    dat %>%
      transmute(
        K,
        TargetBarOmega,
        TargetMaxOmega,
        AchievedBarOmega,
        AchievedMaxOmega,
        Method = "Spherical K-Means",
        ARI = RS_Median,
        Error = tauS_Median
      ),

    dat %>%
      transmute(
        K,
        TargetBarOmega,
        TargetMaxOmega,
        AchievedBarOmega,
        AchievedMaxOmega,
        Method = "Spherical Q-Means",
        ARI = RSK_Median,
        Error = tauSK_Median
      )

  )

###############################################################################
# Output directory
###############################################################################

dir.create(
  "figures",
  showWarnings = FALSE
)

theme_pub <- theme_bw(base_size = 12) +
  theme(
    legend.position = "bottom",
    panel.grid.minor = element_blank(),
    plot.title = element_text(
      face = "bold"
    )
  )

###############################################################################
# FIGURE 1
# Generator fidelity
###############################################################################

p1a <-

  ggplot(
    dat,
    aes(
      TargetBarOmega,
      AchievedBarOmega
    )
  ) +

  geom_abline(
    slope = 1,
    intercept = 0,
    linetype = 2,
    colour = "red"
  ) +

  geom_point(
    size = 3
  ) +

  coord_equal() +

  labs(
    x = expression(Target~bar(Omega)),
    y = expression(Achieved~bar(Omega)),
    title = "Average overlap"
  ) +

  theme_pub

p1b <-

  ggplot(
    dat,
    aes(
      TargetMaxOmega,
      AchievedMaxOmega
    )
  ) +

  geom_abline(
    slope = 1,
    intercept = 0,
    linetype = 2,
    colour = "red"
  ) +

  geom_point(
    size = 3
  ) +

  coord_equal() +

  labs(
    x = expression(Target~check(Omega)),
    y = expression(Achieved~check(Omega)),
    title = "Maximum overlap"
  ) +

  theme_pub

ggsave(
  "figures/overlap_fidelity.pdf",
  p1a + p1b,
  width = 10,
  height = 5
)

###############################################################################
# FIGURE 2
# ARI vs Average Overlap
###############################################################################

p2 <-

  ggplot(
    ari_long,
    aes(
      AchievedBarOmega,
      ARI,
      colour = Method
    )
  ) +

  geom_point(size = 3) +

  geom_line() +

  facet_wrap(
    ~K,
    nrow = 1
  ) +

  labs(
    x = expression(Achieved~bar(Omega)),
    y = "Median ARI",
    title =
      "Clustering recovery versus average overlap"
  ) +

  theme_pub

ggsave(
  "figures/ari_vs_baromega.pdf",
  p2,
  width = 10,
  height = 4
)

###############################################################################
# FIGURE 3
# Error vs Average Overlap
###############################################################################

p3 <-

  ggplot(
    ari_long,
    aes(
      AchievedBarOmega,
      Error,
      colour = Method
    )
  ) +

  geom_point(size = 3) +

  geom_line() +

  facet_wrap(
    ~K,
    nrow = 1
  ) +

  labs(
    x = expression(Achieved~bar(Omega)),
    y = expression(tau),
    title =
      "Misclassification versus average overlap"
  ) +

  theme_pub

ggsave(
  "figures/error_vs_baromega.pdf",
  p3,
  width = 10,
  height = 4
)

###############################################################################
# FIGURE 4
# ARI vs Maximum Overlap
###############################################################################

p4 <-

  ggplot(
    ari_long,
    aes(
      AchievedMaxOmega,
      ARI,
      colour = Method
    )
  ) +

  geom_point(size = 3) +

  geom_line() +

  facet_wrap(
    ~K,
    nrow = 1
  ) +

  labs(
    x = expression(Achieved~check(Omega)),
    y = "Median ARI",
    title =
      "Clustering recovery versus maximum overlap"
  ) +

  theme_pub

ggsave(
  "figures/ari_vs_maxomega.pdf",
  p4,
  width = 10,
  height = 4
)

###############################################################################
# FIGURE 5
# Error vs Maximum Overlap
###############################################################################

p5 <-

  ggplot(
    ari_long,
    aes(
      AchievedMaxOmega,
      Error,
      colour = Method
    )
  ) +

  geom_point(size = 3) +

  geom_line() +

  facet_wrap(
    ~K,
    nrow = 1
  ) +

  labs(
    x = expression(Achieved~check(Omega)),
    y = expression(tau),
    title =
      "Misclassification versus maximum overlap"
  ) +

  theme_pub

ggsave(
  "figures/error_vs_maxomega.pdf",
  p5,
  width = 10,
  height = 4
)

###############################################################################
# FIGURE 6
# Heatmap
###############################################################################

heat_dat <-

  ari_long %>%
  filter(
    Method == "Kent-QDA"
  )

p6 <-

  ggplot(
    heat_dat,
    aes(
      factor(AchievedBarOmega),
      factor(AchievedMaxOmega),
      fill = ARI
    )
  ) +

  geom_tile() +

  facet_wrap(~K) +

  scale_fill_viridis_c() +

  labs(
    x = expression(bar(Omega)),
    y = expression(check(Omega)),
    fill = "ARI",
    title =
      "Kent-QDA recovery heatmap"
  ) +

  theme_pub

ggsave(
  "figures/heatmap_ari.pdf",
  p6,
  width = 9,
  height = 4
)

###############################################################################
# FIGURE 7
# Performance versus number of clusters
###############################################################################

p7 <-

  ggplot(
    ari_long,
    aes(
      factor(K),
      ARI,
      colour = Method,
      group = Method
    )
  ) +

  geom_point(
    size = 3
  ) +

  geom_line() +

  labs(
    x = "Number of clusters",
    y = "Median ARI",
    title =
      "Performance scaling with K"
  ) +

  theme_pub

ggsave(
  "figures/performance_by_k.pdf",
  p7,
  width = 7,
  height = 4
)

###############################################################################
# FIGURE 8
# Relative importance of average vs maximum overlap
###############################################################################

fit <-

  lm(
    ARI ~
      AchievedBarOmega +
      AchievedMaxOmega,
    data =
      ari_long %>%
      filter(
        Method == "Kent-QDA"
      )
  )

coef_dat <-

  data.frame(
    Term =
      names(coef(fit))[-1],
    Coefficient =
      coef(fit)[-1]
  )

p8 <-

  ggplot(
    coef_dat,
    aes(
      reorder(
        Term,
        abs(Coefficient)
      ),
      Coefficient
    )
  ) +

  geom_col() +

  coord_flip() +

  labs(
    x = "",
    y = "Regression coefficient",
    title =
      "Overlap measures associated with clustering difficulty"
  ) +

  theme_pub

ggsave(
  "figures/overlap_importance.pdf",
  p8,
  width = 6,
  height = 4
)

###############################################################################
# Console summary
###############################################################################

cat(
  "\nFigures written to ./figures/\n"
)

list.files(
  "figures",
  full.names = TRUE
)
