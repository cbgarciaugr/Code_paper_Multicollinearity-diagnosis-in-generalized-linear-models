# =============================================================================
# replicate_table1.R
#
# Replication of Table 1 (real-data applications) of
#   Garcia-Garcia, Bazan Guzman and Salmeron-Gomez,
#   "Multicollinearity diagnosis in generalized linear models:
#    A systematic review and empirical reassessment".
#
# Base R only: no package other than R itself is used for the computations.
# (The Bodyfat data come from the 'TH.data' package, which only supplies the
# raw data; the four other datasets are read from the CSV files in data/.)
#
# Run from the root of the repository:
#   Rscript replicate_table1.R
#
# Every number is sqrt(lambda_max / lambda_min), see R/cn_functions.R.
# =============================================================================

source("R/cn_functions.R")
options(width = 120)   # keep wide tables on one line

# ---- 1. Data ----------------------------------------------------------------

lee      <- read.csv("data/LeeCancer.csv")
nitrogen <- read.csv("data/Nitrogen.csv")
mine     <- read.csv("data/Mine.csv")
plastic  <- read.csv("data/Plastic.csv")

# Lee (1974): TEMP (x6) is stored on a /100 scale; multiply it back by 100 to
# match the scale used in the cited works (e.g. Lesaffre and Marx, 1993).
lee$x6100 <- lee$x6 * 100

if (!requireNamespace("TH.data", quietly = TRUE)) {
  stop("Bodyfat data are taken from the 'TH.data' package. ",
       "Install it with install.packages(\"TH.data\").")
}
data("bodyfat", package = "TH.data")

cat("Observations per dataset:\n")
print(c(LeeCancer = nrow(lee), Nitrogen = nrow(nitrogen), Mine = nrow(mine),
        Bodyfat = nrow(bodyfat), Plastic = nrow(plastic)))

# ---- 2. Model specifications ------------------------------------------------
# One GLM per application, fitted with and without intercept.

specs <- list(
  list(app = "Lee Cancer", dist = "Binomial(Logit)",
       formula = y ~ x1 + x4 + x6100,
       family = binomial(link = "logit"), data = lee),
  list(app = "Nitrogen", dist = "Gamma(inverse)",
       formula = y ~ x1 + x2 + x3 + x4,
       family = Gamma(link = "inverse"), data = nitrogen),
  list(app = "Mine", dist = "Poisson(log)",
       formula = y ~ x1 + x2 + x3 + x4,
       family = poisson(link = "log"), data = mine),
  list(app = "Bodyfat", dist = "Gamma(log)",
       formula = DEXfat ~ age + waistcirc + hipcirc + elbowbreadth +
         kneebreadth + anthro3a + anthro3b + anthro3c + anthro4,
       family = Gamma(link = "log"), data = bodyfat),
  list(app = "Plastic", dist = "Poisson(log)",
       formula = Y ~ X1 + X2 + X3 + X4,
       family = poisson(link = "log"), data = plastic)
)

# ---- 3. Fit the models and compute the five condition numbers ---------------

rows <- list()
fits <- list()

for (s in specs) {
  for (intercept in c("Yes", "No")) {
    f   <- if (intercept == "Yes") s$formula else update(s$formula, . ~ . - 1)
    mod <- glm(f, family = s$family, data = s$data)
    stopifnot(mod$converged)

    fits[[paste(s$app, intercept)]] <- mod
    rows[[length(rows) + 1L]] <- data.frame(
      Application  = s$app,
      Distribution = s$dist,
      Intercept    = intercept,
      t(cn_all(mod)),
      check.names  = FALSE,
      row.names    = NULL
    )
  }
}

table1 <- do.call(rbind, rows)
names(table1)[4:8] <- c("CN_X", "CN_W (raw)", "CN_MP", "CN_WS", "CN_OZ")

cat("\n================ Table 1 (replicated) ================\n")
print(format(table1, digits = 4, nsmall = 4), row.names = FALSE)

