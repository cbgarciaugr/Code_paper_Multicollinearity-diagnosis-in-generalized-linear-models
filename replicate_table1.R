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

# ---- 4. Check against the values printed in the manuscript ------------------
# Same row and column order as Table 1.
manuscript <- matrix(c(
  190.7765, 10808.1330, 329.9542, 315.1366,  16.6975,
   11.7696,  1347.1513,  33.0269,  32.3722,  15.3222,
   67.7053,  8790.6504,  75.9081,  77.9772,  76.1047,
   14.6751,   119.2248,  13.7742,  14.3986,      Inf,
   19.8950,  2093.3158,  26.4538,  28.5822,   2.0946,
    6.4023,    31.3666,   6.9798,   7.4399,   1.5372,
  352.0413,  3410.6317, 352.0413, 352.0413,  31.3229,
  333.7805,  3402.5909, 333.7805, 333.7805,  31.3229,
  595.7429, 73561.6243, 899.0447, 876.8393, 254.8772,
  342.7521, 17495.3548, 325.5947, 323.4382, 257.4191),
  ncol = 5, byrow = TRUE)

values <- as.matrix(table1[, 4:8])
finite <- is.finite(manuscript)
# Tolerance: one unit in the fourth decimal (allows for other platforms)
ok <- values == manuscript
ok[finite] <- abs(values[finite] - manuscript[finite]) < 1e-4
cat("\nValues in Table 1 that match the manuscript to 4 decimals:",
    sum(ok), "of", length(ok), "\n")
cat("Largest absolute difference (finite values):",
    format(max(abs(values[finite] - manuscript[finite])), digits = 3), "\n")

dir.create("output", showWarnings = FALSE)
write.csv(table1, "output/table1_replicated.csv", row.names = FALSE)

# ---- 5. Checks against the literature ---------------------------------------
cat("\n================ Checks against the literature ================\n")
m <- fits[["Lee Cancer Yes"]]
cat(sprintf(paste("Lee Cancer, Lesaffre and Marx (1993): CN_X = %.2f (reported 190.78),",
                  "CN_MP = %.2f (329.95), CN_WS = %.2f (315.14)\n"),
            cn_X(m), cn_MP(m), cn_WS(m)))
m <- fits[["Mine Yes"]]
cat(sprintf(paste("Mine, Kurtoglu and Ozkale (2019a,b): CN_W (raw) = %.2f",
                  "(reported 2093.32); unit-length CN_WS = %.2f\n"),
            cn_raw(m), cn_WS(m)))
m <- fits[["Bodyfat Yes"]]
cat(sprintf(paste("Bodyfat, Asar and Korkmaz (2022): CN_W (raw) = %.2f",
                  "(reported 3410.63); unit-length CN_WS = %.2f\n"),
            cn_raw(m), cn_WS(m)))
cat(sprintf(paste("Nitrogen: unit-length CN_WS (intercept retained, no centering)",
                  "= %.2f (about 78 in the text)\n"),
            cn_WS(fits[["Nitrogen Yes"]])))

# ---- 6. Specifications of Ozkale (2021) -------------------------------------
# Models without intercept. The paper reports lambda_max / lambda_min (no
# square root), so the squares of CN_W (raw) and CN_OZ are shown.
cat("\n================ Ozkale (2021), Sections 5.2 and 5.3 ================\n")

# Lee: CELL, SMEAR, INFIL, LI, TEMP. The published coefficients and eigenvalues
# correspond to LI (x4), although the paper labels that variable as blast index.
oz_lee <- glm(y ~ x1 + x2 + x3 + x4 + x6 - 1, family = binomial("logit"),
              data = lee)
cat(sprintf("Lee, original variables: CN_W^2 = %.0f (reported 1.3032e5)\n",
            cn_raw(oz_lee)^2))
cat(sprintf("Lee, centered and scaled: CN_OZ = %.2f, CN_OZ^2 = %.0f (reported 2.6099e4)\n",
            cn_OZ(oz_lee), cn_OZ(oz_lee)^2))

# Nitrogen: the paper states 26 observations; with the 25 available ones the
# untransformed value is close to, but not equal to, the published one.
oz_nit <- fits[["Nitrogen No"]]
cat(sprintf("Nitrogen, original variables: CN_W^2 = %.0f (reported 1.4820e4)\n",
            cn_raw(oz_nit)^2))
cat(sprintf("Nitrogen, centered and scaled: CN_OZ = %s (reported 1.5508e16; the matrix is singular)\n",
            format(cn_OZ(oz_nit))))

# ---- 7. Structural identities -----------------------------------------------
cat("\n================ Structural identities ================\n")
w <- fits[["Bodyfat Yes"]]$weights
cat("Bodyfat (Gamma, log): range of IRLS weights =",
    format(min(w), digits = 12), "to", format(max(w), digits = 12), "\n")
m <- fits[["Nitrogen No"]]
r <- sqrt(m$weights) * m$linear.predictors
cat("Nitrogen (Gamma, inverse): range of sqrt(w) * eta =",
    format(min(r), digits = 12), "to", format(max(r), digits = 12), "\n")

cat("\n================ Session ================\n")
print(sessionInfo())

