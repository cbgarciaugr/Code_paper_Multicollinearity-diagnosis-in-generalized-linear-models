# =============================================================================
# cn_functions.R
#
# Condition-number formulations for GLMs, written in base R only (stats).
# No package other than R itself is needed to run these functions.
#
# All functions take a fitted `glm` object and return sqrt(lambda_max /
# lambda_min), i.e. the condition number on the singular-value scale used
# throughout the manuscript (Belsley, Kuh and Welsch, 1980). The ratio of
# eigenvalues itself (no square root) is the square of the returned value.
# Some published works report that ratio: e.g. the values in Sections 5.2 and
# 5.3 of Ozkale (2021) are lambda_max / lambda_min, without the square root.
#
#   cn_X()   CN_X   : original design matrix X, scaled to unit length
#                     (no weights, no centering).
#   cn_raw() CN_W   : X'WX with no transformation at all ("raw").
#   cn_MP()  CN_MP  : MacKinnon and Puterman (1989). X is scaled to unit
#                     length BEFORE fitting; the GLM is refitted on X*, and
#                     CN is computed on X*'W X* (W from the refit).
#   cn_WS()  CN_WS  : Weissfeld and Sereika (1991). Fit on the raw X, then
#                     rescale the information matrix, S X'WX S with
#                     S = diag(X'WX)^(-1/2), so its diagonal is all ones
#                     (equivalent to unit-length scaling of W^(1/2) X).
#                     Intercept retained, no centering. <- recommended
#   cn_OZ()  CN_OZ  : Ozkale (2021). W^(1/2) X with the intercept column
#                     excluded, centered, and scaled to unit length.
# =============================================================================

# Eigenvalues (decreasing) of a symmetric positive semi-definite matrix M.
.eig_desc <- function(M) {
  sort(eigen(M, symmetric = TRUE, only.values = TRUE)$values, decreasing = TRUE)
}

# sqrt(lambda_max / lambda_min) from a vector of eigenvalues. When the matrix
# is exactly singular, the smallest eigenvalue is computed as floating-point
# noise around zero, with either sign. Any value not larger than the usual
# numerical-rank tolerance is therefore treated as zero and the condition
# number is reported as Inf.
.cn_from_eigen <- function(ev) {
  tol <- length(ev) * max(ev) * .Machine$double.eps
  if (min(ev) <= tol) Inf else sqrt(max(ev) / min(ev))
}

# Divide each column of M by its Euclidean norm (unit-length scaling).
unit_length <- function(M) {
  sweep(M, 2L, sqrt(colSums(M^2)), "/")
}

# ---- CN_X : original design matrix, unit length ------------------------------
cn_X <- function(model) {
  X <- model.matrix(model)
  .cn_from_eigen(.eig_desc(crossprod(unit_length(X))))
}

# ---- CN_W (raw) : X'WX without any transformation ---------------------------
cn_raw <- function(model) {
  X  <- model.matrix(model)
  Xw <- X * sqrt(model$weights)              # W^(1/2) X
  .cn_from_eigen(.eig_desc(crossprod(Xw)))   # X'WX
}

# ---- CN_MP : MacKinnon and Puterman (1989) -----------------------------------
# Scale the columns of X (intercept included) to unit length, refit the GLM on
# X* (no additional intercept: the scaled constant column already plays that
# role) and compute CN on the information matrix X*'W X* of the refit.
cn_MP <- function(model) {
  X     <- model.matrix(model)
  X_ul  <- unit_length(X)
  fit   <- suppressWarnings(
    glm.fit(X_ul, model$y, family = model$family,
            weights = model$prior.weights, offset = model$offset)
  )
  Xw <- X_ul * sqrt(fit$weights)
  .cn_from_eigen(.eig_desc(crossprod(Xw)))
}

# ---- CN_WS : Weissfeld and Sereika (1991) ------------------------------------
# I_WS = S X'WX S, S = diag(X'WX)^(-1/2). Unit diagonal; intercept retained.
cn_WS <- function(model) {
  X    <- model.matrix(model)
  Xw   <- X * sqrt(model$weights)
  info <- crossprod(Xw)                      # X'WX at convergence
  S    <- diag(1 / sqrt(diag(info)), nrow = ncol(info))
  .cn_from_eigen(.eig_desc(S %*% info %*% S))
}

# ---- CN_OZ : Ozkale (2021) ---------------------------------------------------
# Weights from the fitted model, intercept column excluded, then centering and
# unit-length scaling of the weighted regressors.
cn_OZ <- function(model) {
  X  <- model.matrix(model)
  X  <- X[, colnames(X) != "(Intercept)", drop = FALSE]
  Xw <- X * sqrt(model$weights)
  Xc <- sweep(Xw, 2L, colMeans(Xw), "-")
  .cn_from_eigen(.eig_desc(crossprod(unit_length(Xc))))
}

# All five diagnostics for one fitted GLM, as a named numeric vector.
cn_all <- function(model) {
  c(CN_X  = cn_X(model),
    CN_W  = cn_raw(model),
    CN_MP = cn_MP(model),
    CN_WS = cn_WS(model),
    CN_OZ = cn_OZ(model))
}
