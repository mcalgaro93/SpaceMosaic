# Calculate Gaussian OLS null moments without forming the n x n residual
# projection matrix. Q spans the fitted design X, including the intercept.
.moranOLSMoments <- function(W, design) {
  prepared <- .prepareMoranOLS(W, design)
  n <- nrow(design)
  Q <- prepared$Q
  df <- prepared$df
  if (df <= 0L) {
    return(list(expected = NA_real_, variance = NA_real_, df = df, Q = Q))
  }
  AQ <- prepared$WQ
  B <- crossprod(Q, AQ)
  t1 <- sum(Matrix::diag(W)) - sum(diag(B))
  w2 <- sum(W * W)
  aq2 <- sum(AQ * AQ)
  b2 <- sum(B * B)
  t2 <- w2 - 2 * aq2 + b2
  dispersion <- t2 - t1^2 / df
  # Roundoff can leave a tiny positive or negative variance on degenerate
  # graphs (e.g. a complete graph, where Moran's I is constant).
  tolerance <- 100 * .Machine$double.eps * max(w2, 2 * aq2, b2, t1^2 / df)
  if (abs(dispersion) <= tolerance || df == 1L) dispersion <- 0
  if (dispersion < 0) stop("Numerically unstable OLS Moran variance.")
  scale <- n / sum(W)
  list(expected = scale * t1 / df,
       variance = scale^2 * 2 * dispersion / (df * (df + 2)),
       df = df, Q = Q)
}


# Reconstruct the same intercept and predictor coding used by patchDE.
.moranOLSDesign <- function(df) {
  design <- if (ncol(df) == 0L) {
    matrix(1, nrow = nrow(df), ncol = 1L)
  } else {
    frame <- stats::model.frame(~ ., data = df, na.action = stats::na.fail)
    stats::model.matrix(~ ., frame)
  }
  if (any(!is.finite(design))) stop("df must produce a finite OLS design.")
  design
}


# Shared preparation for global and local OLS moments. Retain only the fitted
# subspace, its effective rank and WQ; never construct the n x n projection P.
.prepareMoranOLS <- function(W, design) {
  n <- nrow(design)
  decomposition <- qr(design)
  p <- decomposition$rank
  Q <- qr.Q(decomposition)[, seq_len(p), drop = FALSE]
  if (sqrt(sum((rep(1, n) - Q %*% crossprod(Q, rep(1, n)))^2)) >
      1e-7 * sqrt(n)) {
    stop("OLS design must include an intercept in every patch.")
  }
  list(Q = Q, df = n - p, WQ = if (p < n) W %*% Q else NULL)
}


# Gaussian OLS null moments for local_i = n * r_i * (Wr)_i / sum(r^2).
# With P = I - QQ', let a = diag(P), b = diag(PW), c = diag(WPW).
# Spherical Gaussian residuals in nu = rank(P) dimensions give
# E[I_i] = n*b_i/nu and Var[I_i] = n^2/(nu*(nu+2)) *
# (a_i*c_i + (1-2/nu)*b_i^2). Each is a vector over cells, shared by genes.
.moranLocalOLSMoments <- function(W, design) {
  prepared <- .prepareMoranOLS(W, design)
  n <- nrow(design)
  nu <- prepared$df
  if (nu <= 0L) {
    return(list(expected = rep(NA_real_, n), variance = rep(NA_real_, n),
                df = nu, Q = prepared$Q))
  }
  Q <- prepared$Q
  WQ <- as.matrix(prepared$WQ)
  w2 <- as.numeric(Matrix::rowSums(W * W))
  a <- 1 - rowSums(Q * Q)
  b <- as.numeric(Matrix::diag(W)) - rowSums(Q * WQ)
  c <- w2 - rowSums(WQ * WQ)

  # Exact fits at individual cells, or a neighbor vector in the fitted
  # subspace, give zero local variance. Remove only cancellation roundoff.
  tolerance <- 100 * .Machine$double.eps
  a[abs(a) <= tolerance] <- 0
  c[abs(c) <= tolerance * pmax(w2, .Machine$double.xmin)] <- 0
  if (any(a < 0) || any(c < 0)) stop("Numerically unstable local OLS moments.")
  b[a == 0 | c == 0] <- 0
  variance <- n^2 / (nu * (nu + 2)) * (a * c + (1 - 2 / nu) * b^2)
  if (nu == 1L) variance[] <- 0
  if (any(variance < 0)) stop("Numerically unstable local OLS variance.")
  list(expected = n * b / nu, variance = variance, df = nu, Q = Q)
}
