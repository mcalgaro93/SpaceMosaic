# Calculate global Moran statistics for all genes in one patch.
#
# residuals is cells x genes; W is the shared sparse cells x cells graph.
# getMoranGlobal has already validated the inputs and selected the inference
# method. ols is NULL for descriptive/permutation mode, or contains the shared
# OLS null moments, residual degrees of freedom and design basis Q.
#
# Work on at most block_size genes at a time: matrix operations replace the
# per-gene loop without allocating centered values and lags for every gene at
# once. No genes x genes crossproduct or dense copy of W is needed.
# The returned vectors follow the original column order of residuals.
.moranBlockStats <- function(residuals, W, ols = NULL, n_permutations = 0L,
                             alternative = "greater", s0 = NULL,
                             block_size = 256L) {
  n <- nrow(residuals)
  g <- ncol(residuals)
  # Allocate output once. Uncomputable entries keep NA statistics; status
  # records why. OLS variance is shared across genes, including invalid ones.
  result <- list(
    observed = rep(NA_real_, g), expected = rep(NA_real_, g),
    p_value = rep(NA_real_, g),
    variance = rep(if (is.null(ols)) NA_real_ else ols$variance, g),
    status = rep("ok", g)
  )
  # No graph is supplied for patches too small to calculate Moran's I.
  if (n < 3L) {
    result$status[] <- "fewer than three cells"
    return(result)
  }
  if (is.null(s0)) s0 <- sum(W)

  for (start in seq.int(1L, g, by = block_size)) {
    # idx always refers to columns in the ORIGINAL residual matrix. Filtering
    # idx and values together keeps the remaining columns aligned with output.
    idx <- seq.int(start, min(start + block_size - 1L, g))
    values <- residuals[, idx, drop = FALSE]
    # A non-finite value invalidates the whole gene within this patch. Do not
    # drop individual cells: that would change the shared spatial graph.
    finite <- colSums(!is.finite(values)) == 0L
    result$status[idx[!finite]] <- "non-finite residuals"
    idx <- idx[finite]
    if (length(idx) == 0L) next
    values <- values[, finite, drop = FALSE]
    # Compare directly with the first cell to detect exact constants before
    # centering. This avoids classifying a constant via rounding in its mean.
    constant <- colSums(values != rep(values[1L, ], each = n)) == 0L
    result$status[idx[constant]] <- "constant residuals"
    idx <- idx[!constant]
    if (length(idx) == 0L) next
    values <- values[, !constant, drop = FALSE]

    if (n_permutations > 0L) {
      # Permutations deliberately retain the scalar calculation in input gene
      # order. Changing the sampling order or rounding of observed statistics
      # could change seeded p-values, especially when statistics are tied.
      # Invalid genes do not consume random draws. The caller ensures OLS and
      # permutations cannot be requested together.
      for (j in seq_along(idx)) {
        test <- .moranPermutationTest(values[, j], W, n_permutations,
                                       alternative, s0 = s0)
        result$observed[idx[j]] <- test$observed
        result$expected[idx[j]] <- test$expected
        result$p_value[idx[j]] <- test$p_value
      }
      next
    }

    # Center each gene separately. z and lag both have cells x valid_genes
    # dimensions, and W %*% z calculates all spatial lags in one sparse product.
    z <- sweep(values, 2L, colMeans(values), "-")
    denominator <- colSums(z * z)
    lag <- W %*% z
    # Per gene: I = (n / S0) * sum(z * Wz) / sum(z^2). Element-wise
    # multiplication followed by column sums avoids a genes x genes product.
    result$observed[idx] <- as.numeric(
      (n / s0) * Matrix::colSums(z * lag) / denominator
    )
    # With no model correction and no permutations, return descriptive
    # statistics only: use the permutation expectation and leave p-values NA.
    if (is.null(ols)) {
      result$expected[idx] <- -1 / (n - 1)
      next
    }

    # OLS moments depend on the graph and design, not on gene expression.
    # They were calculated once for the patch by .moranOLSMoments(). Keep the
    # observed statistic even if the model does not permit an inferential test.
    result$expected[idx] <- ols$expected
    if (ols$df <= 0L) {
      result$status[idx] <- "no residual degrees of freedom"
      next
    }
    # Genuine OLS residuals are orthogonal to the design's fitted subspace:
    # Q' e should be zero. Compare projection norm with residual norm using a
    # relative tolerance. Use the ORIGINAL values, so centering cannot hide an
    # incompatible intercept component. crossprod gives rank(X) x valid_genes.
    incompatible <- sqrt(colSums(crossprod(ols$Q, values)^2)) >
      1e-7 * sqrt(colSums(values * values))
    result$status[idx[incompatible]] <- "residuals incompatible with design"
    idx <- idx[!incompatible]
    # For example, a complete graph gives a constant global Moran statistic.
    # Its zero null variance cannot be used to standardize a test statistic.
    if (ols$variance == 0) {
      result$status[idx] <- "zero null variance"
      next
    }
    # Evaluate normal-tail approximations together for all compatible genes.
    # Exact Gaussian null moments do not make these normal p-values exact.
    statistic <- (result$observed[idx] - ols$expected) / sqrt(ols$variance)
    result$p_value[idx] <- switch(
      alternative,
      greater = stats::pnorm(statistic, lower.tail = FALSE),
      less = stats::pnorm(statistic),
      two.sided = 2 * stats::pnorm(abs(statistic), lower.tail = FALSE)
    )
  }
  result
}
