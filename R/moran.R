#' Calculate global Moran's I for regression residuals
#'
#' Build a symmetric binary k-nearest-neighbor graph within each patch and
#' calculate global Moran's I for the supplied residuals. Optionally, obtain
#' p-values using random permutations or an analytical OLS correction. A vector
#' performs one calculation; a cells by genes matrix performs one calculation
#' per gene and patch. Residuals may come from [patchDE()] with
#' `return_residuals = TRUE`, from [hastyDE()], or from any other fitted model.
#'
#' Moran's I measures whether observations connected in the spatial graph tend
#' to have similar values. Values larger than expected indicate that similar
#' residuals cluster in space; values smaller than expected indicate that
#' neighboring residuals tend to be dissimilar. A value near its expectation
#' under random spatial arrangement provides little evidence of residual
#' spatial autocorrelation.
#'
#' Under random spatial arrangement, the finite-sample expectation is
#' `-1 / (n - 1)`, where `n` is the number of cells in the patch. This is
#' the permutation reference, not generally the expectation for fitted
#' regression residuals. For OLS inference, `expected` instead contains the
#' model-corrected reference described below.
#' For descriptive screening of positive autocorrelation in patches with at
#' least 50 observations, values between the expectation and 0.1 often indicate
#' little residual structure, values from 0.1 to 0.3 indicate weak structure,
#' and values above 0.3 warrant inspection of residual maps and
#' model-sensitivity analyses. Values substantially below the expectation may
#' indicate negative spatial structure and also warrant inspection. These
#' ranges are diagnostic guides, not inferential thresholds: interpretation
#' also depends on patch geometry and the spatial weights graph.
#'
#' By default, `inference_method = "permutation"` with `n_permutations = 0`
#' calculates Moran's I descriptively and
#' returns missing raw and adjusted p-values. With a positive number of
#' permutations, the observed statistic is compared with statistics obtained
#' by randomly permuting the residuals while keeping the spatial graph fixed.
#' The empirical p-value is `(b + 1) / (n_permutations + 1)`, where `b` is the
#' number of permuted statistics at least as extreme as the observed one. Thus,
#' the smallest attainable p-value is `1 / (n_permutations + 1)`.
#'
#' @param residuals Numeric vector with one residual per observation, or a
#'   numeric matrix with observations in rows and genes in columns.
#' @param xy Numeric matrix with two columns containing spatial coordinates.
#'   Rows must be in the same order as `residuals`.
#' @param patch Optional vector of patch IDs, with one value per observation.
#'   Moran's I is calculated independently within each non-missing patch. NULL
#'   treats all observations as a single patch named `"all"`.
#' @param k Number of nearest neighbors used to construct the graph. If `k` is
#'   not smaller than the number of observations, it is reduced to `n - 1` with
#'   a warning. Default 10.
#' @param inference_method Inference method: `"permutation"` (default) retains the
#'   descriptive/permutation calculation controlled by `n_permutations`;
#'   `"ols"` uses analytical moments corrected for an OLS regression and
#'   approximate normal p-values. Additional model types require their own
#'   correction.
#' @param n_permutations Non-negative integer giving the number of random
#'   permutations used to calculate the empirical p-value. Use 0 for a
#'   descriptive calculation without p-values. Default 0.
#' @param alternative Direction of the alternative hypothesis: `"greater"`
#'   tests for positive spatial autocorrelation, `"less"` for negative spatial
#'   autocorrelation, and `"two.sided"` for either direction. Used only when
#'   permutation or OLS inference is requested.
#' @param p_adjust_method Method passed to [stats::p.adjust()] for multiple-test
#'   correction. Use `"none"` to leave p-values unadjusted. This has no effect
#'   when inference is not requested. Default `"BH"`.
#' @param adjustment_scope Scope of the multiple-test correction: `"global"`
#'   across every gene-patch test, `"patch"` separately within each patch, or
#'   `"gene"` separately within each gene. Default `"global"`.
#' @param df Data frame of predictors used for the fitted regression, with
#'   rows aligned to `residuals`, as in [patchDE()]. Required for
#'   `inference_method = "ols"`; otherwise must be NULL. Within each patch,
#'   the model matrix is constructed with `~ .`, including an intercept.
#'   Use the same predictor values, factor levels and contrasts as in the fit.
#'   An empty data frame with one row per observation specifies an intercept-only
#'   model. Rank-deficient designs use their effective rank.
#' @param BPPARAM A [BiocParallel::BiocParallelParam] object controlling
#'   patch-level parallelization. Default serial execution. Set `RNGseed` in
#'   this object for reproducible permutations; `set.seed()` alone does not
#'   control the BiocParallel random streams.
#' @param verbose Logical; show the number of gene-patch combinations, the
#'   permutation workload, and a progress bar over patches. Default TRUE.
#'
#' @return A data frame with one row per gene and patch. Columns are ordered
#'   as follows:
#'   \describe{
#'     \item{`patch`, `gene`, `n_cells`}{Identifiers and patch size.}
#'     \item{`observed`, `expected`, `variance`}{Observed Moran's I and its null
#'       expectation and variance. The variance is analytical for OLS and `NA`
#'       for descriptive/permutation calculations.}
#'     \item{`p_value`, `p_adjusted`, `status`}{Raw and adjusted p-values and
#'       calculation status. P-values are `NA` in descriptive mode.}
#'     \item{`inference_method`, `alternative`, `n_permutations`}{Inference
#'       settings.}
#'     \item{`k`, `effective_k`}{Requested and effective graph settings.}
#'   }
#'   A status of `"ok"` indicates a completed calculation; non-testable inputs
#'   such as constant or non-finite residuals return missing statistics with
#'   an explanatory status rather than stopping the remaining calculations.
#'
#' @details
#' Write the residual vector within one gene and patch as `r` and its centered
#' values as `z = r - mean(r)`. The spatial weights matrix `W` is symmetric and
#' binary, with `S0 = sum(W)`. Descriptive and analytical OLS calculations
#' process genes in blocks of 256 using sparse matrix multiplication.
#' Permutation tests retain gene order and seeded reproducibility. Global
#' Moran's I is
#' \deqn{I_{\mathrm{global}} = \frac{n}{S_0}
#'   \frac{\mathbf{z}^{\top} W\mathbf{z}}{\mathbf{z}^{\top}\mathbf{z}}.}
#'
#' For `inference_method = "ols"`, moments are calculated once per patch using the
#' design matrix and spatial graph. They are exact under independent Gaussian
#' errors of common variance, conditional on the design. Normal p-values are
#' approximate. No permutations are performed and `n_permutations` must be zero. 
#' The null expectation generally differs from `-1 / (n - 1)`: fitting the 
#' regression induces dependence among residuals, even when the underlying 
#' errors are independent. With design matrix \eqn{X}, effective rank \eqn{p}, 
#' \eqn{\nu = n-p} and \eqn{P = I_n - X(X^\top X)^{-1}X^\top} (or the equivalent orthogonal
#' projection for a rank-deficient design), the corrected expectation is
#' \deqn{E_0[I \mid X] = \frac{n}{S_0}
#'   \frac{\operatorname{tr}(PW)}{\nu}.}
#' The corrected variance is
#' \deqn{\operatorname{Var}_0(I \mid X) =
#'   \left(\frac{n}{S_0}\right)^2 \frac{2}{\nu(\nu+2)}
#'   \left[\operatorname{tr}(PWPW) -
#'   \frac{\operatorname{tr}(PW)^2}{\nu}\right].}
#' With an intercept-only model, the expectation reduces to `-1 / (n - 1)`.
#' The returned `expected` column reports the expectation for the chosen inference 
#' method. It is the reference used for the corresponding p-value.
#'
#' @references Cliff, A. D. and Ord, J. K. (1981). Spatial Processes. Pion,
#'   p. 203.
#'
#' @seealso [getMoranLocal()] for cell-level lag and local Moran diagnostics.
#'
#' @examples
#' xy <- cbind(x = 1:5, y = rep(0, 5))
#' residuals <- c(-2, -1, 0, 1, 2)
#' # Descriptive Moran's I (the default)
#' getMoranGlobal(residuals, xy, k = 2)
#'
#' # Request permutation-based inference explicitly
#' getMoranGlobal(residuals, xy, k = 2, n_permutations = 19,
#'   BPPARAM = BiocParallel::SerialParam(RNGseed = 1))
#'
#' # Supply the same predictor data frame used for fitting
#' df <- data.frame(treatment = rep(0:1, 5))
#' fit <- stats::lm(sin(1:10) ~ ., data = df)
#' getMoranGlobal(fit$residuals, cbind(1:10, 0), k = 2,
#'                inference_method = "ols", df = df)
#'
#' @export
getMoranGlobal <- function(residuals, xy, patch = NULL, k = 10L,
                      inference_method = c("permutation", "ols"),
                      n_permutations = 0L,
                      alternative = c("greater", "less", "two.sided"),
                      p_adjust_method = "BH",
                      adjustment_scope = c("global", "patch", "gene"),
                      verbose = TRUE, df = NULL,
                      BPPARAM = BiocParallel::SerialParam()) {
  inputs <- .prepareMoranInputs(residuals, xy, patch, k, verbose)
  residuals <- inputs$residuals
  patch <- inputs$patch
  k <- inputs$k
  patch_names <- inputs$patch_names

  if (length(n_permutations) != 1L || !is.numeric(n_permutations) ||
      !is.finite(n_permutations) || n_permutations < 0 ||
      n_permutations != floor(n_permutations)) {
    stop("n_permutations must be a non-negative integer.")
  }
  n_permutations <- as.integer(n_permutations)

  inference_method <- match.arg(inference_method)
  if (inference_method == "ols") {
    if (n_permutations > 0L) {
      stop("n_permutations must be 0 when inference_method = 'ols'.")
    }
    if (!is.data.frame(df) || nrow(df) != nrow(residuals)) {
      stop("df must be a data frame with one row per observation.")
    }
  } else if (!is.null(df)) {
    stop("df is only used when inference_method = 'ols'.")
  }

  alternative <- match.arg(alternative)
  adjustment_scope <- match.arg(adjustment_scope)
  if (!is.character(p_adjust_method) || length(p_adjust_method) != 1L ||
      !p_adjust_method %in% c("none", stats::p.adjust.methods)) {
    stop("p_adjust_method must be 'none' or a method supported by p.adjust().")
  }

  if (verbose) {
    n_patches <- length(patch_names)
    n_genes <- ncol(residuals)
    n_combinations <- n_patches * n_genes
    patch_label <- if (n_patches == 1L) "patch" else "patches"
    gene_label <- if (n_genes == 1L) "gene" else "genes"
    combination_label <- if (n_combinations == 1L) {
      "gene-patch combination"
    } else {
      "gene-patch combinations"
    }
    cli::cli_alert_info(sprintf(
      "getMoranGlobal: %d %s x %d %s = %d %s.",
      n_patches, patch_label, n_genes, gene_label,
      n_combinations, combination_label
    ))
    if (inference_method == "ols") {
      cli::cli_alert_info("Mode: analytical OLS inference.")
    } else if (n_permutations == 0L) {
      cli::cli_alert_info("Mode: descriptive (no permutations).")
    } else {
      max_permuted <- as.double(n_combinations) * n_permutations
      cli::cli_alert_info(sprintf(
        "Mode: %d permutations per combination (up to %s permuted statistics).",
        n_permutations,
        format(max_permuted, big.mark = ",", scientific = FALSE, trim = TRUE)
      ))
    }
  }

  analyze_patch <- function(patch_name) {
    cell_index <- which(!is.na(patch) & as.character(patch) == patch_name)
    n_cells <- length(cell_index)
    patch_residuals <- residuals[cell_index, , drop = FALSE]

    # A graph cannot support global Moran's I with fewer than three nodes.
    if (n_cells >= 3L) {
      W <- .buildContiguityGraph(xy[cell_index, , drop = FALSE], k = k)
      effective_k <- min(k, n_cells - 1L)
      s0 <- sum(W)
    } else {
      W <- NULL
      effective_k <- NA_integer_
      s0 <- NULL
    }

    # Prepare model-specific quantities once, shared by every gene in a patch.
    ols <- if (inference_method == "ols" && n_cells >= 3L) {
      design <- .moranOLSDesign(df[cell_index, , drop = FALSE])
      .moranOLSMoments(W, design)
    } else NULL

    statistics <- .moranBlockStats(
      patch_residuals, W, ols = ols,
      n_permutations = n_permutations, alternative = alternative, s0 = s0
    )
    data.frame(
      patch = patch_name,
      gene = colnames(residuals),
      n_cells = n_cells,
      observed = statistics$observed,
      expected = statistics$expected,
      variance = statistics$variance,
      p_value = statistics$p_value,
      p_adjusted = NA_real_,
      status = statistics$status,
      inference_method = inference_method,
      alternative = alternative,
      n_permutations = n_permutations,
      k = k,
      effective_k = effective_k,
      stringsAsFactors = FALSE
    )
  }

  results <- .moranApplyPatches(patch_names, analyze_patch, BPPARAM, verbose,
                               "Moran diagnostics")
  out <- do.call(rbind, results)
  rownames(out) <- NULL
  out$p_adjusted <- .adjustMoranPValues(
    out$p_value,
    patch = out$patch,
    gene = out$gene,
    method = p_adjust_method,
    scope = adjustment_scope
  )
  out
}


#' Adjust p-values from multiple Moran tests
#'
#' Apply a multiple-testing correction globally or independently within each
#' patch or gene while preserving missing values from non-testable inputs.
#'
#' @param p Numeric vector of raw p-values.
#' @param patch,gene Character identifiers aligned with `p`.
#' @param method Adjustment method accepted by [stats::p.adjust()], or `"none"`.
#' @param scope One of `"global"`, `"patch"`, or `"gene"`.
#'
#' @return Numeric vector of adjusted p-values aligned with `p`.
#'
#' @noRd
.adjustMoranPValues <- function(p, patch, gene, method, scope) {
  if (method == "none") {
    return(p)
  }
  adjusted <- rep(NA_real_, length(p))
  groups <- switch(
    scope,
    global = rep("all", length(p)),
    patch = patch,
    gene = gene
  )
  for (group in unique(groups[!is.na(groups)])) {
    use <- !is.na(groups) & groups == group & !is.na(p)
    adjusted[use] <- stats::p.adjust(p[use], method = method)
  }
  adjusted
}


#' Calculate global Moran's I
#'
#' Internal helper that calculates global Moran's I for a numeric vector and a
#' user-supplied spatial weights matrix. The weights matrix is expected to be
#' symmetric, non-negative, and diagonal-free. Weight normalization is handled
#' by the usual `n / S0` factor, where `S0` is the sum of all weights.
#'
#' @param x Numeric vector containing one value per spatial observation.
#' @param W Square dense or sparse matrix of spatial weights. Its dimensions
#'   must match `length(x)`.
#'
#' @return A numeric scalar containing global Moran's I.
#'
#' @noRd
.moranI <- function(x, W) {
  moran_data <- .prepareMoran(x, W)

  .moranIFromCentered(
    z = moran_data$z,
    W = W,
    scale = moran_data$scale
  )
}


#' Prepare inputs for Moran's I calculations
#'
#' Validate the observations and spatial weights, then pre-compute the centered
#' observations and the constant scale factor shared by the observed statistic
#' and all its permutations.
#'
#' @inheritParams .moranI
#'
#' @return A list containing the centered values in `z` and the Moran scale
#'   factor in `scale`.
#'
#' @noRd
.prepareMoran <- function(x, W, s0 = NULL) {
  n <- length(x)

  if (!is.numeric(x) || n < 3L || any(!is.finite(x))) {
    stop("x must contain at least three finite numeric values.")
  }
  if (!is.matrix(W) && !inherits(W, "Matrix")) {
    stop("W must be a matrix or a Matrix object.")
  }
  if (nrow(W) != n || ncol(W) != n) {
    stop("W must be a square matrix matching length(x).")
  }
  if (is.null(s0)) {
    if (any(!is.finite(W))) {
      stop("W must contain only finite weights.")
    }
    if (any(W < 0)) {
      stop("W must contain non-negative weights.")
    }
    if (any(Matrix::diag(W) != 0)) {
      stop("W must have a zero diagonal.")
    }
    if (!isSymmetric(W)) {
      stop("W must be symmetric.")
    }
    s0 <- sum(W)
  }

  # Moran's I is calculated on values centered around their sample mean.
  z <- x - mean(x)
  denominator <- sum(z^2)
  if (denominator == 0) {
    stop("Moran's I is undefined for a constant vector.")
  }

  # S0 is the total weight in the spatial network. A zero value means that
  # none of the observations are connected.
  if (length(s0) != 1L || !is.finite(s0) || s0 <= 0) {
    stop("Moran's I is undefined when W has no edges.")
  }

  list(z = z, scale = n / (s0 * denominator))
}


#' Calculate Moran's I from pre-processed values
#'
#' Fast internal calculation used after validation and centering have already
#' been performed. Keeping the constant scale factor outside this helper avoids
#' recalculating unchanged quantities during permutation tests.
#'
#' @param z Centered numeric observation vector.
#' @inheritParams .moranI
#' @param scale Pre-computed value of `n / (S0 * sum(z^2))`.
#'
#' @return A numeric scalar containing global Moran's I.
#'
#' @noRd
.moranIFromCentered <- function(z, W, scale) {
  # Matrix multiplication preserves sparsity in W and avoids constructing the
  # dense outer product of all pairs of observations.
  numerator <- as.numeric(Matrix::crossprod(z, W %*% z))

  as.numeric(scale * numerator)
}


#' Permutation test for global Moran's I
#'
#' Calculate an empirical p-value by permuting the observations while keeping
#' the spatial weights fixed. Inputs and quantities that remain constant across
#' permutations are prepared only once.
#'
#' @inheritParams .moranI
#' @param n_permutations Non-negative integer giving the number of random
#'   permutations. A value of 0 skips permutation testing and returns a missing
#'   p-value. Default 999.
#' @param alternative Direction of the alternative hypothesis: `"greater"`,
#'   `"less"`, or `"two.sided"`.
#' @param s0 Optional pre-computed sum of weights. Used by batch calculations
#'   after the shared graph has already been validated.
#'
#' @return A list with the observed and expected Moran's I, the empirical
#'   p-value, the alternative hypothesis, and the number of permutations.
#'
#' @noRd
.moranPermutationTest <- function(x, W, n_permutations = 999L,
                                  alternative = c("greater", "less",
                                                  "two.sided"),
                                  s0 = NULL) {
  if (length(n_permutations) != 1L || !is.numeric(n_permutations) ||
      !is.finite(n_permutations) || n_permutations < 0 ||
      n_permutations != floor(n_permutations)) {
    stop("n_permutations must be a non-negative integer.")
  }
  alternative <- match.arg(alternative)
  n_permutations <- as.integer(n_permutations)

  moran_data <- .prepareMoran(x, W, s0 = s0)
  z <- moran_data$z
  scale <- moran_data$scale
  observed <- .moranIFromCentered(z, W, scale)

  expected <- -1 / (length(x) - 1)
  p_value <- NA_real_

  if (n_permutations > 0L) {
    # Permutation preserves the mean and sum of squared centered values, so only
    # the spatial cross-product needs to be recalculated on each iteration.
    simulated <- vapply(
      seq_len(n_permutations),
      function(i) .moranIFromCentered(sample(z), W, scale),
      numeric(1)
    )

    extreme <- switch(
      alternative,
      greater = simulated >= observed,
      less = simulated <= observed,
      two.sided = abs(simulated - expected) >= abs(observed - expected)
    )

    # Adding one to numerator and denominator prevents a zero Monte Carlo
    # p-value and includes the observed arrangement in the reference set.
    p_value <- (sum(extreme) + 1) / (n_permutations + 1)
  }

  list(
    observed = observed,
    expected = expected,
    p_value = p_value,
    alternative = alternative,
    n_permutations = n_permutations
  )
}


#' Prepare shared global and local Moran inputs
#'
#' @inheritParams getMoranGlobal
#' @return A list containing the residual matrix, patch assignments, effective
#'   requested k and non-missing patch identifiers.
#' @noRd
.prepareMoranInputs <- function(residuals, xy, patch, k, verbose) {
  if (is.numeric(residuals) && is.null(dim(residuals))) {
    residuals <- matrix(residuals, ncol = 1L)
    colnames(residuals) <- "residual"
  } else if (is.matrix(residuals)) {
    if (!is.numeric(residuals)) {
      stop("residuals must be a numeric vector or matrix.")
    }
    residuals <- as.matrix(residuals)
    if (is.null(colnames(residuals))) {
      colnames(residuals) <- paste0("gene_", seq_len(ncol(residuals)))
    }
  } else {
    stop("residuals must be a numeric vector or matrix.")
  }
  if (ncol(residuals) < 1L || anyDuplicated(colnames(residuals))) {
    stop("residuals must have at least one uniquely named column.")
  }
  if (!is.matrix(xy) || !is.numeric(xy) || ncol(xy) != 2L ||
      any(!is.finite(xy))) {
    stop("xy must be a numeric matrix with exactly two finite columns.")
  }
  if (nrow(residuals) != nrow(xy)) {
    stop("nrow(residuals) must equal nrow(xy).")
  }
  if (length(k) != 1L || !is.numeric(k) || !is.finite(k) || k < 1 ||
      k != floor(k)) {
    stop("k must be a positive integer.")
  }
  if (!is.logical(verbose) || length(verbose) != 1L || is.na(verbose)) {
    stop("verbose must be TRUE or FALSE.")
  }
  k <- as.integer(k)

  if (is.null(patch)) {
    patch <- rep("all", nrow(residuals))
  } else if (length(patch) != nrow(residuals)) {
    stop("length(patch) must equal nrow(residuals).")
  }
  patch_names <- unique(as.character(patch[!is.na(patch)]))
  if (length(patch_names) == 0L) {
    stop("patch must contain at least one non-missing patch ID.")
  }

  list(residuals = residuals, patch = patch, k = k, patch_names = patch_names)
}
