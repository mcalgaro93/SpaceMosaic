#' Calculate local Moran diagnostics for regression residuals
#'
#' Build the same symmetric binary within-patch k-nearest-neighbor graphs as
#' [getMoranGlobal()] and return cell-level quantities for Moran scatterplots
#' and spatial maps. A vector describes one gene; a cells by genes matrix
#' describes multiple genes. By default the calculation is descriptive;
#' analytical OLS inference can be requested explicitly.
#'
#' @inheritParams getMoranGlobal
#' @param inference_method Inference method: `"none"` (default) returns only
#'   descriptive diagnostics; `"ols"` adds analytical local null moments and
#'   p-values from a normal approximation, conditional on the fitted design.
#' @param alternative Direction of the local alternative: `"two.sided"`
#'   (default), `"greater"`, or `"less"`. Bilateral testing includes both
#'   concordant and discordant local associations.
#' @param p_adjust_method Method passed to [stats::p.adjust()], or `"none"`.
#'   Default `"BH"`. Adjustment covers valid cell-gene tests in this call.
#' @param adjustment_scope Multiple-testing family: `"global"` (default) pools
#'   all cells and genes; `"patch"` adjusts separately per patch; `"gene"`
#'   adjusts separately per gene across its cells and patches.
#' @param verbose Logical; report the workload and show progress over patches.
#'
#' @details
#' With `inference_method = "ols"`, supply the same predictor data frame `df`
#' used in [patchDE()]. A model matrix with an intercept is reconstructed per
#' patch. Null moments are exact for independent Gaussian errors with common
#' variance, conditional on that design.
#'
#' For the unscaled `local_i`, let X be the design matrix, P = I - QQ' the
#' residual projection, and Q an orthonormal basis of the columns of X.
#' With nu = n - rank(X), define a = diag(P), b = diag(PW), c = diag(WPW).
#' The null expectation is n*b/nu and variance is
#' n^2/(nu*(nu+2)) * (a*c + (1-2/nu)*b^2).
#' Multiply expectation by n/S0 and variance by (n/S0)^2 to obtain moments
#' of `local_i_scaled`; its z-scores and p-values are unchanged.
#'
#' Within each gene and patch, write the residual vector as `r` and its
#' centered values as `z = r - mean(r)`, exactly as in [getMoranGlobal()].
#' Let `W` be the symmetric binary spatial weights matrix, `S0 = sum(W)` and
#' `m2 = sum(z^2) / n`. The local statistic is
#' \deqn{\mathbf{I}_{\mathrm{local}} =
#'   \frac{n}{\mathbf{z}^{\top}\mathbf{z}}
#'   [\mathbf{z} \odot (W\mathbf{z})],}
#' where \eqn{\odot} denotes element-wise multiplication. Equivalently,
#' \eqn{I_i^{\mathrm{local}} = z_i (W\mathbf{z})_i / m_2}.
#' The returned quantities are:
#' \describe{
#'   \item{`residual_centered`}{`z`, the residual minus its within-patch mean.}
#'   \item{`lag_centered`}{`W %*% z`, the sum of centered residuals of linked
#'     cells. Note that binary weights are not normalized by row, so this is not a
#'     neighbor average.}
#'   \item{`local_i`}{`z * lag_centered / m2`, local Moran's I 
#'     (this corresponds to the `mlvar = TRUE` convention in `spdep`).}
#'   \item{`local_i_scaled`}{`(n / S0) * local_i`, local contributions whose
#'     within-patch mean equals observed global Moran's I. This adjusts for the
#'     mean number of graph neighbors, but does not remove differences in graph
#'     geometry or restrict values to the interval from -1 to 1.}
#'   \item{`lag_scaled`}{`(n / S0) * lag_centered`. A scatterplot with
#'     `residual_centered` on the x-axis and `lag_scaled` on the y-axis has a
#'     regression slope through the origin equal to the observed global
#'     Moran's I.}
#'   \item{`quadrant`}{`"High-High"`, `"Low-Low"`, `"High-Low"`, or
#'     `"Low-High"`, using the signs of `residual_centered` and `lag_centered`.
#'     Cells exactly on either zero axis have a missing quadrant. These labels
#'     describe signs, not statistical significance.}
#' }
#'
#' The local statistics satisfy `sum(local_i) / S0 = I_global`. Global Moran's
#' I also equals `mean(local_i_scaled)` and can be recovered as
#' `sum(residual_centered * lag_scaled) / sum(residual_centered^2)`.
#'
#' A graph is built once per patch and reused across genes. Subset genes and
#' cells before calling this function to limit the size of its cell-level
#' output. Subsetting cells changes the graph: retain every cell of a selected
#' patch to reproduce the corresponding [getMoranGlobal()] result.
#'
#' Complete graphs are flagged by `complete_graph = TRUE` even when they arise
#' through symmetrization. Their calculations have status `"ok"`, but global
#' Moran's I cannot distinguish spatial arrangements on a complete graph.
#'
#' @return A data frame with one row per input cell and gene, ordered by gene
#'   and then original cell position. Columns include `cell_index` (input row
#'   number), `cell_id` (residual row names, coordinate row names, or input row
#'   numbers as character strings), `patch`, `gene`, `x`, `y`, `n_cells`,
#'   `residual`, `residual_centered`, `lag_centered`, `lag_scaled`, `local_i`,
#'   `local_i_scaled`, `quadrant`, `k`, `effective_k`, `complete_graph`,
#'   and `status`. Additional columns are `expected`, `variance`, `z_score`,
#'   `p_value`, `p_adjusted`, `inference_status`, `inference_method` and
#'   `alternative`. Moments refer to `local_i`, not `local_i_scaled`.
#'   With no inference, moments and p-values are NA and `inference_status` is
#'   `"not requested"`. With OLS, it is `"ok"` for tested cells or explains
#'   unavailable tests (zero null variance, no residual degrees of freedom,
#'   residuals incompatible with the design, or an invalid descriptive input).
#'   `status` remains the descriptive status, so inference failures do not
#'   prevent plotting valid local statistics. Variances depend only on the
#'   design and graph and may be returned even for invalid residual vectors.
#'
#'   Unassigned cells are retained with status `"unassigned cell"`. Patch-gene
#'   combinations with fewer than three cells, non-finite residuals or constant
#'   residuals use the same statuses as [getMoranGlobal()]. Their calculated
#'   quantities and quadrants are missing; original residuals and coordinates
#'   are preserved. All cells of a non-finite patch-gene combination are flagged
#'   rather than dropping individual cells and changing its graph.
#'
#' @inheritParams getMoranGlobal
#' @seealso [getMoranGlobal()], [plotMoranResiduals()], [plotMoranLocal()], [plotMoranQuadrants()],
#'   [plotMoranScatter()]
#' @examples
#' xy <- cbind(x = c(0, 1, 3, 7), y = rep(0, 4))
#' residuals <- c(-3, -1, 1, 3)
#' local <- getMoranLocal(residuals, xy, k = 1, verbose = FALSE)
#' global <- getMoranGlobal(residuals, xy, k = 1, verbose = FALSE)
#' with(local, sum(residual_centered * lag_scaled) / sum(residual_centered^2))
#' mean(local$local_i_scaled)
#' global$observed
#' plot(local$residual_centered, local$lag_scaled,
#'      xlab = "Centered residual", ylab = "Globally scaled spatial lag")
#' abline(a = 0, b = global$observed)
#' df <- data.frame(x = 1:12)
#' fit <- stats::lm(sin(1:12) ~ ., data = df)
#' getMoranLocal(fit$residuals, cbind(1:12, 0), k = 2,
#'               inference_method = "ols", df = df, verbose = FALSE)
#' @export
getMoranLocal <- function(residuals, xy, patch = NULL, k = 10L,
                          inference_method = c("none", "ols"),
                          alternative = c("two.sided", "greater", "less"),
                          p_adjust_method = "BH",
                          adjustment_scope = c("global", "patch", "gene"),
                          verbose = TRUE, df = NULL,
                          BPPARAM = BiocParallel::SerialParam()) {
  # Preserve vector names before the shared preparation converts to a matrix.
  cell_ids <- if (is.null(dim(residuals))) names(residuals) else rownames(residuals)
  inputs <- .prepareMoranInputs(residuals, xy, patch, k, verbose)
  residuals <- inputs$residuals
  patch <- as.character(inputs$patch)
  patch[is.na(inputs$patch)] <- NA_character_
  k <- inputs$k
  n <- nrow(residuals)
  if (is.null(cell_ids)) cell_ids <- rownames(xy)
  if (is.null(cell_ids)) cell_ids <- as.character(seq_len(n))

  inference_method <- match.arg(inference_method)
  alternative <- match.arg(alternative)
  adjustment_scope <- match.arg(adjustment_scope)
  if (!is.character(p_adjust_method) || length(p_adjust_method) != 1L ||
      !p_adjust_method %in% c("none", stats::p.adjust.methods)) {
    stop("p_adjust_method must be 'none' or a method supported by p.adjust().")
  }
  if (inference_method == "ols") {
    if (!is.data.frame(df) || nrow(df) != n) {
      stop("df must be a data frame with one row per observation.")
    }
  } else if (!is.null(df)) {
    stop("df is only used when inference_method = 'ols'.")
  }

  patch_names <- inputs$patch_names
  if (anyNA(patch)) patch_names <- c(patch_names, NA_character_)

  if (verbose) {
    cli::cli_alert_info(sprintf(
      "getMoranLocal: %d cells x %d genes = %s cell-gene rows.",
      n, ncol(residuals),
      format(as.double(n) * ncol(residuals), big.mark = ",", trim = TRUE)
    ))
    cli::cli_alert_info(if (inference_method == "ols") {
      "Mode: analytical OLS inference (normal approximation)."
    } else "Mode: descriptive (no local tests).")
  }

  analyze_patch <- function(patch_name) {
    patch_results <- vector("list", ncol(residuals))
    unassigned <- is.na(patch_name)
    cell_index <- if (unassigned) which(is.na(patch)) else which(patch == patch_name)
    n_cells <- length(cell_index)
    W <- NULL
    effective_k <- NA_integer_
    complete_graph <- NA
    if (!unassigned && n_cells >= 3L) {
      W <- .buildContiguityGraph(xy[cell_index, , drop = FALSE], k = k)
      effective_k <- min(k, n_cells - 1L)
      s0 <- sum(W)
      complete_graph <- s0 == as.double(n_cells) * (n_cells - 1L)
    }

    # One vector of null moments per patch, reused across genes.
    ols <- if (inference_method == "ols" && !is.null(W)) {
      .moranLocalOLSMoments(W, .moranOLSDesign(df[cell_index, , drop = FALSE]))
    } else NULL

    for (gene_index in seq_len(ncol(residuals))) {
      values <- residuals[cell_index, gene_index]
      status <- "ok"
      if (unassigned) {
        status <- "unassigned cell"
      } else if (n_cells < 3L) {
        status <- "fewer than three cells"
      } else if (any(!is.finite(values))) {
        status <- "non-finite residuals"
      } else if (all(values == values[1L])) {
        status <- "constant residuals"
      }

      z <- lag_centered <- lag_scaled <- local_i <- local_i_scaled <- rep(NA_real_, n_cells)
      quadrant <- rep(NA_character_, n_cells)
      if (status == "ok") {
        prepared <- .prepareMoran(values, W, s0 = s0)
        z <- prepared$z
        m2 <- sum(z^2) / n_cells
        lag_centered <- as.numeric(W %*% z)
        lag_scaled <- (n_cells / s0) * lag_centered
        local_i <- z * lag_centered / m2
        local_i_scaled <- (n_cells / s0) * local_i
        quadrant[z > 0 & lag_centered > 0] <- "High-High"
        quadrant[z < 0 & lag_centered < 0] <- "Low-Low"
        quadrant[z > 0 & lag_centered < 0] <- "High-Low"
        quadrant[z < 0 & lag_centered > 0] <- "Low-High"
      }

      expected <- z_score <- p_value <- rep(NA_real_, n_cells)
      variance <- if (is.null(ols)) rep(NA_real_, n_cells) else ols$variance
      inference_status <- rep("not requested", n_cells)
      if (inference_method == "ols") {
        inference_status[] <- status
        if (status == "ok") {
          expected <- ols$expected
          if (ols$df <= 0L) {
            inference_status[] <- "no residual degrees of freedom"
          } else if (sqrt(sum(crossprod(ols$Q, values)^2)) >
                     1e-7 * sqrt(sum(values^2))) {
            inference_status[] <- "residuals incompatible with design"
          } else {
            inference_status[variance == 0] <- "zero null variance"
            testable <- inference_status == "ok"
            z_score[testable] <- (local_i[testable] - expected[testable]) /
              sqrt(variance[testable])
            p_value[testable] <- switch(
              alternative,
              greater = stats::pnorm(z_score[testable], lower.tail = FALSE),
              less = stats::pnorm(z_score[testable]),
              two.sided = 2 * stats::pnorm(abs(z_score[testable]), lower.tail = FALSE)
            )
          }
        }
      }

      patch_results[[gene_index]] <- data.frame(
        cell_index = cell_index, cell_id = cell_ids[cell_index],
        patch = patch_name, gene = colnames(residuals)[gene_index],
        x = xy[cell_index, 1], y = xy[cell_index, 2],
        n_cells = if (unassigned) NA_integer_ else n_cells,
        residual = values, residual_centered = z, lag_centered = lag_centered,
        lag_scaled = lag_scaled, local_i = local_i, local_i_scaled = local_i_scaled,
        quadrant = quadrant, expected = expected, variance = variance,
        z_score = z_score, p_value = p_value, p_adjusted = NA_real_,
        status = status, inference_status = inference_status,
        inference_method = inference_method, alternative = alternative,
        k = k, effective_k = effective_k, complete_graph = complete_graph,
        stringsAsFactors = FALSE
      )
    }
    do.call(rbind, patch_results)
  }

  results <- .moranApplyPatches(patch_names, analyze_patch, BPPARAM, verbose,
                               "Local Moran diagnostics")
  out <- do.call(rbind, results)
  out <- out[order(match(out$gene, colnames(residuals)), out$cell_index), ]
  rownames(out) <- NULL
  out$p_adjusted <- .adjustMoranPValues(out$p_value, patch = out$patch,
    gene = out$gene, method = p_adjust_method, scope = adjustment_scope)
  out
}
