#' Plot association and residual Moran p-values
#'
#' Compare evidence for an association with one predictor and residual spatial
#' autocorrelation. `plotMoranPPMigration()` connects matching gene-patch pairs
#' from two models, with arrows pointing to the second model.
#'
#' @param de,de_1,de_2 Results from [patchDE()] or [patchDE.spe()], with or
#'   without returned residuals. `de_1` and `de_2` supply the two models for migration.
#' @param moran,moran_1,moran_2 Data frames from [getMoranGlobal()] or
#'   [getMoranGlobal.spe()], containing one row per gene-patch pair and adjusted
#'   p-values. `moran_1` and `moran_2` supply the two migration inputs.
#' @param predictor Single coefficient name present in both DE results.
#' @param significance_level P-value cutoff in (0, 1), used for both axes.
#'   Default 0.05.
#' @param p_adjust_method Method passed to [stats::p.adjust()] for the DE
#'   p-values, across all genes and patches of the selected coefficient before
#'   matching or filtering. Default `"BH"`. Moran adjustments are retained
#'   exactly as supplied in `p_adjusted`.
#' @param model_labels Two character labels identifying model 1 and model 2.
#' @param color_by Color points by significance quadrant (default `"quadrant"`)
#'   or coefficient sign (`"effect_sign"`). Each point uses its own model's values.
#' @param annotate Logical; show compact counts for the two upper quadrants
#'   in models 1 and 2, and the number of pairs moving from Association + /
#'   Moran + to Association + / Moran -. Default TRUE.
#' @param display_cap Optional upper limit for both displayed negative-log10
#'   scores. NULL (default) shows the full range. A finite number greater than
#'   `-log10(significance_level)` caps coordinates and marks capped points with
#'   triangles. Original scores, p-values, quadrants and counts are retained.
#'
#' @details
#' The horizontal axis is `-log10(p_adjusted)` for residual Moran's I; the
#' vertical axis is the corresponding score for the selected association.
#' Default colors are green for Association + / Moran -, red for Association + /
#' Moran +, orange for Association - / Moran + and grey for Association - /
#' Moran -. Here + means an adjusted p-value strictly below `significance_level`,
#' not a positive coefficient; - includes equality with the cutoff. These
#' categories describe detected significance, not the presence or absence of
#' spatial dependence. With `color_by = "effect_sign"`, colors instead show
#' positive, negative and zero coefficients.
#' Migration opacity distinguishes associations that remain, become, or cease
#' to be significant. Open circles denote model 1 and filled points model 2,
#' with small grey arrows pointing from 1 to 2 only for pairs with a significant
#' association in at least one model. All other pairs remain as background points.
#' In annotations, A denotes association and M denotes Moran significance.
#' The first two lines show quadrant totals in model 1 and model 2; the third
#' counts actual paired transitions, not a difference between totals. It does not
#' establish that the second model is better specified. Zero p-values use
#' `.Machine$double.xmin` for display only.
#'
#' Matching uses gene and patch identifiers, independently of row order.
#' Unmatched or non-testable pairs are omitted with a warning. Descriptive
#' Moran results without p-values cannot be plotted. Supply the complete DE
#' results to preserve the intended adjustment family; subset the returned
#' plot data only after adjustment.
#'
#' The models must compare the same coefficient, with the same coding and
#' scale, in the same patch partition. The caller must ensure partition
#' identity: matching patch names alone cannot establish this. Different
#' diagnostic graphs, including different `k`, are allowed. Each Moran input
#' must contain only one result per gene-patch pair; select one configuration
#' before plotting. Neither function fits models or rebuilds graphs.
#'
#' @return A `ggplot` object. Its `data` contains the matched pairs, coefficients,
#'   adjusted p-values and plotting scores, allowing additional layers or labels.
#'   Migration columns have suffixes `_1` and `_2`, including each model's
#'   `quadrant` and `effect_sign`. The `transition` column describes changes in
#'   association significance. `moran_display`, `effect_display`, `capped` and
#'   `point_shape` describe the display; `moran_score` and `effect_score` are
#'   uncapped. For migration, `highlight` identifies pairs with arrows.
#' @seealso [getMoranGlobal()], [patchDE()]
#' @examples
#' if (requireNamespace("ggplot2", quietly = TRUE)) {
#'   p <- matrix(c(0.001, 0.2), 2, dimnames = list(c("a", "b"), "1"))
#'   de <- list(X = list(ests = p * 0 + 1, pvals = p))
#'   moran <- data.frame(gene = c("a", "b"), patch = "1",
#'                       p_adjusted = c(0.1, 0.01), status = "ok")
#'   plotMoranPP(de, moran, predictor = "X")
#'   de_2 <- de
#'   de_2$X$pvals[,] <- c(0.2, 0.001)
#'   plotMoranPPMigration(de_1 = de, moran_1 = moran,
#'                        de_2 = de_2, moran_2 = moran, predictor = "X")
#' }
#' @export
plotMoranPP <- function(de, moran, predictor, significance_level = 0.05,
                        p_adjust_method = "BH",
                        color_by = c("quadrant", "effect_sign"),
                        display_cap = NULL) {
  color_by <- match.arg(color_by)
  data <- .prepareMoranPP(de, moran, predictor, significance_level, p_adjust_method)
  data <- .moranPPDisplay(data, display_cap, significance_level)
  ggplot2::ggplot(data, ggplot2::aes(
    x = !!as.name("moran_display"), y = !!as.name("effect_display"),
    color = !!as.name(color_by), shape = !!as.name("point_shape")
  )) +
    ggplot2::geom_point(size = 1.5, alpha = 0.5) +
    .moranPPStyle(significance_level, predictor, p_adjust_method, color_by, display_cap)
}


#' @rdname plotMoranPP
#' @export
plotMoranPPMigration <- function(de_1, moran_1, de_2, moran_2, predictor,
                                 significance_level = 0.05,
                                 p_adjust_method = "BH",
                                 model_labels = c("Model 1", "Model 2"),
                                 color_by = c("quadrant", "effect_sign"),
                                 annotate = TRUE, display_cap = NULL) {
  color_by <- match.arg(color_by)
  if (!is.logical(annotate) || length(annotate) != 1L || is.na(annotate)) {
    stop("annotate must be TRUE or FALSE.")
  }
  if (!is.character(model_labels) || length(model_labels) != 2L ||
      anyNA(model_labels) || any(!nzchar(model_labels)) || anyDuplicated(model_labels)) {
    stop("model_labels must contain two distinct non-empty character strings.")
  }
  data_1 <- .prepareMoranPP(de_1, moran_1, predictor, significance_level, p_adjust_method)
  data_2 <- .prepareMoranPP(de_2, moran_2, predictor, significance_level, p_adjust_method)
  data_1 <- .moranPPDisplay(data_1, display_cap, significance_level)
  data_2 <- .moranPPDisplay(data_2, display_cap, significance_level)
  data <- merge(data_1, data_2, by = c("gene", "patch"),
                suffixes = c("_1", "_2"), sort = FALSE)
  omitted <- nrow(data_1) + nrow(data_2) - 2L * nrow(data)
  if (!nrow(data)) stop("The models have no valid gene-patch pairs in common.")
  if (omitted) warning(omitted, " unmatched model rows omitted.", call. = FALSE)
  transitions <- c("Not significant in either model", "Lost significance",
                   "Remained significant", "Became significant")
  first <- data$effect_p_1 < significance_level
  second <- data$effect_p_2 < significance_level
  data$highlight <- first | second
  data$point_shape_1 <- ifelse(data$capped_1, 2, 1)
  data$transition <- transitions[1]
  data$transition[first & !second] <- transitions[2]
  data$transition[first & second] <- transitions[3]
  data$transition[!first & second] <- transitions[4]
  data$transition <- factor(data$transition, levels = transitions)
  data <- data[order(data$transition), , drop = FALSE]
  plot <- ggplot2::ggplot(data, ggplot2::aes(alpha = !!as.name("transition"))) +
    ggplot2::geom_segment(data = data[data$highlight, , drop = FALSE], ggplot2::aes(
      x = !!as.name("moran_display_1"), y = !!as.name("effect_display_1"),
      xend = !!as.name("moran_display_2"), yend = !!as.name("effect_display_2")
    ), arrow = ggplot2::arrow(length = ggplot2::unit(0.04, "inches"), type = "closed"),
    color = "grey40", alpha = 0.35, linewidth = 0.3, show.legend = FALSE) +
    ggplot2::geom_point(ggplot2::aes(
      x = !!as.name("moran_display_1"), y = !!as.name("effect_display_1"),
      color = !!as.name(paste0(color_by, "_1")), shape = !!as.name("point_shape_1")
    ), size = 1, show.legend = TRUE) +
    ggplot2::geom_point(ggplot2::aes(
      x = !!as.name("moran_display_2"), y = !!as.name("effect_display_2"),
      color = !!as.name(paste0(color_by, "_2")), shape = !!as.name("point_shape_2")
    ), size = 1.2, show.legend = TRUE) +
    ggplot2::scale_alpha_manual(values = stats::setNames(c(0.015, 0.15, 0.85, 1), transitions),
                                drop = FALSE, name = "Association") +
    ggplot2::guides(color = ggplot2::guide_legend(ncol = 2,
      override.aes = list(alpha = 1, shape = 16)),
      alpha = ggplot2::guide_legend(ncol = 2,
        override.aes = list(color = "grey40", shape = 16))) +
    .moranPPStyle(significance_level, predictor, p_adjust_method, color_by, display_cap) +
    ggplot2::theme(legend.box = "vertical") +
    ggplot2::labs(subtitle = sprintf("Open: %s; filled: %s; arrows: 1 to 2",
      model_labels[1], model_labels[2]))
  if (annotate) {
    count <- sum(data$quadrant_1 == "Association + / Moran +" &
                   data$quadrant_2 == "Association + / Moran -")
    plot <- plot + ggplot2::annotate("label", x = Inf, y = Inf,
      label = sprintf("A+/M-: %d \u2192 %d\nA+/M+: %d \u2192 %d\nA+/M+ \u2192 A+/M-: %d",
        sum(data$quadrant_1 == "Association + / Moran -"),
        sum(data$quadrant_2 == "Association + / Moran -"),
        sum(data$quadrant_1 == "Association + / Moran +"),
        sum(data$quadrant_2 == "Association + / Moran +"), count),
      hjust = 1.02, vjust = 1.1, size = 2.7, linewidth = 0)
  }
  plot
}


.prepareMoranPP <- function(de, moran, predictor, significance_level, p_adjust_method) {
  if (!requireNamespace("ggplot2", quietly = TRUE)) stop("Package 'ggplot2' is required.")
  if (!is.numeric(significance_level) || length(significance_level) != 1L ||
      !is.finite(significance_level) || significance_level <= 0 || significance_level >= 1) {
    stop("significance_level must be a number in (0, 1).")
  }
  if (!is.character(p_adjust_method) || length(p_adjust_method) != 1L ||
      is.na(p_adjust_method) || !p_adjust_method %in% stats::p.adjust.methods) {
    stop("p_adjust_method must be a method supported by p.adjust().")
  }
  if (!is.character(predictor) || length(predictor) != 1L ||
      is.na(predictor) || !nzchar(predictor)) stop("predictor must be one coefficient name.")
  # Both residual-returning patchDE and patchDE.spe wrap results in $de.
  if (is.list(de) && is.list(de[["de"]]) &&
      !all(c("ests", "pvals") %in% names(de[["de"]]))) de <- de[["de"]]
  if (!is.list(de) || !predictor %in% names(de)) stop("predictor not found in DE results.")
  estimates <- de[[predictor]]$ests
  p <- de[[predictor]]$pvals
  if (!is.matrix(p) || !is.numeric(p) || !is.matrix(estimates) ||
      !is.numeric(estimates) || !identical(dim(p), dim(estimates)) ||
      !identical(dimnames(p), dimnames(estimates)) ||
      any(vapply(dimnames(p), anyDuplicated, integer(1)) > 0L) ||
      is.null(rownames(p)) || is.null(colnames(p)) ||
      anyNA(rownames(p)) || anyNA(colnames(p))) {
    stop("DE ests and pvals must be numeric matrices with matching, unique gene and patch names.")
  }
  if (!is.data.frame(moran) ||
      !all(c("gene", "patch", "p_adjusted") %in% names(moran)) ||
      anyNA(moran[c("gene", "patch")]) || anyDuplicated(moran[c("gene", "patch")])) {
    stop("moran must have gene, patch and p_adjusted columns, with unique non-missing gene-patch pairs.")
  }
  for (values in list(as.vector(p), moran$p_adjusted)) {
    if (!is.numeric(values) || any(!is.na(values) &
        (!is.finite(values) | values < 0 | values > 1))) {
      stop("P-values must be numeric, between 0 and 1, or missing.")
    }
  }
  effects <- expand.grid(gene = rownames(p), patch = colnames(p), stringsAsFactors = FALSE)
  effects$estimate <- as.vector(estimates)
  effects$effect_p <- stats::p.adjust(as.vector(p), method = p_adjust_method)
  diagnostics <- data.frame(gene = as.character(moran$gene), patch = as.character(moran$patch),
                            moran_p = moran$p_adjusted)
  if ("status" %in% names(moran)) diagnostics$moran_p[is.na(moran$status) | moran$status != "ok"] <- NA_real_
  data <- merge(effects, diagnostics, by = c("gene", "patch"), sort = FALSE)
  valid <- is.finite(data$estimate) & is.finite(data$effect_p) & is.finite(data$moran_p)
  omitted <- nrow(effects) + nrow(diagnostics) - 2L * nrow(data)
  invalid <- sum(!valid)
  data <- data[valid, , drop = FALSE]
  if (!nrow(data)) stop("No valid gene-patch pairs with p-values; request Moran inference first.")
  if (omitted || invalid) warning(omitted, " unmatched rows and ", invalid,
    " non-testable gene-patch pairs omitted.", call. = FALSE)
  data$moran_score <- -log10(pmax(data$moran_p, .Machine$double.xmin))
  data$effect_score <- -log10(pmax(data$effect_p, .Machine$double.xmin))
  data$effect_sign <- c("Negative", "Zero", "Positive")[sign(data$estimate) + 2L]
  association <- data$effect_p < significance_level
  spatial <- data$moran_p < significance_level
  quadrants <- c("Association + / Moran -", "Association + / Moran +",
                 "Association - / Moran +", "Association - / Moran -")
  data$quadrant <- factor(ifelse(association,
    ifelse(spatial, quadrants[2], quadrants[1]),
    ifelse(spatial, quadrants[3], quadrants[4])), levels = quadrants)
  data
}


.moranPPDisplay <- function(data, display_cap, significance_level) {
  if (!is.null(display_cap) && (!is.numeric(display_cap) || length(display_cap) != 1L ||
      !is.finite(display_cap) || display_cap <= -log10(significance_level))) {
    stop("display_cap must be NULL or a finite number greater than -log10(significance_level).")
  }
  cap <- if (is.null(display_cap)) Inf else display_cap
  data$moran_display <- pmin(data$moran_score, cap)
  data$effect_display <- pmin(data$effect_score, cap)
  data$capped <- data$moran_score > cap | data$effect_score > cap
  data$point_shape <- ifelse(data$capped, 17, 16)
  data
}


.moranPPStyle <- function(significance_level, predictor, p_adjust_method, color_by, display_cap) {
  colors <- if (color_by == "quadrant") {
    c("Association + / Moran -" = "#238B45", "Association + / Moran +" = "#D73027",
      "Association - / Moran +" = "#FDAE61", "Association - / Moran -" = "grey65")
  } else c(Positive = "red", Negative = "blue", Zero = "grey50")
  style <- list(
    ggplot2::scale_shape_identity(),
    ggplot2::geom_hline(yintercept = -log10(significance_level), linetype = "dashed", color = "grey50"),
    ggplot2::geom_vline(xintercept = -log10(significance_level), linetype = "dashed", color = "grey50"),
    ggplot2::scale_color_manual(values = colors, drop = FALSE),
    ggplot2::theme_minimal(), ggplot2::theme(legend.position = "bottom"),
    ggplot2::labs(x = "-log10(adjusted p-value for residual Moran's I)",
      y = sprintf("-log10(%s p-value for association with %s)", p_adjust_method, predictor),
      color = if (color_by == "quadrant") "Significance quadrant" else "Effect")
  )
  if (!is.null(display_cap)) {
    breaks <- pretty(c(0, display_cap))
    breaks <- sort(unique(c(breaks[breaks >= 0 & breaks < display_cap], display_cap)))
    labels <- ifelse(breaks == display_cap, paste0("\u2265", display_cap), format(breaks))
    style <- c(style, list(
      ggplot2::scale_x_continuous(breaks = breaks, labels = labels),
      ggplot2::scale_y_continuous(breaks = breaks, labels = labels),
      ggplot2::coord_cartesian(xlim = c(0, display_cap), ylim = c(0, display_cap))
    ))
  }
  style
}
