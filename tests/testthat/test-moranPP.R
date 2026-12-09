skip_if_not_installed("ggplot2")

make_pp_inputs <- function() {
  p <- matrix(c(0.001, 0.02, 0.4, NA_real_), 2,
              dimnames = list(c("a", "b"), c("1", "2")))
  estimates <- matrix(c(1, -2, 0, 3), 2, dimnames = dimnames(p))
  list(de = list(X = list(ests = estimates, pvals = p)),
       moran = data.frame(gene = c("b", "a", "b", "a"),
                          patch = c("2", "1", "1", "2"),
                          p_adjusted = c(0.2, 0, 0.04, 0.5), status = "ok", k = 5))
}

test_that("PP plots match identifiers and adjust the full DE family before filtering", {
  input <- make_pp_inputs()
  moran <- input$moran[input$moran$gene == "a", ]
  expect_warning(p <- plotMoranPP(input$de, moran, "X"), "unmatched")
  expect_s3_class(p, "ggplot")
  expect_equal(p$data$effect_p, c(0.003, 0.4))
  expect_equal(p$data$effect_sign, c("Positive", "Zero"))
  expect_true(all(is.finite(p$data$moran_score)))
  expect_equal(p$data$moran_p[1], 0)
  expect_equal(p$data$moran_score[1], -log10(.Machine$double.xmin))
  built <- ggplot2::ggplot_build(p)
  expect_equal(built$data[[1]]$x, p$data$moran_score)
  expect_equal(built$data[[1]]$y, p$data$effect_score)
  expect_s3_class(p + ggplot2::labs(title = "Custom"), "ggplot")

  reordered <- input$de
  reordered$X <- lapply(reordered$X, function(m) m[2:1, 2:1])
  expect_warning(q <- plotMoranPP(reordered, moran[2:1, ], "X"), "unmatched")
  key <- function(d) d[order(d$gene, d$patch), , drop = FALSE]
  expect_equal(key(p$data), key(q$data), ignore_attr = TRUE)
})

test_that("PP plots accept both wrapped DE outputs and omit non-testable rows", {
  input <- make_pp_inputs()
  expect_warning(plain <- plotMoranPP(input$de, input$moran, "X"), "1 non-testable")
  for (wrapped in list(list(de = input$de, residuals = matrix(0, 1, 1)),
                       list(de = input$de, spe = NULL))) {
    expect_warning(actual <- plotMoranPP(wrapped, input$moran, "X"), "1 non-testable")
    expect_equal(actual$data, plain$data)
  }
  # Predictor names must not be mistaken for the wrapper's exact $de field.
  for (predictor in c("density", "de")) {
    renamed <- stats::setNames(input$de, predictor)
    expect_warning(actual <- plotMoranPP(renamed, input$moran, predictor), "1 non-testable")
    expect_equal(actual$data, plain$data)
  }
  input$moran$status[2] <- "zero null variance"
  expect_warning(p <- plotMoranPP(input$de, input$moran, "X"), "2 non-testable")
  expect_equal(nrow(p$data), 2)
  expect_equal(p$data$effect_p[p$data$gene == "b"], 0.03)
  expect_warning(raw <- plotMoranPP(input$de, input$moran, "X", p_adjust_method = "none"),
                 "2 non-testable")
  expect_equal(raw$data$effect_p[raw$data$gene == "b"], 0.02)
})

test_that("migration aligns pairs, allows different k, and classifies all transitions", {
  p <- matrix(c(0.5, 0.001, 0.001, 0.5), 4,
              dimnames = list(letters[1:4], "1"))
  de <- list(X = list(pvals = p, ests = p * 0 + 1))
  after <- de
  after$X$pvals[,] <- c(0.5, 0.5, 0.001, 0.001)
  after$X$ests[3, ] <- -1
  moran <- data.frame(gene = letters[1:4], patch = "1", p_adjusted = c(0.1, 0, 0.5, 0.01), k = 5)
  moran_2 <- moran[4:1, ]
  moran_2$k <- 20
  actual <- plotMoranPPMigration(de, moran, after, moran_2, "X")
  expect_equal(as.character(actual$data$transition), c("Not significant in either model",
    "Lost significance", "Remained significant", "Became significant"))
  expect_equal(actual$data$gene, letters[1:4])
  expect_equal(actual$data$effect_sign_2, c("Positive", "Positive", "Negative", "Positive"))
  expect_equal(actual$data$effect_sign_1, rep("Positive", 4))
  built <- ggplot2::ggplot_build(actual)
  expect_equal(built$data[[1]]$x, actual$data$moran_score_1[actual$data$highlight])
  expect_equal(built$data[[1]]$xend, actual$data$moran_score_2[actual$data$highlight])
  expect_equal(built$data[[1]]$yend, actual$data$effect_score_2[actual$data$highlight])

  subset_2 <- after
  subset_2$X <- lapply(after$X, function(m) m[2:4, , drop = FALSE])
  expect_warning(common <- plotMoranPPMigration(de, moran, subset_2,
    moran_2[moran_2$gene != "a", ], "X"), "unmatched model rows")
  expect_setequal(common$data$gene, letters[2:4])
  # The first model retains its original four-test adjustment.
  expect_equal(common$data$effect_p_1[common$data$gene == "c"], 0.002)
})

test_that("PP functions reject ambiguous inputs and unavailable inference", {
  input <- make_pp_inputs()
  expect_error(plotMoranPP(input$de, input$moran, "missing"), "predictor not found")
  expect_error(plotMoranPP(input$de, input$moran, "X", significance_level = 0), "significance_level")
  expect_error(plotMoranPP(input$de, input$moran, "X", p_adjust_method = "invalid"), "p_adjust_method")
  expect_error(plotMoranPP(input$de, rbind(input$moran, input$moran[1, ]), "X"), "unique")
  bad <- input$de
  colnames(bad$X$ests) <- c("2", "1")
  expect_error(plotMoranPP(bad, input$moran, "X"), "matching")
  bad <- input$moran
  bad$p_adjusted[1] <- 2
  expect_error(plotMoranPP(input$de, bad, "X"), "between 0 and 1")
  bad$p_adjusted <- NA_real_
  expect_error(plotMoranPP(input$de, bad, "X"), "request Moran inference")
  input$de$X$pvals[,] <- 0.5
  other <- input$moran
  other$patch <- ifelse(other$patch == "1", "other", "another")
  other_de <- input$de
  colnames(other_de$X$pvals) <- colnames(other_de$X$ests) <- c("other", "another")
  expect_error(suppressWarnings(plotMoranPPMigration(input$de, input$moran,
    other_de, other, "X")), "no valid gene-patch pairs in common")
  expect_error(plotMoranPPMigration(input$de, input$moran, input$de, input$moran,
    "X", model_labels = c("Same", "Same")), "model_labels")
  expect_error(plotMoranPP(input$de, input$moran, "X", color_by = "invalid"), "arg")
  expect_error(plotMoranPPMigration(input$de, input$moran, input$de, input$moran,
    "X", annotate = NA), "annotate")
})

test_that("quadrant colors reflect significance, including cutoff equality", {
  p <- matrix(c(0.01, 0.01, 0.05, 0.5), 4, dimnames = list(letters[1:4], "1"))
  de <- list(X = list(pvals = p, ests = p * 0 - 1))
  moran <- data.frame(gene = letters[1:4], patch = "1", p_adjusted = c(0.05, 0.01, 0.01, 0.5))
  actual <- plotMoranPP(de, moran, "X", p_adjust_method = "none")
  expect_equal(as.character(actual$data$quadrant), c("Association + / Moran -",
    "Association + / Moran +", "Association - / Moran +", "Association - / Moran -"))
  built <- ggplot2::ggplot_build(actual)
  expect_equal(built$data[[1]]$colour, c("#238B45", "#D73027", "#FDAE61", "grey65"))
  alternative <- plotMoranPP(de, moran, "X", p_adjust_method = "none", color_by = "effect_sign")
  expect_equal(alternative$data, actual$data)
  expect_equal(ggplot2::ggplot_build(alternative)$data[[1]]$colour, rep("blue", 4))
})

test_that("migration annotates actual paired transitions rather than marginal counts", {
  p <- matrix(c(0.01, 0.01, 0.5, 0.5), 4, dimnames = list(letters[1:4], "1"))
  de <- list(X = list(pvals = p, ests = p * 0 + 1))
  moran_1 <- data.frame(gene = letters[1:4], patch = "1", p_adjusted = c(0.5, 0.01, 0.01, 0.5))
  moran_2 <- moran_1
  moran_2$p_adjusted[1:2] <- rev(moran_2$p_adjusted[1:2])
  # One pair leaves the red quadrant and another enters it: marginal counts do not change.
  actual <- plotMoranPPMigration(de_1 = de, moran_1 = moran_1,
    de_2 = de, moran_2 = moran_2[4:1, ], predictor = "X", p_adjust_method = "none")
  expect_equal(table(actual$data$quadrant_1), table(actual$data$quadrant_2))
  built <- ggplot2::ggplot_build(actual)
  expect_match(tail(built$data, 1)[[1]]$label, "A+/M+ \u2192 A+/M-: 1", fixed = TRUE)
  expect_equal(built$data[[1]]$colour, rep("grey40", 2))
  colors <- c("Association + / Moran -" = "#238B45", "Association + / Moran +" = "#D73027",
              "Association - / Moran +" = "#FDAE61", "Association - / Moran -" = "grey65")
  expect_equal(built$data[[2]]$colour, unname(colors[as.character(actual$data$quadrant_1)]))
  expect_equal(built$data[[3]]$colour, unname(colors[as.character(actual$data$quadrant_2)]))
  expect_false(any(grepl("_before$|_after$", names(actual$data))))
  plain <- plotMoranPPMigration(de, moran_1, de, moran_2, "X",
    p_adjust_method = "none", annotate = FALSE, color_by = "effect_sign")
  expect_equal(plain$data, actual$data)
  expect_length(plain$layers, length(actual$layers) - 1L)
  expect_equal(ggplot2::ggplot_build(plain)$data[[2]]$colour, rep("red", 4))

  same <- plotMoranPPMigration(de, moran_1, de, moran_1, "X", p_adjust_method = "none")
  expect_match(tail(ggplot2::ggplot_build(same)$data, 1)[[1]]$label, "A+/M+ \u2192 A+/M-: 0", fixed = TRUE)
})

test_that("display caps only plotting coordinates and marks strictly larger scores", {
  p <- matrix(c(0.5, 1e-6, 1e-9, 0.01), 4, dimnames = list(letters[1:4], "1"))
  de <- list(X = list(pvals = p, ests = p * 0 + 1))
  moran <- data.frame(gene = letters[1:4], patch = "1", p_adjusted = c(0, 1e-6, 0.5, 1e-9))
  plain <- plotMoranPP(de, moran, "X", p_adjust_method = "none")
  capped <- plotMoranPP(de, moran, "X", p_adjust_method = "none", display_cap = 6)
  unchanged <- c("gene", "patch", "estimate", "effect_p", "moran_p",
                 "moran_score", "effect_score", "quadrant", "effect_sign")
  expect_equal(capped$data[unchanged], plain$data[unchanged])
  expect_equal(capped$data$capped, c(TRUE, FALSE, TRUE, TRUE))
  expect_equal(plain$data$moran_display, plain$data$moran_score)
  expect_false(any(plain$data$capped))
  built <- ggplot2::ggplot_build(capped)
  expect_equal(built$data[[1]]$x, pmin(plain$data$moran_score, 6))
  expect_equal(built$data[[1]]$y, pmin(plain$data$effect_score, 6))
  expect_equal(built$data[[1]]$shape, c(17, 16, 17, 17))
  expect_true("\u22656" %in% capped$scales$get_scales("x")$labels)
  expect_equal(capped$coordinates$limits$x, c(0, 6))

  after <- moran
  after$p_adjusted <- c(0.5, 1e-6, 0, 1e-9)
  plain <- plotMoranPPMigration(de, moran, de, after, "X", p_adjust_method = "none")
  capped <- plotMoranPPMigration(de, moran, de, after, "X",
    p_adjust_method = "none", display_cap = 6)
  raw <- c(paste0(unchanged[-(1:2)], "_1"), paste0(unchanged[-(1:2)], "_2"), "highlight")
  expect_equal(capped$data[raw], plain$data[raw])
  built <- ggplot2::ggplot_build(capped)
  expect_equal(built$data[[1]]$x, capped$data$moran_display_1[capped$data$highlight])
  expect_equal(built$data[[1]]$xend, capped$data$moran_display_2[capped$data$highlight])
  expect_equal(built$data[[2]]$shape, ifelse(capped$data$capped_1, 2, 1))
  expect_equal(built$data[[3]]$shape, ifelse(capped$data$capped_2, 17, 16))
  expect_equal(nrow(built$data[[2]]), 4)
  expect_equal(tail(built$data, 1)[[1]]$label,
               tail(ggplot2::ggplot_build(plain)$data, 1)[[1]]$label)
  expect_match(tail(built$data, 1)[[1]]$label, "A+/M-: 1 \u2192 0", fixed = TRUE)

  for (cap in list(0, 1, -log10(0.05), NA_real_, Inf, "6", c(6, 7))) {
    expect_error(plotMoranPP(de, moran, "X", display_cap = cap), "display_cap")
    expect_error(plotMoranPPMigration(de, moran, de, after, "X", display_cap = cap), "display_cap")
  }
})

test_that("background pairs remain visible when no migration arrows are needed", {
  p <- matrix(0.5, 2, dimnames = list(c("a", "b"), "1"))
  de <- list(X = list(pvals = p, ests = p))
  moran <- data.frame(gene = c("a", "b"), patch = "1", p_adjusted = c(1e-9, 0.5))
  plot <- plotMoranPPMigration(de, moran, de, moran, "X", display_cap = 6)
  built <- ggplot2::ggplot_build(plot)
  expect_equal(nrow(built$data[[1]]), 0)
  expect_equal(nrow(built$data[[2]]), 2)
  expect_equal(nrow(built$data[[3]]), 2)
  expect_match(tail(built$data, 1)[[1]]$label, "A+/M+ \u2192 A+/M-: 0", fixed = TRUE)
})
