test_that("OLS moments and tests agree with spdep", {
  skip_if_not_installed("spdep")
  set.seed(42)
  n <- 30
  xy <- cbind(runif(n), runif(n))
  df <- data.frame(group = factor(rep(1:3, 10)), x = rnorm(n))
  X <- model.matrix(~ ., df)
  y <- cbind(a = rnorm(n), b = rnorm(n))
  residuals <- lm.fit(X, y)$residuals
  W <- SpaceMosaic:::.buildContiguityGraph(xy, k = 3)
  listw <- spdep::mat2listw(as.matrix(W), style = "B")
  for (alternative in c("greater", "less", "two.sided")) {
    result <- getMoranGlobal(residuals, xy, k = 3, inference_method = "ols",
                             df = df, alternative = alternative,
                             verbose = FALSE)
    for (j in seq_len(ncol(y))) {
      fit <- lm(y[, j] ~ group + x, df)
      reference <- spdep::lm.morantest(fit, listw, alternative = alternative)
      expect_equal(result$observed[j], unname(reference$estimate[1]))
      expect_equal(result$expected[j], unname(reference$estimate[2]))
      expect_equal(result$variance[j], unname(reference$estimate[3]))
      expect_equal(result$p_value[j], as.numeric(reference$p.value))
    }
    expect_equal(result$p_adjusted, p.adjust(result$p_value, "BH"))
    expect_equal(result$variance[1], result$variance[2])
    expect_true(all(result$status == "ok"))
  }
})

test_that("OLS moments support intercept-only and redundant designs", {
  skip_if_not_installed("spdep")
  xy <- cbind(1:12, 0)
  y <- sin(1:12)
  X <- matrix(1, 12, 1)
  result <- getMoranGlobal(y - mean(y), xy, k = 2, inference_method = "ols",
                           df = as.data.frame(X[, -1, drop = FALSE]), verbose = FALSE)
  W <- SpaceMosaic:::.buildContiguityGraph(xy, k = 2)
  reference <- spdep::moran.test(y, spdep::mat2listw(as.matrix(W), style = "B"),
                                randomisation = FALSE)
  expect_equal(result$expected, unname(reference$estimate[2]))
  expect_equal(result$variance, unname(reference$estimate[3]))
  expect_equal(result$p_value, as.numeric(reference$p.value))
  duplicate <- getMoranGlobal(y - mean(y), xy, k = 2, inference_method = "ols",
                              df = data.frame(a = rep(1, 12), b = rep(1, 12)), verbose = FALSE)
  expect_equal(duplicate, result)
})

test_that("OLS design and moments are subset within patches", {
  xy <- cbind(rep(1:10, 2), rep(c(0, 10), each = 10))
  patch <- rep(c("a", "b"), each = 10)
  X <- cbind(1, rep(1:10, 2))
  y <- cbind(a = sin(1:20), b = cos(1:20))
  e <- y
  for (i in split(seq_len(20), patch)) e[i, ] <- lm.fit(X[i, ], y[i, ])$residuals
  combined <- getMoranGlobal(e, xy, patch, k = 2, inference_method = "ols",
                             df = as.data.frame(X[, -1, drop = FALSE]), verbose = FALSE)
  for (p in unique(patch)) {
    i <- which(patch == p)
    single <- getMoranGlobal(e[i, ], xy[i, ], k = 2, inference_method = "ols",
                             df = as.data.frame(X[i, -1, drop = FALSE]), verbose = FALSE)
    expect_equal(combined$expected[combined$patch == p], single$expected)
    expect_equal(combined$variance[combined$patch == p], single$variance)
    expect_equal(combined$p_value[combined$patch == p], single$p_value)
  }
})

test_that("OLS reports degenerate and incompatible inputs", {
  xy <- cbind(1:6, 0)
  X <- cbind(1, 1:6)
  e <- lm.fit(X, sin(1:6))$residuals
  complete <- getMoranGlobal(e, xy, k = 5, inference_method = "ols", df = as.data.frame(X[, -1, drop = FALSE]),
                             verbose = FALSE)
  expect_equal(complete$variance, 0)
  expect_equal(complete$status, "zero null variance")
  expect_true(is.na(complete$p_value))
  exhausted <- getMoranGlobal(e, xy, k = 2, inference_method = "ols", df = as.data.frame(diag(6)),
                              verbose = FALSE)
  expect_equal(exhausted$status, "no residual degrees of freedom")
  incompatible <- getMoranGlobal(e + 1, xy, k = 2, inference_method = "ols", df = as.data.frame(X[, -1, drop = FALSE]),
                                 verbose = FALSE)
  expect_equal(incompatible$status, "residuals incompatible with design")
  expect_true(is.na(incompatible$p_value))
  mixed <- getMoranGlobal(cbind(e, constant = 0, nonfinite = NA_real_), xy,
                          k = 2, inference_method = "ols", df = as.data.frame(X[, -1, drop = FALSE]), verbose = FALSE)
  expect_equal(mixed$status, c("ok", "constant residuals", "non-finite residuals"))
  small <- getMoranGlobal(e, xy, patch = c(1, 1, 2, 2, 2, 2), k = 1,
                          inference_method = "ols", df = as.data.frame(X[, -1, drop = FALSE]), verbose = FALSE)
  expect_equal(small$status[1], "fewer than three cells")
})

test_that("OLS validates predictor data without dropping observations", {
  xy <- cbind(1:6, 0)
  e <- sin(1:6)
  df <- data.frame(x = 1:6)
  expect_error(getMoranGlobal(e, xy, inference_method = "ols"), "df must be")
  expect_error(getMoranGlobal(e, xy, inference_method = "ols", df = df[-1, , drop = FALSE]),
               "df must be")
  expect_error(getMoranGlobal(e, xy, inference_method = "ols", df = as.matrix(df)),
               "df must be")
  bad <- df; bad[1, 1] <- NA
  expect_error(getMoranGlobal(e, xy, k = 2, inference_method = "ols", df = bad,
                              verbose = FALSE), "missing values")
  bad[1, 1] <- Inf
  expect_error(getMoranGlobal(e, xy, k = 2, inference_method = "ols", df = bad,
                              verbose = FALSE), "finite OLS design")
  expect_error(getMoranGlobal(e, xy, inference_method = "ols", df = df,
                              n_permutations = 10), "n_permutations must be 0")
  expect_error(getMoranGlobal(e, xy, df = df), "only used")
})

test_that("SpatialExperiment wrapper passes OLS arguments", {
  xy <- cbind(1:12, 0)
  X <- cbind(1, 1:12)
  e <- matrix(lm.fit(X, sin(1:12))$residuals, ncol = 1,
              dimnames = list(NULL, "gene"))
  spe <- SpatialExperiment::SpatialExperiment(
    assays = list(residuals = t(e)), spatialCoords = xy,
    colData = S4Vectors::DataFrame(patch = rep("all", 12), x = 1:12))
  actual <- getMoranGlobal.spe(spe, k = 2, inference_method = "ols", predictor_cols = "x",
                               verbose = FALSE)
  expected <- getMoranGlobal(e, xy, k = 2, inference_method = "ols", df = as.data.frame(X[, -1, drop = FALSE]),
                             verbose = FALSE)
  expect_equal(actual, expected)
  expect_error(getMoranGlobal.spe(spe, inference_method = "ols"), "predictor_cols must be")
  expect_error(getMoranGlobal.spe(spe, inference_method = "ols",
                                  predictor_cols = "missing"), "not columns")
  expect_error(getMoranGlobal.spe(spe, predictor_cols = "x"), "only used")
  expect_error(getMoranGlobal.spe(spe, inference_method = "ols",
                                  predictor_cols = c("x", "x")), "predictor_cols must be")
  centered <- e - mean(e)
  SummarizedExperiment::assay(spe, "residuals") <- t(centered)
  intercept <- getMoranGlobal.spe(spe, k = 2, inference_method = "ols",
                                 predictor_cols = character(), verbose = FALSE)
  expect_equal(intercept$expected, -1 / 11)
})

test_that("OLS sparse moments match an explicit residual projection", {
  xy <- cbind(1:15, sin(1:15))
  X <- cbind(1, 1:15, 2 * (1:15))
  W <- SpaceMosaic:::.buildContiguityGraph(xy, k = 2)
  actual <- SpaceMosaic:::.moranOLSMoments(W, X)
  # Independent dense reference using a full-rank version of the design.
  full <- X[, 1:2]
  P <- diag(15) - full %*% solve(crossprod(full), t(full))
  PW <- P %*% as.matrix(W)
  df <- 13
  expected <- 15 / sum(W) * sum(diag(PW)) / df
  variance <- (15 / sum(W))^2 * 2 / (df * (df + 2)) *
    (sum(diag(PW %*% PW)) - sum(diag(PW))^2 / df)
  expect_equal(actual$expected, expected)
  expect_equal(actual$variance, variance)
  expect_equal(actual$df, df)
  # A one-dimensional residual space has a constant quadratic-form ratio.
  one_df <- SpaceMosaic:::.moranOLSMoments(W, cbind(1, diag(15)[, 1:13]))
  expect_equal(one_df$df, 1)
  expect_equal(one_df$variance, 0)
})

test_that("Pearson plus hastyDE residuals support analytical OLS inference", {
  set.seed(16)
  y <- matrix(rpois(40, 8), nrow = 20,
               dimnames = list(NULL, c("a", "b")))
  totals <- rowSums(y) + 100
  df <- data.frame(treatment = rep(0:1, 10))
  X <- model.matrix(~ ., df)
  fit <- patchDE(y, df, patch = rep("one", 20), pearson = TRUE,
                  tot = totals, return_residuals = TRUE, verbose = FALSE)
  reference <- lm.fit(X, pearsonResiduals(y, totals))$residuals
  expect_equal(unname(fit$residuals), unname(reference))
  result <- getMoranGlobal(fit$residuals, cbind(1:20, 0), k = 2,
                            inference_method = "ols", df = as.data.frame(X[, -1, drop = FALSE]), verbose = FALSE)
  expect_true(all(result$status == "ok"))
  expect_true(all(is.finite(result$variance)))
  expect_true(all(is.finite(result$p_value)))
  expect_true(all(result$inference_method == "ols"))
})
