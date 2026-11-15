test_that("blocked statistics match scalar Moran across block boundaries", {
  set.seed(41)
  xy <- matrix(runif(80), ncol = 2)
  W <- SpaceMosaic:::.buildContiguityGraph(xy, k = 3)
  e <- matrix(rnorm(40 * 521), nrow = 40)
  e[, c(1, 256, 512)] <- 0.1
  e[1, 257] <- NA_real_
  e[2, 521] <- Inf
  valid <- setdiff(seq_len(ncol(e)), c(1, 256, 257, 512, 521))
  observed <- rep(NA_real_, ncol(e))
  observed[valid] <- vapply(valid, function(j) {
    SpaceMosaic:::.moranI(e[, j], W)
  }, numeric(1))
  status <- rep("ok", ncol(e))
  status[c(1, 256, 512)] <- "constant residuals"
  status[c(257, 521)] <- "non-finite residuals"
  for (size in c(1L, 7L, 256L, 1024L)) {
    actual <- SpaceMosaic:::.moranBlockStats(e, W, block_size = size)
    expect_equal(actual$observed, observed, tolerance = 1e-12)
    expect_identical(actual$status, status)
    expect_equal(actual$expected[valid], rep(-1 / 39, length(valid)))
    expect_true(all(is.na(actual$expected[-valid])))
    expect_true(all(is.na(actual$p_value)))
  }
})

test_that("OLS block calculations isolate invalid and incompatible genes", {
  set.seed(8)
  xy <- matrix(runif(80), ncol = 2)
  X <- cbind(1, rnorm(40))
  e <- qr.resid(qr(X), matrix(rnorm(40 * 521), nrow = 40))
  e[, 1] <- e[, 1] + 1
  e[, 256] <- 0
  e[1, 257] <- NA_real_
  W <- SpaceMosaic:::.buildContiguityGraph(xy, k = 3)
  ols <- SpaceMosaic:::.moranOLSMoments(W, X)
  valid <- setdiff(seq_len(ncol(e)), c(1, 256, 257))
  observed <- vapply(valid, function(j) SpaceMosaic:::.moranI(e[, j], W), numeric(1))
  expected_p <- 2 * pnorm(abs((observed - ols$expected) / sqrt(ols$variance)),
                           lower.tail = FALSE)
  for (size in c(1L, 7L, 256L, 1024L)) {
    actual <- SpaceMosaic:::.moranBlockStats(e, W, ols = ols,
                  alternative = "two.sided", block_size = size)
    expect_equal(actual$observed[valid], observed, tolerance = 1e-12)
    expect_equal(actual$p_value[valid], expected_p, tolerance = 1e-12)
    expect_true(all(is.na(actual$p_value[c(1, 256, 257)])))
    expect_equal(actual$status[c(1, 256, 257)],
                 c("residuals incompatible with design", "constant residuals",
                   "non-finite residuals"))
    expect_true(all(actual$variance == ols$variance))
  }
})

test_that("blocked permutations retain scalar results and RNG order", {
  xy <- cbind(1:6, 0)
  W <- SpaceMosaic:::.buildContiguityGraph(xy, k = 2)
  e <- cbind(a = c(-1, -1, 0, 0, 1, 1), constant = 0,
             b = c(0, 1, 0, 1, 0, 1), nonfinite = NA_real_,
             c = c(3, 2, 1, 0, -1, -2))
  valid <- c(1, 3, 5)
  for (alternative in c("greater", "less", "two.sided")) {
    set.seed(90)
    reference <- lapply(valid, function(j) {
      SpaceMosaic:::.moranPermutationTest(e[, j], W, 19L, alternative)
    })
    seed <- .Random.seed
    for (size in c(1L, 2L, 256L)) {
      set.seed(90)
      actual <- SpaceMosaic:::.moranBlockStats(e, W, n_permutations = 19L,
                         alternative = alternative, block_size = size)
      expect_identical(.Random.seed, seed)
      expect_identical(actual$observed[valid],
                       vapply(reference, `[[`, numeric(1), "observed"))
      expect_identical(actual$p_value[valid],
                       vapply(reference, `[[`, numeric(1), "p_value"))
      expect_true(all(is.na(actual$p_value[-valid])))
    }
  }
})
