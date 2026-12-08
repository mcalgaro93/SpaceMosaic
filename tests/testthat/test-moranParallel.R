moran_parallel_fixture <- function() {
  set.seed(631)
  n <- 43L
  xy <- matrix(runif(2*n), ncol = 2)
  df <- data.frame(x = rnorm(n))
  patch <- c(rep(c("b", "a"), each = 20), "small", "small", NA)
  residuals <- matrix(rnorm(n*3), nrow = n,
                     dimnames = list(paste0("cell", 1:n), c("g1", "g2", "g3")))
  for (p in c("b", "a")) {
    i <- which(patch == p)
    residuals[i, ] <- lm.fit(model.matrix(~ ., df[i, , drop = FALSE]),
                             residuals[i, ])$residuals
  }
  residuals <- cbind(residuals, constant = 0, nonfinite = residuals[, 1])
  residuals[2, "nonfinite"] <- NA_real_
  list(residuals = residuals, xy = xy, patch = patch, df = df)
}

test_that("global Moran is reproducible across serial, parallel and verbose modes", {
  inputs <- moran_parallel_fixture()
  param <- BiocParallel::SnowParam(workers = 2, RNGseed = 99)
  on.exit(BiocParallel::bpstop(param))
  for (mode in c("descriptive", "permutation", "ols")) {
    args <- c(inputs[1:3], list(k = 2, verbose = FALSE))
    if (mode == "permutation") args$n_permutations <- 19L
    if (mode == "ols") {
      args$inference_method <- "ols"
      args$df <- inputs$df
    }
    serial <- do.call(getMoranGlobal, c(args, list(
      BPPARAM = BiocParallel::SerialParam(RNGseed = 99))))
    parallel <- do.call(getMoranGlobal, c(args, list(BPPARAM = param)))
    expect_identical(parallel, serial)
    args$verbose <- TRUE
    verbose <- suppressMessages(do.call(getMoranGlobal, c(args, list(
      BPPARAM = BiocParallel::SerialParam(RNGseed = 99)))))
    expect_identical(verbose, serial)
  }
})

test_that("local Moran and its SPE wrapper preserve parallel ordering and OLS inference", {
  inputs <- moran_parallel_fixture()
  spe <- SpatialExperiment::SpatialExperiment(
    assays = list(residuals = t(inputs$residuals)), spatialCoords = inputs$xy,
    colData = S4Vectors::DataFrame(patch = inputs$patch, x = inputs$df$x)
  )
  param <- BiocParallel::SnowParam(workers = 2, RNGseed = 99)
  BiocParallel::bpstart(param)
  on.exit(BiocParallel::bpstop(param))
  for (method in c("none", "ols")) {
    args <- c(inputs[1:3], list(k = 2, verbose = FALSE,
                               inference_method = method))
    if (method == "ols") args$df <- inputs$df
    serial <- do.call(getMoranLocal, c(args, list(
      BPPARAM = BiocParallel::SerialParam(RNGseed = 99))))
    parallel <- do.call(getMoranLocal, c(args, list(BPPARAM = param)))
    expect_identical(parallel, serial)
    actual <- getMoranLocal.spe(
      spe, k = 2, inference_method = method,
      predictor_cols = if (method == "ols") "x" else NULL,
      verbose = FALSE, BPPARAM = param
    )
    expect_identical(actual, serial)
    args$verbose <- TRUE
    verbose <- suppressMessages(do.call(getMoranLocal, c(args, list(
      BPPARAM = BiocParallel::SerialParam(RNGseed = 99)))))
    expect_identical(verbose, serial)
  }
})
