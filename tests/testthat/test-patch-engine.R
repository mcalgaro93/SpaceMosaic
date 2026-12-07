# Interleaved patch IDs and an unassigned cell exercise both input layouts.
patch_engine_fixture <- function() {
  set.seed(193)
  y <- matrix(rpois(12 * 25, lambda = 8), nrow = 12,
              dimnames = list(paste0("gene", 1:12), paste0("cell", 1:25)))
  patch <- factor(c(rep(c("z", "a", "q"), 8), NA),
                  levels = c("a", "unused", "q", "z"))
  spe <- SpatialExperiment::SpatialExperiment(
    assays = list(counts = y),
    colData = S4Vectors::DataFrame(
      treatment = seq_len(25) %% 5, patch = patch, total = colSums(y)
    )
  )
  list(spe = spe, y = y, patch = patch,
       df = data.frame(treatment = spe$treatment))
}

check_patch_engine_layouts <- function(spe, fixture, BPPARAM) {
  for (method in c("hasty", "limma")) {
    for (pearson in c(FALSE, TRUE)) {
      expected <- patchDE(
        t(fixture$y), fixture$df, fixture$patch, method = method,
        pearson = pearson, tot = spe$total, resid_mse = TRUE,
        return_residuals = TRUE, verbose = FALSE,
        BPPARAM = BiocParallel::SerialParam()
      )
      result <- patchDE.spe(
        spe, "treatment", assay = "counts", method = method,
        pearson = pearson, tot = "total", resid_mse = TRUE,
        return_residuals = TRUE, verbose = FALSE, BPPARAM = BPPARAM
      )
      expect_equal(result$de, expected$de)
      residuals <- SummarizedExperiment::assay(result$spe, "residuals")
      expect_equal(residuals, t(expected$residuals))
      expect_identical(dimnames(residuals), dimnames(fixture$y))
      expect_true(all(is.na(residuals[, 25])))
      expect_identical(colnames(result$de$treatment$ests), c("z", "a", "q"))
      expect_false("residuals" %in% SummarizedExperiment::assayNames(spe))
    }
  }
}

test_that("the shared patch engine preserves dense and sparse SPE results", {
  fixture <- patch_engine_fixture()
  check_patch_engine_layouts(fixture$spe, fixture, BiocParallel::SerialParam())
  sparse <- fixture$spe
  SummarizedExperiment::assay(sparse, "counts") <- Matrix::Matrix(
    fixture$y, sparse = TRUE
  )
  check_patch_engine_layouts(sparse, fixture, BiocParallel::SerialParam())

  without <- patchDE.spe(fixture$spe, "treatment", assay = "counts",
                         verbose = TRUE)
  expect_equal(without$de, patchDE(t(fixture$y), fixture$df, fixture$patch,
                                  verbose = FALSE))
  expect_identical(without$spe, fixture$spe)
  expect_error(patchDE.spe(fixture$spe, "treatment", assay = "counts",
                          return_residuals = NA), "TRUE or FALSE")
})

test_that("the shared patch engine handles HDF5-backed assays", {
  skip_if_not_installed("HDF5Array")
  fixture <- patch_engine_fixture()
  spe <- fixture$spe
  SummarizedExperiment::assay(spe, "counts", withDimnames = FALSE) <-
    HDF5Array::writeHDF5Array(fixture$y)
  check_patch_engine_layouts(spe, fixture, BiocParallel::SerialParam())
})

test_that("the SPE wrapper preserves parallel patch execution", {
  fixture <- patch_engine_fixture()
  param <- BiocParallel::SnowParam(workers = 2, type = "SOCK")
  BiocParallel::bpstart(param)
  on.exit(BiocParallel::bpstop(param))
  check_patch_engine_layouts(fixture$spe, fixture, param)
})
