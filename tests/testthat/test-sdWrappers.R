# These tests check that every `.sd`-suffixed wrapper in R/sdWrappers.R
# produces results identical to the corresponding `.spe`-suffixed wrapper in
# R/speWrappers.R when both are run on the same data: a `SpatialExperiment`
# and the `SpatialData` object built from it with `spe_to_spatialdata()`. As
# in test-speWrappers.R, the bundled carcinoma dataset is subset to a small,
# arbitrary set of cells and genes purely to keep the tests fast.

skip_if_not_installed("spatialdataR")
skip_if_not_installed("sf")

spe_path <- system.file("extdata", "cosmx_carcinoma.rds", package = "SpaceMosaic")

spe_full <- readRDS(spe_path)
set.seed(42)
cells_use <- sample(colnames(spe_full), 400)
genes_use <- sample(rownames(spe_full), 30)
spe <- spe_full[genes_use, cells_use]
sd <- spe_to_spatialdata(spe)

# Table of a SpatialData object, by name or index.
sd_table <- function(sd, table = 1) spatialdataR::tables(sd)[[table]]

# Add a patch column to both the SpatialExperiment and its SpatialData copy,
# and give the latter the patch polygons and patch table that
# getPatches.sd() would create.
with_patch <- function(patch) {
  spe_patch <- spe
  SummarizedExperiment::colData(spe_patch)$patch <- patch
  sd_patch <- spe_to_spatialdata(spe_patch)
  xy <- SpaceMosaic:::.sdCoords(sd_patch, sd_table(sd_patch))
  polys <- getPatchPolys(xy = xy, patch = patch)
  spatialdataR::shape(sd_patch, "patch_polys") <- SpaceMosaic:::.sdShape(
    SpaceMosaic:::.patchPolysToSf(polys), instance_key = "patch")
  ids <- unique(as.character(patch[!is.na(patch)]))
  ids <- ids[order(as.numeric(ids))]
  patches <- SingleCellExperiment::SingleCellExperiment(
    colData = S4Vectors::DataFrame(row.names = ids))
  spatialdataR::table(sd_patch, "patches") <-
    SpaceMosaic:::.sdAnnotate(patches, "patch_polys", "patch", ids)
  list(spe = spe_patch, sd = sd_patch)
}

# Permutation p-values are seeded through BiocParallel, not set.seed().
moran_bp <- function() BiocParallel::SerialParam(RNGseed = 99)

test_that("spe_to_spatialdata keeps the table and coordinates of the SpatialExperiment", {
  sce <- sd_table(sd)

  expect_s4_class(sd, "SpatialData")
  expect_identical(spatialdataR::tableNames(sd), "table")
  expect_identical(spatialdataR::shapeNames(sd), "shape1")
  expect_identical(colnames(sce), colnames(spe))
  expect_identical(rownames(sce), rownames(spe))
  expect_identical(
    SummarizedExperiment::assayNames(sce), SummarizedExperiment::assayNames(spe)
  )
  expect_equal(
    SummarizedExperiment::assay(sce, "logcounts"),
    SummarizedExperiment::assay(spe, "logcounts")
  )
  expect_equal(
    SummarizedExperiment::colData(sce), SummarizedExperiment::colData(spe)
  )
  expect_equal(
    SingleCellExperiment::reducedDims(sce), SingleCellExperiment::reducedDims(spe)
  )
  expect_equal(
    unname(SpaceMosaic:::.sdCoords(sd, sce)),
    unname(SpatialExperiment::spatialCoords(spe))
  )
  expect_identical(rownames(SpaceMosaic:::.sdCoords(sd, sce)), colnames(spe))
})

test_that("coordinates are matched to cells by instance ID, not by position", {
  set.seed(1)
  perm <- sample(ncol(spe))
  sd_perm <- sd
  table_perm <- sd_table(sd_perm)[, perm]
  spatialdataR::table(sd_perm) <- table_perm

  expect_equal(
    unname(SpaceMosaic:::.sdCoords(sd_perm, sd_table(sd_perm))),
    unname(SpatialExperiment::spatialCoords(spe)[perm, ])
  )
})

test_that("spe_to_spatialdata declares the instance key of the cell shapes", {
  # Without one, spatialdataR matches tables to the geometries by row
  # position whenever it syncs them, e.g. when the table is subset.
  expect_identical(
    spatialdataR::instance_key(spatialdataR::shapes(sd)$shape1),
    "instance_id"
  )
  sd_full <- spe_to_spatialdata(spe_full)
  set.seed(2)
  keep <- sort(sample(ncol(spe_full), 500))
  spatialdataR::table(sd_full) <- sd_table(sd_full)[, keep]
  expect_identical(nrow(spatialdataR::shapes(sd_full)$shape1), 500L)
  expect_equal(
    unname(SpaceMosaic:::.sdCoords(sd_full, sd_table(sd_full))),
    unname(SpatialExperiment::spatialCoords(spe_full)[keep, ])
  )
})

test_that("coordinates match the SpatialExperiment on the full dataset", {
  # DuckDB does not preserve row order on larger tables, so cells must be
  # matched to geometries by instance ID rather than by position.
  sd_full <- spe_to_spatialdata(spe_full)
  for (i in 1:2) {
    expect_equal(
      unname(SpaceMosaic:::.sdCoords(sd_full, sd_table(sd_full))),
      unname(SpatialExperiment::spatialCoords(spe_full))
    )
  }
})

test_that("creating a new SpatialData object leaves earlier ones untouched", {
  # spatialdataR::SpatialDataShape() writes every data.frame to one shared
  # DuckDB table; spe_to_spatialdata() must not be affected by this.
  spe_sub <- spe[, spe$celltype == "Cancer.cells"]
  sd_a <- spe_to_spatialdata(spe)
  sd_b <- spe_to_spatialdata(spe_sub)
  invisible(spatialdataR::SpatialDataShape(data.frame(x = 1:3, y = 1:3)))

  expect_equal(
    unname(SpaceMosaic:::.sdCoords(sd_a, sd_table(sd_a))),
    unname(SpatialExperiment::spatialCoords(spe))
  )
  expect_equal(
    unname(SpaceMosaic:::.sdCoords(sd_b, sd_table(sd_b))),
    unname(SpatialExperiment::spatialCoords(spe_sub))
  )

  # Also when both are added to the same SpatialData object.
  sd_two <- spatialdataR::combine(
    sd_a,
    spe_to_spatialdata(spe_sub, shape_name = "shape2", table_name = "table2")
  )
  expect_equal(
    unname(SpaceMosaic:::.sdCoords(sd_two, sd_table(sd_two, "table"))),
    unname(SpatialExperiment::spatialCoords(spe))
  )
  expect_equal(
    unname(SpaceMosaic:::.sdCoords(sd_two, sd_table(sd_two, "table2"))),
    unname(SpatialExperiment::spatialCoords(spe_sub))
  )
})

test_that("embedCellNeighborhoods.sd matches embedCellNeighborhoods.spe", {
  expected <- embedCellNeighborhoods.spe(
    spe, embedding = "PCA", ks = c(5, 20), tissue = "sample_id", name = "Z_test"
  )
  result <- embedCellNeighborhoods.sd(
    sd, embedding = "PCA", ks = c(5, 20), tissue = "sample_id", name = "Z_test"
  )

  expect_s4_class(result, "SpatialData")
  expect_equal(
    SingleCellExperiment::reducedDim(sd_table(result), "Z_test"),
    SingleCellExperiment::reducedDim(expected, "Z_test")
  )
})

test_that("getPatches.sd matches getPatches.spe", {
  set.seed(123)
  expected <- getPatches.spe(
    spe, X = "distance_to_fibroblast", npatches = 4, n_iters = 3, verbose = FALSE
  )
  set.seed(123)
  result <- getPatches.sd(
    sd, X = "distance_to_fibroblast", npatches = 4, n_iters = 3, verbose = FALSE
  )
  result_table <- sd_table(result)

  expect_identical(result_table$patch, expected$patch)

  # Per-iteration assignments are stored as a reducedDim of the cell table,
  # which keeps no SpaceMosaic metadata ...
  expected_metadata <- S4Vectors::metadata(expected)$SpaceMosaic
  expect_identical(
    SingleCellExperiment::reducedDim(result_table, "patch_iterations"),
    expected_metadata$patch_iterations$membership_log
  )
  expect_null(S4Vectors::metadata(result_table)$SpaceMosaic)

  # ... patch-level results in a table annotating the polygons ...
  patches <- sd_table(result, "patches")
  diagnostics <- expected_metadata$patch_diagnostics
  expect_identical(colnames(patches), diagnostics$patch)
  expect_identical(spatialdataR::region(patches), "patch_polys")
  expect_identical(spatialdataR::instance_key(patches), "patch")
  expect_identical(spatialdataR::instances(patches), diagnostics$patch)
  expect_equal(
    as.data.frame(SummarizedExperiment::colData(patches)),
    `rownames<-`(diagnostics[, names(diagnostics) != "patch"], diagnostics$patch)
  )
  curve <- SingleCellExperiment::reducedDim(patches, "connectivity_curve")
  expected_curve <- expected_metadata$connectivity_curve
  expect_equal(
    curve[cbind(expected_curve$patch, paste0("k", expected_curve$k))],
    expected_curve$component_fraction
  )
  expect_equal(
    SingleCellExperiment::reducedDim(patches, "ss_log"),
    expected_metadata$patch_iterations$ss_log[diagnostics$patch, ]
  )
  expect_equal(
    S4Vectors::metadata(patches)$SpaceMosaic$assignment_summary,
    expected_metadata$assignment_summary
  )

  # ... and the polygons as a shapes element, one per patch, keyed by patch.
  expected_polys <- expected_metadata$patch_polys
  polys_shape <- spatialdataR::shapes(result)$patch_polys
  result_polys <- spatialdataR::data(polys_shape) |> sf::st_as_sf()
  expect_identical(names(sf::st_drop_geometry(result_polys)), "patch")
  expect_setequal(result_polys$patch, unique(expected_polys$patch))
  expect_identical(spatialdataR::instances(polys_shape), result_polys$patch)
  for (id in result_polys$patch) {
    vertices <- sf::st_coordinates(result_polys[result_polys$patch == id, ])
    hull <- as.matrix(expected_polys[expected_polys$patch == id, c("x", "y")])
    expect_equal(unname(vertices[, c("X", "Y")]), unname(rbind(hull, hull[1, ])))
  }
})

test_that("subsetting the patch table drops the polygons of excluded patches", {
  set.seed(123)
  result <- getPatches.sd(
    sd, X = "distance_to_fibroblast", npatches = 4, n_iters = 3, verbose = FALSE
  )
  patches <- sd_table(result, "patches")
  keep <- colnames(patches)[c(3, 1)]
  spatialdataR::table(result, "patches") <- patches[, keep]

  polys <- spatialdataR::data(spatialdataR::shapes(result)$patch_polys) |>
    sf::st_as_sf()
  expect_setequal(polys$patch, keep)
})

test_that("getPatches.sd stores patch results under `patch_shape` and `patch_table`", {
  set.seed(123)
  result <- getPatches.sd(
    sd, X = "distance_to_fibroblast", npatches = 4, n_iters = 3,
    patch_shape = "my_patches", patch_table = "my_patch_table", verbose = FALSE
  )

  expect_true("my_patches" %in% spatialdataR::shapeNames(result))
  expect_false("patch_polys" %in% spatialdataR::shapeNames(result))
  expect_identical(spatialdataR::tableNames(result), c("table", "my_patch_table"))
  expect_identical(
    spatialdataR::region(sd_table(result, "my_patch_table")), "my_patches"
  )
  # Cell coordinates are untouched by adding the polygons.
  expect_equal(
    unname(SpaceMosaic:::.sdCoords(result, sd_table(result))),
    unname(SpatialExperiment::spatialCoords(spe))
  )
})

test_that("getPatches.sd with Z matches getPatches.spe", {
  set.seed(123)
  expected <- getPatches.spe(
    spe, X = "distance_to_fibroblast", npatches = 4, Z = "Z", n_iters = 3,
    verbose = FALSE
  )
  set.seed(123)
  result <- getPatches.sd(
    sd, X = "distance_to_fibroblast", npatches = 4, Z = "Z", n_iters = 3,
    verbose = FALSE
  )

  expect_identical(sd_table(result)$patch, expected$patch)
})

test_that("getPatches.sd on a cell-subsetted object matches getPatches.spe", {
  spe_sub <- spe[, spe$celltype == "Cancer.cells"]
  sd_sub <- spe_to_spatialdata(spe_sub)

  set.seed(7)
  expected <- getPatches.spe(
    spe_sub, X = "distance_to_fibroblast", npatches = 4, n_iters = 3,
    verbose = FALSE
  )
  set.seed(7)
  result <- getPatches.sd(
    sd_sub, X = "distance_to_fibroblast", npatches = 4, n_iters = 3,
    verbose = FALSE
  )

  expect_identical(sd_table(result)$patch, expected$patch)
})

test_that("addSubset.sd adds the subset as a new shapes/table pair", {
  keep <- sd_table(sd)$celltype == "Cancer.cells"
  value <- sd_table(sd)[1:10, keep]
  result <- addSubset.sd(sd, value, table = "cancer_cells", shape = "cancer_shape")

  sub <- sd_table(result, "cancer_cells")
  expect_identical(colnames(sub), colnames(value))
  expect_identical(rownames(sub), rownames(value))
  expect_identical(spatialdataR::instances(sub), spatialdataR::instances(value))
  expect_identical(unique(spatialdataR::region(sub)), "cancer_shape")
  expect_equal(length(spatialdataR::shapes(result)$cancer_shape), sum(keep))

  # Coordinates of the subset are those of its cells in the SpatialExperiment.
  xy <- SpaceMosaic:::.sdCoords(result, sub)
  expected <- SpatialExperiment::spatialCoords(spe)[colnames(sub), ]
  expect_equal(unname(xy), unname(expected))

  # The original table and its geometries are untouched.
  expect_identical(sd_table(result, "table"), sd_table(sd))
  expect_equal(length(spatialdataR::shapes(result)$shape1), ncol(spe))
})

test_that("getPatches.sd on addSubset.sd output matches getPatches.spe", {
  spe_sub <- spe[, spe$celltype == "Cancer.cells"]
  sd_sub <- addSubset.sd(
    sd, sd_table(sd)[, sd_table(sd)$celltype == "Cancer.cells"],
    table = "cancer_cells", shape = "cancer_shape"
  )

  set.seed(7)
  expected <- getPatches.spe(
    spe_sub, X = "distance_to_fibroblast", npatches = 4, n_iters = 3,
    verbose = FALSE
  )
  set.seed(7)
  result <- getPatches.sd(
    sd_sub, X = "distance_to_fibroblast", npatches = 4, n_iters = 3,
    table = "cancer_cells", verbose = FALSE
  )

  expect_identical(sd_table(result, "cancer_cells")$patch, expected$patch)
})

test_that("addSubset.sd gives informative errors on invalid input", {
  value <- sd_table(sd)[, 1:20]
  expect_error(addSubset.sd(sd, as.matrix(SummarizedExperiment::assay(value)), "sub", "sub_shape"),
               "SingleCellExperiment")
  expect_error(addSubset.sd(sd, value, "sub", "shape1"), "must differ")
  expect_error(addSubset.sd(sd, value, c("a", "b"), "sub_shape"), "single")
  sd_sub <- addSubset.sd(sd, value, "sub", "sub_shape")
  expect_error(addSubset.sd(sd_sub, value, "other", "sub_shape"),
               "annotated by table")
  # Overwriting the same table and shapes element is allowed.
  expect_silent(addSubset.sd(sd_sub, value[, 1:10], "sub", "sub_shape"))
})

test_that("getPatches.sd stores only polygons and patch IDs when log_iters/patch_diagnostics are FALSE", {
  set.seed(123)
  expected <- getPatches.spe(
    spe, X = "distance_to_fibroblast", npatches = 4, n_iters = 3,
    log_iters = FALSE, patch_diagnostics = FALSE, verbose = FALSE
  )
  set.seed(123)
  result <- getPatches.sd(
    sd, X = "distance_to_fibroblast", npatches = 4, n_iters = 3,
    log_iters = FALSE, patch_diagnostics = FALSE, verbose = FALSE
  )
  result_table <- sd_table(result)

  expect_identical(result_table$patch, expected$patch)
  expect_null(S4Vectors::metadata(result_table)$SpaceMosaic)
  expect_identical(SingleCellExperiment::reducedDimNames(result_table),
                   SingleCellExperiment::reducedDimNames(sd_table(sd)))
  expect_identical(spatialdataR::shapeNames(result), c("shape1", "patch_polys"))

  patches <- sd_table(result, "patches")
  expect_setequal(colnames(patches), unique(stats::na.omit(expected$patch)))
  expect_identical(ncol(SummarizedExperiment::colData(patches)), 0L)
  expect_identical(SingleCellExperiment::reducedDimNames(patches), character())
  expect_null(S4Vectors::metadata(patches)$SpaceMosaic)
})

test_that("rerunning getPatches.sd with log_iters = FALSE removes the earlier iterations", {
  set.seed(123)
  logged <- getPatches.sd(
    sd, X = "distance_to_fibroblast", npatches = 4, n_iters = 3, verbose = FALSE
  )
  expect_true("patch_iterations" %in%
                SingleCellExperiment::reducedDimNames(sd_table(logged)))

  set.seed(456)
  result <- getPatches.sd(
    logged, X = "distance_to_fibroblast", npatches = 3, n_iters = 3,
    log_iters = FALSE, verbose = FALSE
  )
  expect_identical(SingleCellExperiment::reducedDimNames(sd_table(result)),
                   SingleCellExperiment::reducedDimNames(sd_table(sd)))
  expect_false("ss_log" %in%
                 SingleCellExperiment::reducedDimNames(sd_table(result, "patches")))
})

test_that("patchDE.sd matches patchDE.spe", {
  obj <- with_patch(rep(c("1", "2"), length.out = ncol(spe)))

  expected <- patchDE.spe(
    obj$spe, predictor_cols = "distance_to_fibroblast", method = "limma",
    return_residuals = TRUE, verbose = FALSE
  )
  result <- patchDE.sd(
    obj$sd, predictor_cols = "distance_to_fibroblast", method = "limma",
    return_residuals = TRUE, verbose = FALSE
  )

  expect_identical(names(result), c("de", "sd", "table"))
  expect_identical(result$table, "table")
  expect_equal(result$de, expected$de)
  expect_s4_class(result$sd, "SpatialData")
  # No results tables are added; the patch table is left untouched.
  expect_identical(spatialdataR::tableNames(result$sd), c("table", "patches"))
  expect_identical(sd_table(result$sd, "patches"), sd_table(obj$sd, "patches"))
  expect_equal(
    SummarizedExperiment::assay(sd_table(result$sd), "residuals"),
    SummarizedExperiment::assay(expected$spe, "residuals")
  )
})

test_that("patchDE.sd gives the same results for dense and sparse assays", {
  obj <- with_patch(rep(c("1", "2"), length.out = ncol(spe)))
  sd_dense <- obj$sd
  sce <- sd_table(sd_dense)
  SummarizedExperiment::assay(sce, "logcounts") <-
    as.matrix(SummarizedExperiment::assay(sce, "logcounts"))
  spatialdataR::table(sd_dense, "table") <- sce

  sparse <- patchDE.sd(
    obj$sd, predictor_cols = "distance_to_fibroblast", resid_mse = TRUE,
    return_residuals = TRUE, verbose = FALSE
  )
  dense <- patchDE.sd(
    sd_dense, predictor_cols = "distance_to_fibroblast", resid_mse = TRUE,
    return_residuals = TRUE, verbose = FALSE
  )

  expect_equal(dense$de, sparse$de)
  residuals <- SummarizedExperiment::assay(sd_table(dense$sd), "residuals")
  expect_identical(dimnames(residuals), dimnames(sce))
  expect_equal(residuals,
               SummarizedExperiment::assay(sd_table(sparse$sd), "residuals"))
})

test_that("patchDE.sd gives the same results in parallel", {
  obj <- with_patch(rep(c("1", "2"), length.out = ncol(spe)))

  serial <- patchDE.sd(
    obj$sd, predictor_cols = "distance_to_fibroblast", resid_mse = TRUE,
    return_residuals = TRUE, verbose = FALSE,
    BPPARAM = BiocParallel::SerialParam()
  )
  parallel <- patchDE.sd(
    obj$sd, predictor_cols = "distance_to_fibroblast", resid_mse = TRUE,
    return_residuals = TRUE, verbose = FALSE,
    BPPARAM = BiocParallel::SnowParam(workers = 2)
  )

  expect_identical(parallel$de, serial$de)
  expect_identical(SummarizedExperiment::assay(sd_table(parallel$sd), "residuals"),
                   SummarizedExperiment::assay(sd_table(serial$sd), "residuals"))
})

test_that("patchDE.sd with return_residuals = FALSE returns sd unchanged", {
  obj <- with_patch(rep(c("1", "2"), length.out = ncol(spe)))

  # method defaults to "hasty".
  expected <- patchDE.spe(
    obj$spe, predictor_cols = "distance_to_fibroblast", verbose = FALSE
  )
  result <- patchDE.sd(
    obj$sd, predictor_cols = "distance_to_fibroblast", verbose = FALSE
  )

  expect_equal(result$de, expected$de)
  expect_identical(result$sd, obj$sd)
})

test_that("patchDE.sd with pearson = TRUE matches patchDE.spe", {
  obj <- with_patch(rep(c("1", "2"), length.out = ncol(spe)))

  expected <- patchDE.spe(
    obj$spe, predictor_cols = "distance_to_fibroblast", assay = "counts",
    pearson = TRUE, tot = "total", verbose = FALSE
  )
  result <- patchDE.sd(
    obj$sd, predictor_cols = "distance_to_fibroblast", assay = "counts",
    pearson = TRUE, tot = "total", verbose = FALSE
  )

  expect_equal(result$de, expected$de)
})

test_that("patchMetaAnalysis.sd matches patchMetaAnalysis.spe", {
  obj <- with_patch(as.character(rep(1:3, length.out = ncol(spe))))

  de_spe <- patchDE.spe(
    obj$spe, predictor_cols = "distance_to_fibroblast", method = "limma",
    verbose = FALSE
  )
  de_sd <- patchDE.sd(
    obj$sd, predictor_cols = "distance_to_fibroblast", method = "limma",
    verbose = FALSE
  )

  expected <- patchMetaAnalysis.spe(de_spe, embedding_name = "Z")
  result <- patchMetaAnalysis.sd(de_sd, embedding_name = "Z")

  expect_identical(names(result), c("meta", "W"))
  expect_equal(result, expected)
})

test_that("patchMetaAnalysis.sd with summarize_subgroups = TRUE matches patchMetaAnalysis.spe", {
  obj <- with_patch(as.character(rep(1:3, length.out = ncol(spe))))

  de_spe <- patchDE.spe(
    obj$spe, predictor_cols = "distance_to_fibroblast", method = "limma",
    verbose = FALSE
  )
  de_sd <- patchDE.sd(
    obj$sd, predictor_cols = "distance_to_fibroblast", method = "limma",
    verbose = FALSE
  )

  expected <- patchMetaAnalysis.spe(
    de_spe, embedding_name = "Z", summarize_subgroups = TRUE,
    cellmeta_cols = "distance_to_fibroblast"
  )
  result <- patchMetaAnalysis.sd(
    de_sd, embedding_name = "Z", summarize_subgroups = TRUE,
    cellmeta_cols = "distance_to_fibroblast"
  )

  expect_identical(names(result), c("meta", "W", "subgroups_summary"))
  expect_equal(result, expected)
})

test_that("patchMetaAnalysis.sd returns W in the patch order of the meta-analysis", {
  # Patches appear in an order that differs from the sorted one, as strings
  # ("1", "10", "2", "3") or numbers.
  obj <- with_patch(rep(c("3", "10", "1", "2"), length.out = ncol(spe)))

  de_spe <- patchDE.spe(
    obj$spe, predictor_cols = "distance_to_fibroblast", verbose = FALSE
  )
  de_sd <- patchDE.sd(
    obj$sd, predictor_cols = "distance_to_fibroblast", verbose = FALSE
  )
  result <- patchMetaAnalysis.sd(de_sd, embedding_name = "Z")

  expect_identical(colnames(result$meta[[1]]$ests), c("3", "10", "1", "2"))
  expect_identical(rownames(result$W), colnames(result$meta[[1]]$ests))
  expect_equal(result, patchMetaAnalysis.spe(de_spe, embedding_name = "Z"))
})

test_that("patchMetaAnalysis.sd works after patchDE.sd with resid_mse = TRUE", {
  obj <- with_patch(as.character(rep(1:3, length.out = ncol(spe))))

  de_spe <- patchDE.spe(
    obj$spe, predictor_cols = "distance_to_fibroblast", verbose = FALSE
  )
  de_sd <- patchDE.sd(
    obj$sd, predictor_cols = "distance_to_fibroblast", resid_mse = TRUE,
    verbose = FALSE
  )
  expect_true("resid_mse" %in% names(de_sd$de))

  expected <- patchMetaAnalysis.spe(de_spe, embedding_name = "Z")
  result <- patchMetaAnalysis.sd(de_sd, embedding_name = "Z")

  expect_equal(result, expected)
})

test_that("getMoranGlobal.sd matches getMoranGlobal.spe", {
  obj <- with_patch(rep(c("1", "2"), length.out = ncol(spe)))

  de_spe <- patchDE.spe(
    obj$spe, predictor_cols = "distance_to_fibroblast", method = "limma",
    return_residuals = TRUE, verbose = FALSE
  )
  de_sd <- patchDE.sd(
    obj$sd, predictor_cols = "distance_to_fibroblast", method = "limma",
    return_residuals = TRUE, verbose = FALSE
  )

  expected <- getMoranGlobal.spe(de_spe$spe, k = 5, n_permutations = 19,
                                 verbose = FALSE, BPPARAM = moran_bp())
  result <- getMoranGlobal.sd(de_sd$sd, k = 5, n_permutations = 19,
                              verbose = FALSE, BPPARAM = moran_bp())

  expect_s3_class(result, "data.frame")
  expect_equal(result, expected)
})

test_that("getMoranGlobal.sd with OLS inference matches getMoranGlobal.spe", {
  obj <- with_patch(rep(c("1", "2"), length.out = ncol(spe)))

  de_spe <- patchDE.spe(
    obj$spe, predictor_cols = "distance_to_fibroblast", method = "limma",
    return_residuals = TRUE, verbose = FALSE
  )
  de_sd <- patchDE.sd(
    obj$sd, predictor_cols = "distance_to_fibroblast", method = "limma",
    return_residuals = TRUE, verbose = FALSE
  )

  expected <- getMoranGlobal.spe(de_spe$spe, k = 5, inference_method = "ols",
                                 predictor_cols = "distance_to_fibroblast",
                                 verbose = FALSE)
  result <- getMoranGlobal.sd(de_sd$sd, k = 5, inference_method = "ols",
                              predictor_cols = "distance_to_fibroblast",
                              verbose = FALSE)

  expect_equal(result, expected)
  expect_error(getMoranGlobal.sd(de_sd$sd, inference_method = "ols"),
               "predictor_cols must be")
  expect_error(getMoranGlobal.sd(de_sd$sd, predictor_cols = "distance_to_fibroblast"),
               "only used when inference_method")
})

test_that("getMoranGlobal.sd on a gene-subsetted table matches getMoranGlobal.spe", {
  obj <- with_patch(rep(c("1", "2"), length.out = ncol(spe)))

  de_spe <- patchDE.spe(
    obj$spe, predictor_cols = "distance_to_fibroblast", method = "limma",
    return_residuals = TRUE, verbose = FALSE
  )
  sd_gene_sub <- patchDE.sd(
    obj$sd, predictor_cols = "distance_to_fibroblast", method = "limma",
    return_residuals = TRUE, verbose = FALSE
  )$sd
  spatialdataR::table(sd_gene_sub, "table") <- sd_table(sd_gene_sub)[1:10, ]

  expected <- getMoranGlobal.spe(de_spe$spe[1:10, ], k = 5, n_permutations = 19,
                                 verbose = FALSE, BPPARAM = moran_bp())
  result <- getMoranGlobal.sd(sd_gene_sub, k = 5, n_permutations = 19,
                              verbose = FALSE, BPPARAM = moran_bp())

  expect_equal(result, expected)
  expect_setequal(result$gene, rownames(spe)[1:10])
})

test_that("getMoranGlobal.sd works when patchDE.sd has not been run", {
  obj <- with_patch(rep(c("1", "2"), length.out = ncol(spe)))
  sce <- sd_table(obj$sd)
  SummarizedExperiment::assay(sce, "residuals") <-
    as.matrix(SummarizedExperiment::assay(sce, "logcounts"))
  spatialdataR::table(obj$sd, "table") <- sce
  spe_res <- obj$spe
  SummarizedExperiment::assay(spe_res, "residuals") <-
    as.matrix(SummarizedExperiment::assay(spe_res, "logcounts"))

  expected <- getMoranGlobal.spe(spe_res, k = 5, n_permutations = 19,
                                 verbose = FALSE, BPPARAM = moran_bp())
  result <- getMoranGlobal.sd(obj$sd, k = 5, n_permutations = 19,
                              verbose = FALSE, BPPARAM = moran_bp())

  expect_equal(result, expected)
})

test_that("rerunning getPatches.sd removes other tables annotating the replaced polygons", {
  set.seed(3)
  sd_p <- getPatches.sd(sd, X = "distance_to_fibroblast", npatches = 4,
                        n_iters = 3, verbose = FALSE)
  # A user table annotating the patch polygons.
  sd_p <- SpaceMosaic:::.sdSetTable(sd_p, "on_polys",
                                    sd_table(sd_p, "patches"), sync = FALSE)
  expect_identical(spatialdataR::tableNames(sd_p),
                   c("table", "patches", "on_polys"))

  set.seed(4)
  expect_message(
    result <- getPatches.sd(sd_p, X = "distance_to_fibroblast", npatches = 3,
                            n_iters = 3, verbose = FALSE),
    "'on_polys'"
  )
  expect_identical(spatialdataR::tableNames(result), c("table", "patches"))

  # Tables annotating other patch polygons are kept.
  set.seed(4)
  other <- getPatches.sd(sd_p, X = "distance_to_fibroblast", npatches = 3,
                         n_iters = 3, patch_shape = "other_polys",
                         patch_table = "other_patches",
                         patch_column = "other_patch", verbose = FALSE)
  expect_identical(spatialdataR::tableNames(other),
                   c("table", "patches", "on_polys", "other_patches"))
})

test_that("getPatches.sd stores only patches with a polygon in the patch table", {
  # Patch "4" has two cells, so it has no polygon.
  patch <- as.character(c(rep(1:3, length.out = ncol(spe) - 2), 4, 4))
  local_mocked_bindings(getPatches = function(...) patch)
  result <- getPatches.sd(sd, X = "distance_to_fibroblast", npatches = 4,
                          log_iters = FALSE, patch_diagnostics = FALSE,
                          verbose = FALSE)
  polys <- spatialdataR::data(spatialdataR::shapes(result)$patch_polys) |>
    sf::st_as_sf()
  patches <- sd_table(result, "patches")
  expect_identical(colnames(patches), c("1", "2", "3"))
  expect_identical(as.character(polys$patch), colnames(patches))
  expect_identical(sd_table(result)$patch, patch)
})

test_that("getPatches.sd without polygons removes the earlier patches", {
  set.seed(3)
  sd_p <- getPatches.sd(sd, X = "distance_to_fibroblast", npatches = 4,
                        n_iters = 3, verbose = FALSE)
  patch <- as.character(rep(1:200, each = 2))
  local_mocked_bindings(getPatches = function(...) patch)
  expect_warning(
    expect_message(
      result <- getPatches.sd(sd_p, X = "distance_to_fibroblast",
                              npatches = 200, log_iters = FALSE,
                              patch_diagnostics = FALSE, verbose = FALSE),
      "'patches', as no patch has three or more cells"),
    "No patch has three or more cells")
  expect_identical(spatialdataR::tableNames(result), "table")
  expect_false("patch_polys" %in% spatialdataR::shapeNames(result))
  expect_identical(sd_table(result)$patch, patch)
})

test_that("getPatches.sd does not overwrite the cell table or geometries", {
  expect_error(getPatches.sd(sd, X = "distance_to_fibroblast", npatches = 4,
                             patch_shape = "shape1"),
               "`patch_shape` must differ from the element the cell table")
  expect_error(getPatches.sd(sd, X = "distance_to_fibroblast", npatches = 4,
                             patch_table = "table"),
               "`patch_table` \\('table'\\) must differ")
  expect_error(getPatches.sd(sd, X = "distance_to_fibroblast", npatches = 4,
                             patch_shape = NA_character_),
               "`patch_shape` must be a single non-empty")
  expect_identical(spatialdataR::tableNames(sd), "table")
})

test_that("the `table` argument selects which table is used and modified", {
  spe_sub <- spe[, spe$celltype == "Cancer.cells"]
  sd_two <- spatialdataR::combine(
    sd,
    spe_to_spatialdata(spe_sub, shape_name = "shape2", table_name = "table2")
  )
  expect_identical(spatialdataR::tableNames(sd_two), c("table", "table2"))

  set.seed(7)
  expected <- getPatches.spe(
    spe_sub, X = "distance_to_fibroblast", npatches = 4, n_iters = 3,
    verbose = FALSE
  )
  set.seed(7)
  by_name <- getPatches.sd(
    sd_two, X = "distance_to_fibroblast", npatches = 4, n_iters = 3,
    table = "table2", verbose = FALSE
  )
  set.seed(7)
  by_index <- getPatches.sd(
    sd_two, X = "distance_to_fibroblast", npatches = 4, n_iters = 3,
    table = 2, verbose = FALSE
  )

  expect_identical(sd_table(by_name, "table2")$patch, expected$patch)
  expect_identical(sd_table(by_index, "table2")$patch, expected$patch)
  expect_null(sd_table(by_name, "table")$patch)

  # patchDE.sd returns the name of the table it used (also when given an
  # index), and patchMetaAnalysis.sd uses that table by default.
  de_sd <- patchDE.sd(
    by_name, predictor_cols = "distance_to_fibroblast", table = 2,
    verbose = FALSE
  )
  de_spe <- patchDE.spe(
    expected, predictor_cols = "distance_to_fibroblast", verbose = FALSE
  )
  expect_identical(de_sd$table, "table2")
  expect_equal(de_sd$de, de_spe$de)
  expected_meta <- patchMetaAnalysis.spe(de_spe, embedding_name = "Z")
  expect_equal(patchMetaAnalysis.sd(de_sd, embedding_name = "Z"),
               expected_meta)

  # Renaming the table in `sd` requires updating `table` too.
  renamed <- de_sd
  spatialdataR::tableNames(renamed$sd)[2] <- "cancer"
  expect_error(patchMetaAnalysis.sd(renamed, embedding_name = "Z"),
               "no table 'table2'.*update `patchDE_result\\$table`")
  renamed$table <- "cancer"
  expect_equal(
    patchMetaAnalysis.sd(renamed, embedding_name = "Z"),
    expected_meta
  )
})

test_that("patchMetaAnalysis.sd uses the table patchDE.sd ran on, not the first one", {
  # Both tables have patch assignments with the same IDs: the subset keeps
  # the patch column of the full table.
  set.seed(5)
  sd_p <- getPatches.sd(sd, X = "distance_to_fibroblast", npatches = 3,
                        n_iters = 3, verbose = FALSE)
  keep <- sd_table(sd_p)$celltype == "Cancer.cells"
  sd_p <- addSubset.sd(sd_p, sd_table(sd_p)[, keep], table = "cancer",
                       shape = "cancer_shape")
  spe_sub <- spe[, keep]
  spe_sub$patch <- sd_table(sd_p, "cancer")$patch

  de_sd <- patchDE.sd(sd_p, predictor_cols = "distance_to_fibroblast",
                      table = "cancer", verbose = FALSE)
  de_spe <- patchDE.spe(spe_sub, predictor_cols = "distance_to_fibroblast",
                        verbose = FALSE)
  expect_equal(patchMetaAnalysis.sd(de_sd, embedding_name = "Z"),
               patchMetaAnalysis.spe(de_spe, embedding_name = "Z"))
})

test_that(".sd wrappers give informative errors on invalid input", {
  expect_error(getPatches.sd(spe, X = "distance_to_fibroblast", npatches = 4),
               "must be a SpatialData object")
  expect_error(getPatches.sd(sd, X = "distance_to_fibroblast", npatches = 4,
                             table = "nope"),
               "invalid .i.")
  expect_error(getPatches.sd(sd, X = "distance_to_fibroblast", npatches = 4,
                             table = 5),
               "invalid .i.")
  expect_error(getPatches.sd(sd, X = "nope", npatches = 4),
               "not columns of colData")
  expect_error(embedCellNeighborhoods.sd(sd, embedding = "nope"),
               "not found in reducedDimNames")
  expect_error(patchDE.sd(sd, predictor_cols = "distance_to_fibroblast",
                          patch_column = "nope"),
               "not found in colData")
  expect_error(patchMetaAnalysis.sd(list(de = list(), sd = sd)),
               "must be a list with `de`, `sd` and `table` elements")
  expect_error(patchMetaAnalysis.sd(with_patch(rep("1", ncol(spe)))$sd),
               "must be a list with `de`, `sd` and `table` elements")
  expect_error(patchMetaAnalysis.sd(list(de = list(), sd = spe, table = 1)),
               "must be a SpatialData object")
  expect_error(patchMetaAnalysis.sd(list(de = list(), sd = sd, table = 1)),
               "must be a named list")
  expect_error(getMoranGlobal.sd(sd), "not found in assay names")
})

test_that("getMoranLocal.sd matches getMoranLocal.spe", {
  obj <- with_patch(rep(c("1", "2"), length.out = ncol(spe)))

  de_spe <- patchDE.spe(
    obj$spe, predictor_cols = "distance_to_fibroblast", method = "limma",
    return_residuals = TRUE, verbose = FALSE
  )
  sd_de <- patchDE.sd(
    obj$sd, predictor_cols = "distance_to_fibroblast", method = "limma",
    return_residuals = TRUE, verbose = FALSE
  )$sd
  # Keep the cell-level output small.
  spatialdataR::table(sd_de, "table") <- sd_table(sd_de)[1:3, ]

  expected <- getMoranLocal.spe(de_spe$spe[1:3, ], k = 5, verbose = FALSE)
  result <- getMoranLocal.sd(sd_de, k = 5, verbose = FALSE)
  expect_equal(result, expected)
  expect_identical(unique(result$cell_id), colnames(sd_table(sd_de)))

  expected <- getMoranLocal.spe(de_spe$spe[1:3, ], k = 5,
                                inference_method = "ols",
                                predictor_cols = "distance_to_fibroblast",
                                verbose = FALSE)
  result <- getMoranLocal.sd(sd_de, k = 5, inference_method = "ols",
                             predictor_cols = "distance_to_fibroblast",
                             verbose = FALSE)
  expect_equal(result, expected)
  expect_true(any(result$inference_status == "ok"))
})

test_that("getMoranLocal.sd validates its inputs", {
  obj <- with_patch(rep(c("1", "2"), length.out = ncol(spe)))
  expect_error(getMoranLocal.sd(obj$sd, verbose = FALSE),
               "not found in assay names")
  expect_error(getMoranLocal.sd(obj$sd, assay_name = "logcounts",
                                patch_column = "nope", verbose = FALSE),
               "not found in colData")
  expect_error(getMoranLocal.sd(obj$sd, assay_name = "logcounts",
                                inference_method = "ols", verbose = FALSE),
               "predictor_cols must be")
  expect_error(getMoranLocal.sd(obj$sd, assay_name = "logcounts",
                                predictor_cols = "distance_to_fibroblast",
                                verbose = FALSE),
               "only used when inference_method")
})

test_that(".sd wrappers take coordinates from a labels element", {
  # The table of spatialdataR's blobs example annotates a labels element.
  blobs <- suppressMessages(spatialdataR::readSpatialData(
    system.file("extdata", "blobs.zarr", package = "spatialdataR")))
  tab <- sd_table(blobs)
  expect_true(spatialdataR::region(tab) %in% spatialdataR::labelNames(blobs))

  xy <- SpaceMosaic:::.sdCoords(blobs, tab)
  ct <- spatialdataR::centroids(
    spatialdataR::labels(blobs)[[spatialdataR::region(tab)]], as = "matrix")
  idx <- match(spatialdataR::instances(tab), ct[, "i"])
  expect_equal(unname(xy), unname(ct[idx, c("x", "y")]))
  expect_identical(rownames(xy), colnames(tab))

  SummarizedExperiment::colData(tab)$g <- xy[, 1]
  spatialdataR::table(blobs, 1) <- tab
  result <- suppressWarnings(getPatches.sd(blobs, X = "g", npatches = 2,
                                           verbose = FALSE))
  expect_false(anyNA(sd_table(result)$patch))
})

test_that(".sdCoords requires fully annotated tables", {
  tab <- sd_table(sd)
  coords <- function(tab, sd_use = sd) SpaceMosaic:::.sdCoords(sd_use, tab)

  several <- tab
  spatialdataR::regions(several) <- rep(c("shape1", "other"),
                                        length.out = ncol(tab))
  expect_error(coords(several), "annotates several elements")
  unknown <- tab
  spatialdataR::regions(unknown) <- "nope"
  expect_error(coords(unknown), "not a shapes or labels element")
  no_region <- tab
  spatialdataR::regions(no_region) <- NULL
  expect_error(coords(no_region), "has no region")

  no_key <- tab
  attrs <- SingleCellExperiment::int_metadata(no_key)$spatialdata_attrs
  attrs$instance_key <- NULL
  SingleCellExperiment::int_metadata(no_key)$spatialdata_attrs <- attrs
  expect_error(coords(no_key), "no instance key")
  dup_ids <- tab
  spatialdataR::instances(dup_ids) <- rep(1L, ncol(tab))
  expect_error(coords(dup_ids), "must be present, non-missing and unique")
  bad_ids <- tab
  spatialdataR::instances(bad_ids) <- seq_len(ncol(tab)) + 1e6
  expect_error(coords(bad_ids), "have no matching geometry")

  sd_no_ids <- sd
  spatialdataR::shape(sd_no_ids, "shape1") <- SpaceMosaic:::.sdShape(
    sf::st_as_sf(data.frame(x = seq_len(ncol(tab)), y = 0),
                 coords = c("x", "y")))
  expect_error(coords(tab, sd_no_ids), "has no instance ID column")
})

test_that(".sd wrappers detect geometries dropped by spatialdataR", {
  # A shapes element holding its instance IDs in a column, as Python
  # spatialdata writes them, but without declaring an instance key: when the
  # table is attached, spatialdataR matches it by row position and drops the
  # geometries whose position is not an instance ID.
  n <- 20
  ids <- seq(10L, by = 10L, length.out = n)
  pts <- sf::st_as_sf(data.frame(x = seq_len(n), y = 0, cell_id = ids),
                      coords = c("x", "y"))
  tab <- SingleCellExperiment::SingleCellExperiment(
    assays = list(counts = matrix(1, 2, n, dimnames = list(
      c("g1", "g2"), paste0("c", ids)))),
    colData = S4Vectors::DataFrame(x = seq_len(n), patch = rep(1:2, n / 2),
                                   row.names = paste0("c", ids))
  )
  tab <- SpaceMosaic:::.sdAnnotate(tab, "cells", "cell_id", ids)
  broken <- spatialdataR::SpatialData(
    shapes = list(cells = SpaceMosaic:::.sdShape(pts)),
    tables = list(table = tab)
  )
  expect_lt(nrow(spatialdataR::shapes(broken)$cells), n)

  expect_error(SpaceMosaic:::.sdCoords(broken, sd_table(broken)),
               "does not declare an instance key")
  expect_error(patchDE.sd(broken, predictor_cols = "x",
                          return_residuals = TRUE),
               "does not declare an instance key")
})
