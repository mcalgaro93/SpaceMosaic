# Internal helpers -----------------------------------------------------------

# spatialdataR, and sf, duckspatial and DBI, which the helpers below use to
# read and write shapes, are only suggested: require them when a function
# needs them.
.require_spatialdataR <- function() {
    pkgs <- c("spatialdataR", "sf", "duckspatial", "DBI")
    missing <- pkgs[!vapply(pkgs, requireNamespace, logical(1),
                            quietly = TRUE)]
    if (length(missing) > 0) {
        msg <- paste0(
            "The package(s) ", paste0("'", missing, "'", collapse = ", "),
            " are required to use this function. Please install them with ",
            "'BiocManager::install(c(",
            paste0("\"", missing, "\"", collapse = ", "), "))'.")
        cli::cli_abort(c("x" = msg))
    }
    invisible(TRUE)
}

# Check that `sd` is a SpatialData object with at least one table, and fail
# otherwise: the wrappers need a table, and spatialdataR::table() would
# silently return NULL instead of erroring.
.check_sd <- function(sd) {
    if (!methods::is(sd, "SpatialData")) {
        stop("`sd` must be a SpatialData object.")
    }
    if (length(spatialdataR::tables(sd)) == 0) {
        stop("`sd` has no tables.")
    }
    invisible(TRUE)
}

# Extract a cells x 2 matrix of spatial coordinates, with rownames matching
# `colnames(sce)`, from the shapes or labels element annotated by `sce` (its
# `region`). Cells are matched to geometries (or label IDs) by instance ID,
# so `sce` must be fully annotated: matching by position is unreliable
# because DuckDB does not preserve the row order of shapes. Non-point
# geometries (e.g. cell polygons) and labels are reduced to their centroids.
.sdCoords <- function(sd, sce) {
    label_names <- spatialdataR::labelNames(sd)
    region <- unique(spatialdataR::region(sce))
    if (is.null(region)) {
        stop("The table does not annotate a shapes or labels element (it has ",
             "no region).")
    } else if (length(region) != 1L) {
        stop("The table annotates several elements (",
             paste(region, collapse = ", "), "); only tables annotating a ",
             "single shapes or labels element are supported.")
    } else if (!region %in% c(spatialdataR::shapeNames(sd), label_names)) {
        stop("The table annotates '", region, "', which is not a shapes or ",
             "labels element of `sd`.")
    }
    ik <- spatialdataR::meta(sce)$instance_key
    if (is.null(ik)) {
        stop("The table has no instance key, so its cells cannot be matched ",
             "to the geometries of '", region, "'.")
    }
    ids <- spatialdataR::instances(sce)
    if (length(ids) != ncol(sce) || anyNA(ids) || anyDuplicated(ids)) {
        stop("The instance IDs of the table (column '", ik, "') must be ",
             "present, non-missing and unique for every cell.")
    }

    if (region %in% label_names) {
        # One centroid per label ID (the instance IDs).
        xy <- spatialdataR::centroids(spatialdataR::labels(sd)[[region]],
                                      as = "matrix")
        element_ids <- xy[, "i"]
        xy <- xy[, c("x", "y"), drop = FALSE]
        colnames(xy) <- c("X", "Y")
    } else {
        geom <- sf::st_as_sf(spatialdataR::data(spatialdataR::shapes(sd)[[region]]))
        if (!ik %in% names(geom)) {
            stop("Shapes element '", region, "' has no instance ID column '",
                 ik, "' to match the cells of the table against.")
        }
        element_ids <- geom[[ik]]
    }

    idx <- match(ids, element_ids)
    if (anyNA(idx)) {
        # spatialdataR matches tables to a shapes element without a declared
        # instance key by row position whenever it reads or stores a table,
        # dropping the geometries whose position is not an instance ID.
        undeclared <- !region %in% label_names && is.null(tryCatch(
            spatialdataR::instance_key(spatialdataR::shapes(sd)[[region]]),
            error = function(e) NULL))
        stop(sum(is.na(idx)), " cell(s) in the table have no matching ",
             "geometry or label in element '", region, "'.",
             if (undeclared) paste0(
                 " Shapes element '", region, "' does not declare an ",
                 "instance key, so spatialdataR may have dropped these ",
                 "geometries when reading or storing a table (a known ",
                 "spatialdataR bug)."))
    }
    if (!region %in% label_names) {
        if (!all(sf::st_geometry_type(geom) == "POINT")) {
            geom <- sf::st_centroid(sf::st_geometry(geom))
        }
        xy <- sf::st_coordinates(geom)[, c("X", "Y"), drop = FALSE]
    }
    xy <- xy[idx, , drop = FALSE]
    rownames(xy) <- colnames(sce)
    xy
}

# Wrap an sf object as a SpatialDataShape. spatialdataR::SpatialDataShape()
# writes every data.frame/sf it receives to the same DuckDB table
# ("sdShape"), overwriting the geometries of all previously created shapes.
# Writing `x` to a uniquely named table ourselves and passing the resulting
# duckspatial_df avoids this.
# spatialdataR subsets shapes by position (filter(row_number() %in% i)), which
# only selects the right rows if DuckDB returns them in a stable order; with
# several threads it does not, so the connection is made single-threaded.
# `instance_key` names the column of `x` holding instance IDs; without one,
# spatialdataR uses row positions, which tables cannot be matched against
# reliably.
.sdShape <- function(x, instance_key = NULL) {
    conn <- suppressMessages(duckspatial::ddbs_create_conn())
    DBI::dbExecute(conn, "SET threads = 1")
    table_id <- basename(tempfile("sdShape_"))
    suppressWarnings(suppressMessages(
        duckspatial::ddbs_write_table(
            conn = conn, data = x, name = table_id,
            overwrite = FALSE, temp_view = FALSE)
    ))
    x_duck <- duckspatial::as_duckspatial_df(
        x = table_id, conn = conn, crs = NA_character_,
        geom_col = attr(x, "sf_column"))
    meta <- spatialdataR::SpatialDataAttrs(type = "shape")
    if (!is.null(instance_key)) {
        spatialdataR::instance_key(meta) <- instance_key
    }
    spatialdataR::SpatialDataShape(x_duck, meta = meta)
}

# Store the table `value` as `tables(sd)[[i]]`. spatialdataR's `table<-` then
# subsets every shapes element the table annotates to the table's instances
# (.sync_shapes_on_drop()), which runs several DuckDB queries and leaves
# temporary views in the connection that make every later query slower, even
# when nothing is dropped. When `value` annotates the same region with the
# same instance IDs, in the same order, as the table it replaces, that sync is
# a no-op, so the table is written to the slot directly. `sync = FALSE` skips
# the sync also for a new table, when the caller has just created the
# annotated geometries to match it (one per instance, in instance order).
# Otherwise this falls back to `table<-`.
.sdSetTable <- function(sd, i, value, sync = NA) {
    if (is.numeric(i)) i <- spatialdataR::tableNames(sd)[i]
    if (is.na(sync)) {
        sync <- TRUE
        if (i %in% spatialdataR::tableNames(sd)) {
            old <- spatialdataR::table(sd, i)
            sync <- !(identical(spatialdataR::region(old),
                                spatialdataR::region(value)) &&
                      identical(spatialdataR::meta(old)$instance_key,
                                spatialdataR::meta(value)$instance_key) &&
                      identical(spatialdataR::instances(old),
                                spatialdataR::instances(value)))
        }
    }
    if (sync) {
        spatialdataR::table(sd, i) <- value
        return(sd)
    }
    tabs <- methods::slot(sd, "tables")
    tabs[[i]] <- value
    # Like spatialdataR's setters, this does not validate the whole object
    # (slot<- only checks the class of the table list).
    methods::slot(sd, "tables") <- tabs
    sd
}

# Make the table `y` annotate the shapes element `region`: column i of `y` is
# the geometry whose `instance_key` column equals `ids[i]`. spatialdataR does
# not export `region_key<-`, and `regions<-` fails on a table without a
# region key, so the key is written to the table's attributes directly.
.sdAnnotate <- function(y, region, instance_key, ids) {
    attrs <- SingleCellExperiment::int_metadata(y)$spatialdata_attrs
    attrs$region_key <- "region"
    SingleCellExperiment::int_metadata(y)$spatialdata_attrs <- attrs
    spatialdataR::instance_key(y) <- instance_key
    spatialdataR::regions(y) <- region
    spatialdataR::instances(y) <- ids
    y
}

# Results tables ---------------------------------------------------------------
#
# patchDE.sd(), patchMetaAnalysis.sd() and getMoranGlobal.sd() each store
# their results in a table of their own (by default "patches_de",
# "patches_meta" and "patches_moran"), with one row per gene and one column
# per patch. Like the patch table created by getPatches.sd() ("patches"),
# which keeps the patch-level information, they annotate the patch polygons,
# so every table has the same columns and instance IDs. Rerunning one
# analysis replaces only its own table. patchResults() reads them back.

# Default names of the results tables, by analysis.
.resultTableDefaults <- c(patchDE = "patches_de",
                          patchMetaAnalysis = "patches_meta",
                          getMoranGlobal = "patches_moran")

# Check that `x`, the name of a table to write, is a single non-empty string
# that differs from the names in `not` (the tables the caller reads).
.checkTableName <- function(x, arg, not = character()) {
    if (!is.character(x) || length(x) != 1L || is.na(x) || !nzchar(x)) {
        stop("`", arg, "` must be a single non-empty character string.")
    }
    if (x %in% not) {
        stop("`", arg, "` ('", x, "') must differ from the tables it is ",
             "computed from (", paste0("'", not, "'", collapse = ", "), ").")
    }
    invisible(x)
}

# Fail with an informative message unless `sd` has a table `name`, which
# `what` describes; `hint` says how to create it.
.checkTableExists <- function(sd, name, what, hint) {
    if (!name %in% spatialdataR::tableNames(sd)) {
        stop("`sd` has no ", what, " '", name, "'; ", hint, ".")
    }
    invisible(name)
}

# New results table with one row per gene in `genes` and the columns of the
# table `like` (a patch or results table), annotating the same patch polygons
# with the same instance IDs.
.patchResultTable <- function(like, genes) {
    y <- SingleCellExperiment::SingleCellExperiment(
        rowData = S4Vectors::DataFrame(row.names = genes),
        colData = S4Vectors::DataFrame(row.names = colnames(like))
    )
    .sdAnnotate(y, spatialdataR::region(like),
                spatialdataR::instance_key(like),
                spatialdataR::instances(like))
}

# Store the results table `y`, built by .patchResultTable() from a table of
# `sd`. It has the instances of that table, whose polygons spatialdataR has
# already matched to them, so there is nothing to drop from the polygons.
.sdSetResultTable <- function(sd, name, y) {
    .sdSetTable(sd, name, y, sync = FALSE)
}

# Remove the tables `drop` from `sd`, saying why. They are removed from the
# slot directly: spatialdataR's `table<-` would also resync the geometries.
.sdDropTables <- function(sd, drop, reason) {
    if (length(drop) == 0) return(sd)
    message("Removing table(s) ", paste0("'", drop, "'", collapse = ", "),
            ", ", reason, ".")
    tabs <- methods::slot(sd, "tables")
    tabs[drop] <- NULL
    methods::slot(sd, "tables") <- tabs
    sd
}

# Names of the tables of `sd` whose SpaceMosaic metadata entry `type` has
# field `field` equal to `value`, e.g. the meta-analysis tables computed
# from a given DE table.
.sdTablesFrom <- function(sd, type, field, value) {
    nms <- spatialdataR::tableNames(sd)
    nms[vapply(nms, function(t) {
        info <- S4Vectors::metadata(spatialdataR::table(sd, t))$SpaceMosaic[[type]]
        identical(info[[field]], value)
    }, logical(1))]
}

# Store the genes x patches matrices in `mats` as assays of the results table
# `y`, matched to its rows and columns by name. Entries of `y` without a
# match are NA; genes and patches of `mats` missing from `y` are dropped
# with a warning.
.patchTableAssays <- function(y, mats) {
    dropped_genes <- unique(unlist(lapply(mats, function(m)
        setdiff(rownames(m), rownames(y)))))
    dropped_patches <- unique(unlist(lapply(mats, function(m)
        setdiff(colnames(m), colnames(y)))))
    if (length(dropped_genes) > 0) {
        warning(length(dropped_genes), " gene(s) are not rows of the patch ",
                "table and were dropped: ",
                paste(utils::head(dropped_genes, 5), collapse = ", "),
                if (length(dropped_genes) > 5) ", ...")
    }
    if (length(dropped_patches) > 0) {
        warning(length(dropped_patches), " patch(es) are not columns of the ",
                "patch table and were dropped from the results: ",
                paste(dropped_patches, collapse = ", "))
    }
    for (nm in names(mats)) {
        m <- mats[[nm]]
        full <- matrix(NA, nrow(y), ncol(y), dimnames = dimnames(y))
        storage.mode(full) <- storage.mode(m)
        i <- match(rownames(m), rownames(y))
        j <- match(colnames(m), colnames(y))
        full[i[!is.na(i)], j[!is.na(j)]] <-
            m[!is.na(i), !is.na(j), drop = FALSE]
        SummarizedExperiment::assay(y, nm) <- full
    }
    y
}

# Convert the vertex data frame returned by getPatchPolys() (columns `x`, `y`,
# `patch` and optional per-patch annotations) to an sf object with one
# polygon per patch and the annotations as attributes.
.patchPolysToSf <- function(polys) {
    ids <- unique(polys$patch)
    geoms <- lapply(ids, function(id) {
        v <- as.matrix(polys[polys$patch == id, c("x", "y")])
        sf::st_polygon(list(rbind(v, v[1, ])))
    })
    attrs <- polys[!duplicated(polys$patch),
                   setdiff(names(polys), c("x", "y")), drop = FALSE]
    rownames(attrs) <- NULL
    sf::st_sf(attrs, geometry = sf::st_sfc(geoms))
}


#' Embed cellular neighborhoods in a SpatialData object
#'
#' Creates a neighborhood embedding for a \code{SpatialData} object by
#' calling \code{\link{embedCellNeighborhoods}} on a reduced dimension stored
#' in \code{tables(sd)[[table]]} and the spatial coordinates of the cells, then storing
#' the result as a new reduced dimension of \code{tables(sd)[[table]]}.
#'
#' Spatial coordinates are taken from the shapes or labels element annotated
#' by the table (its \code{region}). Cells are matched to geometries or
#' label IDs by instance ID, so the table must have a region, an instance key
#' and an instance ID for every cell, and a shapes element must have a column
#' holding those IDs. Non-point geometries and labels are reduced to their
#' centroids.
#'
#' @param sd A SpatialData object whose \code{tables(sd)[[table]]} is a
#'   SingleCellExperiment.
#' @param table Name or index of the table in \code{tables(sd)} to use.
#'   Default \code{1} (the first table).
#' @param embedding A single character string giving the name of a reduced
#'   dimension stored in \code{reducedDim(tables(sd)[[table]])} with a
#'   single cell embeddings matrix (cells x features).
#' @param ks Vector giving the number of nearest neighbors for each scale.
#'   Default \code{c(5, 50)}.
#' @param tissue Optional character string giving the name of a column in
#'   \code{colData(tables(sd)[[table]])} containing tissue IDs to prevent cross-tissue
#'   neighbor edges. Default NULL.
#' @param name Character string giving the name under which the result is
#'   stored via \code{reducedDim(tables(sd)[[table]], name)}. Default \code{"Z"}.
#' @return \code{sd} with a new reduced dimension, named according to
#'   \code{name}, added to \code{tables(sd)[[table]]}. This matrix has
#'   dimensions n cells x (ncol(embedding_mat) * length(ks)).
#' @seealso \code{\link{embedCellNeighborhoods}}, which does the multi-scale
#'   neighborhood averaging on a plain matrix, and
#'   \code{\link{embedCellNeighborhoods.spe}}.
#'
#' @importFrom SingleCellExperiment reducedDim reducedDim<- reducedDimNames
#' @importFrom SummarizedExperiment colData
#' @examplesIf requireNamespace("spatialdataR", quietly = TRUE)
#' library(SpatialExperiment)
#' library(spatialdataR)
#' spe <- readRDS(system.file("extdata", "cosmx_carcinoma.rds", package = "SpaceMosaic"))
#' sd <- spe_to_spatialdata(spe)
#' sd <- embedCellNeighborhoods.sd(sd, embedding = "PCA", ks = c(5, 50), tissue = 'sample_id')
#' reducedDim(table(sd), "Z")[1:3, 1:4]
#' @export
embedCellNeighborhoods.sd <- function(sd, embedding, ks = c(5, 50), tissue = NULL,
                                      name = "Z", table = 1) {

    .require_spatialdataR()
    .check_sd(sd)
    sce <- spatialdataR::table(sd, table)

    if (!embedding %in% reducedDimNames(sce)) {
      stop("`embedding` = '", embedding, "' not found in reducedDimNames(tables(sd)[[table]]). ",
           "Available: ", paste(SingleCellExperiment::reducedDimNames(sce), collapse = ", "))
    }
    if (!is.null(tissue) && !tissue %in% colnames(SummarizedExperiment::colData(sce))) {
      stop("`tissue` = '", tissue, "' not found in colData(tables(sd)[[table]]). ",
           "Available: ", paste(colnames(SummarizedExperiment::colData(sce)), collapse = ", "))
    }

    tissue_ids <- if (is.null(tissue)) {
      NULL
    } else {
      SummarizedExperiment::colData(sce)[[tissue]]
    }

    embedding_mat <- SingleCellExperiment::reducedDim(sce, embedding)
    SingleCellExperiment::reducedDim(sce, name) <- embedCellNeighborhoods(embedding_mat, .sdCoords(sd, sce), ks, tissue = tissue_ids)
    .sdSetTable(sd, table, sce)
}


#' Add a subset of cells to a SpatialData object
#'
#' Adds a subset of the cells of a table of a `SpatialData` object, such as
#' the response cells of an analysis, as a new table together with a new
#' shapes element holding their geometries, so that the `.sd` wrappers can be
#' run on the subset alone.
#'
#' Replacing a table with a subset of its cells would make `spatialdataR` drop
#' the geometries of the other cells from the shapes element it annotates, so
#' the subset gets its own shapes element instead. `value` is typically a
#' table of `sd` subset with `[`, by cells and optionally by genes. Its
#' geometries are copied from the shapes element it annotates (its `region`),
#' matched by instance ID, and the new shapes element keeps the metadata of
#' that element, such as coordinate transformations. This is equivalent to,
#' but much faster than, combining `sd` with the output of
#' `spatialdataR::query()` after renaming its elements.
#'
#' @param sd A `SpatialData` object.
#' @param value A `SingleCellExperiment` holding the subset: a table of `sd`
#'   subset by cells (and optionally genes), which annotates a single shapes
#'   element of `sd` and has an instance key and a unique instance ID for
#'   every cell.
#' @param table Name of the new table. An existing table of the same name is
#'   overwritten.
#' @param shape Name of the new shapes element holding the geometries of the
#'   cells of `value`. Must differ from the shapes element `value` annotates,
#'   and must not be annotated by tables other than `table`. An existing
#'   shapes element of the same name is overwritten.
#' @return `sd` with the new shapes element `shape` and the new table `table`,
#'   which is `value` annotating `shape`.
#' @seealso [getPatches.sd()], which takes the name of the new table as its
#'   `table` argument.
#'
#' @examplesIf requireNamespace("spatialdataR", quietly = TRUE)
#' library(SpatialExperiment)
#' library(spatialdataR)
#' spe <- readRDS(system.file("extdata", "cosmx_carcinoma.rds", package = "SpaceMosaic"))
#' sd <- spe_to_spatialdata(spe)
#' cancer <- table(sd)[, table(sd)$celltype == "Cancer.cells"]
#' sd <- addSubset.sd(sd, cancer, table = "cancer_cells", shape = "cancer_shape")
#' sd
#' @export
addSubset.sd <- function(sd, value, table, shape) {
    .require_spatialdataR()
    .check_sd(sd)
    if (!methods::is(value, "SingleCellExperiment")) {
        stop("`value` must be a SingleCellExperiment.")
    }
    for (arg in c("table", "shape")) {
        x <- get(arg)
        if (!is.character(x) || length(x) != 1L || is.na(x) || !nzchar(x)) {
            stop("`", arg, "` must be a single non-empty character string.")
        }
    }
    region <- unique(spatialdataR::region(value))
    if (length(region) != 1L ||
        !region %in% spatialdataR::shapeNames(sd)) {
        stop("`value` must annotate a single shapes element of `sd`.")
    }
    if (shape == region) {
        stop("`shape` must differ from the shapes element `value` ",
             "annotates ('", region, "'), whose geometries it would replace.")
    }
    others <- setdiff(spatialdataR::tableNames(sd), table)
    annotating <- others[vapply(others, function(t)
        shape %in% spatialdataR::region(spatialdataR::table(sd, t)),
        logical(1))]
    if (length(annotating) > 0) {
        stop("Shapes element '", shape, "' is annotated by table(s) ",
             paste0("'", annotating, "'", collapse = ", "),
             "; choose another `shape`.")
    }

    # Geometries of the cells of `value`, in its column order. .sdCoords()
    # checks the instance key and IDs and that every cell has a geometry.
    .sdCoords(sd, value)
    ik <- spatialdataR::meta(value)$instance_key
    orig <- spatialdataR::shapes(sd)[[region]]
    geom <- sf::st_as_sf(spatialdataR::data(orig))
    geom <- geom[match(spatialdataR::instances(value), geom[[ik]]), ]
    meta <- spatialdataR::meta(orig)
    spatialdataR::instance_key(meta) <- ik
    spatialdataR::shape(sd, shape) <- spatialdataR::SpatialDataShape(
        spatialdataR::data(.sdShape(geom)), meta = meta)

    spatialdataR::regions(value) <- shape
    SingleCellExperiment::int_metadata(value)$spatialdata_attrs$region <- shape
    # The geometries were just built from the cells of `value`, one per cell
    # in the same order, so there is nothing to drop from them.
    .sdSetTable(sd, table, value, sync = FALSE)
}


#' Run the SpaceMosaic patching workflow on a `SpatialData` object
#'
#' Convenience wrapper for the SpaceMosaic patching workflow on a
#' `SpatialData` object. This wrapper contains three steps:
#' `getPatches()` identifies spatial patches, `getPatchDiagnostics()` computes
#' patch-level information from the resulting patch assignments, and
#' `getPatchPolys()` constructs patch polygons. Patch assignments are stored in
#' `tables(sd)[[table]]`, patch polygons as a new shapes element of `sd`, and
#' patch-level results in a new table that annotates those polygons, with one
#' column per patch. Subsetting that table to some patches therefore also
#' drops the polygons of the other patches from `sd`.
#'
#' Spatial coordinates are taken from the shapes or labels element annotated
#' by the table (see [embedCellNeighborhoods.sd()] for details), design variables from `colData(tables(sd)[[table]])`, and (optionally) context
#' embeddings from `reducedDims(tables(sd)[[table]])`.
#'
#' @param sd A `SpatialData` object. `tables(sd)[[table]]` must be a
#'   `SingleCellExperiment` with `colnames` (cell identifiers) and the columns
#'   named in `X` present in its `colData`, and annotate a shapes or labels
#'   element holding the cell geometries or segmentation.
#' @param X Design variables for each spatial unit. A character vector of
#'   column names in `colData(tables(sd)[[table]])`. Each column is scaled to unit SD by
#'   `getPatches()`.
#' @param npatches Number of patches to create.
#' @param Z Character string or `NULL`. Name of an entry in
#'   `reducedDimNames(tables(sd)[[table]])` holding per-cell context embeddings
#'   (cells x features). If supplied, patches will prefer Z-coherent regions.
#'   Default `NULL` disables this behaviour.
#' @inheritParams embedCellNeighborhoods.sd
#' @inheritParams getPatches.spe
#' @param log_iters Logical; if `TRUE` (default), per-iteration patch
#'   assignments and sums of squares are retained (see Value).
#' @param patch_diagnostics Logical; if `TRUE` (default), compute patch-level
#'   diagnostics with `getPatchDiagnostics()` and store them in
#'   `tables(sd)[[patch_table]]`.
#' @param patch_shape Name of the shapes element of `sd` where patch polygons
#'   are stored. Default `"patch_polys"`. An existing shapes element of the
#'   same name is overwritten.
#' @param patch_table Name of the table of `sd` where patch-level results are
#'   stored. Default `"patches"`. An existing table of the same name is
#'   overwritten.
#' @param patch_column Column name in `colData(tables(sd)[[table]])` where patch
#'   assignments are stored. Default `"patch"`. An existing column of the same
#'   name is overwritten.
#'
#' @return The input `sd`, with results attached:
#'   \itemize{
#'     \item `colData(tables(sd)[[table]])[[patch_column]]`: named vector/factor of final
#'       patch assignments, ordered to match `colnames(tables(sd)[[table]])`. `NA`
#'       denotes an unassigned cell.
#'     \item `reducedDim(tables(sd)[[table]], paste0(patch_column, "_iterations"))`:
#'       if `log_iters = TRUE`, a cells x iterations character matrix of patch
#'       assignments per iteration.
#'     \item `shapes(sd)[[patch_shape]]`: one polygon per patch (the convex hull of its cells), with a `patch` column
#'       holding the patch ID, which is also its instance ID. Patches with
#'       fewer than three cells have no polygon.
#'     \item `tables(sd)[[patch_table]]`: a `SingleCellExperiment` with no rows and one column per patch
#'       with a polygon, named by patch ID, that annotates `shapes(sd)[[patch_shape]]`
#'       with `patch` as instance key. It holds:
#'       \itemize{
#'         \item in its `colData`, if `patch_diagnostics = TRUE`, the columns
#'           of the `patch_diagnostics` data frame returned by
#'           `getPatchDiagnostics()`;
#'         \item `reducedDim(, "connectivity_curve")`, if
#'           `patch_diagnostics = TRUE`, a patches x k matrix of the fraction
#'           of patch cells in the largest connected component at each k;
#'         \item `reducedDim(, "ss_log")`, if `log_iters = TRUE`, a patches x
#'           iterations matrix of per-patch sum-of-squares of X;
#'         \item `metadata()$SpaceMosaic$assignment_summary`, if
#'           `patch_diagnostics = TRUE`, the assignment summary returned by
#'           `getPatchDiagnostics()`.
#'       }
#'   }
#'   Results of earlier patches are removed with a message: other tables
#'   annotating `shapes(sd)[[patch_shape]]`, such as the results tables of
#'   [patchDE.sd()], [patchMetaAnalysis.sd()] and [getMoranGlobal.sd()], the
#'   results tables computed from an earlier `tables(sd)[[patch_table]]`,
#'   whichever polygons it annotated, and the meta-analyses of those DE
#'   results.
#'   If no patch has three or more cells, a warning is given, and the
#'   earlier `tables(sd)[[patch_table]]` and `shapes(sd)[[patch_shape]]` are
#'   removed as well, so that only the patch assignments are stored.
#'
#'   `patch_table` must differ from `table`, and `patch_shape` from the
#'   element that `tables(sd)[[table]]` annotates.
#'
#' @seealso [getPatches()], [getPatchDiagnostics()], [getPatchPolys()],
#'   [getPatches.spe()]
#'
#' @importFrom SingleCellExperiment reducedDimNames
#' @importFrom S4Vectors metadata metadata<-
#'
#' @examplesIf requireNamespace("spatialdataR", quietly = TRUE)
#' library(SpatialExperiment)
#' library(spatialdataR)
#' spe <- readRDS(system.file("extdata", "cosmx_carcinoma.rds", package = "SpaceMosaic"))
#' sd <- spe_to_spatialdata(spe)
#' sd <- getPatches.sd(
#'   sd = sd,
#'   X = "distance_to_fibroblast",
#'   npatches = 50
#' )
#' head(table(sd)$patch)
#' patches <- table(sd, "patches")
#' head(colData(patches))
#' shapes(sd)$patch_polys
#'
#' # Keeping only patches with at least 120 cells also drops the polygons of
#' # the other patches.
#' table(sd, "patches") <- patches[, patches$n_cells >= 120]
#' shapes(sd)$patch_polys
#'
#' @export getPatches.sd
getPatches.sd <- function(sd, X, npatches,
                           Z = NULL,
                           alpha = 0.5,
                           beta = 1,
                           hunger_weight = 0.5,
                           max_elongation = 4,
                           max_radius = NULL,
                           mahal_radius = 3,
                           n_candidates = 20,
                           n_iters = 15,
                           init_method = c("kmeans", "gradient_ellipse"),
                           init_gradient_k = 30,
                           init_gradient_elongation = 4,
                           x_weighted_ellipse_second_pass = FALSE,
                           x_ellipse_gamma = 1,
                           x_ellipse_wmax = 3,
                           log_iters = TRUE,
                           patch_diagnostics = TRUE,
                           k = 10L, strict_k = NULL,
                           patch_shape = "patch_polys",
                           patch_table = "patches",
                           patch_column = "patch",
                           table = 1,
                           verbose = TRUE) {

    .require_spatialdataR()
    .check_sd(sd)
    sce <- spatialdataR::table(sd, table)
    xy <- .sdCoords(sd, sce)

    # The patch table and polygons must not overwrite the cell table or the
    # cell geometries.
    table_name <- if (is.numeric(table)) {
        spatialdataR::tableNames(sd)[table]
    } else {
        table
    }
    .checkTableName(patch_table, "patch_table", not = table_name)
    if (!is.character(patch_shape) || length(patch_shape) != 1L ||
        is.na(patch_shape) || !nzchar(patch_shape)) {
        stop("`patch_shape` must be a single non-empty character string.")
    }
    if (patch_shape %in% spatialdataR::region(sce)) {
        stop("`patch_shape` must differ from the element the cell table ",
             "annotates ('", patch_shape, "'), whose geometries it would ",
             "replace.")
    }

    if (length(X) == 0) {
        stop("`X` must be a non-empty character vector of colData names.")
    }

    missing_cols <- setdiff(X, colnames(SummarizedExperiment::colData(sce)))
    if (length(missing_cols) > 0) {
        stop("The following `X` are not columns of colData(tables(sd)[[table]]): ",
             paste(missing_cols, collapse = ", "))
    }

    X_mat <- as.matrix(SummarizedExperiment::colData(sce)[, X, drop = FALSE])

    Z_mat <- NULL
    if (!is.null(Z)) {
        if (!is.character(Z) || length(Z) != 1L || is.na(Z)) {
            stop("`Z` must be NULL or a single character string naming a reduced dimension.")
        }
        if (!Z %in% SingleCellExperiment::reducedDimNames(sce)) {
            stop("`Z` = '", Z, "' not found in reducedDimNames(tables(sd)[[table]]). ",
                 "Available: ", paste(SingleCellExperiment::reducedDimNames(sce), collapse = ", "))
        }
        Z_mat <- SingleCellExperiment::reducedDim(sce, Z)
    }

    init_method <- match.arg(init_method)

    patchResult <- getPatches(xy = xy,
                              X = X_mat,
                              npatches = npatches,
                              Z = Z_mat,
                              alpha = alpha,
                              beta = beta,
                              hunger_weight = hunger_weight,
                              max_elongation = max_elongation,
                              max_radius = max_radius,
                              mahal_radius = mahal_radius,
                              n_candidates = n_candidates,
                              n_iters = n_iters,
                              init_method = init_method,
                              init_gradient_k = init_gradient_k,
                              init_gradient_elongation = init_gradient_elongation,
                              x_weighted_ellipse_second_pass = x_weighted_ellipse_second_pass,
                              x_ellipse_gamma = x_ellipse_gamma,
                              x_ellipse_wmax = x_ellipse_wmax,
                              log_iters = log_iters,
                              verbose = verbose)

    # getPatches() returns the patches of the cells in the order of the rows
    # of `xy`, which are the columns of `sce`.
    if (log_iters) {
        patch_vec <- patchResult$patch
        SingleCellExperiment::reducedDim(
            sce, paste0(patch_column, "_iterations")) <- patchResult$membership_log
    } else {
        patch_vec <- patchResult
    }

    SummarizedExperiment::colData(sce)[[patch_column]] <- patch_vec
    sd <- .sdSetTable(sd, table, sce)

    # Results of earlier patches no longer match the new ones: the tables
    # annotating the polygons replaced below, the results computed from the
    # patch table replaced below (which may have annotated other polygons),
    # and the meta-analyses of those DE results.
    tabs <- spatialdataR::tableNames(sd)
    stale <- c(
        tabs[vapply(tabs, function(t)
            patch_shape %in% spatialdataR::region(spatialdataR::table(sd, t)),
            logical(1))],
        .sdTablesFrom(sd, "patchDE", "patch_table", patch_table),
        .sdTablesFrom(sd, "getMoranGlobal", "patch_table", patch_table)
    )
    stale <- c(stale, unlist(lapply(stale, function(t)
        .sdTablesFrom(sd, "patchMetaAnalysis", "de_table", t))))
    stale <- setdiff(unique(stale), patch_table)
    sd <- .sdDropTables(sd, stale, paste0(
        "which held results for the earlier patches in '", patch_shape,
        "' or '", patch_table, "'"))

    # Patch polygons (convex hulls) as the shapes element `patch_shape`
    polys <- getPatchPolys(xy = xy, patch = patch_vec)
    if (nrow(polys) == 0) {
        # Remove the patch table and polygons of earlier patches too, so that
        # none of `sd` describes patches other than the new ones.
        sd <- .sdDropTables(
            sd, intersect(patch_table, spatialdataR::tableNames(sd)),
            "as no patch has three or more cells")
        if (patch_shape %in% spatialdataR::shapeNames(sd)) {
            spatialdataR::shape(sd, patch_shape) <- NULL
        }
        warning("No patch has three or more cells, so no patch polygons ",
                "or patch table were stored.")
        return(sd)
    }
    # Polygons in numeric patch order, the column order of the patch table,
    # so the table can be stored below without re-syncing the polygons.
    polys_sf <- .patchPolysToSf(polys)
    polys_sf <- polys_sf[order(as.integer(as.character(polys_sf$patch))), ]
    spatialdataR::shape(sd, patch_shape) <-
        .sdShape(polys_sf, instance_key = "patch")

    # Patch table: no rows and one column per polygon, i.e. per patch with
    # three or more cells, annotating the patch polygons in the same order.
    # getPatches() labels patches "1", "2", ..., so they are sorted
    # numerically, as in getPatchDiagnostics().
    patch_ids <- as.character(polys_sf$patch)
    y <- SingleCellExperiment::SingleCellExperiment(
        colData = S4Vectors::DataFrame(row.names = patch_ids)
    )
    if (patch_diagnostics) {
        # Patch diagnostics to colData, the connectivity curve (patches x k)
        # to reducedDims and the assignment summary to metadata
        diagnostics <- getPatchDiagnostics(
            xy = xy,
            X = X_mat,
            patches = patchResult,
            k = k,
            strict_k = strict_k
        )
        pd <- diagnostics$patch_diagnostics
        SummarizedExperiment::colData(y) <- S4Vectors::DataFrame(
            pd[match(patch_ids, pd$patch), setdiff(names(pd), "patch"),
               drop = FALSE],
            row.names = patch_ids, check.names = FALSE
        )
        cc <- diagnostics$connectivity_curve
        ks <- sort(unique(cc$k))
        curve <- matrix(NA_real_, nrow = length(patch_ids), ncol = length(ks),
                        dimnames = list(patch_ids, paste0("k", ks)))
        curve[cbind(match(cc$patch, patch_ids), match(cc$k, ks))] <-
            cc$component_fraction
        SingleCellExperiment::reducedDim(y, "connectivity_curve") <- curve
        S4Vectors::metadata(y)$SpaceMosaic$assignment_summary <-
            diagnostics$assignment_summary
    }
    if (log_iters) {
        # Per-iteration sum of squares (patches x iterations)
        SingleCellExperiment::reducedDim(y, "ss_log") <-
            patchResult$ss_log[patch_ids, , drop = FALSE]
    }
    # The polygons were just built for exactly these patches, so there is
    # nothing to drop from them.
    .sdSetTable(sd, patch_table, .sdAnnotate(y, patch_shape, "patch", patch_ids),
                sync = FALSE)
}



#' Run patch-level differential expression on a SpatialData object
#'
#' Runs \code{patchDE()} on the expression data and patch assignments stored
#' in \code{tables(sd)[[table]]} and stores the results in a new table,
#' \code{tables(sd)[[de_table]]}, with one row per gene and one column per
#' patch of the patch table created by \code{getPatches.sd()}.
#'
#' @param sd A \code{SpatialData} object. \code{tables(sd)[[table]]} must contain the
#'   requested expression assay and patch assignments in its \code{colData}.
#' @param predictor_cols Character vector of column names in
#'   \code{colData(tables(sd)[[table]])} to use as predictors in \code{patchDE()}. Must
#'   be non-empty.
#' @param assay Character string naming the assay in \code{tables(sd)[[table]]} that
#'   contains the expression matrix. Default \code{"logcounts"}.
#' @param patch_column Character string naming the column in
#'   \code{colData(tables(sd)[[table]])} that contains patch assignments. Cells with
#'   \code{NA} here are dropped by \code{patchDE()}. Default \code{"patch"}.
#' @param tot Optional character string naming a column in
#'   \code{colData(tables(sd)[[table]])} that holds per-cell total counts. Required when
#'   \code{pearson = TRUE}; ignored otherwise. Default NULL.
#' @param return_residuals Logical; if TRUE, per-patch residuals are assembled
#'   directly into a genes-by-cells matrix and stored
#'   as assay \code{residual_assay} in \code{tables(sd)[[table]]}. Default FALSE.
#' @param residual_assay Character string naming the assay under which
#'   residuals are stored in \code{tables(sd)[[table]]} when
#'   \code{return_residuals = TRUE}. Matches the default \code{assay_name}
#'   expected by \code{\link{getMoranGlobal.sd}}. Default \code{"residuals"}.
#' @param patch_table Name of the patch table of \code{sd} created by
#'   \code{getPatches.sd()}, whose patches (columns) the results table gets.
#'   Only these patches are analysed; cells of other patches are left out.
#'   Default \code{"patches"}.
#' @param de_table Name of the table where results are stored. Default
#'   \code{"patches_de"}. An existing table of the same name is replaced.
#' @inheritParams embedCellNeighborhoods.sd
#' @inheritParams patchDE.spe
#'
#' @return The input \code{sd}, with results attached:
#'   \itemize{
#'     \item \code{tables(sd)[[de_table]]}: a \code{SingleCellExperiment}
#'       with one row per gene and the columns (patches) of
#'       \code{tables(sd)[[patch_table]]}, annotating the same patch
#'       polygons. For each predictor \code{<p>} of \code{patchDE()} (one per
#'       entry of \code{predictor_cols}, or per model-matrix column for
#'       factors) it has the genes-by-patches assays \code{est_<p>},
#'       \code{se_<p>} and \code{pval_<p>}, in that order, plus
#'       \code{resid_mse} when \code{resid_mse = TRUE}. Patches without a
#'       fit, such as those whose cells were all set to \code{NA}, get
#'       \code{NA}. \code{metadata()$SpaceMosaic$patchDE} records the cell
#'       and patch tables used, the predictors, and the fitted patches in the
#'       order \code{patchDE()} produced, for \code{patchMetaAnalysis.sd()}.
#'       Use \code{\link{patchResults}} to extract the results.
#'     \item Meta-analysis tables computed from an earlier
#'       \code{tables(sd)[[de_table]]} by \code{patchMetaAnalysis.sd()} no
#'       longer match it and are removed with a message.
#'     \item \code{assay(tables(sd)[[table]], residual_assay)}: if
#'       \code{return_residuals = TRUE}, the residual matrix from
#'       \code{patchDE()} (genes by cells).
#'   }
#'
#' @details
#' The expression matrix from \code{assay(tables(sd)[[table]], assay)} stays
#' genes-by-cells. A shared engine with \code{patchDE()} subsets one patch at a
#' time and transposes only that slice for the DE backend. \code{BPPARAM}
#' controls patch-level parallelization. Predictor variables are taken from
#' \code{colData(tables(sd)[[table]])}, and patch assignments from
#' \code{colData(tables(sd)[[table]])[[patch_column]]}.
#'
#' Differential expression is run on every non-missing patch. Results are
#' matched to the columns of the patch table by patch ID; fitted patches that
#' are not columns of the patch table are dropped with a warning. Use
#' different \code{de_table} names to keep the results of several models side
#' by side.
#'
#' \code{patchDE()} returns one residual matrix per fit, not one per
#' predictor, so cells with a missing patch assignment (and therefore no fit)
#' get \code{NA} residuals in \code{residual_assay}.
#'
#' @seealso
#' \code{\link{patchDE}},
#' \code{\link{patchDE.spe}},
#' \code{\link{patchMetaAnalysis.sd}},
#' \code{\link{getMoranGlobal.sd}}
#'
#' @examplesIf requireNamespace("spatialdataR", quietly = TRUE)
#' library(SpatialExperiment)
#' library(spatialdataR)
#' spe <- readRDS(system.file("extdata", "cosmx_carcinoma.rds", package = "SpaceMosaic"))
#' spe <- spe[, spe$celltype == "Cancer.cells"]
#' sd <- spe_to_spatialdata(spe)
#' sd <- getPatches.sd(
#'   sd = sd,
#'   X = "distance_to_fibroblast",
#'   npatches = 50
#' )
#' sd <- patchDE.sd(sd,
#'   predictor_cols = "distance_to_fibroblast"
#' )
#' de <- table(sd, "patches_de")
#' assayNames(de)
#' assay(de, "pval_distance_to_fibroblast")[1:5, 1:5]
#' head(patchResults(sd))
#'
#' @export
patchDE.sd <- function(
    sd,
    predictor_cols,
    assay = "logcounts",
    patch_column = "patch",
    method = c("hasty", "limma"),
    pearson = FALSE,
    tot = NULL,
    resid_mse = FALSE,
    return_residuals = FALSE,
    residual_assay = "residuals",
    table = 1,
    patch_table = "patches",
    de_table = "patches_de",
    verbose = TRUE,
    BPPARAM = BiocParallel::SerialParam()
) {

    .require_spatialdataR()
    .check_sd(sd)
    method <- match.arg(method)

    sce <- spatialdataR::table(sd, table)
    # Stored in the metadata, so keep the name rather than an index.
    if (is.numeric(table)) table <- spatialdataR::tableNames(sd)[table]
    .checkTableName(de_table, "de_table", not = c(table, patch_table))
    # Storing the table below can make spatialdataR drop more geometries
    # from a shapes element it has already partly dropped (see .sdCoords()),
    # so first check that every cell has a geometry.
    if (any(spatialdataR::region(sce) %in% spatialdataR::shapeNames(sd))) {
        .sdCoords(sd, sce)
    }

    if (missing(predictor_cols) ||
        is.null(predictor_cols) ||
        length(predictor_cols) == 0) {
        stop(
            "`predictor_cols` must be a non-empty character vector ",
            "of colData names."
        )
    }

    missing_cols <- setdiff(
        predictor_cols,
        colnames(SummarizedExperiment::colData(sce))
    )

    if (length(missing_cols) > 0) {
        stop(
            "The following `predictor_cols` are not columns of colData(tables(sd)[[table]]): ",
            paste(missing_cols, collapse = ", ")
        )
    }

    if (!patch_column %in%
        colnames(SummarizedExperiment::colData(sce))) {
        stop(sprintf(
            "'%s' not found in colData(tables(sd)[[table]]).",
            patch_column
        ))
    }

    if (!assay %in% SummarizedExperiment::assayNames(sce)) {
        stop(sprintf(
            "'%s' not found in assay names of `tables(sd)[[table]]`. Available assays: %s",
            assay, paste(SummarizedExperiment::assayNames(sce), collapse = ", ")
        ))
    }

    if (pearson && is.null(tot)) {
        stop("`tot` must be supplied when `pearson = TRUE`.")
    }

    # Keep genes x cells; the shared engine transposes individual patches.
    y <- SummarizedExperiment::assay(sce, assay)

    df <- SummarizedExperiment::colData(
        sce
    )[, predictor_cols, drop = FALSE]

    if (pearson && !is.null(tot)) {

        if (!tot %in%
            colnames(SummarizedExperiment::colData(sce))) {
            stop(sprintf(
                "'%s' not found in colData(tables(sd)[[table]]).",
                tot
            ))
        }

        tot <- SummarizedExperiment::colData(sce)[[tot]]
    }

    .checkTableExists(sd, patch_table, "patch table",
                      "run getPatches.sd() first or set `patch_table`")
    patch_sce <- spatialdataR::table(sd, patch_table)

    # Only the patches of the patch table are analysed: those with a polygon,
    # or the ones kept after subsetting the patch table.
    patch <- SummarizedExperiment::colData(sce)[[patch_column]]
    patch[!as.character(patch) %in% colnames(patch_sce)] <- NA

    # Run the same engine as patchDE, preserving the assay layout.
    de_res <- .patchDE(
        y,
        df,
        patch,
        method = method,
        pearson = pearson,
        tot = tot,
        resid_mse = resid_mse,
        return_residuals = return_residuals,
        verbose = verbose,
        BPPARAM = BPPARAM,
        cells_in_rows = FALSE
    )

    # patchDE() wraps its output when residuals are requested
    if (return_residuals) {
        SummarizedExperiment::assay(sce, residual_assay) <- de_res$residuals
        sd <- .sdSetTable(sd, table, sce)
        de_res <- de_res$de
    }

    # One element per predictor, next to backend extras such as resid_mse.
    predictors <- names(de_res)[vapply(de_res, function(x)
        is.list(x) && "ests" %in% names(x), logical(1))]
    ests <- de_res[[predictors[1]]]$ests

    # One assay per statistic and predictor, estimates first.
    stats <- c(est = "ests", se = "ses", pval = "pvals")
    mats <- list()
    for (stat in names(stats)) {
        for (predictor in predictors) {
            mats[[paste0(stat, "_", predictor)]] <-
                de_res[[predictor]][[stats[[stat]]]]
        }
    }
    if (resid_mse) {
        mats$resid_mse <- de_res$resid_mse
    }

    y <- .patchResultTable(patch_sce, rownames(ests))
    y <- .patchTableAssays(y, mats)
    S4Vectors::metadata(y)$SpaceMosaic$patchDE <- list(
        table = table,
        patch_table = patch_table,
        predictors = predictors,
        patches = colnames(ests)
    )

    # Meta-analyses of the results this run replaces no longer match them.
    if (de_table %in% spatialdataR::tableNames(sd)) {
        sd <- .sdDropTables(
            sd, .sdTablesFrom(sd, "patchMetaAnalysis", "de_table", de_table),
            paste0("computed from the earlier results in '", de_table, "'"))
    }
    .sdSetResultTable(sd, de_table, y)
}

#' Meta-analyse patch-level differential expression across an embedding
#'
#' Takes the results of \code{patchDE.sd()} from \code{tables(sd)[[de_table]]},
#' derives patch-level attributes from a reduced-dimension embedding stored in
#' \code{tables(sd)[[table]]}, runs \code{patchMetaAnalysis()} to combine the
#' per-patch fits, and stores the results in a new table,
#' \code{tables(sd)[[meta_table]]}, with the same genes and patches.
#'
#' @param sd A \code{SpatialData} object on which \code{patchDE.sd()} has
#'   been run.
#' @param embedding_name Character string naming the entry of
#'   \code{reducedDims(tables(sd)[[table]])} used to derive patch attributes. Default
#'   \code{"Z"}.
#' @param patch_column Character string naming the column in
#'   \code{colData(tables(sd)[[table]])} that contains patch assignments. Default
#'   \code{"patch"}.
#' @param cellmeta_cols Optional character vector of
#'   \code{colData(tables(sd)[[table]])} columns passed to \code{summarizeSubgroups()}
#'   as cell metadata. Used only when \code{summarize_subgroups = TRUE}.
#'   Default NULL.
#' @param table Name or index of the cell table in \code{tables(sd)} to use.
#'   Default \code{NULL} uses the table \code{patchDE.sd()} was run on, as
#'   recorded in \code{tables(sd)[[de_table]]}.
#' @param de_table Name of the table holding the results of
#'   \code{patchDE.sd()}. Default \code{"patches_de"}.
#' @param meta_table Name of the table where results are stored. Default
#'   \code{"patches_meta"}. An existing table of the same name is replaced.
#' @inheritParams patchMetaAnalysis.spe
#'
#' @return The input \code{sd}, with \code{tables(sd)[[meta_table]]}: a
#'   \code{SingleCellExperiment} with the genes (rows) and patches (columns)
#'   of \code{tables(sd)[[de_table]]}, annotating the same patch polygons. It
#'   holds:
#'   \itemize{
#'     \item for each predictor \code{<p>}, the genes-by-patches assays
#'       \code{est_<p>}, \code{se_<p>} and \code{pval_<p>}, and
#'       \code{subgroups_<p>} where the backend produced it, as returned by
#'       \code{patchMetaAnalysis()};
#'     \item \code{reducedDim(, "W")}: the patches-by-attributes matrix from
#'       \code{getPatchAttributes()}. Patches without cells get \code{NA};
#'     \item \code{metadata()$SpaceMosaic$patchMetaAnalysis}: the cell table,
#'       DE table, embedding and predictors used;
#'     \item \code{metadata()$SpaceMosaic$subgroups_summary}: the output of
#'       \code{summarizeSubgroups()}, if \code{summarize_subgroups = TRUE}.
#'   }
#'   Use \code{\link{patchResults}} with \code{type = "patchMetaAnalysis"} to
#'   extract the results. Rerunning \code{patchDE.sd()} with the same
#'   \code{de_table} removes this table, which no longer matches it.
#'
#' @details
#' The per-patch fits are read from the \code{est_<p>}, \code{se_<p>} and
#' \code{pval_<p>} assays of \code{tables(sd)[[de_table]]}, restricted to the
#' patches \code{patchDE()} fitted, in the order it produced. Patch attributes are
#' computed from \code{colData(tables(sd)[[table]])[[patch_column]]}; the
#' patches represented there and those fitted by \code{patchDE.sd()} must be
#' the same set; their order need not agree.
#'
#' @seealso
#' \code{\link{patchDE.sd}},
#' \code{\link{patchMetaAnalysis}},
#' \code{\link{patchMetaAnalysis.spe}},
#' \code{\link{getPatchAttributes}},
#' \code{\link{summarizeSubgroups}}
#'
#' @examplesIf requireNamespace("spatialdataR", quietly = TRUE)
#' library(SpatialExperiment)
#' library(spatialdataR)
#' spe <- readRDS(system.file("extdata", "cosmx_carcinoma.rds", package = "SpaceMosaic"))
#' # Embed neighborhoods on all cells, then keep cancer cells only
#' spe <- embedCellNeighborhoods.spe(spe, embedding = "PCA", ks = c(5, 50), tissue = 'sample_id')
#' spe <- spe[, spe$celltype == "Cancer.cells"]
#' sd <- spe_to_spatialdata(spe)
#' sd <- getPatches.sd(
#'   sd = sd,
#'   X = "distance_to_fibroblast",
#'   npatches = 50
#' )
#' sd <- patchDE.sd(sd,
#'   predictor_cols = "distance_to_fibroblast"
#' )
#' sd <- patchMetaAnalysis.sd(sd, embedding_name = "Z")
#' meta <- table(sd, "patches_meta")
#' assay(meta, "pval_distance_to_fibroblast")[1:5, 1:5]
#' head(patchResults(sd, type = "patchMetaAnalysis"))
#'
#' @export
patchMetaAnalysis.sd <- function(
    sd,
    embedding_name = "Z",
    patch_column = "patch",
    summarize_subgroups = FALSE,
    cellmeta_cols = NULL,
    table = NULL,
    de_table = "patches_de",
    meta_table = "patches_meta"
) {

    .require_spatialdataR()
    .check_sd(sd)
    .checkTableExists(sd, de_table, "DE results table",
                      "run patchDE.sd() first or set `de_table`")
    de_sce <- spatialdataR::table(sd, de_table)
    de_info <- S4Vectors::metadata(de_sce)$SpaceMosaic$patchDE
    if (is.null(de_info)) {
        stop("Table '", de_table, "' holds no patchDE.sd() results; run ",
             "patchDE.sd() first or set `de_table`.")
    }
    if (is.null(table)) {
        table <- de_info$table
        .checkTableExists(sd, table, "cell table",
                          paste0("it was used by patchDE.sd() for '", de_table,
                                 "'; set `table` if it was renamed"))
    }
    sce <- spatialdataR::table(sd, table)
    # Stored in the metadata, so keep the name rather than an index.
    if (is.numeric(table)) table <- spatialdataR::tableNames(sd)[table]
    .checkTableName(meta_table, "meta_table",
                    not = c(table, de_info$patch_table, de_table))

    if (!patch_column %in%
        colnames(SummarizedExperiment::colData(sce))) {
        stop(sprintf(
            "'%s' not found in colData(tables(sd)[[table]]).",
            patch_column
        ))
    }

    if (!embedding_name %in%
        SingleCellExperiment::reducedDimNames(sce)) {
        stop(sprintf(
            "Embedding '%s' not found in reducedDims(tables(sd)[[table]]).",
            embedding_name
        ))
    }

    # Rebuild the patchDE() output from the assays, with the fitted patches
    # in the order patchDE() produced.
    fitted <- de_info$patches[de_info$patches %in% colnames(de_sce)]
    de_res <- lapply(stats::setNames(nm = de_info$predictors), function(p) {
        stat <- function(prefix) {
            SummarizedExperiment::assay(
                de_sce, paste0(prefix, "_", p)
            )[, fitted, drop = FALSE]
        }
        list(pvals = stat("pval"), ests = stat("est"), ses = stat("se"))
    })

    patch <- SummarizedExperiment::colData(sce)[[patch_column]]

    # Extract embedding
    Z <- SingleCellExperiment::reducedDim(
        sce,
        embedding_name
    )

    # Calculate patch-level embedding attributes
    W <- getPatchAttributes(
        Z,
        patch
    )

    # Run meta-analysis
    de_res_meta <- patchMetaAnalysis(
        de_res,
        W
    )

    # One assay per statistic and predictor, named as in the DE table.
    stats <- c(ests = "est", ses = "se", pvals = "pval")
    mats <- list()
    for (predictor in names(de_res_meta)) {
        for (stat in names(de_res_meta[[predictor]])) {
            prefix <- if (stat %in% names(stats)) stats[[stat]] else stat
            mats[[paste0(prefix, "_", predictor)]] <-
                de_res_meta[[predictor]][[stat]]
        }
    }
    y <- .patchResultTable(de_sce, rownames(de_sce))
    y <- .patchTableAssays(y, mats)

    W_full <- matrix(NA_real_, ncol(y), ncol(W),
                     dimnames = list(colnames(y), colnames(W)))
    i <- match(rownames(W), colnames(y))
    W_full[i[!is.na(i)], ] <- W[!is.na(i), , drop = FALSE]
    SingleCellExperiment::reducedDim(y, "W") <- W_full

    subgroups_summary <- NULL
    if (summarize_subgroups) {

        if (!is.null(cellmeta_cols)) {

            missing_cols <- setdiff(
                cellmeta_cols,
                colnames(SummarizedExperiment::colData(sce))
            )

            if (length(missing_cols) > 0) {
                stop(
                    "The following `cellmeta_cols` are not columns of ",
                    "colData(tables(sd)[[table]]): ",
                    paste(missing_cols, collapse = ", ")
                )
            }
        }

        subgroups_summary <- summarizeSubgroups(
            de_res_meta,
            patch = patch,
            cellmeta = SummarizedExperiment::colData(
                sce
            )[, cellmeta_cols, drop = FALSE]
        )
    }
    S4Vectors::metadata(y)$SpaceMosaic$patchMetaAnalysis <- list(
        table = table,
        de_table = de_table,
        embedding_name = embedding_name,
        predictors = names(de_res_meta)
    )
    S4Vectors::metadata(y)$SpaceMosaic$subgroups_summary <- subgroups_summary

    .sdSetResultTable(sd, meta_table, y)
}

#' Calculate global Moran's I for a SpatialData object
#'
#' getMoranGlobal() method for \code{SpatialData} objects. Extracts residuals
#' from the specified assay of \code{tables(sd)[[table]]} and spatial
#' coordinates from the shapes or labels element it annotates, dispatches to
#' [getMoranGlobal()], and stores the results in a new table,
#' \code{tables(sd)[[moran_table]]}, with one row per tested gene and one
#' column per patch of the patch table created by \code{getPatches.sd()}.
#'
#' @param sd A \code{SpatialData} object.
#' @param assay_name Character; name of the assay in \code{tables(sd)[[table]]}
#'   containing the values to test (e.g. Pearson residuals). Default
#'   \code{"residuals"}.
#' @param patch_column Name of the column in `colData(tables(sd)[[table]])` where patch
#'   assignments are stored. Default `"patch"`.
#' @param predictor_cols Character vector naming the columns of
#'   `colData(tables(sd)[[table]])` used as predictors in the fitted
#'   regression, as in [patchDE.sd()]. Required for
#'   `inference_method = "ols"`; otherwise must be NULL. An empty character
#'   vector specifies an intercept-only model.
#' @param patch_table Name of the patch table of `sd` created by
#'   `getPatches.sd()`, whose patches (columns) the results table gets.
#'   Only these patches are analysed; cells of other patches are left out.
#'   Default `"patches"`.
#' @param moran_table Name of the table where results are stored. Default
#'   `"patches_moran"`. An existing table of the same name is replaced.
#' @inheritParams embedCellNeighborhoods.sd
#' @inheritParams getMoranGlobal.spe
#' @inherit getMoranGlobal details
#' @return The input `sd`, with `tables(sd)[[moran_table]]`: a
#'   `SingleCellExperiment` with one row per tested gene and the columns
#'   (patches) of `tables(sd)[[patch_table]]`, annotating the same patch
#'   polygons. It holds:
#'   \itemize{
#'     \item the genes-by-patches assays `observed`, `expected`, `variance`,
#'       `p_value`, `p_adjusted` (observed Moran's I, its null expectation
#'       and variance, raw and adjusted p-values) and `status`. A status of
#'       `"ok"` indicates a completed calculation; non-testable inputs such
#'       as constant or non-finite residuals have missing statistics and an
#'       explanatory status. The variance is `NA` unless
#'       `inference_method = "ols"`, and p-values are `NA` in descriptive
#'       mode (`n_permutations = 0` without OLS). Patches that were not
#'       tested are `NA`.
#'     \item the `colData` columns `n_cells` and `effective_k`: the number of
#'       cells and the number of neighbors used per patch.
#'     \item `metadata()$SpaceMosaic$getMoranGlobal`: the cell and patch
#'       tables and assay used and the graph, inference and adjustment
#'       settings.
#'   }
#'   Use [patchResults()] with `type = "getMoranGlobal"` to extract the
#'   results.
#'
#' @seealso [getMoranGlobal()], [getMoranGlobal.spe()]
#'
#' @importFrom SummarizedExperiment assayNames assay colData
#'
#' @examplesIf requireNamespace("spatialdataR", quietly = TRUE)
#' library(SpatialExperiment)
#' library(spatialdataR)
#' spe <- readRDS(system.file("extdata", "cosmx_carcinoma.rds", package = "SpaceMosaic"))
#' spe <- spe[1:10, spe$celltype == "Cancer.cells"]
#' sd <- spe_to_spatialdata(spe)
#' sd <- getPatches.sd(
#'   sd = sd,
#'   X = "distance_to_fibroblast",
#'   npatches = 50
#' )
#' sd <- patchDE.sd(sd,
#'   predictor_cols = "distance_to_fibroblast",
#'   return_residuals = TRUE
#' )
#' sd <- getMoranGlobal.sd(sd,
#'   inference_method = "ols", predictor_cols = "distance_to_fibroblast")
#' moran <- table(sd, "patches_moran")
#' assay(moran, "p_adjusted")[1:5, 1:5]
#' head(patchResults(sd, type = "getMoranGlobal"))
#' @export
getMoranGlobal.sd <- function(sd, assay_name = "residuals",
                              patch_column = "patch", k = 10L,
                              inference_method = c("permutation", "ols"),
                              n_permutations = 0L,
                              alternative = c("greater", "less", "two.sided"),
                              p_adjust_method = "BH",
                              adjustment_scope = c("global", "patch", "gene"),
                              verbose = TRUE, predictor_cols = NULL,
                              BPPARAM = BiocParallel::SerialParam(),
                              table = 1,
                              patch_table = "patches",
                              moran_table = "patches_moran") {

    .require_spatialdataR()
    .check_sd(sd)
    sce <- spatialdataR::table(sd, table)
    # Stored in the metadata, so keep the name rather than an index.
    if (is.numeric(table)) table <- spatialdataR::tableNames(sd)[table]
    .checkTableName(moran_table, "moran_table", not = c(table, patch_table))
    inference_method <- match.arg(inference_method)
    alternative <- match.arg(alternative)
    adjustment_scope <- match.arg(adjustment_scope)

    if (!is.character(assay_name) || length(assay_name) != 1) {
      stop("'assay_name' must be a single character string.")
    }

    if (!assay_name %in% assayNames(sce)) {
      stop(sprintf("'%s' not found in assay names of 'tables(sd)[[table]]'. Available assays: %s",
                   assay_name, paste(assayNames(sce), collapse = ", ")))
    }

    if (!patch_column %in% colnames(colData(sce))) {
      stop(sprintf("'%s' not found in colData(tables(sd)[[table]]). Available: %s",
                   patch_column, paste(colnames(colData(sce)), collapse = ", ")))
    }

    df <- NULL
    if (inference_method == "ols") {
      if (is.null(predictor_cols) || !is.character(predictor_cols) ||
          anyNA(predictor_cols) || anyDuplicated(predictor_cols)) {
        stop("predictor_cols must be a character vector of colData names.")
      }
      missing_cols <- setdiff(predictor_cols, colnames(colData(sce)))
      if (length(missing_cols) > 0L) {
        stop("The following predictor_cols are not columns of colData(tables(sd)[[table]]): ",
             paste(missing_cols, collapse = ", "))
      }
      df <- as.data.frame(colData(sce)[, predictor_cols, drop = FALSE])
    } else if (!is.null(predictor_cols)) {
      stop("predictor_cols is only used when inference_method = 'ols'.")
    }

    .checkTableExists(sd, patch_table, "patch table",
                      "run getPatches.sd() first or set `patch_table`")
    patch_sce <- spatialdataR::table(sd, patch_table)

    # Only the patches of the patch table are analysed: those with a polygon,
    # or the ones kept after subsetting the patch table.
    patch <- SummarizedExperiment::colData(sce)[[patch_column]]
    patch[!as.character(patch) %in% colnames(patch_sce)] <- NA

    res <- getMoranGlobal(residuals = t(assay(sce, assay_name)),
                          xy = .sdCoords(sd, sce),
                          patch = patch,
                          k = k,
                          inference_method = inference_method,
                          n_permutations = n_permutations,
                          alternative = alternative,
                          p_adjust_method = p_adjust_method,
                          adjustment_scope = adjustment_scope,
                          verbose = verbose, df = df,
                          BPPARAM = BPPARAM)

    # Long results (one row per gene and patch) -> genes x patches matrices
    genes <- unique(res$gene)
    patches <- unique(res$patch)
    idx <- cbind(match(res$gene, genes), match(res$patch, patches))
    mats <- list()
    for (stat in c("observed", "expected", "variance", "p_value",
                   "p_adjusted", "status")) {
        m <- matrix(NA, length(genes), length(patches),
                    dimnames = list(genes, patches))
        storage.mode(m) <- storage.mode(res[[stat]])
        m[idx] <- res[[stat]]
        mats[[stat]] <- m
    }
    y <- .patchResultTable(patch_sce, genes)
    y <- .patchTableAssays(y, mats)

    # Per-patch values
    first <- res[!duplicated(res$patch), , drop = FALSE]
    i <- match(colnames(y), first$patch)
    y$n_cells <- first$n_cells[i]
    y$effective_k <- first$effective_k[i]

    S4Vectors::metadata(y)$SpaceMosaic$getMoranGlobal <- list(
        table = table,
        patch_table = patch_table,
        assay_name = assay_name,
        k = k,
        inference_method = inference_method,
        predictor_cols = predictor_cols,
        n_permutations = n_permutations,
        alternative = alternative,
        p_adjust_method = p_adjust_method,
        adjustment_scope = adjustment_scope
    )
    .sdSetResultTable(sd, moran_table, y)
}

#' Calculate local Moran diagnostics for a SpatialData object
#'
#' getMoranLocal() method for \code{SpatialData} objects. Extracts residuals
#' from the specified assay of \code{tables(sd)[[table]]}, spatial coordinates
#' from the shapes or labels element it annotates and patch assignments from
#' its \code{colData}, then calls [getMoranLocal()]. Optional OLS inference
#' uses `predictor_cols` as in [patchDE.sd()]. Cell identifiers are taken from
#' \code{colnames(tables(sd)[[table]])}.
#'
#' Unlike [getMoranGlobal.sd()], the result is not stored in `sd`: it has one
#' row per cell and gene, and is the input expected by [plotMoranLocal()],
#' [plotMoranQuadrants()], [plotMoranResiduals()] and [plotMoranScatter()].
#' Subset genes or complete patches of the table to limit its size.
#'
#' @param sd A \code{SpatialData} object.
#' @param assay_name Character; name of the assay in \code{tables(sd)[[table]]}
#'   containing the values to test (e.g. Pearson residuals). Default
#'   \code{"residuals"}.
#' @param patch_column Name of the column in `colData(tables(sd)[[table]])`
#'   where patch assignments are stored. Default `"patch"`.
#' @param predictor_cols Character vector naming the columns of
#'   `colData(tables(sd)[[table]])` used as predictors in the fitted
#'   regression, as in [patchDE.sd()]. Required for
#'   `inference_method = "ols"`; otherwise must be NULL. An empty character
#'   vector specifies an intercept-only model.
#' @inheritParams getMoranLocal
#' @inheritParams embedCellNeighborhoods.sd
#' @param verbose Logical; report the workload and show progress over patches.
#' @return The cell-level data frame described in [getMoranLocal()].
#'   `cell_index` refers to the columns of `tables(sd)[[table]]`.
#' @seealso [getMoranLocal()], [getMoranLocal.spe()], [getMoranGlobal.sd()]
#'
#' @importFrom SummarizedExperiment assayNames assay colData
#'
#' @examplesIf requireNamespace("spatialdataR", quietly = TRUE)
#' library(SpatialExperiment)
#' library(spatialdataR)
#' spe <- readRDS(system.file("extdata", "cosmx_carcinoma.rds", package = "SpaceMosaic"))
#' spe <- spe[1:10, spe$celltype == "Cancer.cells"]
#' sd <- spe_to_spatialdata(spe)
#' sd <- getPatches.sd(
#'   sd = sd,
#'   X = "distance_to_fibroblast",
#'   npatches = 50
#' )
#' sd <- patchDE.sd(sd,
#'   predictor_cols = "distance_to_fibroblast",
#'   return_residuals = TRUE
#' )
#' local <- getMoranLocal.sd(sd, inference_method = "ols",
#'   predictor_cols = "distance_to_fibroblast", verbose = FALSE)
#' head(local)
#' @export
getMoranLocal.sd <- function(sd, assay_name = "residuals",
                             patch_column = "patch", k = 10L,
                             inference_method = c("none", "ols"),
                             alternative = c("two.sided", "greater", "less"),
                             p_adjust_method = "BH",
                             adjustment_scope = c("global", "patch", "gene"),
                             verbose = TRUE, predictor_cols = NULL,
                             BPPARAM = BiocParallel::SerialParam(),
                             table = 1) {

    .require_spatialdataR()
    .check_sd(sd)
    sce <- spatialdataR::table(sd, table)

    if (!is.character(assay_name) || length(assay_name) != 1L || is.na(assay_name)) {
      stop("'assay_name' must be a single character string.")
    }
    if (!assay_name %in% assayNames(sce)) {
      stop(sprintf("'%s' not found in assay names of 'tables(sd)[[table]]'. Available assays: %s",
                   assay_name, paste(assayNames(sce), collapse = ", ")))
    }
    if (!is.character(patch_column) || length(patch_column) != 1L ||
        is.na(patch_column)) {
      stop("'patch_column' must be a single character string.")
    }
    if (!patch_column %in% colnames(colData(sce))) {
      stop(sprintf("'%s' not found in colData(tables(sd)[[table]]). Available: %s",
                   patch_column, paste(colnames(colData(sce)), collapse = ", ")))
    }

    inference_method <- match.arg(inference_method)
    df <- NULL
    if (inference_method == "ols") {
      if (is.null(predictor_cols) || !is.character(predictor_cols) ||
          anyNA(predictor_cols) || anyDuplicated(predictor_cols)) {
        stop("predictor_cols must be a character vector of colData names.")
      }
      missing_cols <- setdiff(predictor_cols, colnames(colData(sce)))
      if (length(missing_cols) > 0L) {
        stop("The following predictor_cols are not columns of colData(tables(sd)[[table]]): ",
             paste(missing_cols, collapse = ", "))
      }
      df <- as.data.frame(colData(sce)[, predictor_cols, drop = FALSE])
    } else if (!is.null(predictor_cols)) {
      stop("predictor_cols is only used when inference_method = 'ols'.")
    }

    getMoranLocal(residuals = t(assay(sce, assay_name)),
                  xy = .sdCoords(sd, sce),
                  patch = colData(sce)[[patch_column]],
                  k = k, inference_method = inference_method,
                  alternative = alternative, p_adjust_method = p_adjust_method,
                  adjustment_scope = adjustment_scope, verbose = verbose,
                  df = df, BPPARAM = BPPARAM)
}
