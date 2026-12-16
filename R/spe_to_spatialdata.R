#' Internal function to convert a SpatialExperiment object to a SpatialData object
#'
#' Stores the spatial coordinates of a \code{SpatialExperiment} as a points
#' shapes element and everything else (assays, \code{colData},
#' \code{reducedDims}, ...) as a \code{SingleCellExperiment} table annotating
#' that shapes element.
#'
#' This function exists so that the use of SpatialData objects in SpaceMosaic
#' can be documented with the same data used to document the use of
#' SpatialExperiment objects. It is not meant to be a complete conversion
#' between these two classes of objects; users interested in such a conversion
#' should refer to the authors of the \pkg{spatialdataR} and
#' \pkg{SpatialExperiment} packages.
#'
#' Images are not converted: \code{imgData(spe)} is ignored and the resulting
#' SpatialData object has no image elements.
#'
#' @param spe A SpatialExperiment object.
#' @param shape_name Name of the shapes element that holds the cell
#'   coordinates. Default \code{"shape1"}.
#' @param table_name Name of the table element that holds the
#'   SingleCellExperiment. Default \code{"table"}.
#' @param add_cell_id If TRUE, stores the cell IDs (colnames) in the shapes
#'   so each table row can be matched to its geometry. Default TRUE.
#' @return A SpatialData object.
#'
#' @seealso \code{\link{getPatches.sd}} and the other \code{.sd} wrappers.
#'
#' @examplesIf requireNamespace("spatialdataR", quietly = TRUE)
#' library(SpatialExperiment)
#' spe <- readRDS(system.file("extdata", "cosmx_carcinoma.rds", package = "SpaceMosaic"))
#' sd <- spe_to_spatialdata(spe)
#' sd
#' @export
spe_to_spatialdata <- function(spe,
                               shape_name  = "shape1",
                               table_name  = "table",
                               add_cell_id = TRUE) {

  # ---- Input checks ----
  .require_spatialdataR()
  if (!methods::is(spe, "SpatialExperiment")) {
    stop("`spe` must be a SpatialExperiment object.")
  }
  if (add_cell_id && is.null(colnames(spe))) {
    stop("`spe` has no colnames; set them or use `add_cell_id = FALSE`.")
  }
  coords <- SpatialExperiment::spatialCoords(spe)

  # ---- Table: keep only the SingleCellExperiment part ----
  sce <- methods::as(spe, "SingleCellExperiment")

  # ---- Coordinates -> duckspatial points ----
  if (!is.matrix(coords) || ncol(coords) != 2L) {
    stop("`spatialCoords(spe)` must have exactly two columns.")
  }
  coords_df <- as.data.frame(coords)
  colnames(coords_df) <- c("x", "y")
  # Explicit instance IDs: the shapes are stored in DuckDB, which does not
  # preserve row order, so cells cannot be matched to geometries by position.
  coords_df$instance_id <- seq_len(nrow(coords_df))
  if (add_cell_id) {
    coords_df$cell_id <- colnames(spe)
  }

  # .sdShape() avoids spatialdataR's shared DuckDB table (see its comment).
  # Declaring the instance key makes spatialdataR match tables to the
  # geometries by instance_id rather than by row position.
  coords_sf <- sf::st_as_sf(coords_df, coords = c("x", "y"), crs = NA)
  sd_shapes <- .sdShape(coords_sf, instance_key = "instance_id")

  # ---- Build SpatialData and attach the table ----
  shapes_list <- stats::setNames(list(sd_shapes), shape_name)
  sd <- spatialdataR::SpatialData(shapes = shapes_list)
  sd <- spatialdataR::setTable(sd, shape_name, sce, name = table_name)
  # setTable() copies the shapes' instance IDs onto the table by position;
  # reset them so table column i is matched to the geometry of cell i.
  sce <- spatialdataR::tables(sd)[[table_name]]
  spatialdataR::instances(sce) <- seq_len(ncol(sce))
  spatialdataR::table(sd, table_name) <- sce

  sd
}
