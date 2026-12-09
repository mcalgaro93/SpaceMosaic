#' Extract patch-level results from a SpatialData object
#'
#' Returns the gene-by-patch results that \code{patchDE.sd()},
#' \code{patchMetaAnalysis.sd()} or \code{getMoranGlobal.sd()} stored as
#' assays of their results table, either as a long data frame or as a
#' genes-by-patches matrix of one statistic.
#'
#' @param x A \code{SpatialData} object on which the wrapper named by
#'   \code{type} has been run.
#' @param type Which results to return: \code{"patchDE"} (default),
#'   \code{"patchMetaAnalysis"} or \code{"getMoranGlobal"}.
#' @param predictor Optional character vector of predictors to keep. Not
#'   used for \code{type = "getMoranGlobal"}, whose results have no
#'   predictor. Default \code{NULL} keeps all of them.
#' @param stat Optional character vector of statistics to keep:
#'   \code{"est"}, \code{"se"}, \code{"pval"} and \code{"resid_mse"} (if
#'   computed) for \code{"patchDE"}; \code{"est"}, \code{"se"},
#'   \code{"pval"} and \code{"subgroups"} (if produced) for
#'   \code{"patchMetaAnalysis"}; \code{"observed"}, \code{"expected"},
#'   \code{"variance"}, \code{"p_value"}, \code{"p_adjusted"} and
#'   \code{"status"} for \code{"getMoranGlobal"}. Default \code{NULL} keeps
#'   all of them. Must be a single statistic when \code{format = "matrix"}.
#' @param format \code{"long"} (default) for a data frame with one row per
#'   gene, patch and predictor, or \code{"matrix"} for a genes-by-patches
#'   matrix of one statistic and one predictor.
#' @param result_table Name of the table holding the results. Default
#'   \code{NULL} uses the default of the wrapper: \code{"patches_de"},
#'   \code{"patches_meta"} or \code{"patches_moran"}.
#'
#' @return With \code{format = "long"}, a data frame with the columns
#'   \code{gene}, \code{patch}, \code{predictor} (except for
#'   \code{"getMoranGlobal"}) and one column per requested statistic, in the
#'   column order of the results table and then by gene. Gene-patch(-predictor)
#'   combinations whose statistics are all \code{NA}, such as patches
#'   without a fit, are left out. With \code{format = "matrix"}, the
#'   genes-by-patches matrix, with the columns of the results table and
#'   \code{NA} for patches without results.
#'
#' @details
#' The results tables have one column per patch of the patch table they were
#' computed for, in its order, so the matrix columns can be matched to the
#' patch polygons. Subsetting a results table to some patches therefore also
#' restricts what is returned.
#'
#' The residual mean square error (\code{resid_mse}) of \code{patchDE.sd()}
#' does not depend on the predictor; in the long format it is repeated for
#' each predictor.
#'
#' @seealso \code{\link{patchDE.sd}}, \code{\link{patchMetaAnalysis.sd}},
#'   \code{\link{getMoranGlobal.sd}}
#'
#' @examplesIf requireNamespace("spatialdataR", quietly = TRUE)
#' library(SpatialExperiment)
#' spe <- readRDS(system.file("extdata", "cosmx_carcinoma.rds", package = "SpaceMosaic"))
#' spe <- spe[1:10, spe$celltype == "Cancer.cells"]
#' sd <- spe_to_spatialdata(spe)
#' sd <- getPatches.sd(sd, X = "distance_to_fibroblast", npatches = 50)
#' sd <- patchDE.sd(sd, predictor_cols = "distance_to_fibroblast")
#' head(patchResults(sd))
#' z <- patchResults(sd, stat = "est", format = "matrix") /
#'   patchResults(sd, stat = "se", format = "matrix")
#' z[1:5, 1:5]
#' @export
patchResults <- function(x,
                         type = c("patchDE", "patchMetaAnalysis",
                                  "getMoranGlobal"),
                         predictor = NULL,
                         stat = NULL,
                         format = c("long", "matrix"),
                         result_table = NULL) {
    type <- match.arg(type)
    format <- match.arg(format)
    if (!methods::is(x, "SpatialData")) {
        stop("`x` must be a SpatialData object.")
    }
    .require_spatialdataR()
    .check_sd(x)
    if (is.null(result_table)) {
        result_table <- .resultTableDefaults[[type]]
    }
    .checkTableExists(x, result_table, "results table",
                      paste0("run ", type, ".sd() first or set `result_table`"))
    y <- spatialdataR::table(x, result_table)
    info <- S4Vectors::metadata(y)$SpaceMosaic[[type]]
    if (is.null(info)) {
        stop("Table '", result_table, "' holds no ", type, ".sd() results.")
    }

    # The results as a list, by predictor, of named lists of genes x patches
    # matrices, one per statistic. Moran's I has a single unnamed group.
    has_predictor <- type != "getMoranGlobal"
    an <- SummarizedExperiment::assayNames(y)
    get <- function(nm) as.matrix(SummarizedExperiment::assay(y, nm))
    if (has_predictor) {
        known <- c("est", "se", "pval", "subgroups")
        groups <- lapply(stats::setNames(nm = info$predictors), function(p) {
            s <- known[paste0(known, "_", p) %in% an]
            m <- lapply(stats::setNames(nm = s), function(st)
                get(paste0(st, "_", p)))
            if ("resid_mse" %in% an) m$resid_mse <- get("resid_mse")
            m
        })
    } else {
        groups <- list(lapply(stats::setNames(nm = an), get))
    }
    stat_names <- unique(unlist(lapply(groups, names)))

    if (!is.null(predictor)) {
        if (!has_predictor) {
            stop("`predictor` is not used for type = \"", type, "\", whose ",
                 "results have no predictor.")
        }
        unknown <- setdiff(predictor, names(groups))
        if (length(unknown) > 0) {
            stop("Unknown `predictor`: ", paste(unknown, collapse = ", "),
                 ". Available: ", paste(names(groups), collapse = ", "))
        }
        groups <- groups[predictor]
    }
    if (!is.null(stat)) {
        unknown <- setdiff(stat, stat_names)
        if (length(unknown) > 0) {
            stop("Unknown `stat`: ", paste(unknown, collapse = ", "),
                 ". Available: ", paste(stat_names, collapse = ", "))
        }
    }

    if (format == "matrix") {
        if (length(stat) != 1L) {
            stop("`format = \"matrix\"` needs a single `stat`, one of: ",
                 paste(stat_names, collapse = ", "))
        }
        # resid_mse is the same for every predictor.
        if (has_predictor && length(groups) > 1L && stat != "resid_mse") {
            stop("`format = \"matrix\"` needs a single predictor; set ",
                 "`predictor` to one of: ", paste(names(groups), collapse = ", "))
        }
        m <- groups[[1]][[stat]]
        if (is.null(m)) {
            stop("Statistic '", stat, "' is not available for predictor '",
                 names(groups)[1], "'.")
        }
        return(m)
    }

    keep <- if (is.null(stat)) stat_names else stat
    genes <- rownames(y)
    patches <- colnames(y)
    out <- lapply(seq_along(groups), function(g) {
        mats <- groups[[g]]
        df <- data.frame(
            gene = rep(genes, length(patches)),
            patch = rep(patches, each = length(genes)),
            stringsAsFactors = FALSE
        )
        if (has_predictor) df$predictor <- names(groups)[g]
        for (s in keep) {
            df[[s]] <- if (is.null(mats[[s]])) NA else as.vector(mats[[s]])
        }
        df[rowSums(!is.na(df[keep])) > 0, , drop = FALSE]
    })
    out <- do.call(rbind, out)
    rownames(out) <- NULL
    out
}
