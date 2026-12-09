# Time the real vignette case; no simulated data or permutation benchmarks.
# Run from the repository root: Rscript dev/time_moran_vignette.R
# Loading data, reconstructing X, and fitting models are outside the timer.
# Reuse the saved 100-patch partition used by the vignette.
devtools::load_all(quiet = TRUE)
suppressPackageStartupMessages(library(SpatialExperiment))

output_dir <- file.path("dev", "runs", "moran_vignette_timing")
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
grid <- readRDS("inst/extdata/moran_patch_neighborhood_grid.rds")
reference <- grid$patch_grid_results[["100"]]
spe <- HDF5Array::loadHDF5SummarizedExperiment("inst/extdata/mouse_colon")
xy <- spatialCoords(spe)
rownames(xy) <- spe$cell_id
use <- spe$tier1 == "Epithelial"
stopifnot(isTRUE(all.equal(xy[use, , drop = FALSE], grid$grid_xy)))
nn <- FNN::get.knn(as.matrix(xy), k = 100L)$nn.index
immune <- spe$tier1 == "Immune"
X <- rowSums(matrix(immune[nn], nrow = nrow(nn)))
predictors <- data.frame(X = X[use])
patch <- reference$patches$patch
counts <- assay(spe, "counts")[, use, drop = FALSE]
message("Refitting the vignette model (excluded from Moran timings).")
fit <- patchDE(y = t(counts), df = predictors, patch = patch,
               method = "hasty", pearson = TRUE, tot = colSums(counts),
               return_residuals = TRUE)
stopifnot(isTRUE(all.equal(fit$residuals[, "Fos", drop = FALSE],
                           reference$residuals, tolerance = 1e-8)))

run_moran <- function(mode) {
  getMoranGlobal(residuals = fit$residuals, xy = grid$grid_xy,
                 patch = patch, k = 10L, inference_method = mode,
                 df = if (mode == "ols") predictors else NULL,
                 n_permutations = 0L, verbose = FALSE)
}
# Five runs on identical real inputs. Each call rebuilds the graphs, computes
# statistics, and assembles output; OLS also includes null moments and BH.
# No warm-up is discarded. gc() runs before, outside each timed call; any GC
# triggered inside getMoranGlobal is included in its elapsed time.
timings <- list()
for (repetition in seq_len(5L)) {
  # Alternate order to avoid always giving either mode the first position.
  modes <- if (repetition %% 2L) c("ols", "permutation") else c("permutation", "ols")
  for (mode in modes) {
    gc()
    timing <- system.time(result <- run_moran(mode))
    timings[[length(timings) + 1L]] <- data.frame(
      mode = if (mode == "ols") "analytical_ols" else "descriptive",
      repetition = repetition, user_seconds = unname(timing[["user.self"]]),
      system_seconds = unname(timing[["sys.self"]]),
      elapsed_seconds = unname(timing[["elapsed"]]),
      n_pairs = nrow(result), n_ok = sum(result$status == "ok"))
    message(sprintf("%s run %d: %.3f s", mode, repetition, timing[["elapsed"]]))
    if (mode == "ols" && repetition == 1L) {
      cached <- reference$moran[reference$moran$k == 10L, ]
      key <- function(x) paste(x$patch, x$gene, sep = "/")
      order <- match(key(result), key(cached))
      stopifnot(!anyNA(order), identical(result$status, cached$status[order]))
      for (column in c("observed", "expected", "variance", "p_value", "p_adjusted")) {
        stopifnot(isTRUE(all.equal(result[[column]], cached[[column]][order],
                                  tolerance = 1e-8)))
      }
    }
  }
}
timings <- do.call(rbind, timings)
write.csv(timings, file.path(output_dir, "timings.csv"), row.names = FALSE)
summary <- do.call(rbind, lapply(split(timings, timings$mode), function(x) {
  data.frame(mode = x$mode[1], repetitions = nrow(x),
             median_seconds = median(x$elapsed_seconds),
             min_seconds = min(x$elapsed_seconds), max_seconds = max(x$elapsed_seconds),
             first_seconds = x$elapsed_seconds[x$repetition == 1L],
             n_pairs = x$n_pairs[1], n_ok = x$n_ok[1])
}))
write.csv(summary, file.path(output_dir, "summary.csv"), row.names = FALSE)
metadata <- c(paste("Recorded:", format(Sys.time(), tz = "Europe/Rome", usetz = TRUE)),
              paste("Git commit:", system2("git", c("rev-parse", "HEAD"), stdout = TRUE)),
              paste("Cells:", nrow(fit$residuals)),
              paste("Genes:", ncol(fit$residuals)),
              paste("Patches:", length(unique(na.omit(patch)))),
              "K: 10; permutations: 0; verbose: FALSE",
              "Includes graph building, statistics, OLS inference/BH when requested, and output.",
              "Excludes package/data loading, patch construction, and regression fitting.",
              "No pre/post-optimization comparison is performed.",
              paste("Machine:", Sys.info()[["machine"]]),
              paste("OS:", Sys.info()[["sysname"]], Sys.info()[["release"]]),
              "", capture.output(sessionInfo()))
writeLines(metadata, file.path(output_dir, "session_info.txt"))
if (Sys.info()[["sysname"]] == "Darwin") {
  hardware <- suppressWarnings(system2("system_profiler",
      c("SPHardwareDataType", "-detailLevel", "mini"),
      stdout = TRUE, stderr = FALSE))
  hardware <- grep("Model Name:|Chip:|Total Number of Cores:|Memory:",
                   hardware, value = TRUE)
  cat(paste(c("", "Hardware:", trimws(hardware)), collapse = "\n"),
      "\n", file = file.path(output_dir, "session_info.txt"), append = TRUE)
}
print(summary, row.names = FALSE)
