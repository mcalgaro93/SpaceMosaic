# Compare global Moran runtimes on the real vignette data (100 patches, k=10).
# Run from the repository root:
#   Rscript dev/benchmark_moran_permutations.R
# Short execution check on ten real genes:
#   Rscript dev/benchmark_moran_permutations.R --quick
# Adjust repetitions/permutation_counts below for a different workload.
# OLS and residual permutations use different null references: this compares
# computational cost, not statistical equivalence or p-value calibration.

quick <- "--quick" %in% commandArgs(trailingOnly = TRUE)
repetitions <- if (quick) 1L else 3L
permutation_counts <- if (quick) c(9L, 19L) else c(19L, 99L, 999L)
output_dir <- file.path("dev", "runs", if (quick) {
  "moran_permutations_benchmark_quick"
} else "moran_permutations_benchmark")
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

devtools::load_all(quiet = TRUE)
suppressPackageStartupMessages(library(SpatialExperiment))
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
totals <- colSums(counts)
# Keep total-count normalization unchanged when selecting genes for quick mode.
if (quick) counts <- counts[seq_len(min(10L, nrow(counts))), , drop = FALSE]
message("Fitting real-data models; preparation is excluded from timings.")
fit <- patchDE(y = t(counts), df = predictors, patch = patch,
               method = "hasty", pearson = TRUE, tot = totals,
               return_residuals = TRUE)

scenarios <- data.frame(
  label = c("Descriptive", "Analytical OLS", paste(permutation_counts, "permutations")),
  method = c("permutation", "ols", rep("permutation", length(permutation_counts))),
  permutations = c(0L, 0L, permutation_counts)
)
run_moran <- function(i, seed) {
  getMoranGlobal(fit$residuals, grid$grid_xy, patch = patch, k = 10L,
    inference_method = scenarios$method[i],
    n_permutations = scenarios$permutations[i],
    df = if (scenarios$method[i] == "ols") predictors else NULL,
    verbose = FALSE, BPPARAM = BiocParallel::SerialParam(RNGseed = seed))
}

# Each timed call builds graphs, computes statistics/inference, assembles output,
# and applies BH where p-values exist. No warm-up is discarded. Explicit GC and
# seed setup are outside timings; GC triggered by the function is included.
raw <- list()
baseline <- NULL
for (repetition in seq_len(repetitions)) {
  # Randomize scenario order independently of each test's permutation seed.
  set.seed(1000L + repetition)
  scenario_order <- sample.int(nrow(scenarios))
  for (i in scenario_order) {
    seed <- 2000L + repetition
    gc()
    message(sprintf("Run %d/%d: %s", repetition, repetitions, scenarios$label[i]))
    timing <- system.time(result <- run_moran(i, seed))
    if (is.null(baseline)) baseline <- result
    stopifnot(identical(result$patch, baseline$patch),
              identical(result$gene, baseline$gene),
              identical(result$status, baseline$status),
              isTRUE(all.equal(result$observed, baseline$observed, tolerance = 1e-10)))
    raw[[length(raw) + 1L]] <- data.frame(
      scenario = scenarios$label[i], n_permutations = scenarios$permutations[i],
      repetition = repetition, seed = seed,
      elapsed_seconds = unname(timing[["elapsed"]]),
      user_seconds = unname(timing[["user.self"]]),
      system_seconds = unname(timing[["sys.self"]]),
      n_pairs = nrow(result), n_ok = sum(result$status == "ok"))
    message(sprintf("Elapsed: %.3f s", timing[["elapsed"]]))
    # Save completed runs as they finish, including during the longer scenarios.
    write.csv(do.call(rbind, raw), file.path(output_dir, "timings.csv"), row.names = FALSE)
  }
}
raw <- do.call(rbind, raw)
summary <- do.call(rbind, lapply(scenarios$label, function(label) {
  d <- raw[raw$scenario == label, ]
  data.frame(scenario = label, n_permutations = d$n_permutations[1],
    repetitions = nrow(d), median_seconds = median(d$elapsed_seconds),
    min_seconds = min(d$elapsed_seconds), max_seconds = max(d$elapsed_seconds),
    n_pairs = d$n_pairs[1], n_ok = d$n_ok[1])
}))
summary$relative_to_descriptive <- summary$median_seconds / summary$median_seconds[1]
summary$relative_to_ols <- summary$median_seconds / summary$median_seconds[2]
write.csv(summary, file.path(output_dir, "summary.csv"), row.names = FALSE)
writeLines(c(paste("Recorded:", format(Sys.time(), tz = "Europe/Rome", usetz = TRUE)),
  paste("Quick mode:", quick), paste("Cells:", nrow(fit$residuals)),
  paste("Genes:", ncol(fit$residuals)), "Patches: 100; k: 10; verbose: FALSE",
  paste("Commit:", system2("git", c("rev-parse", "HEAD"), stdout = TRUE)),
  "Timings exclude data loading, predictor preparation, patching and model fitting.",
  "Timings include graph construction, statistics, requested inference, BH and output.",
  "All scenarios use identical real residuals; null references differ.",
  capture.output(Sys.info()[c("sysname", "release", "machine")]),
  capture.output(sessionInfo())), file.path(output_dir, "session_info.txt"))

png(file.path(output_dir, "timing.png"), width = 1200, height = 750, res = 140)
par(mar = c(5, 10, 3, 1))
positions <- rev(seq_len(nrow(summary)))
colors <- c("grey50", "#0072B2", rep("#D55E00", length(permutation_counts)))
plot(summary$median_seconds, positions, log = "x", yaxt = "n", ylab = "",
  xlim = c(min(summary$min_seconds) / 1.5, max(summary$max_seconds) * 2),
  ylim = c(0.5, nrow(summary) + 0.5), pch = 19, col = colors,
  xlab = "Elapsed seconds (log scale; median and range across runs)",
  main = if (quick) "Execution check: 10 real genes, 100 patches, K = 10" else
    "Global Moran's I: all vignette genes, 100 patches, K = 10")
axis(2, at = positions, labels = summary$scenario, las = 1)
segments(summary$min_seconds, positions, summary$max_seconds, positions, col = colors)
points(summary$median_seconds, positions, pch = 19, col = colors)
text(summary$median_seconds, positions, sprintf("%.2f s", summary$median_seconds), pos = 3)
invisible(dev.off())
print(summary, row.names = FALSE)
cat("Results:", normalizePath(output_dir), "\n")
