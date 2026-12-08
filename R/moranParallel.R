# Always use BiocParallel, including for one worker, so verbose reporting
# cannot change the permutation random streams. Each patch is one task.
.moranApplyPatches <- function(patch_names, FUN, BPPARAM, verbose, label) {
  if (verbose && BiocParallel::bpworkers(BPPARAM) == 1L) {
    progress_id <- cli::cli_progress_bar(label, total = length(patch_names))
    on.exit(cli::cli_progress_done(id = progress_id), add = TRUE)
    analyze_patch <- FUN
    FUN <- function(patch_name) {
      result <- analyze_patch(patch_name)
      cli::cli_progress_update(id = progress_id)
      result
    }
  }
  BiocParallel::bplapply(patch_names, FUN, BPPARAM = BPPARAM)
}
