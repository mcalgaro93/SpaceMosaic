# Development Scripts

This folder is for ad hoc method development and tuning experiments.

## Scope

- Fast iteration scripts for evolving algorithms (for example getPatches tuning).
- Benchmark runs and exploratory diagnostics.
- Not part of package unit testing or release validation.

## Suggested Layout

- getPatches_tuning_sandbox.R: main ad hoc tuning script.
- tune_stem_cell_niche_patches.R: parameter sweep and biological/geometric
  diagnostics for long crypt-villus patches in vignette Scenario 2. Performance
  is summarized directly by two biological metrics;
  near-optimal runs are in the top 10% for both. An interpretable decision tree
  identifies parameter rules associated with those results. Independent
  configurations run in parallel on macOS/Linux; set `SPACEMOSAIC_WORKERS` to
  control the number of worker processes.
- moran_toy_example.R: minimal reproducible `patchDE()` to `getMoranGlobal()`
  workflow with a spatially structured gene and a noise control. It prints the
  gene-by-patch results, writes `dev/runs/moran_toy_example.pdf`, and performs
  lightweight smoke checks. Set `SPACEMOSAIC_MORAN_PLOT` to use a different
  plot path; formal regression coverage remains in `tests/testthat/`.
- benchmark_moran_blocks.R: simulated comparison of the current descriptive
  Moran path and a prototype processing 64, 256 or 1024 genes together. Runs
  statistic-only and single-patch end-to-end timings, checks numerical
  equivalence and invalid-input statuses, and saves timings, cumulative R
  allocation measurements and a plot under `dev/runs/moran_blocks_benchmark/`.
- DE_comparison.Rmd: the single report for the `hastyDE()` / `limmaDE()`
  comparison. Introduces the original mouse-colon analysis and why it motivated
  the small-patch simulation, then presents calibration and numerical checks
  and concise findings. Read `runs/DE_comparison/report.html`.
  The checked-in `results.rds` contains compact aggregates and uncertainty
  estimates and the original real-data summary. The only separate figures are
  the mouse-colon comparison, power, empirical FDR and global-null FDR PNGs.
  Render without rerunning simulations (requires knitr, markdown, ggplot2,
  Matrix, limma and its robust-estimation dependencies; no Pandoc):

  ```sh
  Rscript -e "knitr::knit2html('dev/DE_comparison.Rmd', output='dev/runs/DE_comparison/report.html')"
  ```

  Prefix the command with `SPACEMOSAIC_DE_RERUN=1` to recompute the study.
  `SPACEMOSAIC_DE_REPS` and `SPACEMOSAIC_DE_OUT` optionally select the
  replicate count and result directory. Defaults: 200 patches in each of
  86 settings, 1,000 genes, 6–64 cells, and 2 or 5 model coefficients.
- benchmark_patch_parallelization.R: synthetic benchmark comparing serial,
  two-worker, and four-worker execution. It measures both `hasty` and `limma`
  `patchDE()` backends with many small patches and fewer larger patches, plus
  `getMoranGlobal()` with many patches. Raw timings are written to
  `dev/runs/parallel_patch_benchmark.csv` and a summary figure to
  `dev/runs/parallel_patch_benchmark.pdf`; workload sizes, repetitions, workers,
  and permutation count are configurable through the environment variables at
  the top of the script.
- runs/: optional outputs from local runs (CSV summaries, plots, notes).

## Usage Notes

- Run scripts from the repository root.
- Keep scripts reproducible enough to re-run, but lightweight for iteration speed.
- When logic stabilizes and should be regression-tested, promote it to formal tests.
