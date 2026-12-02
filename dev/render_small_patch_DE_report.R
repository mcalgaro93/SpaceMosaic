# Render the completed simulation as a self-contained English HTML report.
# No Pandoc or package installation is required.
# Run: Rscript dev/render_small_patch_DE_report.R
suppressPackageStartupMessages(library(ggplot2))
ggplot2::theme_set(ggplot2::theme_bw(base_size = 12))
out_dir <- Sys.getenv("SPACEMOSAIC_DE_OUT", "dev/runs/small_patch_DE_stress")
study <- readRDS(file.path(out_dir, "study.rds"))
s <- study$summary
raw <- read.csv(file.path(out_dir, "replicate_metrics.csv"), stringsAsFactors = FALSE)

esc <- function(x) {
  x <- gsub("&", "&amp;", as.character(x), fixed = TRUE)
  x <- gsub("<", "&lt;", x, fixed = TRUE)
  gsub(">", "&gt;", x, fixed = TRUE)
}
table_html <- function(x) {
  paste0('<div class="table-scroll"><table><thead><tr>',
    paste0("<th>", esc(names(x)), "</th>", collapse = ""),
    "</tr></thead><tbody>",
    paste(vapply(seq_len(nrow(x)), function(i) paste0("<tr>",
      paste0("<td>", esc(unlist(x[i, ], use.names = FALSE)), "</td>", collapse = ""),
      "</tr>"), ""), collapse = "\n"), "</tbody></table></div>")
}
pct <- function(x) ifelse(is.finite(x), sprintf("%.1f%%", 100 * x), "n/a")
ci <- function(x, se) ifelse(is.finite(x),
  sprintf("%+.1f pp [%.1f, %.1f]", 100*x, 100*(x-1.96*se), 100*(x+1.96*se)), "n/a")
image_html <- function(name, alt) {
  f <- file.path(out_dir, paste0(name, ".png"))
  b <- readBin(f, "raw", n = file.info(f)$size)
  paste0('<img alt="', esc(alt), '" src="data:image/png;base64,',
         jsonlite::base64_enc(b), '">')
}
null_plot_data <- study$primary[study$primary$de_fraction == 0, ]
global_null_plot <- ggplot2::ggplot(null_plot_data,
  ggplot2::aes(n, fdp, colour = backend, group = backend)) +
  ggplot2::geom_hline(yintercept = 0.05, linetype = 2, colour = "grey35") +
  ggplot2::geom_errorbar(ggplot2::aes(ymin = any_discovery_low,
                                   ymax = any_discovery_high), width = 0.025) +
  ggplot2::geom_line() + ggplot2::geom_point(size = 2) +
  ggplot2::facet_grid(scenario ~ model) +
  ggplot2::scale_x_log10(breaks = c(6,8,12,16,24,32,64)) +
  ggplot2::scale_colour_manual(values = c("hastyDE" = "#2864a5",
                                         "limmaDE (pipeline settings)" = "#d65f25")) +
  ggplot2::labs(title = "Global-null FDR: probability of any BH discovery",
    subtitle = "All 1,000 genes are null; nominal FDR = 5%",
    x = "Cells per patch", y = "Probability", colour = NULL,
    caption = "Error bars: exact binomial 95% intervals across independent patches.") +
  ggplot2::theme(legend.position = "bottom",
    strip.background = ggplot2::element_rect(fill = "grey85", colour = "grey35"),
    strip.text.x.top = ggplot2::element_text(size = 11, colour = "black"),
    strip.text.y.right = ggplot2::element_text(size = 11, colour = "black", angle = -90))
ggplot2::ggsave(file.path(out_dir, "core_global_null_fdr.png"), global_null_plot,
               width = 11, height = 6.5, dpi = 180)
grDevices::svg(file.path(out_dir, "core_global_null_fdr.svg"), width = 11, height = 6.5)
print(global_null_plot); dev.off()
is_pipeline <- function(z) {
  (z$scenario == "Gaussian" & z$method == "limma_robust_trend") |
    (z$scenario == "Pearson" & z$method == "limma_robust")
}
keys <- c("scenario", "variant", "n", "coefficients", "df_resid", "de_fraction")
core <- s[s$variant == "baseline" & s$de_fraction == 0.1, ]
h <- core[core$method == "hasty", ]
l <- core[is_pipeline(core), ]
comparison <- merge(h, l, by = keys, suffixes = c("_hasty", "_limma"))
d <- study$paired[study$paired$variant == "baseline" &
                   study$paired$de_fraction == 0.1 & is_pipeline(study$paired), ]
comparison <- merge(comparison, d[, c(keys, "power_delta", "power_delta_mcse")], by = keys)
comparison <- comparison[order(comparison$scenario, comparison$coefficients, comparison$n), ]
display <- function(z) data.frame(
  Scenario = z$scenario, Cells = z$n, Coefficients = z$coefficients,
  `Residual df` = z$df_resid,
  `hasty power` = pct(z$power_hasty), `limma power` = pct(z$power_limma),
  `Paired gain (95% MC interval)` = ci(z$power_delta, z$power_delta_mcse),
  `hasty FDR` = pct(z$fdp_hasty), `limma FDR` = pct(z$fdp_limma), check.names = FALSE)
write.csv(display(comparison), file.path(out_dir, "presentation_table.csv"), row.names = FALSE)
brief <- display(comparison[comparison$n %in% c(12, 24), ])

null <- s[s$variant == "baseline" & s$de_fraction == 0 &
            s$method != "ols_reference" &
            (s$method == "hasty" | is_pipeline(s)) & s$n %in% c(6,12,24,64), ]
null <- null[order(null$scenario, null$coefficients, null$n, null$method), ]
null_table <- data.frame(Scenario = null$scenario, Cells = null$n,
  Coefficients = null$coefficients,
  Method = ifelse(null$method == "hasty", "hastyDE", "limmaDE"),
  `Raw FPR` = pct(null$fpr), `Global-null FDR` = pct(null$fdp),
  `Exact 95% interval` = paste0("[", pct(null$any_discovery_low), ", ",
                               pct(null$any_discovery_high), "]"), check.names = FALSE)

method_labels <- c(hasty = "hastyDE", ols_reference = "Unmoderated OLS reference",
  limma_plain = "limma EB", limma_robust = "limma EB + robust",
  limma_trend = "limma EB + trend", limma_robust_trend = "limma EB + robust + trend")
abl <- s[s$scenario == "Gaussian" & s$variant %in%
           c("baseline", "mean_variance_trend", "hypervariable") &
           s$coefficients == 2 & s$n == 12 & s$de_fraction == 0.1 &
           s$method != "ols_reference", ]
abl <- abl[order(abl$variant, match(abl$method, names(method_labels))), ]
ablation_table <- data.frame(Scenario = abl$variant, Method = method_labels[abl$method],
  Power = pct(abl$power), `Empirical FDR` = pct(abl$fdp), check.names = FALSE)

sens <- s[s$scenario == "Pearson" & s$variant %in% c("baseline", "equal_depth", "sparse_counts") &
            s$n == 12 & s$coefficients == 2 & s$de_fraction == 0.1 &
            s$method %in% c("hasty", "limma_plain", "limma_robust"), ]
sens <- sens[order(sens$variant, match(sens$method, names(method_labels))), ]
pearson_table <- data.frame(Scenario = sens$variant, Method = method_labels[sens$method],
  Power = pct(sens$power), `Empirical FDR` = pct(sens$fdp),
  `Undefined tests` = pct(sens$invalid), check.names = FALSE)

t <- study$timings
t <- aggregate(elapsed_seconds ~ n + coefficients + genes + input + method, t,
               median, na.action = na.pass)
timing_comparison <- merge(t[t$method == "hasty", ], t[t$method == "limma", ],
  by = c("n", "coefficients", "genes", "input"), suffixes = c("_hasty", "_limma"))
write.csv(timing_comparison, file.path(out_dir, "runtime_summary.csv"), row.names = FALSE)
tt <- timing_comparison[timing_comparison$n == 16 & timing_comparison$coefficients == 2, ]
timing_table <- data.frame(Cells = tt$n, Genes = tt$genes, Input = tt$input,
  `hastyDE (ms)` = sprintf("%.2f", 1000*tt$elapsed_seconds_hasty),
  `limmaDE (ms)` = sprintf("%.2f", 1000*tt$elapsed_seconds_limma),
  `Runtime ratio` = sprintf("%.1fx", tt$elapsed_seconds_limma/tt$elapsed_seconds_hasty),
  check.names = FALSE)
timing_failures <- unique(study$timings[nzchar(study$timings$fit_error),
  c("n", "coefficients", "genes", "input", "method", "fit_error"), drop = FALSE])

num <- study$numerical
num$invalid_p <- pct(num$invalid_p)
num$residual_error <- ifelse(is.finite(num$residual_error),
                            format(num$residual_error, digits = 3), "n/a")
num$error[is.na(num$error)] <- ""
num$warnings[is.na(num$warnings)] <- ""

# Quantify both option ablations using paired patches, not unpaired differences.
option_comparison <- function(variant, comparator, target) {
  z <- raw[raw$variant == variant & raw$scenario == "Gaussian" & raw$n == 12 &
             raw$coefficients == 2 & raw$de_fraction == 0.1, ]
  a <- z[z$method == comparator, ]; b <- z[z$method == target, ]
  b <- b[match(a$replicate, b$replicate), ]
  delta <- b$power - a$power
  data.frame(Scenario = variant, Comparison = paste(method_labels[target], "vs", method_labels[comparator]),
    `Paired power gain (95% MC interval)` = ci(mean(delta), sd(delta)/sqrt(length(delta))),
    `FDR before` = pct(mean(a$fdp)), `FDR after` = pct(mean(b$fdp)), check.names = FALSE)
}
options <- rbind(option_comparison("hypervariable", "limma_plain", "limma_robust"),
                 option_comparison("mean_variance_trend", "limma_robust", "limma_robust_trend"))

g12 <- comparison[comparison$scenario == "Gaussian" & comparison$n == 12 & comparison$coefficients == 2, ]
p12 <- comparison[comparison$scenario == "Pearson" & comparison$n == 12 & comparison$coefficients == 2, ]
tiny <- s[s$variant == "baseline" & s$scenario == "Pearson" & s$n == 6 &
            s$coefficients == 5 & s$de_fraction == 0.1 & s$method == "limma_robust", ]
tiny_null <- s[s$variant == "baseline" & s$scenario == "Pearson" & s$n == 6 &
                s$coefficients == 5 & s$de_fraction == 0 & s$method == "limma_robust", ]
findings <- paste0(
  '<h2>Key findings for the group</h2><ul>',
  '<li><strong>Gaussian, 12 cells, 2 coefficients:</strong> BH power increased from ',
  pct(g12$power_hasty), ' to ', pct(g12$power_limma), '; empirical FDR was ',
  pct(g12$fdp_hasty), ' and ', pct(g12$fdp_limma), ', respectively.</li>',
  '<li><strong>Pearson, 12 cells, 2 coefficients:</strong> BH power increased from ',
  pct(p12$power_hasty), ' to ', pct(p12$power_limma), '; empirical FDR was ',
  pct(p12$fdp_hasty), ' and ', pct(p12$fdp_limma), ', respectively.</li>',
  '<li><strong>Extreme patches remain problematic:</strong> with 6 cells and 5 coefficients ',
  '(1 residual df), Pearson limma FDR was ', pct(tiny$fdp), ' (approximate 95% Monte Carlo interval ',
  pct(pmax(0,tiny$fdp-1.96*tiny$fdp_mcse)), '–', pct(pmin(1,tiny$fdp+1.96*tiny$fdp_mcse)),
  '). With all genes null, it was ', pct(tiny_null$fdp), ' (exact 95% interval ',
  pct(tiny_null$any_discovery_low), '–', pct(tiny_null$any_discovery_high),
  '). More discoveries in that setting are not evidence of reliable inference.</li>',
  '<li><strong>The gain is conditional:</strong> it depends on residual df, variance structure, ',
  'and preprocessing, and largely diminishes in the larger baseline patches. ',
  'Both methods have very low absolute power in the smallest Gaussian patches at the simulated effect size.</li></ul>',
  '<div class="callout"><strong>Interpretation:</strong> These simulations provide a practical reason ',
  'to retain a moderated inference option; they do not justify assuming that every tiny patch is testable. ',
  'The evidence does not require maintaining two independent OLS implementations. ',
  'A future shared fitting engine and optional moderation remain an architectural choice, ',
  'not an implementation delivered by this study. Further validation on realistic spatial dependence ',
  'and patch selection is still needed before treating nominal FDR as guaranteed.</div>')

html <- paste0('<!doctype html><html lang="en"><head><meta charset="utf-8">',
  '<meta name="viewport" content="width=device-width,initial-scale=1">',
  '<title>Small-patch DE stress test — SpaceMosaic</title><style>',
  'body{font-family:Arial,sans-serif;color:#1b2735;background:#f4f6f8;margin:0;line-height:1.55}',
  'main{max-width:1180px;margin:32px auto;background:white;padding:36px 44px;border-radius:12px}',
  'h1,h2,h3{line-height:1.2;color:#16324d}h1{font-size:32px}h2{margin-top:42px}',
  '.subtitle{color:#576878}.callout{background:#eaf1f8;padding:18px 22px;border-left:4px solid #2864a5}',
  '.caution{background:#fff3e7;padding:18px 22px;border-left:4px solid #d65f25}',
  'img{width:100%;height:auto;margin:18px 0}.table-scroll{overflow:auto}',
  'table{border-collapse:collapse;font-size:13px;width:100%;margin:16px 0}',
  'th,td{text-align:left;padding:9px 10px;border-bottom:1px solid #dbe1e6}',
  'th{background:#edf2f6;white-space:nowrap}tr:nth-child(even){background:#f8fafc}',
  'code{background:#edf2f6;padding:2px 5px}a{color:#2864a5}.small{font-size:13px;color:#576878}',
  '@media print{body{background:white}main{margin:0;padding:0}h2{break-after:avoid}img{break-inside:avoid}}',
  '</style></head><body><main>',
  '<h1>Does limma help in small patches?</h1>',
  '<p class="subtitle">SpaceMosaic · simulation stress test · 2 December 2026 · ',
  nrow(study$grid)*study$n_reps, ' independently simulated patches</p>',
  '<div class="callout"><strong>Decision being tested:</strong> Does empirical Bayes moderation improve discovery enough to justify keeping a moderated inference option alongside ordinary OLS? Numerical stability is assessed separately. Neither package backend was modified.</div>',
  findings,
  '<h2>1. Experimental design</h2>',
  '<ul><li><strong>Patch sizes:</strong> 6, 8, 12, 16, 24, 32, and 64 cells.</li>',
  '<li><strong>Design:</strong> 2 or 5 coefficients including the intercept: exposure alone, or exposure plus three nuisance covariates. All predictors are continuous, independently generated normal variables, standardized within each patch. Residual df range from 1 to 62.</li>',
  '<li><strong>Replication:</strong> ', study$n_reps, ' independent patches per configuration, ',
  study$n_genes, ' genes per patch. Both methods receive the same data within each replicate.</li>',
  '<li><strong>Ground truth:</strong> either all genes null for the tested exposure, or 10% truly differential with randomly signed effects. Nuisance effects may be nonzero in either case. Effects are fixed in strength across sample sizes.</li>',
  '<li><strong>Gaussian:</strong> independent normal errors with heterogeneous gene SDs, log(SD) ~ N(0, 0.5²). True exposure effects are ±0.8 gene SD per exposure SD; gene baselines are N(5,1). Nuisance effects, where present, have SD 0.3 gene SD.</li>',
  '<li><strong>Pearson:</strong> negative-binomial counts with size=10, gene abundance log-normal with median 5 and log-SD 1; independent cell depth factors have log-SD 0.5. Effects are ±0.5 natural-log fold change per exposure SD. Nuisance log-effects have SD 0.15. Counts are transformed using the package’s exact <code>pearsonResiduals</code> function and the supplied exogenous depth factors. These are not gene-panel row sums.</li>',
  '<li><strong>Additional scenarios:</strong> constant Gaussian variance; an inverse mean–variance trend (SD multiplied by exp[−0.4 × (baseline−5)]); 5% hypervariable Gaussian genes (SD ×5); equal count depths; sparse counts (median abundance 0.25). These use 6, 12, and 24 cells and 2 coefficients.</li></ul>',
  '<p><strong>Primary pipeline settings:</strong> hastyDE unchanged; limma robust=TRUE, with trend=TRUE for Gaussian expression and trend=FALSE for Pearson residuals. Gaussian data are a controlled continuous-expression model, not a complete log-count preprocessing model.</p>',
  '<p>Additional limma runs separate plain EB, robust EB, trend EB, and robust+trend EB where appropriate. An unmoderated <code>lmFit</code> reference isolates numerical differences from moderation; it is not a new hastyDE implementation. A shared limma fit avoids repeated fitting during simulations. Every configuration validates its first replicate against the actual <code>limmaDE</code> wrapper for each option combination (p-value tolerance 10⁻¹²). Runtime uses the actual public wrappers.</p>',
  '<h2>2. Detection power and FDR</h2>',
  '<p>Power is the fraction of true DE genes discovered after BH correction at 5%, across all 1,000 genes within a single patch. Empirical FDR is the mean false-discovery proportion across independent patches, assigning zero when no genes are discovered. FDR is not the fraction of null genes with raw p&lt;0.05, and is not pooled across patches.</p>',
  image_html('core_power', 'Power by patch size, model complexity, and expression scenario'),
  table_html(brief),
  '<p class="small">Intervals describe Monte Carlo uncertainty in the paired power difference, not variability between biological studies. “pp” means percentage points. Full results for every patch size are in presentation_table.csv and summary.csv.</p>',
  image_html('core_fdp', 'Empirical FDR in mixed-null simulations'),
  '<h2>3. Null calibration</h2>',
  image_html('core_global_null_fdr', 'Probability of any discovery when every gene is null'),
  image_html('core_fpr', 'Unadjusted false-positive rates under the global null'),
  '<p>Under the global null, FDR equals the probability of at least one BH discovery. The table gives exact binomial 95% intervals across patches; with ',
  study$n_reps, ' replicates, estimates close to 5% remain uncertain. A curve near the nominal line does not establish exact FDR control.</p>',
  table_html(null_table),
  '<h2>4. What do robust and trend contribute?</h2>',
  image_html('gaussian_ablation', 'Gaussian option ablation'),
  '<p>Gaussian examples below use 12 cells, 2 coefficients, and 10% DE. Option effects must be read alongside calibration. Hypervariable genes are not removed from either the true-DE or null sets.</p>',
  table_html(ablation_table), table_html(options),
  '<p><code>robust</code> modifies prior estimation, not the regression coefficients. <code>trend</code> makes the variance prior depend on average expression. Neither option guarantees an improvement in every data-generating model.</p>',
  '<h3>Pearson sensitivity checks</h3>', table_html(pearson_table),
  '<div class="caution"><strong>Pearson caveat:</strong> transformed negative-binomial counts need not have Gaussian, independent, homoskedastic regression errors. Depth variation, nonlinear exposure effects, estimated gene means, low counts, and zero genes can affect calibration. Moderation alone does not repair model misspecification. Genes with all-zero expression are retained in the test family: undefined p-values count as non-discoveries and their rate is reported separately.</div>',
  '<h2>5. Numerical stress tests</h2>',
  '<p>These are separate diagnostic datasets, not extra replicates of the statistical study. They cover a large additive offset, near-collinearity (a predictor plus independent noise of SD 10⁻⁸), duplicated predictors, one gene, saturation, one cell, and constant predictors.</p>',
  table_html(num),
  '<p>limma is not free of edge cases: the current wrapper can return undefined residuals with aliased predictors, and it errors when no finite residual SD can be estimated. In this diagnostic table limma uses robust=TRUE and trend=FALSE; only three genes are used except in the single-gene case, so prior-estimation warnings should not be confused with QR fitting failures.</p>',
  '<p>In the simulated full-rank baseline and sensitivity experiments, the maximum hasty-vs-unmoderated-reference exposure p-value difference was ',
  format(max(raw$p_error, na.rm = TRUE), scientific = TRUE, digits = 3),
  '. Numerical failures in intentionally degenerate cases must not be interpreted as evidence for or against variance moderation.</p>',
  '<h2>6. End-to-end runtime</h2>', table_html(timing_table),
  '<p><strong>Failed timing configurations:</strong> failed fits are recorded as missing runtimes, never as fast fits. The 5%-density sparse matrices can contain mostly all-zero genes in tiny patches, making empirical Bayes estimation fail. This is separate from the denser count-based inference scenarios.</p>',
  table_html(timing_failures),
  '<p>Median of 7 timed batches of 5 calls per setting. Actual hastyDE and limmaDE wrappers; no residual output; limma robust=TRUE and trend=FALSE. Simulation and Pearson preprocessing are excluded. Dense inputs are standard normal; sparse inputs are 5%-density sparse matrices. These synthetic timing datasets are distinct from the inference simulations. Dense or sparse input is passed directly to each wrapper; limma’s internal conversion is included. Small timings have limited resolution and depend on the machine and R/BLAS configuration. No peak-memory benchmark was performed.</p>',
  '<h2>7. Scope and reproducibility</h2>',
  '<ul><li>This study assesses fixed, prespecified patches with independent cells. It does not evaluate spatial residual dependence, selection of patches using expression, or biological replication/pseudoreplication.</li>',
  '<li>BH correction is within each patch and exposure coefficient. FDR across all patches, genes, and coefficients is a separate question.</li>',
  '<li>The selected gene count, DE fraction, effect sizes, predictor distribution, and count model limit generalization. Gaussian and Pearson power levels are not directly comparable because their effect scales differ.</li>',
  '<li>The report records warnings, invalid tests, failed fits, and paired Monte Carlo uncertainty. No tuning was performed to favour either method.</li>',
  '<li>Rerun from the repository root: <code>Rscript dev/stress_small_patch_DE.R</code>, then <code>Rscript dev/render_small_patch_DE_report.R</code>. Optional environment variables control the replicate count and output directory. Checkpoints permit resuming a matching run.</li></ul>',
  '<p>Artifacts: configuration.csv; replicate_metrics.csv; summary.csv; paired_differences.csv; presentation_table.csv; numerical_stress.csv; runtime.csv; runtime_summary.csv; PNG and SVG plots; study.rds; sessionInfo.txt. Plot shading is approximate Monte Carlo uncertainty; exact intervals are supplied for global-null FDR.</p>',
  '<p>Method references: <a href="https://bioc.r-universe.dev/limma/doc/manual.html">limma reference manual</a>; ',
  '<a href="https://pmc.ncbi.nlm.nih.gov/articles/PMC5373812/">Phipson et al. (2016), robust empirical Bayes</a>; ',
  '<a href="https://pmc.ncbi.nlm.nih.gov/articles/PMC4402510/">Ritchie et al. (2015), limma</a>.</p>',
  '<details><summary>Session information</summary><pre>',
  esc(paste(readLines(file.path(out_dir, "sessionInfo.txt")), collapse = "\n")),
  '</pre></details></main></body></html>')
writeLines(html, file.path(out_dir, "report.html"))
cat("Report:", normalizePath(file.path(out_dir, "report.html")), "\n")
