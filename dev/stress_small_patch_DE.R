# Reproducible small-patch study; run from the repository root:
# Rscript dev/stress_small_patch_DE.R
# Optional: SPACEMOSAIC_DE_REPS=20 SPACEMOSAIC_DE_OUT=/tmp/de-pilot Rscript ...
# This script does not change either package backend.
suppressPackageStartupMessages(library(ggplot2))
# Match the package namespace, which imports Matrix's transpose generic.
# This matters when invoking sourced wrappers on sparse input.
suppressPackageStartupMessages(library(Matrix))
source("R/DE.R")
source("R/limmaDE.R")

out_dir <- Sys.getenv("SPACEMOSAIC_DE_OUT", "dev/runs/small_patch_DE_stress")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
n_reps <- as.integer(Sys.getenv("SPACEMOSAIC_DE_REPS", "200"))
stopifnot(is.finite(n_reps), n_reps >= 2L)
n_genes <- 1000L
base_seed <- 20261202L
backend_hashes <- tools::md5sum(c("R/DE.R", "R/limmaDE.R"))
sizes <- c(6L, 8L, 12L, 16L, 24L, 32L, 64L)
core <- expand.grid(scenario = c("Gaussian", "Pearson"), variant = "baseline",
                    n = sizes, coefficients = c(2L, 5L),
                    de_fraction = c(0, 0.1), stringsAsFactors = FALSE)
sensitivity <- expand.grid(
  variant = c("constant_variance", "mean_variance_trend", "hypervariable",
              "equal_depth", "sparse_counts"),
  n = c(6L, 12L, 24L), coefficients = 2L, de_fraction = c(0, 0.1),
  stringsAsFactors = FALSE
)
sensitivity$scenario <- ifelse(sensitivity$variant %in%
  c("equal_depth", "sparse_counts"), "Pearson", "Gaussian")
grid <- rbind(core, sensitivity[, names(core)])
grid$config <- seq_len(nrow(grid))
write.csv(grid, file.path(out_dir, "configuration.csv"), row.names = FALSE)

simulate_patch <- function(cfg) {
  n <- cfg$n; k <- cfg$coefficients
  df <- as.data.frame(matrix(rnorm(n * (k - 1L)), n, k - 1L))
  names(df) <- c("exposure", if (k > 2L) paste0("covariate", seq_len(k - 2L)))
  df[] <- lapply(df, function(x) as.numeric(scale(x)))
  X <- model.matrix(~ ., df)
  de <- seq_len(n_genes) <= round(n_genes * cfg$de_fraction)
  sign <- sample(c(-1, 1), n_genes, replace = TRUE)
  if (cfg$scenario == "Gaussian") {
    baseline <- rnorm(n_genes, 5, 1)
    sigma <- exp(rnorm(n_genes, 0, 0.5))
    if (cfg$variant == "constant_variance") sigma[] <- 1
    if (cfg$variant == "mean_variance_trend") {
      sigma <- sigma * exp(-0.4 * (baseline - 5))
    }
    if (cfg$variant == "hypervariable") {
      hyper <- sample.int(n_genes, n_genes * 0.05)
      sigma[hyper] <- sigma[hyper] * 5
    }
    beta <- sign * 0.8 * sigma * de
    y <- outer(rep(1, n), baseline) + outer(df$exposure, beta)
    if (k > 2L) {
      nuisance <- matrix(rnorm((k - 2L) * n_genes, sd = 0.3), k - 2L)
      y <- y + X[, -(1:2), drop = FALSE] %*% sweep(nuisance, 2, sigma, `*`)
    }
    y <- y + sweep(matrix(rnorm(n * n_genes), n), 2, sigma, `*`)
  } else {
    # Exogenous sequencing exposures, independent of every design column.
    # These are supplied totals, not row sums of the simulated gene panel.
    depth <- exp(rnorm(n, 0, 0.5))
    if (cfg$variant == "equal_depth") depth[] <- 1
    abundance <- exp(rnorm(n_genes,
      log(if (cfg$variant == "sparse_counts") 0.25 else 5), 1))
    beta <- sign * 0.5 * de # natural-log fold change per exposure SD
    eta <- outer(rep(1, n), log(abundance)) + outer(df$exposure, beta)
    if (k > 2L) {
      eta <- eta + X[, -(1:2), drop = FALSE] %*%
        matrix(rnorm((k - 2L) * n_genes, sd = 0.15), k - 2L)
    }
    mu <- sweep(exp(eta), 1, depth, `*`)
    counts <- matrix(rnbinom(n * n_genes, mu = as.vector(mu), size = 10), n)
    y <- pearsonResiduals(counts, depth)
  }
  colnames(y) <- paste0("gene", seq_len(n_genes))
  list(y = y, df = df, X = X, de = de)
}

capture_fit <- function(fun) {
  warnings <- character()
  ans <- tryCatch(withCallingHandlers(fun(), warning = function(w) {
    warnings <<- c(warnings, conditionMessage(w)); invokeRestart("muffleWarning")
  }), error = function(e) e)
  list(value = if (inherits(ans, "error")) NULL else ans,
       error = if (inherits(ans, "error")) conditionMessage(ans) else "",
       warnings = paste(unique(warnings), collapse = " | "))
}

metrics <- function(p, de) {
  valid <- is.finite(p) & p >= 0 & p <= 1
  # Failed/undefined tests are counted as non-discoveries, never removed from
  # the multiple-testing family. Their fraction is reported separately.
  tested <- p; tested[!valid] <- 1
  rejected <- p.adjust(tested, "BH") < 0.05
  c(fpr = mean(tested[!de] < 0.05),
    raw_power = if (any(de)) mean(tested[de] < 0.05) else NA_real_,
    power = if (any(de)) mean(rejected[de]) else NA_real_,
    fdp = sum(rejected & !de) / max(1, sum(rejected)),
    discoveries = sum(rejected), any_discovery = as.numeric(any(rejected)),
    invalid = mean(!valid))
}

fit_patch <- function(dat, cfg, validate = FALSE) {
  y <- dat$y; df <- dat$df; X <- dat$X
  fits <- list(hasty = capture_fit(function() hastyDE(y, df)))
  base <- capture_fit(function() limma::lmFit(t(y), X))
  if (is.null(base$value)) stop("Reference lmFit failed: ", base$error)
  fit <- base$value
  ordinary_se <- fit$stdev.unscaled * fit$sigma
  ordinary_p <- 2 * pt(abs(fit$coefficients / ordinary_se),
                       df = fit$df.residual, lower.tail = FALSE)
  fits$ols_reference <- list(value = list(p = ordinary_p), error = "",
                            warnings = base$warnings)
  settings <- data.frame(method = c("limma_plain", "limma_robust",
                                    "limma_trend", "limma_robust_trend"),
                         robust = c(FALSE, TRUE, FALSE, TRUE),
                         trend = c(FALSE, FALSE, TRUE, TRUE))
  if (cfg$scenario == "Pearson") settings <- settings[!settings$trend, ]
  for (j in seq_len(nrow(settings))) {
    s <- settings[j, ]
    eb <- capture_fit(function() limma::eBayes(fit, robust = s$robust, trend = s$trend))
    if (!is.null(eb$value)) eb$value <- list(p = eb$value$p.value)
    fits[[s$method]] <- eb
    if (validate) {
      # The shared-fit optimization must reproduce the real package wrapper.
      actual <- capture_fit(function() limmaDE(y, df, robust = s$robust,
                                               trend = s$trend))
      if (is.null(actual$value) != is.null(eb$value)) stop("Wrapper failure mismatch")
      if (!is.null(actual$value)) {
        stopifnot(isTRUE(all.equal(unname(actual$value$p[, "exposure"]),
                                  unname(eb$value$p[, "exposure"]), tolerance = 1e-12)))
      }
    }
  }
  agreement <- c(effect_error = NA_real_, variance_error = NA_real_, p_error = NA_real_)
  if (!is.null(fits$hasty$value)) {
    h <- fits$hasty$value
    agreement <- c(
      effect_error = max(abs(h$effect[, "exposure"] - fit$coefficients[, "exposure"])),
      variance_error = max(abs(h$sigma2 - fit$sigma^2)),
      p_error = max(abs(h$p[, "exposure"] - ordinary_p[, "exposure"]), na.rm = TRUE))
  }
  do.call(rbind, lapply(names(fits), function(method) {
    f <- fits[[method]]
    p <- if (is.null(f$value)) rep(NA_real_, n_genes) else f$value$p[, "exposure"]
    cbind(data.frame(method = method, error = f$error, warnings = f$warnings),
          as.data.frame(as.list(c(metrics(p, dat$de), agreement))))
  }))
}

message("Running ", nrow(grid), " configurations x ", n_reps, " independent patches")
start <- proc.time()[["elapsed"]]
all_results <- vector("list", nrow(grid))
for (i in seq_len(nrow(grid))) {
  cfg <- grid[i, ]
  rownames(cfg) <- NULL
  checkpoint <- file.path(out_dir, sprintf("checkpoint_%03d.rds", i))
  if (file.exists(checkpoint)) {
    saved <- readRDS(checkpoint)
    if (!identical(saved$config, cfg) || saved$n_reps != n_reps ||
        saved$n_genes != n_genes || saved$seed != base_seed ||
        !identical(saved$backend_hashes, backend_hashes)) {
      stop("Incompatible checkpoint; choose a different output directory")
    }
    all_results[[i]] <- saved$results
  } else {
    rows <- vector("list", n_reps)
    for (r in seq_len(n_reps)) {
      set.seed(base_seed + i * 10000L + r)
      dat <- simulate_patch(cfg)
      res <- fit_patch(dat, cfg, validate = r == 1L)
      rows[[r]] <- cbind(cfg[rep(1L, nrow(res)), , drop = FALSE],
                        replicate = r, df_resid = cfg$n - cfg$coefficients, res,
                        row.names = NULL)
    }
    all_results[[i]] <- do.call(rbind, rows)
    saveRDS(list(config = cfg, n_reps = n_reps, n_genes = n_genes,
                 seed = base_seed, backend_hashes = backend_hashes,
                 results = all_results[[i]]), checkpoint)
  }
  message(sprintf("%d/%d %s %s n=%d k=%d DE=%.1f; %.1f s elapsed", i, nrow(grid),
    cfg$scenario, cfg$variant, cfg$n, cfg$coefficients, cfg$de_fraction,
    proc.time()[["elapsed"]] - start))
}
results <- do.call(rbind, all_results)
rownames(results) <- NULL
write.csv(results, file.path(out_dir, "replicate_metrics.csv"), row.names = FALSE)

metric_names <- c("fpr", "raw_power", "power", "fdp", "discoveries",
                  "any_discovery", "invalid")
group_names <- c("scenario", "variant", "n", "coefficients", "df_resid",
                 "de_fraction", "method")
group <- interaction(results[, group_names], drop = TRUE)
summary <- do.call(rbind, lapply(split(results, group), function(z) {
  row <- z[1, group_names, drop = FALSE]
  for (m in metric_names) {
    v <- z[[m]]; v <- v[is.finite(v)]
    row[[m]] <- if (length(v)) mean(v) else NA_real_
    row[[paste0(m, "_mcse")]] <- if (length(v) > 1L) sd(v) / sqrt(length(v)) else NA_real_
  }
  row$failed_fit_rate <- mean(nzchar(z$error))
  row$warning_rate <- mean(nzchar(z$warnings))
  row$replicates <- nrow(z)
  # Exact binomial CI for Pr(any discovery); under the global null this is FDR.
  ci <- binom.test(sum(z$any_discovery), nrow(z))$conf.int
  row$any_discovery_low <- ci[1]; row$any_discovery_high <- ci[2]
  row
}))
rownames(summary) <- NULL
write.csv(summary, file.path(out_dir, "summary.csv"), row.names = FALSE)

paired <- do.call(rbind, lapply(split(results, results$config), function(z) {
  h <- z[z$method == "hasty", ]
  do.call(rbind, lapply(setdiff(unique(z$method), "hasty"), function(m) {
    other <- z[z$method == m, ]; other <- other[match(h$replicate, other$replicate), ]
    row <- z[1, setdiff(group_names, "method"), drop = FALSE]; row$method <- m
    for (metric in c("power", "fdp", "fpr")) {
      d <- other[[metric]] - h[[metric]]; d <- d[is.finite(d)]
      row[[paste0(metric, "_delta")]] <- if(length(d)) mean(d) else NA_real_
      row[[paste0(metric, "_delta_mcse")]] <- if(length(d)>1) sd(d)/sqrt(length(d)) else NA_real_
    }
    row
  }))
}))
write.csv(paired, file.path(out_dir, "paired_differences.csv"), row.names = FALSE)

# Numerical failures are tested separately from the statistical experiment.
set.seed(base_seed)
df <- data.frame(exposure = rnorm(100), nuisance = rnorm(100))
y <- matrix(rnorm(300), 100, 3, dimnames = list(NULL, paste0("g", 1:3)))
cases <- list(
  regular = list(y = y, df = df),
  high_offset = list(y = y + 1e8, df = df),
  near_collinear = list(y = y, df = transform(df, duplicate = exposure + rnorm(100, sd = 1e-8))),
  duplicated_predictor = list(y = y, df = transform(df, duplicate = exposure)),
  single_gene = list(y = y[, 1, drop = FALSE], df = df),
  saturated = list(y = y[1:3, ], df = df[1:3, ]),
  one_cell = list(y = y[1, , drop = FALSE], df = df[1, , drop = FALSE]),
  constant_predictor = list(y = y, df = data.frame(exposure = rep(1, 100)))
)
numerical <- do.call(rbind, lapply(names(cases), function(case) {
  d <- cases[[case]]
  reference <- lm.fit(model.matrix(~ ., d$df), d$y)
  do.call(rbind, lapply(c("hasty", "limma"), function(method) {
    res <- capture_fit(function() {
      if (method == "hasty") hastyDE(d$y, d$df, return_residuals = TRUE)
      else limmaDE(d$y, d$df, return_residuals = TRUE, trend = FALSE)
    })
    f <- res$value
    data.frame(case = case, method = method, error = res$error, warnings = res$warnings,
      invalid_p = if (is.null(f)) 1 else mean(!is.finite(f$p)),
      negative_variances = if (is.null(f)) NA_integer_ else sum(f$sigma2 < 0, na.rm = TRUE),
      reported_df = if (is.null(f)) NA_real_ else min(f$df_resid),
      reference_df = reference$df.residual,
      residual_error = if (is.null(f) || all(!is.finite(f$residuals))) NA_real_
        else max(abs(f$residuals - reference$residuals), na.rm = TRUE))
  }))
}))
write.csv(numerical, file.path(out_dir, "numerical_stress.csv"), row.names = FALSE)

# End-to-end timing uses the actual public wrappers, including model.matrix,
# and excludes simulation and Pearson preprocessing for both methods.
timing_grid <- expand.grid(n = c(6L, 16L, 64L), coefficients = c(2L, 5L),
                          genes = c(1000L, 10000L), input = c("dense", "sparse"),
                          stringsAsFactors = FALSE)
timings <- list(); it <- 0L
set.seed(base_seed + 999L)
for (i in seq_len(nrow(timing_grid))) {
  cfg <- timing_grid[i, ]
  df <- as.data.frame(matrix(rnorm(cfg$n * (cfg$coefficients - 1)), cfg$n))
  names(df)[1] <- "exposure"
  y <- if (cfg$input == "dense") matrix(rnorm(cfg$n * cfg$genes), cfg$n)
    else Matrix::rsparsematrix(cfg$n, cfg$genes, density = 0.05)
  colnames(y) <- paste0("g", seq_len(cfg$genes))
  for (method in c("hasty", "limma")) {
    fun <- if (method == "hasty") function() hastyDE(y, df)
      else function() limmaDE(y, df, trend = FALSE, robust = TRUE)
    warmup <- capture_fit(fun)
    if (is.null(warmup$value)) {
      # A quick failure must never be reported as a fast successful fit.
      it <- it + 1L
      timings[[it]] <- cbind(cfg, method = method, batch = 0L,
        elapsed_seconds = NA_real_, fit_error = warmup$error,
        fit_warnings = warmup$warnings)
      next
    }
    checked_call <- function() {
      res <- capture_fit(fun)
      if (is.null(res$value)) stop("Timed fit failed: ", res$error)
      invisible(res)
    }
    for (r in seq_len(7L)) {
      gc(FALSE)
      elapsed <- system.time(for (b in seq_len(5L)) checked_call())[["elapsed"]] / 5
      it <- it + 1L
      timings[[it]] <- cbind(cfg, method = method, batch = r, elapsed_seconds = elapsed,
                             fit_error = warmup$error, fit_warnings = warmup$warnings)
    }
  }
}
timings <- do.call(rbind, timings)
write.csv(timings, file.path(out_dir, "runtime.csv"), row.names = FALSE)

labels <- c(hasty = "hastyDE", ols_reference = "Unmoderated OLS reference",
            limma_plain = "limma: EB", limma_robust = "limma: EB + robust",
            limma_trend = "limma: EB + trend",
            limma_robust_trend = "limma: EB + robust + trend")
primary <- summary[summary$variant == "baseline" &
  (summary$method == "hasty" |
   (summary$scenario == "Gaussian" & summary$method == "limma_robust_trend") |
   (summary$scenario == "Pearson" & summary$method == "limma_robust")), ]
primary$backend <- ifelse(primary$method == "hasty", "hastyDE", "limmaDE (pipeline settings)")
primary$model <- paste0(primary$coefficients, " coefficients (including intercept)")
theme_set(theme_bw(base_size = 12))
save_plot <- function(plot, name, width = 11, height = 6.5) {
  ggsave(file.path(out_dir, paste0(name, ".png")), plot, width = width, height = height, dpi = 180)
  grDevices::svg(file.path(out_dir, paste0(name, ".svg")), width = width, height = height)
  print(plot); dev.off()
}
for (metric in c("power", "fdp", "fpr")) {
  z <- primary[primary$de_fraction == if (metric == "fpr") 0 else 0.1, ]
  z$mcse <- z[[paste0(metric, "_mcse")]]
  z$estimate <- z[[metric]]
  titles <- c(power = "Detection power at nominal BH FDR 5%", fdp = "Empirical FDR at nominal BH FDR 5%",
              fpr = "Unadjusted false-positive rate under the global null")
  p <- ggplot(z, aes(n, estimate, colour = backend, group = backend)) +
    geom_ribbon(aes(ymin = pmax(0, estimate - 1.96 * mcse),
                    ymax = pmin(1, estimate + 1.96 * mcse), fill = backend),
                alpha = 0.12, colour = NA) +
    geom_line(linewidth = 0.8) + geom_point(size = 2) +
    facet_grid(scenario ~ model) + scale_x_log10(breaks = sizes) +
    scale_colour_manual(values = c("hastyDE" = "#2864a5", "limmaDE (pipeline settings)" = "#d65f25")) +
    scale_fill_manual(values = c("hastyDE" = "#2864a5", "limmaDE (pipeline settings)" = "#d65f25")) +
    labs(title = titles[[metric]], x = "Cells per patch", y = "Proportion", colour = NULL,
         fill = NULL, subtitle = paste(n_reps, "independent patches per setting; 1,000 genes per patch"),
         caption = "Shading: ±1.96 Monte Carlo SE across patches. Independent cells; fixed patch membership.") +
    theme(legend.position = "bottom")
  if (metric != "power") p <- p + geom_hline(yintercept = 0.05, linetype = 2, colour = "grey35")
  save_plot(p, paste0("core_", metric))
}

z <- summary[summary$variant %in% c("baseline", "mean_variance_trend", "hypervariable") &
               summary$scenario == "Gaussian" & summary$coefficients == 2 &
               summary$de_fraction == 0.1 & summary$method != "ols_reference", ]
z$backend <- factor(labels[z$method], levels = unname(labels[names(labels) != "ols_reference"]))
p <- ggplot(z, aes(n, power, colour = backend)) + geom_line() + geom_point() +
  facet_wrap(~variant, nrow = 1) + scale_x_log10(breaks = sizes) +
  labs(title = "What do robust and trend add? Gaussian sensitivity analysis",
       x = "Cells per patch", y = "Power at nominal BH FDR 5%", colour = NULL,
       caption = "Inspect calibration alongside power; these scenarios are not interchangeable.") +
  theme(legend.position = "bottom")
save_plot(p, "gaussian_ablation", width = 13, height = 5)

saveRDS(list(summary = summary, paired = paired, numerical = numerical,
             timings = timings, primary = primary, grid = grid, n_reps = n_reps,
             n_genes = n_genes, seed = base_seed,
             elapsed_seconds = proc.time()[["elapsed"]] - start),
        file.path(out_dir, "study.rds"))
writeLines(c(capture.output(sessionInfo()),
             paste("BLAS:", extSoftVersion()[["BLAS"]]),
             paste("Source hashes:", paste(tools::md5sum(c("R/DE.R", "R/limmaDE.R")), collapse = ", "))),
           file.path(out_dir, "sessionInfo.txt"))
message("Finished. Results: ", normalizePath(out_dir))
