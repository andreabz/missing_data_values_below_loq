# Prespecified descriptive analysis for complete Gamma Monte Carlo artifacts.
# This script reads, validates, and summarizes outputs; it never runs simulations.

if (!requireNamespace("data.table", quietly = TRUE)) stop("data.table is required")
for (file in c("R/00_config.R", "R/01_generate_sample.R", "R/02_method_results.R",
               "R/03_methods_simple.R", "R/04_method_ros.R", "R/05_method_mle.R",
               "R/06_method_reverse_km.R", "R/07_inference.R", "R/08_single_replication.R",
               "R/09_evaluation.R", "R/12_primary_monte_carlo.R", "R/15_gamma_monte_carlo.R"))
  source(file)

gamma_mc_nonempty <- function(x) !is.na(x) & nzchar(trimws(as.character(x)))

gamma_mc_usable <- function(x) {
  finite <- is.finite(x$estimate)
  usable <- finite & x$estimand_status %in% c("success", "partial") &
    !x$estimate_status %in% c("failed", "non_converged") &
    !x$method_eval_status %in% c("failed", "non_converged")
  reverse <- !is.na(x$method) & x$method == "reverse_km"
  usable[reverse] <- finite[reverse] & x$estimand_status[reverse] == "success" &
      x$probability[reverse] > x$theoretical_censoring_probability[reverse] &
      !gamma_mc_nonempty(x$error_message[reverse])
  usable[is.na(usable)] <- FALSE
  usable
}

gamma_mc_q <- function(x, probs = c(.025, .25, .75, .975)) {
  if (length(x)) unname(stats::quantile(x, probs, names = FALSE, type = 7)) else
    rep(NA_real_, length(probs))
}

gamma_mc_metric_summary <- function(x, benchmark = c("sample_truth", "population")) {
  benchmark <- match.arg(benchmark)
  reference_col <- if (benchmark == "sample_truth") "sample_truth" else "population_target"
  error_col <- if (benchmark == "sample_truth") "error_vs_sample_truth" else "error_vs_population"
  eligible <- if ("eligible_for_accuracy" %in% names(x))
    x$eligible_for_accuracy else gamma_mc_usable(x)
  reference <- x[[reference_col]]
  error <- x[[error_col]]
  valid <- eligible & is.finite(reference) & is.finite(error)
  used_error <- error[valid]
  relative_ok <- valid & reference > 0
  relative <- error[relative_ok] / reference[relative_ok]
  error_q <- gamma_mc_q(used_error)
  relative_q <- gamma_mc_q(relative)
  data.table::data.table(
    n_metric = length(used_error),
    error_mean = if (length(used_error)) mean(used_error) else NA_real_,
    error_median = if (length(used_error)) stats::median(used_error) else NA_real_,
    error_sd = if (length(used_error) > 1L) stats::sd(used_error) else NA_real_,
    rmse = if (length(used_error)) sqrt(mean(used_error^2)) else NA_real_,
    error_q025 = error_q[[1L]], error_q25 = error_q[[2L]],
    error_q75 = error_q[[3L]], error_q975 = error_q[[4L]],
    n_relative = length(relative),
    n_relative_not_calculable = sum(eligible &
      (!is.finite(reference) | reference <= 0 | !is.finite(error))),
    relative_mean = if (length(relative)) mean(relative) else NA_real_,
    relative_median = if (length(relative)) stats::median(relative) else NA_real_,
    relative_q025 = relative_q[[1L]], relative_q25 = relative_q[[2L]],
    relative_q75 = relative_q[[3L]], relative_q975 = relative_q[[4L]]
  )
}

gamma_mc_availability_summary <- function(x) {
  finite <- is.finite(x$estimate)
  usable <- if ("eligible_for_accuracy" %in% names(x))
    x$eligible_for_accuracy else gamma_mc_usable(x)
  status <- x$estimand_status
  computational_failure <- status == "computational_failure" |
    x$estimate_status %in% c("failed", "non_converged") |
    x$method_eval_status %in% c("failed", "non_converged") |
    gamma_mc_nonempty(x$error_message)
  data.table::data.table(
    n_expected = nrow(x), n_finite = sum(finite), n_usable = sum(usable),
    n_metric = sum(usable & is.finite(x$sample_truth) & is.finite(x$error_vs_sample_truth)),
    n_relative = gamma_mc_metric_summary(x, "sample_truth")$n_relative,
    n_not_available = nrow(x) - sum(usable), n_nonfinite = sum(!finite),
    n_finite_excluded = sum(finite & !usable),
    n_computational_failure = sum(computational_failure),
    n_theoretically_nonidentifiable = sum(status == "theoretically_non_identifiable"),
    n_structurally_nonidentifiable = sum(status == "non_identifiable"),
    n_not_estimable = sum(status == "not_estimable_in_sample"),
    n_not_returned = sum(status == "not_returned"),
    n_warnings = sum(gamma_mc_nonempty(x$warnings)),
    availability_percent = if (nrow(x)) 100 * sum(usable) / nrow(x) else NA_real_
  )
}

gamma_mc_same_error <- function(estimate, reference, stored, eligible = rep(TRUE, length(estimate))) {
  expected <- estimate - reference
  valid <- eligible & is.finite(estimate) & is.finite(reference)
  all(ifelse(valid, is.finite(stored) & abs(stored - expected) <= 1e-12, is.na(stored)))
}

gamma_mc_validate_analysis_input <- function(results_dir) {
  if (!dir.exists(results_dir)) stop("Gamma results directory not found: ", results_dir)
  manifest_path <- file.path(results_dir, "run_manifest.rds")
  result_path <- file.path(results_dir, "results.rds")
  if (!file.exists(manifest_path) || !file.exists(result_path))
    stop("Gamma manifest or results.rds is missing")
  manifest <- readRDS(manifest_path)
  n_replicates <- as.integer(manifest$signature$n_replicates)
  run_type <- manifest$run_type
  if (is.na(n_replicates) || n_replicates < 1L ||
      !run_type %in% c("pilot", "definitive") ||
      !identical(manifest$signature$run_type, run_type) ||
      (run_type == "pilot" && n_replicates != 20L) ||
      (run_type == "definitive" && n_replicates != 2000L))
    stop("Only a 20-replicate pilot or a complete 2,000-replicate definitive run can be analyzed")
  if (!isTRUE(manifest$complete) ||
      sum(manifest$completed_by_scenario) != 6L * n_replicates ||
      any(manifest$completed_by_scenario != n_replicates))
    stop("Manifest does not describe a complete run with equal scenario coverage")
  if (!identical(as.integer(manifest$seed), 20261208L) ||
      !identical(as.integer(manifest$signature$seed), 20261208L) ||
      !identical(as.integer(manifest$total_completed_replicates), 6L * n_replicates) ||
      !identical(manifest$inference, FALSE))
    stop("Manifest seed or total replicate count differs from the Gamma design")
  validate_gamma_mc_config(manifest$signature$config)
  scenarios <- gamma_mc_scenarios(manifest$signature$config)
  expected_files <- c(paste0(scenarios$scenario_id, ".rds"), "results.rds", "run_manifest.rds")
  present_files <- list.files(results_dir, pattern = "\\.rds$", full.names = FALSE)
  if (!setequal(present_files, expected_files))
    stop("Gamma run must contain exactly six checkpoints, results.rds, and run_manifest.rds")
  if (file.exists(file.path(results_dir, "partial_results.rds")))
    stop("A complete analysis cannot include partial_results.rds")

  source_names <- names(manifest$source_md5)
  if (!length(source_names) || !identical(manifest$source_md5, manifest$signature$source_md5) ||
      !all(file.exists(source_names))) stop("Manifest source fingerprints are incomplete")
  current_hashes <- tools::md5sum(source_names)
  mismatches <- source_names[unname(current_hashes) != unname(manifest$source_md5)]
  known_maintenance <- setequal(mismatches,
      c("R/06_method_reverse_km.R", "R/15_gamma_monte_carlo.R")) &&
    identical(unname(manifest$source_md5[["R/06_method_reverse_km.R"]]),
      "36a232df795b2af36ed2f9a0d5549903") &&
    identical(unname(manifest$source_md5[["R/15_gamma_monte_carlo.R"]]),
      "88732aa24c68b102e8cd7e110cbe5192") &&
    identical(unname(current_hashes[["R/06_method_reverse_km.R"]]), "af73372f2120e72f04d821851afbc526") &&
    identical(unname(current_hashes[["R/15_gamma_monte_carlo.R"]]), "bc39b918bfaf918f1e3d34b576a24db8")
  if (!identical(unname(current_hashes), unname(manifest$source_md5)) && !known_maintenance)
    stop("Simulation source hashes differ from the run manifest")

  results <- data.table::as.data.table(readRDS(result_path))
  expected_estimands <- data.table::rbindlist(lapply(gamma_mc_methods, function(method)
    data.table::data.table(method = method, estimand = if (method == "reverse_km")
      c("mean", "q0.025", "q0.1", "q0.5", "q0.9", "q0.975") else
        c("mean", "median", "sd", "cv"))))
  key_cols <- c("scenario_id", "replicate_id", "method", "estimand")
  expected_rows <- 6L * n_replicates * nrow(expected_estimands)
  if (nrow(results) != expected_rows || anyDuplicated(results, by = key_cols))
    stop("Aggregated Gamma results have an incorrect row count or duplicate keys")
  observed_key <- unique(results[, ..key_cols])
  expected_key <- data.table::rbindlist(lapply(scenarios$scenario_id, function(id)
    data.table::rbindlist(lapply(seq_len(n_replicates), function(rep_id)
      cbind(data.table::data.table(scenario_id = id, replicate_id = rep_id), expected_estimands)),
      use.names = TRUE)))
  data.table::setkeyv(observed_key, key_cols); data.table::setkeyv(expected_key, key_cols)
  if (nrow(data.table::fsetdiff(expected_key, observed_key)) ||
      nrow(data.table::fsetdiff(observed_key, expected_key)))
    stop("Gamma results do not cover the expected scenario/replicate/method/estimand keys")
  if (any(results$inference_enabled) || any(!is.na(results$interval_lower)) ||
      any(!is.na(results$interval_upper)) || any(!is.na(results$ucl95)))
    stop("Gamma analysis requires inference, intervals, and UCL fields to remain disabled")
  benchmark_pairs <- results[method != "reverse_km", .(
    sample_n = data.table::uniqueN(sample_truth),
    population_n = data.table::uniqueN(population_target)),
    by = .(scenario_id, replicate_id, estimand)]
  if (any(benchmark_pairs$sample_n != 1L | benchmark_pairs$population_n != 1L))
    stop("Moment-method benchmark records are not paired consistently")

  for (i in seq_len(nrow(scenarios))) {
    id <- scenarios$scenario_id[[i]]
    checkpoint_path <- file.path(results_dir, paste0(id, ".rds"))
    checkpoint <- readRDS(checkpoint_path)
    cp <- data.table::as.data.table(checkpoint$results)
    scenario_rows <- results[scenario_id == id]
    if (!identical(checkpoint$scenario_id, id) ||
        !identical(checkpoint$signature, manifest$signature) ||
        nrow(cp) != n_replicates * nrow(expected_estimands) ||
        !identical(sort(unique(as.integer(cp$replicate_id))), seq_len(n_replicates)) ||
        anyDuplicated(cp, by = key_cols[-1L]))
      stop("Checkpoint signature, coverage, or keys are invalid for ", id)
    cp_sorted <- data.table::copy(cp); data.table::setorderv(cp_sorted, key_cols)
    result_sorted <- data.table::copy(scenario_rows); data.table::setorderv(result_sorted, key_cols)
    if (!isTRUE(all.equal(as.data.frame(cp_sorted), as.data.frame(result_sorted),
        check.attributes = FALSE, tolerance = 0)))
      stop("Checkpoint and aggregate records differ for ", id)
  }
  if (!all(results$estimand_status %in% c("success", "partial", "failed", "non_converged",
      "not_applicable", "not_returned", "non_identifiable", "theoretically_non_identifiable",
      "not_estimable_in_sample", "computational_failure")))
    stop("Unexpected estimand status in Gamma results")
  reverse <- results[method == "reverse_km" & estimand != "mean"]
  if (any(reverse[probability <= theoretical_censoring_probability,
      estimand_status != "theoretically_non_identifiable"]) ||
      any(reverse[probability > theoretical_censoring_probability &
          probability <= observed_censoring_proportion,
        estimand_status != "not_estimable_in_sample"]) ||
      any(reverse[estimand_status == "computational_failure",
        is.na(error_message) | !nzchar(error_message)]) ||
      any(reverse[estimand_status == "not_returned", gamma_mc_nonempty(error_message)]) ||
      any(reverse[estimand_status == "success", !is.finite(estimate)]) ||
      any(reverse[estimand_status != "success",
        is.finite(error_vs_sample_truth) | is.finite(error_vs_population)]))
    stop("Reverse-KM identifiability, availability, error, or metric states are inconsistent")

  sample_error_ok <- gamma_mc_same_error(results$estimate, results$sample_truth,
    results$error_vs_sample_truth, results$method != "reverse_km" |
      results$estimand_status == "success")
  population_error_ok <- gamma_mc_same_error(results$estimate, results$population_target,
    results$error_vs_population, results$method != "reverse_km" |
      results$estimand_status == "success")
  if (!sample_error_ok || !population_error_ok)
    stop("Stored Gamma errors do not match their designated benchmarks")

  checkpoint_paths <- file.path(results_dir, expected_files)
  list(manifest = manifest, results = results, scenarios = scenarios,
    input_paths = checkpoint_paths, source_hash_exception = known_maintenance)
}

gamma_mc_format_cell <- function(value, digits = 5L) {
  if (length(value) == 0L || is.na(value)) return("—")
  if (is.numeric(value)) {
    if (!is.finite(value)) return("—")
    if (value == floor(value)) return(format(value, scientific = FALSE, trim = TRUE))
    return(formatC(value, digits = digits, format = "f"))
  }
  as.character(value)
}

gamma_mc_markdown_table <- function(x, columns, labels = columns, digits = 5L) {
  header <- paste0("| ", paste(labels, collapse = " | "), " |")
  rule <- paste0("|", paste(rep("---", length(labels)), collapse = "|"), "|")
  rows <- if (!nrow(x)) character() else vapply(seq_len(nrow(x)), function(i)
    paste0("| ", paste(vapply(columns, function(column)
      gamma_mc_format_cell(x[[column]][[i]], digits), character(1)), collapse = " | "), " |"),
    character(1))
  c(header, rule, rows)
}

gamma_mc_figure_limits <- function(values) {
  values <- values[is.finite(values)]
  if (!length(values)) return(c(-1, 1))
  extent <- max(abs(values))
  if (extent == 0) extent <- 1
  c(-1.05 * extent, 1.05 * extent)
}

gamma_mc_write_moment_figure <- function(results, scenarios, benchmark, scenario_id,
                                         output_dir, y_limits) {
  error_col <- if (benchmark == "sample_truth") "error_vs_sample_truth" else "error_vs_population"
  methods <- gamma_mc_methods[gamma_mc_methods != "reverse_km"]
  estimands <- c("mean", "median", "sd", "cv")
  target_scenario_id <- scenario_id
  scenario <- scenarios[get("scenario_id") == target_scenario_id]
  path <- file.path(output_dir, paste0("moment_errors_", benchmark, "_", scenario_id, ".png"))
  grDevices::png(path, width = 2200, height = 1600, res = 220)
  oldpar <- graphics::par(mfrow = c(2, 2), mar = c(7.5, 4.2, 3.5, 1), oma = c(1, 0, 2, 0))
  for (estimand in estimands) {
    target_estimand <- estimand
    d <- results[get("scenario_id") == target_scenario_id & method %in% methods &
      get("estimand") == target_estimand & eligible_for_accuracy & is.finite(get(error_col))]
    counts <- d[, .N, by = method]
    labels <- paste0(methods, "\nn=", ifelse(methods %in% counts$method,
      counts$N[match(methods, counts$method)], 0L))
    if (nrow(d)) {
      graphics::boxplot(d[[error_col]] ~ factor(d$method, levels = methods),
        names = labels, col = grDevices::hcl.colors(length(methods), "Dark 3"),
        outline = TRUE, pars = list(outpch = 16, outcex = .35,
          outcol = grDevices::adjustcolor("black", alpha.f = .4)),
        ylim = y_limits[[estimand]], las = 2, cex.axis = .62,
        main = estimand, xlab = "Method", ylab = "Signed error")
      graphics::abline(h = 0, lty = 2, col = "grey35")
    } else {
      graphics::plot.new(); graphics::plot.window(xlim = c(0, 1), ylim = y_limits[[estimand]])
      graphics::title(main = estimand); graphics::text(.5, .5, "No usable estimates")
    }
  }
  graphics::mtext(paste0("Gamma ", scenario_id, " | ", benchmark,
    " | p(censor) = ", format(scenario$theoretical_censoring_probability[[1L]], digits = 4)),
    outer = TRUE, cex = 1.05)
  graphics::mtext("Signed error = estimate − reference; full range and boxplot outliers shown.",
    side = 1, outer = TRUE, line = .25, cex = .78)
  graphics::par(oldpar); grDevices::dev.off()
  path
}

gamma_mc_write_reverse_figure <- function(results, scenarios, output_dir, y_limits) {
  quantiles <- c("q0.5", "q0.9", "q0.975")
  benchmarks <- c("sample_truth", "population")
  scenario_order <- scenarios$scenario_id
  scenario_labels <- paste0("n", scenarios$sample_size, "\np=",
    formatC(100 * scenarios$theoretical_censoring_probability, digits = 1, format = "f"), "%")
  path <- file.path(output_dir, "reverse_km_quantile_errors.png")
  grDevices::png(path, width = 2400, height = 1500, res = 220)
  oldpar <- graphics::par(mfrow = c(2, 3), mar = c(7, 4, 3.5, 1), oma = c(0, 0, 2, 0))
  for (benchmark in benchmarks) for (estimand in quantiles) {
    target_estimand <- estimand
    error_col <- if (benchmark == "sample_truth") "error_vs_sample_truth" else "error_vs_population"
    d <- results[method == "reverse_km" & get("estimand") == target_estimand &
      eligible_for_accuracy & is.finite(get(error_col))]
    counts <- d[, .N, by = scenario_id]
    labels <- paste0(scenario_labels, "\nn=", ifelse(scenario_order %in% counts$scenario_id,
      counts$N[match(scenario_order, counts$scenario_id)], 0L))
    if (nrow(d)) {
      graphics::boxplot(d[[error_col]] ~ factor(d$scenario_id, levels = scenario_order),
        names = labels, outline = TRUE, pars = list(outpch = 16, outcex = .4,
          outcol = grDevices::adjustcolor("black", alpha.f = .4)),
        ylim = y_limits[[paste(benchmark, estimand, sep = "_")]],
        las = 2, cex.axis = .75, main = paste(estimand, benchmark, sep = " | "),
        xlab = "", ylab = "Signed error")
      graphics::abline(h = 0, lty = 2, col = "grey35")
    } else {
      graphics::plot.new(); graphics::plot.window(xlim = c(0, 1),
        ylim = y_limits[[paste(benchmark, estimand, sep = "_")]])
      graphics::title(main = paste(estimand, benchmark, sep = " | "))
      graphics::text(.5, .5, "No usable estimates")
    }
  }
  graphics::mtext("Reverse Kaplan–Meier: only theoretically identifiable, usable quantiles",
    outer = TRUE, cex = 1.05)
  graphics::par(oldpar); grDevices::dev.off()
  path
}

analyze_gamma_monte_carlo <- function(
  results_dir = "results/pilot_gamma_monte_carlo_seed_20261208",
  output_dir = NULL
) {
  input <- gamma_mc_validate_analysis_input(results_dir)
  manifest <- input$manifest
  results <- data.table::copy(input$results)
  scenarios <- input$scenarios
  n_replicates <- as.integer(manifest$signature$n_replicates)
  run_type <- manifest$run_type
  run_label <- paste0(run_type, "_seed_", manifest$seed)
  if (is.null(output_dir)) output_dir <- file.path("reports",
    paste0("gamma_monte_carlo_analysis_", run_label))
  results_normal <- normalizePath(results_dir, winslash = "/", mustWork = TRUE)
  output_normal <- normalizePath(output_dir, winslash = "/", mustWork = FALSE)
  if (startsWith(output_normal, paste0(results_normal, "/")) ||
      startsWith(output_normal, paste0(normalizePath("results", winslash = "/", mustWork = TRUE), "/")))
    stop("Analysis output must be separate from every simulation results directory")

  if (dir.exists(output_dir)) {
    existing <- list.files(output_dir, full.names = FALSE)
    expected_prefixes <- c("analysis_report.md", "moment_errors_sample_truth_",
      "moment_errors_population_", "reverse_km_quantile_errors.png")
    unexpected <- existing[!vapply(existing, function(name)
      any(startsWith(name, expected_prefixes)), logical(1))]
    if (length(unexpected)) stop("Analysis output directory contains unrelated files: ",
      paste(unexpected, collapse = ", "))
  } else if (!dir.create(output_dir, recursive = TRUE)) {
    stop("Could not create analysis output directory: ", output_dir)
  }
  input_hashes_before <- tools::md5sum(input$input_paths)

  results[, eligible_for_accuracy := gamma_mc_usable(results)]
  group_cols <- c("scenario_id", "sample_size", "loq_name", "loq", "method", "estimand")
  availability <- results[, gamma_mc_availability_summary(.SD), by = group_cols]
  sample_metrics <- results[, gamma_mc_metric_summary(.SD, "sample_truth"), by = group_cols]
  sample_metrics[, benchmark := "sample_truth"]
  population_metrics <- results[, gamma_mc_metric_summary(.SD, "population"), by = group_cols]
  population_metrics[, benchmark := "population"]
  accuracy_sample <- sample_metrics[method != "reverse_km" |
    estimand %in% c("q0.5", "q0.9", "q0.975")]
  accuracy_population <- population_metrics[method != "reverse_km" |
    estimand %in% c("q0.5", "q0.9", "q0.975")]
  censor_source <- unique(results[, .(scenario_id, sample_size, loq_name, loq,
    theoretical_censoring_probability, replicate_id, n_censored,
    observed_censoring_proportion)])
  censor_summary <- censor_source[, .(
    n_expected = .N, mean_observed = mean(observed_censoring_proportion),
    sd_observed = stats::sd(observed_censoring_proportion),
    minimum = min(observed_censoring_proportion), maximum = max(observed_censoring_proportion)
  ), by = .(scenario_id, sample_size, loq_name, loq, theoretical_censoring_probability)]
  scenario_rank <- stats::setNames(seq_along(scenarios$scenario_id), scenarios$scenario_id)
  censor_summary[, scenario_order := unname(scenario_rank[scenario_id])]
  availability[, scenario_order := unname(scenario_rank[scenario_id])]
  accuracy_sample[, scenario_order := unname(scenario_rank[scenario_id])]
  accuracy_population[, scenario_order := unname(scenario_rank[scenario_id])]
  data.table::setorderv(censor_summary, "scenario_order")
  data.table::setorderv(availability, c("scenario_order", "method", "estimand"))
  data.table::setorderv(accuracy_sample, c("scenario_order", "method", "estimand"))
  data.table::setorderv(accuracy_population, c("scenario_order", "method", "estimand"))
  censor_summary[, scenario_order := NULL]
  availability[, scenario_order := NULL]
  accuracy_sample[, scenario_order := NULL]
  accuracy_population[, scenario_order := NULL]

  figure_paths <- character()
  moment_methods <- gamma_mc_methods[gamma_mc_methods != "reverse_km"]
  for (benchmark in c("sample_truth", "population")) {
    error_col <- if (benchmark == "sample_truth") "error_vs_sample_truth" else "error_vs_population"
    limits <- stats::setNames(lapply(c("mean", "median", "sd", "cv"), function(estimand) {
      target_estimand <- estimand
      d <- results[method %in% moment_methods & get("estimand") == target_estimand & eligible_for_accuracy]
      gamma_mc_figure_limits(d[[error_col]])
    }), c("mean", "median", "sd", "cv"))
    for (scenario_id in scenarios$scenario_id)
      figure_paths <- c(figure_paths, gamma_mc_write_moment_figure(results,
        scenarios, benchmark, scenario_id, output_dir, limits))
  }
  reverse_limits <- list()
  for (benchmark in c("sample_truth", "population")) {
    error_col <- if (benchmark == "sample_truth") "error_vs_sample_truth" else "error_vs_population"
    for (estimand in c("q0.5", "q0.9", "q0.975")) {
      target_estimand <- estimand
      d <- results[method == "reverse_km" & get("estimand") == target_estimand & eligible_for_accuracy]
      reverse_limits[[paste(benchmark, estimand, sep = "_")]] <- gamma_mc_figure_limits(d[[error_col]])
    }
  }
  figure_paths <- c(figure_paths,
    gamma_mc_write_reverse_figure(results, scenarios, output_dir, reverse_limits))

  report <- c(
    "# Gamma Monte Carlo comparative analysis", "",
    paste0("Run type: `", run_type, "`; master seed: `", manifest$seed,
      "`; expected replicates per scenario: `", n_replicates, "`."), "",
    if (run_type == "pilot")
      "**Pilot analysis only.** Twenty replicates per scenario support end-to-end verification and descriptive summaries; they do not support conclusive method comparisons, rankings, or general claims." else
      "Definitive run summaries are descriptive and scenario-specific; no inferential comparisons or universal method ranking are made.", "",
    "## Provenance and inputs", "",
    paste0("Manifest Git commit: `", manifest$git_commit, "`; analysis-time Git commit: `",
      tryCatch(system2("git", c("rev-parse", "HEAD"), stdout = TRUE, stderr = FALSE)[[1L]],
        error = function(e) "unavailable"), "`."),
    paste0("Manifest MD5: `", unname(tools::md5sum(file.path(results_dir, "run_manifest.rds"))), "`; results MD5: `",
      unname(tools::md5sum(file.path(results_dir, "results.rds"))), "`."),
    paste0("Analysis script MD5: `", unname(tools::md5sum("R/17_analyze_gamma_monte_carlo.R")),
      "`; protocol MD5: `", unname(tools::md5sum("protocol/gamma_monte_carlo_protocol.md")), "`."),
    paste0("Simulation-source fingerprint exception for historical pilot: `",
      input$source_hash_exception, "`. All other source hashes match the manifest exactly."), "",
    "## Prespecified definitions", "",
    "Signed error is `estimate − reference`. The sample-truth benchmark is paired within replicate and is not population bias. Population bias is the mean signed error relative to the theoretical Gamma target. RMSE is `sqrt(mean(error^2))`; population RMSE includes sampling variability and estimator error. Relative errors are secondary, use the named reference as denominator, require finite estimates/errors and a finite positive reference, and have no epsilon cutoff, winsorization, or truncation. No relative RMSE is reported.", "",
    "A usable estimate is finite. For the first six methods, row status may be `success` or `partial` if the method is not failed/non-converged. Reverse-KM accuracy additionally requires a theoretically identifiable quantile with row status `success` and no quantile-specific error. Warnings are counted and do not alone exclude a valid estimate. Every metric reports its effective denominator.", "",
    "## Design and empirical censoring", "",
    if (identical(manifest$signature$config$design_id, "gamma_quantile_loq_v2"))
      "LOQs are the Gamma generating distribution's q0.10 and q0.40. Their absolute values therefore differ from Part 1; cross-phase differences reflect both the generating distribution and the thresholds." else
      "This historical run uses fixed absolute LOQs inherited from the lognormal phase. It is a preliminary design and is not directly comparable with current Gamma-quantile runs.", "",
    gamma_mc_markdown_table(censor_summary, c("scenario_id", "sample_size", "loq_name", "loq",
      "theoretical_censoring_probability", "n_expected", "mean_observed", "sd_observed", "minimum", "maximum"),
      c("Scenario", "n", "LOQ", "LOQ value", "Gamma p", "Replicates", "Mean empirical p", "SD", "Min", "Max")), "",
    "## Availability and status counts", "",
    "Counts are by scenario × method × estimand. `n_metric` and `n_relative` are the effective denominators for the sample-truth benchmark; the accuracy tables report their own `n_metric` and `n_relative` for each benchmark. Availability is `n_usable / n_expected`. Status diagnostics can overlap when a computation error occurs on a theoretically non-identifiable estimand.", "",
    gamma_mc_markdown_table(availability, c("scenario_id", "method", "estimand", "n_expected", "n_finite",
      "n_usable", "n_not_available", "n_nonfinite", "n_finite_excluded", "n_computational_failure",
      "n_theoretically_nonidentifiable", "n_structurally_nonidentifiable", "n_not_estimable",
      "n_not_returned", "n_warnings", "availability_percent"),
      c("Scenario", "Method", "Estimand", "Expected", "Finite", "Usable", "Unavailable", "Non-finite",
        "Finite excluded", "Computational failures", "Theoretical non-ID", "Structural non-ID",
        "Not estimable", "Not returned", "Warnings", "Available (%)")), "",
    "## Error summaries versus sample_truth", "",
    gamma_mc_markdown_table(accuracy_sample, c("scenario_id", "method", "estimand", "n_metric", "error_mean",
      "error_median", "rmse", "error_sd", "error_q025", "error_q25", "error_q75", "error_q975",
      "n_relative", "n_relative_not_calculable", "relative_mean", "relative_median",
      "relative_q025", "relative_q25", "relative_q75", "relative_q975"),
      c("Scenario", "Method", "Estimand", "N metric", "Mean signed error", "Median signed error",
        "RMSE", "SD error", "Q2.5%", "Q25%", "Q75%", "Q97.5%", "N relative", "Relative excluded",
        "Mean relative", "Median relative", "Rel Q2.5%", "Rel Q25%", "Rel Q75%", "Rel Q97.5%")), "",
    "## Error summaries versus population_target", "",
    gamma_mc_markdown_table(accuracy_population, c("scenario_id", "method", "estimand", "n_metric", "error_mean",
      "error_median", "rmse", "error_sd", "error_q025", "error_q25", "error_q75", "error_q975",
      "n_relative", "n_relative_not_calculable", "relative_mean", "relative_median",
      "relative_q025", "relative_q25", "relative_q75", "relative_q975"),
      c("Scenario", "Method", "Estimand", "N metric", "Bias", "Median signed error",
        "RMSE", "SD error", "Q2.5%", "Q25%", "Q75%", "Q97.5%", "N relative", "Relative excluded",
        "Relative bias", "Median relative", "Rel Q2.5%", "Rel Q25%", "Rel Q75%", "Rel Q97.5%")), "",
    "## Reverse Kaplan–Meier", "",
    "The mean is structurally non-identifiable. q0.025 and q0.10 are theoretically non-identifiable at both LOQs (`p ≤ F_Gamma(LOQ)`), so no accuracy metrics are assigned even when a finite numeric value is present. q0.50, q0.90, and q0.975 are theoretically identifiable; accuracy is conditional on replicate-level estimability and finite package output, with effective counts shown above and below.", "",
    "## Figures", ""
  )
  for (path in figure_paths) {
    name <- basename(path)
    report <- c(report, paste0("![", name, "](", name, ")"), "")
  }
  report <- c(report, "## Interpretation and limitations", "",
    "The censored MLE remains a lognormal fit under Gamma generation, and log-ROS retains its log-scale assumptions. Results describe this specified Gamma design only; they do not establish general robustness or a universal ranking. Reverse-KM accuracy is conditional on identifiable, usable quantiles and must be read with availability. Inference, confidence intervals, UCLs, bootstrap, and coverage were not performed.", "",
    "The pilot has 20 replicates per scenario and is not conclusive comparative evidence. Latent observations are not retained, so `sample_truth` cannot be independently regenerated from the result RDS alone. The analysis does not modify input RDS files.", "")
  report_path <- file.path(output_dir, "analysis_report.md")
  writeLines(report, report_path, useBytes = TRUE)
  input_hashes_after <- tools::md5sum(input$input_paths)
  if (!identical(input_hashes_before, input_hashes_after))
    stop("Input Gamma RDS hashes changed during analysis")
  cat("Gamma analysis report written to ", report_path, "\n", sep = "")
  invisible(list(report = report_path, figures = figure_paths,
    availability = availability, sample_metrics = accuracy_sample,
    population_metrics = accuracy_population, censor_summary = censor_summary,
    n_replicates = n_replicates, run_type = run_type))
}

if (sys.nframe() == 0L) {
  args <- commandArgs(trailingOnly = TRUE)
  if (length(args) == 0L) {
    analyze_gamma_monte_carlo()
  } else if (length(args) %in% c(2L, 4L)) {
    option_names <- args[seq(1L, length(args), by = 2L)]
    option_values <- args[seq(2L, length(args), by = 2L)]
    options <- stats::setNames(as.list(option_values), option_names)
    if (any(!names(options) %in% c("--results-dir", "--output-dir")) ||
        anyDuplicated(names(options)) || any(!nzchar(unlist(options))))
      stop("Usage: Rscript R/17_analyze_gamma_monte_carlo.R [--results-dir DIR] [--output-dir DIR]")
    results_dir <- if ("--results-dir" %in% names(options)) options[["--results-dir"]] else
      "results/pilot_gamma_monte_carlo_seed_20261208"
    output_dir <- if ("--output-dir" %in% names(options)) options[["--output-dir"]] else NULL
    analyze_gamma_monte_carlo(
      results_dir = results_dir, output_dir = output_dir)
  } else {
    stop("Usage: Rscript R/17_analyze_gamma_monte_carlo.R [--results-dir DIR] [--output-dir DIR]")
  }
}
