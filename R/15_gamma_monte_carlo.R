# Gamma-generating Monte Carlo with the Part 1 method implementations.
# This module is separate from the lognormal runner; inference is disabled.

gamma_mc_methods <- c("complete_case", "substitute_zero", "substitute_loq_half",
  "substitute_loq", "ros_log", "mle_lognormal", "reverse_km")

gamma_mc_shape <- 1 / (exp(1) - 1)
gamma_mc_scale <- sqrt(exp(1)) * (exp(1) - 1)
gamma_mc_loq_values <- c(
  LOQ_from_LN_q10 = stats::qlnorm(0.10, meanlog = 0, sdlog = 1),
  LOQ_from_LN_q40 = stats::qlnorm(0.40, meanlog = 0, sdlog = 1)
)
gamma_mc_censoring_probabilities <- stats::pgamma(
  gamma_mc_loq_values, shape = gamma_mc_shape, scale = gamma_mc_scale
)
gamma_mc_population_parameters <- list(
  mean = gamma_mc_shape * gamma_mc_scale,
  median = stats::qgamma(0.5, shape = gamma_mc_shape, scale = gamma_mc_scale),
  sd = sqrt(gamma_mc_shape * gamma_mc_scale^2),
  cv = 1 / sqrt(gamma_mc_shape)
)

gamma_mc_config <- list(
  distribution = "gamma",
  shape = gamma_mc_shape,
  scale = gamma_mc_scale,
  sample_sizes = c(30L, 100L, 500L),
  loq_values = gamma_mc_loq_values,
  theoretical_censoring_probabilities = gamma_mc_censoring_probabilities,
  n_monte_carlo = 2000L,
  population_parameters = gamma_mc_population_parameters
)

gamma_mc_source_files <- c("R/00_config.R", "R/01_generate_sample.R",
  "R/02_method_results.R", "R/03_methods_simple.R", "R/04_method_ros.R",
  "R/05_method_mle.R", "R/06_method_reverse_km.R", "R/07_inference.R",
  "R/08_single_replication.R", "R/09_evaluation.R", "R/12_primary_monte_carlo.R",
  "R/15_gamma_monte_carlo.R", "simulations/run_gamma_monte_carlo.R")

validate_gamma_mc_config <- function(config) {
  required <- c("distribution", "shape", "scale", "sample_sizes", "loq_values",
    "theoretical_censoring_probabilities", "n_monte_carlo", "population_parameters")
  if (!is.list(config) || !all(required %in% names(config)) ||
      !identical(config$distribution, "gamma"))
    stop("config must be a Gamma simulation configuration")
  if (length(config$shape) != 1L || !is.finite(config$shape) || config$shape <= 0 ||
      length(config$scale) != 1L || !is.finite(config$scale) || config$scale <= 0)
    stop("Gamma shape and scale must be finite positive scalars")
  if (!identical(as.integer(config$sample_sizes), c(30L, 100L, 500L)))
    stop("Gamma sample sizes must be 30, 100, and 500")
  if (!identical(names(config$loq_values), c("LOQ_from_LN_q10", "LOQ_from_LN_q40")) ||
      !is.numeric(config$loq_values) || any(!is.finite(config$loq_values)) ||
      any(config$loq_values <= 0))
    stop("Gamma LOQs must retain the two fixed Part 1 lognormal thresholds")
  expected_loqs <- c(LOQ_from_LN_q10 = stats::qlnorm(0.10, 0, 1),
    LOQ_from_LN_q40 = stats::qlnorm(0.40, 0, 1))
  if (max(abs(config$loq_values - expected_loqs)) > 1e-14)
    stop("Gamma LOQs differ from the fixed Part 1 absolute thresholds")
  expected_p <- stats::pgamma(config$loq_values, shape = config$shape, scale = config$scale)
  if (!identical(names(config$theoretical_censoring_probabilities), names(config$loq_values)) ||
      max(abs(config$theoretical_censoring_probabilities - expected_p)) > 1e-14)
    stop("Gamma censoring probabilities must be pgamma at the fixed absolute LOQs")
  if (length(config$n_monte_carlo) != 1L || !is.finite(config$n_monte_carlo) ||
      config$n_monte_carlo != 2000L)
    stop("The definitive Gamma design is fixed at 2,000 replicates per scenario")
  invisible(TRUE)
}

generate_gamma_left_censored_sample <- function(n, loq, shape = gamma_mc_shape,
                                                scale = gamma_mc_scale) {
  stopifnot(length(n) == 1L, is.finite(n), n >= 1, n == as.integer(n),
    length(loq) == 1L, is.finite(loq), loq > 0,
    length(shape) == 1L, is.finite(shape), shape > 0,
    length(scale) == 1L, is.finite(scale), scale > 0)
  n <- as.integer(n)
  # Explicit shape-scale parameterization; do not replace scale with rate.
  truth <- stats::rgamma(n, shape = shape, scale = scale)
  censored <- truth < loq
  observed <- data.table::data.table(id = seq_len(n),
    value = ifelse(censored, loq, truth), censored = censored, loq = loq)
  list(observed = observed, truth = truth, metadata = list(n = n, loq = loq,
    theoretical_censoring_probability = stats::pgamma(loq, shape = shape, scale = scale),
    n_censored = sum(censored), observed_censoring_proportion = mean(censored)))
}

gamma_mc_scenarios <- function(config = gamma_mc_config) {
  validate_gamma_mc_config(config)
  grid <- expand.grid(sample_size = config$sample_sizes,
    loq_name = names(config$loq_values), KEEP.OUT.ATTRS = FALSE,
    stringsAsFactors = FALSE)
  data.table::as.data.table(grid)[, `:=`(
    scenario_index = seq_len(.N),
    scenario_id = paste0("n", sample_size, "_", loq_name),
    loq = unname(config$loq_values[loq_name]),
    theoretical_censoring_probability = unname(config$theoretical_censoring_probabilities[loq_name]))]
}

gamma_mc_signature <- function(config, n_replicates, seed, methods, run_type) {
  absent <- gamma_mc_source_files[!file.exists(gamma_mc_source_files)]
  if (length(absent)) stop("Cannot fingerprint missing Gamma sources: ", paste(absent, collapse = ", "))
  list(config = config, n_replicates = as.integer(n_replicates), seed = as.integer(seed),
    run_type = run_type, inference = FALSE,
    seed_scheme = "set.seed((master_seed + scenario_index*1000003 + replicate_id) mod (.Machine$integer.max - 1) + 1)",
    methods = methods, package_versions = primary_mc_package_versions(),
    R_version = R.version.string, RNGkind = RNGkind(), source_md5 = tools::md5sum(gamma_mc_source_files))
}

gamma_mc_safe_error <- function(estimate, target) {
  if (length(estimate) != 1L || length(target) != 1L ||
      !is.finite(estimate) || !is.finite(target)) return(NA_real_)
  estimate - target
}

gamma_mc_result_rows <- function(replication, evaluation, sample, scenario,
                                 replicate_id, replicate_seed, config) {
  rows <- list()
  source_by_method <- c(complete_case = "observed_uncensored_subset",
    substitute_zero = "observed_value_substitution",
    substitute_loq_half = "observed_value_substitution",
    substitute_loq = "observed_value_substitution",
    ros_log = "ROS_reconstructed_distribution",
    mle_lognormal = "censored_lognormal_model",
    reverse_km = "reverse_KM_empirical_distribution")
  for (method in names(replication$methods)) {
    result <- replication$methods[[method]]
    method_eval <- evaluation$methods[[method]]
    method_estimands <- list()
    if (method == "reverse_km") {
      method_estimands[[1L]] <- list(estimand = "mean", probability = NA_real_,
        estimate = NA_real_, sample_truth = NA_real_, population_target = NA_real_,
        estimand_status = "non_identifiable", error_message = NA_character_)
      for (qname in names(result$estimates$quantiles)) {
        p <- as.numeric(sub("^q", "", qname))
        estimate <- unname(result$estimates$quantiles[[qname]])
        quantile_status <- result$details$quantile_status[[qname]]
        if (is.null(quantile_status) || !length(quantile_status))
          quantile_status <- if (p <= sample$metadata$observed_censoring_proportion)
            "not_estimable_in_sample" else if (is.finite(estimate)) "success" else "not_returned"
        status <- if (p <= scenario$theoretical_censoring_probability) {
          "theoretically_non_identifiable"
        } else if (p <= sample$metadata$observed_censoring_proportion) {
          "not_estimable_in_sample"
        } else quantile_status
        quantile_error <- if (!is.null(names(result$details$quantile_errors)) &&
          qname %in% names(result$details$quantile_errors))
          result$details$quantile_errors[[qname]] else NULL
        if (is.null(quantile_error) || !length(quantile_error)) quantile_error <- NA_character_
        method_estimands[[length(method_estimands) + 1L]] <- list(
          estimand = qname, probability = p, estimate = estimate,
          sample_truth = unname(stats::quantile(sample$truth, p, names = FALSE, type = 7)),
          population_target = unname(stats::qgamma(p, shape = config$shape, scale = config$scale)),
          estimand_status = status, error_message = quantile_error)
      }
    } else {
      for (stat in c("mean", "median", "sd", "cv")) {
        estimate <- result$estimates[[stat]]
        if (is.null(estimate) || length(estimate) != 1L) estimate <- NA_real_
        method_estimands[[length(method_estimands) + 1L]] <- list(
          estimand = stat, probability = NA_real_, estimate = estimate,
          sample_truth = evaluation$sample_truth[[stat]],
          population_target = config$population_parameters[[stat]],
          estimand_status = if (is.finite(estimate)) result$estimate_status else
            if (result$estimate_status == "success") "not_returned" else result$estimate_status,
          error_message = result$error)
      }
    }
    for (row in method_estimands) {
      rows[[length(rows) + 1L]] <- data.table::data.table(
        scenario_id = scenario$scenario_id, scenario_index = scenario$scenario_index,
        sample_size = scenario$sample_size, loq_name = scenario$loq_name,
        loq = scenario$loq,
        theoretical_censoring_probability = scenario$theoretical_censoring_probability,
        replicate_id = as.integer(replicate_id), replicate_seed = as.integer(replicate_seed),
        n_censored = sample$metadata$n_censored,
        observed_censoring_proportion = sample$metadata$observed_censoring_proportion,
        method = method, estimand = row$estimand,
        estimand_type = if (method == "reverse_km" && row$estimand != "mean") "quantile" else "moment",
        probability = row$probability, estimate = row$estimate,
        sample_truth = row$sample_truth, population_target = row$population_target,
        estimand_status = row$estimand_status,
        error_vs_sample_truth = if (method == "reverse_km" && row$estimand_status != "success") NA_real_ else
          gamma_mc_safe_error(row$estimate, row$sample_truth),
        error_vs_population = if (method == "reverse_km" && row$estimand_status != "success") NA_real_ else
          gamma_mc_safe_error(row$estimate, row$population_target),
        estimate_status = result$estimate_status, method_eval_status = method_eval$estimate_status,
        inference_enabled = FALSE, inference_status = result$inference$status,
        interval_lower = NA_real_, interval_upper = NA_real_, interval_available = NA,
        ucl95 = NA_real_, ucl_available = NA,
        estimate_source = unname(source_by_method[[method]]),
        warnings = if (length(result$warnings)) paste(result$warnings, collapse = " | ") else NA_character_,
        error_message = row$error_message)
    }
  }
  data.table::rbindlist(rows, use.names = TRUE, fill = TRUE)
}

run_gamma_monte_carlo <- function(seed = 20261208L, n_replicates = 2000L,
                                  config = gamma_mc_config, methods = gamma_mc_methods,
                                  checkpoint_dir, run_type = c("pilot", "test"),
                                  checkpoint_every = 5L, resume = TRUE,
                                  max_new_replicates = Inf) {
  run_type <- match.arg(run_type)
  validate_gamma_mc_config(config)
  if (length(seed) != 1L || !is.numeric(seed) || !is.finite(seed) ||
      seed != floor(seed) || seed != 20261208L)
    stop("Approved Gamma master seed is 20261208L")
  if (length(n_replicates) != 1L || !is.finite(n_replicates) || n_replicates < 1L ||
      n_replicates > config$n_monte_carlo || n_replicates != floor(n_replicates))
    stop("n_replicates must be an integer from 1 to 2,000")
  if (run_type == "pilot" && n_replicates != 20L)
    stop("Pilot mode is fixed at 20 replicates per scenario")
  if (run_type == "test" && (n_replicates > 2L || !grepl("gamma-mc-test", checkpoint_dir, fixed = TRUE)))
    stop("Test runs are limited to two replicates and an isolated gamma-mc-test temporary directory")
  expected_dir <- "results/pilot_gamma_monte_carlo_seed_20261208"
  if (run_type == "test") expected_dir <- checkpoint_dir
  if (missing(checkpoint_dir) || !identical(normalizePath(checkpoint_dir, mustWork = FALSE),
      normalizePath(expected_dir, mustWork = FALSE)))
    stop("checkpoint_dir must match the dedicated path for this Gamma run type")
  if (!identical(methods, gamma_mc_methods)) stop("All seven approved methods must be included")
  expected_method_estimands <- data.table::rbindlist(lapply(methods, function(method)
    data.table::data.table(method = method, estimand = if (method == "reverse_km")
      c("mean", "q0.025", "q0.1", "q0.5", "q0.9", "q0.975") else
        c("mean", "median", "sd", "cv"))))
  expected_key_signature <- sort(paste(expected_method_estimands$method,
    expected_method_estimands$estimand, sep = "\r"))
  if (length(checkpoint_every) != 1L || !is.finite(checkpoint_every) ||
      checkpoint_every < 1L || checkpoint_every != floor(checkpoint_every))
    stop("checkpoint_every must be a positive integer")
  valid_max_new <- length(max_new_replicates) == 1L && is.numeric(max_new_replicates) &&
    ((is.finite(max_new_replicates) && max_new_replicates >= 0 &&
      max_new_replicates == floor(max_new_replicates)) ||
      (is.infinite(max_new_replicates) && max_new_replicates > 0))
  if (!valid_max_new)
    stop("max_new_replicates must be a non-negative integer or Inf")

  old_rng_kind <- RNGkind()
  had_seed <- exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  if (had_seed) old_rng_seed <- get(".Random.seed", envir = .GlobalEnv)
  on.exit({
    do.call(RNGkind, as.list(old_rng_kind))
    if (had_seed) assign(".Random.seed", old_rng_seed, envir = .GlobalEnv) else
      if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) rm(".Random.seed", envir = .GlobalEnv)
  }, add = TRUE)

  n_replicates <- as.integer(n_replicates)
  scenarios <- gamma_mc_scenarios(config)
  signature <- gamma_mc_signature(config, n_replicates, seed, methods, run_type)
  manifest_path <- file.path(checkpoint_dir, "run_manifest.rds")
  if (!dir.exists(checkpoint_dir) && !dir.create(checkpoint_dir, recursive = TRUE))
    stop("Cannot create Gamma checkpoint directory")
  manifest <- list(signature = signature, config = config, methods = methods, seed = seed,
    run_type = run_type, inference = FALSE, package_versions = signature$package_versions,
    R_version = signature$R_version, source_md5 = signature$source_md5,
    seed_scheme = signature$seed_scheme, git_commit = tryCatch(
      system2("git", "rev-parse HEAD", stdout = TRUE, stderr = FALSE)[[1L]],
      error = function(e) NA_character_),
    started_at_utc = format(Sys.time(), tz = "UTC", usetz = TRUE),
    completed_by_scenario = stats::setNames(integer(nrow(scenarios)), scenarios$scenario_id),
    complete = FALSE)
  if (file.exists(manifest_path)) {
    if (!isTRUE(resume)) stop("Gamma run manifest exists; enable resume or choose another directory")
    previous <- readRDS(manifest_path)
    if (!identical(previous$signature, signature)) stop("Gamma manifest signature mismatch")
    manifest$started_at_utc <- previous$started_at_utc
    manifest$completed_by_scenario <- previous$completed_by_scenario
  } else {
    entries <- setdiff(list.files(checkpoint_dir, all.files = TRUE, no.. = TRUE), ".gitkeep")
    if (length(entries)) stop("Gamma output directory is non-empty without a resumable manifest")
  }
  primary_mc_atomic_save(manifest, manifest_path)

  scenario_results <- vector("list", nrow(scenarios)); names(scenario_results) <- scenarios$scenario_id
  new_reps <- 0L; stopped_early <- FALSE
  for (i in seq_len(nrow(scenarios))) {
    scenario <- scenarios[i]; id <- scenario$scenario_id[[1L]]
    checkpoint_path <- file.path(checkpoint_dir, paste0(id, ".rds"))
    results <- data.table::data.table()
    if (file.exists(checkpoint_path)) {
      if (!isTRUE(resume)) stop("Gamma checkpoint exists; enable resume")
      checkpoint <- readRDS(checkpoint_path)
      if (!identical(checkpoint$signature, signature) || !identical(checkpoint$scenario_id, id))
        stop("Gamma checkpoint signature mismatch: ", id)
      results <- data.table::as.data.table(checkpoint$results)
    }
    if (nrow(results)) {
      if (anyDuplicated(results, by = c("replicate_id", "method", "estimand")))
        stop("Duplicate keys in Gamma checkpoint: ", id)
      completed <- sort(unique(results$replicate_id))
      if (any(completed < 1L | completed > n_replicates)) stop("Gamma checkpoint has invalid replicate IDs")
      expected_rows_per_rep <- 6L * 4L + 6L
      keysets_ok <- results[, {
        observed_key_signature <- sort(paste(method, estimand, sep = "\r"))
        .(ok = identical(observed_key_signature, expected_key_signature))
      }, by = replicate_id]$ok
      if (any(results[, .N, by = replicate_id]$N != expected_rows_per_rep) ||
          !all(keysets_ok))
        stop("Gamma checkpoint has incomplete method/estimand rows")
    } else completed <- integer()
    pending <- setdiff(seq_len(n_replicates), completed)
    pending_new <- 0L
    for (replicate_id in pending) {
      if (new_reps >= max_new_replicates) { stopped_early <- TRUE; break }
      replicate_seed <- primary_mc_replicate_seed(seed, scenario$scenario_index[[1L]], replicate_id)
      set.seed(replicate_seed)
      sample <- generate_gamma_left_censored_sample(scenario$sample_size[[1L]], scenario$loq[[1L]],
        shape = config$shape, scale = config$scale)
      replication <- run_single_replication(sample, replicate_id, methods = methods, inference = FALSE)
      evaluation <- evaluate_replication(replication, sample$truth, config$population_parameters)
      rows <- gamma_mc_result_rows(replication, evaluation, sample, scenario,
        replicate_id, replicate_seed, config)
      results <- data.table::rbindlist(list(results, rows), use.names = TRUE, fill = TRUE)
      completed <- c(completed, replicate_id); pending_new <- pending_new + 1L; new_reps <- new_reps + 1L
      if (pending_new %% checkpoint_every == 0L)
        primary_mc_atomic_save(list(signature = signature, scenario_id = id, results = results,
          saved_at_utc = format(Sys.time(), tz = "UTC", usetz = TRUE)), checkpoint_path)
      if (new_reps >= max_new_replicates) { stopped_early <- TRUE; break }
    }
    if (pending_new > 0L || !file.exists(checkpoint_path))
      primary_mc_atomic_save(list(signature = signature, scenario_id = id, results = results,
        saved_at_utc = format(Sys.time(), tz = "UTC", usetz = TRUE)), checkpoint_path)
    scenario_results[[id]] <- results
    manifest$completed_by_scenario[[id]] <- length(unique(completed))
    manifest$updated_at_utc <- format(Sys.time(), tz = "UTC", usetz = TRUE)
    primary_mc_atomic_save(manifest, manifest_path)
    if (stopped_early) break
  }
  for (i in seq_len(nrow(scenarios))) {
    id <- scenarios$scenario_id[[i]]
    if (is.null(scenario_results[[id]])) {
      path <- file.path(checkpoint_dir, paste0(id, ".rds"))
      if (file.exists(path)) scenario_results[[id]] <- readRDS(path)$results
    }
  }
  results <- data.table::rbindlist(scenario_results, use.names = TRUE, fill = TRUE)
  if (nrow(results)) data.table::setorderv(results, c("scenario_index", "replicate_id", "method", "estimand"))
  completed_by_scenario <- vapply(scenarios$scenario_id, function(id) {
    z <- results[scenario_id == id]; if (nrow(z)) data.table::uniqueN(z$replicate_id) else 0L
  }, integer(1))
  complete <- all(completed_by_scenario == n_replicates)
  manifest$completed_by_scenario <- completed_by_scenario
  manifest$complete <- complete
  manifest$total_completed_replicates <- sum(completed_by_scenario)
  manifest$updated_at_utc <- format(Sys.time(), tz = "UTC", usetz = TRUE)
  if (complete) {
    final_results_path <- file.path(checkpoint_dir, "results.rds")
    primary_mc_atomic_save(results, final_results_path)
    saved_results <- tryCatch(readRDS(final_results_path), error = function(e) e)
    if (inherits(saved_results, "error") || !isTRUE(all.equal(
        as.data.frame(saved_results), as.data.frame(results),
        check.attributes = TRUE, tolerance = 0)))
      stop("Definitive Gamma results could not be verified after saving; manifest remains incomplete")
    partial_results_path <- file.path(checkpoint_dir, "partial_results.rds")
    if (file.exists(partial_results_path)) {
      removal_status <- unlink(partial_results_path)
      if (!identical(removal_status, 0L) || file.exists(partial_results_path))
        stop("Final Gamma results were saved, but stale partial_results.rds could not be removed; manifest remains incomplete")
    }
  } else {
    partial_results_path <- file.path(checkpoint_dir, "partial_results.rds")
    primary_mc_atomic_save(results, partial_results_path)
    if (!file.exists(partial_results_path))
      stop("Partial Gamma results were not saved; manifest remains incomplete")
  }
  # Completion is recorded only after the correct result artifact is verified
  # and, for completed runs, any stale partial aggregate has been removed.
  primary_mc_atomic_save(manifest, manifest_path)
  structure(list(results = results, manifest = manifest, complete = complete),
    class = "gamma_monte_carlo_run")
}
