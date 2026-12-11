# Gamma-generating Monte Carlo with the Part 1 method implementations.
# This module is separate from the lognormal runner; inference is disabled.

gamma_mc_methods <- c("complete_case", "substitute_zero", "substitute_loq_half",
  "substitute_loq", "ros_log", "mle_lognormal", "reverse_km")

gamma_mc_shape <- 1 / (exp(1) - 1)
gamma_mc_scale <- sqrt(exp(1)) * (exp(1) - 1)
gamma_mc_loq_values <- c(
  LOQ_Gamma_q10 = stats::qgamma(0.10, shape = gamma_mc_shape, scale = gamma_mc_scale),
  LOQ_Gamma_q40 = stats::qgamma(0.40, shape = gamma_mc_shape, scale = gamma_mc_scale)
)
gamma_mc_design_id <- "gamma_quantile_loq_v2"
gamma_mc_censoring_probabilities <- c(LOQ_Gamma_q10 = 0.10, LOQ_Gamma_q40 = 0.40)
gamma_mc_population_parameters <- list(
  mean = gamma_mc_shape * gamma_mc_scale,
  median = stats::qgamma(0.5, shape = gamma_mc_shape, scale = gamma_mc_scale),
  sd = sqrt(gamma_mc_shape * gamma_mc_scale^2),
  cv = 1 / sqrt(gamma_mc_shape)
)

gamma_mc_config <- list(
  design_id = gamma_mc_design_id,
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

validate_gamma_mc_config <- function(config, approved_design = FALSE) {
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
  if (!is.numeric(config$sample_sizes) || any(!is.finite(config$sample_sizes)) ||
      !identical(as.numeric(config$sample_sizes), c(30, 100, 500)))
    stop("Gamma sample sizes must be the exact approved values 30, 100, and 500")
  legacy_names <- c("LOQ_from_LN_q10", "LOQ_from_LN_q40")
  current_names <- c("LOQ_Gamma_q10", "LOQ_Gamma_q40")
  if (!(identical(names(config$loq_values), legacy_names) ||
        identical(names(config$loq_values), current_names)) ||
      !is.numeric(config$loq_values) || any(!is.finite(config$loq_values)) ||
      any(config$loq_values <= 0))
    stop("Gamma LOQs must be the two specified quantile thresholds")
  if (identical(names(config$loq_values), legacy_names)) {
    # Read-only compatibility for the completed preliminary pilot. This design
    # is not accepted for new pilot or definitive runs.
    if (!is.null(config$design_id)) stop("Legacy Gamma LOQs cannot carry a current design ID")
    expected_loqs <- c(LOQ_from_LN_q10 = stats::qlnorm(0.10, 0, 1),
      LOQ_from_LN_q40 = stats::qlnorm(0.40, 0, 1))
    expected_p <- stats::pgamma(expected_loqs, shape = config$shape, scale = config$scale)
  } else {
    if (!identical(config$design_id, gamma_mc_design_id))
      stop("Current Gamma LOQs require design_id gamma_quantile_loq_v2")
    expected_loqs <- c(LOQ_Gamma_q10 = stats::qgamma(.10,
      shape = config$shape, scale = config$scale),
      LOQ_Gamma_q40 = stats::qgamma(.40,
        shape = config$shape, scale = config$scale))
    expected_p <- c(LOQ_Gamma_q10 = .10, LOQ_Gamma_q40 = .40)
  }
  if (max(abs(config$loq_values - expected_loqs)) > 1e-14)
    stop("Gamma LOQs differ from their configured generating-distribution quantiles")
  if (!identical(names(config$theoretical_censoring_probabilities), names(config$loq_values)) ||
      any(!is.finite(config$theoretical_censoring_probabilities)) ||
      max(abs(config$theoretical_censoring_probabilities - expected_p)) > 1e-14)
    stop("Gamma censoring probabilities must match pgamma at the configured LOQs")
  if (length(config$n_monte_carlo) != 1L || !is.finite(config$n_monte_carlo) ||
      config$n_monte_carlo != 2000L)
    stop("The definitive Gamma design is fixed at 2,000 replicates per scenario")
  if (isTRUE(approved_design)) {
    if (!identical(config$design_id, gamma_mc_design_id))
      stop("New pilot and definitive runs require the current Gamma-quantile LOQ design")
    expected_shape <- 1 / (exp(1) - 1)
    expected_scale <- sqrt(exp(1)) * (exp(1) - 1)
    expected_population <- list(mean = expected_shape * expected_scale,
      median = stats::qgamma(.5, shape = expected_shape, scale = expected_scale),
      sd = sqrt(expected_shape * expected_scale^2), cv = 1 / sqrt(expected_shape))
    if (abs(config$shape - expected_shape) > 1e-14 ||
        abs(config$scale - expected_scale) > 1e-14 ||
        !identical(names(config$population_parameters), names(expected_population)) ||
        any(!vapply(names(expected_population), function(name)
          is.numeric(config$population_parameters[[name]]) &&
            length(config$population_parameters[[name]]) == 1L &&
            is.finite(config$population_parameters[[name]]) &&
            abs(config$population_parameters[[name]] - expected_population[[name]]) <= 1e-12,
          logical(1))))
      stop("Definitive mode requires the approved Gamma shape, scale, and population targets")
  }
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

gamma_mc_signature <- function(config, n_replicates, seed, methods, run_type,
                               schema_version = 1L) {
  absent <- gamma_mc_source_files[!file.exists(gamma_mc_source_files)]
  if (length(absent)) stop("Cannot fingerprint missing Gamma sources: ", paste(absent, collapse = ", "))
  signature <- list(config = config, n_replicates = as.integer(n_replicates), seed = as.integer(seed),
    run_type = run_type, inference = FALSE,
    seed_scheme = "set.seed((master_seed + scenario_index*1000003 + replicate_id) mod (.Machine$integer.max - 1) + 1)",
    methods = methods, package_versions = primary_mc_package_versions(),
    R_version = R.version.string, RNGkind = RNGkind(), source_md5 = tools::md5sum(gamma_mc_source_files))
  if (schema_version >= 2L) {
    if (!requireNamespace("openssl", quietly = TRUE))
      stop("Package openssl is required for schema-2 Gamma checkpoint integrity")
    signature$schema_version <- as.integer(schema_version)
    signature$integrity_algorithm <- "SHA-256 canonical Gamma replicate v1"
    signature$integrity_library <- as.character(utils::packageVersion("openssl"))
  }
  signature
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

gamma_mc_manifest_schema_version <- 2L
gamma_mc_checkpoint_schema_version <- 2L
gamma_mc_integrity_algorithm <- "SHA-256 canonical Gamma replicate v1"
gamma_mc_result_columns <- c("scenario_id", "scenario_index", "sample_size", "loq_name", "loq",
  "theoretical_censoring_probability", "replicate_id", "replicate_seed", "n_censored",
  "observed_censoring_proportion", "method", "estimand", "estimand_type", "probability",
  "estimate", "sample_truth", "population_target", "estimand_status", "error_vs_sample_truth",
  "error_vs_population", "estimate_status", "method_eval_status", "inference_enabled",
  "inference_status", "interval_lower", "interval_upper", "interval_available", "ucl95",
  "ucl_available", "estimate_source", "warnings", "error_message")

gamma_mc_expected_estimands <- function(methods = gamma_mc_methods) {
  data.table::rbindlist(lapply(methods, function(method)
    data.table::data.table(method = method, estimand = if (method == "reverse_km")
      c("mean", "q0.025", "q0.1", "q0.5", "q0.9", "q0.975") else
        c("mean", "median", "sd", "cv"))))
}

gamma_mc_encode_hash_cell <- function(value) {
  if (length(value) != 1L) stop("Canonical Gamma hash cells must be scalar")
  type <- typeof(value)
  if (type == "character") {
    if (is.na(value)) return("C:NA")
    bytes <- charToRaw(enc2utf8(value))
    encoded <- paste(sprintf("%02x", as.integer(bytes)), collapse = "")
    return(paste0("C:", length(bytes), ":", encoded))
  }
  if (type == "integer") return(if (is.na(value)) "I:NA" else paste0("I:", value))
  if (type == "logical") return(if (is.na(value)) "L:NA" else if (value) "L:1" else "L:0")
  if (type == "double") {
    if (is.nan(value)) return("D:NaN")
    if (is.na(value)) return("D:NA")
    if (is.infinite(value)) return(if (value > 0) "D:+Inf" else "D:-Inf")
    return(paste0("D:", sprintf("%a", value)))
  }
  stop("Unsupported type in canonical Gamma hash payload: ", type)
}

gamma_mc_record_sha256 <- function(records, scenario_id, replicate_id, config) {
  # Hash canonical record values plus scenario, replicate and generator parameters.
  # This detects accidental payload changes; the unkeyed digest cannot authenticate
  # against deliberate edits that also replace the stored digest.
  if (!requireNamespace("openssl", quietly = TRUE))
    stop("Package openssl is required for schema-2 Gamma checkpoint integrity")
  records <- data.table::as.data.table(records)
  if (nrow(records) < 1L || !setequal(names(records), gamma_mc_result_columns) ||
      length(unique(records$scenario_id)) != 1L ||
      !identical(as.character(records$scenario_id[[1L]]), as.character(scenario_id)) ||
      length(unique(records$replicate_id)) != 1L ||
      as.integer(records$replicate_id[[1L]]) != as.integer(replicate_id))
    stop("Cannot hash Gamma records with ambiguous scenario, replicate, or columns")
  canonical <- data.table::copy(records[, ..gamma_mc_result_columns])
  data.table::setorderv(canonical, c("method", "estimand"), na.last = TRUE)
  header <- c("gamma-replicate-schema=2", gamma_mc_encode_hash_cell(as.character(scenario_id)),
    gamma_mc_encode_hash_cell(as.integer(replicate_id)),
    gamma_mc_encode_hash_cell(as.double(config$shape)),
    gamma_mc_encode_hash_cell(as.double(config$scale)),
    vapply(gamma_mc_result_columns, gamma_mc_encode_hash_cell, character(1)))
  row_text <- vapply(seq_len(nrow(canonical)), function(i)
    paste(vapply(gamma_mc_result_columns, function(column)
      gamma_mc_encode_hash_cell(canonical[[column]][[i]]), character(1)), collapse = "\t"),
    character(1))
  payload <- charToRaw(enc2utf8(paste(c(header, row_text), collapse = "\n")))
  unclass(as.character(openssl::sha256(payload)))
}

gamma_mc_equal_number <- function(actual, expected, tolerance = 1e-12) {
  if (length(actual) != 1L || length(expected) != 1L) return(FALSE)
  if (!is.finite(expected)) return(is.na(actual) && identical(is.nan(actual), is.nan(expected)))
  is.finite(actual) && abs(actual - expected) <= tolerance
}

gamma_mc_reverse_km_global_failure <- function(reverse_rows) {
  q <- reverse_rows[estimand != "mean"]
  errors <- q$error_message
  length(q$estimand) == 5L && all(q$estimate_status == "failed") &&
    all(!is.finite(q$estimate)) && all(!is.na(errors) & nzchar(errors)) &&
    data.table::uniqueN(errors) == 1L && any(q$probability <= q$observed_censoring_proportion)
}

gamma_mc_validate_simple_method_records <- function(method_rows) {
  method_name <- method_rows$method[[1L]]
  estimates <- stats::setNames(method_rows$estimate, method_rows$estimand)
  statuses <- stats::setNames(method_rows$estimand_status, method_rows$estimand)
  method_status <- method_rows$estimate_status[[1L]]
  n <- method_rows$sample_size[[1L]]
  censored <- method_rows$n_censored[[1L]]
  uncensored <- n - censored
  if (method_name == "complete_case") {
    expected <- if (uncensored == 0L) "not_applicable" else if (uncensored == 1L) "partial" else "success"
    if (!identical(method_status, expected)) stop("Complete-case status conflicts with its observed sample size")
    finite <- is.finite(estimates)
    if (uncensored == 0L && any(finite)) stop("Empty complete-case estimates must be missing")
    if (uncensored == 1L && (!all(finite[c("mean", "median")]) || any(finite[c("sd", "cv")])))
      stop("Single-observation complete-case estimates have invalid moment availability")
    if (uncensored >= 2L && !all(finite)) stop("Complete-case estimates require finite moments for at least two observations")
  } else {
    if (!identical(method_status, "success")) stop("Substitution methods must have success method status")
    finite <- is.finite(estimates)
    if (!all(finite[c("mean", "median", "sd")])) stop("Successful substitution methods require finite mean, median, and SD")
    zero_degenerate <- method_name == "substitute_zero" && all(estimates[c("mean", "median", "sd")] == 0)
    if (zero_degenerate) {
      if (is.finite(estimates[["cv"]]) || !identical(statuses[["cv"]], "not_returned"))
        stop("All-zero substitution has an undefined CV")
    } else if (!is.finite(estimates[["cv"]]) || !identical(statuses[["cv"]], "success")) {
      stop("Non-degenerate substitution methods require a finite CV")
    }
  }
  if (is.finite(estimates[["cv"]])) {
    mean_value <- estimates[["mean"]]
    sd_value <- estimates[["sd"]]
    if (!is.finite(mean_value) || mean_value == 0 || !is.finite(sd_value) ||
        !gamma_mc_equal_number(estimates[["cv"]], sd_value / mean_value))
      stop("Finite CV is inconsistent with the method mean and SD")
  }
  invisible(TRUE)
}

gamma_mc_validate_records <- function(results, scenario, config, n_replicates,
                                      record_hashes = NULL, require_hash = FALSE) {
  results <- data.table::as.data.table(results)
  id <- as.character(scenario$scenario_id[[1L]])
  expected <- gamma_mc_expected_estimands()
  key_cols <- c("replicate_id", "method", "estimand")
  if (!identical(names(results), gamma_mc_result_columns))
    stop("Gamma checkpoint record columns differ from schema")
  expected_types <- c(scenario_id = "character", scenario_index = "integer",
    sample_size = "integer", loq_name = "character", loq = "double",
    theoretical_censoring_probability = "double", replicate_id = "integer",
    replicate_seed = "integer", n_censored = "integer",
    observed_censoring_proportion = "double", method = "character", estimand = "character",
    estimand_type = "character", probability = "double", estimate = "double",
    sample_truth = "double", population_target = "double", estimand_status = "character",
    error_vs_sample_truth = "double", error_vs_population = "double",
    estimate_status = "character", method_eval_status = "character",
    inference_enabled = "logical", inference_status = "character", interval_lower = "double",
    interval_upper = "double", interval_available = "logical", ucl95 = "double",
    ucl_available = "logical", estimate_source = "character", warnings = "character",
    error_message = "character")
  if (nrow(results) && !identical(vapply(results, typeof, character(1)), expected_types))
    stop("Gamma checkpoint record column types differ from schema")
  if (anyDuplicated(results, by = key_cols)) stop("Duplicate keys in Gamma checkpoint: ", id)
  if (nrow(results) && any(results$replicate_id < 1L | results$replicate_id > n_replicates))
    stop("Gamma checkpoint has replicate IDs outside the requested range: ", id)
  if (nrow(results) && any(results$scenario_id != id))
    stop("Gamma checkpoint contains rows assigned to another scenario: ", id)
  ids <- sort(unique(as.integer(results$replicate_id)))
  expected_key_signature <- sort(paste(expected$method, expected$estimand, sep = "\r"))
  if (nrow(results)) {
    for (rep_id in ids) {
      rows <- results[replicate_id == rep_id]
      observed_key_signature <- sort(paste(rows$method, rows$estimand, sep = "\r"))
      if (nrow(rows) != nrow(expected) || !identical(observed_key_signature, expected_key_signature))
        stop("Gamma checkpoint has missing or unexpected method/estimand rows: ", id, "/", rep_id)
      expected_seed <- primary_mc_replicate_seed(20261208L, scenario$scenario_index[[1L]], rep_id)
      if (any(rows$scenario_index != scenario$scenario_index[[1L]]) ||
          any(rows$replicate_seed != expected_seed) ||
          any(rows$sample_size != scenario$sample_size[[1L]]) ||
          any(rows$loq_name != scenario$loq_name[[1L]]) ||
          any(rows$loq != scenario$loq[[1L]]) ||
          any(rows$theoretical_censoring_probability != scenario$theoretical_censoring_probability[[1L]]) ||
          any(rows$n_censored < 0L | rows$n_censored > scenario$sample_size[[1L]]) ||
          data.table::uniqueN(rows$n_censored) != 1L ||
          any(rows$observed_censoring_proportion != rows$n_censored / scenario$sample_size[[1L]]) ||
          data.table::uniqueN(rows$observed_censoring_proportion) != 1L)
        stop("Gamma checkpoint replicate metadata is inconsistent with its scenario: ", id, "/", rep_id)
      expected_sources <- c(complete_case = "observed_uncensored_subset",
        substitute_zero = "observed_value_substitution",
        substitute_loq_half = "observed_value_substitution",
        substitute_loq = "observed_value_substitution",
        ros_log = "ROS_reconstructed_distribution", mle_lognormal = "censored_lognormal_model",
        reverse_km = "reverse_KM_empirical_distribution")
      if (any(rows$inference_enabled != FALSE) || any(!is.na(rows$interval_lower)) ||
          any(!is.na(rows$interval_upper)) || any(!is.na(rows$interval_available)) ||
          any(!is.na(rows$ucl95)) || any(!is.na(rows$ucl_available)) ||
          any(rows$estimate_source != unname(expected_sources[rows$method])) ||
          any(rows$inference_status != ifelse(rows$method == "reverse_km",
            "non_identifiable", "not_implemented")))
        stop("Gamma checkpoint contains unexpected inference or method-source metadata")
      for (method_name in gamma_mc_methods) {
        method_rows <- rows[method == method_name]
        if (data.table::uniqueN(method_rows$estimate_status) != 1L ||
            data.table::uniqueN(method_rows$method_eval_status) != 1L)
          stop("Gamma method status metadata is inconsistent within a replicate")
        allowed_method_status <- switch(method_name,
          complete_case = c("success", "partial", "not_applicable"),
          substitute_zero = "success",
          substitute_loq_half = "success",
          substitute_loq = "success",
          ros_log = c("success", "non_identifiable", "not_applicable", "failed"),
          mle_lognormal = c("success", "non_identifiable", "not_applicable", "failed", "non_converged"),
          reverse_km = c("success", "partial", "non_identifiable", "failed"))
        method_status <- method_rows$estimate_status[[1L]]
        if (!method_status %in% allowed_method_status ||
            !identical(method_rows$method_eval_status[[1L]], method_status))
          stop("Gamma method status is not allowed or conflicts with its evaluation: ", method_name)
        if (method_name %in% c("complete_case", "substitute_zero", "substitute_loq_half", "substitute_loq")) {
          gamma_mc_validate_simple_method_records(method_rows)
        } else if (method_name %in% c("ros_log", "mle_lognormal")) {
          finite <- is.finite(method_rows$estimate)
          if (method_status == "success" && !all(finite))
            stop("Successful model-based method rows require all finite moment estimates")
          if (method_status %in% c("failed", "non_converged", "non_identifiable", "not_applicable") &&
              any(finite))
            stop("Unsuccessful model-based method rows cannot contain finite moment estimates")
        }
      }
      for (j in seq_len(nrow(rows))) {
        row <- rows[j]
        method <- row$method[[1L]]; estimand <- row$estimand[[1L]]
        if (!method %in% gamma_mc_methods) stop("Unexpected method in Gamma checkpoint")
        expected_type <- if (method == "reverse_km" && estimand != "mean") "quantile" else "moment"
        if (!identical(row$estimand_type[[1L]], expected_type))
          stop("Incorrect estimand type in Gamma checkpoint")
        if (method != "reverse_km") {
          target <- config$population_parameters[[estimand]]
          if (!estimand %in% c("mean", "median", "sd", "cv") ||
              !is.na(row$probability[[1L]]) || !gamma_mc_equal_number(row$population_target[[1L]], target))
            stop("Moment estimand or population target is inconsistent in Gamma checkpoint")
        } else if (estimand == "mean") {
          if (!is.na(row$estimate[[1L]]) || !is.na(row$sample_truth[[1L]]) ||
              !is.na(row$population_target[[1L]]) || row$estimand_status[[1L]] != "non_identifiable")
            stop("Reverse-KM mean must remain structurally non-identifiable")
        } else {
          probability <- as.numeric(sub("^q", "", estimand))
          expected_target <- stats::qgamma(probability, shape = config$shape, scale = config$scale)
          if (!is.finite(probability) || !gamma_mc_equal_number(row$probability[[1L]], probability) ||
              !gamma_mc_equal_number(row$population_target[[1L]], expected_target))
            stop("Reverse-KM probability or Gamma target is inconsistent")
          expected_status <- if (probability <= scenario$theoretical_censoring_probability[[1L]])
            "theoretically_non_identifiable" else if (
              probability <= rows$observed_censoring_proportion[[1L]]) "not_estimable_in_sample" else NA_character_
          status <- row$estimand_status[[1L]]
          if (!is.na(expected_status) && status != expected_status)
            stop("Reverse-KM status conflicts with theoretical or sample identifiability")
          if (is.na(expected_status) && !status %in% c("success", "not_returned", "computational_failure"))
            stop("Reverse-KM estimable quantile has an invalid status")
          if (status == "success" && !is.finite(row$estimate[[1L]]))
            stop("Reverse-KM success status requires a finite estimate")
          has_quantile_error <- !is.na(row$error_message[[1L]]) && nzchar(row$error_message[[1L]])
          if (probability <= rows$observed_censoring_proportion[[1L]] &&
              is.finite(row$estimate[[1L]]))
            stop("Reverse-KM cannot return a finite quantile that R06 skips at the sample censoring fraction")
          if (status == "success" && has_quantile_error)
            stop("Reverse-KM success status cannot carry a quantile computation error")
          global_rkm_failure <- gamma_mc_reverse_km_global_failure(rows[method == "reverse_km"])
          if (status == "not_estimable_in_sample" && is.finite(row$estimate[[1L]]))
            stop("Reverse-KM sample-nonestimable quantile cannot have an estimate or computation error")
          if (status == "not_estimable_in_sample" && has_quantile_error && !global_rkm_failure)
            stop("Reverse-KM sample-nonestimable quantile has an error outside a global cenfit failure")
          if (status == "not_returned" && (is.finite(row$estimate[[1L]]) ||
              has_quantile_error))
            stop("Reverse-KM not_returned status has an estimate or error")
          if (status == "computational_failure" &&
              (!has_quantile_error || is.finite(row$estimate[[1L]])))
            stop("Reverse-KM computational failure must preserve its error and have no estimate")
        }
        if (method != "reverse_km") {
          method_status <- row$estimate_status[[1L]]
          finite_estimate <- is.finite(row$estimate[[1L]])
          if (finite_estimate && !method_status %in% c("success", "partial"))
            stop("A finite moment estimate conflicts with its method status")
          expected_status <- if (finite_estimate) method_status else
            if (method_status == "success") "not_returned" else method_status
          if (!identical(row$estimand_status[[1L]], expected_status))
            stop("Moment estimate status is inconsistent with its estimate")
          has_method_error <- !is.na(row$error_message[[1L]]) && nzchar(row$error_message[[1L]])
          if (method_status %in% c("success", "partial") && has_method_error)
            stop("Successful or partial moment methods cannot carry a method error")
          if (method_status %in% c("failed", "non_converged", "non_identifiable") &&
              !has_method_error && !(method == "mle_lognormal" && method_status == "failed" &&
                !is.finite(row$estimate[[1L]])))
            stop("Failed, non-converged, or non-identifiable moment methods must retain an error")
          expected_sample_error <- gamma_mc_safe_error(row$estimate[[1L]], row$sample_truth[[1L]])
          expected_population_error <- gamma_mc_safe_error(row$estimate[[1L]], row$population_target[[1L]])
        } else if (row$estimand[[1L]] == "mean" || row$estimand_status[[1L]] != "success") {
          expected_sample_error <- NA_real_; expected_population_error <- NA_real_
        } else {
          expected_sample_error <- gamma_mc_safe_error(row$estimate[[1L]], row$sample_truth[[1L]])
          expected_population_error <- gamma_mc_safe_error(row$estimate[[1L]], row$population_target[[1L]])
        }
        if (!gamma_mc_equal_number(row$error_vs_sample_truth[[1L]], expected_sample_error) ||
            !gamma_mc_equal_number(row$error_vs_population[[1L]], expected_population_error))
          stop("Stored Gamma errors do not match their benchmark references")
      }
      for (estimand in c("mean", "median", "sd", "cv")) {
        target_estimand <- estimand
        moment_ref <- rows[method == "complete_case" & estimand == target_estimand, sample_truth]
        if (length(moment_ref) != 1L || !is.finite(moment_ref))
          stop("Complete-sample moment reference is unavailable")
        refs <- rows[method != "reverse_km" & estimand == target_estimand, sample_truth]
        if (data.table::uniqueN(refs) != 1L)
          stop("Moment methods do not share the same sample-truth reference")
      }
      median_ref <- rows[method == "complete_case" & estimand == "median", sample_truth]
      reverse_median <- rows[method == "reverse_km" & estimand == "q0.5", sample_truth]
      if (length(reverse_median) != 1L || !gamma_mc_equal_number(reverse_median, median_ref))
        stop("Reverse-KM median does not share the complete-sample median reference")

      rk <- rows[method == "reverse_km" & estimand != "mean"]
      rk_actual_status <- vapply(seq_len(nrow(rk)), function(i) {
        has_error <- !is.na(rk$error_message[[i]]) && nzchar(rk$error_message[[i]])
        if (has_error) "computational_failure" else if (
            rk$probability[[i]] <= rk$observed_censoring_proportion[[i]])
          "not_estimable_in_sample" else if (is.finite(rk$estimate[[i]])) "success" else "not_returned"
      }, character(1))
      any_success <- any(rk_actual_status == "success")
      any_failure <- any(rk_actual_status == "computational_failure")
      expected_method_status <- if (any_failure && !any_success) "failed" else if (
        all(rk_actual_status == "success")) "success" else if (any_success) "partial" else "non_identifiable"
      if (!identical(rows[method == "reverse_km", estimate_status][[1L]], expected_method_status))
        stop("Reverse-KM method status conflicts with its quantile results")
    }
  }
  if (isTRUE(require_hash)) {
    if (!is.data.frame(record_hashes) || !identical(names(record_hashes), c("replicate_id", "sha256")) ||
        !is.integer(record_hashes$replicate_id) || anyNA(record_hashes$replicate_id) ||
        anyDuplicated(record_hashes$replicate_id) || length(record_hashes$replicate_id) != length(ids) ||
        !identical(record_hashes$replicate_id, ids) ||
        !is.character(record_hashes$sha256) ||
        any(!grepl("^[0-9a-f]{64}$", record_hashes$sha256)))
      stop("Gamma checkpoint record hash table is missing, malformed, or incomplete: ", id)
    for (i in seq_along(ids)) {
      expected_hash <- gamma_mc_record_sha256(results[replicate_id == ids[[i]]], id, ids[[i]], config)
      if (!identical(record_hashes$sha256[[i]], expected_hash))
        stop("Gamma checkpoint payload SHA-256 mismatch: ", id, "/", ids[[i]])
    }
  } else if (!is.null(record_hashes)) {
    stop("Legacy pilot checkpoint must not claim schema-2 record hashes")
  }
  invisible(ids)
}

gamma_mc_validate_checkpoint <- function(checkpoint, scenario, signature, config,
                                         n_replicates, schema_version) {
  scenario_id <- as.character(scenario$scenario_id[[1L]])
  if (!is.list(checkpoint) || !identical(checkpoint$signature, signature) ||
      !identical(checkpoint$scenario_id, scenario_id))
    stop("Gamma checkpoint signature or scenario mismatch: ", scenario_id)
  if (schema_version == 1L) {
    if (!is.null(checkpoint$schema_version) || !is.null(checkpoint$record_hashes))
      stop("Legacy pilot checkpoint has an unexpected schema-2 field")
    hashes <- NULL
  } else {
    if (!identical(as.integer(checkpoint$schema_version), schema_version) ||
        !identical(checkpoint$integrity_algorithm, gamma_mc_integrity_algorithm))
      stop("Gamma checkpoint schema or integrity algorithm mismatch: ", scenario_id)
    hashes <- checkpoint$record_hashes
  }
  results <- data.table::as.data.table(checkpoint$results)
  ids <- gamma_mc_validate_records(results, scenario, config, n_replicates,
    record_hashes = hashes, require_hash = schema_version >= 2L)
  list(results = results, record_hashes = hashes, completed = ids)
}

gamma_mc_is_absolute_path <- function(path) {
  startsWith(path, "/") || grepl("^[A-Za-z]:[/\\\\]", path) || startsWith(path, "\\\\\\\\")
}

gamma_mc_first_symlink_component <- function(path) {
  if (.Platform$OS.type == "windows")
    stop("Pilot and definitive output are disabled on Windows because base R cannot reliably reject junction aliases")
  path <- gsub("\\\\", "/", path)
  if (!startsWith(path, "/")) stop("Output path inspection requires an absolute path")
  parts <- strsplit(path, "/", fixed = TRUE)[[1L]]
  if (any(parts %in% c(".", "..")))
    stop("Pilot and definitive paths cannot contain '.' or '..' components")
  current <- "/"
  for (part in parts[nzchar(parts)]) {
    current <- file.path(current, part)
    link <- Sys.readlink(current)
    if (length(link) == 1L && !is.na(link) && nzchar(link)) return(current)
  }
  NULL
}

gamma_mc_validate_output_path <- function(checkpoint_dir, run_type, project_root = getwd()) {
  if (!run_type %in% c("pilot", "definitive"))
    stop("Protected output-path validation applies to pilot and definitive runs")
  if (.Platform$OS.type == "windows")
    stop("Pilot and definitive output are disabled on Windows because junction aliases cannot be excluded safely")
  if (!is.character(checkpoint_dir) || length(checkpoint_dir) != 1L ||
      is.na(checkpoint_dir) || !nzchar(checkpoint_dir))
    stop("checkpoint_dir must be one non-empty path")
  root <- normalizePath(project_root, winslash = "/", mustWork = TRUE)
  pilot_rel <- "results/pilot_gamma_monte_carlo_gamma_quantile_loq_seed_20261208"
  definitive_rel <- "results/gamma_monte_carlo_lognormal_misspecification_seed_20261208"
  expected_rel <- if (run_type == "pilot") pilot_rel else definitive_rel
  expected <- file.path(root, expected_rel)
  declared <- if (gamma_mc_is_absolute_path(checkpoint_dir)) checkpoint_dir else
    file.path(root, checkpoint_dir)
  declared <- gsub("\\\\", "/", declared)
  expected <- gsub("\\\\", "/", expected)
  symlink_component <- gamma_mc_first_symlink_component(declared)
  expected_symlink_component <- gamma_mc_first_symlink_component(expected)
  if (!is.null(symlink_component) || !is.null(expected_symlink_component))
    stop("Protected Gamma output path contains a symbolic-link component")
  if (file.exists(declared) && !dir.exists(declared))
    stop("Protected Gamma output path exists but is not a directory")
  canonical_declared <- normalizePath(declared, winslash = "/", mustWork = FALSE)
  canonical_expected <- normalizePath(expected, winslash = "/", mustWork = FALSE)
  pilot_canonical <- normalizePath(file.path(root, pilot_rel), winslash = "/", mustWork = FALSE)
  pilot_prefix <- paste0(sub("/$", "", pilot_canonical), "/")
  if (!identical(canonical_declared, canonical_expected))
    stop("checkpoint_dir does not match the dedicated directory for this Gamma run type")
  if (run_type == "definitive" &&
      (identical(canonical_declared, pilot_canonical) || startsWith(canonical_declared, pilot_prefix)))
    stop("Definitive Gamma output cannot resolve to or below the pilot directory")
  # R's portable path APIs cannot atomically bind this check to later file opens.
  # The protected results directory must not be writable by untrusted concurrent processes.
  canonical_declared
}

gamma_mc_validate_manifest <- function(manifest, spec, signature, scenarios, n_replicates) {
  if (!is.list(manifest)) stop("Gamma run manifest is not a list")
  expected_fields <- list(manifest_schema_version = spec$manifest_schema_version,
    checkpoint_schema_version = spec$schema_version,
    integrity_algorithm = spec$integrity_algorithm,
    signature = signature, config = signature$config, methods = signature$methods,
    seed = signature$seed, run_type = signature$run_type, inference = FALSE,
    package_versions = signature$package_versions, R_version = signature$R_version,
    source_md5 = signature$source_md5, seed_scheme = signature$seed_scheme)
  for (field in names(expected_fields)) {
    actual <- manifest[[field]]
    expected <- expected_fields[[field]]
    if (is.null(actual) || !identical(actual, expected))
      stop("Gamma run manifest field is missing or inconsistent with its signature: ", field)
  }
  for (field in c("started_at_utc", "updated_at_utc")) {
    value <- manifest[[field]]
    if (!is.character(value) || length(value) != 1L || is.na(value) || !nzchar(value))
      stop("Gamma run manifest timestamp is malformed: ", field)
  }
  if (!is.null(manifest$git_commit) &&
      (!is.character(manifest$git_commit) || length(manifest$git_commit) != 1L))
    stop("Gamma run manifest git_commit is malformed")
  if (!is.logical(manifest$complete) || length(manifest$complete) != 1L || is.na(manifest$complete))
    stop("Gamma manifest completion state is malformed")
  completed <- manifest$completed_by_scenario
  if (!is.integer(completed) || !identical(sort(names(completed)), sort(scenarios$scenario_id)) ||
      anyNA(completed) || any(completed < 0L | completed > n_replicates))
    stop("Gamma manifest scenario completion counts are malformed")
  if (!is.null(manifest$total_completed_replicates) &&
      (!is.integer(manifest$total_completed_replicates) ||
        length(manifest$total_completed_replicates) != 1L ||
        is.na(manifest$total_completed_replicates) ||
        manifest$total_completed_replicates != sum(completed)))
    stop("Gamma manifest total_completed_replicates conflicts with scenario counts")
  if (is.null(manifest$total_completed_replicates) && sum(completed) != 0L)
    stop("Gamma manifest is missing total_completed_replicates for nonzero scenario counts")
  if (isTRUE(manifest$complete) &&
      (any(completed != n_replicates) || is.null(manifest$total_completed_replicates) ||
        manifest$total_completed_replicates != 6L * n_replicates))
    stop("Complete Gamma manifest does not report full scenario coverage")
  invisible(completed[scenarios$scenario_id])
}

gamma_mc_is_legacy_pilot_manifest <- function(manifest) {
  is.list(manifest) && identical(manifest$run_type, "pilot") &&
    is.null(manifest$checkpoint_schema_version) &&
    is.list(manifest$signature) && is.null(manifest$signature$schema_version)
}

gamma_mc_assert_resumable_manifest <- function(manifest, run_type) {
  if (identical(run_type, "pilot") && gamma_mc_is_legacy_pilot_manifest(manifest))
    stop("Legacy schema-1 Gamma pilot artifacts remain readable via results.rds, but cannot be resumed: they have no per-replicate integrity hashes. Start a new schema-2 pilot only in a separately authorized clean output directory.")
  invisible(TRUE)
}

gamma_mc_validate_checkpoint_set <- function(checkpoint_dir, scenarios, signature,
                                              config, n_replicates, schema_version,
                                              manifest_counts = NULL) {
  checkpoints <- stats::setNames(vector("list", nrow(scenarios)), scenarios$scenario_id)
  completed_counts <- stats::setNames(integer(nrow(scenarios)), scenarios$scenario_id)
  for (i in seq_len(nrow(scenarios))) {
    scenario <- scenarios[i]
    id <- scenario$scenario_id[[1L]]
    path <- file.path(checkpoint_dir, paste0(id, ".rds"))
    if (!file.exists(path)) {
      if (!is.null(manifest_counts) && manifest_counts[[id]] > 0L)
        stop("Manifest records completed replicates but checkpoint is missing: ", id)
      checkpoints[id] <- list(NULL)
      next
    }
    checkpoint <- tryCatch(readRDS(path), error = function(e)
      stop("Cannot read Gamma checkpoint ", id, ": ", conditionMessage(e)))
    valid <- tryCatch(gamma_mc_validate_checkpoint(checkpoint, scenario, signature,
      config, n_replicates, schema_version), error = function(e)
        stop("Invalid Gamma checkpoint ", id, ": ", conditionMessage(e)))
    if (!is.null(manifest_counts) && manifest_counts[[id]] > length(valid$completed))
      stop("Manifest claims more completed Gamma replicates than its checkpoint: ", id)
    checkpoints[[id]] <- valid
    completed_counts[[id]] <- length(valid$completed)
  }
  list(checkpoints = checkpoints, completed_by_scenario = completed_counts)
}

gamma_mc_validate_partial_results <- function(path, checkpoint_results) {
  if (!file.exists(path)) return(invisible(TRUE))
  partial <- tryCatch(data.table::as.data.table(readRDS(path)), error = function(e)
    stop("Cannot read partial Gamma results: ", conditionMessage(e)))
  if (!identical(names(partial), gamma_mc_result_columns) ||
      anyDuplicated(partial, by = c("scenario_id", "replicate_id", "method", "estimand")))
    stop("partial_results.rds has an invalid schema or duplicate records")
  keys <- unique(partial[, .(scenario_id, replicate_id)])
  matched <- checkpoint_results[keys, on = c("scenario_id", "replicate_id"), nomatch = 0L]
  if (!gamma_mc_equal_results(partial, matched))
    stop("partial_results.rds is not an exact subset of validated checkpoints")
  invisible(TRUE)
}

gamma_mc_validate_run_spec <- function(seed, n_replicates, config, methods,
                                       checkpoint_dir, run_type) {
  run_type <- match.arg(run_type, c("pilot", "test", "definitive"))
  if (length(seed) != 1L || !is.numeric(seed) || !is.finite(seed) ||
      seed != floor(seed) || seed != 20261208L)
    stop("Approved Gamma master seed is 20261208L")
  if (missing(n_replicates) || is.null(n_replicates))
    n_replicates <- switch(run_type, pilot = 20L, test = 2L, definitive = 2000L)
  if (length(n_replicates) != 1L || !is.numeric(n_replicates) ||
      !is.finite(n_replicates) || n_replicates < 1L || n_replicates != floor(n_replicates))
    stop("n_replicates must be one positive integer")
  if (!identical(methods, gamma_mc_methods)) stop("All seven approved methods must be included")
  definitive <- run_type == "definitive"
  validate_gamma_mc_config(config, approved_design = run_type %in% c("pilot", "definitive"))
  if (definitive && n_replicates != 2000L)
    stop("Definitive mode is fixed at 2,000 replicates per scenario")
  if (run_type == "pilot" && n_replicates != 20L)
    stop("Pilot mode is fixed at 20 replicates per scenario")
  if (run_type == "test" && n_replicates > 2L)
    stop("Test runs are limited to two replicates")
  if (!is.character(checkpoint_dir) || length(checkpoint_dir) != 1L ||
      is.na(checkpoint_dir) || !nzchar(checkpoint_dir))
    stop("checkpoint_dir must be one non-empty path")
  if (run_type %in% c("pilot", "definitive")) {
    normalized <- gamma_mc_validate_output_path(checkpoint_dir, run_type)
  } else {
    normalized <- normalizePath(checkpoint_dir, winslash = "/", mustWork = FALSE)
  }
  if (run_type == "test") {
    temp_root <- normalizePath(tempdir(), winslash = "/", mustWork = TRUE)
    results_root <- normalizePath("results", winslash = "/", mustWork = TRUE)
    if (!grepl("gamma-mc-test", normalized, fixed = TRUE) ||
        !startsWith(normalized, paste0(temp_root, "/")) ||
        startsWith(normalized, paste0(results_root, "/")) ||
        normalized %in% c(normalizePath("results/pilot_gamma_monte_carlo_gamma_quantile_loq_seed_20261208",
          winslash = "/", mustWork = FALSE), normalizePath(
          "results/gamma_monte_carlo_lognormal_misspecification_seed_20261208",
          winslash = "/", mustWork = FALSE)))
      stop("Test runs require an isolated gamma-mc-test directory under tempdir()")
  }
  schema_version <- gamma_mc_checkpoint_schema_version
  if (schema_version >= 2L && !requireNamespace("openssl", quietly = TRUE))
    stop("Package openssl is required for schema-2 Gamma checkpoint integrity")
  list(run_type = run_type, n_replicates = as.integer(n_replicates),
    checkpoint_dir = normalized, schema_version = schema_version,
    manifest_schema_version = if (schema_version == 1L) 1L else gamma_mc_manifest_schema_version,
    integrity_algorithm = if (schema_version >= 2L) gamma_mc_integrity_algorithm else NA_character_)
}

gamma_mc_equal_results <- function(x, y) {
  x <- data.table::as.data.table(data.table::copy(x))
  y <- data.table::as.data.table(data.table::copy(y))
  key_cols <- c("scenario_index", "replicate_id", "method", "estimand")
  if (nrow(x)) data.table::setorderv(x, key_cols)
  if (nrow(y)) data.table::setorderv(y, key_cols)
  isTRUE(all.equal(as.data.frame(x), as.data.frame(y), check.attributes = FALSE, tolerance = 0))
}

gamma_mc_validate_directory_entries <- function(entries, scenarios, has_manifest) {
  expected_files <- c(paste0(scenarios$scenario_id, ".rds"),
    "results.rds", "partial_results.rds", "run_manifest.rds")
  unexpected <- setdiff(entries, expected_files)
  if (length(unexpected))
    stop("Gamma output directory contains unrelated files; refusing to overwrite: ",
      paste(unexpected, collapse = ", "))
  if (!isTRUE(has_manifest) && length(entries))
    stop("Gamma output directory is non-empty without a compatible resumable manifest")
  invisible(TRUE)
}

gamma_mc_finalize_run <- function(checkpoint_dir, results, checkpoint_results,
                                  manifest, complete, save_fn = primary_mc_atomic_save,
                                  read_fn = readRDS, unlink_fn = unlink,
                                  exists_fn = file.exists) {
  manifest$complete <- FALSE
  if (!gamma_mc_equal_results(results, checkpoint_results))
    stop("Aggregated Gamma results differ from validated checkpoints; manifest remains incomplete")
  final_results_path <- file.path(checkpoint_dir, "results.rds")
  partial_results_path <- file.path(checkpoint_dir, "partial_results.rds")
  manifest_path <- file.path(checkpoint_dir, "run_manifest.rds")
  if (isTRUE(complete)) {
    save_fn(results, final_results_path)
    saved_results <- tryCatch(read_fn(final_results_path), error = function(e) e)
    if (inherits(saved_results, "error") || !gamma_mc_equal_results(saved_results, results) ||
        !gamma_mc_equal_results(saved_results, checkpoint_results))
      stop("Definitive Gamma results could not be verified against checkpoints; manifest remains incomplete")
    if (exists_fn(partial_results_path)) {
      removal_status <- unlink_fn(partial_results_path)
      if (!identical(removal_status, 0L) || exists_fn(partial_results_path))
        stop("Final Gamma results were verified, but partial_results.rds could not be removed; manifest remains incomplete")
    }
  } else {
    save_fn(results, partial_results_path)
    if (!exists_fn(partial_results_path))
      stop("Partial Gamma results were not saved; manifest remains incomplete")
  }
  manifest$complete <- isTRUE(complete)
  manifest$updated_at_utc <- format(Sys.time(), tz = "UTC", usetz = TRUE)
  save_fn(manifest, manifest_path)
  invisible(manifest)
}

run_gamma_monte_carlo <- function(seed = 20261208L, n_replicates = NULL,
                                  config = gamma_mc_config, methods = gamma_mc_methods,
                                  checkpoint_dir, run_type = c("pilot", "test", "definitive"),
                                  checkpoint_every = 5L, resume = TRUE,
                                  max_new_replicates = Inf) {
  run_type <- match.arg(run_type)
  if (missing(checkpoint_dir)) stop("checkpoint_dir is required for every Gamma run type")
  spec <- gamma_mc_validate_run_spec(seed, n_replicates, config, methods,
    checkpoint_dir, run_type)
  run_type <- spec$run_type
  n_replicates <- spec$n_replicates
  checkpoint_dir <- spec$checkpoint_dir
  schema_version <- spec$schema_version
  if (length(checkpoint_every) != 1L || !is.finite(checkpoint_every) ||
      checkpoint_every < 1L || checkpoint_every != floor(checkpoint_every))
    stop("checkpoint_every must be a positive integer")
  valid_max_new <- length(max_new_replicates) == 1L && is.numeric(max_new_replicates) &&
    ((is.finite(max_new_replicates) && max_new_replicates >= 0 &&
      max_new_replicates == floor(max_new_replicates)) ||
      (is.infinite(max_new_replicates) && max_new_replicates > 0))
  if (!valid_max_new) stop("max_new_replicates must be a non-negative integer or Inf")
  if (!is.logical(resume) || length(resume) != 1L || is.na(resume))
    stop("resume must be TRUE or FALSE")

  old_rng_kind <- RNGkind()
  had_seed <- exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  if (had_seed) old_rng_seed <- get(".Random.seed", envir = .GlobalEnv)
  on.exit({
    do.call(RNGkind, as.list(old_rng_kind))
    if (had_seed) assign(".Random.seed", old_rng_seed, envir = .GlobalEnv) else
      if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) rm(".Random.seed", envir = .GlobalEnv)
  }, add = TRUE)

  n_replicates <- as.integer(n_replicates)
  checkpoint_every <- as.integer(checkpoint_every)
  scenarios <- gamma_mc_scenarios(config)
  signature <- gamma_mc_signature(config, n_replicates, seed, methods, run_type, schema_version)
  manifest_path <- file.path(checkpoint_dir, "run_manifest.rds")
  if (!dir.exists(checkpoint_dir) && !dir.create(checkpoint_dir, recursive = TRUE))
    stop("Cannot create Gamma checkpoint directory")
  entries <- setdiff(list.files(checkpoint_dir, all.files = TRUE, no.. = TRUE), ".gitkeep")

  manifest <- list(manifest_schema_version = spec$manifest_schema_version,
    checkpoint_schema_version = schema_version,
    integrity_algorithm = spec$integrity_algorithm,
    signature = signature, config = config, methods = methods, seed = as.integer(seed),
    run_type = run_type, inference = FALSE, package_versions = signature$package_versions,
    R_version = signature$R_version, source_md5 = signature$source_md5,
    seed_scheme = signature$seed_scheme, git_commit = tryCatch(
      system2("git", "rev-parse HEAD", stdout = TRUE, stderr = FALSE)[[1L]],
      error = function(e) NA_character_),
    started_at_utc = format(Sys.time(), tz = "UTC", usetz = TRUE),
    completed_by_scenario = stats::setNames(integer(nrow(scenarios)), scenarios$scenario_id),
    total_completed_replicates = 0L,
    complete = FALSE)
  previous <- NULL
  if (file.exists(manifest_path)) {
    if (!isTRUE(resume)) stop("Gamma run manifest exists; refusing to overwrite without resume=TRUE")
    previous <- tryCatch(readRDS(manifest_path), error = function(e)
      stop("Cannot read Gamma run manifest: ", conditionMessage(e)))
    gamma_mc_assert_resumable_manifest(previous, run_type)
    gamma_mc_validate_manifest(previous, spec, signature, scenarios, n_replicates)
  }
  gamma_mc_validate_directory_entries(entries, scenarios, !is.null(previous))

  # Preflight every checkpoint and aggregate before writing any existing artifact.
  if (is.null(previous) && length(entries))
    stop("Gamma output directory has artifacts but no resumable manifest")
  if (is.null(previous) && (file.exists(file.path(checkpoint_dir, "results.rds")) ||
      file.exists(file.path(checkpoint_dir, "partial_results.rds"))))
    stop("Gamma result artifact exists without a resumable manifest")
  preflight <- gamma_mc_validate_checkpoint_set(checkpoint_dir, scenarios, signature,
    config, n_replicates, schema_version,
    manifest_counts = if (is.null(previous)) NULL else previous$completed_by_scenario)
  checkpoint_parts <- lapply(scenarios$scenario_id, function(id) {
    checkpoint <- preflight$checkpoints[[id]]
    if (is.null(checkpoint)) {
      empty <- stats::setNames(rep(list(logical()), length(gamma_mc_result_columns)), gamma_mc_result_columns)
      return(data.table::as.data.table(empty))
    }
    checkpoint$results
  })
  names(checkpoint_parts) <- scenarios$scenario_id
  checkpoint_results <- data.table::rbindlist(checkpoint_parts, use.names = TRUE, fill = TRUE)
  if (nrow(checkpoint_results)) data.table::setorderv(checkpoint_results,
    c("scenario_index", "replicate_id", "method", "estimand"))
  actual_counts <- preflight$completed_by_scenario
  if (!is.null(previous) && any(previous$completed_by_scenario > actual_counts))
    stop("Gamma manifest claims completed replicates absent from validated checkpoints")

  results_path <- file.path(checkpoint_dir, "results.rds")
  partial_path <- file.path(checkpoint_dir, "partial_results.rds")
  final_results_exist <- file.exists(results_path)
  all_checkpoints_complete <- all(actual_counts == n_replicates)
  if (isTRUE(previous$complete)) {
    if (!all_checkpoints_complete || !final_results_exist || file.exists(partial_path) ||
        !setequal(list.files(checkpoint_dir, pattern = "\\.rds$"),
          c(paste0(scenarios$scenario_id, ".rds"), "results.rds", "run_manifest.rds")))
      stop("Completed Gamma run has missing or unexpected artifacts")
    results <- tryCatch(data.table::as.data.table(readRDS(results_path)), error = function(e)
      stop("Cannot read completed Gamma results: ", conditionMessage(e)))
    counts <- stats::setNames(vapply(scenarios$scenario_id, function(id)
      data.table::uniqueN(results[scenario_id == id, replicate_id]), integer(1)), scenarios$scenario_id)
    if (!gamma_mc_equal_results(results, checkpoint_results) ||
        !identical(counts, previous$completed_by_scenario) ||
        sum(counts) != 6L * n_replicates ||
        !identical(previous$total_completed_replicates, 6L * n_replicates))
      stop("Completed Gamma results, checkpoints, and manifest do not reconcile")
    return(structure(list(results = results, manifest = previous, complete = TRUE),
      class = "gamma_monte_carlo_run"))
  }
  if (final_results_exist) {
    if (!all_checkpoints_complete)
      stop("results.rds exists for an incomplete run; refusing to overwrite")
    existing_results <- tryCatch(data.table::as.data.table(readRDS(results_path)), error = function(e)
      stop("Cannot read existing Gamma results: ", conditionMessage(e)))
    if (!gamma_mc_equal_results(existing_results, checkpoint_results))
      stop("Existing results.rds differs from validated checkpoints; refusing to overwrite")
  }
  gamma_mc_validate_partial_results(partial_path, checkpoint_results)

  if (is.null(previous)) {
    manifest$updated_at_utc <- format(Sys.time(), tz = "UTC", usetz = TRUE)
  } else {
    # Keep compatible diagnostic fields while refreshing only derived run state.
    manifest <- previous
    manifest$completed_by_scenario <- actual_counts
    manifest$total_completed_replicates <- sum(actual_counts)
    manifest$complete <- FALSE
    manifest$updated_at_utc <- format(Sys.time(), tz = "UTC", usetz = TRUE)
  }
  primary_mc_atomic_save(manifest, manifest_path)

  new_reps <- 0L; stopped_early <- FALSE
  for (i in seq_len(nrow(scenarios))) {
    scenario <- scenarios[i]; id <- scenario$scenario_id[[1L]]
    checkpoint_path <- file.path(checkpoint_dir, paste0(id, ".rds"))
    results <- data.table::as.data.table(stats::setNames(
      rep(list(logical()), length(gamma_mc_result_columns)), gamma_mc_result_columns))
    record_hashes <- data.table::data.table(replicate_id = integer(), sha256 = character())
    existing_checkpoint <- preflight$checkpoints[[id]]
    if (!is.null(existing_checkpoint)) {
      if (!isTRUE(resume)) stop("Gamma checkpoint exists; refusing to overwrite without resume=TRUE")
      results <- existing_checkpoint$results
      completed <- existing_checkpoint$completed
      if (schema_version >= 2L) record_hashes <- data.table::as.data.table(existing_checkpoint$record_hashes)
      prior_count <- manifest$completed_by_scenario[[id]]
      if (length(prior_count) != 1L || prior_count > length(completed))
        stop("Manifest claims more completed Gamma replicates than its checkpoint: ", id)
    } else {
      completed <- integer()
      prior_count <- manifest$completed_by_scenario[[id]]
      if (prior_count > 0L)
        stop("Manifest records completed replicates but checkpoint is missing: ", id)
    }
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
      if (!identical(names(rows), gamma_mc_result_columns))
        stop("New Gamma replication rows do not match the checkpoint schema")
      if (schema_version >= 2L) {
        record_hashes <- data.table::rbindlist(list(record_hashes,
          data.table::data.table(replicate_id = as.integer(replicate_id),
            sha256 = gamma_mc_record_sha256(rows, id, replicate_id, config))), use.names = TRUE)
        data.table::setorderv(record_hashes, "replicate_id")
      }
      results <- data.table::rbindlist(list(results, rows), use.names = TRUE, fill = TRUE)
      completed <- c(completed, replicate_id)
      pending_new <- pending_new + 1L; new_reps <- new_reps + 1L
      if (pending_new %% checkpoint_every == 0L) {
        checkpoint_object <- list(signature = signature, scenario_id = id, results = results,
          saved_at_utc = format(Sys.time(), tz = "UTC", usetz = TRUE))
        if (schema_version >= 2L) {
          checkpoint_object$schema_version <- schema_version
          checkpoint_object$integrity_algorithm <- gamma_mc_integrity_algorithm
          checkpoint_object$record_hashes <- record_hashes
        }
        primary_mc_atomic_save(checkpoint_object, checkpoint_path)
      }
      if (new_reps >= max_new_replicates) { stopped_early <- TRUE; break }
    }
    if (pending_new > 0L || !file.exists(checkpoint_path)) {
      checkpoint_object <- list(signature = signature, scenario_id = id, results = results,
        saved_at_utc = format(Sys.time(), tz = "UTC", usetz = TRUE))
      if (schema_version >= 2L) {
        checkpoint_object$schema_version <- schema_version
        checkpoint_object$integrity_algorithm <- gamma_mc_integrity_algorithm
        checkpoint_object$record_hashes <- record_hashes
      }
      primary_mc_atomic_save(checkpoint_object, checkpoint_path)
    }
    manifest$completed_by_scenario[[id]] <- length(unique(completed))
    manifest$total_completed_replicates <- sum(manifest$completed_by_scenario)
    manifest$updated_at_utc <- format(Sys.time(), tz = "UTC", usetz = TRUE)
    manifest$complete <- FALSE
    primary_mc_atomic_save(manifest, manifest_path)
    if (stopped_early) break
  }

  # Re-read and validate persisted checkpoints before building either aggregate.
  checkpoint_parts <- vector("list", nrow(scenarios))
  for (i in seq_len(nrow(scenarios))) {
    scenario <- scenarios[i]; id <- scenario$scenario_id[[1L]]
    path <- file.path(checkpoint_dir, paste0(id, ".rds"))
    if (!file.exists(path)) {
      checkpoint_parts[[i]] <- data.table::as.data.table(stats::setNames(
        rep(list(logical()), length(gamma_mc_result_columns)), gamma_mc_result_columns))
      next
    }
    checkpoint <- readRDS(path)
    valid <- gamma_mc_validate_checkpoint(checkpoint, scenario, signature, config,
      n_replicates, schema_version)
    checkpoint_parts[[i]] <- valid$results
  }
  checkpoint_results <- data.table::rbindlist(checkpoint_parts, use.names = TRUE, fill = TRUE)
  if (nrow(checkpoint_results)) data.table::setorderv(checkpoint_results,
    c("scenario_index", "replicate_id", "method", "estimand"))
  completed_by_scenario <- stats::setNames(vapply(scenarios$scenario_id, function(id) {
    data.table::uniqueN(checkpoint_results[scenario_id == id, replicate_id])
  }, integer(1)), scenarios$scenario_id)
  complete <- all(completed_by_scenario == n_replicates)
  if (complete && any(vapply(scenarios$scenario_id, function(id) {
      ids <- sort(unique(checkpoint_results[scenario_id == id, replicate_id]))
      !identical(as.integer(ids), seq_len(n_replicates))
    }, logical(1)))) stop("Gamma run has incomplete or out-of-range replicate coverage")
  manifest$completed_by_scenario <- completed_by_scenario
  manifest$total_completed_replicates <- sum(completed_by_scenario)
  manifest$complete <- FALSE
  manifest$updated_at_utc <- format(Sys.time(), tz = "UTC", usetz = TRUE)

  # If interruption occurred after results.rds was saved but before the final
  # manifest update, adopt it only after exact checkpoint reconciliation.
  final_results_path <- file.path(checkpoint_dir, "results.rds")
  if (file.exists(final_results_path)) {
    if (!complete) stop("results.rds exists for an incomplete run; refusing to overwrite")
    existing_results <- data.table::as.data.table(readRDS(final_results_path))
    if (!gamma_mc_equal_results(existing_results, checkpoint_results))
      stop("Existing results.rds differs from validated checkpoints; refusing to overwrite")
  }
  results <- checkpoint_results
  manifest <- gamma_mc_finalize_run(checkpoint_dir, results, checkpoint_results,
    manifest, complete)
  structure(list(results = results, manifest = manifest, complete = complete),
    class = "gamma_monte_carlo_run")
}
