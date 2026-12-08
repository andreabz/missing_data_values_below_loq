# Reproducible checks for the Gamma simulation path. Run from repository root:
# Rscript tests/manual/test_gamma_monte_carlo.R
if (!file.exists("R/00_config.R")) stop("Run from the repository root")
for (file in c("R/00_config.R", "R/01_generate_sample.R", "R/02_method_results.R",
               "R/03_methods_simple.R", "R/04_method_ros.R", "R/05_method_mle.R",
               "R/06_method_reverse_km.R", "R/07_inference.R", "R/08_single_replication.R",
               "R/09_evaluation.R", "R/12_primary_monte_carlo.R", "R/15_gamma_monte_carlo.R"))
  source(file)
source("R/17_analyze_gamma_monte_carlo.R")

quantile_state <- reverse_km_quantile_status(
  probs = c(.05, .20, .30, .50), estimates = c(q0.05 = NA, q0.2 = 2, q0.3 = NA, q0.5 = NA),
  p_cen = .10, quantile_errors = c(q0.3 = "synthetic quantile error"))
stopifnot(identical(unname(quantile_state), c("not_estimable_in_sample", "success",
  "computational_failure", "not_returned")))

# Metric formulas, partial estimates, failures, and positive-denominator rules.
metric_fixture <- data.table::data.table(
  scenario_id = "synthetic", sample_size = 30L, loq_name = "test", loq = 1,
  theoretical_censoring_probability = .2, replicate_id = 1:4,
  method = "substitute_zero", estimand = "mean", probability = NA_real_,
  estimate = c(2, 4, NA_real_, 10), sample_truth = c(1, 2, 2, 5),
  population_target = c(1, 2, 2, 4), estimand_status = c("success", "partial", "success", "success"),
  estimate_status = c("success", "partial", "success", "failed"),
  method_eval_status = c("success", "partial", "success", "failed"),
  error_message = NA_character_, warnings = c(NA_character_, NA_character_, NA_character_, "test warning"),
  error_vs_sample_truth = c(1, 2, NA_real_, 5), error_vs_population = c(1, 2, NA_real_, 6))
sample_metrics_fixture <- gamma_mc_metric_summary(metric_fixture, "sample_truth")
population_metrics_fixture <- gamma_mc_metric_summary(metric_fixture, "population")
availability_fixture <- gamma_mc_availability_summary(metric_fixture)
stopifnot(sample_metrics_fixture$n_metric == 2L,
  abs(sample_metrics_fixture$error_mean - 1.5) < 1e-12,
  abs(sample_metrics_fixture$error_median - 1.5) < 1e-12,
  abs(sample_metrics_fixture$rmse - sqrt(2.5)) < 1e-12,
  abs(sample_metrics_fixture$error_sd - sqrt(.5)) < 1e-12,
  sample_metrics_fixture$n_relative == 2L,
  sample_metrics_fixture$relative_mean == 1,
  population_metrics_fixture$error_mean == 1.5,
  abs(population_metrics_fixture$rmse - sqrt(2.5)) < 1e-12,
  availability_fixture$n_expected == 4L, availability_fixture$n_finite == 3L,
  availability_fixture$n_usable == 2L, availability_fixture$n_finite_excluded == 1L,
  availability_fixture$n_nonfinite == 1L, availability_fixture$n_warnings == 1L)
zero_reference_fixture <- data.table::copy(metric_fixture[1L])
zero_reference_fixture[, `:=`(replicate_id = 5L, estimate = 1, sample_truth = 0,
  population_target = 0, error_vs_sample_truth = 1, error_vs_population = 1)]
zero_reference_metrics <- gamma_mc_metric_summary(
  data.table::rbindlist(list(metric_fixture, zero_reference_fixture)), "sample_truth")
stopifnot(zero_reference_metrics$n_metric == 3L,
  zero_reference_metrics$n_relative == 2L,
  zero_reference_metrics$n_relative_not_calculable == 1L)

reverse_status_fixture <- data.table::data.table(
  method = rep("reverse_km", 4L), probability = c(.025, .5, .9, .975),
  theoretical_censoring_probability = rep(.3, 4L), observed_censoring_proportion = c(.4, .55, .4, .4),
  estimate = c(9, NA_real_, NA_real_, 5), estimand_status = c(
    "theoretically_non_identifiable", "not_estimable_in_sample", "computational_failure", "success"),
  estimate_status = c("partial", "partial", "partial", "partial"),
  method_eval_status = c("partial", "partial", "partial", "partial"),
  error_message = c(NA_character_, NA_character_, "quantile error", NA_character_))
stopifnot(identical(gamma_mc_usable(reverse_status_fixture), c(FALSE, FALSE, FALSE, TRUE)))

k <- 1 / (exp(1) - 1)
theta <- sqrt(exp(1)) * (exp(1) - 1)
ln_mean <- exp(0.5)
ln_variance <- (exp(1) - 1) * exp(1)
stopifnot(abs(k * theta - ln_mean) < 1e-12,
  abs(k * theta^2 - ln_variance) < 1e-12,
  abs(sqrt(k * theta^2) - 2.1611974159) < 1e-9,
  abs(1 / sqrt(k) - 1.3108324944) < 1e-9)

loqs <- stats::qlnorm(c(.10, .40), meanlog = 0, sdlog = 1)
gamma_p <- stats::pgamma(loqs, shape = k, scale = theta)
stopifnot(max(abs(loqs - c(.2776062418520098, .7761984141563507))) < 1e-14,
  max(abs(gamma_p - c(.2800589326, .4789271309))) < 1e-10,
  max(abs(stats::qgamma(c(.025,.1,.5,.9,.975), k, scale = theta) -
    c(.0041137546,.0449464716,.8484507269,4.3173808128,7.7307220696))) < 1e-9)

set.seed(61208L)
large <- generate_gamma_left_censored_sample(100000L, loqs[[1L]], shape = k, scale = theta)
stopifnot(abs(mean(large$truth) - k * theta) < .02,
  abs(stats::var(large$truth) - k * theta^2) < .12,
  abs(large$metadata$theoretical_censoring_probability - gamma_p[[1L]]) < 1e-14,
  abs(large$metadata$observed_censoring_proportion - gamma_p[[1L]]) < .01)

rep_seed <- primary_mc_replicate_seed(20261208L, 1L, 1L)
set.seed(rep_seed); sample_a <- generate_gamma_left_censored_sample(80L, loqs[[1L]])
set.seed(rep_seed); sample_b <- generate_gamma_left_censored_sample(80L, loqs[[1L]])
stopifnot(identical(sample_a, sample_b))
replication <- run_single_replication(sample_a, replicate_id = 1L,
  methods = gamma_mc_methods, inference = FALSE)
stopifnot(identical(names(replication$methods), gamma_mc_methods),
  identical(replication$observed, as.data.frame(sample_a$observed)),
  all(vapply(replication$methods, function(x) x$n == 80L &&
    identical(unname(x$loq), unname(loqs[[1L]])), logical(1))),
  is.finite(replication$methods$mle_lognormal$parameters$meanlog),
  is.finite(replication$methods$mle_lognormal$parameters$sdlog),
  grepl('dist = "lognormal"', paste(deparse(body(apply_mle_method)), collapse = " "), fixed = TRUE),
  grepl('forwardT = "log"', paste(deparse(body(apply_ros_method)), collapse = " "), fixed = TRUE),
  grepl('reverseT = "exp"', paste(deparse(body(apply_ros_method)), collapse = " "), fixed = TRUE),
  all(vapply(replication$methods, function(x) identical(x$inference$status,
    if (x$method == "reverse_km") "non_identifiable" else "not_implemented"), logical(1))))

evaluation <- evaluate_replication(replication, sample_a$truth,
  population_parameters = gamma_mc_config$population_parameters)
scenario <- gamma_mc_scenarios()[1L]
rows <- gamma_mc_result_rows(replication, evaluation, sample_a, scenario,
  1L, rep_seed, gamma_mc_config)
stopifnot(nrow(rows) == 30L,
  all(abs(rows[method == "mle_lognormal" & estimand == "mean", population_target] -
    gamma_mc_config$population_parameters$mean) < 1e-12),
  rows[method == "reverse_km" & estimand == "q0.1", estimand_status] ==
    "theoretically_non_identifiable",
  abs(rows[method == "reverse_km" & estimand == "q0.5", population_target] -
    stats::qgamma(.5, k, scale = theta)) < 1e-12,
  all(rows[inference_enabled == FALSE, is.na(interval_lower) & is.na(ucl95)]))

finite_nonid_replication <- replication
finite_nonid_replication$methods$reverse_km$estimates$quantiles[["q0.1"]] <- 9
finite_nonid_rows <- gamma_mc_result_rows(finite_nonid_replication, evaluation,
  sample_a, scenario, 1L, rep_seed, gamma_mc_config)
finite_nonid <- finite_nonid_rows[method == "reverse_km" & estimand == "q0.1"]
stopifnot(is.finite(finite_nonid$estimate),
  identical(finite_nonid$estimand_status, "theoretically_non_identifiable"))

quantile_failure_replication <- replication
quantile_failure_result <- quantile_failure_replication$methods$reverse_km
quantile_failure_result$estimates$quantiles[["q0.5"]] <- NA_real_
quantile_failure_result$details$quantile_status[["q0.5"]] <- "computational_failure"
quantile_failure_result$details$quantile_errors["q0.5"] <- "synthetic q0.5 failure"
quantile_failure_result$estimate_status <- "partial"
quantile_failure_result$error <- "q0.5: synthetic q0.5 failure"
quantile_failure_replication$methods$reverse_km <- quantile_failure_result
quantile_failure_evaluation <- evaluation
quantile_failure_evaluation$methods$reverse_km$estimate_status <- "partial"
quantile_failure_rows <- gamma_mc_result_rows(quantile_failure_replication,
  quantile_failure_evaluation, sample_a, scenario, 1L, rep_seed, gamma_mc_config)
quantile_failure_row <- quantile_failure_rows[method == "reverse_km" & estimand == "q0.5"]
other_quantile_row <- quantile_failure_rows[method == "reverse_km" & estimand == "q0.9"]
stopifnot(identical(quantile_failure_row$estimand_status, "computational_failure"),
  identical(quantile_failure_row$error_message, "synthetic q0.5 failure"),
  is.na(other_quantile_row$error_message), is.na(quantile_failure_row$error_vs_population))

# No-censoring and all-censored boundaries must be represented without aborting.
no_censor <- data.frame(value = seq(2, 20, length.out = 30), censored = FALSE,
  loq = rep(1, 30))
all_censor <- data.frame(value = rep(1, 30), censored = TRUE, loq = rep(1, 30))
no_censor_run <- run_single_replication(list(observed = no_censor,
  truth = no_censor$value, metadata = list(n_censored = 0L,
    observed_censoring_proportion = 0)), methods = gamma_mc_methods, inference = FALSE)
all_censor_run <- run_single_replication(list(observed = all_censor,
  truth = all_censor$value / 2, metadata = list(n_censored = 30L,
    observed_censoring_proportion = 1)), methods = gamma_mc_methods, inference = FALSE)
stopifnot(no_censor_run$methods$mle_lognormal$estimate_status %in% c("success", "failed"),
  all_censor_run$methods$reverse_km$estimate_status %in% c("non_identifiable", "partial", "failed"),
  all_censor_run$methods$mle_lognormal$estimate_status %in% c("non_identifiable", "not_applicable", "failed"))

# Exercise interruption/resume in a unique temporary directory, never in results/.
local({
  root <- tempfile("gamma-mc-test-"); dir.create(root)
  on.exit(unlink(root, recursive = TRUE), add = TRUE)
  path <- file.path(root, "gamma-mc-test-output")
  partial <- run_gamma_monte_carlo(seed = 20261208L, n_replicates = 2L,
    config = gamma_mc_config, methods = gamma_mc_methods, checkpoint_dir = path,
    run_type = "test", checkpoint_every = 1L, max_new_replicates = 3L)
  stopifnot(!partial$complete, nrow(partial$results) == 90L,
    partial$manifest$total_completed_replicates == 3L,
    file.exists(file.path(path, "partial_results.rds")),
    !file.exists(file.path(path, "results.rds")))
  resumed <- run_gamma_monte_carlo(seed = 20261208L, n_replicates = 2L,
    config = gamma_mc_config, methods = gamma_mc_methods, checkpoint_dir = path,
    run_type = "test", checkpoint_every = 1L, resume = TRUE)
  stopifnot(resumed$complete, nrow(resumed$results) == 360L,
    !anyDuplicated(resumed$results, by = c("scenario_id", "replicate_id", "method", "estimand")),
    file.exists(file.path(path, "results.rds")),
    isTRUE(all.equal(as.data.frame(readRDS(file.path(path, "results.rds"))),
      as.data.frame(resumed$results), check.attributes = TRUE, tolerance = 0)),
    !file.exists(file.path(path, "partial_results.rds")))
  checkpoint_files <- paste0(gamma_mc_scenarios()$scenario_id, ".rds")
  stopifnot(setequal(list.files(path, pattern = "\\.rds$"),
      c(checkpoint_files, "results.rds", "run_manifest.rds")),
    resumed$manifest$complete,
    all(resumed$manifest$completed_by_scenario == 2L))
  checkpoint_results <- vector("list", length(checkpoint_files))
  names(checkpoint_results) <- gamma_mc_scenarios()$scenario_id
  for (scenario_id in names(checkpoint_results)) {
    checkpoint <- readRDS(file.path(path, paste0(scenario_id, ".rds")))
    checkpoint_results[[scenario_id]] <- checkpoint$results
    stopifnot(identical(checkpoint$signature, resumed$manifest$signature),
      identical(checkpoint$scenario_id, scenario_id), nrow(checkpoint$results) == 60L,
      identical(sort(unique(checkpoint$results$replicate_id)), 1:2))
  }
  checkpoint_combined <- data.table::rbindlist(checkpoint_results, use.names = TRUE, fill = TRUE)
  data.table::setorderv(checkpoint_combined,
    c("scenario_index", "replicate_id", "method", "estimand"))
  combined_sorted <- data.table::copy(resumed$results)
  data.table::setorderv(combined_sorted,
    c("scenario_index", "replicate_id", "method", "estimand"))
  stopifnot(isTRUE(all.equal(as.data.frame(checkpoint_combined),
    as.data.frame(combined_sorted), check.attributes = FALSE, tolerance = 0)))
  validator_output <- system2("Rscript",
    c("R/16_validate_gamma_monte_carlo.R", "--results-dir", path),
    stdout = TRUE, stderr = TRUE)
  validator_status <- attr(validator_output, "status")
  if (is.null(validator_status)) validator_status <- 0L
  stopifnot(validator_status == 0L,
    any(grepl("Validazione Gamma superata", validator_output, fixed = TRUE)))

  run_validator_fixture <- function(label, selector, mutate_row, expected_status) {
    fixture_dir <- file.path(root, paste0("gamma-mc-test-validator-", label))
    dir.create(fixture_dir)
    fixture_files <- list.files(path, pattern = "\\.rds$", full.names = TRUE)
    stopifnot(length(fixture_files) == 8L, all(file.copy(fixture_files, fixture_dir)))
    combined_path <- file.path(fixture_dir, "results.rds")
    combined_fixture <- data.table::as.data.table(readRDS(combined_path))
    combined_index <- selector(combined_fixture)
    stopifnot(length(combined_index) == 1L)
    target <- combined_fixture[combined_index]
    mutate_row(combined_fixture, combined_index)
    saveRDS(combined_fixture, combined_path)

    scenario_id <- target$scenario_id[[1L]]
    checkpoint_path <- file.path(fixture_dir, paste0(scenario_id, ".rds"))
    checkpoint <- readRDS(checkpoint_path)
    checkpoint_fixture <- data.table::as.data.table(checkpoint$results)
    checkpoint_index <- which(checkpoint_fixture$replicate_id == target$replicate_id[[1L]] &
      checkpoint_fixture$method == target$method[[1L]] &
      checkpoint_fixture$estimand == target$estimand[[1L]])
    stopifnot(length(checkpoint_index) == 1L)
    mutate_row(checkpoint_fixture, checkpoint_index)
    checkpoint$results <- checkpoint_fixture
    saveRDS(checkpoint, checkpoint_path)

    output <- suppressWarnings(system2("Rscript",
      c("R/16_validate_gamma_monte_carlo.R", "--results-dir", fixture_dir),
      stdout = TRUE, stderr = TRUE))
    status <- attr(output, "status")
    if (is.null(status)) status <- 0L
    stopifnot(status == expected_status,
      if (expected_status == 0L)
        any(grepl("Validazione Gamma superata", output, fixed = TRUE)) else
        any(grepl("Pilot non validato", output, fixed = TRUE)))
    if (label %in% c("success-warning", "error-with-warning"))
      stopifnot(any(grepl("warning registrati= 1", output, fixed = TRUE)),
        any(grepl("Warning non fatali conteggiati separatamente", output, fixed = TRUE)))
    if (label == "error-with-warning")
      stopifnot(any(grepl("Errori e fallimenti inattesi", output, fixed = TRUE)),
        any(grepl("record con fallimento/messaggio di errore= 1", output, fixed = TRUE)))
    invisible(output)
  }
  run_validator_fixture("finite-nonid", function(x) which(x$method == "reverse_km" &
      x$estimand == "q0.1" & x$estimand_status == "theoretically_non_identifiable" &
      is.finite(x$sample_truth) & is.finite(x$population_target))[1L],
    function(x, i) x[i, `:=`(estimate = 9, error_vs_sample_truth = NA_real_,
      error_vs_population = NA_real_)], expected_status = 0L)
  run_validator_fixture("success-warning", function(x) which(x$method == "reverse_km" &
      x$estimand_status == "success" & x$estimand == "q0.9" & is.finite(x$estimate) &
      is.finite(x$sample_truth) & is.finite(x$population_target))[1L],
    function(x, i) x[i, `:=`(error_vs_sample_truth = estimate - sample_truth,
      error_vs_population = estimate - population_target,
      warnings = "synthetic non-fatal warning")], expected_status = 0L)
  run_validator_fixture("error-with-warning", function(x) which(x$method == "reverse_km" &
      x$estimand_status == "success" & x$estimand == "q0.9" & is.finite(x$estimate))[1L],
    function(x, i) x[i, `:=`(error_message = "synthetic quantile error",
      error_vs_sample_truth = NA_real_, error_vs_population = NA_real_,
      warnings = "warning accompanying a computation error")], expected_status = 1L)

  repeated <- run_gamma_monte_carlo(seed = 20261208L, n_replicates = 2L,
    config = gamma_mc_config, methods = gamma_mc_methods, checkpoint_dir = path,
    run_type = "test", checkpoint_every = 1L, resume = TRUE)
  stopifnot(identical(resumed$results, repeated$results))
})

cat("Gamma Monte Carlo tests passed.\n")
