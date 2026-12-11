# Reproducible checks for the Gamma simulation path. Run from repository root:
# Rscript tests/manual/test_gamma_monte_carlo.R
if (!file.exists("R/00_config.R")) stop("Run from the repository root")
for (file in c("R/00_config.R", "R/01_generate_sample.R", "R/02_method_results.R",
               "R/03_methods_simple.R", "R/04_method_ros.R", "R/05_method_mle.R",
               "R/06_method_reverse_km.R", "R/07_inference.R", "R/08_single_replication.R",
               "R/09_evaluation.R", "R/12_primary_monte_carlo.R", "R/15_gamma_monte_carlo.R"))
  source(file)
gamma_mc_r15_only <- identical(Sys.getenv("GAMMA_MC_R15_ONLY"), "1")
if (!gamma_mc_r15_only) {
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
}

k <- 1 / (exp(1) - 1)
theta <- sqrt(exp(1)) * (exp(1) - 1)
ln_mean <- exp(0.5)
ln_variance <- (exp(1) - 1) * exp(1)
stopifnot(abs(k * theta - ln_mean) < 1e-12,
  abs(k * theta^2 - ln_variance) < 1e-12,
  abs(sqrt(k * theta^2) - 2.1611974159) < 1e-9,
  abs(1 / sqrt(k) - 1.3108324944) < 1e-9)

loqs <- stats::qgamma(c(.10, .40), shape = k, scale = theta)
gamma_p <- stats::pgamma(loqs, shape = k, scale = theta)
stopifnot(max(abs(loqs - c(.04494647161057463, .54222853886844657))) < 1e-14,
  max(abs(gamma_p - c(.10, .40))) < 1e-14,
  identical(gamma_mc_config$design_id, "gamma_quantile_loq_v2"),
  identical(unname(gamma_mc_config$loq_values), unname(loqs)),
  isTRUE(all.equal(unname(gamma_mc_config$theoretical_censoring_probabilities),
    c(.10, .40), tolerance = 0)),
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
      identical(sort(unique(checkpoint$results$replicate_id)), 1:2),
      checkpoint$schema_version == 2L,
      identical(checkpoint$integrity_algorithm, gamma_mc_integrity_algorithm),
      all(grepl("^[0-9a-f]{64}$", checkpoint$record_hashes$sha256)))
    one_rep <- checkpoint$results[replicate_id == 1L]
    stopifnot(identical(gamma_mc_record_sha256(one_rep, scenario_id, 1L,
      gamma_mc_config), gamma_mc_record_sha256(one_rep[nrow(one_rep):1L],
        scenario_id, 1L, gamma_mc_config)))
  }
  checkpoint_combined <- data.table::rbindlist(checkpoint_results, use.names = TRUE, fill = TRUE)
  data.table::setorderv(checkpoint_combined,
    c("scenario_index", "replicate_id", "method", "estimand"))
  combined_sorted <- data.table::copy(resumed$results)
  data.table::setorderv(combined_sorted,
    c("scenario_index", "replicate_id", "method", "estimand"))
  stopifnot(isTRUE(all.equal(as.data.frame(checkpoint_combined),
    as.data.frame(combined_sorted), check.attributes = FALSE, tolerance = 0)))
  # Approved-mode checks are configuration-only; this never calls the definitive runner.
  definitive_path <- "results/gamma_monte_carlo_lognormal_misspecification_seed_20261208"
  definitive_spec <- gamma_mc_validate_run_spec(20261208L, NULL, gamma_mc_config,
    gamma_mc_methods, definitive_path, "definitive")
  pilot_spec <- gamma_mc_validate_run_spec(20261208L, NULL, gamma_mc_config,
    gamma_mc_methods, "results/pilot_gamma_monte_carlo_gamma_quantile_loq_seed_20261208", "pilot")
  test_spec <- gamma_mc_validate_run_spec(20261208L, 2L, gamma_mc_config,
    gamma_mc_methods, path, "test")
  stopifnot(definitive_spec$n_replicates == 2000L,
    definitive_spec$schema_version == 2L, pilot_spec$n_replicates == 20L,
    pilot_spec$schema_version == 2L, test_spec$n_replicates == 2L,
    test_spec$schema_version == 2L,
    inherits(try(gamma_mc_validate_run_spec(20261208L, 1999L, gamma_mc_config,
      gamma_mc_methods, definitive_path, "definitive"), silent = TRUE), "try-error"),
    inherits(try(gamma_mc_validate_run_spec(20261208L, 3L, gamma_mc_config,
      gamma_mc_methods, path, "test"), silent = TRUE), "try-error"),
    inherits(try(gamma_mc_validate_run_spec(20261208L, 2000L, gamma_mc_config,
      gamma_mc_methods, "results/pilot_gamma_monte_carlo_gamma_quantile_loq_seed_20261208", "definitive"),
      silent = TRUE), "try-error"))

  rejected_pilot_config <- function(config) inherits(try(
    gamma_mc_validate_run_spec(20261208L, 20L, config, gamma_mc_methods,
      "results/pilot_gamma_monte_carlo_gamma_quantile_loq_seed_20261208", "pilot"), silent = TRUE), "try-error")
  bad_shape <- gamma_mc_config; bad_shape$shape <- bad_shape$shape + .01
  bad_shape$theoretical_censoring_probabilities <- stats::pgamma(bad_shape$loq_values,
    shape = bad_shape$shape, scale = bad_shape$scale)
  bad_scale <- gamma_mc_config; bad_scale$scale <- bad_scale$scale + .01
  bad_scale$theoretical_censoring_probabilities <- stats::pgamma(bad_scale$loq_values,
    shape = bad_scale$shape, scale = bad_scale$scale)
  bad_population <- gamma_mc_config; bad_population$population_parameters$mean <-
    bad_population$population_parameters$mean + .1
  bad_loq <- gamma_mc_config; bad_loq$loq_values[[1L]] <- bad_loq$loq_values[[1L]] + .01
  bad_probability <- gamma_mc_config
  bad_probability$theoretical_censoring_probabilities[[1L]] <-
    bad_probability$theoretical_censoring_probabilities[[1L]] + .01
  stopifnot(rejected_pilot_config(bad_shape), rejected_pilot_config(bad_scale),
    rejected_pilot_config(bad_population), rejected_pilot_config(bad_loq),
    rejected_pilot_config(bad_probability),
    inherits(try(gamma_mc_validate_run_spec(7L, 20L, gamma_mc_config,
      gamma_mc_methods, "results/pilot_gamma_monte_carlo_gamma_quantile_loq_seed_20261208", "pilot"),
      silent = TRUE), "try-error"),
    inherits(try(gamma_mc_validate_run_spec(20261208L, 19L, gamma_mc_config,
      gamma_mc_methods, "results/pilot_gamma_monte_carlo_gamma_quantile_loq_seed_20261208", "pilot"),
      silent = TRUE), "try-error"),
    inherits(try(gamma_mc_validate_run_spec(20261208L, 20L, gamma_mc_config,
      gamma_mc_methods[-1L], "results/pilot_gamma_monte_carlo_gamma_quantile_loq_seed_20261208", "pilot"),
      silent = TRUE), "try-error"),
    abs(gamma_mc_config$shape * gamma_mc_config$scale -
      gamma_mc_population_parameters$mean) < 1e-12,
    abs(gamma_mc_config$shape * gamma_mc_config$scale^2 -
      gamma_mc_population_parameters$sd^2) < 1e-12,
    abs(gamma_mc_population_parameters$sd - 2.1611974159) < 1e-9)
  bad_generator <- gamma_mc_config; bad_generator$shape <- bad_shape$shape
  bad_generator$loq_values <- c(LOQ_Gamma_q10 = stats::qgamma(.10,
    shape = bad_generator$shape, scale = bad_generator$scale),
    LOQ_Gamma_q40 = stats::qgamma(.40,
      shape = bad_generator$shape, scale = bad_generator$scale))
  bad_generator$theoretical_censoring_probabilities <- c(
    LOQ_Gamma_q10 = .10, LOQ_Gamma_q40 = .40)
  test_config_spec <- gamma_mc_validate_run_spec(20261208L, 2L, bad_generator,
    gamma_mc_methods, path, "test")
  stopifnot(test_config_spec$run_type == "test")

  legacy_manifest <- readRDS("results/pilot_gamma_monte_carlo_seed_20261208/run_manifest.rds")
  legacy_results <- readRDS("results/pilot_gamma_monte_carlo_seed_20261208/results.rds")
  legacy_config <- legacy_manifest$signature$config
  legacy_resume_error <- tryCatch(gamma_mc_assert_resumable_manifest(legacy_manifest, "pilot"),
    error = identity)
  stopifnot(gamma_mc_is_legacy_pilot_manifest(legacy_manifest),
    is.null(legacy_config$design_id),
    identical(unname(gamma_mc_scenarios(legacy_config)$loq[1L]),
      unname(legacy_config$loq_values[[1L]])),
    inherits(try(gamma_mc_validate_run_spec(20261208L, 20L, legacy_config,
      gamma_mc_methods, "results/pilot_gamma_monte_carlo_gamma_quantile_loq_seed_20261208",
      "pilot"), silent = TRUE), "try-error"),
    inherits(legacy_resume_error, "error"),
    grepl("cannot be resumed", conditionMessage(legacy_resume_error), fixed = TRUE),
    identical(names(legacy_results), gamma_mc_result_columns),
    isTRUE(legacy_manifest$complete))

  # Continuous execution and resumed execution must be equivalent.
  continuous_path <- file.path(root, "gamma-mc-test-continuous")
  continuous <- run_gamma_monte_carlo(seed = 20261208L, n_replicates = 2L,
    config = gamma_mc_config, methods = gamma_mc_methods, checkpoint_dir = continuous_path,
    run_type = "test", checkpoint_every = 1L)
  stopifnot(continuous$complete, gamma_mc_equal_results(resumed$results, continuous$results))

  # Copy completed test artifacts so each corruption test is independent.
  copy_run <- function(label) {
    fixture <- file.path(root, paste0("gamma-mc-test-", label))
    dir.create(fixture)
    files <- list.files(path, pattern = "\\.rds$", full.names = TRUE)
    stopifnot(length(files) == 8L, all(file.copy(files, fixture)))
    fixture
  }
  sha256_file <- function(file) unclass(as.character(openssl::sha256(
    readBin(file, "raw", n = as.integer(file.info(file)$size)))))
  assert_resume_rejected <- function(fixture, pattern = NULL) {
    error <- tryCatch(run_gamma_monte_carlo(seed = 20261208L, n_replicates = 2L,
      config = gamma_mc_config, methods = gamma_mc_methods, checkpoint_dir = fixture,
      run_type = "test", resume = TRUE), error = identity)
    stopifnot(inherits(error, "error"), is.null(pattern) || grepl(pattern, conditionMessage(error)))
  }
  first_id <- gamma_mc_scenarios()$scenario_id[[1L]]
  mutate_checkpoint <- function(label, mutate) {
    fixture <- copy_run(label)
    checkpoint_path <- file.path(fixture, paste0(first_id, ".rds"))
    checkpoint <- readRDS(checkpoint_path)
    checkpoint <- mutate(checkpoint)
    saveRDS(checkpoint, checkpoint_path)
    watched <- list.files(fixture, pattern = "\\.rds$", full.names = TRUE)
    before <- vapply(watched, sha256_file, character(1))
    assert_resume_rejected(fixture)
    stopifnot(identical(before, vapply(watched, sha256_file, character(1))))
  }
  payload_fixture <- copy_run("payload")
  payload_checkpoint_path <- file.path(payload_fixture, paste0(first_id, ".rds"))
  payload_checkpoint <- readRDS(payload_checkpoint_path)
  payload_checkpoint$results[1L, warnings := "changed but semantically permitted"]
  saveRDS(payload_checkpoint, payload_checkpoint_path)
  assert_resume_rejected(payload_fixture, "SHA-256 mismatch")
  mutate_checkpoint("hash-missing", function(cp) { cp$record_hashes <- NULL; cp })
  mutate_checkpoint("hash-malformed", function(cp) {
    cp$record_hashes$sha256[[1L]] <- "xyz"; cp
  })
  mutate_checkpoint("hash-discordant", function(cp) {
    cp$record_hashes$sha256[[1L]] <- paste0("0", substring(cp$record_hashes$sha256[[1L]], 2L))
    cp
  })
  for (case in c("fractional", "duplicate", "missing", "unexpected", "na", "character", "infinite", "factor")) {
    mutate_checkpoint(paste0("hash-id-", case), local({
      invalid_case <- case
      function(cp) {
        ids <- cp$record_hashes$replicate_id
        if (invalid_case == "fractional") cp$record_hashes$replicate_id <- as.numeric(ids) + .5
        if (invalid_case == "duplicate") cp$record_hashes$replicate_id[[2L]] <- ids[[1L]]
        if (invalid_case == "missing") cp$record_hashes <- cp$record_hashes[-1L]
        if (invalid_case == "unexpected") cp$record_hashes$replicate_id[[2L]] <- 99L
        if (invalid_case == "na") cp$record_hashes$replicate_id[[1L]] <- NA_integer_
        if (invalid_case == "character") cp$record_hashes$replicate_id <- as.character(ids)
        if (invalid_case == "infinite") cp$record_hashes$replicate_id <- c(1L, Inf)
        if (invalid_case == "factor") cp$record_hashes$replicate_id <- factor(ids)
        cp
      }
    }))
  }
  semantic_fixture <- copy_run("semantic-forgery")
  semantic_checkpoint_path <- file.path(semantic_fixture, paste0(first_id, ".rds"))
  semantic_checkpoint <- readRDS(semantic_checkpoint_path)
  forged_rows <- semantic_checkpoint$results[replicate_id == 1L & method == "substitute_loq"]
  forged_rows[, estimate := estimate + 1]
  forged_rows[, `:=`(estimate_status = "invented", method_eval_status = "invented",
    estimand_status = "invented", error_vs_sample_truth = estimate - sample_truth,
    error_vs_population = estimate - population_target)]
  semantic_checkpoint$results[replicate_id == 1L & method == "substitute_loq"] <- forged_rows
  forged_hash <- gamma_mc_record_sha256(
    semantic_checkpoint$results[replicate_id == 1L], first_id, 1L, gamma_mc_config)
  semantic_checkpoint$record_hashes[replicate_id == 1L, sha256 := forged_hash]
  stopifnot(identical(forged_hash, gamma_mc_record_sha256(
    semantic_checkpoint$results[replicate_id == 1L], first_id, 1L, gamma_mc_config)))
  saveRDS(semantic_checkpoint, semantic_checkpoint_path)
  semantic_watch <- c(file.path(semantic_fixture, "run_manifest.rds"),
    semantic_checkpoint_path)
  semantic_before <- vapply(semantic_watch, sha256_file, character(1))
  assert_resume_rejected(semantic_fixture, "status")
  stopifnot(identical(semantic_before, vapply(semantic_watch, sha256_file, character(1))))
  mutate_checkpoint("metadata-seed", function(cp) {
    cp$results[1L, replicate_seed := replicate_seed + 1L]; cp
  })
  mutate_checkpoint("metadata-loq", function(cp) { cp$results[1L, loq := loq + .1]; cp })
  mutate_checkpoint("metadata-loq-label", function(cp) {
    cp$results[1L, loq_name := "wrong-loq"]; cp
  })
  mutate_checkpoint("metadata-scenario", function(cp) {
    cp$results[1L, scenario_id := "wrong-scenario"]; cp
  })
  mutate_checkpoint("metadata-size", function(cp) { cp$results[1L, sample_size := 999L]; cp })
  mutate_checkpoint("metadata-replicate", function(cp) { cp$results[1L, replicate_id := 99L]; cp })
  mutate_checkpoint("missing-replicate", function(cp) {
    cp$results <- cp$results[replicate_id != 1L]
    cp$record_hashes <- cp$record_hashes[replicate_id != 1L]; cp
  })
  mutate_checkpoint("duplicate-row", function(cp) {
    cp$results <- data.table::rbindlist(list(cp$results, cp$results[1L]))
    cp
  })
  mutate_checkpoint("unexpected-row", function(cp) {
    cp$results[1L, `:=`(method = "unexpected", estimand = "extra")]; cp
  })
  mutate_checkpoint("signature", function(cp) { cp$signature$run_type <- "pilot"; cp })
  stopifnot(inherits(try(gamma_mc_validate_run_spec(20261208L, 2000L,
    within(gamma_mc_config, shape <- shape + .01), gamma_mc_methods,
    definitive_path, "definitive"), silent = TRUE), "try-error"))

  # Protected-path checks run only in temporary roots; symlink aliases are rejected.
  if (.Platform$OS.type != "windows") {
    make_guard_root <- function(label) {
      guard_root <- file.path(root, paste0("gamma-path-", label))
      dir.create(file.path(guard_root, "results"), recursive = TRUE)
      guard_root
    }
    def_rel <- "results/gamma_monte_carlo_lognormal_misspecification_seed_20261208"
    pilot_rel <- "results/pilot_gamma_monte_carlo_gamma_quantile_loq_seed_20261208"
    guard <- make_guard_root("ordinary")
    dir.create(file.path(guard, pilot_rel))
    ordinary <- gamma_mc_validate_output_path(def_rel, "definitive", guard)
    stopifnot(identical(ordinary, normalizePath(file.path(guard, def_rel),
      winslash = "/", mustWork = FALSE)))
    writeLines("marker", file.path(guard, pilot_rel, ".gitkeep"))
    stopifnot(identical(gamma_mc_validate_output_path(def_rel, "definitive", guard), ordinary))

    for (state in c("empty", "gitkeep")) {
      guard <- make_guard_root(paste0("direct-link-", state))
      pilot <- file.path(guard, pilot_rel)
      dir.create(pilot)
      if (state == "gitkeep") writeLines("marker", file.path(pilot, ".gitkeep"))
      stopifnot(isTRUE(file.symlink(pilot, file.path(guard, def_rel))),
        inherits(try(gamma_mc_validate_output_path(def_rel, "definitive", guard),
          silent = TRUE), "try-error"))
    }

    guard <- make_guard_root("relative-link")
    actual <- file.path(guard, "actual-results")
    dir.create(actual)
    unlink(file.path(guard, "results"), recursive = TRUE)
    stopifnot(isTRUE(file.symlink("actual-results", file.path(guard, "results"))),
      inherits(try(gamma_mc_validate_output_path(def_rel, "definitive", guard),
        silent = TRUE), "try-error"))

    guard <- make_guard_root("dot-components")
    stopifnot(inherits(try(gamma_mc_validate_output_path(paste0("./", def_rel),
        "definitive", guard), silent = TRUE), "try-error"),
      inherits(try(gamma_mc_validate_output_path(
        "results/../results/gamma_monte_carlo_lognormal_misspecification_seed_20261208",
        "definitive", guard), silent = TRUE), "try-error"))

    guard <- make_guard_root("replaced-before-start")
    actual <- file.path(guard, "actual-output")
    dir.create(actual)
    replaced <- file.path(guard, def_rel)
    dir.create(replaced)
    unlink(replaced, recursive = TRUE)
    stopifnot(isTRUE(file.symlink("../actual-output", replaced)),
      inherits(try(gamma_mc_validate_output_path(def_rel, "definitive", guard),
        silent = TRUE), "try-error"))

    guard <- file.path(root, "gamma-path-intermediate-link"); dir.create(guard)
    actual_pilot_root <- file.path(guard, "actual-pilot")
    dir.create(actual_pilot_root)
    dir.create(file.path(guard, "results"))
    unlink(file.path(guard, "results"), recursive = TRUE)
    stopifnot(isTRUE(file.symlink(actual_pilot_root, file.path(guard, "results"))),
      inherits(try(gamma_mc_validate_output_path(def_rel, "definitive", guard),
        silent = TRUE), "try-error"))

    guard <- make_guard_root("populated")
    populated <- file.path(guard, def_rel); dir.create(populated)
    sentinel <- file.path(populated, "keep.txt"); writeLines("preserve", sentinel)
    before <- unclass(as.character(openssl::sha256(readBin(sentinel, "raw",
      n = as.integer(file.info(sentinel)$size)))))
    gamma_mc_validate_output_path(def_rel, "definitive", guard)
    stopifnot(inherits(try(gamma_mc_validate_directory_entries("keep.txt",
      gamma_mc_scenarios(), FALSE), silent = TRUE), "try-error"),
      inherits(try(gamma_mc_validate_directory_entries("results.rds",
        gamma_mc_scenarios(), FALSE), silent = TRUE), "try-error"),
      identical(before, unclass(as.character(openssl::sha256(readBin(sentinel,
        "raw", n = as.integer(file.info(sentinel)$size)))))))
  }

  # A failed resume must leave the existing manifest and checkpoint byte-for-byte unchanged.
  preflight_path <- file.path(root, "gamma-mc-test-preflight-corruption")
  run_gamma_monte_carlo(seed = 20261208L, n_replicates = 2L, config = gamma_mc_config,
    methods = gamma_mc_methods, checkpoint_dir = preflight_path, run_type = "test",
    checkpoint_every = 1L, max_new_replicates = 1L)
  preflight_id <- gamma_mc_scenarios()$scenario_id[[1L]]
  preflight_cp_path <- file.path(preflight_path, paste0(preflight_id, ".rds"))
  preflight_manifest_path <- file.path(preflight_path, "run_manifest.rds")
  preflight_cp <- readRDS(preflight_cp_path)
  preflight_cp$results[1L, warnings := "payload altered"]
  saveRDS(preflight_cp, preflight_cp_path)
  preflight_partial_path <- file.path(preflight_path, "partial_results.rds")
  protected_files <- c(preflight_manifest_path, preflight_cp_path, preflight_partial_path)
  protected_hashes <- vapply(protected_files, sha256_file, character(1))
  assert_resume_rejected(preflight_path, "SHA-256 mismatch")
  stopifnot(identical(protected_hashes,
    vapply(protected_files, sha256_file, character(1))))

  partial_corruption_path <- file.path(root, "gamma-mc-test-partial-corruption")
  run_gamma_monte_carlo(seed = 20261208L, n_replicates = 2L, config = gamma_mc_config,
    methods = gamma_mc_methods, checkpoint_dir = partial_corruption_path, run_type = "test",
    checkpoint_every = 1L, max_new_replicates = 1L)
  partial_corruption_file <- file.path(partial_corruption_path, "partial_results.rds")
  partial_corruption <- readRDS(partial_corruption_file)
  partial_corruption[1L, warnings := "altered partial aggregate"]
  saveRDS(partial_corruption, partial_corruption_file)
  partial_watch <- c(file.path(partial_corruption_path, "run_manifest.rds"),
    file.path(partial_corruption_path, paste0(preflight_id, ".rds")), partial_corruption_file)
  partial_watch_hash <- vapply(partial_watch, sha256_file, character(1))
  assert_resume_rejected(partial_corruption_path, "partial_results.rds")
  stopifnot(identical(partial_watch_hash,
    vapply(partial_watch, sha256_file, character(1))))

  # Redundant manifest fields must agree with the signed run specification.
  mutate_manifest_case <- function(label, mutate, fixture = copy_run(label)) {
    manifest_path <- file.path(fixture, "run_manifest.rds")
    manifest <- readRDS(manifest_path)
    saveRDS(mutate(manifest), manifest_path)
    watched <- c(manifest_path, file.path(fixture, paste0(first_id, ".rds")))
    before <- vapply(watched, sha256_file, character(1))
    assert_resume_rejected(fixture)
    stopifnot(identical(before, vapply(watched, sha256_file, character(1))))
  }
  mutate_manifest_case("manifest-run-type", function(x) { x$run_type <- "pilot"; x })
  mutate_manifest_case("manifest-seed", function(x) { x$seed <- 9L; x })
  mutate_manifest_case("manifest-source", function(x) { x$source_md5[[1L]] <- "altered"; x })
  mutate_manifest_case("manifest-inference", function(x) { x$inference <- TRUE; x })
  mutate_manifest_case("manifest-config", function(x) { x$config$scale <- x$config$scale + .1; x })
  mutate_manifest_case("manifest-methods", function(x) { x$methods <- x$methods[-1L]; x })
  mutate_manifest_case("manifest-packages", function(x) {
    x$package_versions[[1L]] <- "altered"; x
  })
  mutate_manifest_case("manifest-n-replicates", function(x) {
    x$signature$n_replicates <- 3L; x$signature$config$n_monte_carlo <- 3L; x
  })
  mutate_manifest_case("manifest-count", function(x) {
    x$completed_by_scenario[[1L]] <- 1L; x
  })
  mutate_manifest_case("manifest-signature", function(x) { x$signature$seed <- 9L; x })

  incomplete_manifest <- readRDS(preflight_manifest_path)
  incomplete_manifest$complete <- TRUE
  saveRDS(incomplete_manifest, preflight_manifest_path)
  before_complete_tamper <- vapply(c(preflight_manifest_path, preflight_cp_path),
    sha256_file, character(1))
  assert_resume_rejected(preflight_path)
  stopifnot(identical(before_complete_tamper,
    vapply(c(preflight_manifest_path, preflight_cp_path), sha256_file, character(1))))

  # Additional diagnostic fields survive a valid incomplete resume.
  preserve_path <- file.path(root, "gamma-mc-test-preserve-diagnostics")
  run_gamma_monte_carlo(seed = 20261208L, n_replicates = 2L, config = gamma_mc_config,
    methods = gamma_mc_methods, checkpoint_dir = preserve_path, run_type = "test",
    checkpoint_every = 1L, max_new_replicates = 1L)
  preserve_manifest_path <- file.path(preserve_path, "run_manifest.rds")
  preserve_manifest <- readRDS(preserve_manifest_path)
  preserve_manifest$diagnostic_note <- list(source = "test fixture", keep = TRUE)
  saveRDS(preserve_manifest, preserve_manifest_path)
  preserved <- run_gamma_monte_carlo(seed = 20261208L, n_replicates = 2L,
    config = gamma_mc_config, methods = gamma_mc_methods, checkpoint_dir = preserve_path,
    run_type = "test", checkpoint_every = 1L, max_new_replicates = 0L)
  stopifnot(!preserved$complete, identical(preserved$manifest$diagnostic_note,
    list(source = "test fixture", keep = TRUE)))

  # Reverse-KM semantic status combinations follow the method's actual behavior.
  scenario_one <- gamma_mc_scenarios()[1L]
  base_rows <- readRDS(file.path(path, paste0(scenario_one$scenario_id, ".rds")))$results[
    replicate_id == 1L]
  validate_semantic_fixture <- function(rows) gamma_mc_validate_records(rows,
    scenario_one, gamma_mc_config, 2L, require_hash = FALSE)

  # MLE failures may be returned without a message only when all four estimates are absent.
  validate_mle_fixture <- function(rows) {
    hash <- gamma_mc_record_sha256(rows, scenario_one$scenario_id[[1L]], 1L, gamma_mc_config)
    gamma_mc_validate_records(rows, scenario_one, gamma_mc_config, 2L,
      record_hashes = data.table::data.table(replicate_id = 1L, sha256 = hash), require_hash = TRUE)
  }
  mle_failed <- data.table::copy(base_rows)
  mle_failed[method == "mle_lognormal", `:=`(estimate = NA_real_, estimand_status = "failed",
    estimate_status = "failed", method_eval_status = "failed", error_message = NA_character_,
    error_vs_sample_truth = NA_real_, error_vs_population = NA_real_)]
  validate_mle_fixture(mle_failed)
  mle_failed_message <- data.table::copy(mle_failed)
  mle_failed_message[method == "mle_lognormal", error_message := "synthetic MLE failure"]
  validate_mle_fixture(mle_failed_message)
  mle_nonconverged <- data.table::copy(mle_failed)
  mle_nonconverged[method == "mle_lognormal", `:=`(estimand_status = "non_converged",
    estimate_status = "non_converged", method_eval_status = "non_converged",
    error_message = "synthetic non-convergence")]
  validate_mle_fixture(mle_nonconverged)
  invalid_mle_nonconverged <- data.table::copy(mle_nonconverged)
  invalid_mle_nonconverged[method == "mle_lognormal", error_message := NA_character_]
  stopifnot(inherits(try(validate_mle_fixture(invalid_mle_nonconverged), silent = TRUE), "try-error"))
  invalid_mle_finite_failure <- data.table::copy(mle_failed)
  invalid_mle_finite_failure[method == "mle_lognormal" & estimand == "mean",
    `:=`(estimate = 1, estimand_status = "failed")]
  stopifnot(inherits(try(validate_mle_fixture(invalid_mle_finite_failure), silent = TRUE), "try-error"))

  # The R06 global cenfit failure repeats one diagnostic over all five quantiles.
  global_failure <- data.table::copy(base_rows)
  global_failure[, `:=`(n_censored = 18L, observed_censoring_proportion = .6)]
  global_failure[method == "reverse_km", `:=`(estimate_status = "failed", method_eval_status = "failed")]
  global_failure[method == "reverse_km" & estimand != "mean", `:=`(estimate = NA_real_,
    error_message = "synthetic global cenfit failure", error_vs_sample_truth = NA_real_,
    error_vs_population = NA_real_)]
  global_failure[method == "reverse_km" & estimand %in% c("q0.025", "q0.1"),
    estimand_status := "theoretically_non_identifiable"]
  global_failure[method == "reverse_km" & estimand == "q0.5", estimand_status := "not_estimable_in_sample"]
  global_failure[method == "reverse_km" & estimand %in% c("q0.9", "q0.975"),
    estimand_status := "computational_failure"]
  global_hash <- gamma_mc_record_sha256(global_failure, scenario_one$scenario_id[[1L]], 1L, gamma_mc_config)
  gamma_mc_validate_records(global_failure, scenario_one, gamma_mc_config, 2L,
    record_hashes = data.table::data.table(replicate_id = 1L, sha256 = global_hash), require_hash = TRUE)
  global_bad <- data.table::copy(global_failure)
  global_bad[method == "reverse_km" & estimand == "q0.5", error_message := "quantile-only error"]
  global_bad_hash <- gamma_mc_record_sha256(global_bad, scenario_one$scenario_id[[1L]], 1L, gamma_mc_config)
  stopifnot(inherits(try(gamma_mc_validate_records(global_bad, scenario_one, gamma_mc_config, 2L,
    record_hashes = data.table::data.table(replicate_id = 1L, sha256 = global_bad_hash),
    require_hash = TRUE), silent = TRUE), "try-error"))

  simple_fixture <- function(method, estimates, statuses, method_status = "success", n = 30L, censored = 10L) {
    data.table::data.table(method = method, estimand = c("mean", "median", "sd", "cv"),
      estimate = as.double(estimates), estimand_status = statuses, estimate_status = method_status,
      sample_size = n, n_censored = censored)
  }
  gamma_mc_validate_simple_method_records(simple_fixture("complete_case", c(2, 2, 1, .5), rep("success", 4)))
  gamma_mc_validate_simple_method_records(simple_fixture("complete_case", c(2, 2, NA, NA),
    c("partial", "partial", "not_returned", "not_returned"), "partial", censored = 29L))
  gamma_mc_validate_simple_method_records(simple_fixture("complete_case", rep(NA_real_, 4),
    rep("not_returned", 4), "not_applicable", censored = 30L))
  gamma_mc_validate_simple_method_records(simple_fixture("substitute_zero", c(0, 0, 0, NA),
    c("success", "success", "success", "not_returned"), censored = 30L))
  for (method in c("substitute_loq_half", "substitute_loq"))
    gamma_mc_validate_simple_method_records(simple_fixture(method, c(2, 2, 1, .5), rep("success", 4)))
  cv_data <- data.frame(value = c(rep(1, 29), 3), censored = c(rep(TRUE, 29), FALSE), loq = 1)
  cv_zero <- apply_simple_method(cv_data, "substitute_zero")
  cv_half <- apply_simple_method(cv_data, "substitute_loq_half")
  cv_loq <- apply_simple_method(cv_data, "substitute_loq")
  expected_substitution_cv <- function(method) {
    values <- cv_data$value
    if (method == "substitute_zero") values[cv_data$censored] <- 0
    if (method == "substitute_loq_half") values[cv_data$censored] <- .5
    stats::sd(values) / mean(values)
  }
  stopifnot(is.finite(cv_zero$estimates$cv), is.finite(cv_half$estimates$cv),
    is.finite(cv_loq$estimates$cv),
    abs(cv_zero$estimates$cv - expected_substitution_cv("substitute_zero")) < 1e-12,
    abs(cv_half$estimates$cv - expected_substitution_cv("substitute_loq_half")) < 1e-12,
    abs(cv_loq$estimates$cv - expected_substitution_cv("substitute_loq")) < 1e-12)
  invalid_zero_cv <- simple_fixture("substitute_zero", c(0, 0, 0, 0), rep("success", 4), censored = 30L)
  invalid_cc_cv <- simple_fixture("complete_case", c(2, 2, 1, NA),
    c("success", "success", "success", "not_returned"))
  invalid_half_cv <- simple_fixture("substitute_loq_half", c(2, 2, 1, NA),
    c("success", "success", "success", "not_returned"))
  stopifnot(inherits(try(gamma_mc_validate_simple_method_records(invalid_zero_cv), silent = TRUE), "try-error"),
    inherits(try(gamma_mc_validate_simple_method_records(invalid_cc_cv), silent = TRUE), "try-error"),
    inherits(try(gamma_mc_validate_simple_method_records(invalid_half_cv), silent = TRUE), "try-error"))
  invalid_cv_formula <- simple_fixture("substitute_loq", c(2, 2, 1, .6), rep("success", 4))
  stopifnot(inherits(try(gamma_mc_validate_simple_method_records(invalid_cv_formula), silent = TRUE), "try-error"))

  reject_semantic_resume <- function(label, mutate_rows, error_pattern) {
    fixture <- copy_run(label)
    cp_path <- file.path(fixture, paste0(first_id, ".rds"))
    cp <- readRDS(cp_path)
    cp$results <- mutate_rows(cp$results)
    cp$record_hashes[replicate_id == 1L, sha256 := gamma_mc_record_sha256(
      cp$results[replicate_id == 1L], first_id, 1L, gamma_mc_config)]
    saveRDS(cp, cp_path)
    files <- list.files(fixture, pattern = "\\.rds$", full.names = TRUE)
    before <- vapply(files, sha256_file, character(1))
    assert_resume_rejected(fixture, error_pattern)
    stopifnot(identical(before, vapply(files, sha256_file, character(1))))
  }
  reject_semantic_resume("cv-na-resume", function(x) {
    x[replicate_id == 1L & method == "substitute_loq" & estimand == "cv",
      `:=`(estimate = NA_real_, estimand_status = "not_returned", error_vs_sample_truth = NA_real_,
        error_vs_population = NA_real_)]
    x
  }, "CV")
  reject_semantic_resume("cv-finite-forgery-resume", function(x) {
    x[replicate_id == 1L & method == "substitute_loq" & estimand == "cv",
      `:=`(estimate = estimate + .25, error_vs_sample_truth = estimate + .25 - sample_truth,
        error_vs_population = estimate + .25 - population_target)]
    x
  }, "CV")
  reject_semantic_resume("reverse-global-error-resume", function(x) {
    x[replicate_id == 1L] <- global_bad
    x
  }, "global cenfit")

  not_estimable <- data.table::copy(base_rows)
  not_estimable[, `:=`(n_censored = 18L, observed_censoring_proportion = .6)]
  not_estimable[method == "reverse_km" & estimand %in% c("q0.025", "q0.1"),
    `:=`(estimate = NA_real_, estimand_status = "theoretically_non_identifiable",
      error_message = NA_character_, error_vs_sample_truth = NA_real_, error_vs_population = NA_real_,
      estimate_status = "non_identifiable", method_eval_status = "non_identifiable")]
  not_estimable[method == "reverse_km" & estimand %in% c("q0.9", "q0.975"),
    `:=`(estimate = NA_real_, estimand_status = "not_returned", error_message = NA_character_,
      error_vs_sample_truth = NA_real_, error_vs_population = NA_real_)]
  not_estimable[method == "reverse_km", `:=`(estimate_status = "non_identifiable",
    method_eval_status = "non_identifiable")]
  not_estimable[method == "reverse_km" & estimand == "q0.5",
    `:=`(estimate = NA_real_, estimand_status = "not_estimable_in_sample",
      error_message = NA_character_, error_vs_sample_truth = NA_real_, error_vs_population = NA_real_)]
  validate_semantic_fixture(not_estimable)
  invalid_not_estimable <- data.table::copy(not_estimable)
  invalid_not_estimable[method == "reverse_km" & estimand == "q0.5", estimate := 1]
  stopifnot(inherits(try(validate_semantic_fixture(invalid_not_estimable), silent = TRUE), "try-error"))

  computational_failure <- data.table::copy(base_rows)
  computational_failure[, `:=`(n_censored = 6L, observed_censoring_proportion = .2)]
  computational_failure[method == "reverse_km" & estimand %in% c("q0.025", "q0.1"),
    `:=`(estimate = NA_real_, estimand_status = "theoretically_non_identifiable",
      error_message = NA_character_, error_vs_sample_truth = NA_real_, error_vs_population = NA_real_)]
  computational_failure[method == "reverse_km" & estimand %in% c("q0.5", "q0.975"),
    `:=`(estimate = NA_real_, estimand_status = "not_returned", error_message = NA_character_,
      error_vs_sample_truth = NA_real_, error_vs_population = NA_real_)]
  computational_failure[method == "reverse_km" & estimand == "q0.9",
    `:=`(estimate = NA_real_, estimand_status = "computational_failure",
      error_message = "synthetic quantile failure", error_vs_sample_truth = NA_real_,
      error_vs_population = NA_real_)]
  computational_failure[method == "reverse_km", `:=`(estimate_status = "failed",
    method_eval_status = "failed")]
  validate_semantic_fixture(computational_failure)
  invalid_computational_failure <- data.table::copy(computational_failure)
  invalid_computational_failure[method == "reverse_km" & estimand == "q0.9", estimate := 1]
  stopifnot(inherits(try(validate_semantic_fixture(invalid_computational_failure),
    silent = TRUE), "try-error"))
  success_fixture <- data.table::copy(computational_failure)
  success_fixture[method == "reverse_km" & estimand == "q0.9",
    `:=`(estimate = 2, estimand_status = "success", error_message = NA_character_,
      error_vs_sample_truth = 2 - sample_truth, error_vs_population = 2 - population_target)]
  success_fixture[method == "reverse_km", `:=`(estimate_status = "partial",
    method_eval_status = "partial")]
  validate_semantic_fixture(success_fixture)
  theoretical_nonid <- data.table::copy(success_fixture)
  theoretical_nonid[, `:=`(n_censored = 1L, observed_censoring_proportion = 1 / 30)]
  theoretical_nonid[method == "reverse_km" & estimand == "q0.025",
    `:=`(estimate = NA_real_, estimand_status = "theoretically_non_identifiable",
      error_message = NA_character_, error_vs_sample_truth = NA_real_, error_vs_population = NA_real_)]
  theoretical_nonid[method == "reverse_km" & estimand == "q0.1",
    `:=`(estimate = 1, estimand_status = "theoretically_non_identifiable",
      error_message = NA_character_, error_vs_sample_truth = NA_real_, error_vs_population = NA_real_)]
  validate_semantic_fixture(theoretical_nonid)

  # Inject each finalization failure and assert persisted manifest stays incomplete.
  for (failure in c("save-results", "reread", "reconcile", "remove-partial", "save-manifest")) {
    fixture <- file.path(root, paste0("gamma-mc-test-finalize-", failure)); dir.create(fixture)
    manifest_path <- file.path(fixture, "run_manifest.rds")
    initial_manifest <- list(complete = FALSE)
    primary_mc_atomic_save(initial_manifest, manifest_path)
    partial_path <- file.path(fixture, "partial_results.rds"); saveRDS(resumed$results, partial_path)
    save_calls <- 0L
    save_injected <- function(object, path) {
      save_calls <<- save_calls + 1L
      if (failure == "save-results" && identical(basename(path), "results.rds")) stop("injected save")
      if (failure == "save-manifest" && identical(basename(path), "run_manifest.rds")) stop("injected manifest")
      primary_mc_atomic_save(object, path)
    }
    read_injected <- function(path) {
      if (failure == "reread" && identical(basename(path), "results.rds")) stop("injected read")
      value <- readRDS(path)
      if (failure == "reconcile" && identical(basename(path), "results.rds")) value[1L, estimate := estimate + 1]
      value
    }
    unlink_injected <- function(path) {
      if (failure == "remove-partial") return(1L)
      unlink(path)
    }
    error <- tryCatch(gamma_mc_finalize_run(fixture, resumed$results, resumed$results,
      initial_manifest, TRUE, save_fn = save_injected, read_fn = read_injected,
      unlink_fn = unlink_injected), error = identity)
    stopifnot(inherits(error, "error"), !isTRUE(readRDS(manifest_path)$complete))
  }

  repeated <- run_gamma_monte_carlo(seed = 20261208L, n_replicates = 2L,
    config = gamma_mc_config, methods = gamma_mc_methods, checkpoint_dir = path,
    run_type = "test", checkpoint_every = 1L, resume = TRUE)
  stopifnot(identical(resumed$results, repeated$results))
})

cat("Gamma Monte Carlo tests passed.\n")
