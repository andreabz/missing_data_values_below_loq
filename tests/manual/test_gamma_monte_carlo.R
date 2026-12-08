# Reproducible checks for the Gamma simulation path. Run from repository root:
# Rscript tests/manual/test_gamma_monte_carlo.R
if (!file.exists("R/00_config.R")) stop("Run from the repository root")
for (file in c("R/00_config.R", "R/01_generate_sample.R", "R/02_method_results.R",
               "R/03_methods_simple.R", "R/04_method_ros.R", "R/05_method_mle.R",
               "R/06_method_reverse_km.R", "R/07_inference.R", "R/08_single_replication.R",
               "R/09_evaluation.R", "R/12_primary_monte_carlo.R", "R/15_gamma_monte_carlo.R"))
  source(file)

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
  repeated <- run_gamma_monte_carlo(seed = 20261208L, n_replicates = 2L,
    config = gamma_mc_config, methods = gamma_mc_methods, checkpoint_dir = path,
    run_type = "test", checkpoint_every = 1L, resume = TRUE)
  stopifnot(identical(resumed$results, repeated$results))
})

cat("Gamma Monte Carlo tests passed.\n")
