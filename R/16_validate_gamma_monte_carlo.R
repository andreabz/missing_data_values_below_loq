# Read-only validator for the isolated Gamma pilot output.
# Run from repository root: Rscript R/16_validate_gamma_monte_carlo.R
# Optional: --results-dir PERCORSO
if (!requireNamespace("data.table", quietly = TRUE)) {
  cat("data.table non disponibile: validazione impossibile (exit code 2).\n", file = stderr())
  quit(save = "no", status = 2L)
}
args <- commandArgs(trailingOnly = TRUE)
results_dir <- "results/pilot_gamma_monte_carlo_seed_20261208"
if (length(args)) {
  if (length(args) != 2L || args[[1L]] != "--results-dir" || !nzchar(args[[2L]])) {
    cat("Uso: Rscript R/16_validate_gamma_monte_carlo.R [--results-dir PERCORSO]\n", file = stderr())
    quit(save = "no", status = 2L)
  }
  results_dir <- args[[2L]]
}
for (file in c("R/00_config.R", "R/01_generate_sample.R", "R/02_method_results.R",
               "R/03_methods_simple.R", "R/04_method_ros.R", "R/05_method_mle.R",
               "R/06_method_reverse_km.R", "R/07_inference.R", "R/08_single_replication.R",
               "R/09_evaluation.R", "R/12_primary_monte_carlo.R", "R/15_gamma_monte_carlo.R"))
  source(file)

checks <- list()
add_check <- function(name, ok, details) checks[[length(checks) + 1L]] <<-
  data.table::data.table(check = name, status = if (isTRUE(ok)) "superato" else "anomalia",
    details = as.character(details))
check_close <- function(x, y, tolerance = 1e-12) length(x) == length(y) &&
  all(is.finite(x) == is.finite(y)) && (!any(is.finite(x)) ||
    max(abs(x[is.finite(x)] - y[is.finite(y)])) <= tolerance)

if (!dir.exists(results_dir)) {
  cat("Directory Gamma pilot assente: ", results_dir, " (exit code 1).\n", sep = "", file = stderr())
  quit(save = "no", status = 1L)
}
expected_files <- c(paste0(gamma_mc_scenarios()$scenario_id, ".rds"),
  "results.rds", "run_manifest.rds")
present_files <- list.files(results_dir, pattern = "\\.rds$", full.names = FALSE)
add_check("File pilot attesi", setequal(present_files, expected_files),
  paste("presenti", length(present_files), "; attesi", length(expected_files)))
missing <- expected_files[!file.exists(file.path(results_dir, expected_files))]
if (length(missing)) {
  add_check("File pilot mancanti", FALSE, paste(missing, collapse = ", "))
  print(data.table::rbindlist(checks))
  cat("File Gamma pilot mancanti: exit code 1.\n", file = stderr())
  quit(save = "no", status = 1L)
}
manifest <- readRDS(file.path(results_dir, "run_manifest.rds"))
combined <- data.table::as.data.table(readRDS(file.path(results_dir, "results.rds")))
config <- manifest$signature$config
expected_shape <- 1 / (exp(1) - 1)
expected_scale <- sqrt(exp(1)) * (exp(1) - 1)
expected_loqs <- c(LOQ_from_LN_q10 = stats::qlnorm(.10, 0, 1),
  LOQ_from_LN_q40 = stats::qlnorm(.40, 0, 1))
expected_p <- stats::pgamma(expected_loqs, shape = expected_shape, scale = expected_scale)
expected_pop <- list(mean = expected_shape * expected_scale,
  median = stats::qgamma(.5, expected_shape, scale = expected_scale),
  sd = sqrt(expected_shape * expected_scale^2), cv = 1 / sqrt(expected_shape))
add_check("Run pilot e inferenza disabilitata", identical(manifest$run_type, "pilot") &&
  identical(manifest$signature$run_type, "pilot") && identical(manifest$inference, FALSE) &&
  identical(manifest$signature$inference, FALSE), "run_type=pilot; inference=FALSE")
add_check("Seed e numerosità pilot", identical(as.integer(manifest$seed), 20261208L) &&
  identical(as.integer(manifest$signature$n_replicates), 20L) &&
  identical(as.integer(manifest$signature$seed), 20261208L) &&
  identical(manifest$seed_scheme, manifest$signature$seed_scheme) &&
  isTRUE(manifest$complete) && identical(as.integer(manifest$total_completed_replicates), 120L) &&
  all(manifest$completed_by_scenario == 20L), "seed 20261208; 20 × 6 scenari = 120 repliche")
add_check("Parametrizzazione Gamma shape-scale", identical(config$distribution, "gamma") &&
  check_close(config$shape, expected_shape) && check_close(config$scale, expected_scale),
  paste("shape=", format(config$shape, digits = 14), "; scale=", format(config$scale, digits = 14)))
add_check("Target Gamma", check_close(unlist(config$population_parameters), unlist(expected_pop)),
  "mean, mediana, SD e CV confrontati con formule Gamma/qgamma")
add_check("LOQ assoluti e probabilità Gamma", check_close(config$loq_values, expected_loqs) &&
  check_close(config$theoretical_censoring_probabilities, expected_p) &&
  check_close(unname(gamma_mc_config$loq_values), unname(config$loq_values)),
  paste("F_Gamma(LOQ)=", paste(format(expected_p, digits = 10), collapse = ", ")))
add_check("Hash sorgenti del manifest", identical(manifest$source_md5, manifest$signature$source_md5) &&
  all(file.exists(names(manifest$source_md5))) &&
  identical(unname(tools::md5sum(names(manifest$source_md5))), unname(manifest$source_md5)),
  "MD5 sorgenti correnti confrontati con la firma del pilot")

scenarios <- gamma_mc_scenarios(config)
expected_estimands <- data.table::rbindlist(lapply(gamma_mc_methods, function(method)
  data.table::data.table(method = method, estimand = if (method == "reverse_km")
    c("mean", "q0.025", "q0.1", "q0.5", "q0.9", "q0.975") else
      c("mean", "median", "sd", "cv"))))
key_cols <- c("scenario_id", "replicate_id", "method", "estimand")
expected_keys <- data.table::rbindlist(lapply(scenarios$scenario_id, function(id)
  data.table::rbindlist(lapply(1:20, function(rep_id)
    cbind(data.table::data.table(scenario_id = id, replicate_id = rep_id),
      expected_estimands)))), use.names = TRUE)
data.table::setkeyv(expected_keys, key_cols)
observed_keys <- unique(combined[, ..key_cols])
data.table::setkeyv(observed_keys, key_cols)
key_coverage <- nrow(data.table::fsetdiff(expected_keys, observed_keys)) == 0L &&
  nrow(data.table::fsetdiff(observed_keys, expected_keys)) == 0L
add_check("Righe, chiavi e duplicati", nrow(combined) == 3600L && key_coverage &&
  !anyDuplicated(combined, by = key_cols),
  paste("righe=", nrow(combined), "; chiavi attese=3.600; copertura=", key_coverage))
add_check("Inferenza e bootstrap assenti", all(combined$inference_enabled %in% FALSE) &&
  all(is.na(combined$interval_lower)) && all(is.na(combined$interval_upper)) &&
  all(is.na(combined$ucl95)), "nessun intervallo, UCL o campo inferenziale valorizzato")
add_check("Proporzioni di censura", all(combined$n_censored >= 0L &
  combined$n_censored <= combined$sample_size) &&
  all(abs(combined$observed_censoring_proportion - combined$n_censored / combined$sample_size) < 1e-12) &&
  all(abs(combined$theoretical_censoring_probability -
    unname(expected_p[combined$loq_name])) < 1e-12),
  "conteggi osservati/n e F_Gamma(LOQ) confrontati")
moment_rows <- combined[method != "reverse_km"]
expected_moment_targets <- vapply(moment_rows$estimand, function(stat) expected_pop[[stat]], numeric(1))
reverse_rows <- combined[method == "reverse_km" & estimand != "mean"]
reverse_probabilities <- as.numeric(sub("^q", "", reverse_rows$estimand))
expected_reverse_targets <- stats::qgamma(reverse_probabilities,
  shape = expected_shape, scale = expected_scale)
targets_ok <- all(abs(moment_rows$population_target - expected_moment_targets) < 1e-12) &&
  all(abs(reverse_rows$population_target - expected_reverse_targets) < 1e-12)
add_check("Target Gamma nelle righe", targets_ok,
  "momenti, mediane e quantili delle righe confrontati con formule Gamma/qgamma")
err_sample <- combined$estimate - combined$sample_truth
err_population <- combined$estimate - combined$population_target
finite_sample <- is.finite(combined$estimate) & is.finite(combined$sample_truth)
finite_population <- is.finite(combined$estimate) & is.finite(combined$population_target)
error_ok <- all(is.na(combined$error_vs_sample_truth[!finite_sample])) &&
  all(abs(combined$error_vs_sample_truth[finite_sample] - err_sample[finite_sample]) < 1e-12) &&
  all(is.na(combined$error_vs_population[!finite_population])) &&
  all(abs(combined$error_vs_population[finite_population] - err_population[finite_population]) < 1e-12)
add_check("Benchmark ed errori", error_ok && all(combined$inference_enabled %in% FALSE),
  "sample_truth e target Gamma distinti; entrambi gli errori ricalcolati")
pair_check <- combined[method != "reverse_km", .(
  sample_truth_count = data.table::uniqueN(sample_truth),
  population_target_count = data.table::uniqueN(population_target)),
  by = .(scenario_id, replicate_id, estimand)]
add_check("Benchmark appaiati", all(pair_check$sample_truth_count == 1L &
  pair_check$population_target_count == 1L), "un riferimento condiviso tra i sei metodi momentali")

checkpoint_parts <- list()
for (i in seq_len(nrow(scenarios))) {
  sc <- scenarios[i]; id <- sc$scenario_id[[1L]]
  cp <- readRDS(file.path(results_dir, paste0(id, ".rds")))
  dat <- data.table::as.data.table(cp$results)
  seed_pairs <- unique(dat[, .(replicate_id, replicate_seed)])
  data.table::setorderv(seed_pairs, "replicate_id")
  expected_seeds <- vapply(seed_pairs$replicate_id, function(rep_id)
    primary_mc_replicate_seed(20261208L, sc$scenario_index[[1L]], rep_id), integer(1))
  seed_ok <- nrow(seed_pairs) == 20L && identical(as.integer(seed_pairs$replicate_seed), expected_seeds)
  valid <- identical(cp$scenario_id, id) && identical(cp$signature, manifest$signature) &&
    nrow(dat) == 600L && identical(sort(unique(as.integer(dat$replicate_id))), 1:20) &&
    seed_ok &&
    !anyDuplicated(dat, by = c("replicate_id", "method", "estimand")) &&
    all(dat$scenario_id == id) && all(dat$sample_size == sc$sample_size) &&
    all(dat$loq_name == sc$loq_name) && all(abs(dat$loq - sc$loq) < 1e-14) &&
    all(abs(dat$theoretical_censoring_probability - sc$theoretical_censoring_probability) < 1e-14)
  add_check(paste("Checkpoint", id), valid, paste("righe=", nrow(dat),
    "; repliche=", data.table::uniqueN(dat$replicate_id)))
  add_check(paste("Seed per replica", id), seed_ok,
    "replicate_seed confrontato con la regola scenario × replica")
  checkpoint_parts[[id]] <- dat
}
checkpoint_results <- data.table::rbindlist(checkpoint_parts, use.names = TRUE, fill = TRUE)
data.table::setorderv(checkpoint_results, key_cols)
combined_sorted <- data.table::copy(combined); data.table::setorderv(combined_sorted, key_cols)
reconciled <- isTRUE(all.equal(as.data.frame(checkpoint_results), as.data.frame(combined_sorted),
  check.attributes = FALSE, tolerance = 0))
add_check("Combined uguale ai checkpoint", reconciled, "confronto record per record a tolleranza zero")
reverse <- combined[method == "reverse_km" & estimand != "mean"]
reverse_status_ok <- all(reverse[probability <= theoretical_censoring_probability,
  estimand_status == "theoretically_non_identifiable"]) &&
  all(reverse[probability > theoretical_censoring_probability &
    probability <= observed_censoring_proportion, estimand_status == "not_estimable_in_sample"]) &&
  all(reverse[estimand_status == "success", is.finite(estimate)]) &&
  all(reverse[estimand_status != "success", !is.finite(error_vs_population)])
add_check("Stati Reverse KM", reverse_status_ok &&
  all(combined[method == "reverse_km" & estimand == "mean", estimand_status == "non_identifiable"]),
  "identificabilità basata su probabilità teorica Gamma; valori finiti non sovrascrivono lo status")
execution_issues <- combined[estimate_status %in% c("failed", "non_converged") |
  method_eval_status %in% c("failed", "non_converged") |
  (!is.na(error_message) & nzchar(error_message)) |
  (!is.na(warnings) & nzchar(warnings))]
add_check("Errori, warning e fallimenti inattesi", nrow(execution_issues) == 0L,
  paste("record con fallimento/messaggio/warning=", nrow(execution_issues)))

audit <- data.table::rbindlist(checks, use.names = TRUE, fill = TRUE)
cat("=== Validazione pilot Gamma ===\n")
print(audit)
cat("\n=== Esito controlli ===\n")
if (any(audit$status == "anomalia")) {
  cat("Pilot non validato: exit code 1.\n", file = stderr())
  quit(save = "no", status = 1L)
}
cat("Pilot validato strutturalmente; nessuna conclusione comparativa definitiva. Exit code 0.\n")
invisible(audit)
