# Gamma-quantile design pilot only; the definitive run is not authorized.
# Run from repository root with: Rscript simulations/run_gamma_monte_carlo.R
if (!file.exists("R/00_config.R")) stop("Run this script from the repository root")

for (file in c("R/00_config.R", "R/01_generate_sample.R", "R/02_method_results.R",
               "R/03_methods_simple.R", "R/04_method_ros.R", "R/05_method_mle.R",
               "R/06_method_reverse_km.R", "R/07_inference.R", "R/08_single_replication.R",
               "R/09_evaluation.R", "R/12_primary_monte_carlo.R", "R/15_gamma_monte_carlo.R"))
  source(file)

gamma_pilot <- list(seed = 20261208L, n_replicates = 20L,
  methods = gamma_mc_methods, inference = FALSE,
  checkpoint_dir = "results/pilot_gamma_monte_carlo_gamma_quantile_loq_seed_20261208",
  run_type = "pilot")
stopifnot(identical(gamma_mc_config$distribution, "gamma"),
  abs(gamma_mc_config$shape - 1 / (exp(1) - 1)) < 1e-14,
  abs(gamma_mc_config$scale - sqrt(exp(1)) * (exp(1) - 1)) < 1e-14,
  identical(as.integer(gamma_mc_config$sample_sizes), c(30L, 100L, 500L)),
  identical(gamma_pilot$seed, 20261208L), identical(gamma_pilot$n_replicates, 20L),
  identical(gamma_pilot$inference, FALSE), identical(gamma_pilot$run_type, "pilot"))

if (dir.exists(gamma_pilot$checkpoint_dir)) {
  entries <- setdiff(list.files(gamma_pilot$checkpoint_dir, all.files = TRUE, no.. = TRUE), ".gitkeep")
  if (length(entries) && !"run_manifest.rds" %in% entries)
    stop("Pilot directory is non-empty without a resumable manifest; refusing to continue")
}

pilot <- run_gamma_monte_carlo(seed = gamma_pilot$seed,
  n_replicates = gamma_pilot$n_replicates, config = gamma_mc_config,
  methods = gamma_pilot$methods, checkpoint_dir = gamma_pilot$checkpoint_dir,
  run_type = gamma_pilot$run_type, checkpoint_every = 5L, resume = TRUE)
message("Gamma pilot complete: ", pilot$complete,
  "; scenario replicates: ", pilot$manifest$total_completed_replicates,
  "; rows: ", nrow(pilot$results), "; definitive run not started.")
