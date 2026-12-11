# Reproducible checks for single stochastic lognormal imputation.
# Run from repository root: Rscript tests/manual/test_stochastic_imputation.R
if (!file.exists("R/00_config.R")) stop("Run from the repository root")
for (file in c("R/01_generate_sample.R", "R/02_method_results.R", "R/03_methods_simple.R",
               "R/04_method_ros.R", "R/05_method_mle.R", "R/18_stochastic_imputation.R"))
  source(file)

loq <- stats::qlnorm(.40, meanlog = 0, sdlog = 1)
uncensored <- data.frame(id = 1:4, value = c(.8, 1, 1.5, 2),
  censored = FALSE, loq = rep(loq, 4L))
unchanged <- impute_left_censored_lognormal(uncensored)
stopifnot(identical(unchanged$data, uncensored),
  unchanged$diagnostics$status == "no_censored_values",
  unchanged$diagnostics$n_imputed == 0L)

mixed <- data.frame(id = 1:6, value = c(rep(loq, 3L), 1, 1.5, 2),
  censored = c(rep(TRUE, 3L), rep(FALSE, 3L)), loq = rep(loq, 6L))
mixed_before <- mixed
set.seed(18001L)
imputed_a <- impute_left_censored_lognormal(mixed, meanlog = 0, sdlog = 1)
set.seed(18001L)
imputed_b <- impute_left_censored_lognormal(mixed, meanlog = 0, sdlog = 1)
stopifnot(identical(mixed, mixed_before), identical(imputed_a, imputed_b),
  imputed_a$diagnostics$status == "success",
  imputed_a$diagnostics$n_censored == 3L,
  imputed_a$diagnostics$n_imputed == 3L,
  identical(imputed_a$data$value[!mixed$censored], mixed$value[!mixed$censored]),
  all(is.finite(imputed_a$data$value[mixed$censored])),
  all(imputed_a$data$value[mixed$censored] < mixed$loq[mixed$censored]))

all_censored <- data.frame(id = 1:5, value = rep(loq, 5L),
  censored = TRUE, loq = rep(loq, 5L))
all_censored_error <- try(impute_left_censored_lognormal(all_censored), silent = TRUE)
stopifnot(inherits(all_censored_error, "try-error"),
  grepl("MLE is not usable", as.character(all_censored_error), fixed = TRUE))
all_censored_with_parameters <- impute_left_censored_lognormal(
  all_censored, meanlog = 0, sdlog = 1)
stopifnot(all_censored_with_parameters$diagnostics$n_imputed == nrow(all_censored),
  all(all_censored_with_parameters$data$value < loq))

weak_fit_data <- data.frame(id = 1:4, value = c(rep(loq, 3L), loq + .1),
  censored = c(TRUE, TRUE, TRUE, FALSE), loq = rep(loq, 4L))
weak_fit_error <- try(impute_left_censored_lognormal(weak_fit_data), silent = TRUE)
stopifnot(inherits(weak_fit_error, "try-error"),
  grepl("MLE is not usable", as.character(weak_fit_error), fixed = TRUE))

bad_parameters <- list(
  function() impute_left_censored_lognormal(mixed, meanlog = 0),
  function() impute_left_censored_lognormal(mixed, meanlog = Inf, sdlog = 1),
  function() impute_left_censored_lognormal(mixed, meanlog = 0, sdlog = 0),
  function() impute_left_censored_lognormal(mixed, meanlog = 0, sdlog = c(1, 2)))
stopifnot(all(vapply(bad_parameters, function(f) inherits(try(f(), silent = TRUE),
  "try-error"), logical(1))))

# CDF/quantile sampling remains usable when F(LOQ) underflows on the ordinary
# probability scale. The log-CDF and log-quantile paths retain this tail mass.
tiny_loq <- 1e-100
tiny_data <- data.frame(id = 1:20, value = rep(tiny_loq, 20L),
  censored = TRUE, loq = rep(tiny_loq, 20L))
set.seed(18002L)
tiny_result <- impute_left_censored_lognormal(tiny_data, meanlog = 0, sdlog = 1)
stopifnot(all(is.finite(tiny_result$data$value)),
  all(tiny_result$data$value > 0), all(tiny_result$data$value < tiny_loq))

# Compare many draws against the theoretical conditional distribution.
mu <- .2
sigma <- .8
conditional_loq <- stats::qlnorm(.40, meanlog = mu, sdlog = sigma)
n_draw <- 50000L
distribution_data <- data.frame(id = seq_len(n_draw),
  value = rep(conditional_loq, n_draw), censored = TRUE,
  loq = rep(conditional_loq, n_draw))
set.seed(18003L)
distribution_result <- impute_left_censored_lognormal(distribution_data,
  meanlog = mu, sdlog = sigma)
draws <- distribution_result$data$value
log_f_loq <- stats::plnorm(conditional_loq, mu, sigma, log.p = TRUE)
log_mean_theory <- mu + sigma^2 / 2 +
  stats::pnorm((log(conditional_loq) - mu - sigma^2) / sigma, log.p = TRUE) -
  stats::pnorm((log(conditional_loq) - mu) / sigma, log.p = TRUE)
mean_theory <- exp(log_mean_theory)
probabilities <- c(.10, .50, .90)
quantiles_theory <- stats::qlnorm(log_f_loq + log(probabilities),
  meanlog = mu, sdlog = sigma, log.p = TRUE)
u_conditional <- exp(stats::plnorm(draws, mu, sigma, log.p = TRUE) - log_f_loq)
ks_distance <- max(abs(sort(u_conditional) - (seq_len(n_draw) - .5) / n_draw))
stopifnot(all(is.finite(draws)), all(draws < conditional_loq),
  abs(mean(draws) - mean_theory) < .012,
  max(abs(stats::quantile(draws, probabilities, names = FALSE) - quantiles_theory)) < .018,
  ks_distance < .009)

# End-to-end n=100 lognormal sample, 40% theoretical censoring, fixed seed.
set.seed(18004L)
e2e_sample <- generate_left_censored_sample(100L,
  stats::qlnorm(.40, meanlog = 0, sdlog = 1), meanlog = 0, sdlog = 1)
e2e <- impute_left_censored_lognormal(as.data.frame(e2e_sample$observed))
censored <- e2e_sample$observed$censored
errors <- e2e$data$value[censored] - e2e_sample$truth[censored]
imputation_bias <- mean(errors)
imputation_rmse <- sqrt(mean(errors^2))
completed_stats <- c(mean = mean(e2e$data$value), median = stats::median(e2e$data$value),
  sd = stats::sd(e2e$data$value))
latent_stats <- c(mean = mean(e2e_sample$truth), median = stats::median(e2e_sample$truth),
  sd = stats::sd(e2e_sample$truth))
statistic_differences <- completed_stats - latent_stats
stopifnot(e2e$diagnostics$status == "success",
  e2e$diagnostics$parameter_source == "left_censored_mle",
  e2e$diagnostics$n_imputed == sum(censored),
  all(e2e$data$value[!censored] == e2e_sample$truth[!censored]),
  all(e2e$data$value[censored] < e2e_sample$metadata$loq),
  is.finite(imputation_bias), is.finite(imputation_rmse),
  all(is.finite(statistic_differences)))

cat("Single stochastic imputation checks passed.\n")
cat("Conditional draws: mean theory=", mean_theory,
  "; mean observed=", mean(draws), "; KS distance=", ks_distance, "\n", sep = "")
cat("End-to-end n=100, censored=", sum(censored), "; bias=", imputation_bias,
  "; RMSE=", imputation_rmse, "\n", sep = "")
cat("Completed minus latent statistics: ",
  paste(names(statistic_differences), format(statistic_differences, digits = 5),
    sep = "=", collapse = ", "), "\n", sep = "")
