# Single stochastic imputation for left-censored lognormal data --------------
# Uses only the observed values, censoring flags and LOQ. Latent values belong
# to the evaluation layer and must never be passed to this function.
#
# If meanlog and sdlog are omitted, parameters are estimated once with the
# existing left-censored lognormal MLE. Alternatively, supply both estimates.
# Imputations sample from LogNormal(meanlog, sdlog) conditional on X < LOQ.
# This represents conditional value variability, not parameter uncertainty.

impute_left_censored_lognormal <- function(observed, meanlog = NULL, sdlog = NULL) {
  validate_observed_data(observed)

  supplied <- c(!is.null(meanlog), !is.null(sdlog))
  if (any(supplied) && !all(supplied))
    stop("Supply both meanlog and sdlog, or omit both to fit the censored MLE")
  if (all(supplied) && !(is.numeric(meanlog) && length(meanlog) == 1L &&
      is.finite(meanlog) && is.numeric(sdlog) && length(sdlog) == 1L &&
      is.finite(sdlog) && sdlog > 0))
    stop("meanlog and sdlog must be finite scalar estimates with sdlog > 0")
  if (any(observed$loq <= 0) || any(observed$value[!observed$censored] <= 0))
    stop("Lognormal imputation requires a positive LOQ and positive detected values")

  censored <- observed$censored
  n_censored <- sum(censored)
  if (!n_censored) {
    completed <- data.table::copy(observed)
    return(list(data = completed, diagnostics = list(
      status = "no_censored_values", n_censored = 0L, n_imputed = 0L,
      meanlog = NA_real_, sdlog = NA_real_, parameter_source = "not_required",
      warnings = character())))
  }

  warnings <- character()
  parameter_source <- "supplied"
  if (!all(supplied)) {
    fit <- apply_mle_method(observed)
    warnings <- fit$warnings
    if (!identical(fit$estimate_status, "success"))
      stop("Censored lognormal MLE is not usable (status: ", fit$estimate_status,
        "); no values were imputed")
    meanlog <- fit$parameters$meanlog
    sdlog <- fit$parameters$sdlog
    parameter_source <- "left_censored_mle"
  }

  valid_parameters <- is.numeric(meanlog) && length(meanlog) == 1L &&
    is.finite(meanlog) && is.numeric(sdlog) && length(sdlog) == 1L &&
    is.finite(sdlog) && sdlog > 0
  if (!valid_parameters)
    stop("meanlog and sdlog must be finite scalar estimates with sdlog > 0")

  log_p_below_loq <- stats::plnorm(observed$loq[1L], meanlog = meanlog,
    sdlog = sdlog, log.p = TRUE)
  if (length(log_p_below_loq) != 1L || !is.finite(log_p_below_loq) ||
      log_p_below_loq > 0)
    stop("The lognormal probability below LOQ is numerically unusable")

  # Work in log-probability space: plnorm(..., log.p=TRUE) avoids underflow
  # when the conditional event is very rare. runif is in [0, 1), so each draw
  # represents a probability strictly below F(LOQ).
  log_u <- log(stats::runif(n_censored)) + log_p_below_loq
  imputed <- stats::qlnorm(log_u, meanlog = meanlog, sdlog = sdlog, log.p = TRUE)
  if (any(!is.finite(imputed)) || any(imputed <= 0) || any(imputed >= observed$loq[1L]))
    stop("Conditional quantile sampling was not positive, finite, and strictly below LOQ")

  completed <- data.table::copy(observed)
  completed$value[censored] <- imputed
  if (any(completed$value[censored] <= 0) ||
      any(completed$value[censored] >= completed$loq[censored]) ||
      any(!is.finite(completed$value[censored])))
    stop("Imputation failed the positive, finite, and strict-below-LOQ checks")

  list(data = completed, diagnostics = list(
    status = "success", n_censored = n_censored, n_imputed = length(imputed),
    meanlog = unname(meanlog), sdlog = unname(sdlog),
    parameter_source = parameter_source, warnings = warnings))
}
