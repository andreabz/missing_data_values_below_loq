# Reverse Kaplan-Meier distribution and identifiable quantiles ----------------

reverse_km_quantile_status <- function(probs, estimates, p_cen,
                                        quantile_errors = character()) {
  estimands <- paste0("q", probs)
  statuses <- stats::setNames(rep("not_estimable_in_sample", length(probs)), estimands)
  for (i in seq_along(probs)) {
    name <- estimands[[i]]
    if (probs[[i]] <= p_cen) next
    error <- if (!is.null(names(quantile_errors)) && name %in% names(quantile_errors))
      quantile_errors[[name]] else NULL
    if (length(error) && !is.na(error) && nzchar(error)) {
      statuses[[name]] <- "computational_failure"
    } else if (is.finite(estimates[[name]])) {
      statuses[[name]] <- "success"
    } else {
      statuses[[name]] <- "not_returned"
    }
  }
  statuses
}

apply_reverse_km_method <- function(observed, replicate_id = NA_integer_,
                                    probs = c(0.025, 0.10, 0.50, 0.90, 0.975)) {
  ensure_censoring_packages_attached()
  validate_observed_data(observed)
  if (!is.numeric(probs) || !length(probs) || any(!is.finite(probs)) ||
      any(probs < 0 | probs > 1) || anyDuplicated(probs))
    stop("probs must be a non-empty numeric vector of unique finite values in [0, 1]")
  captured <- capture_conditions(NADA::cenfit(observed$value, observed$censored))
  fit <- captured$value
  q_names <- paste0("q", probs)
  if (inherits(fit, "method_error")) {
    q_errors <- stats::setNames(rep(fit$message, length(probs)), q_names)
    q_status <- stats::setNames(rep("computational_failure", length(probs)), q_names)
    return(new_method_result(replicate_id, "reverse_km", observed, "failed",
      warnings = captured$warnings, error = fit$message,
      estimates = list(quantiles = stats::setNames(rep(NA_real_, length(probs)), q_names),
        mean = NA_real_, median = NA_real_, sd = NA_real_, cv = NA_real_),
      details = list(identifiable_quantiles = stats::setNames(rep(FALSE, length(probs)), q_names),
        quantile_status = q_status, quantile_errors = q_errors)))
  }

  # NADA's reverse-KM quantile method can return NA even above the censoring
  # fraction (for example, beyond the estimable tail). Query each requested
  # probability separately and retain only values actually returned finite.
  p_cen <- mean(observed$censored)
  q <- stats::setNames(rep(NA_real_, length(probs)), q_names)
  quantile_warnings <- character()
  quantile_errors <- stats::setNames(character(), character())
  for (i in seq_along(probs)) {
    if (probs[i] <= p_cen) next
    qresult <- capture_conditions(quantile(fit, probs = probs[i]))
    quantile_warnings <- c(quantile_warnings, qresult$warnings)
    if (inherits(qresult$value, "method_error")) {
      quantile_errors[q_names[[i]]] <- qresult$value$message
      next
    }
    value <- suppressWarnings(as.numeric(qresult$value)[1L])
    if (length(value) == 1L && is.finite(value)) q[i] <- value
  }
  quantile_status <- reverse_km_quantile_status(probs, q, p_cen, quantile_errors)
  identifiable <- quantile_status == "success"
  median_index <- which(probs == 0.5)
  median_value <- if (length(median_index) == 1L && identifiable[median_index]) q[median_index] else NA_real_
  estimates <- list(quantiles = q, mean = NA_real_, median = median_value,
                    sd = NA_real_, cv = NA_real_)
  status <- if (any(quantile_status == "computational_failure") && !any(identifiable)) "failed" else
    if (all(identifiable)) "success" else if (any(identifiable)) "partial" else "non_identifiable"
  new_method_result(replicate_id, "reverse_km", observed, status,
    inference_status = "not_implemented", warnings = unique(c(captured$warnings, quantile_warnings)),
    error = if (length(quantile_errors)) paste(names(quantile_errors),
      unname(quantile_errors), sep = ": ", collapse = " | ") else NA_character_,
    estimates = estimates,
    details = list(fit = fit, identifiable_quantiles = setNames(identifiable, names(q)),
      quantile_status = quantile_status,
      non_identifiable_reason = "Quantiles at or below the common censoring proportion, and quantiles NADA does not return finitely, are unavailable.",
      quantile_errors = quantile_errors))
}
