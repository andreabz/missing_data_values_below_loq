# Gamma Monte Carlo comparative analysis

Run type: `pilot`; master seed: `20261208`; expected replicates per scenario: `20`.

**Pilot analysis only.** Twenty replicates per scenario support end-to-end verification and descriptive summaries; they do not support conclusive method comparisons, rankings, or general claims.

## Provenance and inputs

Manifest Git commit: `9816f833cca569488bdc3d43ca294091779633ec`; analysis-time Git commit: `d1aa9bd213df0ab41cc30ec6a54b1f30c55370bd`.
Manifest MD5: `680a74a4993b8d3304a736a64ff11a7e`; results MD5: `b0421ca8e9d10b8db401671636275b35`.
Analysis script MD5: `66cac665027db41fe5e45edc2b67499a`; protocol MD5: `5fa96065f4330724efa95aba81384cf1`.
Simulation-source fingerprint exception for historical pilot: `TRUE`. All other source hashes match the manifest exactly.

## Prespecified definitions

Signed error is `estimate − reference`. The sample-truth benchmark is paired within replicate and is not population bias. Population bias is the mean signed error relative to the theoretical Gamma target. RMSE is `sqrt(mean(error^2))`; population RMSE includes sampling variability and estimator error. Relative errors are secondary, use the named reference as denominator, require finite estimates/errors and a finite positive reference, and have no epsilon cutoff, winsorization, or truncation. No relative RMSE is reported.

A usable estimate is finite. For the first six methods, row status may be `success` or `partial` if the method is not failed/non-converged. Reverse-KM accuracy additionally requires a theoretically identifiable quantile with row status `success` and no quantile-specific error. Warnings are counted and do not alone exclude a valid estimate. Every metric reports its effective denominator.

## Design and empirical censoring

The two LOQs are fixed absolute thresholds inherited from the lognormal phase. Their Gamma censoring probabilities differ from the source lognormal percentages. The comparison with Part 1 changes both generating distribution and censoring intensity; it cannot isolate misspecification alone.

| Scenario | n | LOQ | LOQ value | Gamma p | Replicates | Mean empirical p | SD | Min | Max |
|---|---|---|---|---|---|---|---|---|---|
| n30_LOQ_from_LN_q10 | 30 | LOQ_from_LN_q10 | 0.27761 | 0.28006 | 20 | 0.28500 | 0.07834 | 0.10000 | 0.40000 |
| n100_LOQ_from_LN_q10 | 100 | LOQ_from_LN_q10 | 0.27761 | 0.28006 | 20 | 0.29050 | 0.05326 | 0.21000 | 0.40000 |
| n500_LOQ_from_LN_q10 | 500 | LOQ_from_LN_q10 | 0.27761 | 0.28006 | 20 | 0.27460 | 0.02535 | 0.23600 | 0.33400 |
| n30_LOQ_from_LN_q40 | 30 | LOQ_from_LN_q40 | 0.77620 | 0.47893 | 20 | 0.47833 | 0.07357 | 0.36667 | 0.63333 |
| n100_LOQ_from_LN_q40 | 100 | LOQ_from_LN_q40 | 0.77620 | 0.47893 | 20 | 0.46700 | 0.05732 | 0.35000 | 0.61000 |
| n500_LOQ_from_LN_q40 | 500 | LOQ_from_LN_q40 | 0.77620 | 0.47893 | 20 | 0.47560 | 0.02625 | 0.41800 | 0.52400 |

## Availability and status counts

Counts are by scenario × method × estimand. `n_metric` and `n_relative` are the effective denominators for the sample-truth benchmark; the accuracy tables report their own `n_metric` and `n_relative` for each benchmark. Availability is `n_usable / n_expected`. Status diagnostics can overlap when a computation error occurs on a theoretically non-identifiable estimand.

| Scenario | Method | Estimand | Expected | Finite | Usable | Unavailable | Non-finite | Finite excluded | Computational failures | Theoretical non-ID | Structural non-ID | Not estimable | Not returned | Warnings | Available (%) |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| n30_LOQ_from_LN_q10 | complete_case | cv | 20 | 20 | 20 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 |
| n30_LOQ_from_LN_q10 | complete_case | mean | 20 | 20 | 20 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 |
| n30_LOQ_from_LN_q10 | complete_case | median | 20 | 20 | 20 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 |
| n30_LOQ_from_LN_q10 | complete_case | sd | 20 | 20 | 20 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 |
| n30_LOQ_from_LN_q10 | mle_lognormal | cv | 20 | 20 | 20 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 |
| n30_LOQ_from_LN_q10 | mle_lognormal | mean | 20 | 20 | 20 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 |
| n30_LOQ_from_LN_q10 | mle_lognormal | median | 20 | 20 | 20 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 |
| n30_LOQ_from_LN_q10 | mle_lognormal | sd | 20 | 20 | 20 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 |
| n30_LOQ_from_LN_q10 | reverse_km | mean | 20 | 0 | 0 | 20 | 20 | 0 | 0 | 0 | 20 | 0 | 0 | 0 | 0 |
| n30_LOQ_from_LN_q10 | reverse_km | q0.025 | 20 | 0 | 0 | 20 | 20 | 0 | 0 | 20 | 0 | 0 | 0 | 0 | 0 |
| n30_LOQ_from_LN_q10 | reverse_km | q0.1 | 20 | 0 | 0 | 20 | 20 | 0 | 0 | 20 | 0 | 0 | 0 | 0 | 0 |
| n30_LOQ_from_LN_q10 | reverse_km | q0.5 | 20 | 20 | 20 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 |
| n30_LOQ_from_LN_q10 | reverse_km | q0.9 | 20 | 20 | 20 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 |
| n30_LOQ_from_LN_q10 | reverse_km | q0.975 | 20 | 0 | 0 | 20 | 20 | 0 | 0 | 0 | 0 | 0 | 20 | 0 | 0 |
| n30_LOQ_from_LN_q10 | ros_log | cv | 20 | 20 | 20 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 |
| n30_LOQ_from_LN_q10 | ros_log | mean | 20 | 20 | 20 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 |
| n30_LOQ_from_LN_q10 | ros_log | median | 20 | 20 | 20 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 |
| n30_LOQ_from_LN_q10 | ros_log | sd | 20 | 20 | 20 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 |
| n30_LOQ_from_LN_q10 | substitute_loq | cv | 20 | 20 | 20 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 |
| n30_LOQ_from_LN_q10 | substitute_loq | mean | 20 | 20 | 20 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 |
| n30_LOQ_from_LN_q10 | substitute_loq | median | 20 | 20 | 20 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 |
| n30_LOQ_from_LN_q10 | substitute_loq | sd | 20 | 20 | 20 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 |
| n30_LOQ_from_LN_q10 | substitute_loq_half | cv | 20 | 20 | 20 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 |
| n30_LOQ_from_LN_q10 | substitute_loq_half | mean | 20 | 20 | 20 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 |
| n30_LOQ_from_LN_q10 | substitute_loq_half | median | 20 | 20 | 20 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 |
| n30_LOQ_from_LN_q10 | substitute_loq_half | sd | 20 | 20 | 20 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 |
| n30_LOQ_from_LN_q10 | substitute_zero | cv | 20 | 20 | 20 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 |
| n30_LOQ_from_LN_q10 | substitute_zero | mean | 20 | 20 | 20 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 |
| n30_LOQ_from_LN_q10 | substitute_zero | median | 20 | 20 | 20 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 |
| n30_LOQ_from_LN_q10 | substitute_zero | sd | 20 | 20 | 20 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 |
| n100_LOQ_from_LN_q10 | complete_case | cv | 20 | 20 | 20 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 |
| n100_LOQ_from_LN_q10 | complete_case | mean | 20 | 20 | 20 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 |
| n100_LOQ_from_LN_q10 | complete_case | median | 20 | 20 | 20 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 |
| n100_LOQ_from_LN_q10 | complete_case | sd | 20 | 20 | 20 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 |
| n100_LOQ_from_LN_q10 | mle_lognormal | cv | 20 | 20 | 20 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 |
| n100_LOQ_from_LN_q10 | mle_lognormal | mean | 20 | 20 | 20 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 |
| n100_LOQ_from_LN_q10 | mle_lognormal | median | 20 | 20 | 20 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 |
| n100_LOQ_from_LN_q10 | mle_lognormal | sd | 20 | 20 | 20 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 |
| n100_LOQ_from_LN_q10 | reverse_km | mean | 20 | 0 | 0 | 20 | 20 | 0 | 0 | 0 | 20 | 0 | 0 | 0 | 0 |
| n100_LOQ_from_LN_q10 | reverse_km | q0.025 | 20 | 0 | 0 | 20 | 20 | 0 | 0 | 20 | 0 | 0 | 0 | 0 | 0 |
| n100_LOQ_from_LN_q10 | reverse_km | q0.1 | 20 | 0 | 0 | 20 | 20 | 0 | 0 | 20 | 0 | 0 | 0 | 0 | 0 |
| n100_LOQ_from_LN_q10 | reverse_km | q0.5 | 20 | 20 | 20 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 |
| n100_LOQ_from_LN_q10 | reverse_km | q0.9 | 20 | 20 | 20 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 |
| n100_LOQ_from_LN_q10 | reverse_km | q0.975 | 20 | 20 | 20 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 |
| n100_LOQ_from_LN_q10 | ros_log | cv | 20 | 20 | 20 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 |
| n100_LOQ_from_LN_q10 | ros_log | mean | 20 | 20 | 20 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 |
| n100_LOQ_from_LN_q10 | ros_log | median | 20 | 20 | 20 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 |
| n100_LOQ_from_LN_q10 | ros_log | sd | 20 | 20 | 20 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 |
| n100_LOQ_from_LN_q10 | substitute_loq | cv | 20 | 20 | 20 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 |
| n100_LOQ_from_LN_q10 | substitute_loq | mean | 20 | 20 | 20 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 |
| n100_LOQ_from_LN_q10 | substitute_loq | median | 20 | 20 | 20 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 |
| n100_LOQ_from_LN_q10 | substitute_loq | sd | 20 | 20 | 20 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 |
| n100_LOQ_from_LN_q10 | substitute_loq_half | cv | 20 | 20 | 20 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 |
| n100_LOQ_from_LN_q10 | substitute_loq_half | mean | 20 | 20 | 20 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 |
| n100_LOQ_from_LN_q10 | substitute_loq_half | median | 20 | 20 | 20 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 |
| n100_LOQ_from_LN_q10 | substitute_loq_half | sd | 20 | 20 | 20 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 |
| n100_LOQ_from_LN_q10 | substitute_zero | cv | 20 | 20 | 20 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 |
| n100_LOQ_from_LN_q10 | substitute_zero | mean | 20 | 20 | 20 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 |
| n100_LOQ_from_LN_q10 | substitute_zero | median | 20 | 20 | 20 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 |
| n100_LOQ_from_LN_q10 | substitute_zero | sd | 20 | 20 | 20 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 |
| n500_LOQ_from_LN_q10 | complete_case | cv | 20 | 20 | 20 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 |
| n500_LOQ_from_LN_q10 | complete_case | mean | 20 | 20 | 20 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 |
| n500_LOQ_from_LN_q10 | complete_case | median | 20 | 20 | 20 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 |
| n500_LOQ_from_LN_q10 | complete_case | sd | 20 | 20 | 20 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 |
| n500_LOQ_from_LN_q10 | mle_lognormal | cv | 20 | 20 | 20 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 |
| n500_LOQ_from_LN_q10 | mle_lognormal | mean | 20 | 20 | 20 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 |
| n500_LOQ_from_LN_q10 | mle_lognormal | median | 20 | 20 | 20 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 |
| n500_LOQ_from_LN_q10 | mle_lognormal | sd | 20 | 20 | 20 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 |
| n500_LOQ_from_LN_q10 | reverse_km | mean | 20 | 0 | 0 | 20 | 20 | 0 | 0 | 0 | 20 | 0 | 0 | 0 | 0 |
| n500_LOQ_from_LN_q10 | reverse_km | q0.025 | 20 | 0 | 0 | 20 | 20 | 0 | 0 | 20 | 0 | 0 | 0 | 0 | 0 |
| n500_LOQ_from_LN_q10 | reverse_km | q0.1 | 20 | 0 | 0 | 20 | 20 | 0 | 0 | 20 | 0 | 0 | 0 | 0 | 0 |
| n500_LOQ_from_LN_q10 | reverse_km | q0.5 | 20 | 20 | 20 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 |
| n500_LOQ_from_LN_q10 | reverse_km | q0.9 | 20 | 20 | 20 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 |
| n500_LOQ_from_LN_q10 | reverse_km | q0.975 | 20 | 20 | 20 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 |
| n500_LOQ_from_LN_q10 | ros_log | cv | 20 | 20 | 20 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 |
| n500_LOQ_from_LN_q10 | ros_log | mean | 20 | 20 | 20 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 |
| n500_LOQ_from_LN_q10 | ros_log | median | 20 | 20 | 20 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 |
| n500_LOQ_from_LN_q10 | ros_log | sd | 20 | 20 | 20 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 |
| n500_LOQ_from_LN_q10 | substitute_loq | cv | 20 | 20 | 20 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 |
| n500_LOQ_from_LN_q10 | substitute_loq | mean | 20 | 20 | 20 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 |
| n500_LOQ_from_LN_q10 | substitute_loq | median | 20 | 20 | 20 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 |
| n500_LOQ_from_LN_q10 | substitute_loq | sd | 20 | 20 | 20 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 |
| n500_LOQ_from_LN_q10 | substitute_loq_half | cv | 20 | 20 | 20 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 |
| n500_LOQ_from_LN_q10 | substitute_loq_half | mean | 20 | 20 | 20 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 |
| n500_LOQ_from_LN_q10 | substitute_loq_half | median | 20 | 20 | 20 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 |
| n500_LOQ_from_LN_q10 | substitute_loq_half | sd | 20 | 20 | 20 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 |
| n500_LOQ_from_LN_q10 | substitute_zero | cv | 20 | 20 | 20 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 |
| n500_LOQ_from_LN_q10 | substitute_zero | mean | 20 | 20 | 20 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 |
| n500_LOQ_from_LN_q10 | substitute_zero | median | 20 | 20 | 20 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 |
| n500_LOQ_from_LN_q10 | substitute_zero | sd | 20 | 20 | 20 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 |
| n30_LOQ_from_LN_q40 | complete_case | cv | 20 | 20 | 20 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 |
| n30_LOQ_from_LN_q40 | complete_case | mean | 20 | 20 | 20 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 |
| n30_LOQ_from_LN_q40 | complete_case | median | 20 | 20 | 20 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 |
| n30_LOQ_from_LN_q40 | complete_case | sd | 20 | 20 | 20 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 |
| n30_LOQ_from_LN_q40 | mle_lognormal | cv | 20 | 20 | 20 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 |
| n30_LOQ_from_LN_q40 | mle_lognormal | mean | 20 | 20 | 20 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 |
| n30_LOQ_from_LN_q40 | mle_lognormal | median | 20 | 20 | 20 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 |
| n30_LOQ_from_LN_q40 | mle_lognormal | sd | 20 | 20 | 20 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 |
| n30_LOQ_from_LN_q40 | reverse_km | mean | 20 | 0 | 0 | 20 | 20 | 0 | 0 | 0 | 20 | 0 | 0 | 0 | 0 |
| n30_LOQ_from_LN_q40 | reverse_km | q0.025 | 20 | 0 | 0 | 20 | 20 | 0 | 0 | 20 | 0 | 0 | 0 | 0 | 0 |
| n30_LOQ_from_LN_q40 | reverse_km | q0.1 | 20 | 0 | 0 | 20 | 20 | 0 | 0 | 20 | 0 | 0 | 0 | 0 | 0 |
| n30_LOQ_from_LN_q40 | reverse_km | q0.5 | 20 | 9 | 9 | 11 | 11 | 0 | 0 | 0 | 0 | 11 | 0 | 0 | 45 |
| n30_LOQ_from_LN_q40 | reverse_km | q0.9 | 20 | 20 | 20 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 |
| n30_LOQ_from_LN_q40 | reverse_km | q0.975 | 20 | 0 | 0 | 20 | 20 | 0 | 0 | 0 | 0 | 0 | 20 | 0 | 0 |
| n30_LOQ_from_LN_q40 | ros_log | cv | 20 | 20 | 20 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 |
| n30_LOQ_from_LN_q40 | ros_log | mean | 20 | 20 | 20 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 |
| n30_LOQ_from_LN_q40 | ros_log | median | 20 | 20 | 20 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 |
| n30_LOQ_from_LN_q40 | ros_log | sd | 20 | 20 | 20 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 |
| n30_LOQ_from_LN_q40 | substitute_loq | cv | 20 | 20 | 20 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 |
| n30_LOQ_from_LN_q40 | substitute_loq | mean | 20 | 20 | 20 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 |
| n30_LOQ_from_LN_q40 | substitute_loq | median | 20 | 20 | 20 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 |
| n30_LOQ_from_LN_q40 | substitute_loq | sd | 20 | 20 | 20 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 |
| n30_LOQ_from_LN_q40 | substitute_loq_half | cv | 20 | 20 | 20 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 |
| n30_LOQ_from_LN_q40 | substitute_loq_half | mean | 20 | 20 | 20 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 |
| n30_LOQ_from_LN_q40 | substitute_loq_half | median | 20 | 20 | 20 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 |
| n30_LOQ_from_LN_q40 | substitute_loq_half | sd | 20 | 20 | 20 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 |
| n30_LOQ_from_LN_q40 | substitute_zero | cv | 20 | 20 | 20 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 |
| n30_LOQ_from_LN_q40 | substitute_zero | mean | 20 | 20 | 20 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 |
| n30_LOQ_from_LN_q40 | substitute_zero | median | 20 | 20 | 20 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 |
| n30_LOQ_from_LN_q40 | substitute_zero | sd | 20 | 20 | 20 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 |
| n100_LOQ_from_LN_q40 | complete_case | cv | 20 | 20 | 20 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 |
| n100_LOQ_from_LN_q40 | complete_case | mean | 20 | 20 | 20 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 |
| n100_LOQ_from_LN_q40 | complete_case | median | 20 | 20 | 20 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 |
| n100_LOQ_from_LN_q40 | complete_case | sd | 20 | 20 | 20 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 |
| n100_LOQ_from_LN_q40 | mle_lognormal | cv | 20 | 20 | 20 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 |
| n100_LOQ_from_LN_q40 | mle_lognormal | mean | 20 | 20 | 20 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 |
| n100_LOQ_from_LN_q40 | mle_lognormal | median | 20 | 20 | 20 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 |
| n100_LOQ_from_LN_q40 | mle_lognormal | sd | 20 | 20 | 20 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 |
| n100_LOQ_from_LN_q40 | reverse_km | mean | 20 | 0 | 0 | 20 | 20 | 0 | 0 | 0 | 20 | 0 | 0 | 0 | 0 |
| n100_LOQ_from_LN_q40 | reverse_km | q0.025 | 20 | 0 | 0 | 20 | 20 | 0 | 0 | 20 | 0 | 0 | 0 | 0 | 0 |
| n100_LOQ_from_LN_q40 | reverse_km | q0.1 | 20 | 0 | 0 | 20 | 20 | 0 | 0 | 20 | 0 | 0 | 0 | 0 | 0 |
| n100_LOQ_from_LN_q40 | reverse_km | q0.5 | 20 | 16 | 16 | 4 | 4 | 0 | 0 | 0 | 0 | 4 | 0 | 0 | 80 |
| n100_LOQ_from_LN_q40 | reverse_km | q0.9 | 20 | 20 | 20 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 |
| n100_LOQ_from_LN_q40 | reverse_km | q0.975 | 20 | 20 | 20 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 |
| n100_LOQ_from_LN_q40 | ros_log | cv | 20 | 20 | 20 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 |
| n100_LOQ_from_LN_q40 | ros_log | mean | 20 | 20 | 20 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 |
| n100_LOQ_from_LN_q40 | ros_log | median | 20 | 20 | 20 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 |
| n100_LOQ_from_LN_q40 | ros_log | sd | 20 | 20 | 20 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 |
| n100_LOQ_from_LN_q40 | substitute_loq | cv | 20 | 20 | 20 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 |
| n100_LOQ_from_LN_q40 | substitute_loq | mean | 20 | 20 | 20 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 |
| n100_LOQ_from_LN_q40 | substitute_loq | median | 20 | 20 | 20 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 |
| n100_LOQ_from_LN_q40 | substitute_loq | sd | 20 | 20 | 20 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 |
| n100_LOQ_from_LN_q40 | substitute_loq_half | cv | 20 | 20 | 20 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 |
| n100_LOQ_from_LN_q40 | substitute_loq_half | mean | 20 | 20 | 20 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 |
| n100_LOQ_from_LN_q40 | substitute_loq_half | median | 20 | 20 | 20 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 |
| n100_LOQ_from_LN_q40 | substitute_loq_half | sd | 20 | 20 | 20 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 |
| n100_LOQ_from_LN_q40 | substitute_zero | cv | 20 | 20 | 20 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 |
| n100_LOQ_from_LN_q40 | substitute_zero | mean | 20 | 20 | 20 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 |
| n100_LOQ_from_LN_q40 | substitute_zero | median | 20 | 20 | 20 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 |
| n100_LOQ_from_LN_q40 | substitute_zero | sd | 20 | 20 | 20 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 |
| n500_LOQ_from_LN_q40 | complete_case | cv | 20 | 20 | 20 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 |
| n500_LOQ_from_LN_q40 | complete_case | mean | 20 | 20 | 20 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 |
| n500_LOQ_from_LN_q40 | complete_case | median | 20 | 20 | 20 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 |
| n500_LOQ_from_LN_q40 | complete_case | sd | 20 | 20 | 20 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 |
| n500_LOQ_from_LN_q40 | mle_lognormal | cv | 20 | 20 | 20 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 |
| n500_LOQ_from_LN_q40 | mle_lognormal | mean | 20 | 20 | 20 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 |
| n500_LOQ_from_LN_q40 | mle_lognormal | median | 20 | 20 | 20 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 |
| n500_LOQ_from_LN_q40 | mle_lognormal | sd | 20 | 20 | 20 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 |
| n500_LOQ_from_LN_q40 | reverse_km | mean | 20 | 0 | 0 | 20 | 20 | 0 | 0 | 0 | 20 | 0 | 0 | 0 | 0 |
| n500_LOQ_from_LN_q40 | reverse_km | q0.025 | 20 | 0 | 0 | 20 | 20 | 0 | 0 | 20 | 0 | 0 | 0 | 0 | 0 |
| n500_LOQ_from_LN_q40 | reverse_km | q0.1 | 20 | 0 | 0 | 20 | 20 | 0 | 0 | 20 | 0 | 0 | 0 | 0 | 0 |
| n500_LOQ_from_LN_q40 | reverse_km | q0.5 | 20 | 15 | 15 | 5 | 5 | 0 | 0 | 0 | 0 | 5 | 0 | 0 | 75 |
| n500_LOQ_from_LN_q40 | reverse_km | q0.9 | 20 | 20 | 20 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 |
| n500_LOQ_from_LN_q40 | reverse_km | q0.975 | 20 | 20 | 20 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 |
| n500_LOQ_from_LN_q40 | ros_log | cv | 20 | 20 | 20 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 |
| n500_LOQ_from_LN_q40 | ros_log | mean | 20 | 20 | 20 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 |
| n500_LOQ_from_LN_q40 | ros_log | median | 20 | 20 | 20 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 |
| n500_LOQ_from_LN_q40 | ros_log | sd | 20 | 20 | 20 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 |
| n500_LOQ_from_LN_q40 | substitute_loq | cv | 20 | 20 | 20 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 |
| n500_LOQ_from_LN_q40 | substitute_loq | mean | 20 | 20 | 20 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 |
| n500_LOQ_from_LN_q40 | substitute_loq | median | 20 | 20 | 20 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 |
| n500_LOQ_from_LN_q40 | substitute_loq | sd | 20 | 20 | 20 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 |
| n500_LOQ_from_LN_q40 | substitute_loq_half | cv | 20 | 20 | 20 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 |
| n500_LOQ_from_LN_q40 | substitute_loq_half | mean | 20 | 20 | 20 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 |
| n500_LOQ_from_LN_q40 | substitute_loq_half | median | 20 | 20 | 20 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 |
| n500_LOQ_from_LN_q40 | substitute_loq_half | sd | 20 | 20 | 20 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 |
| n500_LOQ_from_LN_q40 | substitute_zero | cv | 20 | 20 | 20 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 |
| n500_LOQ_from_LN_q40 | substitute_zero | mean | 20 | 20 | 20 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 |
| n500_LOQ_from_LN_q40 | substitute_zero | median | 20 | 20 | 20 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 |
| n500_LOQ_from_LN_q40 | substitute_zero | sd | 20 | 20 | 20 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 |

## Error summaries versus sample_truth

| Scenario | Method | Estimand | N metric | Mean signed error | Median signed error | RMSE | SD error | Q2.5% | Q25% | Q75% | Q97.5% | N relative | Relative excluded | Mean relative | Median relative | Rel Q2.5% | Rel Q25% | Rel Q75% | Rel Q97.5% |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| n30_LOQ_from_LN_q10 | complete_case | cv | 20 | -0.30711 | -0.31232 | 0.32211 | 0.09966 | -0.47997 | -0.39059 | -0.24313 | -0.12811 | 20 | 0 | -0.24914 | -0.25778 | -0.32255 | -0.28863 | -0.21952 | -0.12506 |
| n30_LOQ_from_LN_q10 | complete_case | mean | 20 | 0.60207 | 0.52034 | 0.68264 | 0.33008 | 0.31794 | 0.42607 | 0.63476 | 1.39970 | 20 | 0 | 0.38649 | 0.39591 | 0.14477 | 0.28404 | 0.49216 | 0.63043 |
| n30_LOQ_from_LN_q10 | complete_case | median | 20 | 0.60050 | 0.51214 | 0.72609 | 0.41877 | 0.15305 | 0.33292 | 0.71014 | 1.60838 | 20 | 0 | 0.85461 | 0.65326 | 0.10477 | 0.35474 | 0.94413 | 2.70728 |
| n30_LOQ_from_LN_q10 | complete_case | sd | 20 | 0.08883 | 0.04523 | 0.17964 | 0.16019 | -0.09614 | 0.00812 | 0.12385 | 0.45180 | 20 | 0 | 0.03422 | 0.02519 | -0.05935 | 0.00544 | 0.07026 | 0.12503 |
| n30_LOQ_from_LN_q10 | mle_lognormal | cv | 20 | 1.54235 | 1.04198 | 2.20660 | 1.61905 | 0.60419 | 0.79651 | 1.51355 | 5.53848 | 20 | 0 | 1.18215 | 0.87961 | 0.49849 | 0.71330 | 1.29771 | 3.51880 |
| n30_LOQ_from_LN_q10 | mle_lognormal | mean | 20 | 0.47629 | 0.30373 | 0.78661 | 0.64229 | 0.12279 | 0.20575 | 0.51780 | 1.98144 | 20 | 0 | 0.26322 | 0.20738 | 0.09720 | 0.14753 | 0.29674 | 0.80227 |
| n30_LOQ_from_LN_q10 | mle_lognormal | median | 20 | -0.14540 | -0.05200 | 0.23913 | 0.19477 | -0.53508 | -0.19778 | -0.01374 | 0.04177 | 20 | 0 | -0.12278 | -0.08209 | -0.38932 | -0.22383 | -0.01984 | 0.07472 |
| n30_LOQ_from_LN_q10 | mle_lognormal | sd | 20 | 5.21719 | 2.09957 | 12.03448 | 11.12652 | 1.00422 | 1.48948 | 4.40208 | 30.93438 | 20 | 0 | 1.95528 | 1.28557 | 0.67895 | 0.96942 | 1.97962 | 7.59082 |
| n30_LOQ_from_LN_q10 | reverse_km | q0.5 | 20 | -0.05084 | -0.02973 | 0.06604 | 0.04325 | -0.12716 | -0.08523 | -0.02012 | -0.00454 | 20 | 0 | -0.06801 | -0.03259 | -0.21246 | -0.12568 | -0.02229 | -0.00729 |
| n30_LOQ_from_LN_q10 | reverse_km | q0.9 | 20 | -0.07272 | -0.07254 | 0.08869 | 0.05209 | -0.18756 | -0.09100 | -0.03640 | -0.01005 | 20 | 0 | -0.01980 | -0.01804 | -0.04054 | -0.03080 | -0.00937 | -0.00173 |
| n30_LOQ_from_LN_q10 | reverse_km | q0.975 | 0 | — | — | — | — | — | — | — | — | 0 | 0 | — | — | — | — | — | — |
| n30_LOQ_from_LN_q10 | ros_log | cv | 20 | -0.03640 | -0.02639 | 0.04533 | 0.02771 | -0.09622 | -0.04450 | -0.01760 | -0.00664 | 20 | 0 | -0.03181 | -0.02058 | -0.09198 | -0.03666 | -0.01414 | -0.00549 |
| n30_LOQ_from_LN_q10 | ros_log | mean | 20 | 0.02774 | 0.02295 | 0.03475 | 0.02147 | 0.00631 | 0.01306 | 0.03273 | 0.08059 | 20 | 0 | 0.01888 | 0.01303 | 0.00326 | 0.00870 | 0.02220 | 0.05202 |
| n30_LOQ_from_LN_q10 | ros_log | median | 20 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 20 | 0 | 0 | 0 | 0 | 0 | 0 | 0 |
| n30_LOQ_from_LN_q10 | ros_log | sd | 20 | -0.02284 | -0.01697 | 0.03025 | 0.02035 | -0.07491 | -0.02449 | -0.01025 | -0.00490 | 20 | 0 | -0.01391 | -0.00777 | -0.04663 | -0.01820 | -0.00491 | -0.00225 |
| n30_LOQ_from_LN_q10 | substitute_loq | cv | 20 | -0.06863 | -0.06780 | 0.07461 | 0.03003 | -0.12099 | -0.08929 | -0.05020 | -0.01925 | 20 | 0 | -0.05616 | -0.05791 | -0.10066 | -0.06674 | -0.04541 | -0.01714 |
| n30_LOQ_from_LN_q10 | substitute_loq | mean | 20 | 0.05055 | 0.05021 | 0.05280 | 0.01567 | 0.02127 | 0.04056 | 0.05932 | 0.07644 | 20 | 0 | 0.03552 | 0.03619 | 0.00990 | 0.02623 | 0.04432 | 0.06494 |
| n30_LOQ_from_LN_q10 | substitute_loq | median | 20 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 20 | 0 | 0 | 0 | 0 | 0 | 0 | 0 |
| n30_LOQ_from_LN_q10 | substitute_loq | sd | 20 | -0.03903 | -0.04039 | 0.04026 | 0.01014 | -0.05559 | -0.04512 | -0.03182 | -0.02001 | 20 | 0 | -0.02298 | -0.02168 | -0.04229 | -0.02870 | -0.01722 | -0.00589 |
| n30_LOQ_from_LN_q10 | substitute_loq_half | cv | 20 | -0.01683 | -0.01253 | 0.02219 | 0.01485 | -0.04641 | -0.02919 | -0.00708 | 0.00148 | 20 | 0 | -0.01379 | -0.01015 | -0.03884 | -0.02079 | -0.00568 | 0.00056 |
| n30_LOQ_from_LN_q10 | substitute_loq_half | mean | 20 | 0.01099 | 0.00933 | 0.01409 | 0.00904 | -0.00224 | 0.00458 | 0.01621 | 0.02887 | 20 | 0 | 0.00825 | 0.00595 | -0.00064 | 0.00330 | 0.01429 | 0.02320 |
| n30_LOQ_from_LN_q10 | substitute_loq_half | median | 20 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 20 | 0 | 0 | 0 | 0 | 0 | 0 | 0 |
| n30_LOQ_from_LN_q10 | substitute_loq_half | sd | 20 | -0.00921 | -0.00813 | 0.01131 | 0.00674 | -0.02206 | -0.01384 | -0.00480 | 0.00060 | 20 | 0 | -0.00574 | -0.00456 | -0.01663 | -0.00697 | -0.00281 | -0.00009 |
| n30_LOQ_from_LN_q10 | substitute_zero | cv | 20 | 0.03948 | 0.04250 | 0.04273 | 0.01678 | 0.01149 | 0.02791 | 0.05035 | 0.06464 | 20 | 0 | 0.03227 | 0.03209 | 0.01014 | 0.02325 | 0.04200 | 0.05224 |
| n30_LOQ_from_LN_q10 | substitute_zero | mean | 20 | -0.02857 | -0.02653 | 0.03103 | 0.01244 | -0.05430 | -0.03360 | -0.02177 | -0.00943 | 20 | 0 | -0.01903 | -0.02059 | -0.03130 | -0.02415 | -0.01303 | -0.00568 |
| n30_LOQ_from_LN_q10 | substitute_zero | median | 20 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 20 | 0 | 0 | 0 | 0 | 0 | 0 | 0 |
| n30_LOQ_from_LN_q10 | substitute_zero | sd | 20 | 0.02229 | 0.02128 | 0.02360 | 0.00795 | 0.00836 | 0.01751 | 0.02753 | 0.03592 | 20 | 0 | 0.01253 | 0.01241 | 0.00436 | 0.00923 | 0.01625 | 0.02168 |
| n100_LOQ_from_LN_q10 | complete_case | cv | 20 | -0.31530 | -0.30091 | 0.32319 | 0.07279 | -0.47019 | -0.34431 | -0.26629 | -0.22319 | 20 | 0 | -0.23973 | -0.24081 | -0.31358 | -0.26098 | -0.21542 | -0.17903 |
| n100_LOQ_from_LN_q10 | complete_case | mean | 20 | 0.63064 | 0.61953 | 0.63961 | 0.10951 | 0.46300 | 0.54897 | 0.70464 | 0.80169 | 20 | 0 | 0.39115 | 0.36894 | 0.26084 | 0.32695 | 0.43227 | 0.60734 |
| n100_LOQ_from_LN_q10 | complete_case | median | 20 | 0.67653 | 0.58186 | 0.72527 | 0.26817 | 0.36240 | 0.49308 | 0.88667 | 1.20309 | 20 | 0 | 0.87355 | 0.72055 | 0.32506 | 0.54885 | 1.07215 | 1.84548 |
| n100_LOQ_from_LN_q10 | complete_case | sd | 20 | 0.12009 | 0.10045 | 0.14876 | 0.09007 | 0.03154 | 0.05784 | 0.13680 | 0.32969 | 20 | 0 | 0.05406 | 0.04560 | 0.01604 | 0.02778 | 0.06725 | 0.13867 |
| n100_LOQ_from_LN_q10 | mle_lognormal | cv | 20 | 1.41381 | 1.36237 | 1.45729 | 0.36250 | 0.86600 | 1.19690 | 1.51749 | 2.09410 | 20 | 0 | 1.08432 | 1.03868 | 0.72108 | 0.91054 | 1.16994 | 1.69050 |
| n100_LOQ_from_LN_q10 | mle_lognormal | mean | 20 | 0.40212 | 0.35764 | 0.42670 | 0.14644 | 0.24904 | 0.32937 | 0.46269 | 0.74920 | 20 | 0 | 0.24207 | 0.23077 | 0.16479 | 0.18853 | 0.28377 | 0.39244 |
| n100_LOQ_from_LN_q10 | mle_lognormal | median | 20 | -0.12621 | -0.10870 | 0.17528 | 0.12479 | -0.35965 | -0.19603 | -0.03427 | 0.04590 | 20 | 0 | -0.13001 | -0.12879 | -0.30386 | -0.20347 | -0.05395 | 0.07172 |
| n100_LOQ_from_LN_q10 | mle_lognormal | sd | 20 | 3.45727 | 3.21504 | 3.66269 | 1.24080 | 1.97437 | 2.80358 | 3.72206 | 6.35613 | 20 | 0 | 1.60657 | 1.47527 | 1.01125 | 1.29710 | 1.74477 | 2.74842 |
| n100_LOQ_from_LN_q10 | reverse_km | q0.5 | 20 | -0.02333 | -0.01640 | 0.02962 | 0.01872 | -0.06222 | -0.03456 | -0.00918 | -0.00310 | 20 | 0 | -0.02862 | -0.02036 | -0.07045 | -0.04875 | -0.00980 | -0.00329 |
| n100_LOQ_from_LN_q10 | reverse_km | q0.9 | 20 | -0.01822 | -0.01819 | 0.02246 | 0.01346 | -0.04613 | -0.02278 | -0.00978 | -0.00128 | 20 | 0 | -0.00430 | -0.00415 | -0.01053 | -0.00566 | -0.00186 | -0.00028 |
| n100_LOQ_from_LN_q10 | reverse_km | q0.975 | 20 | 0.50309 | 0.39061 | 0.62793 | 0.38553 | 0.07002 | 0.16618 | 0.81188 | 1.18890 | 20 | 0 | 0.06376 | 0.05355 | 0.01002 | 0.02500 | 0.08519 | 0.15603 |
| n100_LOQ_from_LN_q10 | ros_log | cv | 20 | -0.03349 | -0.03348 | 0.03649 | 0.01485 | -0.06427 | -0.03923 | -0.02344 | -0.01231 | 20 | 0 | -0.02590 | -0.02681 | -0.05016 | -0.03219 | -0.01672 | -0.00874 |
| n100_LOQ_from_LN_q10 | ros_log | mean | 20 | 0.02722 | 0.02750 | 0.02940 | 0.01140 | 0.01069 | 0.02026 | 0.03172 | 0.05251 | 20 | 0 | 0.01694 | 0.01672 | 0.00595 | 0.01177 | 0.02009 | 0.03327 |
| n100_LOQ_from_LN_q10 | ros_log | median | 20 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 20 | 0 | 0 | 0 | 0 | 0 | 0 | 0 |
| n100_LOQ_from_LN_q10 | ros_log | sd | 20 | -0.01958 | -0.01939 | 0.02130 | 0.00859 | -0.03749 | -0.02308 | -0.01329 | -0.00740 | 20 | 0 | -0.00949 | -0.01005 | -0.01857 | -0.01145 | -0.00536 | -0.00285 |
| n100_LOQ_from_LN_q10 | substitute_loq | cv | 20 | -0.06389 | -0.05720 | 0.06764 | 0.02277 | -0.11402 | -0.07342 | -0.04796 | -0.04018 | 20 | 0 | -0.04836 | -0.04515 | -0.07700 | -0.05585 | -0.03741 | -0.03116 |
| n100_LOQ_from_LN_q10 | substitute_loq | mean | 20 | 0.05164 | 0.04835 | 0.05278 | 0.01119 | 0.04007 | 0.04377 | 0.05579 | 0.07436 | 20 | 0 | 0.03248 | 0.02833 | 0.02045 | 0.02489 | 0.03780 | 0.05606 |
| n100_LOQ_from_LN_q10 | substitute_loq | median | 20 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 20 | 0 | 0 | 0 | 0 | 0 | 0 | 0 |
| n100_LOQ_from_LN_q10 | substitute_loq | sd | 20 | -0.03664 | -0.03559 | 0.03724 | 0.00682 | -0.04980 | -0.04003 | -0.03115 | -0.02871 | 20 | 0 | -0.01760 | -0.01706 | -0.02610 | -0.02130 | -0.01375 | -0.01066 |
| n100_LOQ_from_LN_q10 | substitute_loq_half | cv | 20 | -0.01479 | -0.01131 | 0.01697 | 0.00853 | -0.03324 | -0.01814 | -0.00942 | -0.00509 | 20 | 0 | -0.01120 | -0.00826 | -0.02387 | -0.01460 | -0.00773 | -0.00395 |
| n100_LOQ_from_LN_q10 | substitute_loq_half | mean | 20 | 0.01132 | 0.01055 | 0.01243 | 0.00527 | 0.00381 | 0.00789 | 0.01336 | 0.02204 | 20 | 0 | 0.00715 | 0.00536 | 0.00237 | 0.00455 | 0.00874 | 0.01606 |
| n100_LOQ_from_LN_q10 | substitute_loq_half | median | 20 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 20 | 0 | 0 | 0 | 0 | 0 | 0 | 0 |
| n100_LOQ_from_LN_q10 | substitute_loq_half | sd | 20 | -0.00863 | -0.00759 | 0.00935 | 0.00370 | -0.01568 | -0.01060 | -0.00644 | -0.00323 | 20 | 0 | -0.00416 | -0.00339 | -0.00822 | -0.00599 | -0.00266 | -0.00158 |
| n100_LOQ_from_LN_q10 | substitute_zero | cv | 20 | 0.03806 | 0.03505 | 0.04029 | 0.01357 | 0.02020 | 0.03136 | 0.04327 | 0.06666 | 20 | 0 | 0.02874 | 0.02834 | 0.01659 | 0.02338 | 0.03530 | 0.04356 |
| n100_LOQ_from_LN_q10 | substitute_zero | mean | 20 | -0.02900 | -0.02816 | 0.02964 | 0.00628 | -0.04134 | -0.03205 | -0.02506 | -0.01940 | 20 | 0 | -0.01818 | -0.01713 | -0.02995 | -0.02117 | -0.01518 | -0.00996 |
| n100_LOQ_from_LN_q10 | substitute_zero | median | 20 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 20 | 0 | 0 | 0 | 0 | 0 | 0 | 0 |
| n100_LOQ_from_LN_q10 | substitute_zero | sd | 20 | 0.02086 | 0.02064 | 0.02115 | 0.00360 | 0.01483 | 0.01840 | 0.02319 | 0.02677 | 20 | 0 | 0.00999 | 0.01012 | 0.00592 | 0.00801 | 0.01117 | 0.01491 |
| n500_LOQ_from_LN_q10 | complete_case | cv | 20 | -0.29269 | -0.29915 | 0.29458 | 0.03422 | -0.35884 | -0.31035 | -0.26903 | -0.24507 | 20 | 0 | -0.22452 | -0.22521 | -0.25029 | -0.23843 | -0.21047 | -0.19251 |
| n500_LOQ_from_LN_q10 | complete_case | mean | 20 | 0.58210 | 0.58462 | 0.58635 | 0.07226 | 0.47306 | 0.55427 | 0.61432 | 0.72927 | 20 | 0 | 0.35708 | 0.36251 | 0.29132 | 0.32514 | 0.38288 | 0.44335 |
| n500_LOQ_from_LN_q10 | complete_case | median | 20 | 0.62227 | 0.62053 | 0.63005 | 0.10128 | 0.50231 | 0.55013 | 0.66976 | 0.83709 | 20 | 0 | 0.75380 | 0.75765 | 0.58975 | 0.63020 | 0.79910 | 1.15103 |
| n500_LOQ_from_LN_q10 | complete_case | sd | 20 | 0.11156 | 0.10520 | 0.12024 | 0.04602 | 0.05783 | 0.08102 | 0.12661 | 0.21953 | 20 | 0 | 0.05167 | 0.05098 | 0.02731 | 0.04155 | 0.05843 | 0.08699 |
| n500_LOQ_from_LN_q10 | mle_lognormal | cv | 20 | 1.20583 | 1.16884 | 1.22598 | 0.22712 | 0.83589 | 1.13143 | 1.30374 | 1.68734 | 20 | 0 | 0.92508 | 0.90259 | 0.65154 | 0.84816 | 1.02974 | 1.19055 |
| n500_LOQ_from_LN_q10 | mle_lognormal | mean | 20 | 0.34793 | 0.33631 | 0.35380 | 0.06586 | 0.23983 | 0.30869 | 0.39012 | 0.47340 | 20 | 0 | 0.21274 | 0.21166 | 0.15016 | 0.18353 | 0.23411 | 0.28026 |
| n500_LOQ_from_LN_q10 | mle_lognormal | median | 20 | -0.09848 | -0.09405 | 0.10336 | 0.03220 | -0.16099 | -0.12126 | -0.07186 | -0.05458 | 20 | 0 | -0.11678 | -0.11476 | -0.16285 | -0.14557 | -0.09404 | -0.06381 |
| n500_LOQ_from_LN_q10 | mle_lognormal | sd | 20 | 2.85737 | 2.71683 | 2.92817 | 0.65665 | 1.84268 | 2.53539 | 3.17115 | 4.32492 | 20 | 0 | 1.33979 | 1.30436 | 0.89961 | 1.18735 | 1.51959 | 1.80476 |
| n500_LOQ_from_LN_q10 | reverse_km | q0.5 | 20 | -0.00337 | -0.00254 | 0.00410 | 0.00239 | -0.00879 | -0.00478 | -0.00188 | -0.00088 | 20 | 0 | -0.00408 | -0.00278 | -0.01036 | -0.00574 | -0.00217 | -0.00112 |
| n500_LOQ_from_LN_q10 | reverse_km | q0.9 | 20 | -0.00373 | -0.00372 | 0.00456 | 0.00270 | -0.00950 | -0.00483 | -0.00170 | -0.00061 | 20 | 0 | -0.00089 | -0.00082 | -0.00240 | -0.00126 | -0.00038 | -0.00014 |
| n500_LOQ_from_LN_q10 | reverse_km | q0.975 | 20 | 0.09026 | 0.06529 | 0.11933 | 0.08008 | 0.00299 | 0.02717 | 0.11806 | 0.26893 | 20 | 0 | 0.01186 | 0.00880 | 0.00039 | 0.00374 | 0.01675 | 0.03310 |
| n500_LOQ_from_LN_q10 | ros_log | cv | 20 | -0.03484 | -0.03486 | 0.03526 | 0.00559 | -0.04597 | -0.03788 | -0.03128 | -0.02569 | 20 | 0 | -0.02684 | -0.02598 | -0.03530 | -0.02872 | -0.02434 | -0.02006 |
| n500_LOQ_from_LN_q10 | ros_log | mean | 20 | 0.02882 | 0.02794 | 0.02916 | 0.00454 | 0.02090 | 0.02658 | 0.03097 | 0.03784 | 20 | 0 | 0.01768 | 0.01765 | 0.01303 | 0.01574 | 0.01893 | 0.02350 |
| n500_LOQ_from_LN_q10 | ros_log | median | 20 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 20 | 0 | 0 | 0 | 0 | 0 | 0 | 0 |
| n500_LOQ_from_LN_q10 | ros_log | sd | 20 | -0.02033 | -0.02009 | 0.02063 | 0.00359 | -0.02802 | -0.02241 | -0.01853 | -0.01496 | 20 | 0 | -0.00964 | -0.00934 | -0.01345 | -0.01087 | -0.00840 | -0.00696 |
| n500_LOQ_from_LN_q10 | substitute_loq | cv | 20 | -0.05895 | -0.05644 | 0.05946 | 0.00799 | -0.07219 | -0.06603 | -0.05211 | -0.04904 | 20 | 0 | -0.04521 | -0.04353 | -0.05316 | -0.04863 | -0.04191 | -0.03921 |
| n500_LOQ_from_LN_q10 | substitute_loq | mean | 20 | 0.04909 | 0.04809 | 0.04934 | 0.00508 | 0.04139 | 0.04510 | 0.05233 | 0.05843 | 20 | 0 | 0.03017 | 0.02852 | 0.02532 | 0.02708 | 0.03406 | 0.03612 |
| n500_LOQ_from_LN_q10 | substitute_loq | median | 20 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 20 | 0 | 0 | 0 | 0 | 0 | 0 | 0 |
| n500_LOQ_from_LN_q10 | substitute_loq | sd | 20 | -0.03471 | -0.03469 | 0.03482 | 0.00286 | -0.03928 | -0.03678 | -0.03279 | -0.02952 | 20 | 0 | -0.01642 | -0.01635 | -0.01961 | -0.01771 | -0.01514 | -0.01354 |
| n500_LOQ_from_LN_q10 | substitute_loq_half | cv | 20 | -0.01384 | -0.01371 | 0.01419 | 0.00321 | -0.01919 | -0.01624 | -0.01128 | -0.00864 | 20 | 0 | -0.01061 | -0.01047 | -0.01446 | -0.01195 | -0.00893 | -0.00685 |
| n500_LOQ_from_LN_q10 | substitute_loq_half | mean | 20 | 0.01097 | 0.01097 | 0.01120 | 0.00230 | 0.00673 | 0.00915 | 0.01270 | 0.01464 | 20 | 0 | 0.00675 | 0.00667 | 0.00418 | 0.00550 | 0.00784 | 0.00937 |
| n500_LOQ_from_LN_q10 | substitute_loq_half | median | 20 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 20 | 0 | 0 | 0 | 0 | 0 | 0 | 0 |
| n500_LOQ_from_LN_q10 | substitute_loq_half | sd | 20 | -0.00832 | -0.00826 | 0.00846 | 0.00161 | -0.01084 | -0.00925 | -0.00733 | -0.00546 | 20 | 0 | -0.00394 | -0.00372 | -0.00531 | -0.00460 | -0.00336 | -0.00269 |
| n500_LOQ_from_LN_q10 | substitute_zero | cv | 20 | 0.03437 | 0.03548 | 0.03468 | 0.00472 | 0.02493 | 0.03300 | 0.03670 | 0.04145 | 20 | 0 | 0.02636 | 0.02715 | 0.02075 | 0.02489 | 0.02812 | 0.03077 |
| n500_LOQ_from_LN_q10 | substitute_zero | mean | 20 | -0.02714 | -0.02724 | 0.02731 | 0.00309 | -0.03275 | -0.02839 | -0.02669 | -0.02190 | 20 | 0 | -0.01667 | -0.01717 | -0.01966 | -0.01781 | -0.01613 | -0.01238 |
| n500_LOQ_from_LN_q10 | substitute_zero | median | 20 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 20 | 0 | 0 | 0 | 0 | 0 | 0 | 0 |
| n500_LOQ_from_LN_q10 | substitute_zero | sd | 20 | 0.01955 | 0.01958 | 0.01963 | 0.00187 | 0.01677 | 0.01816 | 0.02049 | 0.02297 | 20 | 0 | 0.00924 | 0.00942 | 0.00751 | 0.00825 | 0.00998 | 0.01108 |
| n30_LOQ_from_LN_q40 | complete_case | cv | 20 | -0.50763 | -0.48894 | 0.51832 | 0.10744 | -0.72424 | -0.58146 | -0.43296 | -0.35596 | 20 | 0 | -0.41916 | -0.41712 | -0.54544 | -0.45978 | -0.37071 | -0.30376 |
| n30_LOQ_from_LN_q40 | complete_case | mean | 20 | 1.18458 | 1.14371 | 1.21488 | 0.27663 | 0.90356 | 0.98492 | 1.21266 | 1.84672 | 20 | 0 | 0.78718 | 0.76871 | 0.53314 | 0.60007 | 0.86269 | 1.30239 |
| n30_LOQ_from_LN_q40 | complete_case | median | 20 | 1.31015 | 1.29269 | 1.37284 | 0.42075 | 0.72547 | 0.97978 | 1.65840 | 1.99978 | 20 | 0 | 1.68210 | 1.35845 | 0.69747 | 1.03728 | 2.00789 | 3.99372 |
| n30_LOQ_from_LN_q40 | complete_case | sd | 20 | 0.07444 | 0.07120 | 0.23738 | 0.23126 | -0.28649 | -0.05376 | 0.17457 | 0.51098 | 20 | 0 | 0.02810 | 0.03635 | -0.15096 | -0.03781 | 0.08612 | 0.22318 |
| n30_LOQ_from_LN_q40 | mle_lognormal | cv | 20 | 0.55734 | 0.45142 | 0.69490 | 0.42583 | 0.05499 | 0.30943 | 0.65910 | 1.59440 | 20 | 0 | 0.44629 | 0.38206 | 0.04155 | 0.24013 | 0.64103 | 1.03463 |
| n30_LOQ_from_LN_q40 | mle_lognormal | mean | 20 | 0.19943 | 0.15855 | 0.21716 | 0.08815 | 0.11124 | 0.13919 | 0.25206 | 0.38892 | 20 | 0 | 0.12898 | 0.10917 | 0.07305 | 0.09883 | 0.16126 | 0.22790 |
| n30_LOQ_from_LN_q40 | mle_lognormal | median | 20 | 0.01057 | 0.03214 | 0.08601 | 0.08758 | -0.17370 | -0.01565 | 0.07214 | 0.11455 | 20 | 0 | 0.03060 | 0.03809 | -0.14971 | -0.01646 | 0.11183 | 0.17690 |
| n30_LOQ_from_LN_q40 | mle_lognormal | sd | 20 | 1.23686 | 1.11490 | 1.47128 | 0.81746 | 0.20383 | 0.66382 | 1.48349 | 2.99064 | 20 | 0 | 0.64189 | 0.51247 | 0.14765 | 0.37021 | 0.86877 | 1.39328 |
| n30_LOQ_from_LN_q40 | reverse_km | q0.5 | 9 | -0.04250 | -0.02607 | 0.05874 | 0.04300 | -0.12004 | -0.07108 | -0.00827 | -0.00446 | 9 | 0 | -0.03898 | -0.02452 | -0.09879 | -0.05610 | -0.01035 | -0.00344 |
| n30_LOQ_from_LN_q40 | reverse_km | q0.9 | 20 | -0.04506 | -0.02134 | 0.07190 | 0.05749 | -0.18544 | -0.04658 | -0.00842 | -0.00273 | 20 | 0 | -0.01169 | -0.00518 | -0.04822 | -0.01290 | -0.00232 | -0.00075 |
| n30_LOQ_from_LN_q40 | reverse_km | q0.975 | 0 | — | — | — | — | — | — | — | — | 0 | 0 | — | — | — | — | — | — |
| n30_LOQ_from_LN_q40 | ros_log | cv | 20 | -0.09345 | -0.07514 | 0.11948 | 0.07638 | -0.23072 | -0.13803 | -0.06177 | 0.04093 | 20 | 0 | -0.08292 | -0.06526 | -0.20951 | -0.12489 | -0.04670 | 0.02395 |
| n30_LOQ_from_LN_q40 | ros_log | mean | 20 | 0.08174 | 0.07058 | 0.10562 | 0.06863 | -0.02498 | 0.04707 | 0.10482 | 0.21846 | 20 | 0 | 0.05393 | 0.04236 | -0.01856 | 0.03155 | 0.08067 | 0.14086 |
| n30_LOQ_from_LN_q40 | ros_log | median | 20 | 0.03925 | 0 | 0.10726 | 0.10241 | -0.16388 | 0 | 0.12624 | 0.20237 | 20 | 0 | 0.05327 | 0 | -0.26491 | 0 | 0.15905 | 0.30019 |
| n30_LOQ_from_LN_q40 | ros_log | sd | 20 | -0.06240 | -0.05015 | 0.08192 | 0.05447 | -0.18501 | -0.07559 | -0.02773 | 0.00745 | 20 | 0 | -0.03631 | -0.02696 | -0.09821 | -0.05251 | -0.01560 | 0.00354 |
| n30_LOQ_from_LN_q40 | substitute_loq | cv | 20 | -0.27389 | -0.27069 | 0.28416 | 0.07769 | -0.42142 | -0.32113 | -0.20942 | -0.15594 | 20 | 0 | -0.22595 | -0.21833 | -0.31333 | -0.27554 | -0.19077 | -0.12952 |
| n30_LOQ_from_LN_q40 | substitute_loq | mean | 20 | 0.24901 | 0.24988 | 0.25289 | 0.04526 | 0.16601 | 0.22866 | 0.28255 | 0.32073 | 20 | 0 | 0.16879 | 0.16924 | 0.08986 | 0.12701 | 0.20163 | 0.27244 |
| n30_LOQ_from_LN_q40 | substitute_loq | median | 20 | 0.06402 | 0.01932 | 0.11008 | 0.09187 | 0 | 0 | 0.10525 | 0.27284 | 20 | 0 | 0.11247 | 0.02250 | 0 | 0 | 0.15335 | 0.60393 |
| n30_LOQ_from_LN_q40 | substitute_loq | sd | 20 | -0.17343 | -0.16947 | 0.17680 | 0.03527 | -0.23983 | -0.18580 | -0.15386 | -0.11894 | 20 | 0 | -0.09806 | -0.09889 | -0.14834 | -0.12172 | -0.06917 | -0.05065 |
| n30_LOQ_from_LN_q40 | substitute_loq_half | cv | 20 | -0.08290 | -0.08715 | 0.09234 | 0.04174 | -0.14322 | -0.11461 | -0.05678 | -0.00780 | 20 | 0 | -0.06840 | -0.06962 | -0.11731 | -0.09615 | -0.03788 | -0.00730 |
| n30_LOQ_from_LN_q40 | substitute_loq_half | mean | 20 | 0.06337 | 0.07290 | 0.07054 | 0.03179 | 0.00300 | 0.04097 | 0.08540 | 0.10894 | 20 | 0 | 0.04282 | 0.04547 | 0.00202 | 0.02562 | 0.06126 | 0.07640 |
| n30_LOQ_from_LN_q40 | substitute_loq_half | median | 20 | -0.09122 | -0.05496 | 0.13484 | 0.10188 | -0.26890 | -0.17468 | 0 | 0 | 20 | 0 | -0.13073 | -0.08952 | -0.40908 | -0.19802 | 0 | 0 |
| n30_LOQ_from_LN_q40 | substitute_loq_half | sd | 20 | -0.05177 | -0.05407 | 0.05755 | 0.02578 | -0.10091 | -0.06021 | -0.02971 | -0.00926 | 20 | 0 | -0.02925 | -0.02735 | -0.05454 | -0.04149 | -0.01656 | -0.00531 |
| n30_LOQ_from_LN_q40 | substitute_zero | cv | 20 | 0.17435 | 0.15702 | 0.18843 | 0.07333 | 0.05406 | 0.13823 | 0.22835 | 0.29377 | 20 | 0 | 0.14329 | 0.13769 | 0.04433 | 0.11800 | 0.18122 | 0.23721 |
| n30_LOQ_from_LN_q40 | substitute_zero | mean | 20 | -0.12227 | -0.11682 | 0.12835 | 0.04005 | -0.18898 | -0.14272 | -0.10278 | -0.05030 | 20 | 0 | -0.08315 | -0.07829 | -0.13206 | -0.11320 | -0.06897 | -0.02602 |
| n30_LOQ_from_LN_q40 | substitute_zero | median | 20 | -0.24646 | -0.30068 | 0.34950 | 0.25424 | -0.65699 | -0.37874 | 0 | 0 | 20 | 0 | -0.37392 | -0.38537 | -1 | -0.58897 | 0 | 0 |
| n30_LOQ_from_LN_q40 | substitute_zero | sd | 20 | 0.08198 | 0.07629 | 0.08541 | 0.02459 | 0.04023 | 0.07235 | 0.09328 | 0.12827 | 20 | 0 | 0.04649 | 0.04718 | 0.01693 | 0.03640 | 0.05518 | 0.08072 |
| n100_LOQ_from_LN_q40 | complete_case | cv | 20 | -0.49219 | -0.48646 | 0.49827 | 0.07962 | -0.65360 | -0.53690 | -0.43980 | -0.37640 | 20 | 0 | -0.39207 | -0.39070 | -0.46020 | -0.42193 | -0.36645 | -0.32729 |
| n100_LOQ_from_LN_q40 | complete_case | mean | 20 | 1.23731 | 1.23987 | 1.25732 | 0.22924 | 0.88161 | 1.09580 | 1.39038 | 1.60854 | 20 | 0 | 0.75067 | 0.73263 | 0.50909 | 0.65172 | 0.81553 | 1.10242 |
| n100_LOQ_from_LN_q40 | complete_case | median | 20 | 1.25798 | 1.30087 | 1.30674 | 0.36283 | 0.74161 | 0.96979 | 1.47793 | 1.89370 | 20 | 0 | 1.45548 | 1.33511 | 0.71843 | 0.87244 | 1.79211 | 2.64927 |
| n100_LOQ_from_LN_q40 | complete_case | sd | 20 | 0.13195 | 0.12507 | 0.19432 | 0.14635 | -0.06378 | 0.02620 | 0.19959 | 0.44219 | 20 | 0 | 0.05979 | 0.05467 | -0.03781 | 0.01375 | 0.09390 | 0.20219 |
| n100_LOQ_from_LN_q40 | mle_lognormal | cv | 20 | 0.58954 | 0.61723 | 0.64993 | 0.28071 | 0.09046 | 0.43672 | 0.74049 | 1.10551 | 20 | 0 | 0.46272 | 0.49055 | 0.07753 | 0.36923 | 0.52501 | 0.80959 |
| n100_LOQ_from_LN_q40 | mle_lognormal | mean | 20 | 0.21180 | 0.21268 | 0.22332 | 0.07265 | 0.09558 | 0.15169 | 0.25638 | 0.33928 | 20 | 0 | 0.12416 | 0.12632 | 0.07354 | 0.10274 | 0.14766 | 0.18550 |
| n100_LOQ_from_LN_q40 | mle_lognormal | median | 20 | -0.02498 | -0.01344 | 0.07742 | 0.07518 | -0.17637 | -0.07217 | 0.02737 | 0.07026 | 20 | 0 | -0.01500 | -0.01777 | -0.13028 | -0.06964 | 0.03339 | 0.10923 |
| n100_LOQ_from_LN_q40 | mle_lognormal | sd | 20 | 1.41916 | 1.35049 | 1.57743 | 0.70657 | 0.23924 | 1.04888 | 1.74421 | 2.78826 | 20 | 0 | 0.64965 | 0.65881 | 0.15728 | 0.55841 | 0.73685 | 1.12759 |
| n100_LOQ_from_LN_q40 | reverse_km | q0.5 | 16 | -0.02306 | -0.01559 | 0.03238 | 0.02348 | -0.07228 | -0.02804 | -0.00684 | -0.00285 | 16 | 0 | -0.02359 | -0.01294 | -0.07675 | -0.02557 | -0.00625 | -0.00324 |
| n100_LOQ_from_LN_q40 | reverse_km | q0.9 | 20 | -0.02871 | -0.02199 | 0.03820 | 0.02584 | -0.08558 | -0.04158 | -0.00806 | -0.00181 | 20 | 0 | -0.00672 | -0.00433 | -0.01945 | -0.01045 | -0.00185 | -0.00045 |
| n100_LOQ_from_LN_q40 | reverse_km | q0.975 | 20 | 0.42780 | 0.28076 | 0.53454 | 0.32881 | 0.05911 | 0.14104 | 0.78407 | 0.91502 | 20 | 0 | 0.05697 | 0.03809 | 0.00941 | 0.02003 | 0.09198 | 0.13013 |
| n100_LOQ_from_LN_q40 | ros_log | cv | 20 | -0.09475 | -0.09039 | 0.10028 | 0.03371 | -0.17102 | -0.10654 | -0.07384 | -0.04607 | 20 | 0 | -0.07767 | -0.07702 | -0.14990 | -0.08930 | -0.05825 | -0.03305 |
| n100_LOQ_from_LN_q40 | ros_log | mean | 20 | 0.08762 | 0.08862 | 0.09363 | 0.03387 | 0.03471 | 0.07081 | 0.10560 | 0.15412 | 20 | 0 | 0.05249 | 0.04958 | 0.02392 | 0.03943 | 0.06087 | 0.10124 |
| n100_LOQ_from_LN_q40 | ros_log | median | 20 | 0.02835 | 0 | 0.05203 | 0.04476 | 0 | 0 | 0.06404 | 0.11092 | 20 | 0 | 0.03745 | 0 | 0 | 0 | 0.07270 | 0.17166 |
| n100_LOQ_from_LN_q40 | ros_log | sd | 20 | -0.06031 | -0.06073 | 0.06534 | 0.02579 | -0.11088 | -0.07413 | -0.04815 | -0.02072 | 20 | 0 | -0.02989 | -0.02743 | -0.06393 | -0.03747 | -0.02173 | -0.00962 |
| n100_LOQ_from_LN_q40 | substitute_loq | cv | 20 | -0.24678 | -0.24622 | 0.25300 | 0.05717 | -0.36112 | -0.27167 | -0.20450 | -0.16486 | 20 | 0 | -0.19663 | -0.18603 | -0.26326 | -0.22514 | -0.17551 | -0.14452 |
| n100_LOQ_from_LN_q40 | substitute_loq | mean | 20 | 0.24024 | 0.24052 | 0.24184 | 0.02845 | 0.19756 | 0.21918 | 0.25743 | 0.29264 | 20 | 0 | 0.14827 | 0.14357 | 0.09523 | 0.12221 | 0.17133 | 0.22077 |
| n100_LOQ_from_LN_q40 | substitute_loq | median | 20 | 0.02438 | 0 | 0.06505 | 0.06187 | 0 | 0 | 0 | 0.18688 | 20 | 0 | 0.04070 | 0 | 0 | 0 | 0 | 0.32265 |
| n100_LOQ_from_LN_q40 | substitute_loq | sd | 20 | -0.15923 | -0.15668 | 0.15985 | 0.01440 | -0.19280 | -0.16437 | -0.15221 | -0.14008 | 20 | 0 | -0.07876 | -0.07486 | -0.11872 | -0.08770 | -0.06513 | -0.05735 |
| n100_LOQ_from_LN_q40 | substitute_loq_half | cv | 20 | -0.07120 | -0.06955 | 0.07402 | 0.02076 | -0.11894 | -0.07836 | -0.05684 | -0.04630 | 20 | 0 | -0.05683 | -0.05092 | -0.08858 | -0.06443 | -0.04713 | -0.03908 |
| n100_LOQ_from_LN_q40 | substitute_loq_half | mean | 20 | 0.05900 | 0.05768 | 0.06014 | 0.01196 | 0.04260 | 0.05028 | 0.06755 | 0.08003 | 20 | 0 | 0.03625 | 0.03457 | 0.02366 | 0.02866 | 0.04051 | 0.05990 |
| n100_LOQ_from_LN_q40 | substitute_loq_half | median | 20 | -0.04354 | 0 | 0.09917 | 0.09141 | -0.25802 | 0 | 0 | 0 | 20 | 0 | -0.06677 | 0 | -0.39898 | 0 | 0 | 0 |
| n100_LOQ_from_LN_q40 | substitute_loq_half | sd | 20 | -0.04595 | -0.04492 | 0.04675 | 0.00880 | -0.06329 | -0.05138 | -0.04040 | -0.03321 | 20 | 0 | -0.02279 | -0.02081 | -0.03907 | -0.02473 | -0.01887 | -0.01436 |
| n100_LOQ_from_LN_q40 | substitute_zero | cv | 20 | 0.15767 | 0.14504 | 0.16575 | 0.05245 | 0.08130 | 0.12392 | 0.18322 | 0.27483 | 20 | 0 | 0.12500 | 0.12459 | 0.07144 | 0.09477 | 0.14142 | 0.19147 |
| n100_LOQ_from_LN_q40 | substitute_zero | mean | 20 | -0.12224 | -0.12098 | 0.12404 | 0.02159 | -0.16089 | -0.13414 | -0.10825 | -0.08517 | 20 | 0 | -0.07577 | -0.07307 | -0.12201 | -0.08771 | -0.05909 | -0.04102 |
| n100_LOQ_from_LN_q40 | substitute_zero | median | 20 | -0.11146 | 0 | 0.25375 | 0.23388 | -0.64612 | 0 | 0 | 0 | 20 | 0 | -0.17424 | 0 | -1 | 0 | 0 | 0 |
| n100_LOQ_from_LN_q40 | substitute_zero | sd | 20 | 0.07890 | 0.07902 | 0.07944 | 0.00953 | 0.06155 | 0.07354 | 0.08388 | 0.09478 | 20 | 0 | 0.03903 | 0.03657 | 0.02544 | 0.03127 | 0.04625 | 0.05518 |
| n500_LOQ_from_LN_q40 | complete_case | cv | 20 | -0.50327 | -0.49350 | 0.50460 | 0.03764 | -0.56839 | -0.53694 | -0.48175 | -0.44158 | 20 | 0 | -0.38113 | -0.37576 | -0.42479 | -0.40252 | -0.36371 | -0.34144 |
| n500_LOQ_from_LN_q40 | complete_case | mean | 20 | 1.28206 | 1.28080 | 1.28528 | 0.09334 | 1.09627 | 1.25604 | 1.31086 | 1.46717 | 20 | 0 | 0.76651 | 0.74401 | 0.64209 | 0.72562 | 0.82803 | 0.89956 |
| n500_LOQ_from_LN_q40 | complete_case | median | 20 | 1.29262 | 1.26708 | 1.30761 | 0.20260 | 0.98324 | 1.19609 | 1.32766 | 1.73393 | 20 | 0 | 1.52661 | 1.40739 | 0.96011 | 1.31424 | 1.75220 | 2.37167 |
| n500_LOQ_from_LN_q40 | complete_case | sd | 20 | 0.20565 | 0.18127 | 0.21871 | 0.07640 | 0.09201 | 0.16120 | 0.24646 | 0.34489 | 20 | 0 | 0.09181 | 0.08122 | 0.04623 | 0.07343 | 0.10799 | 0.15706 |
| n500_LOQ_from_LN_q40 | mle_lognormal | cv | 20 | 0.56693 | 0.58139 | 0.58465 | 0.14657 | 0.35857 | 0.45269 | 0.64023 | 0.86869 | 20 | 0 | 0.43087 | 0.45265 | 0.26796 | 0.34180 | 0.49598 | 0.64412 |
| n500_LOQ_from_LN_q40 | mle_lognormal | mean | 20 | 0.19747 | 0.19638 | 0.20023 | 0.03398 | 0.13872 | 0.17280 | 0.22221 | 0.24893 | 20 | 0 | 0.11770 | 0.11481 | 0.08664 | 0.10374 | 0.12971 | 0.15263 |
| n500_LOQ_from_LN_q40 | mle_lognormal | median | 20 | 0.01362 | 0.01352 | 0.03696 | 0.03525 | -0.06587 | -0.00053 | 0.04404 | 0.05285 | 20 | 0 | 0.01950 | 0.01493 | -0.06350 | -0.00058 | 0.05368 | 0.07224 |
| n500_LOQ_from_LN_q40 | mle_lognormal | sd | 20 | 1.32950 | 1.41372 | 1.36966 | 0.33780 | 0.81682 | 1.01843 | 1.48837 | 1.96884 | 20 | 0 | 0.60128 | 0.61867 | 0.37857 | 0.48271 | 0.69017 | 0.89513 |
| n500_LOQ_from_LN_q40 | reverse_km | q0.5 | 15 | -0.00421 | -0.00305 | 0.00530 | 0.00334 | -0.01110 | -0.00581 | -0.00186 | -0.00093 | 15 | 0 | -0.00465 | -0.00289 | -0.01226 | -0.00649 | -0.00213 | -0.00099 |
| n500_LOQ_from_LN_q40 | reverse_km | q0.9 | 20 | -0.00379 | -0.00293 | 0.00534 | 0.00387 | -0.01367 | -0.00485 | -0.00111 | -0.00011 | 20 | 0 | -0.00088 | -0.00063 | -0.00333 | -0.00103 | -0.00026 | -0.00003 |
| n500_LOQ_from_LN_q40 | reverse_km | q0.975 | 20 | 0.09116 | 0.06951 | 0.12021 | 0.08040 | 0.00276 | 0.02887 | 0.14844 | 0.24403 | 20 | 0 | 0.01169 | 0.00878 | 0.00035 | 0.00366 | 0.01927 | 0.03084 |
| n500_LOQ_from_LN_q40 | ros_log | cv | 20 | -0.10396 | -0.10470 | 0.10531 | 0.01721 | -0.12973 | -0.11437 | -0.09683 | -0.06987 | 20 | 0 | -0.07892 | -0.07892 | -0.10269 | -0.08680 | -0.07133 | -0.05435 |
| n500_LOQ_from_LN_q40 | ros_log | mean | 20 | 0.09483 | 0.09708 | 0.09598 | 0.01525 | 0.06511 | 0.08891 | 0.10513 | 0.11710 | 20 | 0 | 0.05679 | 0.05749 | 0.03731 | 0.05238 | 0.06289 | 0.07267 |
| n500_LOQ_from_LN_q40 | ros_log | median | 20 | 0.04559 | 0.01431 | 0.06864 | 0.05264 | 0 | 0 | 0.08837 | 0.13295 | 20 | 0 | 0.05898 | 0.01645 | 0 | 0 | 0.11919 | 0.18179 |
| n500_LOQ_from_LN_q40 | ros_log | sd | 20 | -0.05871 | -0.05975 | 0.05956 | 0.01027 | -0.07286 | -0.06752 | -0.05206 | -0.04186 | 20 | 0 | -0.02675 | -0.02666 | -0.03760 | -0.03042 | -0.02189 | -0.01800 |
| n500_LOQ_from_LN_q40 | substitute_loq | cv | 20 | -0.24695 | -0.24540 | 0.24823 | 0.02582 | -0.29645 | -0.26091 | -0.22590 | -0.21262 | 20 | 0 | -0.18684 | -0.18701 | -0.21475 | -0.19994 | -0.17320 | -0.16694 |
| n500_LOQ_from_LN_q40 | substitute_loq | mean | 20 | 0.24305 | 0.24128 | 0.24347 | 0.01467 | 0.21924 | 0.23234 | 0.25739 | 0.26536 | 20 | 0 | 0.14561 | 0.14361 | 0.12438 | 0.13164 | 0.15826 | 0.17372 |
| n500_LOQ_from_LN_q40 | substitute_loq | median | 20 | 0.00891 | 0 | 0.01937 | 0.01765 | 0 | 0 | 0.00233 | 0.04979 | 20 | 0 | 0.01213 | 0 | 0 | 0 | 0.00304 | 0.06854 |
| n500_LOQ_from_LN_q40 | substitute_loq | sd | 20 | -0.15120 | -0.15035 | 0.15145 | 0.00901 | -0.16560 | -0.16016 | -0.14371 | -0.13832 | 20 | 0 | -0.06867 | -0.06665 | -0.08652 | -0.07308 | -0.06423 | -0.05735 |
| n500_LOQ_from_LN_q40 | substitute_loq_half | cv | 20 | -0.06935 | -0.06899 | 0.07008 | 0.01036 | -0.08689 | -0.07683 | -0.06214 | -0.05075 | 20 | 0 | -0.05243 | -0.05396 | -0.06240 | -0.05739 | -0.04828 | -0.03825 |
| n500_LOQ_from_LN_q40 | substitute_loq_half | mean | 20 | 0.05847 | 0.05982 | 0.05882 | 0.00657 | 0.04397 | 0.05474 | 0.06419 | 0.06634 | 20 | 0 | 0.03505 | 0.03553 | 0.02507 | 0.03160 | 0.03901 | 0.04316 |
| n500_LOQ_from_LN_q40 | substitute_loq_half | median | 20 | -0.08812 | 0 | 0.17640 | 0.15679 | -0.36954 | -0.08447 | 0 | 0 | 20 | 0 | -0.11893 | 0 | -0.48767 | -0.11636 | 0 | 0 |
| n500_LOQ_from_LN_q40 | substitute_loq_half | sd | 20 | -0.04238 | -0.04269 | 0.04256 | 0.00406 | -0.04882 | -0.04447 | -0.04097 | -0.03286 | 20 | 0 | -0.01925 | -0.01935 | -0.02424 | -0.02033 | -0.01805 | -0.01412 |
| n500_LOQ_from_LN_q40 | substitute_zero | cv | 20 | 0.15848 | 0.15436 | 0.15961 | 0.01943 | 0.12631 | 0.14587 | 0.17313 | 0.19150 | 20 | 0 | 0.11994 | 0.11920 | 0.09963 | 0.10972 | 0.12878 | 0.14387 |
| n500_LOQ_from_LN_q40 | substitute_zero | mean | 20 | -0.12611 | -0.12498 | 0.12641 | 0.00887 | -0.13957 | -0.13343 | -0.12078 | -0.11035 | 20 | 0 | -0.07551 | -0.07422 | -0.08912 | -0.08309 | -0.07030 | -0.06170 |
| n500_LOQ_from_LN_q40 | substitute_zero | median | 20 | -0.18514 | 0 | 0.37037 | 0.32910 | -0.75764 | -0.18150 | 0 | 0 | 20 | 0 | -0.25000 | 0 | -1 | -0.25000 | 0 | 0 |
| n500_LOQ_from_LN_q40 | substitute_zero | sd | 20 | 0.07768 | 0.07865 | 0.07786 | 0.00545 | 0.07003 | 0.07318 | 0.08099 | 0.08621 | 20 | 0 | 0.03527 | 0.03577 | 0.02873 | 0.03218 | 0.03682 | 0.04448 |

## Error summaries versus population_target

| Scenario | Method | Estimand | N metric | Bias | Median signed error | RMSE | SD error | Q2.5% | Q25% | Q75% | Q97.5% | N relative | Relative excluded | Relative bias | Median relative | Rel Q2.5% | Rel Q25% | Rel Q75% | Rel Q97.5% |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| n30_LOQ_from_LN_q10 | complete_case | cv | 20 | -0.39993 | -0.41274 | 0.42040 | 0.13293 | -0.63074 | -0.49285 | -0.29449 | -0.19077 | 20 | 0 | -0.30510 | -0.31487 | -0.48118 | -0.37598 | -0.22466 | -0.14553 |
| n30_LOQ_from_LN_q10 | complete_case | mean | 20 | 0.54318 | 0.29091 | 0.87912 | 0.70920 | -0.08233 | 0.06701 | 0.79280 | 2.22538 | 20 | 0 | 0.32945 | 0.17645 | -0.04994 | 0.04065 | 0.48086 | 1.34976 |
| n30_LOQ_from_LN_q10 | complete_case | median | 20 | 0.63511 | 0.51770 | 0.78494 | 0.47325 | 0.04957 | 0.26794 | 0.86778 | 1.58644 | 20 | 0 | 0.74855 | 0.61017 | 0.05842 | 0.31579 | 1.02279 | 1.86980 |
| n30_LOQ_from_LN_q10 | complete_case | sd | 20 | -0.12597 | -0.41329 | 0.89081 | 0.90476 | -0.90478 | -0.65677 | 0.22382 | 1.97488 | 20 | 0 | -0.05829 | -0.19123 | -0.41865 | -0.30389 | 0.10356 | 0.91379 |
| n30_LOQ_from_LN_q10 | mle_lognormal | cv | 20 | 1.44953 | 0.80840 | 2.23923 | 1.75109 | 0.37489 | 0.60663 | 1.47037 | 5.77776 | 20 | 0 | 1.10581 | 0.61671 | 0.28600 | 0.46278 | 1.12171 | 4.40770 |
| n30_LOQ_from_LN_q10 | mle_lognormal | mean | 20 | 0.41740 | 0.12571 | 1.10070 | 1.04495 | -0.36442 | -0.20340 | 0.54242 | 2.96738 | 20 | 0 | 0.25317 | 0.07624 | -0.22103 | -0.12337 | 0.32900 | 1.79980 |
| n30_LOQ_from_LN_q10 | mle_lognormal | median | 20 | -0.11080 | -0.21680 | 0.27559 | 0.25889 | -0.34890 | -0.26093 | -0.09038 | 0.47417 | 20 | 0 | -0.13059 | -0.25552 | -0.41123 | -0.30754 | -0.10653 | 0.55886 |
| n30_LOQ_from_LN_q10 | mle_lognormal | sd | 20 | 5.00240 | 1.51139 | 12.53136 | 11.78809 | 0.21182 | 0.89231 | 4.61166 | 32.25276 | 20 | 0 | 2.31464 | 0.69933 | 0.09801 | 0.41288 | 2.13384 | 14.92356 |
| n30_LOQ_from_LN_q10 | reverse_km | q0.5 | 20 | -0.01623 | -0.14703 | 0.39575 | 0.40569 | -0.43800 | -0.27070 | 0.10421 | 0.94621 | 20 | 0 | -0.01913 | -0.17330 | -0.51624 | -0.31905 | 0.12283 | 1.11523 |
| n30_LOQ_from_LN_q10 | reverse_km | q0.9 | 20 | -0.42245 | -0.86106 | 1.54741 | 1.52731 | -1.93468 | -1.34318 | -0.10252 | 3.48125 | 20 | 0 | -0.09785 | -0.19944 | -0.44812 | -0.31111 | -0.02374 | 0.80633 |
| n30_LOQ_from_LN_q10 | reverse_km | q0.975 | 0 | — | — | — | — | — | — | — | — | 0 | 0 | — | — | — | — | — | — |
| n30_LOQ_from_LN_q10 | ros_log | cv | 20 | -0.12922 | -0.15002 | 0.23551 | 0.20202 | -0.44119 | -0.26481 | 0.01957 | 0.22193 | 20 | 0 | -0.09858 | -0.11445 | -0.33658 | -0.20202 | 0.01493 | 0.16930 |
| n30_LOQ_from_LN_q10 | ros_log | mean | 20 | -0.03115 | -0.18310 | 0.48556 | 0.49715 | -0.51521 | -0.36096 | 0.07231 | 1.16688 | 20 | 0 | -0.01889 | -0.11105 | -0.31249 | -0.21894 | 0.04386 | 0.70775 |
| n30_LOQ_from_LN_q10 | ros_log | median | 20 | 0.03461 | -0.10473 | 0.39514 | 0.40385 | -0.35721 | -0.23662 | 0.17762 | 1.00689 | 20 | 0 | 0.04079 | -0.12344 | -0.42102 | -0.27889 | 0.20934 | 1.18674 |
| n30_LOQ_from_LN_q10 | ros_log | sd | 20 | -0.23764 | -0.51554 | 0.79268 | 0.77587 | -0.93337 | -0.69239 | 0.00614 | 1.61915 | 20 | 0 | -0.10996 | -0.23854 | -0.43188 | -0.32037 | 0.00284 | 0.74919 |
| n30_LOQ_from_LN_q10 | substitute_loq | cv | 20 | -0.16145 | -0.19435 | 0.24073 | 0.18320 | -0.42937 | -0.26739 | -0.05156 | 0.18635 | 20 | 0 | -0.12316 | -0.14827 | -0.32755 | -0.20399 | -0.03934 | 0.14216 |
| n30_LOQ_from_LN_q10 | substitute_loq | mean | 20 | -0.00834 | -0.16473 | 0.47710 | 0.48942 | -0.48267 | -0.32693 | 0.10958 | 1.17941 | 20 | 0 | -0.00506 | -0.09991 | -0.29275 | -0.19829 | 0.06647 | 0.71535 |
| n30_LOQ_from_LN_q10 | substitute_loq | median | 20 | 0.03461 | -0.10473 | 0.39514 | 0.40385 | -0.35721 | -0.23662 | 0.17762 | 1.00689 | 20 | 0 | 0.04079 | -0.12344 | -0.42102 | -0.27889 | 0.20934 | 1.18674 |
| n30_LOQ_from_LN_q10 | substitute_loq | sd | 20 | -0.25382 | -0.51145 | 0.79736 | 0.77552 | -0.95057 | -0.68569 | -0.02457 | 1.60998 | 20 | 0 | -0.11745 | -0.23665 | -0.43983 | -0.31727 | -0.01137 | 0.74495 |
| n30_LOQ_from_LN_q10 | substitute_loq_half | cv | 20 | -0.10965 | -0.14039 | 0.21516 | 0.18993 | -0.39339 | -0.22220 | 0.01266 | 0.23555 | 20 | 0 | -0.08365 | -0.10710 | -0.30011 | -0.16951 | 0.00966 | 0.17970 |
| n30_LOQ_from_LN_q10 | substitute_loq_half | mean | 20 | -0.04790 | -0.20637 | 0.48247 | 0.49256 | -0.52870 | -0.36772 | 0.06910 | 1.14367 | 20 | 0 | -0.02905 | -0.12517 | -0.32067 | -0.22303 | 0.04191 | 0.69367 |
| n30_LOQ_from_LN_q10 | substitute_loq_half | median | 20 | 0.03461 | -0.10473 | 0.39514 | 0.40385 | -0.35721 | -0.23662 | 0.17762 | 1.00689 | 20 | 0 | 0.04079 | -0.12344 | -0.42102 | -0.27889 | 0.20934 | 1.18674 |
| n30_LOQ_from_LN_q10 | substitute_loq_half | sd | 20 | -0.22401 | -0.48238 | 0.78708 | 0.77413 | -0.91833 | -0.65253 | 0.00958 | 1.63349 | 20 | 0 | -0.10365 | -0.22320 | -0.42492 | -0.30193 | 0.00443 | 0.75583 |
| n30_LOQ_from_LN_q10 | substitute_zero | cv | 20 | -0.05334 | -0.07872 | 0.20110 | 0.19893 | -0.35507 | -0.17331 | 0.08301 | 0.28784 | 20 | 0 | -0.04069 | -0.06005 | -0.27088 | -0.13222 | 0.06333 | 0.21958 |
| n30_LOQ_from_LN_q10 | substitute_zero | mean | 20 | -0.08746 | -0.24801 | 0.49121 | 0.49592 | -0.57474 | -0.40820 | 0.02862 | 1.10793 | 20 | 0 | -0.05305 | -0.15043 | -0.34860 | -0.24759 | 0.01736 | 0.67199 |
| n30_LOQ_from_LN_q10 | substitute_zero | median | 20 | 0.03461 | -0.10473 | 0.39514 | 0.40385 | -0.35721 | -0.23662 | 0.17762 | 1.00689 | 20 | 0 | 0.04079 | -0.12344 | -0.42102 | -0.27889 | 0.20934 | 1.18674 |
| n30_LOQ_from_LN_q10 | substitute_zero | sd | 20 | -0.19251 | -0.45174 | 0.77703 | 0.77237 | -0.88375 | -0.61748 | 0.04531 | 1.65768 | 20 | 0 | -0.08907 | -0.20903 | -0.40892 | -0.28571 | 0.02097 | 0.76702 |
| n100_LOQ_from_LN_q10 | complete_case | cv | 20 | -0.31538 | -0.33383 | 0.33563 | 0.11780 | -0.46217 | -0.40132 | -0.27573 | -0.06041 | 20 | 0 | -0.24060 | -0.25467 | -0.35258 | -0.30616 | -0.21034 | -0.04608 |
| n100_LOQ_from_LN_q10 | complete_case | mean | 20 | 0.63740 | 0.64512 | 0.68141 | 0.24718 | 0.27128 | 0.48139 | 0.72171 | 1.15169 | 20 | 0 | 0.38660 | 0.39129 | 0.16454 | 0.29198 | 0.43774 | 0.69854 |
| n100_LOQ_from_LN_q10 | complete_case | median | 20 | 0.67321 | 0.58751 | 0.74070 | 0.31692 | 0.29602 | 0.44428 | 0.84638 | 1.39893 | 20 | 0 | 0.79346 | 0.69245 | 0.34890 | 0.52363 | 0.99756 | 1.64880 |
| n100_LOQ_from_LN_q10 | complete_case | sd | 20 | 0.11883 | 0.05230 | 0.39617 | 0.38774 | -0.42161 | -0.19242 | 0.44375 | 0.80738 | 20 | 0 | 0.05498 | 0.02420 | -0.19508 | -0.08904 | 0.20533 | 0.37358 |
| n100_LOQ_from_LN_q10 | mle_lognormal | cv | 20 | 1.41373 | 1.33902 | 1.47305 | 0.42456 | 0.75617 | 1.17960 | 1.63732 | 2.11119 | 20 | 0 | 1.07850 | 1.02150 | 0.57687 | 0.89989 | 1.24907 | 1.61057 |
| n100_LOQ_from_LN_q10 | mle_lognormal | mean | 20 | 0.40888 | 0.37939 | 0.53024 | 0.34636 | -0.03154 | 0.22738 | 0.51089 | 1.18442 | 20 | 0 | 0.24800 | 0.23011 | -0.01913 | 0.13791 | 0.30987 | 0.71839 |
| n100_LOQ_from_LN_q10 | mle_lognormal | median | 20 | -0.12953 | -0.13243 | 0.18602 | 0.13697 | -0.38078 | -0.20675 | -0.04144 | 0.09061 | 20 | 0 | -0.15267 | -0.15608 | -0.44879 | -0.24368 | -0.04884 | 0.10679 |
| n100_LOQ_from_LN_q10 | mle_lognormal | sd | 20 | 3.45601 | 3.43167 | 3.71400 | 1.39540 | 1.55755 | 2.74959 | 3.86916 | 6.48382 | 20 | 0 | 1.59912 | 1.58786 | 0.72069 | 1.27225 | 1.79029 | 3.00010 |
| n100_LOQ_from_LN_q10 | reverse_km | q0.5 | 20 | -0.02665 | -0.03737 | 0.21445 | 0.21832 | -0.36099 | -0.15435 | 0.09000 | 0.38203 | 20 | 0 | -0.03141 | -0.04404 | -0.42547 | -0.18192 | 0.10608 | 0.45027 |
| n100_LOQ_from_LN_q10 | reverse_km | q0.9 | 20 | -0.06638 | -0.15337 | 0.65853 | 0.67220 | -1.08685 | -0.45995 | 0.17102 | 1.26439 | 20 | 0 | -0.01537 | -0.03552 | -0.25174 | -0.10654 | 0.03961 | 0.29286 |
| n100_LOQ_from_LN_q10 | reverse_km | q0.975 | 20 | 0.51102 | 0.28581 | 1.65493 | 1.61495 | -1.66918 | -0.57627 | 1.32532 | 3.57639 | 20 | 0 | 0.06610 | 0.03697 | -0.21591 | -0.07454 | 0.17144 | 0.46262 |
| n100_LOQ_from_LN_q10 | ros_log | cv | 20 | -0.03357 | -0.07385 | 0.15345 | 0.15362 | -0.20345 | -0.14506 | 0.00578 | 0.30835 | 20 | 0 | -0.02561 | -0.05634 | -0.15520 | -0.11066 | 0.00441 | 0.23523 |
| n100_LOQ_from_LN_q10 | ros_log | mean | 20 | 0.03398 | 0.00198 | 0.23973 | 0.24348 | -0.30263 | -0.10092 | 0.17688 | 0.51040 | 20 | 0 | 0.02061 | 0.00120 | -0.18355 | -0.06121 | 0.10728 | 0.30957 |
| n100_LOQ_from_LN_q10 | ros_log | median | 20 | -0.00332 | -0.02286 | 0.21654 | 0.22214 | -0.33253 | -0.12817 | 0.10216 | 0.43568 | 20 | 0 | -0.00391 | -0.02694 | -0.39193 | -0.15107 | 0.12041 | 0.51350 |
| n100_LOQ_from_LN_q10 | ros_log | sd | 20 | -0.02084 | -0.06605 | 0.33397 | 0.34197 | -0.47959 | -0.29453 | 0.22766 | 0.58330 | 20 | 0 | -0.00964 | -0.03056 | -0.22191 | -0.13628 | 0.10534 | 0.26990 |
| n100_LOQ_from_LN_q10 | substitute_loq | cv | 20 | -0.06397 | -0.09109 | 0.15148 | 0.14087 | -0.22453 | -0.16152 | -0.03244 | 0.25713 | 20 | 0 | -0.04880 | -0.06949 | -0.17129 | -0.12322 | -0.02475 | 0.19616 |
| n100_LOQ_from_LN_q10 | substitute_loq | mean | 20 | 0.05840 | 0.01633 | 0.23923 | 0.23801 | -0.26592 | -0.08019 | 0.19500 | 0.52575 | 20 | 0 | 0.03542 | 0.00990 | -0.16129 | -0.04864 | 0.11827 | 0.31888 |
| n100_LOQ_from_LN_q10 | substitute_loq | median | 20 | -0.00332 | -0.02286 | 0.21654 | 0.22214 | -0.33253 | -0.12817 | 0.10216 | 0.43568 | 20 | 0 | -0.00391 | -0.02694 | -0.39193 | -0.15107 | 0.12041 | 0.51350 |
| n100_LOQ_from_LN_q10 | substitute_loq | sd | 20 | -0.03790 | -0.07414 | 0.33589 | 0.34241 | -0.49477 | -0.32047 | 0.20390 | 0.56567 | 20 | 0 | -0.01754 | -0.03431 | -0.22893 | -0.14828 | 0.09435 | 0.26174 |
| n100_LOQ_from_LN_q10 | substitute_loq_half | cv | 20 | -0.01487 | -0.04310 | 0.14684 | 0.14988 | -0.18025 | -0.12506 | 0.02346 | 0.32309 | 20 | 0 | -0.01134 | -0.03288 | -0.13751 | -0.09540 | 0.01790 | 0.24647 |
| n100_LOQ_from_LN_q10 | substitute_loq_half | mean | 20 | 0.01808 | -0.02531 | 0.23780 | 0.24328 | -0.31682 | -0.12114 | 0.15857 | 0.49157 | 20 | 0 | 0.01096 | -0.01535 | -0.19216 | -0.07348 | 0.09618 | 0.29815 |
| n100_LOQ_from_LN_q10 | substitute_loq_half | median | 20 | -0.00332 | -0.02286 | 0.21654 | 0.22214 | -0.33253 | -0.12817 | 0.10216 | 0.43568 | 20 | 0 | -0.00391 | -0.02694 | -0.39193 | -0.15107 | 0.12041 | 0.51350 |
| n100_LOQ_from_LN_q10 | substitute_loq_half | sd | 20 | -0.00989 | -0.04477 | 0.33134 | 0.33980 | -0.46631 | -0.28792 | 0.23038 | 0.58823 | 20 | 0 | -0.00458 | -0.02071 | -0.21576 | -0.13322 | 0.10660 | 0.27218 |
| n100_LOQ_from_LN_q10 | substitute_zero | cv | 20 | 0.03798 | 0.00130 | 0.16172 | 0.16128 | -0.13277 | -0.08075 | 0.08583 | 0.39455 | 20 | 0 | 0.02897 | 0.00099 | -0.10129 | -0.06160 | 0.06548 | 0.30099 |
| n100_LOQ_from_LN_q10 | substitute_zero | mean | 20 | -0.02225 | -0.06696 | 0.24337 | 0.24865 | -0.36773 | -0.16469 | 0.12213 | 0.45739 | 20 | 0 | -0.01349 | -0.04061 | -0.22304 | -0.09989 | 0.07408 | 0.27742 |
| n100_LOQ_from_LN_q10 | substitute_zero | median | 20 | -0.00332 | -0.02286 | 0.21654 | 0.22214 | -0.33253 | -0.12817 | 0.10216 | 0.43568 | 20 | 0 | -0.00391 | -0.02694 | -0.39193 | -0.15107 | 0.12041 | 0.51350 |
| n100_LOQ_from_LN_q10 | substitute_zero | sd | 20 | 0.01960 | -0.01394 | 0.32905 | 0.33700 | -0.43612 | -0.25356 | 0.25832 | 0.61197 | 20 | 0 | 0.00907 | -0.00645 | -0.20179 | -0.11732 | 0.11952 | 0.28316 |
| n500_LOQ_from_LN_q10 | complete_case | cv | 20 | -0.30175 | -0.31310 | 0.30688 | 0.05731 | -0.38238 | -0.33427 | -0.27538 | -0.18090 | 20 | 0 | -0.23020 | -0.23886 | -0.29171 | -0.25501 | -0.21008 | -0.13801 |
| n500_LOQ_from_LN_q10 | complete_case | mean | 20 | 0.56646 | 0.54822 | 0.57660 | 0.11049 | 0.41388 | 0.48685 | 0.61170 | 0.77434 | 20 | 0 | 0.34357 | 0.33251 | 0.25103 | 0.29529 | 0.37102 | 0.46966 |
| n500_LOQ_from_LN_q10 | complete_case | median | 20 | 0.60963 | 0.58180 | 0.61854 | 0.10734 | 0.47564 | 0.51538 | 0.70005 | 0.79826 | 20 | 0 | 0.71852 | 0.68573 | 0.56060 | 0.60744 | 0.82509 | 0.94085 |
| n500_LOQ_from_LN_q10 | complete_case | sd | 20 | 0.07539 | 0.01237 | 0.20269 | 0.19304 | -0.11651 | -0.02329 | 0.08840 | 0.57657 | 20 | 0 | 0.03488 | 0.00572 | -0.05391 | -0.01077 | 0.04090 | 0.26678 |
| n500_LOQ_from_LN_q10 | mle_lognormal | cv | 20 | 1.19676 | 1.18114 | 1.22595 | 0.27282 | 0.80843 | 1.07564 | 1.27817 | 1.79211 | 20 | 0 | 0.91298 | 0.90106 | 0.61673 | 0.82058 | 0.97508 | 1.36715 |
| n500_LOQ_from_LN_q10 | mle_lognormal | mean | 20 | 0.33228 | 0.29620 | 0.35299 | 0.12222 | 0.17317 | 0.23145 | 0.41773 | 0.55279 | 20 | 0 | 0.20154 | 0.17965 | 0.10504 | 0.14038 | 0.25337 | 0.33529 |
| n500_LOQ_from_LN_q10 | mle_lognormal | median | 20 | -0.11113 | -0.11139 | 0.12590 | 0.06071 | -0.21126 | -0.15295 | -0.07192 | 0.00095 | 20 | 0 | -0.13098 | -0.13128 | -0.24899 | -0.18027 | -0.08477 | 0.00112 |
| n500_LOQ_from_LN_q10 | mle_lognormal | sd | 20 | 2.82120 | 2.69615 | 2.91571 | 0.75546 | 1.73186 | 2.44150 | 3.11891 | 4.55478 | 20 | 0 | 1.30539 | 1.24753 | 0.80134 | 1.12970 | 1.44314 | 2.10753 |
| n500_LOQ_from_LN_q10 | reverse_km | q0.5 | 20 | -0.01602 | -0.02226 | 0.07543 | 0.07562 | -0.13530 | -0.06348 | 0.01513 | 0.13617 | 20 | 0 | -0.01888 | -0.02624 | -0.15946 | -0.07482 | 0.01783 | 0.16050 |
| n500_LOQ_from_LN_q10 | reverse_km | q0.9 | 20 | -0.06484 | -0.05534 | 0.31013 | 0.31115 | -0.57353 | -0.30154 | 0.13354 | 0.41985 | 20 | 0 | -0.01502 | -0.01282 | -0.13284 | -0.06984 | 0.03093 | 0.09725 |
| n500_LOQ_from_LN_q10 | reverse_km | q0.975 | 20 | -0.08110 | -0.18046 | 0.65451 | 0.66634 | -0.93061 | -0.70059 | 0.34837 | 1.09590 | 20 | 0 | -0.01049 | -0.02334 | -0.12038 | -0.09062 | 0.04506 | 0.14176 |
| n500_LOQ_from_LN_q10 | ros_log | cv | 20 | -0.04390 | -0.05065 | 0.08745 | 0.07759 | -0.14894 | -0.09967 | -0.01631 | 0.12647 | 20 | 0 | -0.03349 | -0.03864 | -0.11362 | -0.07604 | -0.01244 | 0.09648 |
| n500_LOQ_from_LN_q10 | ros_log | mean | 20 | 0.01317 | 0.01428 | 0.07809 | 0.07897 | -0.09500 | -0.05704 | 0.06996 | 0.15332 | 20 | 0 | 0.00799 | 0.00866 | -0.05762 | -0.03460 | 0.04243 | 0.09299 |
| n500_LOQ_from_LN_q10 | ros_log | median | 20 | -0.01265 | -0.01591 | 0.07459 | 0.07542 | -0.13022 | -0.06204 | 0.02073 | 0.13859 | 20 | 0 | -0.01491 | -0.01875 | -0.15348 | -0.07312 | 0.02443 | 0.16335 |
| n500_LOQ_from_LN_q10 | ros_log | sd | 20 | -0.05650 | -0.09056 | 0.16120 | 0.15489 | -0.23423 | -0.14329 | -0.02947 | 0.33894 | 20 | 0 | -0.02614 | -0.04190 | -0.10838 | -0.06630 | -0.01364 | 0.15683 |
| n500_LOQ_from_LN_q10 | substitute_loq | cv | 20 | -0.06801 | -0.07298 | 0.09834 | 0.07287 | -0.16386 | -0.11893 | -0.04090 | 0.09638 | 20 | 0 | -0.05189 | -0.05568 | -0.12500 | -0.09073 | -0.03120 | 0.07353 |
| n500_LOQ_from_LN_q10 | substitute_loq | mean | 20 | 0.03344 | 0.03490 | 0.08220 | 0.07704 | -0.07496 | -0.03291 | 0.09454 | 0.16723 | 20 | 0 | 0.02028 | 0.02117 | -0.04547 | -0.01996 | 0.05734 | 0.10143 |
| n500_LOQ_from_LN_q10 | substitute_loq | median | 20 | -0.01265 | -0.01591 | 0.07459 | 0.07542 | -0.13022 | -0.06204 | 0.02073 | 0.13859 | 20 | 0 | -0.01491 | -0.01875 | -0.15348 | -0.07312 | 0.02443 | 0.16335 |
| n500_LOQ_from_LN_q10 | substitute_loq | sd | 20 | -0.07088 | -0.10601 | 0.16620 | 0.15423 | -0.24880 | -0.15635 | -0.04209 | 0.32274 | 20 | 0 | -0.03280 | -0.04905 | -0.11512 | -0.07235 | -0.01947 | 0.14934 |
| n500_LOQ_from_LN_q10 | substitute_loq_half | cv | 20 | -0.02290 | -0.02780 | 0.07799 | 0.07649 | -0.12521 | -0.07467 | 0.00554 | 0.14631 | 20 | 0 | -0.01747 | -0.02121 | -0.09552 | -0.05696 | 0.00423 | 0.11162 |
| n500_LOQ_from_LN_q10 | substitute_loq_half | mean | 20 | -0.00467 | -0.00121 | 0.07627 | 0.07810 | -0.11463 | -0.07050 | 0.05172 | 0.13247 | 20 | 0 | -0.00283 | -0.00073 | -0.06953 | -0.04276 | 0.03137 | 0.08035 |
| n500_LOQ_from_LN_q10 | substitute_loq_half | median | 20 | -0.01265 | -0.01591 | 0.07459 | 0.07542 | -0.13022 | -0.06204 | 0.02073 | 0.13859 | 20 | 0 | -0.01491 | -0.01875 | -0.15348 | -0.07312 | 0.02443 | 0.16335 |
| n500_LOQ_from_LN_q10 | substitute_loq_half | sd | 20 | -0.04448 | -0.07969 | 0.15653 | 0.15398 | -0.22102 | -0.12882 | -0.01748 | 0.34882 | 20 | 0 | -0.02058 | -0.03687 | -0.10227 | -0.05961 | -0.00809 | 0.16140 |
| n500_LOQ_from_LN_q10 | substitute_zero | cv | 20 | 0.02530 | 0.02027 | 0.08260 | 0.08068 | -0.08418 | -0.02737 | 0.05518 | 0.19960 | 20 | 0 | 0.01930 | 0.01546 | -0.06422 | -0.02088 | 0.04209 | 0.15227 |
| n500_LOQ_from_LN_q10 | substitute_zero | mean | 20 | -0.04279 | -0.03910 | 0.08835 | 0.07930 | -0.15430 | -0.11173 | 0.00765 | 0.09884 | 20 | 0 | -0.02595 | -0.02372 | -0.09359 | -0.06777 | 0.00464 | 0.05995 |
| n500_LOQ_from_LN_q10 | substitute_zero | median | 20 | -0.01265 | -0.01591 | 0.07459 | 0.07542 | -0.13022 | -0.06204 | 0.02073 | 0.13859 | 20 | 0 | -0.01491 | -0.01875 | -0.15348 | -0.07312 | 0.02443 | 0.16335 |
| n500_LOQ_from_LN_q10 | substitute_zero | sd | 20 | -0.01662 | -0.05343 | 0.15072 | 0.15369 | -0.19164 | -0.09976 | 0.00849 | 0.37624 | 20 | 0 | -0.00769 | -0.02472 | -0.08867 | -0.04616 | 0.00393 | 0.17409 |
| n30_LOQ_from_LN_q40 | complete_case | cv | 20 | -0.60312 | -0.58843 | 0.61877 | 0.14187 | -0.81050 | -0.71362 | -0.51316 | -0.34451 | 20 | 0 | -0.46010 | -0.44890 | -0.61831 | -0.54441 | -0.39148 | -0.26282 |
| n30_LOQ_from_LN_q40 | complete_case | mean | 20 | 1.08689 | 1.08622 | 1.15425 | 0.39863 | 0.42872 | 0.83968 | 1.46592 | 1.65332 | 20 | 0 | 0.65923 | 0.65883 | 0.26003 | 0.50929 | 0.88913 | 1.00279 |
| n30_LOQ_from_LN_q40 | complete_case | median | 20 | 1.33462 | 1.42638 | 1.40237 | 0.44179 | 0.60470 | 0.95444 | 1.62961 | 2.10200 | 20 | 0 | 1.57301 | 1.68116 | 0.71271 | 1.12492 | 1.92068 | 2.47746 |
| n30_LOQ_from_LN_q40 | complete_case | sd | 20 | -0.20407 | -0.41877 | 0.60795 | 0.58756 | -0.87673 | -0.65381 | 0.21411 | 0.91922 | 20 | 0 | -0.09442 | -0.19377 | -0.40567 | -0.30252 | 0.09907 | 0.42533 |
| n30_LOQ_from_LN_q40 | mle_lognormal | cv | 20 | 0.46185 | 0.35287 | 0.69669 | 0.53516 | -0.05042 | 0.11842 | 0.47048 | 1.83502 | 20 | 0 | 0.35233 | 0.26919 | -0.03846 | 0.09034 | 0.35892 | 1.39989 |
| n30_LOQ_from_LN_q40 | mle_lognormal | mean | 20 | 0.10174 | 0.05087 | 0.33794 | 0.33063 | -0.44579 | -0.03732 | 0.24167 | 0.74029 | 20 | 0 | 0.06171 | 0.03085 | -0.27039 | -0.02264 | 0.14658 | 0.44901 |
| n30_LOQ_from_LN_q40 | mle_lognormal | median | 20 | 0.03504 | 0.01617 | 0.20495 | 0.20717 | -0.34653 | -0.05098 | 0.21244 | 0.38217 | 20 | 0 | 0.04130 | 0.01906 | -0.40842 | -0.06008 | 0.25039 | 0.45043 |
| n30_LOQ_from_LN_q40 | mle_lognormal | sd | 20 | 0.95835 | 0.95777 | 1.41650 | 1.07019 | -0.56765 | 0.27284 | 1.52203 | 3.04390 | 20 | 0 | 0.44344 | 0.44317 | -0.26266 | 0.12624 | 0.70425 | 1.40843 |
| n30_LOQ_from_LN_q40 | reverse_km | q0.5 | 9 | 0.18799 | 0.18876 | 0.27324 | 0.21033 | -0.05352 | -0.01086 | 0.30181 | 0.54308 | 9 | 0 | 0.22157 | 0.22248 | -0.06308 | -0.01280 | 0.35572 | 0.64008 |
| n30_LOQ_from_LN_q40 | reverse_km | q0.9 | 20 | -0.50210 | -0.59605 | 0.96951 | 0.85090 | -1.78021 | -1.08314 | 0.07170 | 1.11205 | 20 | 0 | -0.11630 | -0.13806 | -0.41234 | -0.25088 | 0.01661 | 0.25758 |
| n30_LOQ_from_LN_q40 | reverse_km | q0.975 | 0 | — | — | — | — | — | — | — | — | 0 | 0 | — | — | — | — | — | — |
| n30_LOQ_from_LN_q40 | ros_log | cv | 20 | -0.18893 | -0.26821 | 0.28975 | 0.22538 | -0.46288 | -0.34262 | -0.05401 | 0.26749 | 20 | 0 | -0.14413 | -0.20461 | -0.35312 | -0.26138 | -0.04120 | 0.20406 |
| n30_LOQ_from_LN_q40 | ros_log | mean | 20 | -0.01595 | -0.06095 | 0.29388 | 0.30107 | -0.48403 | -0.22296 | 0.15839 | 0.55173 | 20 | 0 | -0.00968 | -0.03697 | -0.29358 | -0.13523 | 0.09607 | 0.33464 |
| n30_LOQ_from_LN_q40 | ros_log | median | 20 | 0.06372 | 0.04218 | 0.26509 | 0.26400 | -0.39695 | -0.04178 | 0.20851 | 0.51789 | 20 | 0 | 0.07510 | 0.04971 | -0.46785 | -0.04925 | 0.24575 | 0.61039 |
| n30_LOQ_from_LN_q40 | ros_log | sd | 20 | -0.34091 | -0.41545 | 0.55219 | 0.44568 | -0.87183 | -0.70451 | -0.09413 | 0.47706 | 20 | 0 | -0.15774 | -0.19223 | -0.40340 | -0.32598 | -0.04356 | 0.22074 |
| n30_LOQ_from_LN_q40 | substitute_loq | cv | 20 | -0.36937 | -0.43568 | 0.39884 | 0.15437 | -0.54348 | -0.48618 | -0.25147 | -0.06595 | 20 | 0 | -0.28178 | -0.33237 | -0.41461 | -0.37089 | -0.19184 | -0.05031 |
| n30_LOQ_from_LN_q40 | substitute_loq | mean | 20 | 0.15132 | 0.11438 | 0.30033 | 0.26616 | -0.26733 | 0.02617 | 0.27618 | 0.65003 | 20 | 0 | 0.09178 | 0.06937 | -0.16214 | 0.01587 | 0.16751 | 0.39426 |
| n30_LOQ_from_LN_q40 | substitute_loq | median | 20 | 0.08849 | 0.02148 | 0.21129 | 0.19685 | -0.07225 | -0.05980 | 0.17238 | 0.51789 | 20 | 0 | 0.10429 | 0.02532 | -0.08516 | -0.07048 | 0.20317 | 0.61039 |
| n30_LOQ_from_LN_q40 | substitute_loq | sd | 20 | -0.45194 | -0.52578 | 0.62444 | 0.44210 | -1.00478 | -0.82849 | -0.19393 | 0.37228 | 20 | 0 | -0.20911 | -0.24328 | -0.46492 | -0.38335 | -0.08973 | 0.17226 |
| n30_LOQ_from_LN_q40 | substitute_loq_half | cv | 20 | -0.17839 | -0.22671 | 0.24029 | 0.16517 | -0.37549 | -0.31230 | -0.10867 | 0.15174 | 20 | 0 | -0.13609 | -0.17295 | -0.28645 | -0.23824 | -0.08290 | 0.11576 |
| n30_LOQ_from_LN_q40 | substitute_loq_half | mean | 20 | -0.03432 | -0.08720 | 0.28073 | 0.28587 | -0.47496 | -0.18743 | 0.11883 | 0.50158 | 20 | 0 | -0.02082 | -0.05289 | -0.28808 | -0.11368 | 0.07207 | 0.30422 |
| n30_LOQ_from_LN_q40 | substitute_loq_half | median | 20 | -0.06675 | -0.12683 | 0.32637 | 0.32777 | -0.46035 | -0.30236 | 0.17238 | 0.51789 | 20 | 0 | -0.07867 | -0.14948 | -0.54258 | -0.35637 | 0.20317 | 0.61039 |
| n30_LOQ_from_LN_q40 | substitute_loq_half | sd | 20 | -0.33028 | -0.40073 | 0.53433 | 0.43094 | -0.87826 | -0.69314 | -0.07017 | 0.46734 | 20 | 0 | -0.15282 | -0.18542 | -0.40637 | -0.32072 | -0.03247 | 0.21624 |
| n30_LOQ_from_LN_q40 | substitute_zero | cv | 20 | 0.07886 | 0.03006 | 0.21709 | 0.20751 | -0.19223 | -0.07108 | 0.13955 | 0.53358 | 20 | 0 | 0.06016 | 0.02293 | -0.14665 | -0.05423 | 0.10646 | 0.40705 |
| n30_LOQ_from_LN_q40 | substitute_zero | mean | 20 | -0.21996 | -0.27714 | 0.37135 | 0.30697 | -0.68259 | -0.37502 | -0.03641 | 0.35313 | 20 | 0 | -0.13341 | -0.16809 | -0.41401 | -0.22746 | -0.02208 | 0.21419 |
| n30_LOQ_from_LN_q40 | substitute_zero | median | 20 | -0.22199 | -0.32087 | 0.51604 | 0.47795 | -0.84845 | -0.54492 | 0.17238 | 0.51789 | 20 | 0 | -0.26164 | -0.37819 | -1 | -0.64226 | 0.20317 | 0.61039 |
| n30_LOQ_from_LN_q40 | substitute_zero | sd | 20 | -0.19653 | -0.26352 | 0.45276 | 0.41848 | -0.73582 | -0.54136 | 0.06187 | 0.57279 | 20 | 0 | -0.09094 | -0.12193 | -0.34047 | -0.25049 | 0.02863 | 0.26503 |
| n100_LOQ_from_LN_q40 | complete_case | cv | 20 | -0.55046 | -0.55288 | 0.55592 | 0.07974 | -0.69403 | -0.61022 | -0.49068 | -0.43038 | 20 | 0 | -0.41993 | -0.42178 | -0.52946 | -0.46552 | -0.37433 | -0.32833 |
| n100_LOQ_from_LN_q40 | complete_case | mean | 20 | 1.26521 | 1.33157 | 1.31857 | 0.38094 | 0.53414 | 1.12649 | 1.52847 | 1.76681 | 20 | 0 | 0.76739 | 0.80764 | 0.32397 | 0.68325 | 0.92706 | 1.07163 |
| n100_LOQ_from_LN_q40 | complete_case | median | 20 | 1.34437 | 1.41794 | 1.38398 | 0.33728 | 0.73069 | 1.15173 | 1.55457 | 1.92029 | 20 | 0 | 1.58450 | 1.67121 | 0.86121 | 1.35744 | 1.83224 | 2.26329 |
| n100_LOQ_from_LN_q40 | complete_case | sd | 20 | 0.06617 | 0.17868 | 0.42670 | 0.43249 | -0.65438 | -0.24252 | 0.37465 | 0.66517 | 20 | 0 | 0.03062 | 0.08268 | -0.30279 | -0.11222 | 0.17335 | 0.30778 |
| n100_LOQ_from_LN_q40 | mle_lognormal | cv | 20 | 0.53127 | 0.54176 | 0.64261 | 0.37092 | -0.03410 | 0.26329 | 0.73689 | 1.17137 | 20 | 0 | 0.40529 | 0.41329 | -0.02601 | 0.20086 | 0.56215 | 0.89361 |
| n100_LOQ_from_LN_q40 | mle_lognormal | mean | 20 | 0.23970 | 0.29977 | 0.39164 | 0.31777 | -0.25276 | -0.04749 | 0.50125 | 0.68376 | 20 | 0 | 0.14539 | 0.18182 | -0.15331 | -0.02881 | 0.30402 | 0.41472 |
| n100_LOQ_from_LN_q40 | mle_lognormal | median | 20 | 0.06141 | 0.03912 | 0.17145 | 0.16424 | -0.22976 | -0.00103 | 0.16519 | 0.38156 | 20 | 0 | 0.07238 | 0.04611 | -0.27079 | -0.00121 | 0.19469 | 0.44971 |
| n100_LOQ_from_LN_q40 | mle_lognormal | sd | 20 | 1.35338 | 1.34025 | 1.67212 | 1.00753 | -0.37549 | 0.89432 | 1.94577 | 3.10262 | 20 | 0 | 0.62622 | 0.62014 | -0.17374 | 0.41381 | 0.90032 | 1.43560 |
| n100_LOQ_from_LN_q40 | reverse_km | q0.5 | 16 | 0.13212 | 0.08179 | 0.22109 | 0.18309 | -0.05656 | -0.00544 | 0.18961 | 0.53462 | 16 | 0 | 0.15572 | 0.09640 | -0.06667 | -0.00642 | 0.22348 | 0.63011 |
| n100_LOQ_from_LN_q40 | reverse_km | q0.9 | 20 | 0.07414 | 0.21226 | 0.78191 | 0.79861 | -1.12445 | -0.66622 | 0.86190 | 1.12714 | 20 | 0 | 0.01717 | 0.04916 | -0.26045 | -0.15431 | 0.19963 | 0.26107 |
| n100_LOQ_from_LN_q40 | reverse_km | q0.975 | 20 | 0.19389 | 0.28167 | 1.52029 | 1.54705 | -2.24340 | -0.93445 | 1.31554 | 2.71845 | 20 | 0 | 0.02508 | 0.03643 | -0.29019 | -0.12087 | 0.17017 | 0.35164 |
| n100_LOQ_from_LN_q40 | ros_log | cv | 20 | -0.15302 | -0.14565 | 0.21094 | 0.14896 | -0.33947 | -0.27319 | -0.08439 | 0.15569 | 20 | 0 | -0.11674 | -0.11111 | -0.25897 | -0.20841 | -0.06438 | 0.11877 |
| n100_LOQ_from_LN_q40 | ros_log | mean | 20 | 0.11552 | 0.14583 | 0.28973 | 0.27260 | -0.31761 | -0.10573 | 0.32039 | 0.52950 | 20 | 0 | 0.07007 | 0.08845 | -0.19264 | -0.06413 | 0.19432 | 0.32116 |
| n100_LOQ_from_LN_q40 | ros_log | median | 20 | 0.11474 | 0.10885 | 0.22517 | 0.19877 | -0.20548 | -0.00697 | 0.17339 | 0.53172 | 20 | 0 | 0.13523 | 0.12830 | -0.24219 | -0.00822 | 0.20436 | 0.62669 |
| n100_LOQ_from_LN_q40 | ros_log | sd | 20 | -0.12609 | -0.05898 | 0.36952 | 0.35637 | -0.72140 | -0.36523 | 0.13139 | 0.34052 | 20 | 0 | -0.05834 | -0.02729 | -0.33380 | -0.16899 | 0.06079 | 0.15756 |
| n100_LOQ_from_LN_q40 | substitute_loq | cv | 20 | -0.30506 | -0.31000 | 0.32210 | 0.10609 | -0.47126 | -0.37610 | -0.21680 | -0.13134 | 20 | 0 | -0.23272 | -0.23649 | -0.35951 | -0.28692 | -0.16539 | -0.10020 |
| n100_LOQ_from_LN_q40 | substitute_loq | mean | 20 | 0.26815 | 0.30526 | 0.35937 | 0.24548 | -0.11293 | 0.02455 | 0.46776 | 0.62480 | 20 | 0 | 0.16264 | 0.18515 | -0.06849 | 0.01489 | 0.28371 | 0.37896 |
| n100_LOQ_from_LN_q40 | substitute_loq | median | 20 | 0.11077 | 0.07546 | 0.21087 | 0.18409 | -0.07225 | -0.02777 | 0.17339 | 0.53172 | 20 | 0 | 0.13055 | 0.08894 | -0.08516 | -0.03273 | 0.20436 | 0.62669 |
| n100_LOQ_from_LN_q40 | substitute_loq | sd | 20 | -0.22501 | -0.16619 | 0.41545 | 0.35831 | -0.82603 | -0.45479 | 0.04180 | 0.23832 | 20 | 0 | -0.10411 | -0.07690 | -0.38221 | -0.21043 | 0.01934 | 0.11027 |
| n100_LOQ_from_LN_q40 | substitute_loq_half | cv | 20 | -0.12947 | -0.14223 | 0.17550 | 0.12156 | -0.27870 | -0.22728 | -0.06711 | 0.11522 | 20 | 0 | -0.09877 | -0.10851 | -0.21261 | -0.17339 | -0.05120 | 0.08790 |
| n100_LOQ_from_LN_q40 | substitute_loq_half | mean | 20 | 0.08691 | 0.11639 | 0.26671 | 0.25870 | -0.30435 | -0.16756 | 0.28051 | 0.48286 | 20 | 0 | 0.05271 | 0.07059 | -0.18460 | -0.10163 | 0.17013 | 0.29287 |
| n100_LOQ_from_LN_q40 | substitute_loq_half | median | 20 | 0.04285 | 0.07546 | 0.27989 | 0.28377 | -0.46035 | -0.03168 | 0.17339 | 0.53172 | 20 | 0 | 0.05050 | 0.08894 | -0.54258 | -0.03734 | 0.20436 | 0.62669 |
| n100_LOQ_from_LN_q40 | substitute_loq_half | sd | 20 | -0.11173 | -0.05184 | 0.36344 | 0.35482 | -0.71074 | -0.32806 | 0.15066 | 0.34549 | 20 | 0 | -0.05170 | -0.02399 | -0.32887 | -0.15180 | 0.06971 | 0.15986 |
| n100_LOQ_from_LN_q40 | substitute_zero | cv | 20 | 0.09940 | 0.07922 | 0.18851 | 0.16433 | -0.09049 | -0.00981 | 0.18626 | 0.46034 | 20 | 0 | 0.07583 | 0.06043 | -0.06903 | -0.00748 | 0.14209 | 0.35118 |
| n100_LOQ_from_LN_q40 | substitute_zero | mean | 20 | -0.09434 | -0.07371 | 0.28241 | 0.27310 | -0.51344 | -0.35293 | 0.09325 | 0.34091 | 20 | 0 | -0.05722 | -0.04471 | -0.31142 | -0.21406 | 0.05656 | 0.20677 |
| n100_LOQ_from_LN_q40 | substitute_zero | median | 20 | -0.02507 | 0.07546 | 0.40145 | 0.41107 | -0.84845 | -0.03168 | 0.17339 | 0.53172 | 20 | 0 | -0.02955 | 0.08894 | -1 | -0.03734 | 0.20436 | 0.62669 |
| n100_LOQ_from_LN_q40 | substitute_zero | sd | 20 | 0.01312 | 0.07357 | 0.34109 | 0.34969 | -0.57988 | -0.19019 | 0.26979 | 0.46259 | 20 | 0 | 0.00607 | 0.03404 | -0.26831 | -0.08800 | 0.12483 | 0.21404 |
| n500_LOQ_from_LN_q40 | complete_case | cv | 20 | -0.49264 | -0.50483 | 0.49608 | 0.05982 | -0.58883 | -0.52932 | -0.44849 | -0.39547 | 20 | 0 | -0.37582 | -0.38512 | -0.44920 | -0.40381 | -0.34214 | -0.30169 |
| n500_LOQ_from_LN_q40 | complete_case | mean | 20 | 1.31205 | 1.36400 | 1.31794 | 0.12763 | 1.05998 | 1.23468 | 1.38985 | 1.46730 | 20 | 0 | 0.79580 | 0.82730 | 0.64291 | 0.74887 | 0.84299 | 0.88996 |
| n500_LOQ_from_LN_q40 | complete_case | median | 20 | 1.31061 | 1.30630 | 1.31908 | 0.15313 | 1.05529 | 1.22923 | 1.38026 | 1.61657 | 20 | 0 | 1.54471 | 1.53963 | 1.24379 | 1.44880 | 1.62680 | 1.90532 |
| n500_LOQ_from_LN_q40 | complete_case | sd | 20 | 0.26115 | 0.28486 | 0.32546 | 0.19926 | -0.15970 | 0.18172 | 0.34101 | 0.58595 | 20 | 0 | 0.12084 | 0.13181 | -0.07389 | 0.08408 | 0.15779 | 0.27112 |
| n500_LOQ_from_LN_q40 | mle_lognormal | cv | 20 | 0.57755 | 0.57968 | 0.59571 | 0.14973 | 0.31237 | 0.52400 | 0.62739 | 0.90605 | 20 | 0 | 0.44060 | 0.44222 | 0.23830 | 0.39974 | 0.47862 | 0.69120 |
| n500_LOQ_from_LN_q40 | mle_lognormal | mean | 20 | 0.22747 | 0.24140 | 0.25197 | 0.11120 | 0.00578 | 0.19230 | 0.30371 | 0.38820 | 20 | 0 | 0.13796 | 0.14642 | 0.00350 | 0.11664 | 0.18421 | 0.23546 |
| n500_LOQ_from_LN_q40 | mle_lognormal | median | 20 | 0.03161 | 0.05018 | 0.07182 | 0.06616 | -0.08080 | -0.00775 | 0.06658 | 0.14318 | 20 | 0 | 0.03725 | 0.05914 | -0.09523 | -0.00914 | 0.07847 | 0.16876 |
| n500_LOQ_from_LN_q40 | mle_lognormal | sd | 20 | 1.38500 | 1.52431 | 1.43298 | 0.37726 | 0.70689 | 1.10453 | 1.56623 | 2.00666 | 20 | 0 | 0.64085 | 0.70531 | 0.32708 | 0.51107 | 0.72470 | 0.92850 |
| n500_LOQ_from_LN_q40 | reverse_km | q0.5 | 15 | 0.05574 | 0.05150 | 0.08563 | 0.06729 | -0.04001 | 0.01436 | 0.06614 | 0.19144 | 15 | 0 | 0.06570 | 0.06070 | -0.04716 | 0.01692 | 0.07795 | 0.22563 |
| n500_LOQ_from_LN_q40 | reverse_km | q0.9 | 20 | 0.03004 | -0.03371 | 0.33429 | 0.34159 | -0.47847 | -0.17652 | 0.33025 | 0.62608 | 20 | 0 | 0.00696 | -0.00781 | -0.11082 | -0.04089 | 0.07649 | 0.14501 |
| n500_LOQ_from_LN_q40 | reverse_km | q0.975 | 20 | 0.20733 | 0.23791 | 0.67198 | 0.65580 | -0.97187 | -0.20453 | 0.70375 | 1.10438 | 20 | 0 | 0.02682 | 0.03077 | -0.12572 | -0.02646 | 0.09103 | 0.14286 |
| n500_LOQ_from_LN_q40 | ros_log | cv | 20 | -0.09334 | -0.11360 | 0.11612 | 0.07087 | -0.20524 | -0.14080 | -0.05257 | 0.03114 | 20 | 0 | -0.07121 | -0.08666 | -0.15657 | -0.10741 | -0.04010 | 0.02376 |
| n500_LOQ_from_LN_q40 | ros_log | mean | 20 | 0.12482 | 0.13577 | 0.15531 | 0.09482 | -0.05659 | 0.08868 | 0.18511 | 0.26872 | 20 | 0 | 0.07571 | 0.08235 | -0.03432 | 0.05379 | 0.11228 | 0.16298 |
| n500_LOQ_from_LN_q40 | ros_log | median | 20 | 0.06358 | 0.05784 | 0.08343 | 0.05541 | -0.01844 | 0.03855 | 0.07744 | 0.18539 | 20 | 0 | 0.07494 | 0.06817 | -0.02174 | 0.04543 | 0.09128 | 0.21850 |
| n500_LOQ_from_LN_q40 | ros_log | sd | 20 | -0.00321 | 0.00197 | 0.14566 | 0.14941 | -0.33023 | -0.06188 | 0.06582 | 0.22656 | 20 | 0 | -0.00148 | 0.00091 | -0.15280 | -0.02863 | 0.03045 | 0.10483 |
| n500_LOQ_from_LN_q40 | substitute_loq | cv | 20 | -0.23633 | -0.24636 | 0.24287 | 0.05745 | -0.33873 | -0.26423 | -0.20215 | -0.14101 | 20 | 0 | -0.18029 | -0.18794 | -0.25841 | -0.20158 | -0.15421 | -0.10757 |
| n500_LOQ_from_LN_q40 | substitute_loq | mean | 20 | 0.27304 | 0.28257 | 0.28602 | 0.08737 | 0.10203 | 0.24365 | 0.33966 | 0.40276 | 20 | 0 | 0.16561 | 0.17139 | 0.06189 | 0.14778 | 0.20602 | 0.24428 |
| n500_LOQ_from_LN_q40 | substitute_loq | median | 20 | 0.02690 | 0.04035 | 0.08459 | 0.08229 | -0.07225 | -0.05160 | 0.06711 | 0.18539 | 20 | 0 | 0.03170 | 0.04756 | -0.08516 | -0.06081 | 0.07910 | 0.21850 |
| n500_LOQ_from_LN_q40 | substitute_loq | sd | 20 | -0.09569 | -0.09017 | 0.17485 | 0.15015 | -0.42314 | -0.15472 | -0.02929 | 0.13819 | 20 | 0 | -0.04428 | -0.04172 | -0.19579 | -0.07159 | -0.01355 | 0.06394 |
| n500_LOQ_from_LN_q40 | substitute_loq_half | cv | 20 | -0.05873 | -0.07737 | 0.08491 | 0.06291 | -0.15595 | -0.10246 | -0.02202 | 0.05271 | 20 | 0 | -0.04480 | -0.05903 | -0.11897 | -0.07816 | -0.01680 | 0.04021 |
| n500_LOQ_from_LN_q40 | substitute_loq_half | mean | 20 | 0.08846 | 0.09861 | 0.12755 | 0.09427 | -0.09064 | 0.04798 | 0.15978 | 0.22794 | 20 | 0 | 0.05366 | 0.05981 | -0.05497 | 0.02910 | 0.09691 | 0.13825 |
| n500_LOQ_from_LN_q40 | substitute_loq_half | median | 20 | -0.07013 | 0.04035 | 0.24255 | 0.23823 | -0.46035 | -0.14862 | 0.06711 | 0.18539 | 20 | 0 | -0.08265 | 0.04756 | -0.54258 | -0.17517 | 0.07910 | 0.21850 |
| n500_LOQ_from_LN_q40 | substitute_loq_half | sd | 20 | 0.01313 | 0.02322 | 0.14285 | 0.14594 | -0.30490 | -0.04223 | 0.07860 | 0.23829 | 20 | 0 | 0.00607 | 0.01074 | -0.14108 | -0.01954 | 0.03637 | 0.11026 |
| n500_LOQ_from_LN_q40 | substitute_zero | cv | 20 | 0.16911 | 0.14972 | 0.18523 | 0.07756 | 0.07302 | 0.11483 | 0.21906 | 0.33062 | 20 | 0 | 0.12901 | 0.11421 | 0.05570 | 0.08760 | 0.16711 | 0.25223 |
| n500_LOQ_from_LN_q40 | substitute_zero | mean | 20 | -0.09612 | -0.08535 | 0.13808 | 0.10172 | -0.28341 | -0.15189 | -0.02010 | 0.05312 | 20 | 0 | -0.05830 | -0.05177 | -0.17189 | -0.09213 | -0.01219 | 0.03222 |
| n500_LOQ_from_LN_q40 | substitute_zero | median | 20 | -0.16715 | 0.04035 | 0.43107 | 0.40766 | -0.84845 | -0.24565 | 0.06711 | 0.18539 | 20 | 0 | -0.19701 | 0.04756 | -1 | -0.28952 | 0.07910 | 0.21850 |
| n500_LOQ_from_LN_q40 | substitute_zero | sd | 20 | 0.13318 | 0.14588 | 0.19174 | 0.14153 | -0.17465 | 0.08249 | 0.19745 | 0.34938 | 20 | 0 | 0.06162 | 0.06750 | -0.08081 | 0.03817 | 0.09136 | 0.16166 |

## Reverse Kaplan–Meier

The mean is structurally non-identifiable. q0.025 and q0.10 are theoretically non-identifiable at both LOQs (`p ≤ F_Gamma(LOQ)`), so no accuracy metrics are assigned even when a finite numeric value is present. q0.50, q0.90, and q0.975 are theoretically identifiable; accuracy is conditional on replicate-level estimability and finite package output, with effective counts shown above and below.

## Figures

![moment_errors_sample_truth_n30_LOQ_from_LN_q10.png](moment_errors_sample_truth_n30_LOQ_from_LN_q10.png)

![moment_errors_sample_truth_n100_LOQ_from_LN_q10.png](moment_errors_sample_truth_n100_LOQ_from_LN_q10.png)

![moment_errors_sample_truth_n500_LOQ_from_LN_q10.png](moment_errors_sample_truth_n500_LOQ_from_LN_q10.png)

![moment_errors_sample_truth_n30_LOQ_from_LN_q40.png](moment_errors_sample_truth_n30_LOQ_from_LN_q40.png)

![moment_errors_sample_truth_n100_LOQ_from_LN_q40.png](moment_errors_sample_truth_n100_LOQ_from_LN_q40.png)

![moment_errors_sample_truth_n500_LOQ_from_LN_q40.png](moment_errors_sample_truth_n500_LOQ_from_LN_q40.png)

![moment_errors_population_n30_LOQ_from_LN_q10.png](moment_errors_population_n30_LOQ_from_LN_q10.png)

![moment_errors_population_n100_LOQ_from_LN_q10.png](moment_errors_population_n100_LOQ_from_LN_q10.png)

![moment_errors_population_n500_LOQ_from_LN_q10.png](moment_errors_population_n500_LOQ_from_LN_q10.png)

![moment_errors_population_n30_LOQ_from_LN_q40.png](moment_errors_population_n30_LOQ_from_LN_q40.png)

![moment_errors_population_n100_LOQ_from_LN_q40.png](moment_errors_population_n100_LOQ_from_LN_q40.png)

![moment_errors_population_n500_LOQ_from_LN_q40.png](moment_errors_population_n500_LOQ_from_LN_q40.png)

![reverse_km_quantile_errors.png](reverse_km_quantile_errors.png)

## Interpretation and limitations

The censored MLE remains a lognormal fit under Gamma generation, and log-ROS retains its log-scale assumptions. Results describe this specified Gamma design only; they do not establish general robustness or a universal ranking. Reverse-KM accuracy is conditional on identifiable, usable quantiles and must be read with availability. Inference, confidence intervals, UCLs, bootstrap, and coverage were not performed.

The pilot has 20 replicates per scenario and is not conclusive comparative evidence. Latent observations are not retained, so `sample_truth` cannot be independently regenerated from the result RDS alone. The analysis does not modify input RDS files.

