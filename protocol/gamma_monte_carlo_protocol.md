# Experimental protocol — Part 2: Gamma-generating distribution and lognormal model misspecification

## Objective

This experiment evaluates the seven Part 1 estimators when observations are generated from a Gamma distribution while the likelihood method continues to fit a left-censored lognormal model. It studies one specified form of model misspecification. The comparison with Part 1 retains the same absolute LOQs; therefore generating distribution and resulting censoring intensity both change. The comparison cannot isolate a pure distributional-misspecification effect.

## Generating distribution and population targets

Use the shape-scale parameterization

`X ~ Gamma(shape = k, scale = theta)`,

where `k = 1 / (exp(1) - 1) = 0.5819767068693265` and `theta = sqrt(exp(1)) * (exp(1) - 1) = 2.832967799644`. Use `stats::rgamma()` and `stats::pgamma()` with explicit `shape` and `scale` arguments; do not substitute a rate parameter.

The Gamma mean and variance match those of Lognormal(0,1): mean `k*theta = 1.6487212707`, variance `k*theta^2 = 4.6707742705`, SD `2.1611974159`, and CV `1.3108324944`. Gamma median and requested theoretical quantiles differ from their Part 1 lognormal values. The configured population targets are calculated analytically for mean, SD and CV and with `stats::qgamma()` for median and quantiles.

| Probability | Gamma population quantile |
|---:|---:|
| 0.025 | 0.0041137546 |
| 0.10 | 0.0449464716 |
| 0.50 | 0.8484507269 |
| 0.90 | 4.3173808128 |
| 0.975 | 7.7307220696 |

## Fixed absolute LOQs

Retain the Part 1 thresholds without recalibration:

| Name | Absolute LOQ | Gamma theoretical censoring probability |
|---|---:|---:|
| `LOQ_from_LN_q10` | 0.2776062418520098 | 0.2800589326 |
| `LOQ_from_LN_q40` | 0.7761984141563507 | 0.4789271309 |

The names identify the lognormal source quantile, not a Gamma censoring percentage. Record theoretical `pgamma(LOQ, shape=k, scale=theta)` and realized censored proportion for each replicate; never force realized proportions to the theoretical values.

## Monte Carlo design

- n = 30, 100, 500; the two fixed LOQs above; 2,000 replicates per condition.
- Six scenarios and 12,000 generated samples in the definitive run.
- Master seed `20261208L`; replicate seeds follow the Part 1 deterministic rule `(master_seed + scenario_index * 1000003 + replicate_id) mod (.Machine$integer.max - 1) + 1`.
- In each replicate generate one complete Gamma sample, calculate its sample statistics, censor that same sample, and pass the same observed data to all seven methods.
- Store `sample_truth` and `population_target` as separate benchmarks.
- Inference, confidence intervals, UCLs, bootstrap and coverage calculations are disabled.
- Pilot output and definitive output use separate directories and run signatures.

## Methods and estimands

Use the unchanged Part 1 implementations: complete case; zero, LOQ/2 and LOQ substitution; log-ROS; censored lognormal MLE; and Reverse Kaplan–Meier. The MLE remains lognormal by design; do not fit Gamma likelihood. ROS retains its log transformation and is not distribution-free.

For the first six methods store mean, median, SD and CV. For Reverse KM retain a structural non-identifiability record for the mean and requested quantiles q0.025, q0.1, q0.5, q0.9 and q0.975. The sample reference is computed from the complete Gamma sample; population references are the corresponding Gamma targets above.

Reverse-KM theoretical identifiability is evaluated against the Gamma censoring probability for that fixed LOQ. Quantiles at or below `F_Gamma(LOQ)` are theoretically non-identifiable even if a package returns a finite number. Keep this status separate from sample non-estimability, not-returned values and computational failures. Report accuracy conditional on usable estimates together with availability counts. The nonparametric mean remains unidentified under the common threshold without additional assumptions.

## Failure, reproducibility and validation

Record convergence failures, non-finite values, unidentifiable estimands, all-censored samples, and samples with no censored values. Check fixed LOQs, censor counts, seed derivation, exact method/estimand keys, uniqueness, checkpoint signatures, resume behavior and combined-result reconciliation. Validate Gamma parameters, population targets and censoring probabilities independently. Verify that every method within a replicate received the same observed sample, the MLE continues to use the lognormal model, and every population reference uses Gamma values.

## Authorized pilot and definitive-run gate

The limited pilot is 20 replicates for each of the six scenarios (120 total), uses master seed `20261208L` and the same per-replicate seed scheme, includes all seven methods, and has inference disabled. It is saved only in `results/pilot_gamma_monte_carlo_seed_20261208/`. Pilot output is for end-to-end validation and is not evidence for definitive comparative conclusions.

The definitive output directory is reserved as `results/gamma_monte_carlo_lognormal_misspecification_seed_20261208/`. The 2,000-replicate-per-scenario run is not authorized by this protocol implementation task; it requires separate explicit user authorization after review of code, tests and pilot.
