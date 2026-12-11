# Experimental protocol — Part 2: Gamma-generating distribution and lognormal model misspecification

## Objective

This experiment evaluates the seven Part 1 estimators when observations are generated from a Gamma distribution while the likelihood method continues to fit a left-censored lognormal model. It studies one specified form of model misspecification. The current design sets the LOQs at the Gamma generating distribution's 10th and 40th percentiles, so the theoretical censoring probabilities are 10% and 40%. This differs from Part 1's lognormal-quantile thresholds; cross-phase differences therefore reflect both the generating distribution and different absolute LOQs.

The completed preliminary pilot is a historical experiment: it used the Part 1 absolute LOQs. Its RDS files and report are preserved unchanged, are not directly comparable with the current Gamma-quantile design, and must not be presented as results from this protocol version. New runs use the distinct design ID and run signature defined in the implementation.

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

## Gamma-quantile LOQs

Set thresholds using the Gamma generating distribution, with shape `k` and scale `theta` above:

| Name | Absolute LOQ | Gamma theoretical censoring probability |
|---|---:|---:|
| `LOQ_Gamma_q10` | 0.04494647161057463 | 0.10 |
| `LOQ_Gamma_q40` | 0.54222853886844657 | 0.40 |

Calculate each LOQ with `stats::qgamma(p, shape = k, scale = theta)` and verify it with `stats::pgamma()`. Record theoretical and realized censored proportions for each replicate; never force realized proportions to the theoretical values.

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

## Prespecified statistical analysis

All summaries are stratified by scenario, method, and estimand. Do not pool across scenarios, construct an overall method ranking, or perform inferential comparisons. `n_expected` is read from the validated manifest: 20 per scenario for the pilot and 2,000 per scenario for the planned definitive run.

### Signed errors and sample-truth benchmark

For replicate `i`, define the signed paired error `d_s,i = estimate_i - sample_truth_i`. For each scenario × method × estimand, among usable finite rows, report the mean and median of these paired errors, their sample SD, RMSE `sqrt(mean(d_s,i^2))`, and type-7 quantiles at 0.025, 0.25, 0.75, and 0.975. The median is the median of replicate-level paired differences, not a difference between two aggregate medians. These summaries describe error relative to that replicate's complete-sample statistic; their mean is not population bias.

### Population-target benchmark

Define `d_p,i = estimate_i - population_target_i`, where `population_target` is the corresponding theoretical Gamma parameter. Report Monte Carlo bias `mean(d_p,i)`, RMSE `sqrt(mean(d_p,i^2))`, sample SD of signed errors, and the same type-7 error quantiles. The RMSE includes sampling variability as well as estimator error; do not describe it as error caused solely by censoring. Keep this benchmark separate from `sample_truth`.

### Secondary relative-error summaries

Relative error is secondary and is calculated replicate by replicate as `(estimate - reference) / reference`, using `sample_truth` for the sample benchmark and `population_target` for the population benchmark. A ratio is eligible only when estimate, reference, and signed error are finite and the reference is strictly positive. Do not impose an epsilon-based cutoff, winsorize, truncate, or replace extreme ratios. Report the mean, median, type-7 0.025/0.25/0.75/0.975 quantiles, and `n_relative`; count non-calculable ratios separately. Do not calculate relative RMSE as a primary metric. The Reverse-KM q0.025 and q0.10 estimands are theoretically non-identifiable and have no relative-accuracy summaries, even if a finite package value exists.

### Availability and metric denominators

Every availability row reports `n_expected`, finite estimates, usable estimates, `n_metric`, `n_relative`, non-finite estimates, finite but excluded estimates, computational failures, theoretical/structural non-identifiability, sample non-estimability, not-returned values, warnings, and availability percentage. `n_metric` is the number of eligible finite signed errors for that benchmark; `n_relative` is the eligible positive-reference subset used for ratios. Include each effective denominator alongside its metric. Warnings are counted separately and do not alone exclude an otherwise valid estimate.

For the first six methods, a finite estimand row with status `success` or `partial` is usable if the method status is not `failed` or `non_converged`. Thus a finite mean can remain usable when another estimand from that method is partial. For Reverse KM, only a finite quantile with row status `success` and theoretical identifiability is usable. Method- or quantile-level computational failures are counted separately; theoretical non-identifiability takes precedence as the estimand's disposition, while a coincident execution error remains visible in the computational-failure diagnostic.

### Reverse-KM quantile eligibility

Theoretical identifiability requires `p > F_Gamma(LOQ)`. Consequently q0.025 and q0.10 are non-identifiable at both fixed LOQs and receive no accuracy metrics. q0.50, q0.90, and q0.975 are theoretically identifiable at both LOQs, but each replicate still requires `p` to exceed its realized censoring proportion and NADA to return a finite result without a quantile-specific error. Keep `not_estimable_in_sample`, `not_returned`, and `computational_failure` distinct. The Reverse-KM mean remains structurally non-identifiable. Always show availability denominators next to conditional accuracy summaries.

### Tables and figures

The analysis report contains: (1) design and empirical-censoring summaries by scenario; (2) availability/status counts by scenario × method × estimand; (3) separate sample-truth and population error tables with signed-error, RMSE, quantile, relative-error, and denominator summaries; and (4) a separate Reverse-KM availability and accuracy table, with accuracy only for q0.50, q0.90, and q0.975.

Produce twelve moment-error figures: six scenarios × two benchmarks, each with panels for mean, median, SD, and CV. The x-axis is method; the y-axis is signed error, with a zero reference. Show boxplot outliers, the full data range, and usable `n` per method. Use linear limits shared across scenarios for each estimand and benchmark, with separate scales across estimands. Produce one Reverse-KM figure with two benchmark rows and three quantile columns (q0.50, q0.90, q0.975), scenarios on the x-axis and signed error on the y-axis; show usable counts. Do not plot q0.025 or q0.10 accuracy, add censoring/error scatterplots, or create pooled rankings.

### Scope of interpretation

The lognormal MLE is deliberately misspecified under Gamma generation. Log-ROS retains its log-scale distributional assumptions. Interpret results within each Gamma scenario and do not generalize to all distributions. The two fixed LOQs produce Gamma censoring probabilities different from the Part 1 lognormal probabilities; cross-phase differences therefore cannot be attributed to distributional misspecification alone. The pilot is an end-to-end and descriptive analysis only, not conclusive comparative evidence. Latent samples are not retained, so stored `sample_truth` cannot be independently recomputed from the result RDS alone. Inference, confidence intervals, UCLs, bootstrap, and coverage remain excluded.

## Failure, reproducibility and validation

Record convergence failures, quantile-specific computational failures, non-finite values, unidentifiable estimands, all-censored samples, and samples with no censored values. Check fixed LOQs, censor counts, seed derivation, exact method/estimand keys, uniqueness, checkpoint signatures, resume behavior and combined-result reconciliation. Validate Gamma parameters, population targets and censoring probabilities independently. Verify that every method within a replicate received the same observed sample, the MLE continues to use the lognormal model, and every population reference uses Gamma values. The analysis is written to a separate seed- and run-type-specific report directory and does not overwrite pilot or simulation RDS files.

## Authorized pilot and definitive-run gate

The current-design pilot is 20 replicates for each of the six scenarios (120 total), uses master seed `20261208L` and the same per-replicate seed scheme, includes all seven methods, and has inference disabled. Its separate output directory is `results/pilot_gamma_monte_carlo_gamma_quantile_loq_seed_20261208/`. This pilot was not run as part of the stochastic-imputation implementation. Pilot output is for end-to-end validation and is not evidence for definitive comparative conclusions.

The earlier absolute-LOQ pilot remains archived at `results/pilot_gamma_monte_carlo_seed_20261208/` with its original report and results.

The definitive output directory is reserved as `results/gamma_monte_carlo_lognormal_misspecification_seed_20261208/`. The 2,000-replicate-per-scenario run is not authorized by this protocol implementation task; it requires separate explicit user authorization after review of code, tests and pilot. The historical absolute-LOQ pilot is a separate preliminary design and is not a substitute for a pilot under the current Gamma-quantile thresholds.
