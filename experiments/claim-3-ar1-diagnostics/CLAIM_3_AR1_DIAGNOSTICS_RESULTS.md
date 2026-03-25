# Claim 3 AR(1) rho=0.30 Diagnostics

## Goal

Determine whether the `AR(1) increments rho=0.30` family was implemented incorrectly, or whether the earlier inconclusive result came from weak effect size and insufficient power.

## What This Diagnostic Tests

- It reuses the exact Claim 3 implementation for Brownian simulation, AR(1) simulation, normalization, event detection, and bootstrap comparison.
- It varies only the experiment size: number of paths and horizon.
- It checks verdict stability across multiple seeds for each configuration.
- It then reruns the strongest configuration with more seeds to see whether the family becomes decisive.

## Bottom Line

The current AR(1), rho=0.30 implementation does not look structurally wrong. The earlier inconclusive result is explained by weak effect size relative to the original experiment's power, not by a broken family implementation.

## Diagnostic Grid

- AR(1) rho: `0.3`
- Epsilon: `0.05`
- Diagnostic seeds per configuration: `4`
- Definitive seeds: `12`
- Diagnostic bootstrap reps: `600`
- Definitive bootstrap reps: `800`

| Paths | Horizon | Runs | Support | Inconclusive | Challenge | Support Rate | Mean Diff | Aggregate 95% CI | Aggregate Verdict |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | --- | --- |
| 192 | 4096 | 4 | 2 | 2 | 0 | 0.500 | -0.893 | [-1.426, -0.471] | supports |
| 384 | 4096 | 4 | 2 | 2 | 0 | 0.500 | -0.655 | [-0.941, -0.368] | supports |
| 512 | 4096 | 4 | 3 | 1 | 0 | 0.750 | -0.674 | [-0.892, -0.457] | supports |

## Chosen Definitive Configuration

- Paths: `192`
- Horizon: `4096`
- Diagnostic support rate at this configuration: `0.500`
- Diagnostic challenge rate at this configuration: `0.000`
- Diagnostic aggregate 95% CI at this configuration: `[-1.426, -0.471]`
- Diagnostic aggregate verdict at this configuration: `supports`

## Definitive Rerun Summary

- Runs: `12`
- Support count: `6`
- Inconclusive count: `6`
- Challenge count: `0`
- Support rate: `0.500`
- Mean AR(1) - Brownian difference: `-0.717`
- Median AR(1) - Brownian difference: `-0.630`
- Aggregate 95% bootstrap interval across seed-level mean differences: `[-0.956, -0.530]`

| Seed | Brownian Mean | AR(1) Mean | AR(1) - Brownian | 95% CI | Verdict |
| ---: | ---: | ---: | ---: | --- | --- |
| 0 | 3.844 | 3.344 | -0.500 | [-1.130, 0.131] | inconclusive |
| 1 | 3.812 | 3.370 | -0.443 | [-1.042, 0.167] | inconclusive |
| 2 | 4.990 | 3.255 | -1.734 | [-2.537, -1.036] | supports |
| 3 | 4.542 | 3.646 | -0.896 | [-1.573, -0.171] | supports |
| 4 | 3.432 | 3.078 | -0.354 | [-0.891, 0.156] | inconclusive |
| 5 | 3.896 | 3.547 | -0.349 | [-0.990, 0.266] | inconclusive |
| 6 | 4.078 | 3.292 | -0.786 | [-1.412, -0.119] | supports |
| 7 | 4.099 | 3.167 | -0.932 | [-1.594, -0.296] | supports |
| 8 | 3.719 | 3.307 | -0.411 | [-1.026, 0.146] | inconclusive |
| 9 | 3.766 | 3.208 | -0.557 | [-1.120, 0.042] | inconclusive |
| 10 | 4.010 | 3.307 | -0.703 | [-1.349, -0.135] | supports |
| 11 | 4.474 | 3.531 | -0.943 | [-1.620, -0.276] | supports |

## Interpretation

- If the aggregate seed-level effect stays below zero after calibration, then the earlier family-level inconclusive result was a power problem, not an implementation mismatch.
- If challenges appear even after calibration, then the family implementation or the claim itself needs deeper re-examination.

## Artifacts

- `ar1_rho_0_30_diagnostic_runs.csv`: seed-level results for the configuration sweep.
- `ar1_rho_0_30_config_summary.csv`: support and challenge rates by configuration.
- `ar1_rho_0_30_definitive_runs.csv`: seed-level results for the chosen definitive configuration.
- `ar1_rho_0_30_support_rates.png`: stacked support/inconclusive/challenge rates by configuration.
- `CLAIM_3_AR1_DIAGNOSTICS_RESULTS.md`: this report.
