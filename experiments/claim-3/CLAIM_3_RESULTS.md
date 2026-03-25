# Claim 3 Results

## Claim Under Test

> Over a fixed finite horizon, a positively correlated process with the same marginal variance as Brownian motion has fewer normalized near-boundary events than Brownian motion.

## Operationalization

- Baseline family: standard Brownian motion.
- Correlated families tested: persistent fractional Brownian motion and AR(1)-increment paths with positive correlation.
- Envelope normalization: each family uses its own variance-matched envelope.
- Brownian envelope: `sqrt(2 t log log t)` for `t >= 3`.
- fBm envelope: `t^H sqrt(2 log log t)` for `t >= 3`.
- AR(1) envelope: `sqrt(2 Var(S_t) log log t)` using the exact finite-time partial-sum variance, not only the asymptotic diffusion factor.
- Event rule: one near-boundary event is counted when `|X_t| / envelope(t)` enters the band `>= 1 - epsilon` and is not counted again until it drops below `1 - 2 * epsilon`.
- Comparison rule: each correlated family is evaluated separately against Brownian motion over the same fixed horizon.
- Family verdict rule: if the 95% bootstrap interval for `correlated - brownian` is fully below zero, that family supports Claim 3. If it is fully above zero, that family challenges Claim 3. Otherwise it is inconclusive.
- No pooled overall verdict is reported here, because the point of this version of the experiment is to resolve the evidence family by family before revising the claim.

## Bottom Line

This report is intentionally family-specific.

It does not collapse `fBm` and `AR(1)` evidence into one pooled verdict.

## Run Configuration

- Seed: `42`
- Paths per family: `192`
- Horizon: `4096`
- Near-boundary epsilon: `0.05`
- fBm H values: `0.6, 0.7`
- AR(1) rho values: `0.3, 0.6`
- Bootstrap repetitions: `2000`

## Family Summary

| Family | Brownian Mean | Correlated Mean | Corr - Brown | 95% CI | Verdict |
| --- | ---: | ---: | ---: | --- | --- |
| fBm H=0.60 | 4.057 | 2.630 | -1.427 | [-2.042, -0.839] | Supported |
| fBm H=0.70 | 4.057 | 1.906 | -2.151 | [-2.729, -1.583] | Supported |
| AR(1) increments rho=0.30 | 4.057 | 3.667 | -0.391 | [-1.125, 0.307] | Inconclusive |
| AR(1) increments rho=0.60 | 4.057 | 2.375 | -1.682 | [-2.307, -1.109] | Supported |

## Per-Family Results

### fBm H=0.60

Verdict: **Supported**

- Brownian mean total contacts: `4.057`
- Correlated-family mean total contacts: `2.630`
- Correlated minus Brownian: `-1.427`
- 95% bootstrap interval: `[-2.042, -0.839]`
- Interpretation: This family shows fewer normalized total contacts than Brownian motion in this run.

### fBm H=0.70

Verdict: **Supported**

- Brownian mean total contacts: `4.057`
- Correlated-family mean total contacts: `1.906`
- Correlated minus Brownian: `-2.151`
- 95% bootstrap interval: `[-2.729, -1.583]`
- Interpretation: This family shows fewer normalized total contacts than Brownian motion in this run.

### AR(1) increments rho=0.30

Verdict: **Inconclusive**

- Brownian mean total contacts: `4.057`
- Correlated-family mean total contacts: `3.667`
- Correlated minus Brownian: `-0.391`
- 95% bootstrap interval: `[-1.125, 0.307]`
- Interpretation: This family trends lower than Brownian motion in this run, but the interval still crosses zero.

### AR(1) increments rho=0.60

Verdict: **Supported**

- Brownian mean total contacts: `4.057`
- Correlated-family mean total contacts: `2.375`
- Correlated minus Brownian: `-1.682`
- 95% bootstrap interval: `[-2.307, -1.109]`
- Interpretation: This family shows fewer normalized total contacts than Brownian motion in this run.


## Artifacts

- `claim_3_path_counts.csv`: path-level total contact counts for every tested family.
- `claim_3_family_summary.csv`: per-family mean differences and bootstrap intervals.
- `claim_3_family_totals.png`: mean total-contact comparison plot.
- `CLAIM_3_RESULTS.md`: this report.
