# Claim 4 Results

## Claim Under Test

> Over a fixed raw-time window, a positively correlated process has fewer normalized near-boundary events than Brownian motion, when both are compared from the same starting condition.

## Operationalization

- Baseline family: standard Brownian motion.
- Correlated families tested: persistent fractional Brownian motion and AR(1)-increment paths with positive correlation.
- Same starting condition: all paths start at zero.
- Envelope normalization: each family uses its own variance-matched envelope.
- Brownian envelope: `sqrt(2 t log log t)` for `t >= 3`.
- fBm envelope: `t^H sqrt(2 log log t)` for `t >= 3`.
- AR(1) envelope: `sqrt(2 Var(S_t) log log t)` using the exact finite-time partial-sum variance.
- Event rule: one near-boundary event is counted when `|X_t| / envelope(t)` enters the band `>= 1 - epsilon` and is not counted again until it drops below `1 - 2 * epsilon`.
- Fixed-window design: the horizon is partitioned into pre-registered non-overlapping raw-time windows.
- Windows used in this run: [3, 514], [515, 1025], [1026, 1537], [1538, 2049], [2050, 2561], [2562, 3073], [3074, 3584], [3585, 4096].
- Primary family-level endpoint: the equal-weight average of window-specific rate differences (`correlated - brownian`) across the full pre-registered window set.
- Family verdict rule: if the family-level aggregate 95% bootstrap interval is fully below zero, that family supports Claim 4. If it is fully above zero, that family challenges Claim 4. Otherwise it is inconclusive.
- Per-window results are reported as diagnostics, not as the sole decision rule.

## Run Configuration

- Seed: `42`
- Paths per family: `512`
- Horizon: `4096`
- Near-boundary epsilon: `0.05`
- Window count: `8`
- fBm H values: `0.6, 0.7`
- AR(1) rho values: `0.3, 0.6`
- Bootstrap repetitions: `1500`

## Family Summary

| Family | Brownian Mean Rate | Correlated Mean Rate | Corr - Brown | 95% CI | Verdict |
| --- | ---: | ---: | ---: | --- | --- |
| fBm H=0.60 | 0.000963 | 0.000628 | -0.000335 | [-0.000421, -0.000246] | Supported |
| fBm H=0.70 | 0.000963 | 0.000421 | -0.000542 | [-0.000624, -0.000462] | Supported |
| AR(1) increments rho=0.30 | 0.000963 | 0.000891 | -0.000072 | [-0.000175, 0.000033] | Inconclusive |
| AR(1) increments rho=0.60 | 0.000963 | 0.000632 | -0.000331 | [-0.000421, -0.000245] | Supported |

## Per-Family Results

### fBm H=0.60

Verdict: **Supported**

- Brownian mean window rate: `0.000963`
- Correlated-family mean window rate: `0.000628`
- Aggregate correlated minus Brownian mean rate: `-0.000335`
- Aggregate 95% CI: `[-0.000421, -0.000246]`

| Window | Brownian Rate | Correlated Rate | Corr - Brown | 95% CI | Verdict |
| ---: | ---: | ---: | ---: | --- | --- |
| 0 | 0.005508 | 0.004005 | -0.001503 | [-0.001991, -0.001022] | Supported |
| 1 | 0.000692 | 0.000398 | -0.000294 | [-0.000474, -0.000103] | Supported |
| 2 | 0.000488 | 0.000175 | -0.000313 | [-0.000462, -0.000170] | Supported |
| 3 | 0.000294 | 0.000137 | -0.000156 | [-0.000259, -0.000057] | Supported |
| 4 | 0.000225 | 0.000092 | -0.000134 | [-0.000229, -0.000046] | Supported |
| 5 | 0.000187 | 0.000107 | -0.000080 | [-0.000160, 0.000004] | Inconclusive |
| 6 | 0.000157 | 0.000034 | -0.000122 | [-0.000189, -0.000065] | Supported |
| 7 | 0.000153 | 0.000072 | -0.000080 | [-0.000153, -0.000019] | Supported |

### fBm H=0.70

Verdict: **Supported**

- Brownian mean window rate: `0.000963`
- Correlated-family mean window rate: `0.000421`
- Aggregate correlated minus Brownian mean rate: `-0.000542`
- Aggregate 95% CI: `[-0.000624, -0.000462]`

| Window | Brownian Rate | Correlated Rate | Corr - Brown | 95% CI | Verdict |
| ---: | ---: | ---: | ---: | --- | --- |
| 0 | 0.005508 | 0.002827 | -0.002682 | [-0.003120, -0.002218] | Supported |
| 1 | 0.000692 | 0.000168 | -0.000524 | [-0.000701, -0.000355] | Supported |
| 2 | 0.000488 | 0.000111 | -0.000378 | [-0.000519, -0.000248] | Supported |
| 3 | 0.000294 | 0.000042 | -0.000252 | [-0.000349, -0.000164] | Supported |
| 4 | 0.000225 | 0.000053 | -0.000172 | [-0.000263, -0.000092] | Supported |
| 5 | 0.000187 | 0.000034 | -0.000153 | [-0.000233, -0.000084] | Supported |
| 6 | 0.000157 | 0.000054 | -0.000103 | [-0.000172, -0.000038] | Supported |
| 7 | 0.000153 | 0.000076 | -0.000076 | [-0.000149, -0.000011] | Supported |

### AR(1) increments rho=0.30

Verdict: **Inconclusive**

- Brownian mean window rate: `0.000963`
- Correlated-family mean window rate: `0.000891`
- Aggregate correlated minus Brownian mean rate: `-0.000072`
- Aggregate 95% CI: `[-0.000175, 0.000033]`

| Window | Brownian Rate | Correlated Rate | Corr - Brown | 95% CI | Verdict |
| ---: | ---: | ---: | ---: | --- | --- |
| 0 | 0.005508 | 0.004814 | -0.000694 | [-0.001240, -0.000137] | Supported |
| 1 | 0.000692 | 0.000738 | 0.000046 | [-0.000172, 0.000290] | Inconclusive |
| 2 | 0.000488 | 0.000519 | 0.000031 | [-0.000145, 0.000202] | Inconclusive |
| 3 | 0.000294 | 0.000294 | 0.000000 | [-0.000122, 0.000126] | Inconclusive |
| 4 | 0.000225 | 0.000221 | -0.000004 | [-0.000114, 0.000095] | Inconclusive |
| 5 | 0.000187 | 0.000183 | -0.000004 | [-0.000099, 0.000090] | Inconclusive |
| 6 | 0.000157 | 0.000187 | 0.000031 | [-0.000057, 0.000122] | Inconclusive |
| 7 | 0.000153 | 0.000172 | 0.000019 | [-0.000065, 0.000107] | Inconclusive |

### AR(1) increments rho=0.60

Verdict: **Supported**

- Brownian mean window rate: `0.000963`
- Correlated-family mean window rate: `0.000632`
- Aggregate correlated minus Brownian mean rate: `-0.000331`
- Aggregate 95% CI: `[-0.000421, -0.000245]`

| Window | Brownian Rate | Correlated Rate | Corr - Brown | 95% CI | Verdict |
| ---: | ---: | ---: | ---: | --- | --- |
| 0 | 0.005508 | 0.003410 | -0.002098 | [-0.002596, -0.001648] | Supported |
| 1 | 0.000692 | 0.000485 | -0.000206 | [-0.000409, -0.000004] | Supported |
| 2 | 0.000488 | 0.000305 | -0.000183 | [-0.000340, -0.000031] | Supported |
| 3 | 0.000294 | 0.000187 | -0.000107 | [-0.000225, 0.000000] | Inconclusive |
| 4 | 0.000225 | 0.000195 | -0.000031 | [-0.000130, 0.000065] | Inconclusive |
| 5 | 0.000187 | 0.000164 | -0.000023 | [-0.000114, 0.000065] | Inconclusive |
| 6 | 0.000157 | 0.000138 | -0.000019 | [-0.000094, 0.000061] | Inconclusive |
| 7 | 0.000153 | 0.000172 | 0.000019 | [-0.000061, 0.000095] | Inconclusive |


## Artifacts

- `claim_4_path_window_rates.csv`: path-level window contact rates for every family.
- `claim_4_family_summary.csv`: family-level aggregate window-effect estimates and intervals.
- `claim_4_window_summary.csv`: per-window rate differences and intervals.
- `claim_4_window_differences.png`: plot of family-specific per-window differences.
- `CLAIM_4_RESULTS.md`: this report.
