# Claim 1 Results

## Claim Under Test

> For a Brownian path measured against an iterated-logarithm-style envelope, the rate of near-boundary events per unit raw time decreases with time.

## Operationalization

- Process family: standard Brownian motion.
- Envelope: `sqrt(2 t log log t)` for `t >= 3`.
- Event rule: one near-boundary event is counted when `|X_t| / envelope(t)` enters the band `>= 1 - epsilon` and is not counted again until it drops below `1 - 2 * epsilon`.
- Time comparison: non-overlapping raw-time windows.
- Windows used in this run: [3, 1026], [1027, 2049], [2050, 3073], [3074, 4097], [4098, 5121], [5122, 6145], [6146, 7168], [7169, 8192].
- Decision rule: compare each path's mean event rate in the first third of windows to its mean event rate in the last third. If the 95% bootstrap interval for `late - early` is fully below zero, the claim is supported. If it is fully above zero, the claim is challenged. Otherwise it is inconclusive.

## Bottom Line

Overall outcome: **Supported**

This run supports Claim 1.

Early-window mean event rate: `0.001853`

Late-window mean event rate: `0.000082`

Late minus early mean event rate: `-0.001771`

95% bootstrap interval for late minus early: `[-0.001896, -0.001640]`

## Run Configuration

- Seed: `42`
- Paths: `512`
- Horizon: `8192`
- Near-boundary epsilon: `0.05`
- Window count: `8`
- Bootstrap repetitions: `2000`

## Window Summary

| Window | Start | End | Width | Mean Count | Mean Rate | 95% CI |
| --- | ---: | ---: | ---: | ---: | ---: | --- |
| 0 | 3 | 1026 | 1024 | 3.330 | 0.003252 | [0.003023, 0.003490] |
| 1 | 1027 | 2049 | 1023 | 0.465 | 0.000454 | [0.000357, 0.000556] |
| 2 | 2050 | 3073 | 1024 | 0.211 | 0.000206 | [0.000154, 0.000267] |
| 3 | 3074 | 4097 | 1024 | 0.164 | 0.000160 | [0.000112, 0.000214] |
| 4 | 4098 | 5121 | 1024 | 0.127 | 0.000124 | [0.000084, 0.000172] |
| 5 | 5122 | 6145 | 1024 | 0.092 | 0.000090 | [0.000059, 0.000126] |
| 6 | 6146 | 7168 | 1023 | 0.092 | 0.000090 | [0.000061, 0.000122] |
| 7 | 7169 | 8192 | 1024 | 0.076 | 0.000074 | [0.000048, 0.000105] |

## Artifacts

- `claim_1_path_window_rates.csv`: path-level event counts and rates for each non-overlapping window.
- `claim_1_window_summary.csv`: per-window means and bootstrap intervals.
- `claim_1_event_rate.png`: mean event-rate profile across windows.
- `CLAIM_1_RESULTS.md`: this report.
