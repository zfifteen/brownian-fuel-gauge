# Claim 2 Results

## Claim Under Test

> For Brownian motion, the waiting time from one near-boundary event to the next tends to increase as the event occurs later in the path.

## Operationalization

- Process family: standard Brownian motion.
- Envelope: `sqrt(2 t log log t)` for `t >= 3`.
- Event rule: one near-boundary event is counted when `|X_t| / envelope(t)` enters the band `>= 1 - epsilon` and is not counted again until it drops below `1 - 2 * epsilon`.
- Gap rule: for each pair of successive events, the raw-time gap is `next_event_time - event_time`.
- Time comparison: event epochs are grouped into non-overlapping raw-time bins according to the earlier event in the pair.
- Bins used in this run: [3, 1026], [1027, 2049], [2050, 3073], [3074, 4097], [4098, 5121], [5122, 6145], [6146, 7168], [7169, 8192].
- Decision rule: compare the mean subsequent gap in the first third of bins to the mean subsequent gap in the last third, using a bootstrap that resamples whole paths so path-level dependence is preserved while all available gaps remain in play. If the 95% bootstrap interval for `late - early` is fully above zero, the claim is supported. If it is fully below zero, the claim is challenged. Otherwise it is inconclusive.

## Bottom Line

Overall outcome: **Supported**

This run supports Claim 2.

Early-gap observations used in the comparison: `1589` across `384` paths

Late-gap observations used in the comparison: `37` across `25` paths

Matched paths with both early and late gaps: `25`

Early-bin mean subsequent gap: `356.651`

Late-bin mean subsequent gap: `739.216`

Late minus early mean subsequent gap: `382.565`

95% bootstrap interval for late minus early: `[212.187, 579.141]`

## Run Configuration

- Seed: `42`
- Paths: `512`
- Horizon: `8192`
- Near-boundary epsilon: `0.05`
- Bin count: `8`
- Bootstrap repetitions: `2000`

## Bin Summary

| Bin | Start | End | Gap Observations | Paths | Mean Gap | Median Gap | 95% CI |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | --- |
| 0 | 3 | 1026 | 1402 | 381 | 336.743 | 32.000 | [283.713, 393.886] |
| 1 | 1027 | 2049 | 187 | 82 | 505.909 | 172.000 | [375.552, 647.343] |
| 2 | 2050 | 3073 | 84 | 47 | 602.190 | 235.500 | [433.505, 785.292] |
| 3 | 3074 | 4097 | 58 | 32 | 504.431 | 293.000 | [379.431, 652.006] |
| 4 | 4098 | 5121 | 48 | 30 | 644.708 | 388.500 | [471.455, 840.616] |
| 5 | 5122 | 6145 | 36 | 26 | 735.306 | 607.000 | [548.547, 929.756] |
| 6 | 6146 | 7168 | 28 | 24 | 830.286 | 756.000 | [641.004, 1017.179] |
| 7 | 7169 | 8192 | 9 | 6 | 455.889 | 364.000 | [291.522, 633.458] |

## Artifacts

- `claim_2_gap_records.csv`: event-pair-level raw gaps and their event-time bins.
- `claim_2_bin_summary.csv`: per-bin means, medians, path counts, and bootstrap intervals.
- `claim_2_gap_profile.png`: mean subsequent gap profile across event-time bins.
- `CLAIM_2_RESULTS.md`: this report.
