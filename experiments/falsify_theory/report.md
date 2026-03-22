# Falsification Attempt for THEORY.md

## Bottom Line

Overall outcome: **Inconclusive**

This run was mixed. Nothing here cleanly falsified all of the direct theory claims, but the support was not decisive.

This script is intentionally narrow. It only tries to test the direct simulation-facing claims in THEORY.md. It does not test the downstream real-world decision rule.

## What This Script Actually Tests

1. Brownian near-boundary contact events should become sparser in later raw-time windows.
2. Positively correlated processes should show fewer normalized near-boundary contact events than the Brownian baseline.

The theory also talks about long recovery on the log-log clock. Because the document does not specify an exact numerical falsification rule for that idea, this script reports Brownian recovery-gap summaries as descriptive evidence only. It does not use those summaries by themselves to fail the theory.

## Direct Results

### Claim 1: Brownian Thinning Over Time

Claim: counted near-boundary contact events should thin out in ordinary time.

Result: **Supported**. Early fixed windows averaged `2.271` counted contacts, while late fixed windows averaged `0.083`. The late-minus-early difference was `-2.188`, with bootstrap interval `[-3.042, -1.374]`.

Interpretation: if later windows are genuinely sparser than earlier ones, this part of the theory survives. If they are not, this part is challenged.

### Claim 2: Positively Correlated Processes Show Fewer Contacts

Claim: after each process is normalized by the envelope appropriate to that process, positively correlated paths should show fewer counted near-boundary contacts than Brownian motion over the same finite horizon.

Result: **Inconclusive**.

For `fBm H=0.60`, the result was **supported**. Brownian paths averaged `4.458` total counted contacts, while this family averaged `2.083`. The correlated-minus-Brownian difference was `-2.375`, with interval `[-3.793, -1.083]`.
For `fBm H=0.70`, the result was **supported**. Brownian paths averaged `4.458` total counted contacts, while this family averaged `1.667`. The correlated-minus-Brownian difference was `-2.792`, with interval `[-3.879, -1.373]`.
For `AR(1) increments rho=0.30`, the result was **inconclusive**. Brownian paths averaged `4.458` total counted contacts, while this family averaged `3.833`. The correlated-minus-Brownian difference was `-0.625`, with interval `[-2.125, 0.838]`.
For `AR(1) increments rho=0.60`, the result was **supported**. Brownian paths averaged `4.458` total counted contacts, while this family averaged `2.292`. The correlated-minus-Brownian difference was `-2.167`, with interval `[-3.667, -0.790]`.

Interpretation: the original theory says positive correlation should reduce normalized contacts. That happened clearly for `fBm H=0.60`, `fBm H=0.70`, `AR(1) increments rho=0.60`. No tested correlated family clearly went the wrong way in this run.

## Descriptive Recovery Summary

This section is descriptive only. It reports how Brownian inter-event spacing looks on the raw-time and log-log clocks, but it is not used as a standalone pass/fail rule.

In event-time bin `3-32`, there were `35` measured inter-event gaps. The mean raw-time gap was `194.943` and the mean log-log gap was `0.623`. The median raw-time gap was `13.000` and the median log-log gap was `0.561`.
In event-time bin `33-368`, there were `24` measured inter-event gaps. The mean raw-time gap was `371.708` and the mean log-log gap was `0.144`. The median raw-time gap was `51.500` and the median log-log gap was `0.066`.
In event-time bin `369-4096`, there were `26` measured inter-event gaps. The mean raw-time gap was `603.808` and the mean log-log gap was `0.047`. The median raw-time gap was `364.000` and the median log-log gap was `0.020`.

## How The Overall Verdict Was Assigned

The overall run is marked as challenged if either direct theory claim is challenged. It is marked as not falsified only if both direct claims are supported. Anything in between is labeled inconclusive.

## Run Configuration

- Seed: `42`
- Paths per family: `24`
- Horizon: `4096`
- Contact band epsilon: `0.05`
- fBm H values: `0.6, 0.7`
- AR(1) increment correlations: `0.3, 0.6`
- Window count: `8`
- Window width: `256`

## Artifact Guide

- `report.md`: human-readable summary of what was tested and what happened.
- `summary.json`: machine-readable verdicts and intervals.
- `path_summaries.csv`: total counted contacts by path and family.
- `window_counts.csv`: per-window contact counts used for the thinning test.
- `recovery_summary.csv`: descriptive Brownian inter-event gap summaries.
- `brownian_thinning.png`: the easiest visual for the Brownian thinning claim.
- `family_total_counts.png`: total counted contacts across Brownian and correlated families.
- `family_window_counts.png`: how per-window contact counts compare across families.
