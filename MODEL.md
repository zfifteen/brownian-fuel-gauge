# Operational Model for LIL Saturation Dynamics

This document operationalizes only the claims in [THEORY.md](THEORY.md).

It does not attempt to prove a new theorem, and it does not pull in the conjectures from `speculative/`. Its job is narrower: define exactly what we would measure if we want to test the budget idea in finite time.

## 1. Core Claim

The claim in `THEORY.md` can be stated in operational form as follows:

1. Near-envelope events should become sparser in ordinary time as time grows.
2. After a near-envelope event, the path should require a long recovery period measured on the `log log` time scale before it can credibly challenge the envelope again.
3. If the increments have positive correlation, then this recovery burden should be larger, so the process should produce fewer normalized envelope contacts than an uncorrelated baseline with the same marginal variance.

Everything below is aimed at measuring those three statements and nothing more.

## 2. Processes and Envelope Normalization

Let `X_n` be a centered discrete-time process observed for `n >= 3`.

For the Brownian or random-walk baseline, use the standard LIL envelope

`E_B(n) = sigma sqrt(2 n log log n)`

and define the normalized level

`Y_n^B = |X_n| / E_B(n)`.

For a comparison process `Z_n` with positively correlated increments, require that it be matched to the baseline in one-time marginal variance at each observation scale. If the correct reference envelope for `Z_n` differs from the Brownian envelope, normalize `Z_n` by that process's own reference envelope before comparing contact counts:

`Y_n^Z = |Z_n| / E_Z(n)`.

This is the minimum normalization needed to stay faithful to `THEORY.md`: the comparison is about contact frequency after accounting for the appropriate envelope shape, not about raw amplitude.

## 3. Near-Envelope Event Definition

The theory is about repeated approaches to the envelope, so we need a stable event definition that does not over-count jitter.

Choose `epsilon` with `0 < epsilon < 0.1`.

For any normalized path `Y_n`, define a near-envelope episode as an excursion into the band

`Y_n >= 1 - epsilon`

that begins only after the path was below the lower hysteresis threshold

`Y_n < 1 - 2 epsilon`.

Each episode contributes one event:

- `tau_j`: the time of the peak normalized level within episode `j`
- `y_j`: the peak value reached within episode `j`

This turns "many close points near the boundary" into one event per approach.

## 4. Time Scales

The theory distinguishes two clocks:

- Ordinary time: `n`
- Recovery time: `ell(n) = log log n`

For successive event times `tau_(j-1)` and `tau_j`, define the recovery gap

`Delta ell_j = ell(tau_j) - ell(tau_(j-1))`.

The budget claim predicts that recovery is structured in `Delta ell_j`, not just in raw differences `tau_j - tau_(j-1)`.

## 5. Direct Observables

The model avoids introducing an explicit parametric hidden state. Instead, it treats the "budget" as whatever mechanism is needed to explain the following observables.

### 5.1 Cumulative Event Count

`N(T; epsilon) = sum_j 1{tau_j <= T}`

This is the total number of isolated near-envelope events up to horizon `T`.

### 5.2 Event Density in Ordinary Time

`rho(T; epsilon) = N(T; epsilon) / T`

The theory predicts that this should decline with `T`.

### 5.3 Fixed-Window Contact Count

For a raw-time window of width `W`, define

`C(t, W; epsilon) = sum_j 1{t <= tau_j < t + W}`.

This quantity directly matches the statement in `THEORY.md` that contact events should thin out in Lebesgue time. For fixed `W`, later windows should typically contain fewer events than earlier windows.

### 5.4 Log-Log Recovery Gap

`G(T; epsilon) = mean_j Delta ell_j`

computed over events with `tau_j <= T`.

The theory predicts that `G(T; epsilon)` should increase with `T`.

### 5.5 Short-Recovery Repeat Rate

For a fixed `Delta > 0` in log-log time, define

`R(T, Delta; epsilon) = fraction of events tau_j <= T such that Delta ell_(j+1) <= Delta`.

If the budget picture is right, then rapid repeat contacts should become rarer as time grows, so `R(T, Delta; epsilon)` should fall in later regimes.

## 6. Operational Meaning of "Budget"

In this document, "budget" is not a separate theorem-level object with its own assumed dynamics.

It means only this:

- a near-envelope event should suppress the rate of another near-envelope event soon afterward
- the suppression should relax slowly on the `log log` scale
- positive correlation should increase the effective suppression

So the budget is inferred indirectly from thinning counts and lengthening log-log recovery gaps.

## 7. Testable Hypotheses

### H1. Baseline thinning

For the Brownian baseline:

- `rho(T; epsilon)` decreases with `T`
- `C(t, W; epsilon)` decreases as `t` moves to later raw-time windows, for fixed `W`

### H2. Log-log recovery

For the Brownian baseline:

- `G(T; epsilon)` increases with `T`
- `R(T, Delta; epsilon)` decreases with `T` for fixed `Delta`

This is the direct operational version of "a long recovery period measured in log-log time."

### H3. Correlation penalty

For a positively correlated comparison process matched in marginal variance:

- `N_Z(T; epsilon) < N_B(T; epsilon)`

after each process has been normalized by its own reference envelope.

Equivalently, over matched fixed raw-time windows and matched starting conditions, the correlated process should produce fewer near-envelope events than the uncorrelated baseline.

## 8. Falsification Rules

The model should be treated as false if any of the following consistently appears under careful simulation or data analysis:

1. Brownian near-envelope events remain roughly uniform in ordinary time after episode deduplication.
2. Brownian log-log recovery gaps do not lengthen with time.
3. Positively correlated processes, after appropriate normalization, show equal or more near-envelope contacts than the uncorrelated baseline.

These are the direct negations of the claims in `THEORY.md`.

## 9. Minimal Simulation Protocol

To test only the core theory:

1. Simulate many Brownian or random-walk paths up to a large horizon `T`.
2. Normalize by `E_B(n) = sigma sqrt(2 n log log n)`.
3. Detect near-envelope episodes using `epsilon` and the hysteresis rule.
4. Measure `N`, `rho`, `C`, `G`, and `R` across increasingly late windows.
5. Simulate one or more positively correlated comparison processes with the same marginal variance profile.
6. Normalize each comparison process by its own reference envelope.
7. Compare finite-time contact counts and recovery-gap statistics against the Brownian baseline.

One possible comparison family is fractional Brownian-type persistence, but the theory does not depend on that specific choice. Any positively correlated construction is acceptable if the marginal-variance matching and envelope normalization are handled correctly.

## 10. Monitoring Interpretation

The decision rule from `THEORY.md` is preserved directly:

A drop in recent envelope-contact frequency should not automatically be read as a quieter or safer signal. Under the budget view, apparent calm may simply mean the path has recently spent its approach capacity and is still in recovery.

So for monitoring purposes, low recent contact frequency is compatible with continued full statistical activity. Calm appearance is not, by itself, evidence of reduced risk.

## 11. Limits

This model is deliberately conservative.

- It does not specify a parametric hidden-state equation for budget depletion
- It does not assume a particular positive-correlation model
- It does not include the more speculative ideas in `speculative/`
- It only claims what `THEORY.md` claims: thinning contact density, log-log recovery, and a contact penalty under positive correlation

Its value is that it reduces the theory to a small number of quantities that can be measured and rejected without importing extra assumptions.
