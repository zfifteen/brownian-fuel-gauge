# Claims Extracted from `THEORY.md`

This file decomposes `THEORY.md` into the smallest claims that are testable without strengthening the original argument.

It separates:

- claims that are directly testable from simulated or observed path data
- claims that are testable only after extra operational definitions are added
- claims that are not empirically testable as written

## Required shared definitions

Before any claim below can be tested, the following must be fixed in advance:

1. The envelope being used
2. What counts as a "near-boundary" event
3. How repeated visits during one excursion are collapsed into one event
4. The time scale of comparison: raw time, event time, or log-log time
5. How processes are variance-matched across families
6. Whether comparisons are made over a fixed horizon or a fixed window

Without those choices, several sentences in `THEORY.md` are directionally clear but not yet test-ready.

## Directly testable claims

### C1. Brownian near-boundary events thin in raw time

Source: the statement that the density of near-boundary events in real time should thin out as time grows.

Minimal claim:

> For a Brownian path measured against an iterated-logarithm-style envelope, the rate of near-boundary events per unit raw time decreases with time.

Smallest clean test:

- simulate Brownian paths
- pre-register a near-boundary event rule
- divide raw time into non-overlapping windows
- compare early-window event rate to late-window event rate

What would count against it:

- late-window event rates that are similar to or larger than early-window event rates under a stable event definition

### C2. Brownian waiting times between near-boundary events grow in raw time

Source: the statement that a path requires a long recovery period after a near-boundary event before it can challenge the boundary again.

Minimal claim:

> For Brownian motion, the waiting time from one near-boundary event to the next tends to increase as the event occurs later in the path.

Smallest clean test:

- detect successive near-boundary events on Brownian paths
- compute inter-event gaps in raw time
- test whether later event epochs are associated with larger subsequent raw-time gaps

What would count against it:

- no positive relationship, or a negative relationship, between event time and subsequent raw-time gap

### C3. Positive increment correlation reduces normalized finite-horizon contact counts

Source: the statement that positively correlated increments should produce fewer total envelope contacts than an uncorrelated process after normalizing for envelope shape.

Minimal claim:

> Over a fixed finite horizon, a positively correlated process with the same marginal variance as Brownian motion has fewer normalized near-boundary events than Brownian motion.

Smallest clean test:

- simulate Brownian and positively correlated families
- match marginal variance at each time or use the exact family-specific envelope
- apply the same pre-registered near-boundary event rule
- compare total event counts over the same horizon

What would count against it:

- correlated families showing equal or larger normalized total event counts than Brownian motion

### C4. Positive increment correlation reduces normalized fixed-window contact counts

Source: the statement that positively correlated paths should produce fewer total envelope contacts over any fixed window than an uncorrelated process from the same start.

Minimal claim:

> Over a fixed raw-time window, a positively correlated process has fewer normalized near-boundary events than Brownian motion, when both are compared from the same starting condition.

Smallest clean test:

- choose one or more non-overlapping windows in raw time
- count normalized near-boundary events for Brownian and correlated families inside each window
- compare family means window by window

What would count against it:

- one or more well-powered windows where correlated families consistently match or exceed Brownian contact counts

## Testable mechanism claims, but only after extra operationalization

### M1. The envelope acts as an active rate constraint, not just a passive boundary

Source: the statement that the envelope actively constrains how often the path can re-approach the ceiling.

Minimal operational form:

> Conditional on current time and current normalized position, a recent near-boundary event lowers the short-term hazard of another near-boundary event.

Why this needs extra work:

- `THEORY.md` does not define "active constraint" mathematically
- to test it, the theory needs a hazard model or another explicit prediction for post-contact suppression

What would count against it once operationalized:

- no measurable post-contact suppression after controlling for time and current normalized state

### M2. Positive correlation makes each near-boundary event cost more future opportunity

Source: the statement that positive correlation raises budget consumption per near-boundary event.

Minimal operational form:

> After a matched near-boundary event, positively correlated paths should on average wait longer than Brownian paths before the next near-boundary event.

Why this needs extra work:

- "budget consumption" is metaphorical in the current document
- the theory needs a measurable proxy such as conditional next-event waiting time

What would count against it once operationalized:

- matched correlated paths re-contacting as fast as or faster than Brownian paths

### M3. Recovery is naturally measured on the log-log clock

Source: the statement that recovery is measured in log-log time.

Minimal operational form:

> Inter-event spacing transformed onto the log-log clock should show a more stable structure than the same spacing measured in raw time.

Why this needs extra work:

- the current text says recovery is measured in log-log time, but does not say what quantitative pattern should appear there
- without that pattern, the claim is too vague for pass/fail use

What would count against it once operationalized:

- the log-log transform failing to produce the predicted stabilization or structure

## Claims that are not empirically testable as written

### N1. There is a hidden "saturation budget"

As written, this is an interpretive mechanism, not a measured variable.

It becomes testable only if the theory defines:

- what the budget is
- how it changes over time
- how a near-boundary event updates it

### N2. A single near-boundary event consumes a disproportionately large fraction of remaining room

This can be made testable, but not from the current wording alone.

To test it, the theory would need:

- a quantitative definition of "remaining room"
- a rule for what counts as "disproportionately large"

### N3. Real-world signals with declining contact frequency are still at "full statistical capacity"

This is a decision rule, not yet a measurement model.

It is not testable as written because the document does not define:

- "full statistical capacity"
- the observable criteria that distinguish structural thinning from genuine quieting

## Short list of the cleanest falsifiable claims

If the goal is to test the theory with the least ambiguity, these are the cleanest claims to target first:

1. `C1`: Brownian near-boundary event rate decreases over non-overlapping raw-time windows.
2. `C2`: Brownian inter-event gaps increase with event time.
3. `C3`: Positively correlated families have fewer normalized total near-boundary events over a fixed horizon than Brownian motion.
4. `C4`: Positively correlated families have fewer normalized near-boundary events within fixed raw-time windows than Brownian motion.

## Practical note for future experiments

The current theory text is strongest on directional predictions and weaker on exact operational definitions.

That means a good experiment should pre-register:

- the event definition
- the windowing rule
- the normalization rule
- the exact falsifier for each claim above

before interpreting any supportive or inconclusive result.
