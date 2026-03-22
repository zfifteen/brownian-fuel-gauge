## The LIL Envelope as a Non-Renewable Saturation Budget

A random walk or Brownian path carries a hidden, consumable budget for how many times it can credibly challenge its theoretical growth boundary, and that budget depletes at a rate that is structurally mismatched with the boundary's own growth speed.

The standard view treats the Law of the Iterated Logarithm envelope as a passive ceiling the path never quite pierces. What that view misses is that each near-boundary event imposes an implicit "recovery debt" on the path, because the boundary grows so slowly (doubly-logarithmically) that any local oscillation large enough to reach it already consumes a disproportionate fraction of the variance available at that timescale.

This is non-obvious because most analysts expect that an almost-sure limsup of 1 means boundary contacts are uniformly spread through time, just thinning slightly as the process runs longer. The budget view predicts something sharper: contact events cluster heavily in early time windows and then go sparse at a rate faster than the boundary's own log-log growth would suggest.

What changes in how we see the system is the causal direction. The boundary is not passively absorbing near-misses. The path is actively exhausting the statistical room that would allow future near-misses, and the depletion rate is set by the ratio of local increment variance to the boundary's log-log correction term.

The prediction that would not have been obvious before: if you introduce even mild positive correlation between increments (as in fractional Brownian motion with Hurst index slightly above one-half), the per-event budget cost rises faster than the envelope widens, so the total count of envelope contacts over any finite observation window should fall below that of the uncorrelated case, not by a small correction, but by a predictable multiplicative factor tied to the Hurst index.

The concrete behavior to expect: in a real-world noisy signal tracked against an iterated-logarithm band, a sustained period of calm (few boundary contacts) is not evidence that the signal is settling down. It is structural evidence that the signal has recently spent its boundary-approach budget and is in a forced recovery phase. Treating that calm as "low risk" is a systematic error this model would detect.

The decision rule flows directly: when an LIL-normed signal shows fewer than the baseline-expected boundary contacts over a rolling log-log time window, do not reduce monitoring intensity. Instead flag the process as budget-depleted and raise the prior probability of a large excursion in the next log-log epoch.
