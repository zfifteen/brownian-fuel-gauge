## The LIL Envelope Is a Budget, Not Just a Boundary

A random path like Brownian motion has a hidden "saturation budget" that gets consumed at a rate set by how fast the path oscillates relative to how fast the boundary grows. Most analyses treat the envelope as a passive ceiling that the path merely fails to exceed. But the envelope is actually an active constraint on the rate at which a path can approach that ceiling repeatedly over time.

The non-obvious point is this: the envelope grows as the double-logarithm of time, which is extraordinarily slow. A path's local oscillations, meanwhile, scale as the square root of elapsed time. The ratio of these two rates determines how much headroom the path "spends" each time it lunges toward the boundary.

Because the envelope budget accumulates so slowly, the act of approaching it once consumes a disproportionately large fraction of the remaining statistical room for the path at that time-scale. This means the path effectively goes into a kind of local saturation after each near-boundary event, requiring a long recovery period measured in log-log time before it can challenge the boundary again.

What this implies is that the *density* of near-boundary events in real time should thin out at a predictable rate as time grows, not remain uniform. Standard intuition from the oscillation picture suggests paths brush the boundary frequently; the budget view says those events become increasingly sparse in Lebesgue time even as they remain infinitely many.

The concrete prediction follows: if the increments of the process carry any positive correlation across time (more persistence than pure Brownian motion), the budget consumption per near-boundary event rises faster than the envelope compensates. The path then exhausts its boundary-approach budget sooner, producing fewer total envelope contacts over any fixed window than an uncorrelated process starting from the same position.

This is directly testable: compare the finite-time count of envelope-contact events between correlated and uncorrelated processes with the same marginal variance. If the correlated process consistently shows fewer contacts even after normalizing for the different envelope shape, the budget mechanism is confirmed. If correlated processes show equal or more contacts, the model is falsified.

The decision rule is: when measuring any real-world noisy signal against an iterated-logarithm style band, a drop in contact frequency over time is not a sign of a quieter signal; it is a structural consequence of the path consuming its saturation budget, and the signal should be treated as operating at full statistical capacity even when it appears calm.
