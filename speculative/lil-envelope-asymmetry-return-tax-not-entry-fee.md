## LIL Envelope Asymmetry: The Path Pays a Return Tax, Not an Entry Fee

When a random signal approaches its theoretical growth ceiling and then retreats, the retreat itself is structurally biased in a way that standard boundary theory completely ignores: the downward journey away from the ceiling is systematically faster than the upward journey toward it, and this asymmetry becomes more pronounced at longer time horizons, not less.

The standard picture treats near-boundary excursions as symmetric events where a path drifts up, nearly touches the ceiling, and drifts back. What that picture misses is that the ceiling itself is growing during the excursion, so the path that turns around at a given normalized height is not returning to the same normalized landscape it rose from. The floor has effectively moved up slightly, compressing the gap the path fell into.

This means the distribution of descent speeds from near-boundary peaks is thinner-tailed on the slow side than the distribution of ascent speeds approaching those same peaks. A path can loiter on the way up because the ceiling drifts toward it incrementally, but it cannot loiter on the way down in normalized coordinates without the envelope effectively catching up to it again.

The non-obvious consequence is that you can tell whether a signal is approaching a new peak versus recovering from a prior one, purely from the speed of the normalized movement, without knowing where the path has been. Approach behavior is patient; retreat behavior is abrupt. This is a directional signature baked into the geometry, not the process.

Before this framing, an analyst would have no reason to expect that the temporal shape of a near-boundary excursion should be asymmetric, because standard oscillation theory gives no mechanism for a preferred direction of departure from a supremum region.

The concrete prediction is this: in a long simulation, if you align all near-boundary peak events by their peak time and measure the normalized path level before and after each peak, the average slope of the normalized path in the 10 steps before a peak should be measurably smaller in absolute value than the average slope in the 10 steps after the peak, across the ensemble. The upswing is slower; the downswing is faster.

Disconfirmation: if the pre-peak and post-peak slopes are statistically indistinguishable in absolute value after normalizing for the envelope's local growth rate, the geometric return asymmetry mechanism is falsified.

The decision rule follows: when monitoring a signal against an LIL-style boundary, a slow, sustained rise toward the boundary is structurally normal; a slow, sustained descent away from a recent boundary touch is not. Slow descent is the genuine anomaly indicator, because it implies the signal is not actually retreating in normalized space even while it appears to be falling in raw value.
