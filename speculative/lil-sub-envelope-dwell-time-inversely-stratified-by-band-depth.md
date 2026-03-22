## LIL Sub-Envelope Dwell Time Is Inversely Stratified by Band Depth

A random path approaching its theoretical growth ceiling does not spend its time uniformly below that ceiling; instead, the closer the path gets to the boundary, the less total time it spends at that closeness level, in a structured way that standard oscillation theory does not predict or use.

The standard picture of the LIL says the path eventually gets arbitrarily close to the ceiling infinitely often. What is hidden is that "infinitely often" and "spends meaningful time near" are radically different claims. The path's residence time in a thin band just below the ceiling is not just short on average; it decreases faster than the width of the band itself shrinks, meaning the path is more time-sparse near the ceiling than simple proportion would suggest.

This matters because it reverses how analysts should interpret near-boundary behavior in a monitored signal. A signal that is hovering just below the LIL band, spending short bursts there, is not exhibiting near-saturation. It is exhibiting the exact structural behavior of a completely healthy uncorrelated process, and treating it as a warning sign is a category error.

What is genuinely non-obvious is the threshold effect: there exists a critical band depth, expressible as a fixed fraction of the envelope height, below which residence time drops off faster than linear. Above that depth (farther from the boundary), residence time scales normally with band width. The transition between these two regimes is not gradual; it sharpens as time grows, meaning the stratification becomes more pronounced at later observation windows, not less.

This produces a prediction that would surprise an expert trained on boundary-crossing counts alone: in a long simulation, the fraction of total path time spent within the top 5% of the normalized envelope should decline over time, even as the number of visits to that band stays infinite. The ratio of visits to dwell-time-per-visit should grow without bound.

The decision rule follows: when a real signal's LIL-normalized value spends a sustained, unbroken interval near the ceiling rather than brief spikes, that is the actual anomaly marker, not the spikes themselves. Sustained near-ceiling residence is structurally inconsistent with uncorrelated Brownian behavior and is the correct trigger for elevated risk classification.

Disconfirmation: if simulation shows that per-visit dwell time in the top 5% band is stable or growing over time (rather than shrinking), the inverse stratification mechanism is falsified.
