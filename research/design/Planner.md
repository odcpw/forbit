# Which sector could tell two explanations apart?

Suppose one clock predicts a dip on Tuesday. A rival predicts dips on
Tuesday **and** Friday. Better measurements of Tuesday may tell us very
little about the difference. A Friday visit could resolve it, provided
the timing error leaves the event in view and the instrument could see
a diluted dip.

The [planner](planner.py) gets the Kepler measurements, their ordered
fits and each later sector's identifier, endpoints and price. It sees
no later flux, measured scatter, precise timestamps or quality flags.
The [trial](Protocol.md) requests one sector per Kepler nomination.
Each host has a hard price ceiling equal to its earliest visit. Within
that ceiling choose the largest forecast information per decimal MB.
Round bits and the resulting rate to ten decimal places. Break rate
ties by earlier start and then lower sector number. There is no
reallocation of unused bytes. A higher rate can mean less total
information if the visit is much cheaper.

## A question worth up to one bit

Let B = 1 mean that the leading dip train repeats by itself. Give that
branch half the design weight. Split the other half equally among
the following alternatives.

* No repeat.
* The lead plus a secondary dip half an orbit later, 60% as deep
  and 85% as wide.
* One competing dip train, if available. Use the next positive-depth
  fit whose relative period difference accumulates at least half a
  lead duration across the primary observing span.

These are deliberately balanced design weights. They make the same
question comparable across visits. They say nothing about the
frequency of planets. A background source can also give B = 1.
The [later analysis](Rivals.md) can consider additional explanations.

For a fit with epoch E, period P and duration D, take C and L to be
the midpoint and span of the first series. At slope s, move every
predicted event center together using

    t(k, s) = C + (E + kP − C) (1 + s D/L).

The same slope moves the secondary. Use the [existing quadrature](../selective/Method.md)
of eleven slopes and four depth ratios. The product weights sum to
one within each repeating explanation. There is no scan for a
particularly fortunate slope after seeing the data.

## Forecast the possible measurements

Tile each window uniformly with ceil(48 × days) exposures, up to
4,096. Zero to two exposures carry no information after baseline
removal. For each exposure use the fraction of its time inside the
predicted box. Multiply by the fitted Kepler depth and the depth ratio.
Model positive flux loss in units of the same conservative noise proxy
used in the [earlier comparison](../joint/visits.py), the greater of
0.001 and three times the median primary error. Assume independent
standard normal errors in these units.

Let m be one predicted vector of flux losses. Project away an arbitrary
constant and linear trend. With a unit centered time vector u and n
samples this gives

    R m = m − mean(m) 1 − u (uᵀ m).

Average projected profiles over slope within each repeating model.
Use the unit mean lead direction as the first axis. Use the strongest
mean if the lead vanishes. Remove that axis and take the longest
remaining mean as the second direction if present. All depth ratios
scale a profile, so averaging over them would multiply every mean by
the same constant. Write Q for these orthonormal columns. The
projected forecast conditional on template m has mean Qᵀ R m and
identity covariance, since Qᵀ R Q = I.

For each axis sort every projected component center, including zero,
and each center shifted by ±1 noise unit. Choose 17 equally spaced
indices across that sorted list, rounding indices down. Add a cut
midway between each pair of consecutive component centers more
than six noise units apart. This keeps an isolated alternative from
sharing a coarse bin with a distant tail. Include both tails. Repeated
cuts yield empty cells. All cuts are determined before retrieval. With mean z and bounds a, b the cell
probability is Φ(b − z) − Φ(a − z). Multiply the two cell probabilities
**within** each component, then average with the branch's weights.
This integrates the same drift and dilution on both axes. Averaging
each axis first would instead let one visit have two different clocks.

## Expected information after compression

Call the resulting cell distributions p and q for B = 1 and B = 0.
For M = (p + q)/2 the expected reduction in binary entropy is

    I = H(M) − [H(p) + H(q)] / 2,
    H(p) = −Σ pⱼ log₂(pⱼ).

This is the Jensen–Shannon divergence in bits. Expanding H also gives
I = 1 − Σ Mⱼ h₂(pⱼ / (pⱼ + qⱼ)), where h₂ is binary entropy and empty
cells contribute zero. Thus I lies between zero and one. Identical
forecasts earn zero. Even a perfect repeat cannot exclude a binary if
the secondary always falls outside the visit. With no rival and perfect
separation of repeat from flat, that case is worth only
1 − (3/4) h₂(2/3) ≈ 0.311 bits before compression.

Within this forecast model, each cell's posterior is the average of
the full-data posteriors inside it. Concavity of binary entropy makes
this compressed information a lower bound on the full model's
information. The bound need not hold for actual sky observations.
The simplified cadence, noise, eclipse shape and prior weights ignore
real gaps, systematics and source confusion. This is a prospective
design score. Only a paired comparison can establish whether buying
its preferred sector improves the use of review time.
