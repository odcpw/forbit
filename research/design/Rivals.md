# What else could produce a dip?

A second telescope can see an eclipse on a nearby star just as easily
as a transit on the intended star. The [comparison](rivals.py) asks
which explanations compete with the nominated period. The first
unflagged [Kepler fit](../joint/clocks.py) determines eligibility and
period in every case. The new calculation can only change the order
in which existing nominations are reviewed.

## A local likelihood calculation

Suppose a fitted contrast, divided by its standard error, is z. Under
a flat source take z to have a standard normal distribution. Under an
extra dip of standardized depth b the log likelihood ratio is
`bz − b²/2`. Put a half-normal distribution of scale s on b. Completing
the square gives a Gaussian of variance `v = s²/(1+s²)` and mean vz.
Integrating over b ≥ 0 gives

    H(z,s) = (v z² − log(1+s²))/2 + log(2 Φ(z √v)).

Φ is the standard normal cumulative distribution. The logarithm is
evaluated directly even in its small tail. The standardized scale s
uses a depth in flux units times the square root of the precision of
the contrast. Little precision drives H towards zero.

For an unconstrained displacement, replace the half-normal with a
zero-mean normal of scale 2 in each of m dimensions. The log ratio is

    G(z,m) = 0.4 ‖z‖² − (m/2) log 5.

The normalization penalizes an alternative for spreading support
over displacements that the data do not show. Missing measurements
supply a likelihood ratio of one.

## Does the prediction repeat?

Use the [selective procedure's](../selective/Method.md) eleven clock
slopes and four dilution factors. Approximate each slope as a constant
timing shift at the midpoint of this **one** later sector. For each
shift, form a depth d from the mean of the adjacent left and right
levels minus the central level. Each of the three regions needs two
samples. The precision I is the reciprocal of the central mean variance
plus one quarter of each side variance. Use I = 0 if unavailable.

Given Kepler depth D, precision J, and dilution f, take the predictive
mean to be fD and the extra variance to be `V = f²/J + (0.2 fD)²`.
The approximate log likelihood ratio against a flat prediction is

    r = 1 + VI
    L = (I d² − I (d − fD)² / r − log r)/2.

Integrate exp(L) over f, then over shift. The log of this average is
the repeat support R. Normalize the contribution of each shift to
obtain weights for later eclipse and centroid checks. This ties their
timing to the primary event. A missing window contributes exp(0).

The later observation is ignored entirely if less than half the clock
weight has coverage or if the mean expected strength at half depth,
`E[D √I/2]`, is below 1.5. This gate also prevents using a rival clock
to penalize a weak visit. Bound R below by −3 and above by 6. Lower
the upper bound to 1 unless at least half the updated clock weight
includes observations inside two or more distinct predicted events.
This counts observed windows. A single outlier can still dominate.

## Other sources of the signal

* **Binary.** Test a second eclipse over phases 0.38 through 0.62
  at 80% of the main duration. Use a uniform grid of
  `ceil(0.6 period/duration)` points bounded to 9–161. The depth prior
  scale is half the main depth in K and 0.35 times the K depth in T.
  Circular prefix sums give the local contrast at every phase, using
  the same three-region rule. Compute H for K and T. At a **shared**
  phase combine their ratios by multiplication, integrating over the
  later shift before averaging over phase. This lets the deeper eclipse
  anchor a search for a displaced companion. Mix this ratio equally
  with the ratio for unequal odd and even depths, using G with m = 1
  on their standardized difference in each band.
* **Blend.** Use G with m = 2 on the change in image centroid between
  in-event and adjacent samples. Assume standardized coordinates.
  The displacement direction can differ between instruments. Multiply
  their ratios after averaging over T shifts. No centroid in the
  archive reductions means no localization evidence.
* **Activity.** Exclude points within one full event duration of the
  Kepler event center. Fit a broad cosine trough at the nominated
  period to the remainder. Subtract the weighted segment mean of
  the negative cosine x separately within each segment. This removes
  nuisance offsets from both columns under the weighted inner product.
  For inverse variance weights w and centered flux y use
  `I = Σ wx²`, `z = Σ wxy / √I` and H with `s = D √I/2`.
  A genuine transit on a rotating star can also trigger this check.
* **Another period.** Test the next unflagged Kepler fit whose
  fractional period difference would accumulate over half an event
  duration across K. Use half the difference of the two original fit
  scores plus the difference between their repeat supports, rival
  minus lead. Missing rival forecasts give zero repeat support. A
  missing rival removes this term. The selected period stays fixed.

## Ranking and interpretation

Let F be the Kepler fit score and A the log ratio for each alternative.
The following fixed weights express judgments for this experiment.
They have no measured population interpretation.

| Alternative | Weight | A |
|---|---:|---|
| Noise | 1.50 | −log(1 + F/3) − R |
| Kepler artifact | 0.25 | −R |
| Binary | 0.20 | Log of the eclipse and alternating-depth mixture |
| Blend | 0.12 | Centroid log ratio |
| Activity | 0.08 | Broad trough log ratio |
| Other period | 0.35 | Adjusted fit difference |

A high fit can suppress the noise term while leaving the possibility
of a strong artifact. Set `a = log(weight) + A` and rank by

    −log Σ exp(min(a, 8)).

Higher scores go first. Cap each term to bound the influence of
unmodelled noise and round only the final rank to eight decimals.
Report the largest individual term if its uncapped value exceeds
zero, otherwise label the pattern target-like. This label describes
the comparison with individual alternatives, even when their sum
outweighs the target.

The rank is a composite diagnostic. Kepler-selected depths enter
their own priors, windows overlap, errors can be correlated, and the
alternatives can coexist. The binary calculation misses eccentric
systems outside the phase range. The activity model represents one
coherent mode. Dilution can hide even a real repeat. Consequently
this calculation supplies neither calibrated odds of a planet nor
a basis for rejecting a scientifically interesting source.
