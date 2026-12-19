# Can smooth variation explain the dip?

A planet can transit a rotating star. Penalizing the presence of a
sinusoid can therefore demote a genuine transit, especially when the
star is measured thousands of times. The [previous score](../design/Rivals.md)
compared a broad phase-locked trough with a flat baseline. The
[replacement](compete.py) allows smooth variability under both explanations
and asks how much narrow dimming remains after predicting that variability
from **different** parts of the orbit.

The host, bank, proposed period, TESS follow-up, binary term and all
other relative weights stay fixed. No trial label enters the fit.
Use the first unflagged Kepler nomination and its existing prepared
flux, weights and observing segments.

## Fit the waveform outside the test window

Let the candidate period, epoch and duration be P, E and D. Write
φ = 2π(t − E)/P and let x be the absolute distance in time from the
nearest predicted event in units of D. Use the four columns

    Z = (cos φ, sin φ, cos 2φ, sin 2φ).

The quadrature components permit an arbitrary rotation phase. The
second harmonic permits two broad troughs per cycle. Each segment
has its own unknown constant. For x ≥ 1.5, remove segment means with
the same weights W from each column to obtain Z₀. The waveform fit
excludes the event and both comparison shoulders.

With a zero-mean Gaussian prior of scale τ = 0.01 in fractional flux
on each coefficient, the conditional linear fit is

    A = Z₀ᵀ W Z₀ + τ⁻² I
    β = A⁻¹ Z₀ᵀ W y.

Here the products use only the outside samples. Mean-centering y
again within each segment would leave the result unchanged since
the columns of Z₀ are orthogonal to the segment indicators. The
ridge keeps the fit defined even if the phase coverage is poor.

## Predict the actual event contrast

Use only x < 1.5 for the following products. The negative box is −1
inside x < 0.5 and zero in the shoulders. Remove its weighted segment
means on these samples to obtain u. Then

    J = uᵀ W u
    v = Zᵀ W u / J
    d = uᵀ W y / J − vᵀ β.

Thus the waveform is tested through the part that can actually
mimic a dip given the observed sampling. For a symmetric sample and
a slowly changing wave, the constant cancels and the linear part
is odd, leaving only curvature and higher orders. With asymmetric
gaps, the projection automatically includes the unbalanced slope.
Any offset constant within a segment cancels from both fits.

The activity comparison is neutral if fewer than four segments carry
positive event information or any single segment supplies at least
80% of J. These safeguards apply only to this term. Eligibility and
the retained binary check are unchanged.

## Propagate two sources of uncertainty

Under independent Gaussian errors with inverse variances W, the event
contrast has variance 1/J and the waveform coefficients have conditional
covariance A⁻¹. The outside and event masks are disjoint, so the working
variance for d under this model is

    V₀ = 1/J + vᵀ A⁻¹ v.

The underlying time series can be correlated and the waveform can
evolve. Compute d₍₋ₛ₎ again after omitting each observing segment s,
including its contribution to the waveform fit. The segment-specific
sums above can be subtracted before solving four-dimensional systems.
For G segments use the jackknife sensitivity estimate

    Vⱼ = (G − 1) / G × Σₛ (d₍₋ₛ₎ − meanₛ d₍₋ₛ₎)²
    V = max(V₀, Vⱼ).

Taking the larger variance avoids shrinking a noisy nominal error
merely because the segments agree. It cannot ensure coverage under
common-mode noise or serial dependence between segments. The
[underlying weights](../joint/clocks.py) already include robust
segment scatter, clipping and a cadence discount.

## Keep the binary evidence separate

Compare residual depth zero with a positive narrow depth b having
a half-normal prior of scale τ. For z = d/√V and s = τ/√V the log
likelihood ratio of the positive model to zero is

    r = s² / (1 + s²)
    H = (r z² − log(1 + s²)) / 2 + log(2 Φ(z √r)).

This follows by integrating exp((2db − b²)/(2V)) against the
half-normal density on b ≥ 0. The smooth-only term competes
**against** the positive model and therefore receives log(0.08) − H.
Retain the [original mixture and cap](../design/rivals.py) for all
terms. Very uncertain events tend to contribute log(0.08).
A precisely measured residual near zero supports the smooth-only
explanation. A significant residual dip is compatible with a target
or a binary, so keep the shared-secondary and alternating-depth
evidence. The diagnostic arm omits only that binary term.

The score is conditional on an already selected clock. The waveform
and noise checks share data with the original selection and with
other mixture terms. Smooth-only and noise can overlap. Correlated
fluctuations can resemble a transit, and a genuine signal with timing
variations can leak into the waveform fit. Treat this as a ranking
statistic, without interpreting it as a false-positive probability.

## Paired comparison

On 1,024 fresh synthetic queues of four, compare the replacement with
the original physical ranker. Require at least 32 net correct gains,
an exact one-sided paired probability at most 0.01, no increases in
false reviews, controls, wrong periods or empty slots, and no losses of
correct faint or weak-follow-up selections. The binary omission is
descriptive and cannot rescue a failure. A synthetic pass would still
need independent validation on the sky.

In engineering checks, direct dense least squares reproduced the
projected contrast on planted smooth waves with and without dips.
Adding arbitrary segment offsets left the contrast unchanged. On the
first 300 systems of the retired physical simulation, the 152 nominees
kept their original eligibility and period. Those checks establish
neither scientific performance nor a promotion decision.
