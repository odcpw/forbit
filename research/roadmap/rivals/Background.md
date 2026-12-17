# Can the light outside the eclipses explain the apparent extra dip?

A pulsating star can reach nearly the same point in its oscillation at
every proposed long-period event. A local line removes a slope but
leaves curvature. A smooth trough can then look like a deeper eclipse.
The [background check](noiseguard.py) asks how much of the inferred
signal survives subtracting an oscillation learned outside the fitted
events. Only an already accepted extra dip enters this check.

[Kepler's DR25 search](https://doi.org/10.3847/0004-6256/152/6/158)
removed harmonic signals and noted that doing so could also weaken
short-period transits. Here the original search and decisions stay
intact. The check holds a call for further study and never proposes a
replacement period.

## Why periodic interference can repeat

At times $e+jP$, the complex exponential of an oscillation of frequency
$f$ advances by $2\pi fP$ per event. For $m$ consecutive centers the
factor multiplying its amplitude after averaging has magnitude

$$
\left|\frac{1}{m}\sum_{j=0}^{m-1}e^{2\pi i j fP}\right|
=\left|\frac{\sin(m\pi fP)}{m\sin(\pi fP)}\right|.
$$

At integer $fP$ the limit is one. If $fP$ is an integer that is not
divisible by the chosen divisor $n$, the same oscillation averages to
zero over all $n$ shorter cycles within one long period. It reinforces
one subset of events while contributing much less on average to the
others. Missing observations change the sum. Even with gaps an exact
integer still gives full reinforcement at the long centers. Agreement
between early and late event depths alone cannot resolve this ambiguity.

## Learn frequencies on early background only

Use the selected long period $P$, epoch $e$, duration $D$ and fitted
divisor $n$. For every exposure at time $t$ find the nearest short
center $e+jP/n$. Exclude the **whole** interval
$|t-e-jP/n|<1.7D$ around every center, including the outer flanks used
by the [joint fit](../joint17/Methods.md). This covers every fitted
event row, even if an event was ultimately discarded for poor support.

Use only remaining rows through quarter 11. Require at least 500.
Subtract the median and clip at six scaled median absolute deviations.
Let $y$ be that vector, $N$ its length and $r$ the current residual,
initially $y$. Stop for zero energy. Try up to three frequencies.

1. Sum residuals into nearest half-cadence bins. Leave gaps at zero,
   pad to at least four times the grid length, and locate the largest
   squared Fourier amplitude $B$ from 0.1 to 12 cycles per day. Stop
   when $2B/N<0.025\|y\|^2$. This fast screen approximates the energy
   of a single sinusoid with orthogonal, equal-norm columns.
2. Refine within two bins of the winner, staying within the frequency
   band. Use the actual timestamps to maximize
   $|\sum_j r_j\exp(2\pi i f t_j)|^2$ locally by bounded scalar search.
   Jointly refit all selected sines and cosines including the candidate
   by least squares against $y$. Keep the candidate only if residual
   energy decreases by at least $0.04\|y\|^2$. Otherwise stop.
3. For every selected frequency at most 6 cycles per day add its
   double unless a selected frequency already lies within $1/90$
   cycles per day of it. This permits a nonsinusoidal waveform.
   Freeze this list before evaluating later quarters.

These are screening thresholds. The Fourier approximation ignores
the observation window and can miss peaks. The spacing, weights and
selected period preclude interpreting the thresholds as significance
levels.

## Predict inside every protected window

Once frequencies are fixed, let $X$ contain an intercept and a sine
and cosine for each frequency. Fit each quarter separately. Both early
and late amplitudes may vary. Within each quarter use only the
out-of-event rows $S$ and the same median centering and clipping,
now within that quarter. Let $u_S$ be this processed background.
For the event rows $E$ the predicted contribution is

$$
\widehat b_E=X_E X_S^+u_S.
$$

This is interpolation using surrounding data in the same quarter.
No late frequency choice or period refinement occurs. At a fixed
clock and fixed input normalization, changing the protected rows by
any amount leaves this prediction unchanged. The adjusted data retain
that perturbation exactly. The original period choice and quarter
normalization themselves used the flux, so this identity applies only
to this stage.

Leave a quarter untouched if it has fewer than 100 side observations
or $\sigma_{\min}(X_S)<0.1\sigma_{\max}(X_S)$. For $k$ frequencies
each row has norm $\sqrt{1+k}$. The constant column implies
$\sigma_{\max}\ge\sqrt{|S|}$. Thus a perturbation $\delta u_S$ to the
processed side data at fixed design changes any predicted point by at
most $10\sqrt{(1+k)/|S|}\,\|\delta u_S\|_2$. This bounds numerical
amplification. It cannot protect against an incorrect oscillation model.

Subtract the fitted curve at all rows of supported quarters. Refit the
joint diagnostic on these residuals in each time block, including its
noise and robust event weights. Keep the original clock, divisor and
early eclipse shape fixed. Do not search for another explanation
after seeing the adjusted late events.

## Decision and limits

Compare the adjusted short baseline and excess depth with their
respective recorded values. A component collapses when it retains at
most half in **both** time blocks. A nonpositive original denominator
gives an undefined ratio and cannot establish collapse. A hold
requires both a collapse of the same component across the two blocks
and failure of the original joint short-train or extra-depth criteria
after adjustment. Report signed retained fractions in early, late
order rounded to five significant digits after the decision.
No selected frequencies or an unavailable adjusted fit leaves the
original call alone. This is an abstention.

The guard can miss incoherent noise, imperfect clocks and real
eclipses on other stars. A genuine signal can be correlated with the
oscillation, especially if its wings extend beyond the protected
interval. Refitting changes weights, so the retained fractions measure
sensitivity to subtraction. They cannot identify the physical source.
The residual score does not propagate nuisance-model uncertainty and
carries no calibrated false-alarm probability.

## Development on the retired trial

The [five prior failures](../lattice/Failures.md) motivated this
check. We inspected their folded light curves and spectra, compared
single tones with added harmonics and compared masks of 1.2 and 1.7
durations. The complete event mask avoids fitting the local flanks.

On the retired expanded choices this check held the same three stars
on both pure and varying controls. On pure controls the shorter
baseline retained about 0.5% and 1.4% on row 49. The extra depth
retained 5.5% and 8.7% on row 59 and 9.3% and 14.1% on row 209.
Rows 99 and 364 survived. All 160 correct faint and 241 correct strong
calls survived. These observations informed the method and cannot
validate it.
