# Can we recover a transit in the right pixels?

A nearby eclipsing source can produce a convincing dip in a blended
aperture. This [experiment](challenge.py) asks for the phase of one
proposed train of events **on a specified star**. The detector gets the
period and full duration even on negative controls. It receives no
epoch, depth, injected class, contaminant period, true pixel response
or noiseless uncertainty map. A pass here cannot validate an all-period
search, establish a discovery or change the live survey.

## One independent field per decision

Generate 1,536 independent two-source fields from one new seed. Keep
the seeds of the [faint-signal experiment](faint.py) and this test
distinct. The simulator uses separate streams for the design, source
variability and imaging. Each [detector](detector.py) arm sees the same
observations of each field.

Draw the proposed period P log-uniformly over 1.4–7 days, duration
D uniformly over 0.073–0.13 times the cube root of P in days, and
hidden epoch uniformly over a cycle. With probabilities 1/2, 1/4 and
1/4 respectively, inject the dip on the target, inject it on its
neighbor alone, or inject no such dip. The two control classes test
different failures. Neighbor cases punish incorrect source assignment.
Null cases count coincidental triggers on noise or other variability.

The response to a shallow dip depends strongly on contrast. For a
fixed scene use the same absolute loss A in electrons per exposure
whichever star receives the dip. With target count F, mean background
B per pixel, N retained cadences and nominal strength S, set

    A = min(0.045 F, S √(F + 9(B + 30²)) / √(ND/P)).

This follows from adding independent count and read variances for
nine pixels and assuming ND/P in-transit measurements. It defines
the injected population only. Gaps, finite exposure, dilution, wing
losses, variable stars and correlated noise all change actual
detectability. Half of all fields draw S log-uniformly from 5–12
(faint), the rest from 12–45. Draw a trapezoidal transit with ingress
fraction 0.09–0.40 and average at three points across an exposure.

Give the neighbor independent additional variability. In 40% of
fields use a detached binary with primary and secondary eclipses, in
40% use a two-harmonic wave with slowly varying amplitude, and in
20% keep it steady. For a quarter of the variable cases set the
nuisance period within 2% of P/m for a random integer m from 1 to 6.
Otherwise draw it log-uniformly from 0.32–4 days. This deliberately
tests interference at nearly matching clocks. Superposed variability
on neighbor controls represents additive confusion at one position.
It need not be a physically self-consistent multiple system.

## Simulate images before measuring flux

Start with 27 days at 30-minute cadence. Drop a central gap of
0.7–1.9 days and 6% of other exposures independently. Center a 7×7
stamp within 0.4 pixel per axis of the target. Place the other source
at a random angle and a distance uniform from 0.5 to 2.7 pixels.
Draw F log-uniformly from 60,000 to two million electrons, the neighbor
ratio from 0.2 to 3 and B from 1,000 to 8,000. These are synthetic
stress cases, with no claim of a calibrated TESS population.

For a source with horizontal center x and Gaussian width σ, the
fraction landing in column j is

    Φ((j + 0.5 − x) / σ) − Φ((j − 0.5 − x) / σ).

Multiply by the corresponding row fraction. Mix a displaced, wider
component at 6–19% by mass into the core. Core widths vary by axis
from 0.62–0.83 pixels with up to 2% extra variation per source. The
wing is 1.35–1.90 times wider, with offsets up to 0.25 pixel per axis.
Leave lost edge flux outside the image. The catalog centers differ
from the image by Gaussian shifts with standard deviations 0.012
pixel in common and 0.006 per star on each axis.

Move the images with correlated pointing drift plus jitter. Supply
the measured offset with 0.001 pixel added uncertainty. Add target
red noise and a variable sky plane. Draw independent Poisson counts
conditional on that scene plus 30-electron Gaussian read noise. Supply
a pixel uncertainty computed from the *observed* count C as
√(max(C, 0) + 30²). The known count variance of the noiseless
scene would otherwise leak flux information.

## Predeclared comparison

Each arm reports either a phase in days from zero through P (upper
bound excluded), or abstains. Compare the fixed aperture, the aperture
after harmonic filtering and the spatial estimate with filtering and
source attribution. Both aperture arms sum pixel centers within 1.5 pixels
of the target and subtract an inverse-variance sky mean from pixels more
than 2.5 pixels from **both** catalog centers, scaled by the aperture
pixel count. Their uncertainty includes those off-source pixels. All
three estimators cancel a spatially uniform sky. The two filtered arms
share the same candidate nuisance frequency inferred from the neighbor
estimate, or from the aperture if the spatial fit is unavailable.

A correct report must be on a target injection,
with circular time error at most D/4. All other alerts count against
the arm. No top-k selection or post-test threshold adjustment is
allowed. Count the following against each baseline separately.

* Require at least 24 additional correct hosts and no loss of faint
  recoveries.
* Require no increase in wrong-phase reports on target injections,
  alerts on neighbor injections, or alerts on null fields, separately.
* Among discordant hosts count spatial-only successes W and
  baseline-only successes L. Require a one-sided paired probability
  Pr[Binomial(W + L, 1/2) ≥ W] ≤ 0.01. With no discordances use 1.

The independent unit is a host, never a cadence or an event. Under
independent identically drawn hosts and equal marginal success rates,
the two discordant probabilities are equal. Conditioning on W + L
gives the binomial calculation. Passing requires beating **both**
baselines, so a false claim of superiority to both would require
passing at least one true null at 0.01. The count safeguards concern
this draw and cannot establish population noninferiority. Also report
recoveries by nuisance type, the near-harmonic subset and catalog
separation below versus at least 1.2 pixels. Subsets can overlap.

## Custody and replay

1. Freeze both experiments before drawing observations. From the
   repository root run `python -BI research/separation/challenge.py prepare PRIVATE`
   with a new private folder. Commit the printed `pixels-seed` digest
   and the separate `faint-seed` digest to `seals.sha256` in this directory.
2. Run the same script with `predict PRIVATE --workers 5`. Commit
   `pixels-forecasts` and `faint-forecasts` before scoring either trial.
3. Run `score PRIVATE`. The scorer verifies the commitment and every
   opaque host ID before counting outcomes. Release the retired
   32-byte seed from `PRIVATE/seed` as hex in `retired-pixels.hex`.
4. Run `recount --workers 5` to regenerate the images and decisions
   without the private folder. Use one BLAS thread per worker. Exact
   hashes may depend on the numerical environment.

Only small decision records are retained. Each worker discards the
pixel cube after forecasting. Commitments detect file changes and
record order. The same operator controls simulation and evaluation.
