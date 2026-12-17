# 05 and 17 · Paired test of a weak extra eclipse

**Status at freeze.** The [enrollment](Enrollment.md) was public before
retrieval. Only acquisition counts and availability are monitored. The
analysis, intervention recipe and thresholds are locked before building
the new signals. The earlier 128 stars and separate simulations were
used to develop the method. Keep the public result even on failure.

## What would convince us?

For one star, compare a short train with the same train plus an extra
loss of light at every nth eclipse. The old [one-sided excess
decision](../harmonic/Protocol.md) and the new [joint fit](Methods.md)
receive the same proposed long period P, nominal epoch and imperfect
duration. Neither receives n. Work on the early quarters through 11
first. Keep the selected divisor and shape fixed on later quarters.
The extra model may fit new amplitudes in the second time window.

A **paired recovery** requires the correct divisor and positive evidence
for the shorter clock on both versions, an extra-depth call with the
10% addition, and no such call on the pure train. The old method's
short evidence is its simple warning. Its `extra` outcome means excess.
The new method uses the short and extra criteria in Methods. Both allow
a no-extra decision to remain inconclusive about physical origin.
A missing measurement on either version counts as a miss. A wrong n
cannot earn a recovery even if the extra call is right. A false alarm
on a pure train counts regardless of n or support on its partner.

The unit is **one distinct background star**. Freeze 384 stars and
require *all* five conditions for conditional feasibility.

| Quantity | Requirement |
|---|---|
| Joint method returns a measurement on both pure and faint, including weak measurements | At least 288 stars |
| Paired recoveries with the joint method, all enrolled in denominator | At least 93 |
| False extra-depth calls on pure trains | At most 7 across the entire enrollment |
| New-only wins W versus old-only wins L | One-sided exact sign tail on discordant pairs ≤ 0.025 |
| Paired gain with heterogeneous success rates | 1.5^W × 0.5^L ≥ 40 |

This is a feasibility decision about flux contrast conditional on being
given the candidate clock. The full search below is essential to
interpret it. Its outcomes are descriptive. Even a pass cannot authorize
promotion. An independent test of search-level yield and review burden
on real physically labelled cases would still be needed.

## Scene construction

Use the first complete stitched light curve in each acquired product,
requiring the recorded catalog identity, FITS checksums, ≥10,000 usable
samples and ≥3,000 in each time window, as in the earlier experiment.
Exclude invalid or unordered measurements as specified in the code.
Leave all failed slots in the tally. No replacements or adjustments
after opening the keys.

Each successive eight keyed hosts span n in 2–4, 5–15, 16–32, 33–64
and two timing regimes. Draw n uniformly within its band. Draw P
uniformly in 61–100 days, epoch over one cycle, short duration d
in 0.085–0.14 days, and nominal short depth log uniformly from
2,000 to 16,000 ppm. The supplied width differs by a uniform factor
0.9–1.1. The extra eclipse has independent geometry and lasts
0.75–1.25 times the short duration.

Model two additive sources of light. For each, move an opaque disk at
constant projected speed over a quadratic limb-darkened star during a
crossing. Relative radii are 0.215–0.30 for the short train and
0.17–0.225 for the longer one. Impact parameters range from 0 to 0.65.
The linear and quadratic coefficients are uniform on [0.20,0.50] and
[0.05,0.25]. Scale each profile by a flux fraction to obtain its
designated central depth. Check that even two full-depth sources fit
inside the available flux. A dilute eclipse can have a small observed
depth without a small occultor.

At separation z, a ring at radius r is covered over the angular fraction

    arccos(clip((r² + z² − k²) / (2 r z), −1, 1)) / π

for relative radius k, with complete central rings integrated separately.
Integrate intensity times covered area and divide by total intensity.
Use 32-point quadrature on partial rings, 1,025 profile positions and
eleven subexposure samples over 0.0204336 days. See [Mandel and
Agol](https://arxiv.org/abs/astro-ph/0210099) and [Kipping](https://arxiv.org/abs/1004.3741).
The fitted trapezoids are deliberately different. Overlapping losses
from separate light sources add. Two disks covering the same patch of
one star require [different geometry](https://arxiv.org/abs/2207.06024).

Half the hosts have linear clocks. The other half have independent
sinusoidal timing deviations of amplitude up to 8% and 15% of the
short duration, on 200–900 day cycles. Add a static extra-epoch offset
up to ±8% of that duration in this regime. These are controlled
timing perturbations, without an assumed dynamical system.

| Version | Signal |
|---|---|
| untouched | Original data |
| pure | Short train only |
| faint | Same short train plus 10% of its depth at long times |
| strong | Same with 50% |
| variable | Short train with 8% sinusoidal depth modulation over 200–900 days |
| long | Full-depth long train only |
| offset | Full long train plus full short train displaced by 0.31 short cycles |

On each quality-zero, unmasked exposure apply the same fractional
attenuation to the PSF and aperture readings, preserving their gaps.
This scales the realized noise too. Leave the error column unchanged. These synthetic losses enter after the archive's
flattening. They do not simulate pixel extraction, different dilution
between apertures, or complete [mission pipeline recovery](https://arxiv.org/abs/1303.0255).
The pure controls can contain real variability. A false alarm here means
a call without an injected addition. It does not establish a false
astrophysical signal in a real star.

## 17 · What the long-period search actually supplies

Replay all seven versions independently, including the unchanged data.
Use the station's ordinary observed-series preparation and locked
60–300 day CUDA search with Astropy refinement. The proposed clock
supplied to the conditional test cannot enter this search. Require the
station's 800-point minimum per window and 180/60 day minimum spans
after clipping. Use the existing winning-period rule, six candidate
peaks, early fit, later verification and extended flags. The frozen
station uses grid `cubic-frequency-v3-fixed` and the version of
[transit.py deployed on the host](https://github.com/odcpw/forbit/blob/07846c9bc47eb364e37188b357e4d70cd9d3dd93/engine/transit.py).
The archive commitment includes its digest and the accelerator and
FrankenNumPy digests. The station lock serializes CUDA operations.

Count whether any peak or the refined winner is within 0.02% of P.
Check whether the refined clock also predicts the first and last
nominal long times in the search span to within half the actual short
duration. Use the nearest predicted eclipse in each case. Count other
winning integer multiples of the short period using the same relative
tolerance. These marginal counts need not be nested. Report flags
(including overlaps), total tested grid periods and accepted winners
with no extended flags before catalogue cuts. Thresholds on unmodified
data measure potential workload, including real variables.

Fit each method to the learned clock on the *same* positive finite PSF
samples and quarter normalization used in the supplied-clock test.
Count paired recoveries again, requiring matched clocks on both arms,
first with the winning clock and then additionally requiring both
winners to pass the extended flags. This strict last criterion asks
whether both versions would be available for comparison. Also count
the individual faint arm's correct extra calls after selection. The
audit stops before catalogue, source localization and human review.
It cannot estimate a survey-wide false-alarm probability or reward
recovery at a different physical period.

## Uncertainty and feasibility

Condition on the chosen backgrounds. Assume independent scene draws
between hosts, with no sharing between scored tracks. The two versions
of a star deliberately share noise. Let X be 1 for joint-only paired
success, −1 for prior-only success and 0 otherwise. Even when the eight
strata have different probabilities, under the null of nonpositive mean
gain the fixed product has expectation

    E[∏(1 + Xᵢ/2)] = ∏(1 + E[Xᵢ]/2)
                   ≤ (1 + mean(E[Xᵢ])/2)^384 ≤ 1.

The first step uses independence and the second is the arithmetic and
geometric mean inequality. Markov's inequality gives the threshold 40
at level 0.025. Inverting the same bound gives a one-sided lower limit
for the mean gain of 2 × (exp((log product − log 40)/384) − 1), bounded
below by −1. The sign test assumes fair independent discordant signs.
It is a conventional cross-check, not a second independent discovery.
Do not adapt the stake or the sample size to outcomes.

For binomial reference risks, the recovery boundary has upper tail
0.02451 at 20% success. The safety boundary has lower tail 0.02273
at 5% harm in 288 pairs. Count any harm in partially supported pairs
against that limit too. For independent but heterogeneous Bernoulli
trials, the [Poisson binomial tail comparison, theorem 2.1](https://arxiv.org/pdf/1908.10024#page=2)
bounds these remote tails at the corresponding mean. For safety this
requires conditioning on the supported set, independent host draws
after conditioning, and a null of at least 5% average risk in that set.
No bound is implied for unsupported hosts. Spatial separation alone
cannot make astronomical populations independent.

[Power calculation](power.py) uses one illustrative categorical law.
The probabilities for unsupported, joint-only recovery, prior-only
recovery, recovery by both, false alarm on pure and other supported
outcomes are 0.20, 0.225, 0.075, 0.075, 0.01 and 0.415. These disjoint
categories assume all pure alarms occur among supported hosts without
a prior-only success for this planning calculation. With M supported,
D discordant and T tied successes, use the conditional draws

    M ~ Bin(384, 0.8)               D | M ~ Bin(M, 0.375)
    W | D ~ Bin(D, 0.75)            T | M,D ~ Bin(M−D, 0.15)
    H | M,D,T ~ Bin(M−D−T, 0.02).

Sum over counts satisfying all five requirements including W + T ≥ 93.
Joint power is 95.61% under that model, with a marginal union bound of
93.02%. This is a design calculation, not a promise about the sample.

## Blinding and release

Only opaque task names, input hashes, the prespecified nominal clock
and observation arrays reach scoring. Sort by keyed random token.
Each worker reads only its assigned input for that call. Matching
time grids could link versions if inspected together. This is procedural
blinding, with the operator retaining the answer key on a separate host.
Publish the hash of the complete prediction file and packet receipt
before joining labels. A technical failure may be retried using identical
inputs and code. A changed scientific recipe ends this comparison.

Publish paired results by band and timing regime. For each arm publish
support, shorter-period evidence, warning counts and conditional and
search-level recovery. Retain the full private forecast and an anonymous
per-background public recount. No remaining candidate is automatically
discarded.
