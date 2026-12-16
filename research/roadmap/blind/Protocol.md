# 05 and 17 · Can we identify risky orbit choices before seeing the reference?

The question is whether a geometric ambiguity score reduces disagreements
with external spectroscopy at a fixed follow-up budget. Both rankings get
the same fitted period, observations and competitors. Validate the complete
experimental search separately on paired injected and untouched curves.
Neither experiment changes a live decision or estimates the probability
that an object is a planet.

## Lock before TESS retrieval

1. Select [spectroscopic references](References.md) before consulting TESS.
   Commit the label digest and keep the numerical references outside the
   prediction environment. Use a second secret seed to create opaque tasks
   and injection draws. The selection operator knows catalogue metadata.
2. Join by position to the [MIT two-minute target lists](https://tess.mit.edu/public/target_lists/2m/)
   for sectors 1–96, requiring a corresponding SPOC product in the MAST
   download manifest. Use a 3 arcsec match to the J2016 coordinates. Reject
   another roster star or listed two-minute target within 90 arcsec. This
   cannot rule out aperture blends or epoch-dependent mismatches.
3. Exclude prior TICs and positions within 0.1 degrees of the earlier study
   mask and 0.4 degrees of earlier imaging fields. The private mask combines
   the round-eleven timing sky and field records, prior reserve IDs and
   available local TESS study filenames. This checks prior research use.
   It cannot establish that a public star was never screened elsewhere.
4. Traverse sectors in order. Hash order within each sector, up to six
   spectroscopy targets and two unrelated control backgrounds farther than
   0.1 degrees from any reference. One sector per TIC. Keep selected targets
   at least 0.1 degrees apart. Enrol 260 reference stars and 192 backgrounds.
   Preserve failed retrievals, inadequate sampling and failed fits. No replacements.

## Hide the intervention

Use positive, finite, quality-zero PDCSAP measurements. On each background
prepare three tasks at native cadence, unchanged, primary alone and both
eclipses. Only the last has a simulated secondary. Draw a log-uniform period
0.8–9.5 days and depth 400–16,000 ppm. Use a random epoch, trapezoid with
variable ingress and duration, secondary ratio 0.15, 0.4, 0.8 or 1 and phase
0.42, 0.5 or 0.57. See [the generator](prepare.py) for exact weights.
Real variability and any real eclipses stay in the data. These artificial
profiles test signal recovery. They do not represent binary prevalence.

Send only opaque, unordered time/flux arrays and digests to the scorer.
No identifier, sky position, injection parameters or reference period enters
the fitter. Tasks are processed separately. Commit the predictions digest
before joining any results to the key. The operator controls both sides.
This is a prospective local lock on archival measurements.

## Conventional competitor

Bin every 10 minutes with at least four valid exposures. Hold out one entire
day per three, rotating its position. Use the other days to estimate the
baseline, noise and all templates. This is blocked interpolation within
one visit. It does not predict a future visit. Fit an independent affine
background per day, both for the data and each template. Estimate the noise
scale from the median absolute deviation of adjacent training differences.

[Search](clocks.py) 10,001 log-spaced periods from 0.2 to 10 days with
Astropy box least squares. Take four separated peaks and locally refine
their multiples through eight and divisors through five in 0.4–10 days.
Profile positive primary depth and optionally a separate positive secondary
at seven phases from 0.35 to 0.65. Pay log(n) + 2 log(7) in noise-normalized
squared loss for the extra depth and phase search. Choose the training
winner before inspecting held days. The bank is finite. Duration, shape,
frequency and phase mismatch remain possible.

For every forecast compute held improvement G over a flat light curve in
noise-normalized squared residuals. All models see every measured bin.
A predicted dip on a flat, observed interval costs its squared projected
amplitude. An unobserved interval contributes nothing. Let M be winning
G minus the largest G of flat and all fitted rivals at least 1% away
in period. Compare M with min(M, d²), where [d](Theory.md) is the nearest
held forecast distance with one arbitrarily damaged day per explanation.
Keep each rival's learned shape and allow free nonnegative scaling. This
rank cap uses the squared separation as a ceiling on evidence. It carries
no probability interpretation. Report clean distances as well.

## One primary comparison

After sealing, match within 1% of the external period. The primary group
excludes Gaia CU7 eclipse matches and periods under two days. Report CU7
first, then remaining short periods as separate checks. Divide primary
hosts by consecutive four-sector groups and by reference period below
or at least five days. These labels are for equalizing difficulty in the
evaluation only. Within each occupied cell compare the top quarter of
measured hosts rounded up, even where support is poor. Break ties on M,
then enrolment order. Round public scores to six decimal places. Missing
cases remain in the coverage denominator and cannot earn a match.

Require fewer disagreements at that same budget, a positive net change
after dropping any one sector group, no worsening in either period band
and one-sided sign probability ≤0.025 across non-tied group changes. The
sign calculation assumes independent groups with equally likely signs
under the null. Repeated fields may violate this assumption. Require the
direction to hold on both injection classes at the same budget before
further consideration. A weak, tied or inconclusive result ends this test.
Even a pass needs independent field replication and manual review.

## 17 · Follow the whole decision path

Count availability of a correct rival in the fitted bank, winning matches,
half and double periods, strong forecasts (M ≥ 25) and errors among them
before and after requiring d ≥ 5. These thresholds are descriptive. Count
a secondary warning when G ≥ 25 and removing the secondary, with the
primary depth refit on training days, costs ≥ 25 on held days. Record all
eight paired warning patterns in order of unchanged, single and double,
plus incomplete triplets. Repeat the entire search independently on each
arm, so the selected period or phase can change. No inference about
a particular eclipse follows from a warning alone.

These are concentrated short-period tests. They do not calibrate the live
station, the earlier 60–200 day route, source identification, or the
preceding selection of stars by other surveys.
