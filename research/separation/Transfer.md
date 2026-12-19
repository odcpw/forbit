# What survives real pixel noise?

Freeze this test after the initial synthetic results. Use the original
[detector](detector.py) unchanged, including its thresholds and supplied
period and duration. Take the first 576 distinct sector 14 TESSCut
masters by digest from the station watch manifests, skipping centres
within four arcminutes of an earlier selection. Commit the roster hash
and a fresh seed hash before injecting. These fields were available to
previous studies. Only the new injections are blind.

Use the [original generator](Challenge.md) in draw order. Keep the
first 24 target, 12 neighbour and 12 null examples per cell of
strength (below 12 or higher), separation (below 1.2 pixels or wider)
and interference (binary, smooth or quiet). Pair in order with that
fixed roster. There are 288 targets, 144 neighbour controls and 144 nulls.

Use the central 7 × 7 pixels with good quality, finite values and
positive errors. Match the nearest half-hour bins relative to the
first good cadence. Keep only the overlap with the simulated time
grid. Require 600 or more measurements per scene, no substitutions.
Subtract each real pixel's median, scale its flux and error by a
nominal 1,800 seconds, add the residual to the simulated pixel and
combine errors in quadrature. This preserves real fluctuations and
gaps. It superposes two noise processes, does not align field stars
with synthetic stars, and leaves real variable sources in the residuals.
A control counts any trigger even if an unrelated real signal caused it.

Store forecasts before scoring. Use the same phase tolerance as before.
Require more correct targets than **each** comparator, with no decrease
in either strength group, either distance group or any interference
group. Allow no increase in wrong phases or in either control count.
Count differences are descriptive. Common spacecraft effects, the
fixed scene mix and one sector preclude a survey-wide significance claim.
No live decision can change from this stress test.

## Input failure before scoring

The first run stopped on invalid data. The metadata-only roster
contained an edge cutout with missing columns, a two-file ZIP and
69 stamps with only 717 good measurements. No forecast table was
produced. Its two commitments remain under the aborted tags. For a
new draw, require a single readable image series with valid central
pixels and at least 900 usable half-hour slots within 27 days **before**
selecting the roster or generating any injections. The same separation,
600-overlap requirement and outcome rules apply. No substitution after
the revised roster is sealed. Use a fresh seed.
