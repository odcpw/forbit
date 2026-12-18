# Final independent coverage check for the flagged system

Use the two positions from the [image study](spatial-lock.json).
No expansion to other candidates, phase searches or combining light
from different stars. This is follow-up of one historical system.
The original Kepler [forecasts and widths](windows-lock.json) stay
fixed for both main and secondary dips.

## Association and input freeze

* Look up Gaia DR4 positions near the two DR3 sources. Propagate
  DR3 proper motion to the new reference epoch. Require one match
  within one arcsecond per source. Use Gaia G field-of-view transits,
  once per transit ID. Try ESA epoch photometry, or the Sky Patrol
  time series for the exact matched Gaia identifier if needed.
  Use valid G measurements. Convert barycentric TCB Julian dates to
  TDB, or check the provided TDB conversion.
* Query ASAS-SN Sky Patrol V3. Require one catalogue object within
  one arcsecond of the source. Use the earlier survey's detected
  quality-zero rows with BJD TDB, once per camera and image number.
  The catalogue association cannot remove blending.
* Query the public ZTF light-curve service within five arcseconds.
  Keep unflagged detections within one arcsecond of the propagated
  position. Convert MJD UTC to barycentric TDB for Palomar as in
  the [earlier study](../independent17/audit.py). Count each
  exposure once. If multiple records match the same exposure,
  keep the nearest sky position. Do not select by brightness.

Record unavailable archives and failed associations separately.
Do not substitute a neighbour. Freeze archived response hashes,
timestamps, quality cuts and forecast membership before comparing
any brightness to the predictions.

## Sampling and interpretation

Count exposures, unique predicted cycles and cycles with multiple
samples, per instrument and position. Count a cycle seen by multiple
instruments just once for that position. Use half a width on either
side of each prediction. Show coverage for the untrimmed Kepler
fit, original search, any clock and all clocks. Include every fixed
omission, the clipped fit and the formal endpoints. Several samples
in the same dip do not give several independent events.

Where available, estimate scatter on data outside 1.6 widths of
**both** event types at **all** forecasts. Normalize to off-event
medians by ASAS-SN field, camera and band, ZTF object or Gaia G.
Require positive finite flux and an off-event reference. Report
exclusions. Compare expected full Kepler depth to robust scatter
using the earlier MAD convention. Report the naive independent-point
sensitivity and the same calculation with each occupied cycle counted
once. Both ignore dilution, bandpass and noise correlations.

Only compare measured recurrence if a position and event type have
at least two separate cycles covered at the fixed prediction.
Report all eligible instruments, with one median depth per cycle,
and retain the original-search timing as a sensitivity check.
Seal comparisons before inspection. A single sampled cycle cannot
demonstrate recurrence. No promotion, new veto or outreach.
Stop the follow-up here if the data do not support a repeat.
