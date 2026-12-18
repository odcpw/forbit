# Can a TESS pixel distinguish the two positions?

This is an instrument check for [the one follow-up](README.md).
The archived TESS cutouts were acquired before this exercise.
No TESS brightness has been measured for this study at design time.
The [clock set](windows-lock.json) and all [nine opportunities](windows.json)
stay fixed. No new target will enter this comparison.

## Predict first

Match each Kepler header to one Gaia DR3 position and one TIC v8.2
position within one arcsecond. Require agreement of the linked IDs
for these two matches. Count additional neighbours separately.
Propagate Gaia proper motions to each sector midpoint. Use TIC
magnitudes and the [nominal flux scale](https://heasarc.gsfc.nasa.gov/docs/tess/faq.html)
to convert a depth to electrons per second.

Use the [SPOC models for sectors 4 and later](https://archive.stsci.edu/missions/tess/models/prf_fitsfiles/start_s0004/00README.txt)
for both positions. Interpolate the four grids bracketing the source
in physical detector coordinates and sample the supersampled response
at the subpixel offset. Keep the actual 9 by 9 footprint.
For each exposure fit the two response images jointly, with a sky
plane and first derivatives of the bright image along each detector
axis to absorb small pointing shifts. Use equal pixel weights.
Report the loss in precision from making this joint fit, relative to
an isolated source with the same sky plane and equal white noise.
Check both directions of confusion by injecting the same lost light
at the other location. Include a fixed misregistration stress of
0.1 pixel in each of the four axial directions. Do not recenter
or select the best image after measuring a dip.

Fix the signal scales to the later Kepler point-source depths in
[the phase study](apertures.json) for main and fitted secondary.
For each visit compare three possibilities.

* The faint star dims by the corresponding fraction.
* The bright star loses the same number of electrons per second.
* The bright star dims by the same fraction, a much larger event.

The first two ask whether the **location** of a given loss of light
can be resolved. The third is a large-signal check. These are
conditional scenarios. Different bandpasses, neighbouring stars and
imperfect catalogue photometry limit their physical interpretation.

## Measure the noise away from the predicted events

Publish the source and input commitments, predicted times and
spatial model digests before measuring brightness. Hold out all
samples within 1.6 durations of either event at every forecast,
including the original search and formal endpoints. Use all such
events bracketing the sector, even across a boundary. Reject any
control window overlapping a held interval. Repeat the previous
[local-line fit](../independent17/audit.py) on a grid of 300 trial
centres per visit using the same cadence and coverage criteria.
Discard a cadence if any fitted pixel is nonfinite.
If 50 or fewer controls survive, label sensitivity unavailable.

For each position use the 97.5th percentile of its shifted depths as
a comparison level. At each trial inject the model through the fixed
spatial and temporal fits. Use the actual exposure times. Include
both on-time injections and the shift from the original search.
Report recovery at the injected location and cross-response at
the other location. Record how often **only** the injected location
exceeds its own comparison level. Also count disjoint usable control
intervals. Sliding windows overlap, and their percentages are
descriptive. They cannot establish independent trials or error rates.

## Reveal once

Commit the control results before measuring the withheld windows.
Measure at the untrimmed Kepler fit, with a separate sensitivity
column at the original search clock. Retain missing results.
Seal the paired measurements before comparing with the controls.
Report every event with both positions and both clocks, without
choosing favourable sectors or combining the clocks into a detection.
No decision threshold for the survey, follow-up request or candidate
promotion is being tested. A null with poor recovery leaves the
faint eclipse unresolved.
