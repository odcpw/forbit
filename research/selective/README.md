# When can TESS help rank a Kepler signal?

**18 December 2026. Keep the survey unchanged.** We tested a narrow
question. Given a Kepler period, can a later observation tell us which
stars deserve a limited number of review slots? The [earlier experiment](../joint/)
often gave up a good choice when the second telescope had little chance
of seeing the event. This time we kept the Kepler clock and allowed TESS
to change its priority only when the observations could test the prediction.

## The blind simulation

We [specified the test](Trial.md) and [froze the method](Method.md) before
generating 4,096 new synthetic systems. Each method could send one star
from each group of four to review. A success required selecting a genuine
injected target and the right period. The two methods received the same
period proposals.

| Result | Kepler alone | Selective follow-up |
|---|---:|---:|
| Correct selections out of 1,024 slots | 495 | 498 |
| False reviews, including wrong periods | 364 | 362 |
| Unused slots | 165 | 164 |
| Correct nominations before the slot limit | 802 | 803 |
| Of those, faint | 35 | 35 |
| Of those, weak later observation | 538 | 538 |

The two subgroups overlap. All seven safeguards passed, but **both
primary requirements failed**. Four slots went from wrong or empty to
correct and one changed in the other direction. The [paired test](simulation.json)
gave a one-sided probability of 0.1875 under equal performance. The
thresholds were at least 32 net gains and a probability at most 0.025.
This draw is retired. The [five gains on the earlier draw](development.json)
were development results and cannot be pooled with these three.

The [diagnostic after scoring](diagnostic.json) points to a limitation.
A correct Kepler nomination was available in 608 groups. In 110 of those,
both methods spent the slot elsewhere or left it empty. The second
instrument changed only 12 selections. A useful next test would ask,
**before downloading**, which upcoming observations distinguish the two
most plausible explanations for a signal. That would require a new
comparison at the same review and transfer budgets.

## Real observations

On [942 previously studied positions](historical.json) the first screen
nominated 741. The later data raised priority on 117 and lowered it on
seven. Another 581 had low sensitivity, 18 missed the windows, 14 were
inconclusive and four showed signs of a competing explanation. We have
no independent truth labels for these stars. Repeated dimming alone
does not identify the source or establish a planet.

### Two ways to use public full-frame observations

We used [TESSCut](https://heasarc.gsfc.nasa.gov/docs/tess/data-products.html)
and [MIT QLP](https://archive.stsci.edu/hlsp/qlp) on different historical
Kepler positions. Both derive from TESS images. A second reduction of
the same exposures would count only once.

* **Small image cutouts.** We committed the roster before requesting
  two 9 × 9 pixel fields for each of 24 positions. Each had a retained
  Kepler curve but no measured watch photometry. The visits came from
  sectors 14 or 15 and 40 or 41. Of 48 cutouts, six had an unresolved
  neighbour and seven had no usable target fit. The remaining 35 yielded
  85,620 measurements on 19 stars, including 16 with both visits. Of 14
  Kepler nominations, 11 had insufficient sensitivity and three missed
  the predicted windows. None changed priority.
* **Published light curves.** The [sector 14 index](Frames.md) listed
  1,266,322 sources. We found 180 eligible matches without retained Kepler
  files. We excluded another 127 overlaps with the historical comparison.
  The first 16 eligible targets in a fixed hash order yielded 18,052
  quality-filtered measurements. We requested only the original Kepler
  FITS prefixes needed to reproduce their earlier measurements. All
  16 matched the original hashes. Of 13 Kepler nominations, 12 had
  low sensitivity and one missed the predicted windows.

Across both [pilots](pilot.json), 35 stars gained paired measurements,
but **none of the 27 Kepler nominations changed priority**. Another
eight stars had no initial nomination and none was recovered. The
103,672 new TESS measurements cost 80.34 MiB in the three pilot
databases, including the recovered Kepler measurements and unusable
cutouts. These samples were selected for missing coverage and are a
poor basis for predicting the value of follow-up across the survey.

The [proximity audit](neighbours.py) checked all 982 KICs, including
unusable visits. All identifiers were distinct. Four pilot-to-historical
pairs shared a sector within six arcminutes. Inside the original 942,
four same-sector pairs were within 21 arcseconds. Static positions and
shared-sector tests cannot establish independent pixels or rule out
blends. These are separate development samples. Do not interpret the
counts as a blind sky test or combine them to estimate a discovery rate.

A separate [geometry audit](Eligibility.md) found multiple potential
full-frame visits for 260 apparently unused positions. Only six were
close to two-minute targets. One position failed the next exposure check
while the broad survey continued. We rejected the roster without opening
its light curves. A fresh reservation and a successful new synthetic
comparison are prerequisites for a real blind trial.

## Reproduce the comparison

From the repository root in the project Python environment, run the
following offline. The seed is now public. The [recount](recount.py)
regenerates both forecasts, checks the [committed hashes](seals.sha256)
and recomputes the verdict before printing the diagnostic. The station
and a second machine produced identical forecast bytes for this one draw.
The same operator controlled both. These commitments document the order
of the work without establishing independent custody.

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -BI research/selective/recount.py --workers 4
```

The measurements, target lists and per-star outcomes stay on the station.
See the [operator steps](Frames.md) for the pilot. Only aggregate results
and integrity hashes are public. No production worker uses this ranking.
