# When a known star is in the way

23 December 2026. Two checks on what a catalogue position can tell us. Neither changes the production search or establishes a discovery.

## Does the dimming come from the proposed host?

The local survey check covers Kepler objects of interest, threshold crossing events, TESS objects of interest, confirmed planets, the Kepler eclipsing-binary catalogue, ExoFOP community candidates and [TESS-EBs sectors 1–26](https://stdatu.stsci.edu/hlsp/tess-ebs). We search within 60 arcseconds of a Kepler target or 90 arcseconds of a TESS lead. We flag agreements within 0.2% of a period, integer multiple or reciprocal through eight. These are leads for review. A field match does not identify the source. The sky coverage, observing seasons and catalogue releases are limited.

An audit at 11:53 UTC found nearby entries for 13 of 125 Kepler reports and 6 of 1,670 TESS reports. Two Kepler reports had period matches. No TESS report met that rule. This counts retained reports, not every peak in the survey. The audit queries current releases against past reports without changing those reports. Old reports cannot stand in for current specialist checks.

* **KIC 9899216** has a published binary period of 10.9158489 days. Our 10.9164297-day signal is consistent with that clock. The fixed-time dip image favoured the target in 11 of 12 quarter and width combinations. A separate two-harmonic fit favoured it in only 6 of 12. These are sensitivity checks on four quarters, not twelve independent samples.
* **KIC 6431543** lies 5.98 arcseconds from the binary KIC 6431545. Its proposed period is 3.00131 times the binary's 0.3168339 days. In quarters 2–5 the catalogue-period variation localized to the neighbour at all three assumed image widths. At the proposed clock the neighbour's fitted dip changed sign between Q3 and Q4. [Source measurements](binaries.json) use a simple Gaussian image model and Gaia DR3 sources brighter than G = 20.5 in the sampled pixels.

For the latter case, [the follow-up](leakage.py) fits four harmonics of the published binary period in each pixel, allowing for slow drift. It masks prospective events and predicts even candidate cycles from odd cycles and vice versa. It subtracts the predicted periodic component with no fitted rescaling on the test events. The comparison measures the squared length of the event images after weighting by propagated noise and removing a flat sky. The residual fractions were 6.43%, 22.37%, 12.17% and 9.02% [over 345 events](leakage.json). This is strong evidence that the known binary explains most of the apparent signal. The candidate clock and the choice to investigate it came from the same data. The fractions are neither planet probabilities nor calibrated false-alarm rates.

## A third case where rejecting every neighbour would lose information

**KIC 8655357 stays on hold.** The station flagged it while this audit was running. Its Kepler pixel stamp is centred on KIC 8655354. The neighbour has a 6.71969089-day catalogue entry marked false positive (KOI 917.01), 5.85 arcseconds away. The fitted search period of 8.73562318 days is 1.300004 times that period. The integer-multiple check correctly recorded the neighbour without treating this as a direct period match. We noticed the ratio afterwards.

We [tested both possible short periods](shortclock.py) near 0.672 days using equal phase windows in each of 17 quarters. Only one of the 13 proposed primary phases shows a large median dip (about 6,000 parts per million). A single dip every 0.672 days does not explain the [phase pattern](shortclock.json). Conversely, if only one event every ten long cycles were shared with the neighbour, most of those ten groups should be quiet. All ten have positive median losses of 4,365–5,852 parts per million. The [local slope and dip fit](near13.py) finds 138 of 146 usable events with positive losses. These events share the same light curve and selection.

* The [pixel test](near13.json) favours the proposed target in three of four quarters and another source in Q4. The station measured offsets of 2.28, 3.12, 3.14 and 1.32 arcseconds in Q2–5. Three fail its two-arcsecond requirement.
* The [TESS measurements](cycles.json) have positive depths in all 27 target-fit windows across nine sectors. **All nine sectors contain unresolved neighbours.** The estimated target-component depth is 32,380 parts per million versus a median Kepler quarter depth of 5,564. Differences in extraction, dilution and observing band complicate this comparison. TESS supports repeating dimming in the field. It does not identify the star.
* The limited field comparisons above do not settle the nature of the event. SIMBAD was unavailable for this object. The station's multiple-search and independent prediction checks had not passed. A registered Kepler pixel fit allowing an off-target eclipse, followed by an independent later-date test, is the useful next step.

## Can an orbit prediction pick the right point?

The [protocol](Protocol.md) took the next 64 numbered objects after the previous 224. Of these, 43 had enough [Pan-STARRS F51 observations from the MPC](https://docs.minorplanetcenter.net/tutorials/notebooks/mpc_tutorial_api_observations/) on the required dates. The typical prediction was 242 days beyond the final training date. We froze both positions before requesting Gaia DR3 fields. We then froze both sets of decisions before counting correct links. One operator controlled both sides. See the [commitments](seals.sha256) and [per-object counts](results.json).

| Method | Correct | Incorrect | Abstained | Wrong when object removed |
|---|---:|---:|---:|---:|
| Constant velocity with parallax | 2 | 0 | 41 | 0 |
| Solar gravity with parallax | 40 | 0 | 3 | 1 |

Both failed to fit the same three objects. All 40 requested Gaia fields returned. Of those, 31 had at least one comparison point, 89 in total. On those 31 fields the methods recovered 1 and 31 objects respectively. These lists combine one published measurement with catalogue stars. We assume a correctly linked earlier arc and a known exposure time. We did not detect objects in raw images or include moving distractors, missing detections, image artifacts or realistic blending. In particular, very close stars may be unresolved in an exposure. These figures cannot estimate discovery yield.

**The apparent success in row 17 was fragile.** The forecast lay 1.876 arcseconds from the withheld direction and 1.880 arcseconds from a Gaia star. Our fixed two-arcsecond rule picked the star when the object was removed. The two positions were just 0.101 arcseconds apart. In a [post-score check](diagnosis.json), the next available F51 night was 43.88 days later. The published point moved 516.18 arcseconds. From the original training set, the forecast missed it by 0.298 arcseconds. This supports testing a second observation on fresh fields before trusting a single close match. It does not establish which source supplied the first measurement.

From the repository root, run `python research/link23/identify.py recount` to verify the aggregate counts without network access. With the original private input directories, run `identify.py score PRIOR FOLDER` and `diagnose.py PRIOR FOLDER` to replay the sealed decisions and the later diagnostic. The archived inputs and source lists are excluded from Git. The Kepler checks require the retained station reports and pixels.
