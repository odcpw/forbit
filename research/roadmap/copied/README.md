# 04 · A copied eclipse is predictable in the raw images

**The detector column predicted both eclipse depths in three other apertures on an omitted Kepler output. The same model failed on calibrated data.** Keep this as a diagnostic. The three historical flags remain unresolved as astrophysical signals. None appears as a recipient in the checked DR25 ephemeris match register, which lists five other recipients for this donor. Absence from one register says nothing about novelty.

Across 68 archive products, all four stamps shared 50,769 good exposures. Their barycentric timestamps differed by up to 3.76 seconds, while their spacecraft times agreed to the recorded precision. All 51 recipient-quarter positions were within one column of the donor and on the same side along the row axis. There is no reversed comparison here. A raw column imprint is consistent with ordinary readout smear. These data cannot separate directional charge transfer from other mechanisms.

## What transferred to the fourth orientation?

Fit the spatial models to the primary eclipse in the other three orientations. The omitted output spans Q4, Q8, Q12 and Q16. The donor was observed on that output too. Its own aperture sets the secondary timing, shape and depth ratio. Predictions use **no gain fit on the omitted recipients**.

| Model | Raw aperture error | Raw pixel error | Calibrated aperture error | Calibrated pixel error |
|---|---:|---:|---:|---:|
| Zero response | 1,465.28 | 133.93 | 39.65 | 8.19 |
| Uniform image | 582.16 | 136.12 | 38.65 | 8.15 |
| Donor column profile | 23.03 | 9.20 | 46.28 | 8.79 |
| Profile displaced −2 columns | 1,357.10 | 136.07 | 37.66 | 8.07 |
| Profile displaced +2 columns | 1,436.15 | 132.21 | 38.36 | 7.86 |

Mean absolute errors are in parts per million of the recipient's calibrated aperture flux over 24 measurements. The raw fitted column coefficients ranged from 76.04 to 77.64 ppm of donor flux per unit column weight. This is a different denominator from the depth errors. The simple flat and shifted controls are insufficient to benchmark an improvement over the mission calibration.

Each real event competes against five displaced phases. In the raw pixels the true phase ranked first for both eclipses in **all 51 recipient-quarters**, including the 12 omitted ones. The calibrated results below are much less consistent. The two right columns test sensitivity in shifted windows where both real eclipses were excluded.

| Omitted recipient | Primary first / 4 | Secondary first / 4 | Planted primary first / 20 | Planted secondary first / 20 |
|---|---:|---:|---:|---:|
| A | 3 | 2 | 18 | 12 |
| B | 1 | 1 | 20 | 20 |
| C | 1 | 0 | 20 | 20 |
| Total | 5 | 3 | 58 | 52 |

The planted primary is 100 ppm in the recipient aperture. Smaller genuine residuals could still escape detection. These repeated measures on one family are dependent. A successful injection in a quiet window gives no guarantee for a planet synchronized with the contaminating eclipse.

**Stop before experiment 07 source assignment.** In the earlier Q2/Q3 development triplets, hypothetical correction with a spatial filter changed at least one nearby 500 ppm transit by more than 10% in seven of nine usable Q2 triplets and five of seven Q3 triplets. Adding constraints for same-row neighbours still failed on displaced neighbours. Here the raw signal transfers, while the calibrated imprint does worse than a zero prediction. No subtraction, veto or source reassignment follows. A directional test would need independently mapped readout directions and comparable recipients on opposite sides. Any future correction would also need to preserve coincident neighbours on unrelated families.

## How the test works

The [design](design.md) uses one development family previously flagged for matching periods. The historical signal selection and approximate secondary phase were already known. The design and scoring code were fixed locally before computing recipient scores. This exercise has no independent blind status. Quarter changes add coverage of the same sources.

The archive path verifies the donor period and epoch against the original prediction manifest, the [DR25 pair register](https://github.com/JeffLCoughlin/EphemMatch/blob/9178ff30c5916d3459c63a222abf6f6f42cd713b/Results-Final.txt), the SHA-256 receipts and the FITS checksums for 68 [Kepler target pixel products](https://archive.stsci.edu/missions/kepler/target_pixel_files/). It reuses [the earlier stamp reader](../../clocklab/contamination/eclipses.py). Each exposure must be clean in all four stamps. The cadence number and spacecraft time link the stamps. Orbit phase always uses the donor's barycentric time. An apparent delay from using a recipient's time could shift the phase of a copy.

For each quarter, the donor alone supplies two templates. Fold the measured aperture flux near phases 0 and 0.65 in bins of 0.004 cycles. Interpolate the median losses and normalize each profile to unit peak. Use a separate local linear continuum per cycle within 0.10 cycles of each center and require both sides of the event. The primary donor difference image provides the nonnegative column weights by summing the measured losses within each column, clipping below zero and dividing by the donor's primary aperture loss.

Fit one signed scale to all downloaded recipient pixels in the 13 training quarters, separately per aperture, model and data product. Use only primary events for this fit. Transfer that scale unchanged to both events on the omitted output. The predicted pixel loss is the scale times the profile times the measured donor aperture loss for that event. The flat model gives all pixels unit weight. The column models give the same weight to all pixels in a column. Both raw and calibrated errors use the recipient's median **calibrated** aperture flux as denominator. Pixel errors average absolute errors within each stamp first, then weight each recipient-quarter and eclipse equally.

For the sensitivity check, move each template separately into each control window on the calibrated pixels. Scale the primary to 100 ppm of recipient aperture light and the secondary by its measured donor depth ratio. Recompute all five control-window scores for each injection. Check the known increment after extraction. The rank also depends on pre-existing variability and noise. A hit means positive depth strictly exceeding all alternative windows. The displaced windows avoid both real eclipses but overlap each other. The scores have no false-alarm interpretation.

## 07 · Can the detector also preserve a neighbour?

A separate [paired recount](preservation.py) uses two previously scored
quarters on 12 development families, each with recipients on **opposite**
sides. These are different families from the one-sided case above. For each
method nine families had spatial estimates in Q2, seven in Q3, and seven
in both. A method must rank both planted 100 ppm directions first with
the correct sign in each quarter. Check the same family for recovery of
a 500 ppm neighbouring transit within 10% of its added depth at all eight
tested positions and phases in each quarter. This is a retrospective
intersection of two requirements, with no credit for missing measurements.

| Method | Both directions in both quarters | Preserved all neighbours in both | Same family passed both |
|---|---:|---:|---:|
| Spatial | 1/7 | 1/7 | 0/7 |
| Spatial with extra neighbour constraints | 1/7 | 2/7 | 0/7 |

The earlier spatial estimate distorted a neighbour by over 10% in 7/9 Q2
and 5/7 Q3 cases. Adding constraints changed those counts to 5/9 and 5/7.
Neither method met both requirements on a single family. This ends the
case for subtraction with either estimator. The detector response and
neighbour positions are simulated interventions on real pixels, with
100 ppm specified relative to donor flux for the column response.

Run `python -BI preservation.py` for the [public recount](preservation.json).
Each row holds both quarters, each with two [rank, signed slope] pairs
and eight retained fractions, or null for an unavailable quarter. Passing
the original private detector directory to the script checks both input
digests, joins by donor and regenerates these rows.

## Replay

The anonymous [measurements](result.json) retain the predictions, measured depths and control depths of the omitted orientation. Arrays of two values list primary then secondary. The gain array follows the order zero, flat, column, minus two and plus two. The private replay packet contains the retained pixel sequences and relative positions, without catalogue identifiers or FITS headers. Keep it private because light curves can be identifiable. From this directory, use the original archive and a new packet directory, or the second command alone with an existing packet.

```sh
python -BI copied.py "$PACKET" --from-archive "$ARCHIVE"
python -BI copied.py "$PACKET"
```

The full replay needs the original four private identifiers, catalogue epoch and period and the 68 file digests in `manifest.json`, the pinned `dr25.Results-Final.txt` and the compressed MAST products. The packet replay redoes the template fit, injection, image measurements, forecasts and scores. Both routes compare receipts and results. Neither route creates another observation.
