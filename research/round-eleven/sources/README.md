# What repeated in the ten TESS apertures?

**All ten stay below specialist review.** Four show a consistent displacement toward catalogue variables. Four others repeat much faster stellar variations. One looks more like a mixture of waves than a stable series of dips. The last, S05, has a prior NASA pipeline event and a second dip half a cycle later. A faint neighbour and the target are too close to separate reliably with our measurements.

[Pixel measurements](locations.json) · [Catalogue audit](evidence.json) · [Fourth visits](fourth.json) · [Secondary test](secondary.json)

## A recurring dip can be real and still have the wrong source

We took every unmatched signal from the [previous 23-target check](../../round-ten/trial/Later.md) and the one comparison that matched a known planet. No artificial dip was present in the flux used here. Each position below is the median separation between the change in light and the estimated target position across three TESS sectors. The last column describes the investigation after selection. The sources are coded to keep the roster private.

| Case | Offset | Best prediction on visit four | Interpretation |
|---|---:|---|---|
| S01 | 2.62″ | Wave, 7 cycles | The shorter period agrees with a published 3.965-hour rapid rotator. One sector has an unstable split-image fit. |
| S02 | 1.83″ | Wave, 7 cycles | The proposed period spans 7.001 cycles of a catalogued variation on the target. SIMBAD also flags pulsation. |
| S03 | 45.73″ | Constant | A catalogued OGLE eclipsing binary lies 45.8″ away. The signal period is 0.50016 times its period. The TESS pipeline independently measured a 44.93″ offset in the same data. |
| S04 | 1.67″ | Wave, 5 cycles | Two known stellar variability periods. The wave predicts better on the later visit, but the physical source of the exact pattern remains open. |
| S05 | 4.07″ | Single dip | A previously recorded pipeline event. A second dip repeats on eight later visits. See below. |
| S06 | 1.15″ | Wave, 10 cycles | The proposed period is 9.9997 times a published variability period. |
| S07 | 29.80″ | Wave, 1 cycle | In a crowded field an OGLE binary at 25.35″ has almost twice the proposed period. The pipeline measured a 26.66″ offset. |
| S08 | 2.16″ | Wave, 8 cycles | The proposed period spans 7.999 cycles of published variability. There are two comparably bright Gaia sources within 2″ of one another. |
| S09 | 39.31″ | Wave, 4 cycles | An ASAS-SN variable at about 40″ has a period 1/3.998 as long. The pipeline measured a 40.49″ offset. |
| S10 | 12.78″ | Wave, 4 cycles | A Gaia eclipsing binary at 13.4″ has a period 1/4 as long. The pipeline measured a 13.51″ offset. |
| K | 1.60″ | Alternating dips | Known-planet comparison. The two dip models score almost identically and both comfortably beat the wave. |

The wave column gives cycles per original proposed period. On S03 the wave did less badly than the dip, but both increased the prediction error over a constant. For S07 the useful distinguishing information comes from the offset and binary period, not the winning waveform by itself. Catalogue periods, offsets and model scores all share selection effects. None of these rows establishes a unique physical source.

## S05 has two dimmings

The original single-dip model beat the wave on a fourth sector, with positive depth in all 16 bracketed windows. A [MAST data validation report](https://archive.stsci.edu/tess/bulk_downloads.html) for sectors 1–65 already contained this target's period to within 0.011% and its epoch to within five minutes at the comparison time. The [ExoMiner++ catalogue](https://zenodo.org/records/15466293) lists the same first event with a score of 0.003. This is a model output on related data, not a planet probability.

The report also suggested another event halfway around the cycle. We [committed a test](https://github.com/odcpw/forbit/commit/0006c02414086d38f49e72afa8a439a776f4b3ec) using the archived primary fit without changing the period or shifting the windows. Sectors 87–96 included eight new two-minute visits. The second dip was deeper than **both** quarter-phase controls in all eight. Its median contrast after subtracting the mean of the controls within each visit was **579 parts per million**. The median primary depth was 2,476 parts per million. The eight sectors observe the same system. [Measurement rules](Secondary.md).

![Eight visits show a deeper primary dip and a shallower dip half a cycle later](profile.svg)

The [figure](profile.py) folds each visit into six-minute bins for display. The thick trace takes the median across visits in each bin. The reported depths use medians within individual event windows and need not equal the minima in this plot.

A second dip makes an eclipsing binary a plausible explanation. A Gaia neighbour lies 3.49″ from the target at the observation epoch. Alternating sets of events gave positions 4–10″ apart, and NASA's fitted offset is 0.74″ with a 2.51″ uncertainty. We cannot choose between the stars. Resolving both during eclipse would be more informative than repeatedly fitting the same TESS aperture. No contact or discovery submission was made.

## Evidence and limits

- **Pixels.** [Collection](collect.py) rechecks the previous predictions and controls. [Imaging](images.py) uses 33 original two-minute [TESS target pixel files](https://archive.stsci.edu/tess/bulk_downloads.html). For each event we compare a central median with the mean of the two local side medians. We subtract the spatial median, take a median across events and fit a positive circular Gaussian plus a tilted background. We also fit the reference light and split events by parity. This is a diagnostic estimator. [TESS pixel response varies across the detector](https://heasarc.gsfc.nasa.gov/docs/tess/telescope_information.html). Ten arcseconds is a descriptive separation, with no calibrated significance threshold.
- **Astrometry.** The nearest Gaia source after propagation from 2016 to J2000 must be within 3″ of the target coordinates. We propagate its position to the sector midpoint with linear proper motion and compare in a tangent plane. Missing proper motions are set to zero. Crowding, parallax, colour and unmodelled pixel response can bias positions. We did not identify a source by picking the nearest faint star to a fitted peak.
- **Past coverage.** [VizieR and SIMBAD queries](cones.py) used 126″ cones and a 10″ SIMBAD bibliographic radius. The ten targets returned 5,861 Gaia DR3 rows and 160 title links, which can include the same paper more than once. We checked [Fetherolf et al.](https://cdsarc.cds.unistra.fr/viz-bin/ReadMe/J/ApJS/268/4?format=html&tex=true), the [OGLE catalogue](https://astrouw.edu.pl/ogle/ogle4/OCVS/lmc/ecl/), VSX, ASAS-SN, Gaia eclipsing binaries and TESS-EBs for period ratios of 0.5 or integers 1–12 within 0.2%. This broader tolerance was chosen after inspection. S01 also matches [Zhan et al., Table 1](https://doi.org/10.3847/1538-4357/ab158c). The [TESS Ten Thousand catalogue](https://doi.org/10.3847/1538-4365/ade2d8) includes an unvetted list. Membership alone gives no classification.
- **Archive reports.** No target TIC matched the [ExoFOP community list](https://exofop.ipac.caltech.edu/tess/download_ctoi.php?sort=ctoi&output=csv). Seven of ten had a data validation report in the 19 earlier multi-sector indexes checked. We used the available run ending latest per target. A report can describe a different event. The [audit](review.py) retains every reported period ratio and phase offset, with a separate comparison of the first event to ExoMiner++. These searches do not exhaust the literature or all TESS releases.
- **Forecasting.** The initial three visits informed the [wave comparison](Aliases.md). We [published forecasts by digest](https://github.com/odcpw/forbit/commit/eb37e200862e7afdc127973d138d6afafe95457b) before obtaining the next available later visit in the archived index for each object. The eight subsequent S05 sectors were a separate follow-up. These are later visits on selected objects, all from TESS. Both experiments are exploratory.

## Recount and replay

From this directory, `python -BI review.py` verifies the two frozen code sets, recounts all ten cases and the comparison, and recomputes the secondary contrasts. The public tables contain derived measurements. Exact pixel reproduction requires the private files.

With the original Round 10 archive in `TEN`, this study's private folder in `ROOT`, and the earlier `blends` bulk indexes in `INDEX`, run

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
python -BI collect.py "$TEN" "$ROOT"
python -BI images.py "$ROOT"
python -BI review.py --root "$ROOT" --index "$INDEX"
python -BI profile.py "$ROOT"
python -BI packet.py "$PACKET"
```

The last command checks the compact private packet on a compatible machine. It refits the event images and rescans the 19 later light curves. It cannot test the earlier extraction from raw pixels. Fresh collections need new output paths and commitments because catalogues change.
